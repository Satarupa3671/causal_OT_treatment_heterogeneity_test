# Extend the copied checkpoint runner without modifying any frozen source.
simulation_methods <- function() c("proposed","known_map","omit_control",
                                  "joint_quantile_wald","cdf","qte","cdf_l2")
simulation_applicable <- function(cell) stats::setNames(rep(TRUE,7L),simulation_methods())
simulation_method_role <- function(method) {
  switch(method,proposed="proposed",known_map="known_population_map_diagnostic",
    omit_control="deliberately_incomplete_fitted_map_uncertainty_diagnostic",
    joint_quantile_wald="paired_finite_joint_quantile_wald_adaptation",
    "custom_finite_grid_distributional_comparison")
}
simulation_population <- function(cell) make_population(
  family=as.character(cell$family),rank_margin=cell$rank_margin,
  copula_control=cell$copula_control,copula_treated=cell$copula_treated,
  treated_law=as.character(cell$treated_law),mechanism=as.integer(cell$mechanism),
  map=as.character(cell$map))

# Five independent component substreams per replicate. Entire-design allocation
# precedes any cell selection. The analytic Wald calculation needs no RNG.
simulation_seed_plan <- function(design,settings) {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection");set.seed(settings$master_seed)
  cell_seed <- .Random.seed
  plan <- stats::setNames(vector("list",nrow(design)),as.character(design$cell_id))
  for (i in seq_len(nrow(design))) {
    components <- stats::setNames(lapply(1:5,function(k)
      matrix(0L,settings$replications,7L)),
      c("generator","proposed","known_map","omit_control","comparisons"))
    substream <- cell_seed
    for (replication in seq_len(settings$replications)) for (name in names(components)) {
      components[[name]][replication,] <- substream
      substream <- parallel::nextRNGSubStream(substream)
    }
    plan[[i]] <- components
    cell_seed <- parallel::nextRNGStream(cell_seed)
  }
  plan
}
followup_original_method_row <- simulation_method_row
simulation_method_row <- function(cell_id,replication,method,status="ok",error="",fit=NULL) {
  row <- followup_original_method_row(cell_id,replication,method,status,error,fit)
  for (name in c("wald_df","covariance_rank","condition_number","singularity_tolerance"))
    row[[name]] <- if (is.null(fit$diagnostics[[name]])) NA_real_ else fit$diagnostics[[name]]
  row
}
simulation_one_replication <- function(cell,replication,seeds,settings,population=NULL) {
  methods <- simulation_methods();cell_id <- as.character(cell$cell_id)
  rows <- stats::setNames(lapply(methods,function(method)
    simulation_method_row(cell_id,replication,method,"error","Not evaluated.")),methods)
  assign(".Random.seed",seeds$generator[replication,],envir=.GlobalEnv)
  generated <- tryCatch({
    if (inherits(population,"error")) stop(population)
    if (is.null(population)) population <- simulation_population(cell)
    generate_panel(cell$n,cell$m,population,as.character(cell$alternative),cell$delta)
  },error=function(e)e)
  if (inherits(generated,"error")) {
    for (method in methods) rows[[method]]$error <- paste0("generation: ",conditionMessage(generated))
    return(do.call(rbind,rows))
  }
  panel <- generated
  attempt <- function(method,expression) {
    fit <- tryCatch(force(expression),error=function(e)e)
    if (inherits(fit,"error")) rows[[method]] <<-
      simulation_method_row(cell_id,replication,method,"error",conditionMessage(fit)) else {
      unsupported <- startsWith(fit$inference_status,"unavailable_")
      rows[[method]] <<- simulation_method_row(cell_id,replication,method,
        if (unsupported) "unsupported" else "ok",
        if (unsupported) fit$inference_status else "",fit)
    }
  }
  kernel_sigma <- c(.5,1,2,4)*cell$kernel_multiplier
  control_bandwidth <- 1.5*cell$density_multiplier*cell$m^(-1/5)
  treated_bandwidth <- 1.5*cell$density_multiplier*cell$n^(-1/5)
  fit <- tryCatch(followup_fitted_fit(panel$control,panel$treated,
    kernel_sigma,control_bandwidth),error=function(e)e)
  assign(".Random.seed",seeds$proposed[replication,],envir=.GlobalEnv)
  attempt("proposed",if (inherits(fit,"error")) stop(fit) else
    followup_fitted_test(fit,settings$alpha,settings$null_draws))
  assign(".Random.seed",seeds$known_map[replication,],envir=.GlobalEnv)
  attempt("known_map",followup_known_map_test(panel$control,panel$treated,population$theta0,
    kernel_sigma,settings$alpha,settings$null_draws))
  assign(".Random.seed",seeds$omit_control[replication,],envir=.GlobalEnv)
  attempt("omit_control",if (inherits(fit,"error")) stop(fit) else
    followup_fitted_test(fit,settings$alpha,settings$null_draws,omit_control=TRUE))
  attempt("joint_quantile_wald",followup_joint_quantile_test(panel$control,panel$treated,
    control_bandwidth,treated_bandwidth,settings$alpha))
  assign(".Random.seed",seeds$comparisons[replication,],envir=.GlobalEnv)
  comparisons <- tryCatch(distribution_tests(panel$control,panel$treated,
    alpha=settings$alpha,gaussian_draws=settings$gaussian_draws,
    control_density_bandwidth=control_bandwidth,
    treated_density_bandwidth=treated_bandwidth),error=function(e)e)
  for (method in c("cdf","qte","cdf_l2")) attempt(method,
    if (inherits(comparisons,"error")) stop(comparisons) else comparisons[[method]])
  result <- do.call(rbind,rows);rownames(result) <- NULL
  result
}
followup_write_diagnostics <- function(output) {
  path <- file.path(output,"raw.csv.gz")
  raw <- read.csv(gzfile(path),stringsAsFactors=FALSE)
  groups <- split(seq_len(nrow(raw)),paste(raw$cell_id,raw$method,sep=":"))
  finite_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  finite_max <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  summaries <- lapply(groups,function(index) {
    rows <- raw[index,,drop=FALSE]
    data.frame(cell_id=rows$cell_id[1],method=rows$method[1],rows=nrow(rows),
      ok=sum(rows$status=="ok"),unsupported=sum(rows$status=="unsupported"),
      failed=sum(rows$status=="error"),
      mean_treated_trace=finite_mean(rows$treated_trace),
      mean_control_trace=finite_mean(rows$control_trace),
      mean_control_trace_fraction=finite_mean(rows$control_trace/rows$trace),
      mean_density_floor_fraction=finite_mean(rows$density_floor_fraction),
      mean_treated_density_floor_fraction=finite_mean(rows$treated_density_floor_fraction),
      maximum_wald_condition=finite_max(rows$condition_number),
      minimum_wald_rank=if (any(is.finite(rows$covariance_rank)))
        min(rows$covariance_rank[is.finite(rows$covariance_rank)]) else NA_real_,
      stringsAsFactors=FALSE)
  })
  diagnostic <- do.call(rbind,summaries);rownames(diagnostic) <- NULL
  manifest <- readRDS(file.path(output,"manifest.rds"))
  diagnostic <- cbind(diagnostic,manifest$design[match(diagnostic$cell_id,
    manifest$design$cell_id),setdiff(names(manifest$design),"cell_id"),drop=FALSE])
  simulation_atomic_csv(diagnostic,file.path(output,"diagnostic_summary.csv"))
  invisible(diagnostic)
}
