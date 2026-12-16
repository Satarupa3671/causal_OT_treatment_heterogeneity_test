# Studies A and B: the six frozen method rows plus four new method rows per panel.
# The frozen replicate function runs UNCHANGED in its own environment
# (frozen_env), so data generation and the existing methods are the stored
# computation. The new methods regenerate the identical panel from the same
# generator substream and then use a NEW stream (see revision_seed_plan_new).
# The checkpoint/summary infrastructure is the frozen runner, with the method
# list, applicability, roles, rows and seed plan extended here (the same
# extension pattern as the reviewer-2 package).

revision_extra_columns <- c("trace_mc","grid_intervals","laplace_cells","quadrature_points",
                            "statistic_representation_gap","squared_discrepancy")

simulation_methods <- function() c(frozen_env$simulation_methods(),revision_df_methods())

simulation_applicable <- function(cell) {
  continuous <- as.character(cell$treated_law)=="continuous"
  c(frozen_env$simulation_applicable(cell),
    stats::setNames(rep(continuous,length(revision_df_methods())),revision_df_methods()))
}

simulation_method_role <- function(method) {
  if (method %in% revision_df_methods())
    "distributional_comparison_whole_line_paired_calibration" else
    frozen_env$simulation_method_role(method)
}

simulation_method_row <- function(cell_id,replication,method,status="ok",error="",fit=NULL) {
  row <- frozen_env$simulation_method_row(cell_id,replication,method,status,error,fit)
  row$method_role <- simulation_method_role(method)
  for (name in revision_extra_columns) {
    value <- if (!is.null(fit$diagnostics[[name]])) fit$diagnostics[[name]] else
      if (!is.null(fit[[name]])) fit[[name]] else NA_real_
    row[[name]] <- as.numeric(value)
  }
  row
}

# Frozen streams (generator, proposed, comparisons), unchanged, plus a new
# component new_family: for design cell i, stream nrow(design)+i of the same
# master seed (streams 1..nrow(design) are the frozen cell streams), with one
# substream per replication. These streams are disjoint from every frozen stream.
simulation_seed_plan <- function(design,settings) {
  plan <- frozen_env$simulation_seed_plan(design,settings)
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(settings$master_seed)
  stream <- .Random.seed
  for (i in seq_len(nrow(design))) stream <- parallel::nextRNGStream(stream)
  for (cell in seq_len(nrow(design))) {
    new_family <- matrix(0L,settings$replications,7L)
    substream <- stream
    for (replication in seq_len(settings$replications)) {
      new_family[replication,] <- substream
      substream <- parallel::nextRNGSubStream(substream)
    }
    plan[[cell]]$new_family <- new_family
    stream <- parallel::nextRNGStream(stream)
  }
  plan
}

simulation_one_replication <- function(cell,replication,seeds,settings,population=NULL) {
  cell_id <- as.character(cell$cell_id)
  frozen_rows <- frozen_env$simulation_one_replication(cell,replication,seeds,settings,population)
  for (name in revision_extra_columns) frozen_rows[[name]] <- NA_real_
  methods <- revision_df_methods()
  applicable <- simulation_applicable(cell)[methods]
  rows <- stats::setNames(lapply(methods,function(method) simulation_method_row(cell_id,
    replication,method,if (applicable[method]) "error" else "unavailable",
    if (applicable[method]) "Not evaluated." else "Method not applicable to this prespecified cell.")),
    methods)
  if (any(applicable)) {
    assign(".Random.seed",seeds$generator[replication,],envir=.GlobalEnv)
    generated <- tryCatch({
      if (inherits(population,"error")) stop(population)
      if (is.null(population)) population <- simulation_population(cell)
      list(panel=generate_panel(n=cell$n,m=cell$m,population=population,
        alternative=as.character(cell$alternative),delta=cell$delta),population=population)
    },error=function(e)e)
    if (inherits(generated,"error")) {
      for (method in methods[applicable]) rows[[method]]$error <-
        paste0("generation: ",conditionMessage(generated))
    } else {
      panel <- generated$panel; population <- generated$population
      assign(".Random.seed",seeds$new_family[replication,],envir=.GlobalEnv)
      fit <- tryCatch(revision_df_family_tests(panel$control,panel$treated,
        alpha=settings$alpha,reference_draws=settings$gaussian_draws,
        control_density_bandwidth=1.5*population$scale*cell$density_multiplier*cell$m^(-1/5),
        treated_density_bandwidth=1.5*population$scale*cell$density_multiplier*cell$n^(-1/5),
        laplace_sigma=population$scale*cell$kernel_multiplier*c(.5,1,2,4),
        laplace_cells=settings$laplace_cells,quadrature_nodes=settings$quadrature_nodes),
        error=function(e)e)
      for (method in methods[applicable]) {
        if (inherits(fit,"error")) {
          rows[[method]] <- simulation_method_row(cell_id,replication,method,"error",
                                                  conditionMessage(fit))
        } else {
          unsupported <- identical(fit[[method]]$inference_status,"unavailable_zero_covariance")
          rows[[method]] <- simulation_method_row(cell_id,replication,method,
            if (unsupported) "unsupported" else "ok",
            if (unsupported) "Zero fitted covariance: the reference approximation is unavailable." else "",
            fit=fit[[method]])
        }
      }
    }
  }
  result <- rbind(frozen_rows,do.call(rbind,rows))
  rownames(result) <- NULL
  result
}
