# Study C: coverage of the Section 3.7 procedures for the proposed test.
# One row per panel (method "proposed"): the test itself (identical to the
# frozen proposed_test) plus the interval for T^{1/2} and the witness band.
# Three substreams per replicate: generator, proposed (chi-square reference),
# band (Gaussian band draws). Truth f0 and T by Gauss-Legendre quadrature.

revision_effect_columns <- c("V","sigma_hat","sigma2_treated_component","sigma2_control_component","omega",
  "true_T","true_sqrtT","wald_lower","wald_upper","reported_lower","reported_upper",
  "triangle_lower","triangle_upper","wald_covers","reported_covers","triangle_covers",
  "band_critical","band_halfwidth","band_sup_error_scaled","band_covers","band_excludes_zero",
  "band_excludes_zero_fraction","band_sign_error","band_pvalue","sup_scaled_witness",
  "true_sup_f0","grid_points","band_draws")

simulation_methods <- function() "proposed"
simulation_applicable <- function(cell) c(proposed=TRUE)
simulation_method_role <- function(method) "proposed_with_section_3_7_interval_and_band"

simulation_method_row <- function(cell_id,replication,method,status="ok",error="",fit=NULL) {
  row <- frozen_env$simulation_method_row(cell_id,replication,method,status,error,fit)
  row$method_role <- simulation_method_role(method)
  for (name in revision_effect_columns) {
    value <- if (!is.null(fit$effect[[name]])) fit$effect[[name]] else NA
    row[[name]] <- if (is.logical(value)) value else as.numeric(value)
  }
  row
}

simulation_seed_plan <- function(design,settings) {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(settings$master_seed)
  cell_seed <- .Random.seed
  plan <- stats::setNames(vector("list",nrow(design)),as.character(design$cell_id))
  for (cell in seq_len(nrow(design))) {
    components <- stats::setNames(lapply(1:3,function(k) matrix(0L,settings$replications,7L)),
                                  c("generator","proposed","band"))
    substream <- cell_seed
    for (replication in seq_len(settings$replications)) for (name in names(components)) {
      components[[name]][replication,] <- substream
      substream <- parallel::nextRNGSubStream(substream)
    }
    plan[[cell]] <- components
    cell_seed <- parallel::nextRNGStream(cell_seed)
  }
  plan
}

revision_truth_cache <- new.env(parent=emptyenv())
revision_cached_truth <- function(cell,kernel_sigma,grid,nodes) {
  key <- paste(cell$mechanism,format(cell$delta,digits=17),format(kernel_sigma,digits=17),
               length(grid),format(range(grid),digits=17),nodes,cell$rank_margin,collapse="|")
  if (is.null(revision_truth_cache[[key]]))
    assign(key,revision_truth(as.integer(cell$mechanism),cell$delta,kernel_sigma,grid,nodes,
                              cell$rank_margin),envir=revision_truth_cache)
  revision_truth_cache[[key]]
}

simulation_one_replication <- function(cell,replication,seeds,settings,population=NULL) {
  cell_id <- as.character(cell$cell_id)
  row_error <- function(message) simulation_method_row(cell_id,replication,"proposed","error",message)
  assign(".Random.seed",seeds$generator[replication,],envir=.GlobalEnv)
  generated <- tryCatch({
    if (inherits(population,"error")) stop(population)
    if (is.null(population)) population <- simulation_population(cell)
    list(panel=generate_panel(n=cell$n,m=cell$m,population=population,
      alternative=as.character(cell$alternative),delta=cell$delta),population=population)
  },error=function(e)e)
  if (inherits(generated,"error")) return(row_error(paste0("generation: ",conditionMessage(generated))))
  panel <- generated$panel; population <- generated$population
  kernel_sigma <- population$scale*cell$kernel_multiplier*c(.5,1,2,4)
  bandwidth <- 1.5*population$scale*cell$density_multiplier*cell$m^(-1/5)
  grid <- revision_eval_grid(settings,cell$rank_margin)
  result <- tryCatch({
    fit <- proposed_build_gram(panel$control,panel$treated,kernel_sigma,bandwidth)
    assign(".Random.seed",seeds$proposed[replication,],envir=.GlobalEnv)
    test <- revision_fitted_test(fit,settings$alpha,settings$null_draws)
    assign(".Random.seed",seeds$band[replication,],envir=.GlobalEnv)
    effect <- revision_effect_from_fit(fit,panel$treated,kernel_sigma,grid,test,
                                       settings$alpha,settings$band_draws)
    truth <- revision_cached_truth(cell,kernel_sigma,grid,settings$truth_nodes)
    root <- truth$sqrtT
    excl <- abs(effect$witness)>effect$band_halfwidth
    effect_row <- list(V=effect$V,sigma_hat=effect$sigma_hat,
      sigma2_treated_component=effect$sigma2_treated_component,sigma2_control_component=effect$sigma2_control_component,
      omega=effect$omega,true_T=truth$T,true_sqrtT=root,
      wald_lower=effect$wald_lower,wald_upper=effect$wald_upper,
      reported_lower=effect$reported_lower,reported_upper=effect$reported_upper,
      triangle_lower=effect$triangle_lower,triangle_upper=effect$triangle_upper,
      wald_covers=effect$wald_lower<=root&root<=effect$wald_upper,
      reported_covers=effect$reported_lower<=root&root<=effect$reported_upper,
      triangle_covers=effect$triangle_lower<=root&root<=effect$triangle_upper,
      band_critical=effect$band_critical,band_halfwidth=effect$band_halfwidth,
      band_sup_error_scaled=sqrt(effect$omega)*max(abs(effect$witness-truth$f0)),
      band_covers=max(abs(effect$witness-truth$f0))<=effect$band_halfwidth,
      band_excludes_zero=any(excl),band_excludes_zero_fraction=mean(excl),
      band_sign_error=any(excl&sign(effect$witness)!=sign(truth$f0)),
      band_pvalue=effect$band_pvalue,sup_scaled_witness=effect$sup_scaled_witness,
      true_sup_f0=max(abs(truth$f0)),grid_points=length(grid),band_draws=effect$band_draws)
    spectrum <- test$spectrum
    list(statistic=test$statistic,pvalue=test$pvalue,critical=test$critical,reject=test$reject,
      inference_status=test$inference_status,exceedances=test$exceedances,
      monte_carlo_pvalue_se=sqrt(test$pvalue*(1-test$pvalue)/(test$null_draws+1)),
      reference_draws=test$null_draws,effect=effect_row,
      diagnostics=list(min_density=min(fit$fitted_density$value),
        density_floor_fraction=mean(fit$fitted_density$floored),trace=spectrum$trace,
        treated_trace=fit$treated_trace,control_trace=fit$control_trace,
        numeig=length(spectrum$values),min_eigenvalue=spectrum$min_eigenvalue,
        negative_eigen_mass=spectrum$negative_mass,negative_eigen_errors=0L,
        degenerate_covariance=!length(spectrum$values),
        rank_zero_count=sum(fit$control_ranks==0),rank_one_count=sum(fit$control_ranks==1),
        rank_zero_fraction=mean(fit$control_ranks==0),rank_one_fraction=mean(fit$control_ranks==1)))
  },error=function(e)e)
  if (inherits(result,"error")) return(row_error(conditionMessage(result)))
  unsupported <- identical(result$inference_status,"unavailable_zero_covariance")
  row <- simulation_method_row(cell_id,replication,"proposed",if (unsupported) "unsupported" else "ok",
    if (unsupported) "Zero fitted covariance: the reference approximation is unavailable." else "",
    fit=result)
  rownames(row) <- NULL
  row
}
