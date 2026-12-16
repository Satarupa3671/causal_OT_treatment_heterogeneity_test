# These comparisons use paired observations and never resample observations.
# All map-unknown procedures use the same empirical order-statistic transport.
followup_kernel_result <- function(gram,statistic,n,m,transported,
  treated_trace,control_trace,alpha=.05,null_draws=4999L,
  inference_status="available",diagnostics=list()) {
  spectrum <- proposed_spectrum(gram)
  reference <- proposed_null_draws(spectrum$values,null_draws)
  result <- comparison_mc_result(statistic,reference,alpha)
  result$inference_status <- if (!length(spectrum$values))
    "unavailable_zero_covariance" else inference_status
  if (!length(spectrum$values)) {
    result$pvalue <- result$critical <- result$monte_carlo_pvalue_se <- NA_real_
    result$reject <- NA
  }
  result$eigenvalues <- spectrum$values
  result$null_statistics <- reference
  result$transported <- transported
  result$diagnostics <- utils::modifyList(list(n=n,m=m,trace=spectrum$trace,
    treated_trace=treated_trace,control_trace=control_trace,
    numeig=length(spectrum$values),min_eigenvalue=spectrum$min_eigenvalue,
    negative_eigen_mass=spectrum$negative_mass,negative_eigen_errors=0L,
    eigen_roundoff_tolerance=spectrum$eigen_roundoff_tolerance,
    degenerate_covariance=!length(spectrum$values)),diagnostics)
  result
}

followup_fitted_fit <- function(control,treated,kernel_sigma,density_bandwidth) {
  proposed_build_gram(control,treated,kernel_sigma,density_bandwidth)
}
followup_fitted_test <- function(fit,alpha=.05,null_draws=4999L,omit_control=FALSE) {
  gamma <- fit$n/(fit$n+fit$m)
  gram <- if (omit_control) (1-gamma)/fit$n *
    proposed_center_gram(fit$treated_gram) else fit$gram
  followup_kernel_result(gram,fit$statistic,fit$n,fit$m,fit$transported,
    fit$treated_trace,if (omit_control) 0 else fit$control_trace,
    alpha,null_draws,inference_status=if (omit_control)
      "diagnostic_omitted_control_variation" else "available",
    diagnostics=list(min_density=min(fit$fitted_density$value),
      density_floor_fraction=mean(fit$fitted_density$floored),
      rank_zero_count=sum(fit$control_ranks==0),
      rank_one_count=sum(fit$control_ranks==1),
      rank_zero_fraction=mean(fit$control_ranks==0),
      rank_one_fraction=mean(fit$control_ranks==1)))
}

followup_known_map_test <- function(control,treated,theta0,
  kernel_sigma=c(.5,1,2,4),alpha=.05,null_draws=4999L) {
  proposed_check_pairs(control,"control")
  proposed_check_pairs(treated,"treated")
  n <- nrow(treated); m <- nrow(control); gamma <- n/(n+m)
  transported <- theta0(treated[,1L]); observed <- treated[,2L]
  if (!is.numeric(transported)||length(transported)!=n||any(!is.finite(transported)))
    stop("Known population map returned invalid outcomes.")
  ktt <- proposed_gaussian(transported,transported,kernel_sigma)
  kto <- proposed_gaussian(transported,observed,kernel_sigma)
  koo <- proposed_gaussian(observed,observed,kernel_sigma)
  feature_gram <- ktt-kto-t(kto)+koo
  discrepancy <- mean(feature_gram)
  tolerance <- 256*.Machine$double.eps*
    max(1,mean(abs(ktt))+2*mean(abs(kto))+mean(abs(koo)))
  if (discrepancy< -tolerance) stop("Negative known-map squared kernel norm.")
  # At the same rho=nm/(n+m) scaling the known-map covariance is
  # (1-gamma)*Var{paired treated feature}; NO control contribution remains.
  gram <- (1-gamma)/n*proposed_center_gram(feature_gram)
  followup_kernel_result(gram,2*n*m/(n+m)*max(0,discrepancy),n,m,transported,
    sum(diag(gram)),0,alpha,null_draws,"available_known_population_map")
}

# Paired finite joint-quantile Wald adaptation of the joint chi-square testing
# idea discussed after Athey-Imbens (2006), Theorem 5.3, p.465. This is NOT
# a claim to reproduce a published paired global-distribution testing theorem.
# The full marginal null implies equal quantiles and equal densities at the
# selected quantiles. This justifies using the observed treated density below.
# Five fixed interior levels; no grid, ridge, or degrees-of-freedom selection.
followup_wald_from_covariance <- function(effect,covariance,effective_size,
  alpha=.05,relative_guard=1e-10) {
  d <- length(effect)
  if (!is.numeric(effect)||!d||any(!is.finite(effect))||
      !is.matrix(covariance)||!identical(dim(covariance),c(d,d))||
      any(!is.finite(covariance))) stop("Invalid Wald effect or covariance.")
  proposed_check_positive(effective_size,"effective_size")
  comparison_check_alpha(alpha)
  covariance <- (covariance+t(covariance))/2
  eig <- eigen(covariance,symmetric=TRUE)
  scale <- max(abs(eig$values))
  roundoff <- 256*.Machine$double.eps*d*scale
  if (any(eig$values< -roundoff)) stop("Materially negative Wald covariance eigenvalue.")
  tolerance <- max(roundoff,relative_guard*scale)
  rank <- sum(eig$values>tolerance)
  condition <- if (min(eig$values)>0) max(eig$values)/min(eig$values) else Inf
  diagnostics <- list(wald_df=d,covariance_rank=rank,condition_number=condition,
    singularity_tolerance=tolerance,trace=sum(diag(covariance)),
    numeig=sum(eig$values>0),min_eigenvalue=min(eig$values),
    negative_eigen_errors=0L,negative_eigen_mass=-sum(eig$values[eig$values<0]),
    degenerate_covariance=rank<d)
  if (rank<d) return(list(statistic=NA_real_,pvalue=NA_real_,critical=NA_real_,
    reject=NA,inference_status="unavailable_singular_joint_quantile_covariance",
    diagnostics=diagnostics,reference_draws=0L))
  coordinates <- as.numeric(crossprod(eig$vectors,effect))
  statistic <- effective_size*sum(coordinates^2/eig$values)
  list(statistic=statistic,pvalue=pchisq(statistic,df=d,lower.tail=FALSE),
    critical=qchisq(1-alpha,df=d),reject=statistic>qchisq(1-alpha,df=d),
    inference_status="available_paired_joint_quantile_adaptation",
    diagnostics=diagnostics,reference_draws=0L)
}
followup_joint_quantile_test <- function(control,treated,
  control_density_bandwidth,treated_density_bandwidth,alpha=.05,
  probabilities=c(.1,.3,.5,.7,.9)) {
  fit <- comparison_build_covariance(control,treated,control_density_bandwidth,
    treated_density_bandwidth,cdf_probs=probabilities,quantile_probs=probabilities)
  transported <- proposed_transport(control,treated[,1L])
  effect <- comparison_quantile_type1(treated[,2L],probabilities)-
    comparison_quantile_type1(transported,probabilities)
  h <- fit$treated_density$value
  # Delta method for inverse distributions: covariance of sqrt(nm/(n+m))
  # times the joint quantile differences. The common minus sign cancels.
  covariance <- sweep(sweep(fit$covariance,1L,h,"/"),2L,h,"/")
  result <- followup_wald_from_covariance(effect,covariance,
    fit$n*fit$m/(fit$n+fit$m),alpha)
  result$quantile_effect <- effect
  result$covariance <- covariance
  result$probabilities <- probabilities
  result$diagnostics <- utils::modifyList(result$diagnostics,list(
    min_density=min(fit$control_density$value),
    min_treated_density=min(fit$treated_density$value),
    density_floor_fraction=mean(fit$control_density$floored),
    treated_density_floor_fraction=mean(fit$treated_density$floored),
    control_density_floor_count=sum(fit$control_density$floored),
    treated_density_floor_count=sum(fit$treated_density$floored),
    treated_trace=(1-fit$n/(fit$n+fit$m))*sum(sweep(fit$treated_centered,2L,h,"/")^2)/fit$n,
    control_trace=(fit$n/(fit$n+fit$m))*sum(sweep(fit$control_centered,2L,h,"/")^2)/fit$m))
  result
}
