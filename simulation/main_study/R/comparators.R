# Distributional comparisons for the SAME Changes-in-Changes counterfactual
# and paired data as proposed_test(). Source R/proposed_test.R before this file.
# The comparison tests simulate finite-dimensional Gaussian reference laws
# using estimated paired influence covariances. They never resample observations,
# permute labels, or apply random multipliers to subject observations.

comparison_check_alpha <- function(alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) stop("alpha must be strictly between zero and one.")
}

comparison_check_draws <- function(draws) {
  if (!is.numeric(draws) || length(draws) != 1L || !is.finite(draws) ||
      draws < 1 || draws != floor(draws) || draws > .Machine$integer.max) {
    stop("gaussian_draws must be a positive integer within R's integer range.")
  }
}

# Empirical inverse with the type-1 order-statistic convention, evaluated
# identically across R versions. A decimal grid value such as nominal 0.60 can
# be stored slightly above 0.60; multiplying by 50 would then select order 31
# instead of order 30. Snap a computed rank to its nearest integer only within
# eight floating-point rounding units, then take its ceiling. This explicit
# rule also avoids differences in the quantile() fuzz default across R versions.
comparison_quantile_type1 <- function(x,probs) {
  if (!is.numeric(x)||!length(x)||any(!is.finite(x)))
    stop("Quantile sample must be nonempty and finite.")
  if (!is.numeric(probs)||!length(probs)||any(!is.finite(probs))||
      any(probs<0)||any(probs>1)) stop("Quantile probabilities must lie in [0,1].")
  size <- length(x)
  ranks <- size*probs
  nearest <- round(ranks)
  snap <- abs(ranks-nearest)<=8*.Machine$double.eps*pmax(1,abs(ranks))
  ranks[snap] <- nearest[snap]
  indices <- pmax(1,pmin(size,ceiling(ranks)))
  sort(x)[indices]
}

# Shared upper-tail convention: include ties; add one to numerator and
# denominator; use an order-statistic critical value giving the same rejection.
comparison_mc_result <- function(statistic, draws, alpha) {
  count <- length(draws)
  exceedances <- sum(draws >= statistic)
  pvalue <- (1 + exceedances) / (count + 1)
  critical_index <- count + 1 - floor(alpha * (count + 1))
  critical <- if (critical_index > count) Inf else
    sort(draws, partial = critical_index)[critical_index]
  list(statistic = statistic, pvalue = pvalue, critical = critical,
       reject = pvalue <= alpha,
       reference_draws = count,
       exceedances = exceedances,
       monte_carlo_pvalue_se = sqrt(pvalue * (1 - pvalue) / (count + 1)))
}

# Construct the joint covariance at observed treated quantiles. The default
# union is formed from integer numerators over 200, avoiding tiny floating-point
# differences at shared probabilities: 99 CDF levels and 37 QTE levels give
# 117 distinct coordinates. A custom grid uses the same construction whenever
# its probabilities are representable on that rational grid.
comparison_build_covariance <- function(control,treated,
                                         control_density_bandwidth,
                                         treated_density_bandwidth,
                                         cdf_probs=(1:99)/100,
                                         quantile_probs=(2:38)/40) {
  proposed_check_pairs(control, "control")
  proposed_check_pairs(treated, "treated")
  for (name in c("cdf_probs","quantile_probs")) {
    probs <- get(name)
    if (!is.numeric(probs)||!length(probs)||any(!is.finite(probs))||
        any(probs<=0)||any(probs>=1)||any(diff(probs)<=0))
      stop(name," must be strictly increasing fixed probabilities in (0,1).")
  }
  n <- nrow(treated)
  m <- nrow(control)
  gamma <- n/(n+m)
  combined <- c(cdf_probs,quantile_probs)
  numerators <- round(200*combined)
  rational <- abs(200*combined-numerators)<=8*.Machine$double.eps*pmax(1,abs(200*combined))
  combined[rational] <- numerators[rational]/200
  probabilities <- sort(unique(combined))
  cdf_indices <- match(combined[seq_along(cdf_probs)],probabilities)
  qte_indices <- match(combined[length(cdf_probs)+seq_along(quantile_probs)],probabilities)
  grid <- comparison_quantile_type1(treated[,2L],probabilities)
  # The inverse control map uses an integer empirical post count, with the
  # baseline minimum at count zero. It is used only in the influence estimate.
  post_counts <- findInterval(grid,sort(control[,2L]))
  inverse_map <- sort(control[,1L])[pmax(1L,post_counts)]
  h <- proposed_density(treated[,2L],grid,treated_density_bandwidth)
  p1 <- proposed_density(control[,2L],grid,control_density_bandwidth)

  # Both indicators in each difference use the SAME observed pair. These
  # influence rows retain dependence within units. Only their deterministic
  # cross products are used; no random weights are attached to subjects.
  treated_influence <- outer(treated[,2L],grid,"<=")-
    outer(treated[,1L],inverse_map,"<=")
  control_influence <- outer(control[,1L],inverse_map,"<=")-
    outer(control[,2L],grid,"<=")
  control_influence <- sweep(control_influence,2L,h$value/p1$value,"*")
  treated_centered <- sweep(treated_influence,2L,colMeans(treated_influence),"-")
  control_centered <- sweep(control_influence,2L,colMeans(control_influence),"-")
  covariance <- (1-gamma)*crossprod(treated_centered)/n+
    gamma*crossprod(control_centered)/m
  covariance <- (covariance+t(covariance))/2
  if (any(!is.finite(covariance))) stop("Nonfinite comparison influence covariance.")
  list(covariance=covariance,treated_influence=treated_influence,
       control_influence=control_influence,treated_centered=treated_centered,
       control_centered=control_centered,probabilities=probabilities,grid=grid,
       cdf_indices=cdf_indices,qte_indices=qte_indices,inverse_map=inverse_map,
       inverse_post_counts=post_counts,treated_density=h,control_density=p1,
       n=n,m=m)
}

# Draw N(0,C) directly in its eigenbasis. The matrix dimension is the fixed
# grid dimension, rather than the number of subjects. Retain every positive
# eigenvalue; only negative values within floating-point backward error may
# be set to zero. A materially negative eigenvalue stops the comparison.
comparison_gaussian_reference <- function(covariance,draws,cdf_indices,qte_indices,h) {
  decomposition <- eigen(covariance,symmetric=TRUE)
  eigenvalues <- decomposition$values
  tolerance <- 256*.Machine$double.eps*nrow(covariance)*max(abs(eigenvalues))
  if (any(eigenvalues< -tolerance)) stop(sprintf(
    "Comparison covariance is not positive semidefinite: min %.17g, tolerance %.17g.",
    min(eigenvalues),tolerance))
  positive <- eigenvalues>0
  cdf_draws <- qte_draws <- cdf_l2_draws <- numeric(draws)
  if (any(positive)) {
    vectors <- decomposition$vectors[,positive,drop=FALSE]
    weights <- sqrt(eigenvalues[positive])
    chunk_size <- max(1L,min(draws,floor(1e6/nrow(covariance))))
    for (start in seq.int(1L,draws,by=chunk_size)) {
      end <- min(draws,start+chunk_size-1L)
      normals <- matrix(stats::rnorm(length(weights)*(end-start+1L)),nrow=length(weights))
      gaussian <- vectors %*% sweep(normals,1L,weights,"*")
      cdf_draws[start:end] <- apply(abs(gaussian[cdf_indices,,drop=FALSE]),2L,max)
      # Reuse these same CDF coordinates: no additional draws or dimensions.
      cdf_l2_draws[start:end] <- colMeans(gaussian[cdf_indices,,drop=FALSE]^2)
      qte_coordinates <- sweep(gaussian[qte_indices,,drop=FALSE],1L,h[qte_indices],"/")
      qte_draws[start:end] <- apply(abs(qte_coordinates),2L,max)
    }
  }
  list(cdf=cdf_draws,qte=qte_draws,cdf_l2=cdf_l2_draws,degenerate=!any(positive),
       cdf_degenerate=all(diag(covariance)[cdf_indices]==0),
       cdf_l2_degenerate=all(diag(covariance)[cdf_indices]==0),
       qte_degenerate=all(diag(covariance)[qte_indices]==0),
       eigenvalues=eigenvalues[positive],min_eigenvalue=min(eigenvalues),
       negative_eigen_mass=-sum(eigenvalues[eigenvalues<0]),
       eigen_roundoff_tolerance=tolerance)
}

# cdf_l2 is a custom finite-grid integrated squared-CDF comparison: it takes
# an equal-weight mean on the SAME existing CDF grid (99 points by default).
# It is not an exact reproduction of a published Cramer-von Mises method.
# The reference calculation tests equality of the COMPLETE observed and
# counterfactual marginal laws. That null justifies using the observed treated
# density in the influence terms. Equality only at the selected grid points
# would not justify this substitution and is not a separate validity claim.
distribution_tests <- function(control,treated,alpha=.05,gaussian_draws=4999L,
                                control_density_bandwidth,
                                treated_density_bandwidth,
                                cdf_probs=(1:99)/100,
                                quantile_probs=(2:38)/40,
                                return_draws=FALSE) {
  comparison_check_alpha(alpha)
  comparison_check_draws(gaussian_draws)
  if (!is.logical(return_draws)||length(return_draws)!=1L||is.na(return_draws))
    stop("return_draws must be TRUE or FALSE.")
  gaussian_draws <- as.integer(gaussian_draws)
  fit <- comparison_build_covariance(control,treated,control_density_bandwidth,
                                      treated_density_bandwidth,cdf_probs,quantile_probs)
  transported <- proposed_transport(control,treated[,1L])
  cdf_grid <- fit$grid[fit$cdf_indices]
  # The observed statistic uses the ACTUAL forward transported sample. The
  # inverse-threshold influence estimate above is not substituted for it.
  cdf_difference <- proposed_ecdf_at(treated[,2L],cdf_grid)-
    proposed_ecdf_at(transported,cdf_grid)
  quantile_effect <- comparison_quantile_type1(treated[,2L],quantile_probs)-
    comparison_quantile_type1(transported,quantile_probs)
  scale <- sqrt(fit$n*fit$m/(fit$n+fit$m))
  reference <- comparison_gaussian_reference(fit$covariance,gaussian_draws,
    fit$cdf_indices,fit$qte_indices,fit$treated_density$value)
  cdf <- comparison_mc_result(scale*max(abs(cdf_difference)),reference$cdf,alpha)
  qte <- comparison_mc_result(scale*max(abs(quantile_effect)),reference$qte,alpha)
  cdf_l2 <- comparison_mc_result(fit$n*fit$m/(fit$n+fit$m)*mean(cdf_difference^2),
                                  reference$cdf_l2,alpha)
  # A method can be degenerate even when another part of the shared grid is
  # nondegenerate. Check the variance on EACH method's coordinate set.
  # An exact-zero fitted covariance leaves first-order inference unavailable;
  # it does not establish uniform validity for sequences approaching zero.
  for (name in c("cdf","qte","cdf_l2")) {
    value <- get(name)
    degenerate <- reference[[paste0(name,"_degenerate")]]
    value$inference_status <- if (degenerate)
      "unavailable_zero_covariance" else "available"
    if (degenerate) {
      value$pvalue <- value$critical <- value$monte_carlo_pvalue_se <- NA_real_
      value$reject <- NA
    }
    assign(name,value)
  }
  cdf$cdf_probs <- cdf_l2$cdf_probs <- cdf_probs
  qte$quantile_probs <- quantile_probs
  qte$quantile_effect <- quantile_effect
  diagnostics <- list(n=fit$n,m=fit$m,gaussian_draws=gaussian_draws,
    union_grid_count=length(fit$probabilities),cdf_grid_count=length(cdf_probs),
    quantile_count=length(quantile_probs),degenerate_covariance=reference$degenerate,
    cdf_degenerate_covariance=reference$cdf_degenerate,
    cdf_l2_degenerate_covariance=reference$cdf_l2_degenerate,
    qte_degenerate_covariance=reference$qte_degenerate,
    min_density=min(fit$control_density$value),min_treated_density=min(fit$treated_density$value),
    density_floor_fraction=mean(fit$control_density$floored),
    control_density_floor_count=sum(fit$control_density$floored),
    treated_density_floor_count=sum(fit$treated_density$floored),
    treated_density_floor_fraction=mean(fit$treated_density$floored),
    treated_trace=(1-fit$n/(fit$n+fit$m))*sum(fit$treated_centered^2)/fit$n,
    control_trace=(fit$n/(fit$n+fit$m))*sum(fit$control_centered^2)/fit$m,
    trace=sum(diag(fit$covariance)),numeig=length(reference$eigenvalues),
    min_eigenvalue=reference$min_eigenvalue,
    negative_eigen_mass=reference$negative_eigen_mass,negative_eigen_errors=0L,
    eigen_roundoff_tolerance=reference$eigen_roundoff_tolerance,
    inverse_rank_zero_count=sum(fit$inverse_post_counts==0L),
    inverse_rank_one_count=sum(fit$inverse_post_counts==fit$m))
  cdf$diagnostics <- qte$diagnostics <- cdf_l2$diagnostics <- diagnostics
  cdf$diagnostics$degenerate_covariance <- reference$cdf_degenerate
  cdf_l2$diagnostics$degenerate_covariance <- reference$cdf_l2_degenerate
  qte$diagnostics$degenerate_covariance <- reference$qte_degenerate
  if (return_draws) {
    cdf$gaussian_statistics <- reference$cdf
    cdf$cdf_grid <- cdf_grid
    cdf$cdf_difference <- cdf_difference
    qte$gaussian_statistics <- reference$qte
    cdf_l2$gaussian_statistics <- reference$cdf_l2
    cdf_l2$cdf_grid <- cdf_grid
    cdf_l2$cdf_difference <- cdf_difference
  }
  list(cdf=cdf,qte=qte,cdf_l2=cdf_l2,diagnostics=diagnostics)
}

# Classical difference of mean changes on exactly the same paired observations.
# This is the original normal-reference Welch standard error; its causal null
# requires an additive untreated mean-trend restriction. The simulation caller
# applies it only to families where that restriction is justified.
mean_did_test <- function(control, treated, alpha = 0.05) {
  proposed_check_pairs(control, "control")
  proposed_check_pairs(treated, "treated")
  comparison_check_alpha(alpha)
  control_change <- control[, 2L] - control[, 1L]
  treated_change <- treated[, 2L] - treated[, 1L]
  estimate <- mean(treated_change) - mean(control_change)
  variance <- stats::var(treated_change) / nrow(treated) +
    stats::var(control_change) / nrow(control)
  standard_error <- sqrt(variance)
  if (standard_error == 0) {
    statistic <- if (estimate == 0) 0 else sign(estimate) * Inf
  } else {
    statistic <- estimate / standard_error
  }
  pvalue <- 2 * stats::pnorm(-abs(statistic))
  list(statistic = statistic, estimate = estimate,
       standard_error = standard_error, pvalue = pvalue,
       critical = stats::qnorm(1 - alpha / 2), reject = pvalue <= alpha)
}
