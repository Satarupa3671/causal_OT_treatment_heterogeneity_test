# Proposed paired-sample transport test, using base R only.
#
# Each row is one unit; columns are pre-period and post-period outcomes.
# The statistic is S = 2*n*m/(n+m) times the Gaussian-kernel squared MMD
# V-statistic (including all diagonal terms). Its fitted null distribution is
# 2*sum(lambda_k * chi-square_1,k), where lambda_k are ALL positive eigenvalues
# of the centered paired influence covariance in the revised manuscript.
#
# The caller supplies fixed positive kernel and density bandwidths and controls
# the random-number stream. This file never sets a seed, installs packages,
# changes the working directory, or starts a simulation on being sourced.

proposed_check_pairs <- function(x, name) {
  if (!is.matrix(x) || !is.numeric(x) || ncol(x) != 2L ||
      nrow(x) < 2L || any(!is.finite(x))) {
    stop(name, " must be a finite numeric matrix with two columns and at least two rows.")
  }
  invisible(TRUE)
}

proposed_check_positive <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
    stop(name, " must be one finite positive number.")
  }
  invisible(TRUE)
}

# Right-continuous empirical distribution: counts ties using <=.
proposed_ecdf_at <- function(sample, x) {
  findInterval(x, sort(sample)) / length(sample)
}

# Empirical quantile of type 1, with the minimum at probability zero.
# Integer baseline counts avoid floating-point ceiling(m * (count/m)).
proposed_transport <- function(control, x) {
  counts <- findInterval(x, sort(control[, 1L]))
  sort(control[, 2L])[pmax(1L, counts)]
}

# Exactly the triangular density estimator in the revised main paper:
# max(1/m, sum((1 - abs((y - control_post)/b))_+) / (m*b)).
# The controls used here are the same controls used for the transport.
proposed_density <- function(control_post, y, bandwidth) {
  proposed_check_positive(bandwidth, "density_bandwidth")
  m <- length(control_post)
  distances <- abs(outer(y, control_post, "-")) / bandwidth
  untruncated <- rowMeans(pmax(1 - distances, 0)) / bandwidth
  density <- pmax(1 / m, untruncated)
  if (any(!is.finite(density))) stop("Nonfinite triangular density estimate.")
  list(value = density, untruncated = untruncated,
       floored = untruncated <= 1 / m)
}

# Gaussian kernel and the derivatives needed by the influence covariance.
# For k(a,b)=exp(-(a-b)^2/(2*sigma^2)), derivative with respect to b is
# (a-b)/sigma^2 * k(a,b). The derivative-section Gram is the MIXED derivative
# d_a d_b k = (1/sigma^2 - (a-b)^2/sigma^4) * k, never d_b^2 k.
proposed_gaussian <- function(a, b, sigma, derivative = c("none", "second", "mixed")) {
  derivative <- match.arg(derivative)
  if (!is.numeric(sigma) || !length(sigma) || any(!is.finite(sigma)) ||
      any(sigma <= 0)) stop("kernel_sigma must contain fixed positive bandwidths.")
  if (length(sigma) > 1L) {
    # Fixed equally weighted multiscale Gaussian kernel, as in the original
    # comparison scripts. All derivatives use precisely the same averaging.
    return(Reduce(`+`, lapply(sigma, function(s)
      proposed_gaussian(a, b, s, derivative))) / length(sigma))
  }
  if (!is.finite(1 / sigma^2) || 1 / sigma^2 == 0) {
    stop("kernel_sigma is outside the supported floating-point range.")
  }
  u <- outer(a, b, "-") / sigma
  k <- exp(-0.5 * u^2)
  if (derivative == "none") return(k)
  # At enormous distances the derivative is zero; avoid Inf times zero.
  active <- is.finite(u) & k > 0
  out <- matrix(0, nrow = length(a), ncol = length(b))
  if (derivative == "second") {
    out[active] <- u[active] * k[active] / sigma
  } else {
    out[active] <- (1 - u[active]^2) * k[active] / sigma^2
  }
  if (any(!is.finite(out))) stop("Nonfinite Gaussian kernel derivative.")
  out
}

# Subtract the row and column feature means without constructing centering
# matrices. This also applies to a rectangular cross Gram matrix.
proposed_center_gram <- function(x) {
  sweep(sweep(x, 1L, rowMeans(x), "-"), 2L, colMeans(x), "-") + mean(x)
}

# Keep this construction callable so numerical tests can inspect every term.
proposed_build_gram <- function(control, treated,
                                kernel_sigma = c(0.5, 1, 2, 4),
                                density_bandwidth,
                                representation = c("reduced", "full", "both"),
                                covariance_component = c("full", "treated_only")) {
  representation <- match.arg(representation)
  covariance_component <- match.arg(covariance_component)
  proposed_check_pairs(control, "control")
  proposed_check_pairs(treated, "treated")
  proposed_check_positive(density_bandwidth, "density_bandwidth")
  m <- nrow(control)
  n <- nrow(treated)
  gamma <- n / (n + m)
  x <- treated[, 1L]
  observed <- treated[, 2L]
  transported <- proposed_transport(control, x)
  fitted_density <- proposed_density(control[, 2L], transported, density_bandwidth)

  # Each treated feature is k(.,transported_i)-k(.,observed_post_i).
  # Keeping those two sections in the same row retains treated pairing.
  k_tt <- proposed_gaussian(transported, transported, kernel_sigma)
  k_to <- proposed_gaussian(transported, observed, kernel_sigma)
  k_oo <- proposed_gaussian(observed, observed, kernel_sigma)
  treated_gram <- k_tt - k_to - t(k_to) + k_oo
  mmd_squared <- mean(treated_gram)
  statistic_roundoff <- 256 * .Machine$double.eps *
    max(1, mean(abs(k_tt)) + 2 * mean(abs(k_to)) + mean(abs(k_oo)))
  if (mmd_squared < -statistic_roundoff) {
    stop("The squared empirical kernel norm is materially negative.")
  }
  mmd_squared <- max(0, mmd_squared)

  # This deliberately incomplete diagnostic keeps the same observed statistic
  # and scaling but omits control-map estimation variation. It is not a valid
  # competing test when n/m has a positive finite limit. Removing the control
  # features also removes their cross block; the n-square treated Gram suffices.
  if (covariance_component == "treated_only") {
    a <- (1 - gamma) / n
    gram <- a * proposed_center_gram(treated_gram)
    gram <- (gram + t(gram)) / 2
    if (any(!is.finite(gram))) stop("Nonfinite influence Gram matrix.")
    return(list(gram = gram, mmd_squared = mmd_squared,
                statistic = 2 * n * m / (n + m) * mmd_squared,
                transported = transported, fitted_density = fitted_density,
                weights = NULL, treated_gram = treated_gram,
                derivative_gram = NULL, control_gram = NULL,
                cross_gram = NULL, cross_derivative = NULL,
                reduced_gram = gram,
                full_gram = if (representation == "reduced") NULL else gram,
                reduced_weights = NULL,
                treated_trace = sum(diag(gram)), control_trace = 0,
                control_ranks = proposed_ecdf_at(control[, 1L], x),
                n = n, m = m))
  }

  # The same row j supplies BOTH control indicators. Independently shuffling
  # these columns would remove the within-control covariance and change the test.
  pre_indicator <- outer(control[, 1L], x, "<=")
  post_indicator <- outer(control[, 2L], transported, "<=")
  weights <- sweep(pre_indicator, 2L, colMeans(pre_indicator), "-") -
    sweep(post_indicator, 2L, colMeans(post_indicator), "-")
  weights <- sweep(weights, 2L, fitted_density$value, "/")
  derivative_gram <- proposed_gaussian(transported, transported, kernel_sigma, "mixed")
  cross_derivative <-
    proposed_gaussian(transported, transported, kernel_sigma, "second") -
    proposed_gaussian(observed, transported, kernel_sigma, "second")

  # These are Gram products of centered, scaled features. A nonzero cross
  # block is needed even though the original control and treated samples are
  # independent: it represents their directions in the same Hilbert space.
  a <- (1 - gamma) / n
  b <- gamma / m
  treated_centered <- proposed_center_gram(treated_gram)
  centered_weights <- sweep(weights, 2L, colMeans(weights), "-")
  centered_cross_derivative <- sweep(cross_derivative, 2L,
                                     colMeans(cross_derivative), "-")

  # Exact dimension reduction. With a thin QR factorization W_c = Q R,
  # W_c' W_c = R' R. Replacing the m control features by derivative
  # combinations D R' preserves their covariance operator exactly. There are
  # n + min(m,n) features, at most 2n, even when the control sample is large.
  # LAPACK QR pivots the columns; restore their original order in R.
  qr_weights <- qr(centered_weights, LAPACK = TRUE)
  r_weights <- qr.R(qr_weights, complete = FALSE)[,
                 order(qr_weights$pivot), drop = FALSE]
  reduced_control <- (r_weights %*% derivative_gram %*% t(r_weights)) / n^2
  reduced_cross <- (centered_cross_derivative %*% t(r_weights)) / n
  reduced_gram <- rbind(
    cbind(a * treated_centered, sqrt(a * b) * reduced_cross),
    cbind(sqrt(a * b) * t(reduced_cross), b * reduced_control))
  reduced_gram <- (reduced_gram + t(reduced_gram)) / 2

  # Full manuscript block Gram, retained as a validation option. Production
  # calculations do not allocate or diagonalize this (n+m)-square matrix.
  full_gram <- control_gram <- cross_gram <- NULL
  if (representation != "reduced") {
    control_gram <- (weights %*% derivative_gram %*% t(weights)) / n^2
    cross_gram <- (cross_derivative %*% t(weights)) / n
    control_centered <- proposed_center_gram(control_gram)
    cross_centered <- proposed_center_gram(cross_gram)
    full_gram <- rbind(
      cbind(a * treated_centered, sqrt(a * b) * cross_centered),
      cbind(sqrt(a * b) * t(cross_centered), b * control_centered))
    full_gram <- (full_gram + t(full_gram)) / 2
  }
  gram <- if (representation == "full") full_gram else reduced_gram
  gram <- (gram + t(gram)) / 2
  if (any(!is.finite(gram))) stop("Nonfinite influence Gram matrix.")
  list(gram = gram, mmd_squared = mmd_squared,
       statistic = 2 * n * m / (n + m) * mmd_squared,
       transported = transported, fitted_density = fitted_density,
       weights = weights, treated_gram = treated_gram,
       derivative_gram = derivative_gram, control_gram = control_gram,
       cross_gram = cross_gram, cross_derivative = cross_derivative,
       reduced_gram = reduced_gram, full_gram = full_gram,
       reduced_weights = r_weights,
       treated_trace = a * sum(diag(treated_centered)),
       control_trace = b * sum(diag(reduced_control)),
       control_ranks = proposed_ecdf_at(control[, 1L], x),
       n = n, m = m)
}

# The covariance is positive semidefinite by construction. Only negative values
# within a backward-error tolerance are set to zero. EVERY strictly positive
# computed eigenvalue is retained, including tiny positive values; there is no
# fixed rank, variance-explained cutoff, or positive-eigenvalue threshold.
proposed_spectrum <- function(gram) {
  values <- eigen(gram, symmetric = TRUE, only.values = TRUE)$values
  scale <- max(abs(values))
  tolerance <- 256 * .Machine$double.eps * nrow(gram) * scale
  if (any(values < -tolerance)) {
    stop(sprintf(paste0("Influence covariance is not positive semidefinite: ",
                        "minimum eigenvalue %.17g, roundoff tolerance %.17g."),
                 min(values), tolerance))
  }
  negative <- values < 0
  list(values = values[values > 0], min_eigenvalue = min(values),
       negative_count = sum(negative),
       negative_mass = -sum(values[negative]),
       eigen_roundoff_tolerance = tolerance,
       trace = sum(diag(gram)))
}

# Monte Carlo evaluation of the fitted weighted chi-square distribution.
# Chunking limits temporary allocations for simulations on many HPC workers.
# The +1 rule prevents a reported zero upper-tail probability. It quantifies a
# fitted asymptotic null, and does not make this a finite-sample exact test.
proposed_null_draws <- function(eigenvalues, draws) {
  out <- numeric(draws)
  if (!length(eigenvalues)) return(out)
  chunk_size <- max(1L, min(draws, floor(1e6 / length(eigenvalues))))
  for (start in seq.int(1L, draws, by = chunk_size)) {
    end <- min(draws, start + chunk_size - 1L)
    z <- matrix(stats::rchisq((end - start + 1L) * length(eigenvalues), df = 1),
                nrow = length(eigenvalues))
    out[start:end] <- as.numeric(2 * crossprod(eigenvalues, z))
  }
  out
}

proposed_test <- function(control, treated, kernel_sigma = c(0.5, 1, 2, 4),
                          density_bandwidth,
                          alpha = 0.05, null_draws = 4999L,
                          covariance_component = c("full", "treated_only")) {
  covariance_component <- match.arg(covariance_component)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) stop("alpha must be strictly between zero and one.")
  if (!is.numeric(null_draws) || length(null_draws) != 1L ||
      !is.finite(null_draws) || null_draws < 1 ||
      null_draws != floor(null_draws) || null_draws > .Machine$integer.max) {
    stop("null_draws must be a positive integer within R's integer range.")
  }
  null_draws <- as.integer(null_draws)
  fit <- proposed_build_gram(control, treated, kernel_sigma, density_bandwidth,
                             covariance_component = covariance_component)
  spectrum <- proposed_spectrum(fit$gram)
  simulated_null <- proposed_null_draws(spectrum$values, null_draws)
  exceedances <- sum(simulated_null >= fit$statistic)
  pvalue <- (1 + exceedances) / (null_draws + 1)
  # Use the order-statistic cutoff consistent with the +1 Monte Carlo p-value.
  # If the draw count cannot resolve alpha, the critical value is infinite.
  # Ties are retained in the upper tail, making rejection conservative.
  critical_index <- null_draws + 1 - floor(alpha * (null_draws + 1))
  critical <- if (critical_index > null_draws) Inf else
    sort(simulated_null, partial = critical_index)[critical_index]
  # An exactly zero fitted spectrum provides no first-order reference law.
  # Keep the statistic and raw reference output, but report inference unavailable.
  # This exact-zero guard does not establish uniform validity near zero variance.
  degenerate <- !length(spectrum$values)
  inference_status <- if (degenerate) "unavailable_zero_covariance" else
    if (covariance_component == "treated_only")
      "diagnostic_omitted_control_variation" else "available"
  if (degenerate) pvalue <- critical <- NA_real_
  list(statistic = fit$statistic, pvalue = pvalue, critical = critical,
       reject = pvalue <= alpha, inference_status = inference_status,
       mmd_squared = fit$mmd_squared,
       eigenvalues = spectrum$values,
       null_statistics = simulated_null,
       transported = fit$transported,
       diagnostics = list(
         degenerate_covariance = degenerate,
         covariance_component = covariance_component,
         min_density = min(fit$fitted_density$value),
         density_floor_fraction = mean(fit$fitted_density$floored),
         rank_zero_count = sum(fit$control_ranks == 0),
         rank_one_count = sum(fit$control_ranks == 1),
         rank_zero_fraction = mean(fit$control_ranks == 0),
         rank_one_fraction = mean(fit$control_ranks == 1),
         trace = spectrum$trace,
         treated_trace = fit$treated_trace,
         control_trace = fit$control_trace,
         numeig = length(spectrum$values),
         min_eigenvalue = spectrum$min_eigenvalue,
         negative_eigen_count = spectrum$negative_count,
         negative_eigen_mass = spectrum$negative_mass,
         negative_eigen_errors = 0L,
         eigen_roundoff_tolerance = spectrum$eigen_roundoff_tolerance,
         eigenvalue_sum = sum(spectrum$values),
         gram_dimension = nrow(fit$gram),
         gram_representation = if (covariance_component == "full")
           "exact QR reduction" else "treated feature Gram (control variation omitted)",
         null_draws = null_draws,
         exceedances = exceedances,
         monte_carlo_pvalue_se = sqrt(pvalue * (1 - pvalue) / (null_draws + 1)),
         n = fit$n, m = fit$m,
         kernel_sigma = kernel_sigma, density_bandwidth = density_bandwidth))
}
