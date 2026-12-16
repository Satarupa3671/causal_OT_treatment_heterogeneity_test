# Fixed population generators for the exploratory polynomial-shape study.
# Controls have N(0,1) and N(3,1) marginals. The population transport is x+3.
# Treated outcomes are generated from fixed population laws independently of
# the control sample; no fitted map or numerical moment normalization is used.

polynomial_check_parameters <- function(delta, degree) {
  if (!is.numeric(degree) || length(degree) != 1L || !is.finite(degree) ||
      !degree %in% 2:4) stop("degree must be one of 2, 3 or 4.")
  bound <- c(`2` = 4, `3` = 1, `4` = 6)[as.character(degree)]
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) ||
      delta < 0 || delta >= bound)
    stop("delta must lie in [0, ", bound, ") for degree ", degree, ".")
  invisible(as.integer(degree))
}

polynomial_check_points <- function(x, name, finite = FALSE) {
  if (!is.numeric(x) || anyNA(x) || (finite && any(!is.finite(x))))
    stop(name, " must be numeric without missing values",
         if (finite) " and finite" else "", ".")
  invisible(TRUE)
}

# Density with respect to v on [0,1]. The polynomial factors are orthogonal
# to lower-degree moments under the Beta(2,2) density. Strict parameter bounds
# make the density positive throughout the open interval; no value is clipped.
polynomial_density <- function(v, delta, degree = 2L) {
  degree <- polynomial_check_parameters(delta, degree)
  polynomial_check_points(v, "v")
  result <- numeric(length(v))
  inside <- which(v > 0 & v < 1)
  if (length(inside)) {
    u <- v[inside]
    x <- 2 * u - 1
    factor <- switch(as.character(degree),
      `2` = (5 * x^2 - 1) / 4,
      `3` = (7 * x^3 - 3 * x) / 4,
      `4` = (21 * x^4 - 14 * x^2 + 1) / 8)
    result[inside] <- 6 * u * (1 - u) * (1 + delta * factor)
    if (any(!is.finite(result[inside])) || any(result[inside] <= 0))
      stop("Nonpositive or nonfinite interior polynomial density.")
  }
  result
}

# Exact polynomial antiderivatives, evaluated in the nearer tail. Factoring
# out v^2 avoids cancellation of leading terms near zero. Reflection evaluates
# the upper tail without subtracting nearly equal terms in its antiderivative;
# an odd-degree perturbation changes sign under reflection. That internal sign
# change does not extend the public nonnegative-delta parameter range.
polynomial_cdf <- function(v, delta, degree = 2L) {
  degree <- polynomial_check_parameters(delta, degree)
  polynomial_check_points(v, "v")
  result <- numeric(length(v))
  result[v >= 1] <- 1
  inside <- which(v > 0 & v < 1)
  if (length(inside)) {
    points <- v[inside]
    upper_tail <- points > .5
    u <- points
    u[upper_tail] <- 1 - points[upper_tail]
    x <- 2 * u - 1
    signed_delta <- rep(delta, length(u))
    if (degree %% 2L == 1L) signed_delta[upper_tail] <- -delta
    # (1-x^2)^2 is exactly 16*u^2*(1-u)^2. Using this algebra
    # gives J_k(u)/u^2 directly and avoids subtracting x^2 from one.
    correction_factor <- switch(as.character(degree),
      `2` = -3 * x * (1 - u)^2,
      `3` = .5 * (1 - u)^2 * (1 - 7 * x^2),
      `4` = 1.5 * x * (1 - u)^2 * (1 - 3 * x^2))
    probability <- u^2 * ((3 - 2 * u) + signed_delta * correction_factor)
    probability[upper_tail] <- 1 - probability[upper_tail]
    result[inside] <- probability
    if (any(!is.finite(result[inside])) ||
        any(result[inside] < 0 | result[inside] > 1))
      stop("Polynomial CDF fell outside [0,1].")
  }
  result
}

# Invert the fixed population CDF directly, with 55 bisection steps. This is
# neither sample interpolation nor a transport estimate. The exact null uses
# qbeta so zero effects preserve the original Beta arithmetic and random stream.
polynomial_quantile <- function(p, delta, degree = 2L) {
  degree <- polynomial_check_parameters(delta, degree)
  polynomial_check_points(p, "p", finite = TRUE)
  if (any(p < 0 | p > 1)) stop("p must lie in [0,1].")
  if (delta == 0) return(qbeta(p, 2, 2))
  if (polynomial_cdf(0, delta, degree) != 0 ||
      polynomial_cdf(1, delta, degree) != 1)
    stop("Polynomial CDF endpoint check failed.")
  result <- numeric(length(p))
  result[p == 1] <- 1
  inside <- which(p > 0 & p < 1)
  if (length(inside)) {
    lower <- rep(0, length(inside))
    upper <- rep(1, length(inside))
    target <- p[inside]
    for (iteration in seq_len(55L)) {
      middle <- lower + (upper - lower) / 2
      below <- polynomial_cdf(middle, delta, degree) < target
      lower[below] <- middle[below]
      upper[!below] <- middle[!below]
    }
    result[inside] <- lower + (upper - lower) / 2
  }
  result
}

make_population <- function(family = "shape", rank_margin = .1,
                            copula_control = .9, copula_treated = .9,
                            treated_law = "continuous", mechanism = 2L) {
  if (!identical(family, "shape")) stop("This study requires family='shape'.")
  if (!identical(treated_law, "continuous"))
    stop("This study requires treated_law='continuous'.")
  if (!is.numeric(rank_margin) || length(rank_margin) != 1L ||
      !is.finite(rank_margin) || rank_margin <= 0 || rank_margin >= .5)
    stop("rank_margin must lie strictly between 0 and .5.")
  if (!is.numeric(copula_control) || length(copula_control) != 1L ||
      !is.numeric(copula_treated) || length(copula_treated) != 1L ||
      any(!is.finite(c(copula_control, copula_treated))) ||
      any(abs(c(copula_control, copula_treated)) >= 1))
    stop("Copula correlations must lie strictly between -1 and 1.")
  mechanism <- polynomial_check_parameters(0, mechanism)
  half_width <- qnorm(1 - rank_margin)
  p0 <- function(x) pnorm(x)
  q0 <- function(p) qnorm(p)
  p1 <- function(x) pnorm(x, mean = 3)
  q1 <- function(p) qnorm(p, mean = 3)
  density1 <- function(x) dnorm(x, mean = 3)
  theta0 <- function(x) x + 3
  shape_normalizer <- function(alternative, delta) {
    if (!is.character(alternative) || length(alternative) != 1L ||
        is.na(alternative) || !alternative %in% c("null", "polynomial_shape"))
      stop("alternative must be 'null' or 'polynomial_shape'.")
    polynomial_check_parameters(delta, mechanism)
    if (alternative == "null" && delta != 0)
      stop("The null requires delta=0.")
    list(factor = 1, numerator = NA_real_, denominator = NA_real_,
         numerator_error = 0, denominator_error = 0)
  }
  parameters <- list(family = family, rank_margin = rank_margin,
                     copula_control = copula_control,
                     copula_treated = copula_treated, scale = 1,
                     treated_coordinate_shape1 = 2, treated_coordinate_shape2 = 2,
                     treated_law = treated_law, mechanism = mechanism,
                     half_width = half_width)
  list(family = family, p0 = p0, q0 = q0, p1 = p1, q1 = q1,
       density1 = density1, theta0 = theta0, scale = 1,
       shape_normalizer = shape_normalizer, parameters = parameters)
}

# The two normal draws give Gaussian-copula ranks, each marginally uniform.
# Dependence is retained within subjects; the two treatment groups are independent.
paired_uniform_ranks <- function(size, correlation) {
  z0 <- rnorm(size)
  z1 <- correlation * z0 + sqrt(1 - correlation^2) * rnorm(size)
  ans <- cbind(pnorm(z0), pnorm(z1))
  if (any(ans <= 0 | ans >= 1))
    stop("A generated Gaussian rank rounded to an endpoint; record this failure.")
  ans
}

# Baseline treated outcomes are L*(2*V-1), V~Beta(2,2),
# L=qnorm(1-rank_margin); the frozen study uses rank_margin=.1.
# The untreated post law is its translate by 3. Under treatment only the post
# rank law changes, through the exact fixed polynomial density above.
generate_panel <- function(n, m, population, alternative = "null", delta = 0) {
  if (!is.numeric(n) || !is.numeric(m) || length(n) != 1L || length(m) != 1L ||
      anyNA(c(n, m)) || any(!is.finite(c(n, m))) || any(c(n, m) < 2) ||
      any(c(n, m) > .Machine$integer.max) || any(c(n, m) != floor(c(n, m))))
    stop("n and m must be integers >=2 within R's integer range.")
  pars <- population$parameters
  normalization <- population$shape_normalizer(alternative, delta)
  control_u <- paired_uniform_ranks(m, pars$copula_control)
  treated_u <- paired_uniform_ranks(n, pars$copula_treated)
  baseline_v <- qbeta(treated_u[, 1L], 2, 2)
  untreated_v <- qbeta(treated_u[, 2L], 2, 2)
  observed_v <- if (delta == 0) untreated_v else
    polynomial_quantile(treated_u[, 2L], delta, pars$mechanism)
  control <- cbind(population$q0(control_u[, 1L]),
                   population$q1(control_u[, 2L]))
  baseline <- pars$half_width * (2 * baseline_v - 1)
  untreated_post <- 3 + pars$half_width * (2 * untreated_v - 1)
  observed_post <- if (delta == 0) untreated_post else
    3 + pars$half_width * (2 * observed_v - 1)
  treated <- cbind(baseline, observed_post)
  colnames(control) <- colnames(treated) <- c("pre", "post")
  if (any(!is.finite(control)) || any(!is.finite(treated)))
    stop("Non-finite generated outcome; record this failure.")
  # These are ranks in the control marginal laws, not the polynomial's v scale.
  treated_ranks <- cbind(pnorm(baseline), pnorm(untreated_post, mean = 3))
  list(control = control, treated = treated, untreated_post = untreated_post,
       individual_effect = observed_post - untreated_post,
       treated_ranks = treated_ranks, treated_uniforms = treated_u,
       treated_support_coordinates = cbind(baseline_v, untreated_v),
       observed_support_coordinates = observed_v, parameters = pars,
       alternative = alternative, delta = delta,
       effect_normalization = normalization)
}
