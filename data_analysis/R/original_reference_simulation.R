# Original reference simulation functions, copied without calculation changes.
simulate_weighted_chisq <- function(lambda, Nsim = 1e5, chunk = 5e4) {
  R <- length(lambda); if (!R) return(rep(0, Nsim))
  out <- numeric(Nsim); done <- 0
  while (done < Nsim) {
    b <- min(chunk, Nsim - done)
    Z <- matrix(rnorm(b * R), nrow = b, ncol = R)
    out[(done + 1):(done + b)] <- Z^2 %*% lambda
    done <- done + b
  }
  out
}
crit_p_from_mixture <- function(Q_obs, lambda, alpha = 0.05, Nsim = 1e5) {
  S <- simulate_weighted_chisq(lambda, Nsim = Nsim)
  crit <- as.numeric(quantile(S, probs = 1 - alpha, names = FALSE))
  pval <- mean(S >= Q_obs)
  se_p <- sqrt(pval * (1 - pval) / Nsim)
  list(crit = crit, pval = pval, se_p = se_p, S = S)
}

