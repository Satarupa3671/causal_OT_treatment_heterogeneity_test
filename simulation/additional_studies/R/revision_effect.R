# Section 3.7 procedures (Theorems 3.11-3.12, Proposition S.5.19, computational
# formulas of Section S.5.7) for the proposed multiscale Gaussian-kernel test.
# The fit is the frozen proposed_build_gram() output (reduced representation).

# Inference of proposed_test() from an existing fit: identical arithmetic and
# identical use of the random stream (verified in tests/validate_package.R).
revision_fitted_test <- function(fit,alpha=.05,null_draws=4999L) {
  null_draws <- as.integer(null_draws)
  spectrum <- proposed_spectrum(fit$gram)
  simulated_null <- proposed_null_draws(spectrum$values,null_draws)
  exceedances <- sum(simulated_null>=fit$statistic)
  pvalue <- (1+exceedances)/(null_draws+1)
  critical_index <- null_draws+1-floor(alpha*(null_draws+1))
  critical <- if (critical_index>null_draws) Inf else
    sort(simulated_null,partial=critical_index)[critical_index]
  degenerate <- !length(spectrum$values)
  if (degenerate) pvalue <- critical <- NA_real_
  list(statistic=fit$statistic,pvalue=pvalue,critical=critical,reject=pvalue<=alpha,
       inference_status=if (degenerate) "unavailable_zero_covariance" else "available",
       exceedances=exceedances,null_statistics=simulated_null,eigenvalues=spectrum$values,
       spectrum=spectrum,null_draws=null_draws)
}

# Interval for T^{1/2} and simultaneous band for the witness function.
# omega = nm/(n+m); S = 2*omega*V^2.
#   sigma_hat^2 = [(1-g) n^-1 ||H_n K 1||^2 + g m^-1 ||H_m C' 1||^2] / (1'K1)
#   Wald interval V +- z sigma_hat/sqrt(omega); reported lower endpoint
#   max(0, V - z sigma_hat/sqrt(omega)) if the test rejects, else 0 (Prop. S.5.19(i));
#   triangle interval [max(0,V-t_a), V+t_a], t_a = sqrt(c_hat/(2 omega)) (Prop. S.5.19(ii)).
#   Band f_nm(y) +- c_Y/sqrt(omega), c_Y the ceil((1-a)(B+1))-th smallest of
#   B draws of max_y |Z_hat(y)|, Z_hat = sum_i N_i v_i^F + sum_j N'_j v_j^G (all
#   eigenvalues retained). The control sum is drawn in the exactly equivalent
#   reduced form (1/n) D_y R' N'' with W_c' W_c = R'R (frozen QR reduction).
revision_effect_from_fit <- function(fit,treated,kernel_sigma,eval_grid,test,
                                     alpha=.05,band_draws=4999L,draw_chunk=500L,
                                     return_draws=FALSE) {
  n <- fit$n; m <- fit$m; gamma <- n/(n+m); omega <- n*m/(n+m)
  z <- stats::qnorm(1-alpha/2)
  K <- fit$treated_gram
  K1 <- rowSums(K)
  total <- sum(K1)
  V2 <- fit$mmd_squared; V <- sqrt(V2)
  Cfg1 <- as.vector(fit$weights%*%colSums(fit$cross_derivative))/n   # C^(FG)' 1
  treated_part <- (1-gamma)/n*sum((K1-mean(K1))^2)
  control_part <- gamma/m*sum((Cfg1-mean(Cfg1))^2)
  sigma2 <- if (total>0) (treated_part+control_part)/total else 0
  sigma <- sqrt(max(0,sigma2))
  half <- z*sigma/sqrt(omega)
  wald <- c(V-half,V+half)
  reject <- isTRUE(test$reject)
  reported <- c(if (reject) max(0,V-half) else 0,V+half)
  t_alpha <- if (is.finite(test$critical)) sqrt(test$critical/(2*omega)) else NA_real_
  triangle <- c(max(0,V-t_alpha),V+t_alpha)
  # Band on the evaluation grid.
  transported <- fit$transported; observed <- treated[,2L]
  Xi <- proposed_gaussian(eval_grid,transported,kernel_sigma)-
        proposed_gaussian(eval_grid,observed,kernel_sigma)       # xi_i(y), J x n
  witness <- -rowMeans(Xi)                                         # f_nm(y)
  Xc <- sqrt((1-gamma)/n)*(Xi-rowMeans(Xi))
  D <- proposed_gaussian(eval_grid,transported,kernel_sigma,"second") # d_2 k(y,theta_i)
  Rt <- fit$reduced_weights                                        # r x n
  Cc <- sqrt(gamma/m)/n*(D%*%t(Rt))                                # J x r
  basis <- cbind(Xc,Cc); width <- ncol(basis)
  band_draws <- as.integer(band_draws)
  sup <- numeric(band_draws)
  for (start in seq.int(1L,band_draws,by=draw_chunk)) {
    end <- min(band_draws,start+draw_chunk-1L); b <- end-start+1L
    Nn <- matrix(stats::rnorm(width*b),width,b)
    Zy <- basis%*%Nn
    sup[start:end] <- apply(abs(Zy),2L,max)
  }
  index <- band_draws+1-floor(alpha*(band_draws+1))
  band_critical <- if (index>band_draws) Inf else sort(sup,partial=index)[index]
  band_half <- band_critical/sqrt(omega)
  pointwise_sd <- sqrt(rowSums(basis^2))
  out <- list(V=V,V2=V2,sigma_hat=sigma,sigma2_treated_component=if (total>0) treated_part/total else NA_real_,
       sigma2_control_component=if (total>0) control_part/total else NA_real_,
       omega=omega,z=z,wald_lower=wald[1L],wald_upper=wald[2L],
       reported_lower=reported[1L],reported_upper=reported[2L],
       triangle_lower=triangle[1L],triangle_upper=triangle[2L],
       band_critical=band_critical,band_halfwidth=band_half,witness=witness,
       band_lower=witness-band_half,band_upper=witness+band_half,
       band_excludes_zero=any(abs(witness)>band_half),
       sup_scaled_witness=sqrt(omega)*max(abs(witness)),
       band_pvalue=(1+sum(sup>=sqrt(omega)*max(abs(witness))))/(band_draws+1),
       pointwise_sd=pointwise_sd,eval_grid=eval_grid,band_draws=band_draws)
  if (return_draws) out$sup_draws <- sup
  out
}

# Gauss-Legendre nodes and weights on [0,1] (Golub-Welsch, base R).
revision_gauss_legendre <- function(k) {
  j <- seq_len(k-1L); b <- j/sqrt(4*j^2-1)
  J <- matrix(0,k,k); J[cbind(j,j+1L)] <- b; J[cbind(j+1L,j)] <- b
  e <- eigen(J,symmetric=TRUE)
  o <- order(e$values)
  list(nodes=(e$values[o]+1)/2,weights=e$vectors[1L,o]^2)
}

# Population truth under the design: theta0(Y0*) ~ 3+L(2V-1), V~Beta(2,2);
# Y1* ~ 3+L(2V'-1), V' with density polynomial_density(.,delta,mechanism).
#   f0(y) = E k(y,Y1*) - E k(y,theta0(Y0*)) = int k(y,3+L(2v-1)) {p_delta(v)-b(v)} dv
#   T     = ||f0||_H^2 = int int k(3+L(2v-1),3+L(2v'-1)) g(v) g(v') dv dv',
#   g = p_delta - b. Gauss-Legendre in v on [0,1] (polynomial times a smooth kernel).
revision_truth <- function(mechanism,delta,kernel_sigma,eval_grid,nodes=200L,
                           rank_margin=.1) {
  L <- stats::qnorm(1-rank_margin)
  gl <- revision_gauss_legendre(nodes)
  v <- gl$nodes; w <- gl$weights
  g <- if (delta==0) numeric(length(v)) else
    polynomial_density(v,delta,mechanism)-stats::dbeta(v,2,2)
  y <- 3+L*(2*v-1)
  f0 <- as.vector(proposed_gaussian(eval_grid,y,kernel_sigma)%*%(w*g))
  T <- if (delta==0) 0 else sum((w*g)*(proposed_gaussian(y,y,kernel_sigma)%*%(w*g)))
  list(f0=f0,T=max(0,T),sqrtT=sqrt(max(0,T)),nodes=nodes)
}
