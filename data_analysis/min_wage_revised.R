# Minimal statistical corrections to the supplied wage/ownership calculation.
# Response, groups, original multiscale kernel, Q=n*MMD^2, seed667 and the
# 100000-normal reference simulation are retained. The three changes are:
# (1) define one map value for each baseline wage, including ties;
# (2) include control-map uncertainty through the production covariance;
# (3) retain every positive production eigenvalue, without trace truncation.

# Integer empirical ranks avoid rounding ceil(m*(k/m)) above the integer k.
# At rank zero, the explicit endpoint convention returns the post-sample minimum.
compute_theta_transport<-function(U,V) {
  stopifnot(length(U)==length(V),all(is.finite(c(U,V))))
  theta<-function(x)sort(V)[pmax(1L,findInterval(x,sort(U)))]
  list(theta=theta,U_sorted=sort(U),mapped_sorted=theta(sort(U)))
}

compute_revised_wage_result<-function(control,treated,density_bandwidth,
  seed=667L,Nsim=100000L,kernel_sigmas=c(.5,1,2,4)) {
  m<-nrow(control);n<-nrow(treated)
  fit<-proposed_build_gram(control,treated,kernel_sigma=kernel_sigmas,
    density_bandwidth=density_bandwidth,representation='both')
  spectrum<-proposed_spectrum(fit$gram)
  # Production uses S=2nm/(n+m)*MMD^2 and reference 2*sum(lambda*chi1^2).
  # Multiplying both by (n+m)/(2m) gives the original Q=n*MMD^2 scale.
  Q<-n*fit$mmd_squared
  reference_weights<-(n+m)/m*spectrum$values
  set.seed(seed)
  reference<-crit_p_from_mixture(Q,reference_weights,alpha=.05,Nsim=Nsim)
  list(Q=Q,reference=reference,reference_weights=reference_weights,
    covariance_eigenvalues=spectrum$values,spectrum=spectrum,fit=fit,
    density_bandwidth=density_bandwidth,kernel_sigmas=kernel_sigmas,
    seed=seed,Nsim=Nsim,reference_weight_multiplier=(n+m)/m,
    inference_status='conditional continuous-reference calculation; applicability to recorded starting wages unverified')
}
