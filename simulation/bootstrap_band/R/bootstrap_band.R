# Bootstrap uniform confidence band for the quantile treatment effect (QTE)
# under Changes-in-Changes, used as a test of no distributional effect.
# Source R/frozen_proposed_test.R and R/frozen_comparators.R first.
#
# QTE process on tau = (2:38)/40 (the levels of the existing "qte" competitor):
#   Delta(tau) = Q1(treated post, tau) - Q1(transported, tau),
#   transported = proposed_transport(control, treated baseline),
# with Q1 the type-1 empirical quantile comparison_quantile_type1().
#
# Empirical (nonparametric) bootstrap with B draws. Each draw resamples the n
# treated PAIRS and, independently, the m control PAIRS with replacement, so
# both outcomes of a unit stay together. The map is re-estimated in every draw.
#
# boot_ks  (studentized Kolmogorov-Smirnov band; Melly and Santangelo, 2015,
#           eq. 15 and Theorem 10):
#   sigma(tau) = IQR_b{Delta*_b(tau)} / (qnorm(.75) - qnorm(.25)),
#   T          = max_tau |Delta(tau)| / sigma(tau),
#   T*_b       = max_tau |Delta*_b(tau) - Delta(tau)| / sigma(tau).
#   Reject iff p = (1 + #{T*_b >= T}) / (B + 1) <= alpha, which is the event
#   that zero lies outside the band Delta(tau) -/+ c sigma(tau) at some tau,
#   c being the order-statistic critical value of the T*_b.
#   Levels with sigma(tau) = 0 are excluded and counted. If every level is
#   excluded, inference is unavailable (NA), never a nonrejection.
# boot_cvm (unstudentized Cramer-von Mises type):
#   S = mean_tau Delta(tau)^2 against S*_b = mean_tau (Delta*_b - Delta)^2,
#   with the same p-value rule. If every S*_b is exactly zero, inference is
#   unavailable.
#
# The caller sets the random-number stream before calling boot_band_test().
# The IQR uses stats::quantile type 7 (the default of stats::IQR).

boot_band_probs <- function() (2:38)/40

# Order-statistic indices used by comparison_quantile_type1() for a sample of
# the given size: the same snapping rule, so Q1(x, p) = sort(x)[index].
boot_type1_index <- function(size,probs) {
  ranks <- size*probs
  nearest <- round(ranks)
  snap <- abs(ranks-nearest)<=8*.Machine$double.eps*pmax(1,abs(ranks))
  ranks[snap] <- nearest[snap]
  as.integer(pmax(1,pmin(size,ceiling(ranks))))
}

# Observed QTE process, computed exactly as the existing qte competitor does.
boot_qte_process <- function(control,treated,probs=boot_band_probs()) {
  transported <- proposed_transport(control,treated[,1L])
  comparison_quantile_type1(treated[,2L],probs)-
    comparison_quantile_type1(transported,probs)
}

# Precomputed orderings for the fast bootstrap.
boot_prepare <- function(control,treated,probs=boot_band_probs()) {
  proposed_check_pairs(control,"control")
  proposed_check_pairs(treated,"treated")
  n <- nrow(treated); m <- nrow(control)
  o_tb <- order(treated[,1L]); o_tp <- order(treated[,2L])
  o_cb <- order(control[,1L]); o_cp <- order(control[,2L])
  list(n=n,m=m,k=boot_type1_index(n,probs),
       o_tb=o_tb,s_tb=treated[o_tb,1L],o_tp=o_tp,s_tp=treated[o_tp,2L],
       o_cb=o_cb,s_cb=control[o_cb,1L],o_cp=o_cp,s_cp=control[o_cp,2L])
}

# QTE process of one resampled panel, from the resampling multiplicities.
# With unit multiplicities w (treated) and v (control), the j-th order
# statistic of a resampled coordinate is the first sorted original value whose
# cumulative multiplicity reaches j. Because the empirical map is
# nondecreasing, the type-1 quantile of the transported sample equals the map
# applied to the type-1 quantile of the treated baseline sample. This gives
# exactly the numbers of the direct computation (checked in the tests).
boot_qte_from_weights <- function(prep,w,v) {
  cw_tb <- cumsum(w[prep$o_tb]); cw_tp <- cumsum(w[prep$o_tp])
  cv_cb <- cumsum(v[prep$o_cb]); cv_cp <- cumsum(v[prep$o_cp])
  q_post <- prep$s_tp[findInterval(prep$k-1L,cw_tp)+1L]
  q_base <- prep$s_tb[findInterval(prep$k-1L,cw_tb)+1L]
  position <- findInterval(q_base,prep$s_cb)
  count <- numeric(length(position))
  count[position>0L] <- cv_cb[position[position>0L]]
  q_transported <- prep$s_cp[findInterval(pmax(1,count)-1,cv_cp)+1L]
  q_post-q_transported
}

# Bootstrap draws of the QTE process (B x levels). Draw b takes the treated
# indices sample.int(n,n,TRUE) and then the control indices sample.int(m,m,TRUE).
boot_draws <- function(control,treated,B,probs=boot_band_probs(),method=c("fast","direct")) {
  method <- match.arg(method)
  n <- nrow(treated); m <- nrow(control)
  out <- matrix(NA_real_,B,length(probs))
  if (method=="fast") prep <- boot_prepare(control,treated,probs)
  for (b in seq_len(B)) {
    it <- sample.int(n,n,replace=TRUE)
    ic <- sample.int(m,m,replace=TRUE)
    out[b,] <- if (method=="fast")
      boot_qte_from_weights(prep,tabulate(it,n),tabulate(ic,m)) else
      boot_qte_process(control[ic,,drop=FALSE],treated[it,,drop=FALSE],probs)
  }
  out
}

boot_band_test <- function(control,treated,B=999L,alpha=.05,probs=boot_band_probs(),
                           method=c("fast","direct")) {
  method <- match.arg(method)
  comparison_check_alpha(alpha)
  if (!is.numeric(B)||length(B)!=1L||!is.finite(B)||B<1||B!=floor(B))
    stop("B must be a positive integer.")
  delta <- boot_qte_process(control,treated,probs)
  draws <- boot_draws(control,treated,as.integer(B),probs,method)
  centered <- sweep(draws,2L,delta,"-")
  iqr <- apply(draws,2L,stats::quantile,probs=c(.25,.75),names=FALSE,type=7)
  sigma <- (iqr[2L,]-iqr[1L,])/(stats::qnorm(.75)-stats::qnorm(.25))
  active <- sigma>0
  ks <- if (any(active)) {
    statistic <- max(abs(delta[active])/sigma[active])
    reference <- apply(abs(centered[,active,drop=FALSE])/
                         rep(sigma[active],each=nrow(centered)),1L,max)
    comparison_mc_result(statistic,reference,alpha)
  } else list(statistic=NA_real_,pvalue=NA_real_,critical=NA_real_,reject=NA,
              exceedances=NA_real_)
  cvm_reference <- rowMeans(centered^2)
  cvm <- if (any(cvm_reference>0))
    comparison_mc_result(mean(delta^2),cvm_reference,alpha) else
    list(statistic=mean(delta^2),pvalue=NA_real_,critical=NA_real_,reject=NA,
         exceedances=NA_real_)
  list(delta=delta,sigma=sigma,
       ks=ks[c("statistic","pvalue","critical","reject","exceedances")],
       cvm=cvm[c("statistic","pvalue","critical","reject","exceedances")],
       sigma_zero_count=sum(!active),
       sigma_min=if (any(active)) min(sigma[active]) else NA_real_,
       sigma_max=if (any(active)) max(sigma[active]) else NA_real_,
       ks_status=if (any(active)) "ok" else "unavailable_zero_bootstrap_spread",
       cvm_status=if (any(cvm_reference>0)) "ok" else "unavailable_zero_bootstrap_spread",
       B=as.integer(B))
}
