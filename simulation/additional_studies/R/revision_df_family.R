# New competitors for the revision: quadratic forms of the difference of the
# observed and counterfactual empirical distribution functions
# (Proposition S.5.12 of the revised Supplement), all with the SAME paired panel,
# the SAME empirical map theta_hat (frozen proposed_transport) and a paired
# covariance estimate that includes the estimated-map (control) contribution.
#
#   energy      S = 2*omega*int (F_obs - F_cf)^2 dy            (W = Lebesgue)
#   cvm_normal  S = 2*omega*int (F_obs - F_cf)^2 dN(3,1)(y)    (W fixed, known control follow-up law)
#   cvm_obs     S = 2*omega*int (F_obs - F_cf)^2 dF_obs_hat(y) (classical plug-in weight; W random)
#   laplace     S = 2*omega*V^2 with the multiscale Laplace kernel
#               k(x,y) = mean_s exp(-|x-y|/s), s in (0.5,1,2,4) control-SD units,
#               = 2*omega*||T F_diff||_H^2 (Proposition S.5.12(d)).
#
# omega = n*m/(n+m). Features (Proposition S.5.12):
#   psi_i(t) = 1{Y1*_i <= t} - 1{theta_hat(Y0*_i) <= t}
#   e_j(t)   = r_hat(t) * [1{theta_hat(Y0_j) <= t} - 1{Y1_j <= t}],
#   r_hat    = h_hat / p1_hat, h_hat the UNTRUNCATED triangular treated
#              follow-up density (bandwidth b_n), p1_hat the floored control
#              follow-up density of Section 3.4 (bandwidth b_m, floor 1/m).
# Covariance  C_hat = (1-g) n^-1 sum (psi_i-psibar)(x)(psi_i-psibar)
#                   + g m^-1 sum (e_j-ebar)(x)(e_j-ebar),   g = n/(n+m),
# as an operator on L2(W); for the Laplace statistic the covariance of T psi, T e.
#
# Reference law. The fitted law 2*sum_k lambda_k chi2_1 with ALL positive
# eigenvalues of C_hat (or T C_hat T*) is the law of 2*||Z||^2 (or 2*||T Z||^2)
# for the Gaussian element Z = sum_i N_i v_i + sum_j N'_j u_j with n+m
# independent standard normal multipliers on the centered scaled features
# (the same identity as Section S.5.7 of the Supplement). We draw Z directly:
# Z(t) = A(t) + r_hat(t) B(t), where A and B are step functions whose jumps
# sit at the sample points. Its L2(W) norm is then EXACT given the integrals of
# r_hat and r_hat^2 over the elementary intervals, which are computed by the
# trapezoid rule on a fine grid (convergence checked in tests). No eigen-
# decomposition, no truncation and no observation resampling are used.
# The Laplace norm uses ||T f||^2 = mean_s{(2/s) int f^2 - s^-2 int int f f k_s}:
# the first term exactly, the smooth double integral from exact cell integrals
# of f on a uniform grid of `laplace_cells` cells (convergence checked in tests).
#
# One Gaussian draw of Z serves all four statistics (as the frozen comparators
# share one Gaussian draw among cdf, qte and cdf_l2). The caller sets the RNG
# stream. Draw d uses the (n+m) normals with indices (d-1)(n+m)+1..d(n+m), so
# results do not depend on the chunk size.

revision_df_methods <- function() c("energy","cvm_obs","cvm_normal","laplace")

revision_df_method_info <- function() data.frame(
  method=revision_df_methods(),
  label=c("Energy distance (W = Lebesgue)",
          "Cramer-von Mises, plug-in weight dF_obs (classical)",
          "Cramer-von Mises, fixed weight N(3,1)",
          "Laplace kernel (widths 0.5,1,2,4)"),
  weight=c("Lebesgue measure","empirical observed follow-up law (random)",
           "N(3,1) density (known control follow-up law)","Lebesgue measure via T of Prop. S.5.12(d)"),
  covered_by_proposition_S512=c("yes","no: W must be a fixed measure; plug-in weight is outside the literal statement",
    "yes","yes, via Prop. S.5.12(b)-(d); the multiscale average of four Laplace kernels by linearity of T"),
  stringsAsFactors=FALSE)

# Exact triangular kernel density, sum_j (1-|t-x_j|/b)_+ /(N b), by cumulative
# sums over the sorted sample (same estimator as frozen proposed_density).
revision_tri_density <- function(x_sorted,t,bandwidth) {
  if (!is.numeric(bandwidth)||length(bandwidth)!=1L||!is.finite(bandwidth)||bandwidth<=0)
    stop("bandwidth must be one positive number.")
  N <- length(x_sorted)
  cs <- c(0,cumsum(x_sorted))
  i0 <- findInterval(t-bandwidth,x_sorted)                  # x <= t-b
  i1 <- findInterval(t,x_sorted)                            # x <= t
  i2 <- findInterval(t+bandwidth,x_sorted,left.open=TRUE)   # x <  t+b
  cl <- i1-i0; sl <- cs[i1+1L]-cs[i0+1L]
  cr <- i2-i1; sr <- cs[i2+1L]-cs[i1+1L]
  value <- ((cl-(cl*t-sl)/bandwidth)+(cr-(sr-cr*t)/bandwidth))/(N*bandwidth)
  value[value<0] <- 0
  value
}

# Column-wise step-function levels on the elementary intervals [e_k,e_{k+1}).
# pos: jump positions (1..K+1, K+1 = no effect); coef: jumps x draws.
revision_levels <- function(pos,coef,K) {
  coef <- as.matrix(coef)
  keep <- pos<=K
  out <- matrix(0,K,ncol(coef))
  if (any(keep)) {
    s <- rowsum(coef[keep,,drop=FALSE],pos[keep],reorder=TRUE)
    out[as.integer(rownames(s)),] <- s
  }
  if (K>1L) for (d in seq_len(ncol(out))) out[,d] <- cumsum(out[,d])
  out
}

# Exact cell double integrals of the Laplace kernel exp(-|y-y'|/s) on a
# uniform grid of width h (Toeplitz in the cell lag).
revision_laplace_cell_matrix <- function(G,h,sigma) {
  lag <- 0:(G-1L)
  K <- matrix(0,G,G)
  for (s in sigma) {
    a <- -expm1(-h/s)                         # 1-exp(-h/s)
    v <- c(2*s*(h+s*expm1(-h/s)),            # same cell
           s^2*exp(-(lag[-1L]-1)*h/s)*a^2)   # cells |g-g'| apart
    K <- K+(1/(length(sigma)*s^2))*stats::toeplitz(v)
  }
  K/h^2
}

revision_laplace_kernel <- function(a,b,sigma) {
  d <- abs(outer(a,b,"-"))
  Reduce(`+`,lapply(sigma,function(s) exp(-d/s)))/length(sigma)
}

# Shared construction: map, breakpoints, densities and integrals.
revision_df_setup <- function(control,treated,control_density_bandwidth,
                              treated_density_bandwidth,laplace_sigma=c(.5,1,2,4),
                              laplace_cells=400L,quadrature_nodes=2000L,
                              normal_mean=3,normal_sd=1) {
  proposed_check_pairs(control,"control"); proposed_check_pairs(treated,"treated")
  n <- nrow(treated); m <- nrow(control)
  gamma <- n/(n+m); omega <- n*m/(n+m)
  bn <- treated_density_bandwidth; bm <- control_density_bandwidth
  x <- treated[,1L]; y1 <- treated[,2L]
  thx <- proposed_transport(control,x)          # theta_hat(Y0*_i), frozen map
  thc <- proposed_transport(control,control[,1L]) # theta_hat(Y0_j)
  c1 <- control[,2L]
  y1s <- sort(y1); c1s <- sort(c1)
  lo <- min(y1,thx,y1s[1L]-bn); hi <- max(y1,thx,y1s[n]+bn)
  if (!(hi>lo)) stop("Degenerate threshold support.")
  G <- as.integer(laplace_cells)
  cells <- seq(lo,hi,length.out=G+1L)
  inside <- function(v) v[v>=lo&v<=hi]
  e <- sort(unique(c(y1,thx,inside(thc),inside(c1),cells)))
  K <- length(e)-1L
  len <- diff(e)
  pos <- function(v) { p <- findInterval(v,e); p[p==0L] <- 1L; p }
  pos_y1 <- pos(y1); pos_thx <- pos(thx); pos_thc <- pos(thc); pos_c1 <- pos(c1)
  # Densities and integrals of r_hat on a fine union grid.
  fine <- seq(y1s[1L]-bn,y1s[n]+bn,length.out=as.integer(quadrature_nodes))
  U <- sort(unique(c(e,fine[fine>=lo&fine<=hi])))
  h_U <- revision_tri_density(y1s,U,bn)                     # no lower truncation
  p_raw <- revision_tri_density(c1s,U,bm)
  p_U <- pmax(1/m,p_raw)
  r_U <- h_U/p_U
  w_U <- stats::dnorm(U,normal_mean,normal_sd)
  dU <- diff(U)
  cumtrap <- function(f) c(0,cumsum(dU*(f[-1L]+f[-length(f)])/2))
  ie <- match(e,U)
  R1leb <- diff(cumtrap(r_U)[ie]); R2leb <- diff(cumtrap(r_U^2)[ie])
  R1nrm <- diff(cumtrap(r_U*w_U)[ie]); R2nrm <- diff(cumtrap(r_U^2*w_U)[ie])
  Wnrm <- diff(stats::pnorm(e,normal_mean,normal_sd))
  # Atoms of dF_obs_hat sit at left endpoints of elementary intervals.
  atoms <- tabulate(pos_y1,K)/n
  r_e <- r_U[ie[seq_len(K)]]
  obs_rows <- which(atoms>0)
  cell_of <- pmin(G,pmax(1L,findInterval(e[seq_len(K)],cells)))
  h <- (hi-lo)/G
  support <- h_U>0
  list(n=n,m=m,gamma=gamma,omega=omega,x=x,y1=y1,thx=thx,thc=thc,c1=c1,
       e=e,K=K,len=len,pos_y1=pos_y1,pos_thx=pos_thx,pos_thc=pos_thc,pos_c1=pos_c1,
       R1leb=R1leb,R2leb=R2leb,R1nrm=R1nrm,R2nrm=R2nrm,Wnrm=Wnrm,
       atoms=atoms,obs_rows=obs_rows,r_obs=r_e[obs_rows],atoms_obs=atoms[obs_rows],
       cell_of=cell_of,G=G,h=h,cells=cells,laplace_sigma=laplace_sigma,
       laplace_matrix=revision_laplace_cell_matrix(G,h,laplace_sigma),
       laplace_cbar=mean(2/laplace_sigma),
       min_density=if (any(support)) min(p_U[support]) else NA_real_,
       density_floor_fraction=if (any(support)) mean(p_raw[support]<=1/m) else NA_real_,
       min_treated_density=if (any(support)) min(h_U[support]) else NA_real_,
       quadrature_points=length(U),bn=bn,bm=bm)
}

# Squared norms of step-function pairs (A,B) on the elementary intervals.
revision_norms <- function(s,A,B) {
  A <- as.matrix(A); B <- as.matrix(B)
  leb <- colSums(A*A*s$len)+2*colSums(A*B*s$R1leb)+colSums(B*B*s$R2leb)
  nrm <- colSums(A*A*s$Wnrm)+2*colSums(A*B*s$R1nrm)+colSums(B*B*s$R2nrm)
  Zobs <- A[s$obs_rows,,drop=FALSE]+s$r_obs*B[s$obs_rows,,drop=FALSE]
  obs <- colSums(Zobs*Zobs*s$atoms_obs)
  cellint <- rowsum(A*s$len+B*s$R1leb,s$cell_of,reorder=TRUE)
  M <- matrix(0,s$G,ncol(A)); M[as.integer(rownames(cellint)),] <- cellint
  lap <- s$laplace_cbar*leb-colSums(M*(s$laplace_matrix%*%M))
  list(energy=leb,cvm_normal=nrm,cvm_obs=obs,laplace=lap)
}

revision_df_family_tests <- function(control,treated,alpha=.05,reference_draws=4999L,
                                     control_density_bandwidth,treated_density_bandwidth,
                                     laplace_sigma=c(.5,1,2,4),laplace_cells=400L,
                                     quadrature_nodes=2000L,draw_chunk=250L,
                                     return_draws=FALSE) {
  comparison_check_alpha(alpha); comparison_check_draws(reference_draws)
  reference_draws <- as.integer(reference_draws)
  s <- revision_df_setup(control,treated,control_density_bandwidth,
                         treated_density_bandwidth,laplace_sigma,laplace_cells,
                         quadrature_nodes)
  n <- s$n; m <- s$m; K <- s$K
  # Observed difference F_obs - F_cf = mean_i psi_i and its exact norms.
  ones_n <- rep(1/n,n)
  Fdiff <- revision_levels(c(s$pos_y1,s$pos_thx),c(ones_n,-ones_n),K)
  zeroB <- matrix(0,K,1L)
  stat_norms <- revision_norms(s,Fdiff,zeroB)
  # Laplace statistic exactly from kernel evaluations (V-statistic with diagonal).
  ktt <- revision_laplace_kernel(s$thx,s$thx,laplace_sigma)
  kto <- revision_laplace_kernel(s$thx,s$y1,laplace_sigma)
  koo <- revision_laplace_kernel(s$y1,s$y1,laplace_sigma)
  laplace_v2 <- max(0,mean(ktt)-2*mean(kto)+mean(koo))
  squared <- list(energy=stat_norms$energy,cvm_obs=stat_norms$cvm_obs,
                  cvm_normal=stat_norms$cvm_normal,laplace=laplace_v2)
  statistic <- lapply(squared,function(v) 2*s$omega*v)
  # Exact treated and control traces (L2 norms); interval cover counts.
  lo_t <- pmin(s$pos_y1,s$pos_thx); hi_t <- pmax(s$pos_y1,s$pos_thx)
  cover_t <- revision_levels(c(lo_t,hi_t),c(rep(1,n),rep(-1,n)),K)
  lo_c <- pmin(s$pos_thc,s$pos_c1); hi_c <- pmax(s$pos_thc,s$pos_c1)
  cover_c <- revision_levels(c(lo_c,hi_c),c(rep(1,m),rep(-1,m)),K)
  Gbar <- revision_levels(c(s$pos_thc,s$pos_c1),c(rep(1/m,m),rep(-1/m,m)),K)
  ebar_norms <- revision_norms(s,matrix(0,K,1L),Gbar)
  obs_cover <- function(cover) sum(cover[s$obs_rows]*s$atoms_obs)
  treated_trace <- (1-s$gamma)*c(
    energy=sum(cover_t*s$len)/n-squared$energy,
    cvm_obs=obs_cover(cover_t)/n-squared$cvm_obs,
    cvm_normal=sum(cover_t*s$Wnrm)/n-squared$cvm_normal,
    laplace=mean(2-2*diag(kto))-laplace_v2)
  control_trace <- s$gamma*c(
    energy=sum(cover_c*s$R2leb)/m-ebar_norms$energy,
    cvm_obs=sum(cover_c[s$obs_rows]*s$r_obs^2*s$atoms_obs)/m-ebar_norms$cvm_obs,
    cvm_normal=sum(cover_c*s$R2nrm)/m-ebar_norms$cvm_normal,
    laplace=NA_real_)
  # Gaussian reference: 2*||Z||^2, Z with covariance C_hat (all eigenvalues).
  draws <- lapply(stats::setNames(nm=revision_df_methods()),function(x) numeric(reference_draws))
  ct <- sqrt((1-s$gamma)/n); cc <- sqrt(s$gamma/m)
  pos_t <- c(s$pos_y1,s$pos_thx); pos_c <- c(s$pos_thc,s$pos_c1)
  chunk <- max(1L,as.integer(draw_chunk))
  for (start in seq.int(1L,reference_draws,by=chunk)) {
    end <- min(reference_draws,start+chunk-1L); b <- end-start+1L
    N <- matrix(stats::rnorm((n+m)*b),n+m,b)
    gt <- N[seq_len(n),,drop=FALSE]; gc <- N[n+seq_len(m),,drop=FALSE]
    a <- ct*sweep(gt,2L,colMeans(gt),"-")
    bb <- cc*sweep(gc,2L,colMeans(gc),"-")
    A <- revision_levels(pos_t,rbind(a,-a),K)
    B <- revision_levels(pos_c,rbind(bb,-bb),K)
    norms <- revision_norms(s,A,B)
    for (method in names(draws)) draws[[method]][start:end] <- 2*norms[[method]]
  }
  control_trace["laplace"] <- mean(draws$laplace)/2-treated_trace["laplace"]
  # Prop. S.5.12(d) identity check: ||T F_diff||^2 from the representation.
  representation_gap <- stat_norms$laplace-laplace_v2
  results <- list()
  for (method in revision_df_methods()) {
    total <- treated_trace[[method]]+control_trace[[method]]
    value <- comparison_mc_result(statistic[[method]],draws[[method]],alpha)
    degenerate <- all(draws[[method]]<=0)
    value$inference_status <- if (degenerate) "unavailable_zero_covariance" else "available"
    if (degenerate) {
      value$pvalue <- value$critical <- value$monte_carlo_pvalue_se <- NA_real_
      value$reject <- NA
    }
    value$squared_discrepancy <- squared[[method]]
    value$diagnostics <- list(n=n,m=m,gaussian_draws=reference_draws,
      min_density=s$min_density,min_treated_density=s$min_treated_density,
      density_floor_fraction=s$density_floor_fraction,
      treated_trace=treated_trace[[method]],control_trace=control_trace[[method]],
      trace=total,trace_mc=mean(draws[[method]])/2,
      degenerate_covariance=degenerate,negative_eigen_errors=0L,
      grid_intervals=K,laplace_cells=s$G,quadrature_points=s$quadrature_points,
      statistic_representation_gap=if (method=="laplace") representation_gap else NA_real_,
      rank_zero_count=sum(proposed_ecdf_at(control[,1L],s$x)==0),
      rank_one_count=sum(proposed_ecdf_at(control[,1L],s$x)==1))
    if (return_draws) value$reference_statistics <- draws[[method]]
    results[[method]] <- value
  }
  results$setup <- if (return_draws) s else NULL
  results
}
