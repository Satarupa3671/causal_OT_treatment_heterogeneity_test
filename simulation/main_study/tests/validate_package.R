#!/usr/bin/env Rscript
# Portable exact checks; no selection of examples or methods from their power.
script <- grep("^--file=",commandArgs(FALSE),value=TRUE)
if (!length(script)) stop("Run using Rscript tests/validate_package.R.")
script_path <- sub("^--file=","",script[1L])
if (!file.exists(script_path)) script_path <- gsub("~+~"," ",script_path,fixed=TRUE)
root <- dirname(dirname(normalizePath(script_path,mustWork=TRUE)))
for (f in c("proposed_test.R","comparators.R","dgp.R","design.R","runner.R"))
  source(file.path(root,"R",f))
# Exact integrals certify mean preservation and the intended first changed moment.
L <- qnorm(.9)
for (degree in 2:4) for (t in c(0,.25,.5,.75)) {
  delta <- c(`2`=4,`3`=1,`4`=6)[as.character(degree)]*t
  mass <- integrate(function(v) polynomial_density(v,delta,degree),0,1)$value
  moments <- sapply(1:4,function(k) integrate(function(v)
    (L*(2*v-1))^k*polynomial_density(v,delta,degree),0,1)$value)
  stopifnot(abs(mass-1)<1e-10,abs(moments[1])<1e-10)
  expected_var <- L^2/5 + if(degree==2) 2*delta*L^2/35 else 0
  stopifnot(abs(moments[2]-expected_var)<1e-10)
  expected_third <- if(degree==3) 2*delta*L^3/105 else 0
  stopifnot(abs(moments[3]-expected_third)<1e-10)
  if(degree==4) stopifnot(abs(moments[4]-(3*L^4/35+8*delta*L^4/1155))<1e-10)
  probs <- c(0,seq(.0001,.9999,length.out=101),1)
  v <- polynomial_quantile(probs,delta,degree)
  stopifnot(max(abs(polynomial_cdf(v,delta,degree)-probs))<1e-11)
  grid <- seq(.001,.999,length.out=1001)
  stopifnot(all(polynomial_density(grid,delta,degree)/dbeta(grid,2,2)>=1-t-1e-12))
}
pop <- make_population(mechanism=4L)
set.seed(81);a <- generate_panel(40L,80L,pop,"null",0);seed <- .Random.seed
set.seed(81);b <- generate_panel(40L,80L,pop,"polynomial_shape",0)
stopifnot(identical(a$treated,b$treated),identical(seed,.Random.seed),
          all(a$treated_ranks>.1&a$treated_ranks<.9))
# Recheck the exact-zero restriction and the finite-grid quadratic reference.
u <- c(.1,.3,.7,.9)
z <- proposed_test(cbind(u,u),matrix(.5,6L,2L),density_bandwidth=.5,null_draws=99L)
stopifnot(z$statistic>0,is.na(z$pvalue),is.na(z$reject))
set.seed(82);g <- c(2,1,.5)*matrix(rnorm(3L*19L),nrow=3L)
set.seed(82);r <- comparison_gaussian_reference(diag(c(4,1,.25)),19L,c(1L,2L),c(2L,3L),c(1,1,1))
stopifnot(identical(r$cdf_l2,colMeans(g[1:2,,drop=FALSE]^2)))
for(name in c("confirm","explore","smoke")) {
  config <- make_design(name)
  expected <- c(confirm=216L,explore=72L,smoke=6L)[name]
  stopifnot(nrow(config$design)==expected,!anyDuplicated(config$design$cell_id))
  for(i in seq_len(nrow(config$design))) {
    applicable <- simulation_applicable(config$design[i,])
    stopifnot(all(applicable[c("proposed","cdf","qte","did","cdf_l2")]),!applicable["omit_control"])
  }
}
stopifnot(make_design("confirm")$settings$master_seed != make_design("explore")$settings$master_seed)
cat("PASS: polynomial laws, exact moments, null, covariance guard, quadratic reference, fixed design and independent phase seeds.\n")
