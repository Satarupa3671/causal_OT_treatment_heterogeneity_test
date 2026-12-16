#!/usr/bin/env Rscript
# Mathematical and reproducibility checks; no tuning against observed power.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
package_root <- dirname(dirname(normalizePath(script,mustWork=TRUE)))
source(file.path(package_root,"load.R"))
close_enough <- function(x,y,tol=1e-10) stopifnot(max(abs(x-y))<tol)
expect_error <- function(expression) stopifnot(inherits(tryCatch(force(expression),
  error=function(e)e),"error"))

# Analytic nonlinear inverse, quantile map and density change-of-variables.
for (map in c("additive","nonlinear")) {
  x <- seq(-12,12,length.out=1001)
  close_enough(followup_inverse(followup_map(x,map),map),x)
  close_enough(followup_map(followup_inverse(x,map),map),x)
  close_enough(integrate(function(y) followup_density(y,map),-Inf,Inf,
                         rel.tol=1e-9)$value,1,tol=1e-8)
  y <- seq(1.8,4.2,length.out=101);step <- 1e-5
  derivative <- (pnorm(followup_inverse(y+step,map))-
                 pnorm(followup_inverse(y-step,map)))/(2*step)
  close_enough(derivative,followup_density(y,map),tol=1e-8)
  pop <- make_population(map=map)
  map_points <- seq(-5,5,length.out=101)
  close_enough(pop$q1(pop$p0(map_points)),pop$theta0(map_points),tol=1e-7)
  set.seed(613);panel <- generate_panel(80L,160L,pop,"null",0)
  stopifnot(identical(panel$treated[,2L],panel$untreated_post),
    all(panel$treated_ranks>.1&panel$treated_ranks<.9))
  true_pre <- 3+qnorm(.9)*(2*panel$treated_support_coordinates[,1L]-1)
  close_enough(pop$theta0(panel$treated[,1L]),true_pre)
  # The same Gaussian-rank marginal gives both transported baseline and
  # untreated post-period the same fixed population Beta distribution.
  close_enough(pop$p1(pop$theta0(panel$treated[,1L])),pnorm(panel$treated[,1L]))
}
# Selected quantiles have positive treated and control densities.
L <- qnorm(.9);p <- c(.1,.3,.5,.7,.9);v <- qbeta(p,2,2)
stopifnot(all(dbeta(v,2,2)/(2*L)>0))
for (map in c("additive","nonlinear")) {
  stopifnot(all(followup_density(3+L*(2*v-1),map)>0))
  a <- pnorm(followup_inverse(3-L,map))
  stopifnot(a>=.1-1e-14)
}
# Exact skewness-family lower-moment restrictions.
for (delta in c(0,.5)) {
  close_enough(integrate(function(v) polynomial_density(v,delta,3),0,1)$value,1)
  close_enough(integrate(function(v) (L*(2*v-1))*polynomial_density(v,delta,3),0,1)$value,0)
  close_enough(integrate(function(v) (L*(2*v-1))^2*polynomial_density(v,delta,3),0,1)$value,L^2/5)
}

# Complete fitted-map test reproduces the frozen implementation exactly.
pop <- make_population(map="nonlinear")
set.seed(614);panel <- generate_panel(70L,140L,pop,"null",0)
fit <- followup_fitted_fit(panel$control,panel$treated,c(.5,1,2,4),1.5*140^(-1/5))
set.seed(615);new <- followup_fitted_test(fit,null_draws=99L)
set.seed(615);old <- proposed_test(panel$control,panel$treated,
  density_bandwidth=1.5*140^(-1/5),null_draws=99L)
stopifnot(identical(new$statistic,old$statistic),identical(new$pvalue,old$pvalue),
          identical(new$null_statistics,old$null_statistics))
set.seed(616);omitted <- followup_fitted_test(fit,null_draws=99L,omit_control=TRUE)
stopifnot(identical(omitted$statistic,new$statistic),omitted$diagnostics$control_trace==0,
          omitted$inference_status=="diagnostic_omitted_control_variation")

# Known-map statistic and covariance use identical effective-sample weights.
set.seed(617);known <- followup_known_map_test(panel$control,panel$treated,
  pop$theta0,null_draws=99L)
x <- pop$theta0(panel$treated[,1L]);y <- panel$treated[,2L]
K <- proposed_gaussian(x,x,c(.5,1,2,4))-proposed_gaussian(x,y,c(.5,1,2,4))-
  proposed_gaussian(y,x,c(.5,1,2,4))+proposed_gaussian(y,y,c(.5,1,2,4))
n <- nrow(panel$treated);m <- nrow(panel$control);weight <- m/(n+m)
close_enough(known$statistic,2*n*weight*mean(K))
close_enough(known$diagnostics$treated_trace,
  weight/n*sum(diag(proposed_center_gram(K))))
stopifnot(known$diagnostics$control_trace==0,
  known$inference_status=="available_known_population_map")
perfect_pairs <- cbind(panel$treated[,1L],pop$theta0(panel$treated[,1L]))
zero <- followup_known_map_test(panel$control,perfect_pairs,pop$theta0,null_draws=99L)
stopifnot(zero$statistic==0,is.na(zero$pvalue),is.na(zero$reject))

# Joint Wald statistic: known quadratic form; fixed dimension and singular guard.
effect <- c(.1,-.2,.3,-.4,.5);covariance <- diag(1:5)
w <- followup_wald_from_covariance(effect,covariance,150)
close_enough(w$statistic,150*sum(effect^2/(1:5)))
close_enough(w$pvalue,pchisq(w$statistic,5,lower.tail=FALSE))
stopifnot(w$diagnostics$wald_df==5,w$diagnostics$covariance_rank==5)
for (covariance in list(matrix(0,5,5),diag(c(1,1,1,1,1e-12)))) {
  w <- followup_wald_from_covariance(effect,covariance,150)
  stopifnot(is.na(w$pvalue),is.na(w$reject),
    w$inference_status=="unavailable_singular_joint_quantile_covariance")
}
expect_error(followup_wald_from_covariance(effect,diag(c(1,1,1,1,-.1)),150))
w <- followup_joint_quantile_test(panel$control,panel$treated,
  1.5*m^(-1/5),1.5*n^(-1/5))
C <- comparison_build_covariance(panel$control,panel$treated,1.5*m^(-1/5),
  1.5*n^(-1/5),cdf_probs=p,quantile_probs=p)
close_enough(w$covariance,diag(1/C$treated_density$value)%*%C$covariance%*%
  diag(1/C$treated_density$value))
close_enough(w$statistic,n*m/(n+m)*as.numeric(crossprod(w$quantile_effect,
  solve(w$covariance,w$quantile_effect))),tol=1e-8)

config <- make_design("confirm")
stopifnot(nrow(config$design)==32L,config$settings$replications==2000L,
  !anyDuplicated(config$design$cell_id),all(config$design$mechanism==3L),
  all(config$design$depletion %in% c(0,.5)),
  make_design("pilot")$settings$master_seed!=config$settings$master_seed,
  make_design("smoke")$settings$master_seed!=config$settings$master_seed)

# Actual checkpoint runner, serial versus two workers, same full seed allocation.
# Test directories are temporary; production paths and old results are untouched.
config <- make_design("smoke")
config$settings$replications <- 2L
config$settings$chunk_size <- 1L
config$settings$null_draws <- config$settings$gaussian_draws <- 99L
cells <- config$design$cell_id[c(1,8,9,16)]
serial_dir <- tempfile("reviewer2-serial-");parallel_dir <- tempfile("reviewer2-parallel-")
on.exit_cleanup <- function() unlink(c(serial_dir,parallel_dir),recursive=TRUE)
run_simulation(config,serial_dir,package_root,cores=1L,cells=cells,profile="smoke")
cores <- min(2L,parallel::detectCores(logical=FALSE))
run_simulation(config,parallel_dir,package_root,cores=cores,cells=cells,profile="smoke")
a <- read.csv(gzfile(file.path(serial_dir,"raw.csv.gz")),stringsAsFactors=FALSE)
b <- read.csv(gzfile(file.path(parallel_dir,"raw.csv.gz")),stringsAsFactors=FALSE)
stopifnot(identical(a,b),all(a$status=="ok"))
# Exact single-replicate replay from a stored manifest.
replayed <- reproduce_replication(serial_dir,cells[1],1L)
recorded <- a[a$cell_id==cells[1]&a$replication==1L,names(replayed),drop=FALSE]
rownames(recorded) <- NULL
# CSV roundtrip can change floating point last digits; compare numeric fields.
for (name in names(replayed)) {
  if (is.numeric(replayed[[name]])) {
    stopifnot(isTRUE(all.equal(as.numeric(recorded[[name]]),as.numeric(replayed[[name]]),tolerance=1e-12)))
  } else if (is.character(replayed[[name]])) {
    value <- as.character(recorded[[name]]);value[is.na(value)] <- ""
    stopifnot(identical(value,replayed[[name]]))
  } else stopifnot(identical(recorded[[name]],replayed[[name]]))
}
followup_write_diagnostics(serial_dir)
stopifnot(file.exists(file.path(serial_dir,"diagnostic_summary.csv")))
on.exit_cleanup()
cat("PASS: inverse, densities, exact null and moments, frozen-test agreement, known-map weights, Wald quadratic form/singular guard, design, serial/parallel checkpoints and exact seed replay.\n")
