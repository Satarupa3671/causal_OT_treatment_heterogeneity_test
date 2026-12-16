#!/usr/bin/env Rscript
# Package validation (run before every production job and by RUN_SMOKE.sh).
#  1. Frozen sources are byte copies of the stored confirmation code (md5).
#  2. Seed streams: Study A reproduces the stored seed plan; new streams are new.
#  3. REPRODUCTION: 32 stored replicates (8 cells incl. rho=.99, every n and m/n)
#     recomputed with full 4,999 draws and compared with the stored raw records.
#  4. New methods: exact statistics vs brute force, reference law vs an
#     independent eigen-decomposition, grid/quadrature convergence, chunk
#     invariance, Laplace identity of Prop. S.5.12(d).
#  5. Section 3.7: fitted test = frozen proposed_test, sigma_hat and band
#     variance vs independent formulas, truth by quadrature vs Monte Carlo.
#  6. Designs and seeds of Studies A-C.
# Usage: Rscript tests/validate_package.R [--quick] [--report FILE]
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
package_root <- dirname(dirname(normalizePath(script,mustWork=TRUE)))
args <- commandArgs(TRUE)
quick <- "--quick" %in% args
report_at <- which(args=="--report")
report_file <- if (length(report_at)==1L) args[report_at+1L] else NULL
revision_study <- "A"
source(file.path(package_root,"load.R"))
ref <- file.path(package_root,"tests","reference")
log_lines <- character()
note <- function(...) { line <- paste0(...); cat(line,"\n"); log_lines <<- c(log_lines,line) }
check <- function(condition,label) {
  if (!isTRUE(condition)) { note("FAIL: ",label); stop("Validation failed: ",label) }
  note("PASS: ",label)
}
clock <- proc.time()[["elapsed"]]
lap <- function(label) { now <- proc.time()[["elapsed"]]; note(sprintf("  [%s: %.1f s]",label,now-clock)); clock <<- now }
note("Package root: ",package_root)
note("R: ",R.version$version.string,"; platform ",R.version$platform,"; BLAS ",
     if (!is.null(sessionInfo()$BLAS)) sessionInfo()$BLAS else "unknown")

## 1. Frozen sources ------------------------------------------------------------
stored <- readRDS(file.path(ref,"stored_confirmation_seed_subset.rds"))
frozen_map <- c("R/frozen_comparators.R"="R/comparators.R","R/frozen_design.R"="R/design.R",
  "R/frozen_dgp.R"="R/dgp.R","R/frozen_proposed_test.R"="R/proposed_test.R","R/frozen_runner.R"="R/runner.R")
hashes <- tools::md5sum(file.path(package_root,names(frozen_map)))
check(all(unname(hashes)==unname(stored$stored_source_hashes[frozen_map])),
      "frozen simulation sources are byte copies of the stored confirmation sources (md5)")
app_hashes <- c("application/R/frozen_app_paired_wages.R"="40d54baf1ebceab8d589e2d94b2796a4",
  "application/R/frozen_app_proposed_test.R"="3370b249bac623d19bb613c759a5f2bf",
  "application/R/frozen_app_original_reference_simulation.R"="4971fb3edd3cdad08c95deb0d40f5cc3",
  "application/R/frozen_app_min_wage_revised.R"="7c5c8f0267076987a51330ba95b5e928",
  "application/data/m_wage.dta"="03ecd5028eaec2b069dbbfe2e86b4d41",
  "application/data/author/public.dat"="436a2d59fd175bb44bd3702e8a423457")
# Repository copy: Study D (application/) is not part of this repository, so its
# file check runs only when that folder is present.
if (dir.exists(file.path(package_root,"application"))) {
check(all(unname(tools::md5sum(file.path(package_root,names(app_hashes))))==unname(app_hashes)),
      "frozen application sources and wage data match the application bundle (md5)")
} else note("application/ (Study D) not included; its file check is skipped.")
note("Stored run: ",stored$stored_runtime$R_version,"; BLAS ",stored$stored_session_BLAS)

## 2. Seed streams --------------------------------------------------------------
config <- revision_design_A("confirm")
check(nrow(config$design)==216L&&config$settings$master_seed==30361115L&&
      config$settings$replications==2000L&&config$settings$gaussian_draws==4999L,
      "Study A uses the frozen 216-cell design, 2,000 replications, 4,999 draws, master seed 30361115")
lookup_seed <- function(master,cell_index,replication,component,per=3L) {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection"); set.seed(master); s <- .Random.seed
  if (cell_index>1L) for (i in seq_len(cell_index-1L)) s <- parallel::nextRNGStream(s)
  steps <- per*(replication-1L)+component-1L
  if (steps>0L) for (i in seq_len(steps)) s <- parallel::nextRNGSubStream(s)
  s
}
ok <- TRUE
for (cell in stored$cells) {
  index <- match(cell,config$design$cell_id)
  for (k in seq_along(stored$replications)) for (c in 1:3) {
    s <- lookup_seed(30361115L,index,stored$replications[k],c)
    ok <- ok&&identical(s,stored$seeds[[cell]][[c("generator","proposed","comparisons")[c]]][k,])
  }
}
check(ok,"independently recomputed generator/proposed/comparison seeds equal the stored seed plan (8 cells x 4 replications)")
small <- config$design[1:3,]; small_settings <- utils::modifyList(config$settings,list(replications=2L))
plan_new <- simulation_seed_plan(small,small_settings)
plan_old <- frozen_env$simulation_seed_plan(small,small_settings)
check(all(vapply(seq_len(3),function(i) identical(plan_new[[i]][c("generator","proposed","comparisons")],
      plan_old[[i]]),logical(1))),"extended seed plan leaves the frozen components unchanged")
all_old <- do.call(rbind,lapply(plan_old,function(p) do.call(rbind,p)))
all_new <- do.call(rbind,lapply(plan_new,function(p) p$new_family))
check(!any(duplicated(rbind(all_old,all_new))),"new-method substreams differ from every frozen substream")
check(all(vapply(1:3,function(i) all(vapply(1:2,function(r) identical(plan_new[[i]]$new_family[r,],
      lookup_seed(30361115L,3L+i,r,1L,per=1L)),logical(1))),logical(1))),
      "new-method stream of design cell i is stream nrow(design)+i of the master seed, one substream per replication")
lap("seeds")

## 3. Reproduction of stored records -------------------------------------------
stored_raw <- read.csv(file.path(ref,"stored_confirmation_raw_subset.csv"),stringsAsFactors=FALSE,
                       colClasses="character")
result_columns <- c("status","error","inference_status","statistic","pvalue","critical","reject",
  "estimate","standard_error","min_density","trace","min_treated_density","treated_trace",
  "control_trace","numeig","negative_eigen_errors","negative_eigen_mass","min_eigenvalue",
  "density_floor_fraction","control_density_floor_count","treated_density_floor_count",
  "treated_density_floor_fraction","inverse_rank_zero_count","inverse_rank_one_count",
  "degenerate_covariance","rank_zero_count","rank_one_count","rank_zero_fraction",
  "rank_one_fraction","pvalue_monte_carlo_se","reference_draws","reference_exceedances")
# Columns fixed by the data alone (no reference draws, no eigenvalue roundoff).
data_columns <- c("status","error","inference_status","statistic","estimate","standard_error",
  "min_density","trace","min_treated_density","treated_trace","control_trace",
  "density_floor_fraction","control_density_floor_count","treated_density_floor_count",
  "treated_density_floor_fraction","inverse_rank_zero_count","inverse_rank_one_count",
  "degenerate_covariance","rank_zero_count","rank_one_count","rank_zero_fraction",
  "rank_one_fraction","reference_draws")
# Reference-draw columns: the frozen code draws one chi-square/normal variable per
# strictly positive computed eigenvalue, so they are bit-reproducible exactly when
# the platform's LAPACK returns the same count of tiny positive eigenvalues (numeig),
# i.e. on the stored platform (R 4.6.1, x86_64 Linux, OpenBLAS).
draw_columns <- c("pvalue","critical","reject","pvalue_monte_carlo_se","reference_exceedances")
roundoff_columns <- c("numeig","negative_eigen_errors","negative_eigen_mass","min_eigenvalue")
repro_cells <- if (quick) stored$cells[c(2,4,5)] else stored$cells
recomputed <- list(); new_rows <- list()
for (cell in repro_cells) {
  design_row <- config$design[match(cell,config$design$cell_id),,drop=FALSE]
  reps <- if (quick) stored$replications[1:2] else stored$replications
  for (r in reps) {
    k <- match(r,stored$replications)
    seeds <- lapply(stored$seeds[[cell]],function(x) {y <- matrix(0L,r,7L); y[r,] <- x[k,]; y})
    seeds$new_family <- seeds$generator; seeds$new_family[r,] <- lookup_seed(30361115L,216L+
      match(cell,config$design$cell_id),r,1L,per=1L)
    rows <- simulation_one_replication(design_row,r,seeds,config$settings)
    recomputed[[length(recomputed)+1L]] <- rows[rows$method %in% frozen_env$simulation_methods(),]
    new_rows[[length(new_rows)+1L]] <- rows[!rows$method %in% frozen_env$simulation_methods(),]
    # The regenerated panel used by the new methods is the frozen panel.
    assign(".Random.seed",seeds$generator[r,],envir=.GlobalEnv)
    panel <- generate_panel(design_row$n,design_row$m,simulation_population(design_row),
                            design_row$alternative,design_row$delta)
    did <- mean_did_test(panel$control,panel$treated)
    stopifnot(identical(did$statistic,rows$statistic[rows$method=="did"]))
  }
}
recomputed <- do.call(rbind,recomputed)
temporary <- tempfile(fileext=".csv")
utils::write.csv(recomputed[,c("cell_id","replication","method",result_columns)],temporary,row.names=FALSE,na="")
again <- read.csv(temporary,stringsAsFactors=FALSE,colClasses="character")
key <- function(x) paste(x$cell_id,x$replication,x$method)
target <- stored_raw[match(key(again),key(stored_raw)),]
check(!anyNA(target$cell_id),"every recomputed record has a stored counterpart")
text_same <- sapply(result_columns,function(col) again[[col]]==target[[col]])
identical_text <- sum(text_same); total <- length(text_same)
rel_diff <- function(col) {
  x <- suppressWarnings(as.numeric(again[[col]])); y <- suppressWarnings(as.numeric(target[[col]]))
  both <- is.finite(x)&is.finite(y); if (!any(both)) return(0)
  d <- abs(x[both]-y[both])/pmax(abs(y[both]),1e-300); d[x[both]==y[both]] <- 0; max(d)
}
data_rel <- max(sapply(data_columns,rel_diff))
data_text <- mean(text_same[,data_columns])
data_exact_integer <- all(text_same[,c("status","inference_status","degenerate_covariance","reference_draws",
  "rank_zero_count","rank_one_count","inverse_rank_zero_count","inverse_rank_one_count",
  "control_density_floor_count","treated_density_floor_count")])
same_numeig <- text_same[,"numeig"]
pvalue_same <- text_same[,"pvalue"]
note(sprintf("Reproduction: %d stored records (%d fields); %d fields identical as stored CSV text (%.2f%%).",
  nrow(again),total,identical_text,100*identical_text/total))
note(sprintf("  data columns: %.2f%% text-identical, max relative difference %.3g",100*data_text,data_rel))
note(sprintf("  reference-draw fields: p-values identical in %d of %d records, decisions identical in %d of %d, numeig identical in %d of %d",
  sum(pvalue_same),length(pvalue_same),sum(text_same[,"reject"]),nrow(again),sum(same_numeig),length(same_numeig)))
bit_identical <- identical_text==total
if (bit_identical) note("REPRODUCTION: BIT-IDENTICAL to the stored confirmation records (all fields, 15-significant-digit CSV text).") else
  note("REPRODUCTION: identical panels and data-determined statistics (to floating-point roundoff). Reference draws are platform dependent: the frozen code draws one variable per strictly positive computed eigenvalue (proposed) and multiplies normals by LAPACK eigenvectors, whose signs are arbitrary (cdf, qte, cdf_l2). They are bit-reproducible on the stored platform (R 4.6.1, x86_64 Linux, OpenBLAS); elsewhere the reference laws are the same and only Monte Carlo realizations differ.")
check(data_exact_integer&&data_rel<=1e-9,
      "regenerated panels and all data-determined fields equal the stored records (integers exactly, reals to relative 1e-9)")
if (identical(Sys.getenv("REVISION_REQUIRE_BIT_IDENTICAL"),"1"))
  check(bit_identical,"REVISION_REQUIRE_BIT_IDENTICAL=1: every stored field reproduced bit-for-bit")
worst <- data_rel; worst_label <- "data columns"
new_rows <- do.call(rbind,new_rows)
check(all(new_rows$status=="ok")&&all(is.finite(new_rows$pvalue)),"new methods run on every reproduced panel")
write.csv(again,file.path(tempdir(),"reproduced.csv"),row.names=FALSE)
reproduction_summary <- data.frame(records=nrow(again),fields=total,identical_text_fields=identical_text,
  bit_identical=bit_identical,data_fields_text_identical_share=data_text,data_max_relative_difference=data_rel,
  records_with_same_numeig=sum(same_numeig),records_with_same_pvalue=sum(pvalue_same),
  decisions_identical=sum(text_same[,"reject"]),R=R.version$version.string,platform=R.version$platform)
field_identity <- cbind(again[,c("cell_id","replication","method")],as.data.frame(text_same))
lap("reproduction")

## 4. New methods --------------------------------------------------------------
pop <- make_population(mechanism=3L,copula_control=.99,copula_treated=.99)
set.seed(11); panel <- generate_panel(120L,360L,pop,"polynomial_shape",.5)
bm <- 1.5*360^(-1/5); bn <- 1.5*120^(-1/5)
set.seed(12); fit <- revision_df_family_tests(panel$control,panel$treated,reference_draws=999L,
  control_density_bandwidth=bm,treated_density_bandwidth=bn,return_draws=TRUE)
s <- fit$setup
grid <- seq(s$e[1],s$e[length(s$e)],length.out=400001); dt <- diff(grid)[1]
Fo <- proposed_ecdf_at(panel$treated[,2],grid); Fc <- proposed_ecdf_at(s$thx,grid)
brute_energy <- 2*s$omega*sum((Fo-Fc)^2)*dt
brute_normal <- 2*s$omega*sum((Fo-Fc)^2*dnorm(grid,3))*dt
exact_obs <- 2*s$omega*mean((proposed_ecdf_at(panel$treated[,2],panel$treated[,2])-
  proposed_ecdf_at(s$thx,panel$treated[,2]))^2)
check(abs(fit$energy$statistic/brute_energy-1)<2e-4&&abs(fit$cvm_normal$statistic/brute_normal-1)<2e-4&&
      abs(fit$cvm_obs$statistic/exact_obs-1)<1e-12,
      "exact energy / CvM statistics equal brute-force quadrature and the direct atom formula")
check(abs(fit$laplace$diagnostics$statistic_representation_gap)<1e-3*fit$laplace$squared_discrepancy,
      "Prop. S.5.12(d): ||T F_diff||^2 from the representation equals the Laplace-kernel V^2 (rel. 1e-3)")
d1 <- revision_tri_density(sort(panel$control[,2]),grid[seq(1,400001,by=997)],bm)
d2 <- proposed_density(panel$control[,2],grid[seq(1,400001,by=997)],bm)$untruncated
check(max(abs(d1-d2))<1e-12,"cumulative-sum triangular density equals the frozen estimator")
set.seed(12); fit_chunk <- revision_df_family_tests(panel$control,panel$treated,reference_draws=999L,
  control_density_bandwidth=bm,treated_density_bandwidth=bn,draw_chunk=97L,return_draws=TRUE)
check(isTRUE(all.equal(fit$energy$reference_statistics,fit_chunk$energy$reference_statistics,tolerance=1e-13))&&
      isTRUE(all.equal(fit$laplace$reference_statistics,fit_chunk$laplace$reference_statistics,tolerance=1e-13)),
      "reference draws do not depend on the draw chunk size")
# Reference law vs an independent eigen-decomposition on a fine grid.
set.seed(5); small_panel <- generate_panel(30L,60L,make_population(mechanism=3L,copula_control=.9,
  copula_treated=.9),"null",0)
set.seed(6); law <- revision_df_family_tests(small_panel$control,small_panel$treated,
  reference_draws=if (quick) 20000L else 60000L,control_density_bandwidth=1.5*60^(-1/5),
  treated_density_bandwidth=1.5*30^(-1/5),return_draws=TRUE)
ss <- law$setup
brute_law <- function(ncell,weight) {
  b <- seq(ss$e[1],ss$e[length(ss$e)],length.out=ncell+1); mid <- (b[-1]+b[-length(b)])/2
  psi <- outer(small_panel$treated[,2],mid,"<=")-outer(ss$thx,mid,"<=")
  rh <- revision_tri_density(sort(small_panel$treated[,2]),mid,1.5*30^(-1/5))/
        pmax(1/60,revision_tri_density(sort(small_panel$control[,2]),mid,1.5*60^(-1/5)))
  e <- sweep(outer(ss$thc,mid,"<=")-outer(small_panel$control[,2],mid,"<="),2,rh,"*")
  Fm <- rbind(sqrt((1-ss$gamma)/30)*sweep(psi,2,colMeans(psi)),sqrt(ss$gamma/60)*sweep(e,2,colMeans(e)))
  if (weight=="laplace") {
    kb <- revision_laplace_kernel(b,b,c(.5,1,2,4)); nb <- length(b)
    Gm <- Fm%*%(kb[-nb,-nb]-kb[-nb,-1]-kb[-1,-nb]+kb[-1,-1])%*%t(Fm)
  } else Gm <- Fm%*%((if (weight=="leb") diff(b) else diff(pnorm(b,3)))*t(Fm))
  ev <- eigen((Gm+t(Gm))/2,symmetric=TRUE,only.values=TRUE)$values; ev <- ev[ev>0]
  set.seed(9); q <- 2*colSums(ev*matrix(rchisq(length(ev)*60000,1),length(ev)))
  c(trace=sum(ev),q95=unname(quantile(q,.95)))
}
for (w in c("leb","nrm","laplace")) {
  method <- c(leb="energy",nrm="cvm_normal",laplace="laplace")[[w]]
  b <- brute_law(2500,w)
  direct <- law[[method]]
  q95 <- unname(quantile(direct$reference_statistics,.95))
  note(sprintf("  %-10s trace exact %.6f (MC %.6f) vs eigen %.6f; q95 direct %.5f vs eigen %.5f",
    method,direct$diagnostics$trace,direct$diagnostics$trace_mc,b[["trace"]],q95,b[["q95"]]))
  check(abs(direct$diagnostics$trace_mc/b[["trace"]]-1)<.02&&abs(q95/b[["q95"]]-1)<.04,
        paste0(method,": Gaussian reference law agrees with an independent eigen-decomposition of the covariance"))
  if (w!="laplace") check(abs(direct$diagnostics$trace/b[["trace"]]-1)<3e-3,
        paste0(method,": exact trace agrees with the eigen-decomposition"))
}
lap("new-method law")
# Grid and quadrature convergence (same random draws; only the discretization changes).
set.seed(21); cpanel <- generate_panel(300L,1800L,make_population(mechanism=3L,copula_control=.99,
  copula_treated=.99),"null",0)
conv <- list()
for (setting in list(c(200,1000),c(400,2000),c(800,8000))) {
  set.seed(22)
  f <- revision_df_family_tests(cpanel$control,cpanel$treated,reference_draws=if (quick) 999L else 1999L,
    control_density_bandwidth=1.5*1800^(-1/5),treated_density_bandwidth=1.5*300^(-1/5),
    laplace_cells=setting[1],quadrature_nodes=setting[2])
  for (method in revision_df_methods()) conv[[length(conv)+1L]] <- data.frame(laplace_cells=setting[1],
    quadrature_nodes=setting[2],method=method,statistic=f[[method]]$statistic,
    critical=f[[method]]$critical,pvalue=f[[method]]$pvalue,trace=f[[method]]$diagnostics$trace,
    control_trace=f[[method]]$diagnostics$control_trace,trace_mc=f[[method]]$diagnostics$trace_mc)
}
conv <- do.call(rbind,conv)
base <- conv[conv$laplace_cells==400,]; fine <- conv[conv$laplace_cells==800,]
relc <- abs(base$critical/fine$critical-1); relt <- abs(base$trace_mc/fine$trace_mc-1)
for (i in seq_len(nrow(base))) note(sprintf("  convergence %-10s critical 400/2000 vs 800/8000: rel %.2e; trace rel %.2e",
  base$method[i],relc[i],relt[i]))
check(all(relc<2e-3)&&all(relt<2e-3),"default grid (400 Laplace cells, 2,000 quadrature nodes) is converged (rel. < 0.2% vs 800/8,000)")
write.csv(conv,file.path(tempdir(),"grid_convergence.csv"),row.names=FALSE)
lap("convergence")

## 5. Section 3.7 ----------------------------------------------------------------
pop5 <- make_population(mechanism=3L,copula_control=.9,copula_treated=.9)
set.seed(31); p5 <- generate_panel(80L,240L,pop5,"polynomial_shape",.75)
fit5 <- proposed_build_gram(p5$control,p5$treated,c(.5,1,2,4),1.5*240^(-1/5),representation="both")
set.seed(32); t_new <- revision_fitted_test(fit5,.05,499L)
set.seed(32); t_old <- proposed_test(p5$control,p5$treated,density_bandwidth=1.5*240^(-1/5),null_draws=499L)
check(identical(t_new$statistic,t_old$statistic)&&identical(t_new$pvalue,t_old$pvalue)&&
      identical(t_new$critical,t_old$critical),"Study C test from the fit is identical to frozen proposed_test()")
grid5 <- revision_eval_grid(list(grid_points=201L,grid_margin=1))
set.seed(33); eff <- revision_effect_from_fit(fit5,p5$treated,c(.5,1,2,4),grid5,t_new,.05,999L)
# Independent sigma_hat: <f,xi_i> = f(theta_i)-f(Y1_i); <f,zeta_j> = n^-1 sum_i W_ji f'(theta_i).
sig <- c(.5,1,2,4); th <- fit5$transported; y1 <- p5$treated[,2]
fnm <- function(t) rowMeans(proposed_gaussian(t,y1,sig))-rowMeans(proposed_gaussian(t,th,sig))
fprime <- function(t) sapply(t,function(u) mean(-(u-y1)*rowMeans(sapply(sig,function(s) exp(-(u-y1)^2/(2*s^2))/s^2)))-
  mean(-(u-th)*rowMeans(sapply(sig,function(s) exp(-(u-th)^2/(2*s^2))/s^2))))
a_i <- fnm(th)-fnm(y1); b_j <- as.vector(fit5$weights%*%fprime(th))/80
g5 <- 80/320
quad <- (1-g5)/80*sum((a_i-mean(a_i))^2)+g5/240*sum((b_j-mean(b_j))^2)
check(abs(sqrt(quad/fit5$mmd_squared)/eff$sigma_hat-1)<1e-8,
      "sigma_hat equals the quadratic form computed through point evaluations and derivatives of f_nm")
# Band: pointwise variance of the reduced representation equals the full n+m representation.
D <- proposed_gaussian(grid5,th,sig,"second"); Xi <- proposed_gaussian(grid5,th,sig)-proposed_gaussian(grid5,y1,sig)
Wc <- sweep(fit5$weights,2,colMeans(fit5$weights))
full_var <- (1-g5)/80*rowSums((Xi-rowMeans(Xi))^2)+g5/240*rowSums(((D%*%t(Wc))/80)^2)
check(max(abs(eff$pointwise_sd^2-full_var))<1e-12*max(1,max(full_var)),
      "band draws use a reduced representation with exactly the covariance of the n+m feature formula")
check(max(abs(eff$witness-fnm(grid5)))<1e-12,"witness function f_nm evaluated on the grid")
# Truth: Gauss-Legendre vs adaptive integration and Monte Carlo.
L <- qnorm(.9); truth_rows <- list()
for (k in 2:4) for (t in c(.5,.75)) {
  delta <- c(`2`=4,`3`=1,`4`=6)[[as.character(k)]]*t
  tr <- revision_truth(k,delta,sig,grid5,200L)
  tr400 <- revision_truth(k,delta,sig,grid5,400L)
  pick <- c(41,101,161)
  adapt <- sapply(grid5[pick],function(y) integrate(function(v) proposed_gaussian(y,3+L*(2*v-1),sig)[1,]*
    (polynomial_density(v,delta,k)-dbeta(v,2,2)),0,1,rel.tol=1e-11,abs.tol=1e-15,subdivisions=2000L)$value)
  set.seed(40+k); N <- if (quick) 2e5 else 1e6
  u1 <- runif(N); u2 <- runif(N)
  Y1 <- 3+L*(2*polynomial_quantile(u1,delta,k)-1); X1 <- 3+L*(2*qbeta(u1,2,2)-1)
  Y2 <- 3+L*(2*polynomial_quantile(u2,delta,k)-1); X2 <- 3+L*(2*qbeta(u2,2,2)-1)
  kk <- function(a,b) rowMeans(sapply(sig,function(s) exp(-(a-b)^2/(2*s^2))))
  h <- kk(Y1,Y2)-kk(Y1,X2)-kk(X1,Y2)+kk(X1,X2)
  f_mc <- sapply(grid5[pick],function(y) mean(kk(y,Y1)-kk(y,X1)))
  f_se <- sapply(grid5[pick],function(y) sd(kk(y,Y1)-kk(y,X1))/sqrt(N))
  truth_rows[[length(truth_rows)+1L]] <- data.frame(mechanism=k,intensity=t,T_quadrature=tr$T,
    T_quadrature_400=tr400$T,T_monte_carlo=mean(h),T_mc_se=sd(h)/sqrt(N),
    max_f0_adaptive_diff=max(abs(adapt-tr$f0[pick])),max_f0_mc_z=max(abs(f_mc-tr$f0[pick])/f_se))
}
truth_rows <- do.call(rbind,truth_rows)
print(truth_rows,row.names=FALSE)
check(all(abs(truth_rows$T_quadrature-truth_rows$T_quadrature_400)<=1e-12*pmax(1,truth_rows$T_quadrature))&&
      all(truth_rows$max_f0_adaptive_diff<1e-10),
      "truth by Gauss-Legendre is converged (200 vs 400 nodes) and equals adaptive integration")
check(all(abs(truth_rows$T_quadrature-truth_rows$T_monte_carlo)<=4.5*truth_rows$T_mc_se)&&
      all(truth_rows$max_f0_mc_z<4.5),"truth f0 and T by quadrature agree with a large Monte Carlo (|z| < 4.5)")
write.csv(truth_rows,file.path(tempdir(),"truth_check.csv"),row.names=FALSE)
lap("section 3.7")

## 6. Designs ----------------------------------------------------------------------
B <- revision_design_B("paper"); Cd <- revision_design_C("paper")
check(nrow(B$design)==144L&&all(B$design$copula_treated %in% c(.995,.999))&&nrow(Cd$design)==144L,
      "Study B (144 cells, rho .995/.999) and Study C (144 cells) designs")
seeds <- c(A=config$settings$master_seed,B=B$settings$master_seed,C=Cd$settings$master_seed,
  Bs=revision_design_B("smoke")$settings$master_seed,Cs=revision_design_C("smoke")$settings$master_seed,
  Bp=revision_design_B("pilot")$settings$master_seed,Cp=revision_design_C("pilot")$settings$master_seed)
check(!anyDuplicated(seeds)&&!any(seeds[-1] %in% c(30361115L,30361116L,30361117L,40361116L,40361117L,40361118L)),
      "Studies B and C use master seeds distinct from each other and from every earlier study")
note("ALL CHECKS PASSED")
if (!is.null(report_file)) {
  dir.create(dirname(report_file),recursive=TRUE,showWarnings=FALSE)
  writeLines(log_lines,report_file)
  write.csv(reproduction_summary,sub("\\.txt$","_reproduction.csv",report_file),row.names=FALSE)
  write.csv(field_identity,sub("\\.txt$","_reproduction_field_identity.csv",report_file),row.names=FALSE)
  write.csv(conv,sub("\\.txt$","_grid_convergence.csv",report_file),row.names=FALSE)
  write.csv(truth_rows,sub("\\.txt$","_truth_quadrature_vs_mc.csv",report_file),row.names=FALSE)
}
