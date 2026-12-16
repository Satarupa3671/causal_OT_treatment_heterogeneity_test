#!/usr/bin/env Rscript
# Repository copy: paths point to the repository layout; the computations are unchanged.
# Add the paired five-quantile Wald adaptation to existing confirmation panels.
# The recorded generator streams reproduce the original panels exactly. The
# kernel test and existing comparisons are not rerun, and no data are resampled.
# Usage: Rscript add_joint_quantile_benchmark.R MAIN_STUDY_RESULTS OUTPUT_DIR [CORES]
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<2L) stop("Supply the main-study results and output directories, optionally cores.")
original <- normalizePath(args[1],mustWork=TRUE)
repo <- normalizePath(file.path(dirname(gsub('~+~',' ',sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]),fixed=TRUE)),'..'),mustWork=TRUE)
out <- args[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
cores <- if(length(args)>2L) as.integer(args[3]) else 1L
if (!is.finite(cores)||cores<1L) stop("cores must be positive.")
frozen <- file.path(repo,"simulation/main_study/R")
for (name in c("dgp.R","proposed_test.R","comparators.R")) source(file.path(frozen,name))
methods_file <- file.path(repo,"simulation/transport_check/R/followup_methods.R")
source(methods_file)
manifest <- readRDS(file.path(original,"manifest.rds"))
stopifnot(manifest$settings$replications==2000L)
design <- subset(manifest$design,mechanism==3L & depletion %in% c(0,.5) &
                   n %in% c(300L,600L) & copula_treated %in% c(.9,.99))
stopifnot(nrow(design)==16L)
fwrite(design,file.path(out,"design.csv"))
raw <- fread(cmd=paste("gzip -dc",shQuote(file.path(original,"raw.csv.gz"))),
             select=c("cell_id","replication","method","status","statistic","reject"),
             showProgress=FALSE)
raw <- raw[cell_id %in% design$cell_id & method %in% c("proposed","cdf","qte","cdf_l2")]
stopifnot(all(raw$status=="ok"))

population_for <- function(cell) make_population(family=cell$family,
  rank_margin=cell$rank_margin,copula_control=cell$copula_control,
  copula_treated=cell$copula_treated,treated_law=cell$treated_law,
  mechanism=cell$mechanism)
panel_for <- function(cell,replication,population) {
  assign(".Random.seed",manifest$seed_plan[[cell$cell_id]]$generator[replication,],
         envir=.GlobalEnv)
  generate_panel(cell$n,cell$m,population,cell$alternative,cell$delta)
}
# Verify panel replay using the previously recorded kernel statistic in one null
# and one alternative panel, without requiring any reference draws.
replay <- lapply(c(1L,2L),function(j) {
  cell <- design[j,,drop=FALSE];panel <- panel_for(cell,1L,population_for(cell))
  fit <- proposed_build_gram(panel$control,panel$treated,c(.5,1,2,4),1.5*cell$m^(-1/5))
  old <- raw[cell_id==cell$cell_id & replication==1L & method=="proposed",statistic]
  stopifnot(length(old)==1L,abs(fit$statistic-old)<1e-10*max(1,abs(old)))
  data.frame(cell_id=cell$cell_id,replication=1L,recorded=old,reproduced=fit$statistic)
})
fwrite(rbindlist(replay),file.path(out,"panel_replay_check.csv"))

fingerprint <- list(source_md5=tools::md5sum(c(file.path(frozen,c("dgp.R","proposed_test.R","comparators.R")),methods_file)),
                    manifest_md5=tools::md5sum(file.path(original,"manifest.rds")))
fingerprint_file <- file.path(out,"source_fingerprint.rds")
if (file.exists(fingerprint_file) && !identical(readRDS(fingerprint_file),fingerprint))
  stop("Existing benchmark checkpoints use different source files or generator streams.")
saveRDS(fingerprint,fingerprint_file)
run_cell <- function(j) {
  cell <- design[j,,drop=FALSE]
  file <- file.path(out,paste0(cell$cell_id,".rds"))
  if (file.exists(file)) return(readRDS(file))
  pop <- population_for(cell)
  rows <- lapply(seq_len(manifest$settings$replications),function(replication) {
    panel <- panel_for(cell,replication,pop)
    fit <- followup_joint_quantile_test(panel$control,panel$treated,
      1.5*cell$m^(-1/5),1.5*cell$n^(-1/5))
    data.frame(cell_id=cell$cell_id,replication=replication,
      statistic=fit$statistic,pvalue=fit$pvalue,reject=fit$reject,
      inference_status=fit$inference_status,rank=fit$diagnostics$covariance_rank,
      condition_number=fit$diagnostics$condition_number)
  })
  result <- rbindlist(rows)
  stopifnot(nrow(result)==2000L,!anyNA(result$reject),all(result$rank==5L))
  saveRDS(result,paste0(file,".tmp"));stopifnot(file.rename(paste0(file,".tmp"),file))
  result
}
result <- rbindlist(if (cores==1L) lapply(seq_len(nrow(design)),run_cell) else
  parallel::mclapply(seq_len(nrow(design)),run_cell,mc.cores=cores,mc.set.seed=FALSE))
stopifnot(nrow(result)==32000L)
fwrite(result,file.path(out,"joint_quantile_raw.csv"))
z <- qnorm(.975)
summary <- result[,{
  p <- mean(reject);nrep <- .N;den <- 1+z*z/nrep
  half <- z*sqrt(p*(1-p)/nrep+z*z/(4*nrep*nrep))/den
  center <- (p+z*z/(2*nrep))/den
  list(replications=nrep,rejection=p,lower=center-half,upper=center+half,
       maximum_condition=max(condition_number))
},by=cell_id]
summary <- merge(summary,as.data.table(design),by="cell_id",sort=FALSE)
paired <- merge(result[,.(cell_id,replication,wald_reject=reject)],
                raw[method=="proposed",.(cell_id,replication,proposed_reject=reject)],
                by=c("cell_id","replication"))
paired <- paired[,{
  difference <- as.integer(proposed_reject)-as.integer(wald_reject)
  estimate <- mean(difference);se <- sd(difference)/sqrt(.N)
  list(difference=estimate,standard_error=se,lower=estimate-z*se,upper=estimate+z*se)
},by=cell_id]
paired <- merge(paired,as.data.table(design),by="cell_id",sort=FALSE)
fwrite(summary,file.path(out,"summary.csv"))
fwrite(paired,file.path(out,"paired_differences.csv"))
writeLines(c("Paired five-quantile Wald adaptation on the original confirmation panels.",
  "Levels: 0.1,0.3,0.5,0.7,0.9. Paired influence covariance includes map estimation.",
  "Reference: chi-square with 5 degrees of freedom; no reference simulation.",
  "All 16 fixed skewness settings and all 2000 original replications are retained.",
  "The benchmark was added during revision; the data and original test results were unchanged.",
  "This is an explicit paired adaptation of the finite joint-quantile idea discussed",
  "by Athey and Imbens (2006,p.465), not a verbatim implementation of a published",
  "paired omnibus testing procedure.",R.version.string),file.path(out,"README.txt"))
print(summary[,.(cell_id,n,m,copula_treated,depletion,rejection)])
print(paired[depletion>.0,.(cell_id,n,m,copula_treated,difference,lower,upper)])
