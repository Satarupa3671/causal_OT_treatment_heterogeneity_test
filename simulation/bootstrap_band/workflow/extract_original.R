#!/usr/bin/env Rscript
# Builds data/ from the full results of earlier stages, so that the bootstrap
# runs need neither raw.csv.gz nor the full manifests. run_simulations.R calls it
# at the start of stage 7 when data/ is absent. It needs data.table (fast reading
# of the 138 MB raw table).
#
# Usage, from the repository root:
#   Rscript simulation/bootstrap_band/workflow/extract_original.R results/full
#
# Outputs (data/):
#   confirm_design.csv, confirm_generator_seeds.rds, original_confirm.csv.gz
#   r2_design.csv,      r2_generator_seeds.rds,      original_r2.csv.gz
#   rho999_design.csv,  rho999_generator_seeds.rds,  original_rho999.csv.gz
#   provenance.csv      (md5 of every source file used)
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Supply the results folder that holds main_study/, transport_check/ and additional_studies/B/.")
project <- normalizePath(args[1],mustWork=TRUE)
script <- gsub("~+~"," ",sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),fixed=TRUE)
package_root <- dirname(dirname(normalizePath(script,mustWork=TRUE)))
out <- file.path(package_root,"data")
dir.create(out,showWarnings=FALSE)

# Repository copy: the inputs are the full results of run_simulations.R stages 1, 2 and 4
# (main_study, transport_check, additional_studies/B) and of stage 6 (joint-quantile Wald).
paths <- list(
  confirm_manifest=file.path(project,"main_study/confirm/manifest.rds"),
  confirm_raw=file.path(project,"main_study/confirm/raw.csv.gz"),
  joint_quantile=file.path(project,"joint_quantile/joint_quantile_raw.csv"),
  r2_manifest=file.path(project,"transport_check/manifest.rds"),
  r2_raw=file.path(project,"transport_check/raw.csv.gz"),
  b_manifest_slim=file.path(project,"additional_studies/B/manifest_slim.rds"),
  b_raw=file.path(project,"additional_studies/B/raw.csv.gz"))
stopifnot(all(file.exists(unlist(paths))))

# Wide table: one row per (cell, replication). For every method, its recorded
# status, p-value and decision; the proposed and qte statistics are kept for
# the replay checks (qte is checked on every panel, proposed on a sample).
widen <- function(raw,methods) {
  raw <- raw[method %in% methods]
  raw[,reject:=as.integer(as.logical(reject))]
  wide <- dcast(raw,cell_id+replication~method,value.var=c("status","pvalue","reject"))
  stats <- dcast(raw[method %in% c("proposed","qte")],cell_id+replication~method,
                 value.var="statistic")
  setnames(stats,c("proposed","qte"),c("statistic_proposed","statistic_qte"))
  wide <- merge(wide,stats,by=c("cell_id","replication"))
  setorder(wide,cell_id,replication)
  wide
}
read_raw <- function(path) fread(cmd=paste("gzip -dc",shQuote(path)),
  select=c("cell_id","replication","method","status","statistic","pvalue","reject"),
  showProgress=FALSE)
frozen <- new.env()
for (f in c("frozen_runner.R")) sys.source(file.path(package_root,"R",f),envir=frozen)

## 1. Confirmation study: 216 cells, seeds copied from the stored manifest.
manifest <- readRDS(paths$confirm_manifest)
stopifnot(manifest$settings$replications==2000L,nrow(manifest$design)==216L)
seeds <- lapply(manifest$seed_plan,function(p) p$generator)
names(seeds) <- manifest$design$cell_id
saveRDS(list(master_seed=manifest$settings$master_seed,
             manifest_fingerprint=manifest$fingerprint,
             design=manifest$design,generator=seeds),
        file.path(out,"confirm_generator_seeds.rds"),version=3)
fwrite(manifest$design,file.path(out,"confirm_design.csv"))
raw <- read_raw(paths$confirm_raw)
wide <- widen(raw,c("proposed","cdf","qte","cdf_l2","did"))
jq <- fread(paths$joint_quantile,select=c("cell_id","replication","pvalue","reject"))
setnames(jq,c("pvalue","reject"),c("pvalue_joint_quantile_wald","reject_joint_quantile_wald"))
jq[,reject_joint_quantile_wald:=as.integer(as.logical(reject_joint_quantile_wald))]
jq[,status_joint_quantile_wald:="ok"]
wide <- merge(wide,jq,by=c("cell_id","replication"),all.x=TRUE)
setorder(wide,cell_id,replication)
stopifnot(nrow(wide)==432000L,sum(!is.na(wide$reject_joint_quantile_wald))==32000L)
fwrite(wide,file.path(out,"original_confirm.csv.gz"))
rm(raw,manifest,seeds);invisible(gc())

## 2. Reviewer-2 transport study: seeds for all 32 planned cells; only the
##    eight completed cells (n=300, rho=0.99) have recorded results.
manifest <- readRDS(paths$r2_manifest)
stopifnot(manifest$settings$master_seed==40361116L,nrow(manifest$design)==32L)
seeds <- lapply(manifest$seed_plan,function(p) p$generator)
names(seeds) <- manifest$design$cell_id
saveRDS(list(master_seed=manifest$settings$master_seed,
             manifest_fingerprint=manifest$fingerprint,
             design=manifest$design,completed_cell_ids=manifest$selected_cell_ids,
             generator=seeds),file.path(out,"r2_generator_seeds.rds"),version=3)
fwrite(manifest$design,file.path(out,"r2_design.csv"))
raw <- read_raw(paths$r2_raw)
wide <- widen(raw,c("proposed","cdf","qte","cdf_l2","joint_quantile_wald",
                    "known_map","omit_control"))
stopifnot(nrow(wide)==16000L,setequal(unique(wide$cell_id),manifest$selected_cell_ids))
fwrite(wide,file.path(out,"original_r2.csv.gz"))
rm(raw,manifest,seeds);invisible(gc())

## 3. Revision Study B, rho = 0.999 cells. The stored archive omits the full
##    manifest, so the generator streams are regenerated from the master seed
##    50361120 with the frozen seed-plan function over the full 144-cell design
##    (exactly how Study B allocated them). The replay is then checked against
##    the recorded statistics, on every panel (qte) and on a sample (proposed).
slim <- readRDS(paths$b_manifest_slim)
stopifnot(slim$settings$master_seed==50361120L,nrow(slim$design)==144L)
plan <- frozen$simulation_seed_plan(slim$design,slim$settings)
keep <- slim$design$cell_id[slim$design$copula_treated==.999]
stopifnot(length(keep)==72L)
names(plan) <- slim$design$cell_id
seeds <- lapply(plan[keep],function(p) p$generator)
saveRDS(list(master_seed=slim$settings$master_seed,
             manifest_fingerprint=slim$fingerprint,
             full_design=slim$design,design=slim$design[slim$design$cell_id %in% keep,],
             generator=seeds),file.path(out,"rho999_generator_seeds.rds"),version=3)
fwrite(slim$design[slim$design$cell_id %in% keep,],file.path(out,"rho999_design.csv"))
raw <- read_raw(paths$b_raw)
raw <- raw[cell_id %in% keep]
wide <- widen(raw,c("proposed","cdf","qte","cdf_l2","did","energy","cvm_normal",
                    "cvm_obs","laplace"))
stopifnot(nrow(wide)==144000L)
fwrite(wide,file.path(out,"original_rho999.csv.gz"))

provenance <- data.table(item=names(paths),path=sub(paste0(project,"/"),"",unlist(paths),fixed=TRUE),
                         md5=unname(tools::md5sum(unlist(paths))))
fwrite(provenance,file.path(out,"provenance.csv"))
print(provenance)
cat("Extraction complete.\n")
