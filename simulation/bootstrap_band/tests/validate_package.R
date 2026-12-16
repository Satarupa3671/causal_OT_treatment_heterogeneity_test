#!/usr/bin/env Rscript
# Package validation (about 1-2 minutes, one core). Stops at the first failure.
#  1. Frozen files are byte copies of the code that generated the original data.
#  2. The shipped generator streams equal those regenerated from each study's
#     master seed (independent of the shipped files).
#  3. The fast bootstrap gives exactly the direct resampling computation.
#  4. Replayed panels reproduce recorded kernel and qte statistics.
script_argument <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
script_path <- sub("^--file=","",script_argument[1])
if (!file.exists(script_path)) script_path <- gsub("~+~"," ",script_path,fixed=TRUE)
package_root <- dirname(dirname(normalizePath(script_path,mustWork=TRUE)))
source(file.path(package_root,"R","studies.R"))
report <- character()
note <- function(...) { line <- paste0(...); cat(line,"\n"); report <<- c(report,line) }
check <- function(ok,what) { if (!isTRUE(ok)) stop("FAILED: ",what); note("ok: ",what) }

## 1. Frozen sources (md5 recorded in the original manifests).
expected <- c(frozen_comparators.R="884a45814ca56aa53f45484c1ac560df",
  frozen_dgp.R="df241c56f302daa755cc77babc1a7b47",
  frozen_proposed_test.R="d2a23bb6cc397ab954efaaf7261576b3",
  frozen_design.R="97add44823605b92fc3fb7aaabb5f410",
  frozen_followup_population.R="5dfc51eb896263b8406de9241fa23326")
actual <- tools::md5sum(file.path(package_root,"R",names(expected)))
check(all(unname(actual)==unname(expected)),"frozen source files match the original md5 hashes")

## 2. Generator streams regenerated from the master seeds. Each original study
##    advanced one stream per design cell and, within a cell, k interleaved
##    substreams per replication with the generator first (k=3 for the
##    confirmation study and Study B, k=5 for the reviewer-2 study).
regenerate <- function(master,cells,reps,k,wanted) {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection"); set.seed(master)
  stream <- .Random.seed; out <- list()
  for (i in seq_len(cells)) {
    if (i %in% wanted) {
      g <- matrix(0L,reps,7L); s <- stream
      for (r in seq_len(reps)) {
        g[r,] <- s
        for (j in seq_len(k)) s <- parallel::nextRNGSubStream(s)
      }
      out[[as.character(i)]] <- g
    }
    stream <- parallel::nextRNGStream(stream)
  }
  out
}
for (name in c("confirm","r2","rho999")) {
  st <- boot_load_study(name)
  full <- readRDS(file.path(package_root,"data",st$seeds))
  ncell <- if (name=="rho999") nrow(full$full_design) else nrow(full$design)
  k <- if (name=="r2") 5L else 3L
  wanted <- unique(c(st$design$position[c(1L,nrow(st$design))],
                     st$design$position[ceiling(nrow(st$design)/2)]))
  regen <- regenerate(st$master_seed,ncell,2000L,k,wanted)
  same <- all(vapply(wanted,function(p) identical(regen[[as.character(p)]],
    st$generator[[st$design$cell_id[match(p,st$design$position)]]]),logical(1)))
  check(same,sprintf("%s: shipped generator streams of %d cells equal those regenerated from master seed %d",
                     name,length(wanted),st$master_seed))
}

## 3. Fast bootstrap equals direct resampling, draw by draw.
st <- boot_load_study("confirm")
for (id in c("confirm_131","confirm_062")) {
  cell <- st$design[st$design$cell_id==id,]
  panel <- boot_panel(st,cell,7L,boot_population(st,cell))
  prep <- boot_prepare(panel$control,panel$treated)
  check(identical(boot_qte_from_weights(prep,rep(1,cell$n),rep(1,cell$m)),
                  boot_qte_process(panel$control,panel$treated)),
        paste0(id,": unit-weight fast QTE equals the qte competitor's QTE"))
  seed <- boot_cell_streams(1L,1L)[1,]
  assign(".Random.seed",seed,envir=.GlobalEnv)
  fast <- boot_draws(panel$control,panel$treated,60L,method="fast")
  assign(".Random.seed",seed,envir=.GlobalEnv)
  direct <- boot_draws(panel$control,panel$treated,60L,method="direct")
  check(identical(fast,direct),paste0(id," (n=",cell$n,", m=",cell$m,
        "): 60 fast bootstrap QTE draws identical to direct resampling"))
}
# Ties: discretized outcomes exercise repeated values in both samples.
set.seed(3); ctl <- round(cbind(rnorm(80),rnorm(80)),1); trt <- round(cbind(rnorm(50),rnorm(50)),1)
RNGkind("L'Ecuyer-CMRG"); set.seed(5); fast <- boot_draws(ctl,trt,40L,method="fast")
set.seed(5); direct <- boot_draws(ctl,trt,40L,method="direct")
check(identical(fast,direct),"tied outcomes: fast and direct bootstrap draws identical")

## 4. Replay of recorded statistics, one alternative panel per study.
for (name in c("confirm","r2","rho999")) {
  st <- boot_load_study(name)
  original <- read.csv(gzfile(file.path(package_root,"data",st$original)),stringsAsFactors=FALSE)
  alternatives <- st$design[st$design$alternative!="null",]
  cell <- alternatives[which.max(alternatives$n*alternatives$ratio),][1,]
  for (r in c(1L,2000L)) {
    panel <- boot_panel(st,cell,r,boot_population(st,cell))
    rec <- original[original$cell_id==cell$cell_id & original$replication==r,]
    fit <- proposed_build_gram(panel$control,panel$treated,boot_kernel_sigma(),
                               boot_density_bandwidth(cell))
    qte <- sqrt(cell$n*cell$m/(cell$n+cell$m))*max(abs(boot_qte_process(panel$control,panel$treated)))
    gap_p <- abs(fit$statistic-rec$statistic_proposed)/max(1,abs(rec$statistic_proposed))
    gap_q <- abs(qte-rec$statistic_qte)/max(1,abs(rec$statistic_qte))
    check(gap_p<1e-10 && gap_q<1e-10,sprintf(
      "%s %s (n=%d, m=%d) replication %d: kernel statistic %.12g vs recorded %.12g; qte statistic gap %.1e",
      name,cell$cell_id,cell$n,cell$m,r,fit$statistic,rec$statistic_proposed,gap_q))
  }
}
note("ALL CHECKS PASSED (",R.version.string,")")
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==2L && args[1]=="--report") writeLines(report,args[2])
