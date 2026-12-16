#!/usr/bin/env Rscript
# Summaries of one study's bootstrap results, paired with the recorded original
# decisions on the same panels. Base R only. Single process.
# Usage: Rscript --vanilla workflow/summarize.R --study confirm|r2|rho999 --output DIR
# Writes, into DIR/summary/:
#   rejection_by_cell_method.csv  rate, Wilson 95% interval, counts, per cell and method
#   rejection_by_cell_wide.csv    one row per cell, one rate column per method
#   paired_differences.csv        proposed minus boot_ks and proposed minus boot_cvm
#   null_pooled.csv               pooled null rates (confirm: Table S.5 layout)
#   band_diagnostics.csv          sigma range, excluded levels, critical values, timing
#   SUMMARY.txt                   completeness, replay checks and headline numbers
script_argument <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
script_path <- sub("^--file=","",script_argument[1])
if (!file.exists(script_path)) script_path <- gsub("~+~"," ",script_path,fixed=TRUE)
package_root <- dirname(dirname(normalizePath(script_path,mustWork=TRUE)))
args <- commandArgs(trailingOnly=TRUE)
get_arg <- function(name) { i <- match(paste0("--",name),args); if (is.na(i)) NULL else args[i+1L] }
study_name <- get_arg("study"); output <- get_arg("output")
if (is.null(study_name)||is.null(output)) stop("Supply --study and --output.")
studies <- list(confirm="original_confirm.csv.gz",r2="original_r2.csv.gz",
                rho999="original_rho999.csv.gz")
if (!study_name %in% names(studies)) stop("study must be confirm, r2 or rho999.")
out <- file.path(output,"summary"); dir.create(out,showWarnings=FALSE,recursive=TRUE)
fingerprint <- readRDS(file.path(output,"fingerprint.rds"))
reps <- fingerprint$reps
design <- read.csv(file.path(output,"design.csv"),stringsAsFactors=FALSE)
boot <- read.csv(gzfile(file.path(output,"boot_raw.csv.gz")),stringsAsFactors=FALSE)
original <- read.csv(gzfile(file.path(package_root,"data",studies[[study_name]])),
                     stringsAsFactors=FALSE)
original <- original[original$replication<=reps,]
z <- stats::qnorm(.975)

counts <- table(boot$cell_id)
complete_cells <- names(counts)[counts==reps]
design$complete <- design$cell_id %in% complete_cells
merged <- merge(boot,original,by=c("cell_id","replication"),all.x=TRUE)
merged <- merged[merged$cell_id %in% complete_cells,]
recorded_methods <- sub("^reject_","",grep("^reject_",names(original),value=TRUE))
methods <- c("proposed",setdiff(recorded_methods,"proposed"),"boot_ks","boot_cvm")
status_of <- function(method) if (method %in% c("boot_ks","boot_cvm"))
  merged[[paste0(method,"_status")]] else merged[[paste0("status_",method)]]

wilson <- function(x,total) {
  if (!total) return(c(NA_real_,NA_real_))
  p <- x/total; den <- 1+z^2/total
  center <- (p+z^2/(2*total))/den
  half <- z*sqrt(p*(1-p)/total+z^2/(4*total^2))/den
  c(center-half,center+half)
}
design_columns <- intersect(c("cell_id","n","m","ratio","copula_treated","mechanism",
  "regime","depletion","delta","alternative","map"),names(design))

## Rejection frequencies per cell and method. Unavailable or failed inference
## is counted separately and never as nonrejection.
rows <- list()
for (cell in complete_cells) {
  index <- merged$cell_id==cell
  for (method in methods) {
    column <- if (method %in% c("boot_ks","boot_cvm")) paste0(method,"_reject") else
      paste0("reject_",method)
    if (!column %in% names(merged)) next
    decision <- merged[[column]][index]
    if (all(is.na(decision)) && !(method %in% c("boot_ks","boot_cvm"))) next
    status <- status_of(method)[index]
    available <- !is.na(decision) & status=="ok"
    k <- sum(decision[available]==1); total <- sum(available)
    ci <- wilson(k,total)
    rows[[length(rows)+1L]] <- data.frame(cell_id=cell,method=method,planned=sum(index),
      available=total,unavailable=sum(!available),rejections=k,
      rejection=if (total) k/total else NA_real_,wilson_lower=ci[1],wilson_upper=ci[2])
  }
}
by_cell <- do.call(rbind,rows)
by_cell <- merge(design[,design_columns],by_cell,by="cell_id")
by_cell <- by_cell[order(by_cell$cell_id,match(by_cell$method,methods)),]
write.csv(by_cell,file.path(out,"rejection_by_cell_method.csv"),row.names=FALSE)
wide <- reshape(by_cell[,c("cell_id","method","rejection")],idvar="cell_id",
                timevar="method",direction="wide")
names(wide) <- sub("^rejection\\.","",names(wide))
wide <- merge(design[,design_columns],wide,by="cell_id")
write.csv(wide,file.path(out,"rejection_by_cell_wide.csv"),row.names=FALSE)

## Paired differences on common panels: proposed minus each bootstrap band.
paired <- list()
for (cell in complete_cells) {
  index <- merged$cell_id==cell
  for (method in c("boot_ks","boot_cvm")) {
    a <- merged$reject_proposed[index]; b <- merged[[paste0(method,"_reject")]][index]
    ok <- !is.na(a) & !is.na(b) & merged$status_proposed[index]=="ok" &
      merged[[paste0(method,"_status")]][index]=="ok"
    d <- a[ok]-b[ok]; estimate <- mean(d); se <- stats::sd(d)/sqrt(length(d))
    paired[[length(paired)+1L]] <- data.frame(cell_id=cell,comparison=paste0("proposed - ",method),
      pairs=length(d),difference=estimate,standard_error=se,
      lower=max(-1,estimate-z*se),upper=min(1,estimate+z*se),
      proposed_only=sum(d==1),comparison_only=sum(d==-1))
  }
}
paired <- merge(design[,design_columns],do.call(rbind,paired),by="cell_id")
paired <- paired[order(paired$cell_id,paired$comparison),]
write.csv(paired,file.path(out,"paired_differences.csv"),row.names=FALSE)

## Pooled null rejection frequencies. confirm: the three mechanisms share one
## null law and are pooled (6,000 panels per entry), rows n x rho, columns
## m=n then m=6n, as in Table S.5. rho999: the same pooling at rho=0.999.
## r2: one null cell per map and ratio, nothing to pool.
nulls <- by_cell[by_cell$alternative=="null",]
group <- if (study_name=="r2") c("map","n","ratio","copula_treated") else
  c("n","copula_treated","ratio")
table_methods <- intersect(c("proposed","cdf","qte","cdf_l2","boot_ks","boot_cvm"),methods)
if (nrow(nulls)) {
key <- interaction(nulls[,c(group,"method")],drop=TRUE,lex.order=TRUE)
pooled <- do.call(rbind,lapply(split(nulls,key),function(x) {
  ci <- wilson(sum(x$rejections),sum(x$available))
  cbind(x[1,c(group,"method")],cells=nrow(x),available=sum(x$available),
        unavailable=sum(x$unavailable),rejection=sum(x$rejections)/sum(x$available),
        wilson_lower=ci[1],wilson_upper=ci[2])
}))
rownames(pooled) <- NULL
write.csv(pooled,file.path(out,"null_pooled_long.csv"),row.names=FALSE)
if (study_name!="r2") {
  layout <- unique(pooled[,c("n","copula_treated")])
  layout <- layout[order(layout$n,layout$copula_treated),]
  for (ratio in c(1,6)) for (method in table_methods) {
    x <- pooled[pooled$ratio==ratio & pooled$method==method,]
    layout[[paste0(if (ratio==1) "m=n_" else "m=6n_",method)]] <-
      x$rejection[match(paste(layout$n,layout$copula_treated),paste(x$n,x$copula_treated))]
  }
  names(layout)[names(layout)=="copula_treated"] <- "rho"
  write.csv(layout,file.path(out,"null_pooled.csv"),row.names=FALSE)
}
}

## Band diagnostics and timing.
diag_rows <- lapply(split(merged,merged$cell_id),function(x) data.frame(cell_id=x$cell_id[1],
  sigma_min=min(x$sigma_min,na.rm=TRUE),sigma_max=max(x$sigma_max,na.rm=TRUE),
  panels_with_excluded_levels=sum(x$sigma_zero_count>0),
  excluded_levels_total=sum(x$sigma_zero_count),
  ks_unavailable=sum(x$boot_ks_status!="ok"),cvm_unavailable=sum(x$boot_cvm_status!="ok"),
  ks_critical_median=stats::median(x$boot_ks_critical,na.rm=TRUE),
  max_replay_qte_gap=max(x$replay_qte_relative_gap),
  mean_seconds=mean(x$seconds),max_seconds=max(x$seconds)))
band <- merge(design[,design_columns],do.call(rbind,diag_rows),by="cell_id")
write.csv(band,file.path(out,"band_diagnostics.csv"),row.names=FALSE)

## Text summary.
checks <- read.csv(file.path(output,"replay_check_proposed.csv"))
lines <- c(sprintf("Study: %s; replications per cell: %d; bootstrap draws B = %d; alpha = %.2f",
                   study_name,reps,fingerprint$B,fingerprint$alpha),
  sprintf("Cells complete: %d of %d%s",length(complete_cells),nrow(design),
          if (length(complete_cells)<nrow(design)) " (INCOMPLETE: rerun the same sbatch command)" else ""),
  sprintf("Replay, qte statistic on every panel: maximum relative gap %.2e (tolerance 1e-10)",
          max(merged$replay_qte_relative_gap)),
  sprintf("Replay, kernel statistic on replication 1 of each cell: %d of %d within 1e-10 (max gap %.2e)",
          sum(checks$relative_gap<1e-10),nrow(checks),max(checks$relative_gap)),
  sprintf("boot_ks unavailable panels: %d; boot_cvm unavailable panels: %d; panels with excluded levels: %d",
          sum(merged$boot_ks_status!="ok"),sum(merged$boot_cvm_status!="ok"),
          sum(merged$sigma_zero_count>0)),
  sprintf("Seconds per replication: mean %.3f, max %.3f; total %.1f core-hours",
          mean(merged$seconds),max(merged$seconds),sum(merged$seconds)/3600),
  "", "Null rejection over all null cells (pooled):")
for (method in table_methods) {
  x <- nulls[nulls$method==method,]
  lines <- c(lines,sprintf("  %-9s %.4f  (%d panels)",method,sum(x$rejections)/sum(x$available),
                           sum(x$available)))
}
lines <- c(lines,"","Proposed minus bootstrap band, alternatives (mean over cells; range):")
for (cmp in unique(paired$comparison)) {
  x <- paired[paired$comparison==cmp & paired$alternative!="null",]
  if (nrow(x)) lines <- c(lines,sprintf("  %-22s mean %.4f, range [%.4f, %.4f]",cmp,
    mean(x$difference),min(x$difference),max(x$difference)))
}
writeLines(lines,file.path(out,"SUMMARY.txt"))
cat(lines,sep="\n")
