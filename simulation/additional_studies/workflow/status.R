#!/usr/bin/env Rscript
# Read-only checkpoint inventory; safe while the single production writer runs.
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=1L) stop("Usage: Rscript workflow/status.R OUTPUT_DIRECTORY")
m <- readRDS(file.path(a[1],"manifest.rds"))
paths <- file.path(a[1],"checkpoints",vapply(m$task_plan,`[[`,character(1),"file"))
exists <- file.exists(paths)
cat("Output:",a[1],"\nProfile:",m$profile,"\nFingerprint:",m$fingerprint,"\n")
cat("Completed checkpoint files:",sum(exists),"of",length(paths),
    sprintf("(%.1f%%)",100*mean(exists)),"\n")
tp <- file.path(a[1],"timings")
if (dir.exists(tp)) {
  t <- list.files(tp,full.names=TRUE)
  if (length(t)) {
    x <- do.call(rbind,lapply(t,readRDS))
    cat(sprintf("Worker time so far: %.2f core-hours; mean %.2f s per replicate.\n",
      sum(x$elapsed_seconds)/3600,sum(x$elapsed_seconds)/sum(x$replications_run)))
  }
}
done_rows <- lapply(paths[exists][seq_len(min(sum(exists),2000L))],function(p) readRDS(p)$results)
if (length(done_rows)) { raw <- do.call(rbind,done_rows); cat("Method status (first 2,000 checkpoints):\n"); print(table(raw$method,raw$status)) }
