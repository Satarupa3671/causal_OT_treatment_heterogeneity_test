#!/usr/bin/env Rscript
# Read-only checkpoint inventory; safe while the single production writer runs.
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=1L) stop("Usage: Rscript workflow/status.R OUTPUT_DIRECTORY")
path <- file.path(a[1],"manifest.rds")
if (!file.exists(path)) stop("No manifest yet: ",path)
m <- readRDS(path)
paths <- file.path(a[1],"checkpoints",vapply(m$task_plan,`[[`,character(1),"file"))
exists <- file.exists(paths)
rows <- lapply(paths[exists],function(p) readRDS(p)$results)
raw <- if (length(rows)) do.call(rbind,rows) else NULL
cat("Profile:",m$profile,"\nFingerprint:",m$fingerprint,"\n")
cat("Completed checkpoint files:",sum(exists),"of",length(paths),"\n")
cat("Planned panels in full portable design:",nrow(m$design)*m$settings$replications,"\n")
selected <- m$selected_cell_ids
selected_tasks <- vapply(m$task_plan,function(task) task$cell_id %in% selected,logical(1))
cat("Selected panels:",length(selected)*m$settings$replications,"\n")
cat("Selected completed checkpoints:",sum(exists & selected_tasks),"of",sum(selected_tasks),"\n")
if (!is.null(raw)) {
  cat("Recorded method status:\n");print(table(raw$method,raw$status))
  cat("Recorded panels:",length(unique(paste(raw$cell_id,raw$replication))),"\n")
}
