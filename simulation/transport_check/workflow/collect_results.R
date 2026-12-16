#!/usr/bin/env Rscript
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
package_root <- dirname(dirname(normalizePath(script,mustWork=TRUE)))
source(file.path(package_root,"load.R"))
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=1L) stop("Usage: Rscript workflow/collect_results.R OUTPUT_DIRECTORY")
output <- normalizePath(a[1],mustWork=TRUE)
manifest <- readRDS(file.path(output,"manifest.rds"))
# A collected partial run remains explicitly partial in summary.csv.
result <- summarize_simulation(output)
followup_write_diagnostics(output)
all_complete <- nrow(result$summary)==nrow(manifest$design)*length(simulation_methods()) &&
  all(result$summary$complete_cell)
selected <- manifest$selected_cell_ids
selected_rows <- result$summary[result$summary$cell_id %in% selected,,drop=FALSE]
selected_complete <- nrow(selected_rows)==length(selected)*length(simulation_methods()) &&
  all(selected_rows$complete_cell)
writeLines(c(paste("Profile:",manifest$profile),
  paste("Fingerprint:",manifest$fingerprint),paste("Full portable design complete:",all_complete),
  paste("Selected cell IDs:",paste(selected,collapse=",")),
  paste("All selected cell-methods complete:",selected_complete),
  "Interpret omit_control as deliberately incomplete uncertainty, never a valid comparator.",
  "known_map is a diagnostic with access to the true population map.",
  "joint_quantile_wald is a paired finite-quantile adaptation, not a published panel-global replication."),
  file.path(output,"RESULTS_STATUS.txt"))
cat("Complete cells/methods:",sum(result$summary$complete_cell),"/",nrow(result$summary),"\n")
if (!selected_complete) quit(status=2L)
