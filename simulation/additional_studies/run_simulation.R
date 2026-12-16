#!/usr/bin/env Rscript
# Usage: Rscript run_simulation.R --study A|B|C --profile PROFILE --output DIR [options]
# All dependencies are base R and its recommended parallel/tools packages.
script_argument <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
if (!length(script_argument)) stop("Run this file using Rscript.")
script_path <- sub("^--file=","",script_argument[1])
if (!file.exists(script_path)) script_path <- gsub("~+~"," ",script_path,fixed=TRUE)
package_root <- dirname(normalizePath(script_path,mustWork=TRUE))
args <- commandArgs(trailingOnly=TRUE)
study_at <- which(args=="--study")
if (length(study_at)!=1L||study_at==length(args)) stop("Supply --study A, B or C.")
revision_study <- args[study_at+1L]
args <- args[-c(study_at,study_at+1L)]
source(file.path(package_root,"load.R"))
options(warn=1)
arguments <- simulation_parse_args(args)
if (isTRUE(arguments$help)) {
  cat(paste0("Usage: Rscript run_simulation.R --study A|B|C --profile P --output DIR [options]\n",
    "Study A profiles: confirm|pilot|smoke; Studies B and C: paper|pilot|smoke.\n",
    "--cores N  --reps N  --gaussian-draws N  --null-draws N  --chunk-size N\n",
    "--cells ID1,ID2 (or design row indices)  --retry-failed  --list-design\n",
    "One job may write a given output directory at a time. Resume with the same\n",
    "command and settings; changing only --cores or --cells is permitted.\n"))
  quit(status=0)
}
profile <- if (is.null(arguments$profile)) revision_profiles(revision_study)[1L] else arguments$profile
if (!profile %in% revision_profiles(revision_study)) stop("Unknown profile for study ",revision_study)
config <- revision_config(revision_study,profile)
if (isTRUE(arguments[["list-design"]])) {
  print(config$design,row.names=FALSE)
  quit(status=0)
}
if (is.null(arguments$output)||!nzchar(arguments$output)) stop("Supply --output DIRECTORY.")
numeric_argument <- function(name) {
  value <- suppressWarnings(as.numeric(arguments[[name]]))
  if (length(value)!=1L||!is.finite(value)) stop("Invalid --",name," value.")
  value
}
overrides <- list()
mapping <- c(reps="replications",`gaussian-draws`="gaussian_draws",`null-draws`="null_draws",
             `chunk-size`="chunk_size")
for (name in names(mapping)) if (!is.null(arguments[[name]]))
  overrides[[mapping[[name]]]] <- numeric_argument(name)
cores <- if (is.null(arguments$cores)) NULL else numeric_argument("cores")
cells <- config$default_cells
if (!is.null(arguments$cells)) {
  cells <- trimws(strsplit(arguments$cells,",",fixed=TRUE)[[1]])
  if (any(!nzchar(cells))) stop("--cells contains an empty value.")
  indices <- grepl("^[0-9]+$",cells)
  if (any(indices)) {
    positions <- as.integer(cells[indices])
    if (anyNA(positions)||any(positions<1L)||any(positions>nrow(config$design)))
      stop("--cells row index is outside the design.")
    cells[indices] <- as.character(config$design$cell_id[positions])
  }
  cells <- unique(cells)
}
run_simulation(config=config,output=arguments$output,root=package_root,
  cores=cores,overrides=overrides,cells=cells,
  retry_failed=isTRUE(arguments[["retry-failed"]]),profile=paste0(revision_study,"_",profile))
