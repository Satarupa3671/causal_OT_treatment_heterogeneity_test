#!/usr/bin/env Rscript
# Run from any working directory. All dependencies are base R recommended tools.
script_argument <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
if (!length(script_argument)) stop("Run this file using Rscript.")
script_path <- sub("^--file=","",script_argument[1])
# Some Rscript builds encode spaces in --file as ~+~ even after shell quoting.
if (!file.exists(script_path)) script_path <- gsub("~+~"," ",script_path,fixed=TRUE)
package_root <- dirname(normalizePath(script_path,mustWork=TRUE))
for (file in c("proposed_test.R","comparators.R","dgp.R","design.R","runner.R"))
  source(file.path(package_root,"R",file))
options(warn=1)
arguments <- simulation_parse_args(commandArgs(trailingOnly=TRUE))
if (isTRUE(arguments$help)) {
  cat(paste0("Usage: Rscript run_simulation.R --profile confirm --output results/confirm [options]\n",
    "--profile confirm|explore|smoke\n",
    "--cores N  --reps N  --gaussian-draws N  --null-draws N  --chunk-size N\n",
    "--cells ID1,ID2 (or design row indices)  --retry-failed\n",
    "--list-design: print design; also save design.csv if --output is supplied.\n",
    "One job may write a given output directory at a time. Resume uses the same\n",
    "command and settings; changing only --cores or --cells is permitted.\n"))
  quit(status=0)
}
profile <- if (is.null(arguments$profile)) "confirm" else arguments$profile
config <- make_design(profile)
if (isTRUE(arguments[["list-design"]])) {
  print(config$design,row.names=FALSE)
  if (!is.null(arguments$output)) {
    dir.create(arguments$output,recursive=TRUE,showWarnings=FALSE)
    simulation_atomic_csv(config$design,file.path(arguments$output,"design.csv"))
  }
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
cells <- NULL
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
  retry_failed=isTRUE(arguments[["retry-failed"]]),profile=profile)
