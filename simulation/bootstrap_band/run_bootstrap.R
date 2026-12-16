#!/usr/bin/env Rscript
# Bootstrap uniform-band competitor on the replayed original panels.
# Usage:
#   Rscript --vanilla run_bootstrap.R --study confirm|r2|rho999 --output DIR
#           [--cores N] [--reps N] [--B N] [--cells ID1,ID2]
# One job writes one output directory. Resume by repeating the same command:
# finished cells (checkpoints/<cell_id>.rds) are skipped. Changing --reps or
# --B, the code or the data files requires a new output directory.
script_argument <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
if (!length(script_argument)) stop("Run this file using Rscript.")
script_path <- sub("^--file=","",script_argument[1])
if (!file.exists(script_path)) script_path <- gsub("~+~"," ",script_path,fixed=TRUE)
package_root <- dirname(normalizePath(script_path,mustWork=TRUE))
source(file.path(package_root,"R","studies.R"))
options(warn=1)

parse_args <- function(args) {
  out <- list()
  allowed <- c("study","output","cores","reps","B","cells")
  i <- 1L
  while (i<=length(args)) {
    key <- sub("^--","",args[i])
    if (!startsWith(args[i],"--")||!key %in% allowed||i==length(args))
      stop("Unexpected or incomplete argument: ",args[i])
    out[[key]] <- args[i+1L]; i <- i+2L
  }
  out
}
a <- parse_args(commandArgs(trailingOnly=TRUE))
if (is.null(a$study)||is.null(a$output)) stop("Supply --study and --output.")
study <- boot_load_study(a$study)
cores <- if (is.null(a$cores)) 1L else as.integer(a$cores)
reps <- if (is.null(a$reps)) 2000L else as.integer(a$reps)
B <- if (is.null(a$B)) 999L else as.integer(a$B)
alpha <- .05
stopifnot(is.finite(cores),cores>=1L,is.finite(reps),reps>=1L,reps<=2000L,is.finite(B),B>=1L)
design <- study$design
if (!is.null(a$cells)) {
  cells <- trimws(strsplit(a$cells,",",fixed=TRUE)[[1]])
  if (!all(cells %in% design$cell_id)) stop("Unknown cell: ",
    paste(setdiff(cells,design$cell_id),collapse=","))
  design <- design[design$cell_id %in% cells,]
}
output <- a$output
dir.create(file.path(output,"checkpoints"),recursive=TRUE,showWarnings=FALSE)

# Fingerprint of everything that determines the results.
source_files <- c(file.path("R",list.files(file.path(package_root,"R"),pattern="\\.R$")),
                  "run_bootstrap.R",file.path("data",c(study$seeds,study$original)))
fingerprint <- list(study=a$study,reps=reps,B=B,alpha=alpha,boot_master_seed=boot_master_seed,
  md5=tools::md5sum(file.path(package_root,source_files)),R=R.version.string)
names(fingerprint$md5) <- source_files
fingerprint_file <- file.path(output,"fingerprint.rds")
if (file.exists(fingerprint_file)) {
  old <- readRDS(fingerprint_file)
  if (!identical(old[c("study","reps","B","alpha","boot_master_seed")],
                 fingerprint[c("study","reps","B","alpha","boot_master_seed")])||
      !identical(unname(old$md5),unname(fingerprint$md5)))
    stop("Output directory ",output," holds checkpoints from other code, data or settings. Use a new --output.")
  if (!identical(old$R,fingerprint$R)) warning("R version differs from the earlier run: ",old$R)
} else saveRDS(fingerprint,fingerprint_file)
write.csv(study$design[,setdiff(names(study$design),"position")],
          file.path(output,"design.csv"),row.names=FALSE)

# Recorded original statistics, split by cell before forking.
original_file <- file.path(package_root,"data",study$original)
header <- names(read.csv(gzfile(original_file),nrows=1L))
keep_columns <- c("cell_id","replication","statistic_qte","statistic_proposed")
original <- read.csv(gzfile(original_file),stringsAsFactors=FALSE,
  colClasses=ifelse(header %in% keep_columns,NA,"NULL"))
original <- original[original$cell_id %in% design$cell_id,keep_columns]
original <- split(original,original$cell_id)

atomic_rds <- function(object,path) {
  tmp <- tempfile(".writing-",tmpdir=dirname(path))
  saveRDS(object,tmp,version=3)
  if (!file.rename(tmp,path)) stop("Cannot write ",path)
}
relative_gap <- function(a,b) abs(a-b)/max(1,abs(b))

run_cell <- function(j) {
  cell <- design[j,,drop=FALSE]
  file <- file.path(output,"checkpoints",paste0(cell$cell_id,".rds"))
  if (file.exists(file)) return(invisible("done"))
  started <- proc.time()[["elapsed"]]
  population <- boot_population(study,cell)
  streams <- boot_cell_streams(study$offset+cell$position,reps)
  recorded <- original[[cell$cell_id]]
  recorded <- recorded[match(seq_len(reps),recorded$replication),]
  scale <- sqrt(cell$n*cell$m/(cell$n+cell$m))
  # Replay check of the kernel statistic on replication 1 of every cell.
  panel <- boot_panel(study,cell,1L,population)
  fit <- proposed_build_gram(panel$control,panel$treated,boot_kernel_sigma(),
                             boot_density_bandwidth(cell))
  proposed_check <- data.frame(cell_id=cell$cell_id,replication=1L,
    recorded=recorded$statistic_proposed[1],reproduced=fit$statistic,
    relative_gap=relative_gap(fit$statistic,recorded$statistic_proposed[1]))
  if (!(proposed_check$relative_gap<1e-10))
    stop("Replay mismatch of the kernel statistic in ",cell$cell_id)
  rm(fit)
  rows <- vector("list",reps)
  for (r in seq_len(reps)) {
    t0 <- proc.time()[["elapsed"]]
    panel <- boot_panel(study,cell,r,population)
    assign(".Random.seed",streams[r,],envir=.GlobalEnv)
    res <- boot_band_test(panel$control,panel$treated,B=B,alpha=alpha)
    replay_qte <- scale*max(abs(res$delta))
    gap <- relative_gap(replay_qte,recorded$statistic_qte[r])
    if (!(gap<1e-10)) stop("Replay mismatch of the qte statistic in ",cell$cell_id,
                           ", replication ",r)
    rows[[r]] <- data.frame(cell_id=cell$cell_id,replication=r,
      boot_ks_status=res$ks_status,boot_ks_statistic=res$ks$statistic,
      boot_ks_pvalue=res$ks$pvalue,boot_ks_critical=res$ks$critical,
      boot_ks_reject=as.integer(res$ks$reject),
      boot_cvm_status=res$cvm_status,boot_cvm_statistic=res$cvm$statistic,
      boot_cvm_pvalue=res$cvm$pvalue,boot_cvm_critical=res$cvm$critical,
      boot_cvm_reject=as.integer(res$cvm$reject),
      sigma_zero_count=res$sigma_zero_count,sigma_min=res$sigma_min,
      sigma_max=res$sigma_max,max_abs_qte=max(abs(res$delta)),
      replay_qte_relative_gap=gap,seconds=proc.time()[["elapsed"]]-t0,
      stringsAsFactors=FALSE)
  }
  result <- list(rows=do.call(rbind,rows),proposed_check=proposed_check,
                 seconds=proc.time()[["elapsed"]]-started,B=B,reps=reps,
                 node=Sys.info()[["nodename"]])
  atomic_rds(result,file)
  invisible("done")
}

# Largest cells first, for load balance; each worker takes one cell at a time.
order_cells <- order(-(design$n*(1+design$m/design$n)),design$cell_id)
cat(sprintf("[%s] %s: %d cells, %d replications, B=%d, %d cores\n",
            format(Sys.time()),study$label,nrow(design),reps,B,cores))
status <- if (cores==1L) lapply(order_cells,function(j) tryCatch(run_cell(j),
  error=function(e) paste0(design$cell_id[j],": ",conditionMessage(e)))) else
  parallel::mclapply(order_cells,function(j) tryCatch(run_cell(j),
    error=function(e) paste0(design$cell_id[j],": ",conditionMessage(e))),
    mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
status <- unlist(lapply(status,function(x) if (inherits(x,"try-error")) as.character(x) else x))
failed <- status[status!="done"]
if (length(failed)) {
  writeLines(failed,file.path(output,"failures.txt"))
  cat("FAILED cells:\n",paste(failed,collapse="\n"),"\n")
} else if (file.exists(file.path(output,"failures.txt"))) unlink(file.path(output,"failures.txt"))

# Collect every finished checkpoint of this study into one table.
files <- file.path(output,"checkpoints",paste0(study$design$cell_id,".rds"))
files <- files[file.exists(files)]
parts <- lapply(files,readRDS)
raw <- do.call(rbind,lapply(parts,`[[`,"rows"))
checks <- do.call(rbind,lapply(parts,`[[`,"proposed_check"))
timing <- data.frame(cell_id=sapply(parts,function(p) p$proposed_check$cell_id),
                     seconds=sapply(parts,`[[`,"seconds"),node=sapply(parts,`[[`,"node"))
con <- gzfile(file.path(output,"boot_raw.csv.gz"),"wt")
write.csv(raw,con,row.names=FALSE,na=""); close(con)
write.csv(checks,file.path(output,"replay_check_proposed.csv"),row.names=FALSE)
write.csv(timing,file.path(output,"cell_times.csv"),row.names=FALSE)
cat(sprintf("[%s] finished cells: %d of %d; failures this run: %d\n",format(Sys.time()),
            length(files),nrow(study$design),length(failed)))
if (length(failed)) quit(status=1)
