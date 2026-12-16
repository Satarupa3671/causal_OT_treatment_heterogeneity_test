# Reproducible base-R simulation runner. One job owns an output directory at a
# time. Parallelism is across complete replicate chunks, never inside methods.

simulation_defaults <- function() list(
  replications=2000L, gaussian_draws=4999L, null_draws=4999L,
  alpha=0.05, master_seed=20261110L, chunk_size=20L)

# Keep an explicit row for every method, including methods whose assumptions
# do not cover a design. Inapplicability is not counted as nonrejection.
simulation_methods <- function() c("proposed", "cdf", "qte", "did", "cdf_l2", "omit_control")

simulation_applicable <- function(cell) {
  continuous <- as.character(cell$treated_law) == "continuous"
  stats::setNames(c(TRUE, continuous, continuous,
                   as.character(cell$family) == "shape",
                   continuous && as.character(cell$study) != "legacy",
                   as.character(cell$study) == "uncertainty"), simulation_methods())
}

simulation_method_role <- function(method) {
  if (method == "proposed") "proposed" else if (method == "did") "mean_comparison" else
    if (method == "omit_control") "diagnostic_omitted_control_variation" else "distributional_comparison"
}

simulation_population <- function(cell) make_population(
  as.character(cell$family), rank_margin = cell$rank_margin,
  copula_control = cell$copula_control, copula_treated = cell$copula_treated,
  treated_law = as.character(cell$treated_law), mechanism=as.integer(cell$mechanism))

simulation_atomic_rds <- function(object,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  temporary <- tempfile(".writing-",tmpdir=dirname(path))
  on.exit(unlink(temporary),add=TRUE)
  saveRDS(object,temporary,version=3,compress=FALSE)
  if (!file.rename(temporary,path)) stop("Cannot atomically replace ",path)
  invisible(path)
}

simulation_hash <- function(object) {
  temporary <- tempfile("simulation-fingerprint-")
  on.exit(unlink(temporary),add=TRUE)
  saveRDS(object,temporary,version=3,compress=FALSE)
  unname(tools::md5sum(temporary))
}

simulation_source_hashes <- function(root) {
  paths <- c(list.files(root,pattern="\\.[Rr]$",recursive=FALSE,full.names=FALSE),
             file.path("R",list.files(file.path(root,"R"),pattern="\\.[Rr]$",
                                       recursive=TRUE,full.names=FALSE)))
  for (directory in c("config","configs")) {
    folder <- file.path(root,directory)
    if (dir.exists(folder)) paths <- c(paths,file.path(directory,
      list.files(folder,recursive=TRUE,full.names=FALSE)))
  }
  paths <- sort(unique(paths))
  hashes <- unname(tools::md5sum(file.path(root,paths)))
  stats::setNames(hashes,paths)
}

simulation_validate_settings <- function(settings) {
  for (name in c("replications","gaussian_draws","null_draws","chunk_size","master_seed")) {
    value <- settings[[name]]
    if (!is.numeric(value)||length(value)!=1L||!is.finite(value)||value<1||
        value!=floor(value)||value>.Machine$integer.max)
      stop(name," must be a positive integer in R's integer range.")
    settings[[name]] <- as.integer(value)
  }
  if (!is.numeric(settings$alpha)||length(settings$alpha)!=1L||
      !is.finite(settings$alpha)||settings$alpha<=0||settings$alpha>=1)
    stop("alpha must be strictly between zero and one.")
  settings
}

# Cell streams are allocated for the ENTIRE design, before selecting cells.
# Within each cell, generator / proposed test / Gaussian comparisons receive
# three successive substreams per replicate. No worker count, execution order,
# resumption choice, or number of inner draws can change another component.
simulation_seed_plan <- function(design,settings) {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(settings$master_seed)
  cell_seed <- .Random.seed
  plan <- vector("list",nrow(design))
  names(plan) <- as.character(design$cell_id)
  for (cell in seq_len(nrow(design))) {
    generator <- proposed <- comparisons <- matrix(0L,settings$replications,7L)
    substream <- cell_seed
    for (replication in seq_len(settings$replications)) {
      generator[replication,] <- substream
      substream <- parallel::nextRNGSubStream(substream)
      proposed[replication,] <- substream
      substream <- parallel::nextRNGSubStream(substream)
      comparisons[replication,] <- substream
      substream <- parallel::nextRNGSubStream(substream)
    }
    plan[[cell]] <- list(generator=generator,proposed=proposed,comparisons=comparisons)
    cell_seed <- parallel::nextRNGStream(cell_seed)
  }
  plan
}

simulation_task_plan <- function(design,settings) {
  chunks <- split(seq_len(settings$replications),
                  ceiling(seq_len(settings$replications)/settings$chunk_size))
  plan <- vector("list",nrow(design)*length(chunks))
  index <- 0L
  for (cell in seq_len(nrow(design))) for (chunk in seq_along(chunks)) {
    index <- index+1L
    plan[[index]] <- list(cell_id=as.character(design$cell_id[cell]),
                         cell_index=cell,chunk=chunk,replications=chunks[[chunk]],
                         file=sprintf("cell_%05d_chunk_%05d.rds",cell,chunk))
  }
  plan
}

simulation_method_row <- function(cell_id,replication,method,status="ok",error="",fit=NULL) {
  value <- function(name,default=NA_real_) {
    if (is.null(fit)||is.null(fit[[name]])) default else fit[[name]]
  }
  diag <- if (is.null(fit)) list() else fit$diagnostics
  diag_value <- function(name) if (is.null(diag[[name]])) NA_real_ else diag[[name]]
  data.frame(cell_id=cell_id,replication=as.integer(replication),method=method,
    method_role=simulation_method_role(method),
    status=status,error=error,inference_status=value("inference_status", ""),
    statistic=value("statistic"),pvalue=value("pvalue"),
    critical=value("critical"),reject=as.logical(value("reject",NA)),
    estimate=value("estimate"),standard_error=value("standard_error"),
    min_density=diag_value("min_density"),trace=diag_value("trace"),
    min_treated_density=diag_value("min_treated_density"),
    treated_trace=diag_value("treated_trace"),control_trace=diag_value("control_trace"),
    numeig=diag_value("numeig"),negative_eigen_errors=diag_value("negative_eigen_errors"),
    negative_eigen_mass=diag_value("negative_eigen_mass"),
    min_eigenvalue=diag_value("min_eigenvalue"),
    density_floor_fraction=diag_value("density_floor_fraction"),
    control_density_floor_count=diag_value("control_density_floor_count"),
    treated_density_floor_count=diag_value("treated_density_floor_count"),
    treated_density_floor_fraction=diag_value("treated_density_floor_fraction"),
    inverse_rank_zero_count=diag_value("inverse_rank_zero_count"),
    inverse_rank_one_count=diag_value("inverse_rank_one_count"),
    degenerate_covariance=as.logical(diag_value("degenerate_covariance")),
    rank_zero_count=diag_value("rank_zero_count"),rank_one_count=diag_value("rank_one_count"),
    rank_zero_fraction=diag_value("rank_zero_fraction"),rank_one_fraction=diag_value("rank_one_fraction"),
    pvalue_monte_carlo_se=value("monte_carlo_pvalue_se",diag_value("monte_carlo_pvalue_se")),
    reference_draws=value("reference_draws",diag_value("null_draws")),
    reference_exceedances=value("exceedances",diag_value("exceedances")),
    stringsAsFactors=FALSE)
}

simulation_one_replication <- function(cell,replication,seeds,settings,population=NULL) {
  cell_id <- as.character(cell$cell_id)
  methods <- simulation_methods()
  applicable <- simulation_applicable(cell)
  rows <- lapply(seq_along(methods),function(i) simulation_method_row(
    cell_id,replication,methods[i],if (applicable[i]) "error" else "unavailable",
    if (applicable[i]) "" else "Method not applicable to this prespecified cell."))
  assign(".Random.seed",seeds$generator[replication,],envir=.GlobalEnv)
  generated <- tryCatch({
    if (inherits(population,"error")) stop(population)
    if (is.null(population)) population <- simulation_population(cell)
    panel <- generate_panel(n=cell$n,m=cell$m,population=population,
                            alternative=as.character(cell$alternative),delta=cell$delta)
    list(panel=panel,population=population)
  },error=function(e)e)
  if (inherits(generated,"error")) {
    for (i in which(applicable)) rows[[i]]$error <- paste0("generation: ",conditionMessage(generated))
    return(do.call(rbind,rows))
  }
  panel <- generated$panel
  population <- generated$population
  # A failed or unsupported result remains in the planned denominator and
  # blocks a complete-cell rate. It is never silently omitted or made a zero.
  attempt <- function(method,expression) {
    index <- match(method,methods)
    fit <- tryCatch(force(expression),error=function(e)e)
    if (inherits(fit,"error")) {
      rows[[index]] <<- simulation_method_row(cell_id,replication,method,
                                              "error",conditionMessage(fit))
    } else {
      unsupported <- identical(fit$inference_status,"unavailable_zero_covariance")
      rows[[index]] <<- simulation_method_row(cell_id,replication,method,
        if (unsupported) "unsupported" else "ok",
        if (unsupported) "Zero fitted covariance: the reference approximation is unavailable." else "",
        fit=fit)
    }
  }
  assign(".Random.seed",seeds$proposed[replication,],envir=.GlobalEnv)
  attempt("proposed",proposed_test(panel$control,panel$treated,
    kernel_sigma=population$scale*cell$kernel_multiplier*c(.5,1,2,4),
    density_bandwidth=1.5*population$scale*cell$density_multiplier*cell$m^(-1/5),
    alpha=settings$alpha,null_draws=settings$null_draws))
  # This deliberately incomplete reference is a diagnostic of the additional
  # map term. It is not presented as an alternative valid distributional test.
  if (applicable["omit_control"]) attempt("omit_control",proposed_test(
    panel$control,panel$treated,
    kernel_sigma=population$scale*cell$kernel_multiplier*c(.5,1,2,4),
    density_bandwidth=1.5*population$scale*cell$density_multiplier*cell$m^(-1/5),
    alpha=settings$alpha,null_draws=settings$null_draws,
    covariance_component="treated_only"))
  assign(".Random.seed",seeds$comparisons[replication,],envir=.GlobalEnv)
  if (any(applicable[c("cdf","qte","cdf_l2")])) {
    comparison <- tryCatch(distribution_tests(panel$control,panel$treated,
      alpha=settings$alpha,gaussian_draws=settings$gaussian_draws,
      control_density_bandwidth=1.5*population$scale*cell$density_multiplier*cell$m^(-1/5),
      treated_density_bandwidth=1.5*population$scale*cell$density_multiplier*cell$n^(-1/5)),error=function(e)e)
    for (method in c("cdf","qte","cdf_l2")) if (applicable[method]) {
      if (inherits(comparison,"error")) {
        rows[[match(method,methods)]] <- simulation_method_row(
          cell_id,replication,method,"error",conditionMessage(comparison))
      } else attempt(method,comparison[[method]])
    }
  }
  if (applicable["did"]) attempt("did",mean_did_test(panel$control,panel$treated,settings$alpha))
  do.call(rbind,rows)
}

simulation_valid_checkpoint <- function(path,task,fingerprint) {
  if (!file.exists(path)) return(NULL)
  saved <- tryCatch(readRDS(path),error=function(e)NULL)
  if (is.null(saved)||!identical(saved$fingerprint,fingerprint)||
      !identical(saved$cell_id,task$cell_id)||
      !identical(saved$replications,task$replications)||
      !is.data.frame(saved$results)||nrow(saved$results)!=length(simulation_methods())*length(task$replications)) {
    stop("Invalid or incompatible checkpoint: ",path,
         ". Use a new output directory or inspect the damaged file.")
  }
  expected <- expand.grid(replication=task$replications,
                          method=simulation_methods(),stringsAsFactors=FALSE)
  keys <- paste(saved$results$replication,saved$results$method,sep=":")
  expected_keys <- paste(expected$replication,expected$method,sep=":")
  if (anyDuplicated(keys)||!setequal(keys,expected_keys)||
      any(saved$results$cell_id!=task$cell_id)||
      any(!saved$results$status %in% c("ok","error","unavailable","unsupported")))
    stop("Malformed checkpoint result rows: ",path)
  saved
}

simulation_cores <- function(cores=NULL) {
  allocation <- Sys.getenv("SLURM_CPUS_PER_TASK",unset="")
  if (nzchar(allocation)) {
    limit <- suppressWarnings(as.integer(allocation))
    if (is.na(limit)||limit<1L) stop("Invalid SLURM_CPUS_PER_TASK allocation.")
  } else {
    limit <- parallel::detectCores(logical=FALSE)
    if (is.na(limit)) limit <- 1L
  }
  if (is.null(cores)) cores <- if (nzchar(allocation)) limit else 1L
  if (length(cores)!=1L||!is.finite(cores)||cores<1||cores!=floor(cores)||cores>limit)
    stop("cores must be a positive integer no larger than the allocation (",limit,").")
  if (.Platform$OS.type=="windows"&&cores>1) stop("Parallel execution requires a Unix-like HPC host.")
  as.integer(cores)
}

run_simulation <- function(config,output,root,cores=NULL,overrides=list(),cells=NULL,
                            retry_failed=FALSE,profile="main") {
  settings <- simulation_defaults()
  if (!is.null(config$settings)) settings <- utils::modifyList(settings,config$settings)
  top_settings <- config[intersect(names(config),names(settings))]
  settings <- simulation_validate_settings(utils::modifyList(
    utils::modifyList(settings,top_settings),overrides))
  design <- config$design
  required <- c("cell_id","family","n","m","alternative","regime","C","rate","delta",
    "rank_margin","copula_control","copula_treated","kernel_multiplier","density_multiplier",
    "study","treated_law","mechanism","depletion")
  if (!is.data.frame(design)||!nrow(design)||!all(required %in% names(design))||
      anyNA(design$cell_id)||anyDuplicated(as.character(design$cell_id))) stop("Invalid simulation design.")
  cores <- simulation_cores(cores)
  selected <- as.character(design$cell_id)
  if (!is.null(cells)) {
    if (any(!cells %in% selected)) stop("Unknown --cells: ",paste(setdiff(cells,selected),collapse=","))
    selected <- selected[selected %in% cells]
  }
  if (!length(selected)) stop("No design cells selected.")
  source_hashes <- simulation_source_hashes(root)
  runtime <- list(R_version=R.version$version.string,
                  RNG=c("L'Ecuyer-CMRG","Inversion","Rejection"))
  fingerprint <- simulation_hash(list(settings=settings,design=design,
                                      source_hashes=source_hashes,profile=profile,runtime=runtime))
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  output <- normalizePath(output,mustWork=TRUE)
  manifest_path <- file.path(output,"manifest.rds")
  all_tasks <- simulation_task_plan(design,settings)
  tasks <- Filter(function(task) task$cell_id %in% selected,all_tasks)
  if (file.exists(manifest_path)) {
    manifest <- readRDS(manifest_path)
    if (!identical(manifest$fingerprint,fingerprint)) stop(
      "Output fingerprint differs: code, design, profile, settings or R version changed. Use a new output directory.")
  } else {
    manifest <- list(format_version=1L,fingerprint=fingerprint,profile=profile,
      settings=settings,design=design,source_hashes=source_hashes,
      runtime=runtime,
      seed_plan=simulation_seed_plan(design,settings),task_plan=all_tasks,
      created_at=format(Sys.time(),tz="UTC",usetz=TRUE),session_info=utils::sessionInfo())
  }
  manifest$selected_cell_ids <- selected
  manifest$selected_tasks <- tasks

  # Calculate fixed population quantities once in the parent process, before
  # forking. Each worker inherits the warmed deterministic normalization cache.
  # Quadrature never repeats for each replicate and never uses sampled outcomes.
  populations <- stats::setNames(vector("list",length(selected)),selected)
  constants <- vector("list",length(selected))
  for (index in seq_along(selected)) {
    cell <- design[match(selected[index],as.character(design$cell_id)),,drop=FALSE]
    prepared <- tryCatch({
      population <- simulation_population(cell)
      normalization <- population$shape_normalizer(as.character(cell$alternative),cell$delta)
      list(population=population,normalization=normalization)
    },error=function(e)e)
    if (inherits(prepared,"error")) {
      populations[[index]] <- prepared
      constants[[index]] <- data.frame(cell_id=selected[index],scale=NA_real_,
        shape_factor=NA_real_,shape_numerator=NA_real_,shape_denominator=NA_real_,
        shape_numerator_error=NA_real_,shape_denominator_error=NA_real_,
        status="error",error=conditionMessage(prepared),stringsAsFactors=FALSE)
    } else {
      populations[[index]] <- prepared$population
      normalization <- prepared$normalization
      constants[[index]] <- data.frame(cell_id=selected[index],scale=prepared$population$scale,
        shape_factor=normalization$factor,shape_numerator=normalization$numerator,
        shape_denominator=normalization$denominator,
        shape_numerator_error=normalization$numerator_error,
        shape_denominator_error=normalization$denominator_error,
        status="ok",error="",stringsAsFactors=FALSE)
    }
  }
  constants <- do.call(rbind,constants)
  previous_constants <- manifest$population_constants
  if (!is.null(previous_constants)) constants <- rbind(
    previous_constants[!previous_constants$cell_id %in% selected,,drop=FALSE],constants)
  constants <- constants[order(match(constants$cell_id,as.character(design$cell_id))),,drop=FALSE]
  rownames(constants) <- NULL
  manifest$population_constants <- constants
  simulation_atomic_rds(manifest,manifest_path)
  simulation_atomic_csv(design,file.path(output,"design.csv"))
  simulation_atomic_csv(constants,file.path(output,"population_constants.csv"))
  dir.create(file.path(output,"checkpoints"),showWarnings=FALSE)
  dir.create(file.path(output,"timings"),showWarnings=FALSE)
  # The batch launcher sets these before R starts too, to prevent nested BLAS
  # threading. Setting them here covers libraries that read them lazily.
  Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1",BLIS_NUM_THREADS="1")
  pending <- list()
  for (task in tasks) {
    saved <- simulation_valid_checkpoint(file.path(output,"checkpoints",task$file),task,fingerprint)
    if (is.null(saved)||(retry_failed&&any(saved$results$status=="error")))
      pending[[length(pending)+1L]] <- task
  }
  cat(sprintf("Selected %d cells, %d chunks; %d pending; %d cores.\n",
              length(selected),length(tasks),length(pending),cores))
  perform_task <- function(task) {
    start <- proc.time()[["elapsed"]]
    checkpoint <- file.path(output,"checkpoints",task$file)
    saved <- simulation_valid_checkpoint(checkpoint,task,fingerprint)
    wanted <- task$replications
    if (!is.null(saved)) wanted <- unique(saved$results$replication[saved$results$status=="error"])
    cell <- design[task$cell_index,,drop=FALSE]
    seeds <- manifest$seed_plan[[task$cell_id]]
    results <- lapply(wanted,function(replication)
      simulation_one_replication(cell,replication,seeds,settings,
                                 population=populations[[task$cell_id]]))
    rows <- do.call(rbind,results)
    if (!is.null(saved)) rows <- rbind(saved$results[!saved$results$replication %in% wanted,,drop=FALSE],rows)
    rows <- rows[order(rows$replication,match(rows$method,simulation_methods())),,drop=FALSE]
    rownames(rows) <- NULL
    simulation_atomic_rds(list(fingerprint=fingerprint,cell_id=task$cell_id,
      replications=task$replications,results=rows),checkpoint)
    elapsed <- proc.time()[["elapsed"]]-start
    simulation_atomic_rds(data.frame(cell_id=task$cell_id,chunk=task$chunk,
      replications_run=length(wanted),elapsed_seconds=elapsed,cores_requested=cores),
      file.path(output,"timings",task$file))
    cat(sprintf("Saved %s chunk %d (%d replicates; %d method errors).\n",
                task$cell_id,task$chunk,length(wanted),sum(rows$status=="error")))
    task$file
  }
  if (length(pending)) {
    if (cores==1L) results <- lapply(pending,perform_task) else
      results <- parallel::mclapply(pending,perform_task,mc.cores=cores,
        mc.preschedule=FALSE,mc.set.seed=FALSE)
    failures <- vapply(results,inherits,logical(1),what="try-error")
    if (any(failures)) stop("One or more chunk workers failed; completed atomic checkpoints remain resumable.")
  }
  complete <- vapply(all_tasks,function(task)
    !is.null(simulation_valid_checkpoint(file.path(output,"checkpoints",task$file),task,fingerprint)),logical(1))
  manifest$completed_tasks <- all_tasks[complete]
  manifest$remaining_tasks <- all_tasks[!complete]
  simulation_atomic_rds(manifest,manifest_path)
  summary <- summarize_simulation(output)
  selected_failures <- sum(summary$raw$status %in% c("error","unsupported")&summary$raw$cell_id %in% selected)
  if (selected_failures>0L) stop(sprintf(
    "%d selected method failures or unsupported references were recorded. Summaries and checkpoints are saved; inspect failures.csv. --retry-failed retries error rows only. Unsupported zero covariance requires a justified design or method change, not another random draw.",
    selected_failures))
  invisible(manifest)
}

simulation_atomic_csv <- function(data,path,gzip=FALSE) {
  temporary <- tempfile(".writing-",tmpdir=dirname(path))
  on.exit(unlink(temporary),add=TRUE)
  con <- if (gzip) gzfile(temporary,"wt") else file(temporary,"wt")
  tryCatch(utils::write.csv(data,con,row.names=FALSE,na=""),finally=close(con))
  if (!file.rename(temporary,path)) stop("Cannot replace ",path)
}

simulation_wilson <- function(successes,total) {
  if (!total) return(c(lower=NA_real_,upper=NA_real_))
  z <- stats::qnorm(.975)
  p <- successes/total
  center <- (p+z^2/(2*total))/(1+z^2/total)
  half <- z*sqrt(p*(1-p)/total+z^2/(4*total^2))/(1+z^2/total)
  c(lower=max(0,center-half),upper=min(1,center+half))
}

summarize_simulation <- function(output) {
  manifest <- readRDS(file.path(output,"manifest.rds"))
  pieces <- lapply(manifest$task_plan,function(task) {
    saved <- simulation_valid_checkpoint(file.path(output,"checkpoints",task$file),task,manifest$fingerprint)
    if (is.null(saved)) NULL else saved$results
  })
  raw <- do.call(rbind,pieces)
  if (is.null(raw)) stop("No checkpoints available to summarize.")
  design <- manifest$design
  metadata <- design[match(raw$cell_id,as.character(design$cell_id)),setdiff(names(design),"cell_id"),drop=FALSE]
  rownames(metadata) <- NULL
  raw <- cbind(raw,metadata)
  raw <- raw[order(match(raw$cell_id,as.character(design$cell_id)),raw$replication,
                   match(raw$method,simulation_methods())),,drop=FALSE]
  rownames(raw) <- NULL
  summaries <- paired <- list()
  index <- pair_index <- 0L
  planned <- manifest$settings$replications
  for (cell_id in as.character(design$cell_id)) {
    cell_rows <- raw[raw$cell_id==cell_id,,drop=FALSE]
    for (method in simulation_methods()) {
      records <- cell_rows[cell_rows$method==method,,drop=FALSE]
      available <- unname(simulation_applicable(design[match(cell_id,design$cell_id),,drop=FALSE])[method])
      completed <- sum(records$status=="ok")
      failed <- sum(records$status=="error")
      unsupported <- sum(records$status=="unsupported")
      rejections <- sum(records$reject[records$status=="ok"])
      complete <- available&&completed==planned&&failed==0L&&unsupported==0L
      rate <- if (complete) rejections/planned else NA_real_
      interval <- if (complete) simulation_wilson(rejections,planned) else c(NA_real_,NA_real_)
      index <- index+1L
      summaries[[index]] <- data.frame(cell_id=cell_id,method=method,
        available=available,planned=if (available) planned else 0L,completed=completed,failed=failed,
        unsupported=unsupported,
        unavailable=if (available) 0L else planned,
        pending=if (available) planned-completed-failed-unsupported else 0L,
        rejections=rejections,complete_cell=complete,rejection_rate=rate,
        monte_carlo_se=if (complete) sqrt(rate*(1-rate)/planned) else NA_real_,
        wilson_lower=interval[1],wilson_upper=interval[2],stringsAsFactors=FALSE)
      if (method!="proposed"&&available) {
        proposed <- cell_rows[cell_rows$method=="proposed"&cell_rows$status=="ok",,drop=FALSE]
        comparison <- records[records$status=="ok",,drop=FALSE]
        pair <- merge(proposed[,c("replication","reject")],
                      comparison[,c("replication","reject")],by="replication",suffixes=c("_proposed","_comparison"))
        differences <- as.integer(pair$reject_comparison)-as.integer(pair$reject_proposed)
        pair_index <- pair_index+1L
        paired[[pair_index]] <- data.frame(cell_id=cell_id,method=method,
          reference="proposed",planned=planned,complete_pairs=nrow(pair),
          complete_cell=nrow(pair)==planned,
          rejection_difference=if (nrow(pair)==planned) mean(differences) else NA_real_,
          paired_monte_carlo_se=if (nrow(pair)==planned&&planned>1L) stats::sd(differences)/sqrt(planned) else NA_real_,
          observed_difference=if (length(differences)) mean(differences) else NA_real_,
          stringsAsFactors=FALSE)
      }
    }
  }
  summary <- do.call(rbind,summaries)
  summary <- cbind(summary,design[match(summary$cell_id,design$cell_id),setdiff(names(design),"cell_id"),drop=FALSE])
  paired <- do.call(rbind,paired)
  if (!is.null(paired)) {
    half <- stats::qnorm(.975)*paired$paired_monte_carlo_se
    paired$difference_lower <- pmax(-1,paired$rejection_difference-half)
    paired$difference_upper <- pmin(1,paired$rejection_difference+half)
  }
  if (!is.null(paired)) paired <- cbind(paired,design[match(paired$cell_id,design$cell_id),setdiff(names(design),"cell_id"),drop=FALSE])
  failures <- raw[raw$status %in% c("error","unsupported"),,drop=FALSE]
  simulation_atomic_csv(raw,file.path(output,"raw.csv.gz"),gzip=TRUE)
  simulation_atomic_csv(summary,file.path(output,"summary.csv"))
  simulation_atomic_csv(paired,file.path(output,"paired_differences.csv"))
  simulation_atomic_csv(failures,file.path(output,"failures.csv"))
  timing_paths <- list.files(file.path(output,"timings"),pattern="\\.rds$",full.names=TRUE)
  if (length(timing_paths)) simulation_atomic_csv(do.call(rbind,lapply(timing_paths,readRDS)),
                                                 file.path(output,"execution_times.csv"))
  cat(sprintf("Summarized %d method rows; %d errors; %d complete cell-method results.\n",
              nrow(raw),nrow(failures),sum(summary$complete_cell)))
  invisible(list(raw=raw,summary=summary,paired=paired,failures=failures))
}

# Recreate one recorded replicate using its exact independent component seeds.
# Source the same R files first; the manifest fingerprint records their hashes.
reproduce_replication <- function(output,cell_id,replication) {
  manifest <- readRDS(file.path(output,"manifest.rds"))
  index <- match(as.character(cell_id),as.character(manifest$design$cell_id))
  if (is.na(index)||replication<1||replication>manifest$settings$replications)
    stop("Unknown cell or replication.")
  simulation_one_replication(manifest$design[index,,drop=FALSE],replication,
    manifest$seed_plan[[as.character(cell_id)]],manifest$settings)
}

simulation_parse_args <- function(args) {
  parsed <- list()
  flags <- c("list-design","retry-failed","help")
  allowed <- c(flags,"profile","cores","reps","gaussian-draws","null-draws","output","cells","chunk-size")
  index <- 1L
  while (index<=length(args)) {
    token <- args[index]
    if (!startsWith(token,"--")) stop("Unexpected argument: ",token)
    token <- substring(token,3L)
    equal <- regexpr("=",token,fixed=TRUE)[1]
    if (equal>0) {
      name <- substring(token,1L,equal-1L)
      value <- substring(token,equal+1L)
    } else {
      name <- token
      if (name %in% flags) value <- TRUE else {
        index <- index+1L
        if (index>length(args)||startsWith(args[index],"--")) stop("Missing value for --",name)
        value <- args[index]
      }
    }
    if (!name %in% allowed) stop("Unknown option --",name)
    parsed[[name]] <- value
    index <- index+1L
  }
  parsed
}
