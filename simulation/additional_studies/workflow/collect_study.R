#!/usr/bin/env Rscript
# Collect one study output directory without refitting anything.
# Usage: Rscript workflow/collect_study.R --study A|B|C --output results/A
# Writes (in the output directory): raw.csv.gz, summary.csv (Wilson intervals),
# paired_differences.csv (frozen: comparison minus proposed) and
# paired_proposed_minus_comparison.csv, failures.csv, execution_times.csv,
# timing_by_cell.csv, diagnostics_by_cell_method.csv, tables/*.csv,
# figures/*, manifest_slim.rds (manifest without the seed plan), RESULTS_STATUS.txt;
# Study A also reproduction_vs_stored_summary.csv; Study C coverage tables.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
package_root <- dirname(dirname(normalizePath(script,mustWork=TRUE)))
args <- commandArgs(TRUE)
get_arg <- function(name) { i <- which(args==name); if (length(i)==1L&&i<length(args)) args[i+1L] else NULL }
study <- get_arg("--study"); output <- get_arg("--output")
if (is.null(study)||!study %in% c("A","B","C")||is.null(output))
  stop("Usage: Rscript workflow/collect_study.R --study A|B|C --output DIRECTORY")
revision_study <- study
source(file.path(package_root,"load.R"))
source(file.path(package_root,"workflow","make_figures.R"))
output <- normalizePath(output,mustWork=TRUE)
manifest <- readRDS(file.path(output,"manifest.rds"))
result <- summarize_simulation(output)
raw <- result$raw; summary <- result$summary; paired <- result$paired
design <- manifest$design
tables <- file.path(output,"tables"); dir.create(tables,showWarnings=FALSE)
write_csv <- function(x,name,dir=tables) utils::write.csv(x,file.path(dir,name),row.names=FALSE,na="")
design_cols <- c("n","m","ratio","copula_treated","mechanism","depletion","alternative")

# Slim manifest for the return archive.
slim <- manifest[setdiff(names(manifest),c("seed_plan","task_plan","selected_tasks","completed_tasks","remaining_tasks"))]
slim$completed_task_count <- length(manifest$completed_tasks); slim$planned_task_count <- length(manifest$task_plan)
saveRDS(slim,file.path(output,"manifest_slim.rds"),version=3)
write_csv(data.frame(file=names(manifest$source_hashes),md5=unname(manifest$source_hashes)),"source_hashes.csv",output)

# Timing.
times_path <- file.path(output,"execution_times.csv")
if (file.exists(times_path)) {
  times <- read.csv(times_path,stringsAsFactors=FALSE)
  agg <- do.call(rbind,lapply(split(times,times$cell_id),function(d) data.frame(cell_id=d$cell_id[1],
    replications=sum(d$replications_run),elapsed_seconds=sum(d$elapsed_seconds),
    seconds_per_replication=sum(d$elapsed_seconds)/max(1,sum(d$replications_run)))))
  agg <- cbind(agg,design[match(agg$cell_id,design$cell_id),design_cols])
  write_csv(agg,"timing_by_cell.csv",output)
}
complete_all <- all(summary$complete_cell[summary$available])
selected <- manifest$selected_cell_ids
status_lines <- c(paste("Study:",study),paste("Profile:",manifest$profile),
  paste("Fingerprint:",manifest$fingerprint),paste("R:",manifest$runtime$R_version),
  paste("Master seed:",manifest$settings$master_seed),
  paste("Replications per cell:",manifest$settings$replications),
  paste("Reference draws (Gaussian / chi-square):",manifest$settings$gaussian_draws,"/",manifest$settings$null_draws),
  paste("Cells in design:",nrow(design),"; selected in the last run:",length(selected)),
  paste("Checkpoint tasks completed:",length(manifest$completed_tasks),"of",length(manifest$task_plan)),
  paste("All applicable cell-method results complete:",complete_all),
  paste("Method rows:",nrow(raw),"; errors:",sum(raw$status=="error"),"; unsupported:",sum(raw$status=="unsupported")))

if (study %in% c("A","B")) {
  info <- revision_df_method_info()
  write_csv(info,"new_methods_and_theory_coverage.csv")
  if (!is.null(paired)) {
    pm <- paired
    pm$proposed_minus_comparison <- -pm$rejection_difference
    pm$lower <- -pm$difference_upper; pm$upper <- -pm$difference_lower
    write_csv(pm[,c("cell_id","method",design_cols,"complete_pairs","proposed_minus_comparison","lower","upper",
      "paired_monte_carlo_se")],"paired_proposed_minus_comparison.csv",output)
  }
  # Wide rejection table (manuscript Table 2 / supplement tables).
  ok <- summary[summary$available,]
  wide <- design[,c("cell_id",design_cols)]
  for (method in simulation_methods()) {
    x <- ok[ok$method==method,]
    if (!nrow(x)) next
    j <- match(wide$cell_id,x$cell_id)
    wide[[paste0(method,"_rate")]] <- x$rejection_rate[j]
    wide[[paste0(method,"_lower")]] <- x$wilson_lower[j]
    wide[[paste0(method,"_upper")]] <- x$wilson_upper[j]
  }
  write_csv(wide,"rejection_rates_by_cell_wide.csv")
  write_csv(wide[wide$ratio==6&abs(wide$depletion-.5)<1e-12,],"main_power_t050_m6.csv")
  # Null rates pooled over the three mechanism-labelled runs of the same null law.
  nul <- ok[ok$depletion==0&ok$complete_cell,]
  if (nrow(nul)) {
    key <- interaction(nul$n,nul$ratio,nul$copula_treated,nul$method,drop=TRUE)
    pooled <- do.call(rbind,lapply(split(nul,key),function(d) {
      k <- sum(d$rejections); N <- sum(d$planned); w <- simulation_wilson(k,N)
      data.frame(n=d$n[1],ratio=d$ratio[1],copula_treated=d$copula_treated[1],method=d$method[1],
        cells=nrow(d),rejections=k,replications=N,rejection_rate=k/N,wilson_lower=w[[1]],wilson_upper=w[[2]])
    }))
    pooled <- pooled[order(pooled$n,pooled$ratio,pooled$copula_treated,match(pooled$method,simulation_methods())),]
    write_csv(pooled,"null_rates_pooled_over_mechanisms.csv")
  }
  # Diagnostics by cell and method (trace split, grid sizes, representation check).
  fm <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  diag <- do.call(rbind,lapply(split(raw,paste(raw$cell_id,raw$method)),function(d) data.frame(
    cell_id=d$cell_id[1],method=d$method[1],ok=sum(d$status=="ok"),mean_statistic=fm(d$statistic),
    mean_trace=fm(d$trace),mean_treated_trace=fm(d$treated_trace),mean_control_trace=fm(d$control_trace),
    mean_control_share=fm(d$control_trace/d$trace),mean_trace_mc=fm(d$trace_mc),
    mean_density_floor_fraction=fm(d$density_floor_fraction),mean_grid_intervals=fm(d$grid_intervals),
    max_relative_laplace_representation_gap=if (any(is.finite(d$statistic_representation_gap)))
      max(abs(d$statistic_representation_gap/d$squared_discrepancy),na.rm=TRUE) else NA_real_)))
  diag <- cbind(diag,design[match(diag$cell_id,design$cell_id),design_cols])
  write_csv(diag,"diagnostics_by_cell_method.csv",output)
  if (study=="A") {
    stored <- read.csv(file.path(package_root,"tests","reference","stored_confirmation_summary.csv"),stringsAsFactors=FALSE)
    frozen_methods <- frozen_env$simulation_methods()
    cur <- summary[summary$method %in% frozen_methods,c("cell_id","method","available","completed","rejections","complete_cell")]
    cmp <- merge(cur,stored[,c("cell_id","method","completed","rejections","complete_cell")],
                 by=c("cell_id","method"),suffixes=c("_recomputed","_stored"))
    cmp <- cmp[cmp$available&cmp$complete_cell_recomputed,]
    cmp$equal <- cmp$rejections_recomputed==cmp$rejections_stored
    full_reps <- manifest$settings$replications==2000L&&manifest$settings$gaussian_draws==4999L&&
                 manifest$settings$null_draws==4999L
    write_csv(cmp,"reproduction_vs_stored_summary.csv",output)
    status_lines <- c(status_lines,if (full_reps) sprintf(
      "Existing methods vs stored confirmation summary: rejection counts equal in %d of %d complete cell-method results (max |difference| %s).",
      sum(cmp$equal),nrow(cmp),if (nrow(cmp)) max(abs(cmp$rejections_recomputed-cmp$rejections_stored)) else NA) else
      "Existing methods vs stored summary: not comparable (bounded profile with fewer replications or draws).")
  }
  figs <- make_revision_figures_AB(summary,paired,file.path(output,"figures"),study)
  status_lines <- c(status_lines,"New methods: energy (W = Lebesgue), cvm_normal (W = N(3,1)) and laplace are covered by Prop. S.5.12;",
    "cvm_obs uses the random plug-in weight dF_obs and is outside the literal statement (fixed W).",
    "Rejection differences in paired_differences.csv are comparison minus proposed (frozen convention);",
    "paired_proposed_minus_comparison.csv gives proposed minus comparison with reversed intervals.",
    "omit_control is inapplicable in these mechanism cells (frozen runner): its rows are status 'unavailable'.")
} else {
  ok <- raw[raw$status=="ok",]
  measures <- c("reported_covers","wald_covers","triangle_covers","band_covers","band_excludes_zero","band_sign_error","reject")
  long <- list()
  for (cell in design$cell_id) {
    d <- ok[ok$cell_id==cell,]
    planned <- manifest$settings$replications
    for (measure in measures) {
      v <- as.logical(d[[measure]])
      k <- sum(v,na.rm=TRUE); N <- sum(!is.na(v))
      w <- if (N) simulation_wilson(k,N) else c(NA_real_,NA_real_)
      long[[length(long)+1L]] <- data.frame(cell_id=cell,measure=measure,successes=k,replications=N,
        planned=planned,complete=N==planned,rate=if (N) k/N else NA_real_,
        wilson_lower=w[[1]],wilson_upper=w[[2]])
    }
  }
  long <- do.call(rbind,long)
  long <- cbind(long,design[match(long$cell_id,design$cell_id),c(design_cols,"variant")])
  write_csv(long,"coverage_long.csv")
  fm <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  fs <- function(x) if (sum(is.finite(x))>1) stats::sd(x[is.finite(x)]) else NA_real_
  wide <- do.call(rbind,lapply(design$cell_id,function(cell) {
    d <- ok[ok$cell_id==cell,]
    data.frame(cell_id=cell,replications=nrow(d),true_sqrtT=fm(d$true_sqrtT),true_T=fm(d$true_T),
      mean_V=fm(d$V),sd_V=fs(d$V),omega=fm(d$omega),sd_V_times_sqrt_omega=fs(d$V)*sqrt(fm(d$omega)),
      mean_sigma_hat=fm(d$sigma_hat),median_sigma_hat=if (nrow(d)) stats::median(d$sigma_hat) else NA_real_,
      mean_reported_length=fm(d$reported_upper-d$reported_lower),mean_wald_length=fm(d$wald_upper-d$wald_lower),
      mean_band_halfwidth=fm(d$band_halfwidth),mean_band_critical=fm(d$band_critical),
      true_sup_f0=fm(d$true_sup_f0),mean_excluded_fraction=fm(d$band_excludes_zero_fraction),
      mean_sigma2_control_component=fm(d$sigma2_control_component))
  }))
  for (measure in measures) {
    x <- long[long$measure==measure,]
    j <- match(wide$cell_id,x$cell_id)
    wide[[paste0(measure,"_rate")]] <- x$rate[j]
    wide[[paste0(measure,"_lower")]] <- x$wilson_lower[j]
    wide[[paste0(measure,"_upper")]] <- x$wilson_upper[j]
  }
  wide <- cbind(wide,design[match(wide$cell_id,design$cell_id),design_cols])
  write_csv(wide,"coverage_by_cell_wide.csv")
  write_csv(wide[wide$mechanism==3&wide$ratio==6,],"coverage_skewness_m6.csv")
  long_complete <- long[long$complete,]
  figs <- make_revision_figures_C(long_complete,file.path(output,"figures"))
  status_lines <- c(status_lines,
    "reported interval: lower endpoint max(0, V - z sigma_hat/sqrt(omega)) if the test rejects, else 0 (Prop. S.5.19(i));",
    "wald interval: V +- z sigma_hat/sqrt(omega) (Theorem 3.11, valid for T > 0); triangle: Prop. S.5.19(ii).",
    "band: f_nm +- c/sqrt(omega) on 201 points over [3-L-1, 3+L+1]; coverage is simultaneous coverage of the true f0.",
    "Truth f0 and T by 200-node Gauss-Legendre quadrature from the population densities (validated against Monte Carlo).")
}
status_lines <- c(status_lines,if (complete_all) "STATUS: COMPLETE" else "STATUS: PARTIAL (bounded profile or unfinished run)")
writeLines(status_lines,file.path(output,"RESULTS_STATUS.txt"))
cat(status_lines,sep="\n")
if (any(raw$status=="error")) quit(status=2L)
