#!/usr/bin/env Rscript
# Run the simulation studies of Section 4 and Appendix F.
# Usage, from the repository root:
#   SIM_CORES=2 Rscript --vanilla run_simulations.R smoke        # all stages, small settings
#   SIM_CORES=40 Rscript --vanilla run_simulations.R full 1      # one stage of the paper run
# Stages: 1 main_study, 2 transport_check, 3 whole_line (Study A), 4 strong_pairing (Study B),
#         5 coverage (Study C), 6 joint_quantile, 7 bootstrap_band.
# Output: results/<mode>/. Each stage calls the unchanged code in simulation/ or reporting/.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || !args[1] %in% c("smoke", "full") || length(args) > 2L)
  stop("Usage: Rscript --vanilla run_simulations.R smoke|full [stage 1-7]")
mode <- args[1]
stages <- if (length(args) == 2L) as.integer(args[2]) else 1:7
if (anyNA(stages) || any(!stages %in% 1:7)) stop("The stage must be a number from 1 to 7.")
script <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)
repo <- dirname(normalizePath(script, mustWork = TRUE))
cores <- as.integer(Sys.getenv("SIM_CORES", "2"))
if (is.na(cores) || cores < 1L) stop("SIM_CORES must be a positive integer.")
out <- file.path(repo, "results", mode)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
profile <- if (mode == "full") "confirm" else "smoke"

# Run one R script inside its package folder; stop the stage on failure.
run <- function(folder, script, ...) {
  arguments <- c("--vanilla", script, ...)
  cat("\n>>", folder, ":", paste(c("Rscript", arguments), collapse = " "), "\n")
  old <- setwd(file.path(repo, folder)); on.exit(setwd(old))
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(arguments))
  if (!identical(status, 0L)) stop("Command failed with status ", status, " in ", folder, ".")
}
need <- function(paths, stage) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    msg <- paste0("Stage ", stage, " needs the full results of earlier stages; missing:\n  ",
                  paste(sub(paste0(repo, "/"), "", missing, fixed = TRUE), collapse = "\n  "))
    if (mode == "smoke") { cat("\nSkipping stage", stage, "in smoke mode.", msg, "\n"); return(FALSE) }
    stop(msg)
  }
  TRUE
}
validated_additional <- FALSE
transport_cells <- "confirm_003,confirm_004,confirm_007,confirm_008,confirm_019,confirm_020,confirm_023,confirm_024"

for (stage in stages) {
  cat("\n================ Stage", stage, "(", mode, ") ================\n")
  if (stage == 1L) {
    # 216 settings: three shape changes x t in {0,.25,.5,.75} x n x m/n x rho; 2,000 datasets each.
    d <- file.path(out, "main_study")
    run("simulation/main_study", "tests/validate_package.R")
    run("simulation/main_study", "run_simulation.R", "--profile", profile, "--cores", cores,
        "--output", file.path(d, profile))
    run("simulation/main_study", "workflow/collect_paper_results.R", "--output", d, "--profiles", profile)
  } else if (stage == 2L) {
    # Additive and nonlinear maps; the paper uses the eight settings with n = 300 and rho = 0.99.
    d <- file.path(out, "transport_check")
    run("simulation/transport_check", "tests/validate_package.R")
    # Smoke mode keeps two replicates: with n = 40 and rho = 0.99 a later replicate can give a
    # singular joint-quantile covariance, which the runner records and then stops on by design.
    cells <- if (mode == "full") c("--cells", transport_cells) else c("--reps", "2")
    run("simulation/transport_check", "run_simulation.R", "--profile", profile, "--cores", cores,
        "--output", d, cells)
    run("simulation/transport_check", "workflow/collect_results.R", d)
  } else if (stage %in% 3:5) {
    study <- c("A", "B", "C")[stage - 2L]
    d <- file.path(out, "additional_studies", study)
    if (!validated_additional) {
      dir.create(file.path(out, "additional_studies"), recursive = TRUE, showWarnings = FALSE)
      run("simulation/additional_studies", "tests/validate_package.R", "--report",
          file.path(out, "additional_studies", "validation_report.txt"))
      validated_additional <- TRUE
    }
    run("simulation/additional_studies", "run_simulation.R", "--study", study, "--profile", profile,
        "--cores", cores, "--output", d)
    run("simulation/additional_studies", "workflow/collect_study.R", "--study", study, "--output", d)
  } else if (stage == 6L) {
    # Joint-quantile Wald test and matched-level comparison on the stage-1 datasets.
    m <- file.path(out, "main_study", "confirm")
    if (!need(file.path(m, c("manifest.rds", "raw.csv.gz")), stage)) next
    run("reporting", "add_joint_quantile_benchmark.R", m, file.path(out, "joint_quantile"), cores)
    run("reporting", "compare_at_null_rate.R", m, file.path(out, "null_rate_comparison"))
  } else if (stage == 7L) {
    # Bootstrap uniform band on the stage-2 datasets (replayed exactly from the recorded streams).
    band_inputs <- file.path(repo, "simulation/bootstrap_band/data",
      c("confirm_design.csv", "confirm_generator_seeds.rds", "original_confirm.csv.gz",
        "r2_design.csv", "r2_generator_seeds.rds", "original_r2.csv.gz",
        "rho999_design.csv", "rho999_generator_seeds.rds", "original_rho999.csv.gz"))
    if (!all(file.exists(band_inputs))) {
      sources <- file.path(out, c("main_study/confirm/manifest.rds", "main_study/confirm/raw.csv.gz",
        "joint_quantile/joint_quantile_raw.csv", "transport_check/manifest.rds", "transport_check/raw.csv.gz",
        "additional_studies/B/manifest_slim.rds", "additional_studies/B/raw.csv.gz"))
      if (!need(sources, stage)) next
      run("simulation/bootstrap_band", "workflow/extract_original.R", out)
    }
    d <- file.path(out, "bootstrap_band")
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    run("simulation/bootstrap_band", "tests/validate_package.R", "--report", file.path(d, "validation_report.txt"))
    studies <- strsplit(Sys.getenv("BOOT_STUDIES", "r2"), ",")[[1]]
    for (s in studies) {
      reps <- if (mode == "smoke") c("--reps", "10") else character()
      run("simulation/bootstrap_band", "run_bootstrap.R", "--study", s, "--cores", cores,
          "--output", file.path(d, s), reps)
      run("simulation/bootstrap_band", "workflow/summarize.R", "--study", s, "--output", file.path(d, s))
    }
  }
  cat("Finished stage ", stage, ".\n", sep = "")
}
