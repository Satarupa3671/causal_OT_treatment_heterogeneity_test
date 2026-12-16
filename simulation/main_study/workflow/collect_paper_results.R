#!/usr/bin/env Rscript
# Verify and gather fixed simulation results, without rerunning methods.
# Source profiles remain separate; repeated settings are never pooled.
# Confirmation: Rscript workflow/collect_paper_results.R --output results
# Exploratory: Rscript workflow/collect_paper_results.R --output results --profiles explore
# Diagnostic: Rscript workflow/collect_paper_results.R --output diagnostics --profiles smoke

collect_simulation_results <- function(root, output,
    profiles = "confirm") {
  root <- normalizePath(root, mustWork = TRUE)
  output <- normalizePath(output, mustWork = TRUE)
  all_profiles <- "confirm"
  additions <- "explore"
  if (!length(profiles) || anyDuplicated(profiles) || any(!profiles %in% c(all_profiles, additions, "smoke")) ||
      ("smoke" %in% profiles && length(profiles) != 1L))
    stop("Select distinct production profiles, or smoke alone for diagnostic collection.")
  helpers <- new.env(parent = environment())
  sys.source(file.path(root, "R", "design.R"), helpers)
  sys.source(file.path(root, "R", "runner.R"), helpers)
  sys.source(file.path(root, "workflow", "make_figures.R"), helpers)
  sys.source(file.path(root, "R", "dgp.R"), helpers)
  sys.source(file.path(root, "workflow", "describe_populations.R"), helpers)
  required <- c("manifest.rds", "summary.csv", "paired_differences.csv", "raw.csv.gz",
                "failures.csv", "design.csv", "population_constants.csv", "execution_times.csv")
  methods <- helpers$simulation_methods()
  current_hashes <- helpers$simulation_source_hashes(root)
  summaries <- pairs <- designs <- constants <- coverage <- failures_all <- unsupported_all <- list()
  blocked <- character()
  require_columns <- function(table, columns, label) {
    if (!all(columns %in% names(table))) stop(label, ": required columns are missing.")
  }
  equal_values <- function(actual, expected, label) {
    if (length(actual) != length(expected) || any(xor(is.na(actual), is.na(expected))))
      stop(label, ": missing or inconsistent values.")
    keep <- !is.na(expected)
    if (!any(keep)) return(invisible(TRUE))
    if (is.numeric(expected)) {
      if (!is.numeric(actual) || any(!is.finite(actual[keep]) & is.finite(expected[keep])) ||
          any(abs(actual[keep] - expected[keep]) > 1e-12, na.rm = TRUE) ||
          any(is.infinite(actual[keep]) != is.infinite(expected[keep])))
        stop(label, ": numeric values do not match the raw records or design.")
    } else if (!identical(as.character(actual[keep]), as.character(expected[keep])))
      stop(label, ": values do not match the raw records or design.")
    invisible(TRUE)
  }
  check_table <- function(actual, expected, keys, label) {
    require_columns(actual, names(expected), label)
    key <- function(x) do.call(paste, c(x[keys], sep = ":"))
    actual_keys <- key(actual)
    expected_keys <- key(expected)
    if (anyDuplicated(actual_keys) || !setequal(actual_keys, expected_keys))
      stop(label, ": missing or duplicated rows.")
    actual <- actual[match(expected_keys, actual_keys), , drop = FALSE]
    for (column in names(expected)) equal_values(actual[[column]], expected[[column]], paste(label, column))
    invisible(TRUE)
  }
  for (profile in profiles) {
    path <- file.path(output, profile)
    missing <- required[!file.exists(file.path(path, required))]
    if (length(missing)) stop(profile, ": missing ", paste(missing, collapse = ", "))
    manifest <- readRDS(file.path(path, "manifest.rds"))
    expected <- helpers$make_design(profile)
    if (!identical(manifest$profile, profile) ||
        !isTRUE(all.equal(manifest$design, expected$design, check.attributes = FALSE)) ||
        !identical(manifest$settings, expected$settings))
      stop(profile, ": results do not match the prespecified full design/settings.")
    expected_tasks <- helpers$simulation_task_plan(expected$design, expected$settings)
    if (!all(c("task_plan", "completed_tasks", "remaining_tasks") %in% names(manifest)) ||
        !identical(manifest$task_plan, expected_tasks) ||
        !identical(manifest$completed_tasks, expected_tasks) || length(manifest$remaining_tasks))
      stop(profile, ": the full checkpoint plan has not completed.")
    if (!identical(manifest$source_hashes, current_hashes))
      stop(profile, ": source hashes differ; collect with the matching package.")
    fingerprint <- helpers$simulation_hash(list(settings = manifest$settings, design = manifest$design,
      source_hashes = manifest$source_hashes, profile = profile, runtime = manifest$runtime))
    if (!identical(manifest$fingerprint, fingerprint)) stop(profile, ": manifest fingerprint is inconsistent.")
    design_file <- read.csv(file.path(path, "design.csv"), stringsAsFactors = FALSE)
    check_table(design_file, expected$design, "cell_id", paste(profile, "design"))
    table <- read.csv(file.path(path, "summary.csv"), stringsAsFactors = FALSE)
    require_columns(table, c("cell_id", "method", "available", "complete_cell", "failed", "unsupported",
      "unavailable", "pending", "completed", "planned", "rejection_rate", "rejections", "monte_carlo_se",
      "wilson_lower", "wilson_upper"), paste(profile, "summary"))
    expected_keys <- as.vector(outer(expected$design$cell_id, methods, paste, sep = ":"))
    keys <- paste(table$cell_id, table$method, sep = ":")
    if (anyDuplicated(keys) || !setequal(keys, expected_keys))
      stop(profile, ": missing or duplicated cell-method summary rows.")
    raw <- read.csv(file.path(path, "raw.csv.gz"), stringsAsFactors = FALSE)
    require_columns(raw, c("cell_id", "replication", "method", "status", "inference_status", "method_role",
                          "reject", "pvalue", "critical"), paste(profile, "raw"))
    reps <- expected$settings$replications
    raw_keys <- paste(raw$cell_id, raw$method, raw$replication, sep = ":")
    if (anyDuplicated(raw_keys) || nrow(raw) != nrow(expected$design) * length(methods) * reps ||
        any(!raw$cell_id %in% expected$design$cell_id) || any(!raw$method %in% methods) ||
        anyNA(raw$replication) || any(!raw$replication %in% seq_len(reps)) ||
        anyNA(raw$status) || any(!raw$status %in% c("ok", "error", "unavailable", "unsupported")))
      stop(profile, ": malformed, incomplete or duplicated raw records.")
    require_columns(raw, names(expected$design), paste(profile, "raw design metadata"))
    for (column in setdiff(names(expected$design), "cell_id"))
      equal_values(raw[[column]], expected$design[[column]][match(raw$cell_id, expected$design$cell_id)],
                   paste(profile, "raw", column))
    if (any(raw$status == "ok" & (is.na(raw$reject) | is.na(raw$pvalue) | is.na(raw$critical))) ||
        any(raw$status == "ok" & (!is.finite(raw$pvalue) | raw$pvalue < 0 | raw$pvalue > 1)) ||
        any(raw$status == "ok" & raw$reject != (raw$pvalue <= expected$settings$alpha), na.rm = TRUE))
      stop(profile, ": available raw inference is inconsistent.")
    expected_roles <- vapply(raw$method, helpers$simulation_method_role, character(1))
    equal_values(raw$method_role, unname(expected_roles), paste(profile, "raw method roles"))
    if (any(raw$status == "unavailable" & (!is.na(raw$reject) | !is.na(raw$pvalue) | !is.na(raw$critical))))
      stop(profile, ": inapplicable rows must have missing inference.")
    unsupported <- raw$status == "unsupported"
    if (any(unsupported & (is.na(raw$inference_status) | raw$inference_status != "unavailable_zero_covariance")) ||
        any(unsupported & (!is.na(raw$reject) | !is.na(raw$pvalue) | !is.na(raw$critical))))
      stop(profile, ": unsupported rows must retain the explicit unavailable-zero-covariance status and missing inference.")
    calculated <- calculated_pairs <- list()
    for (cell_index in seq_len(nrow(expected$design))) {
      cell <- expected$design[cell_index, , drop = FALSE]
      cell_rows <- raw[raw$cell_id == cell$cell_id, , drop = FALSE]
      applicability <- helpers$simulation_applicable(cell)
      if (!setequal(names(applicability), methods) || anyNA(applicability))
        stop("Malformed method applicability.")
      for (method in methods) {
        records <- cell_rows[cell_rows$method == method, , drop = FALSE]
        available <- unname(applicability[method])
        if (nrow(records) != reps || (available && any(records$status == "unavailable")) ||
            (!available && any(records$status != "unavailable")))
          stop(profile, ": raw availability does not match the design for ", cell$cell_id, "/", method)
        completed <- sum(records$status == "ok")
        failed <- sum(records$status == "error")
        unsupported_count <- sum(records$status == "unsupported")
        rejections <- sum(records$reject[records$status == "ok"])
        complete <- available && completed == reps && failed == 0L && unsupported_count == 0L
        rate <- if (complete) rejections / reps else NA_real_
        interval <- if (complete) helpers$simulation_wilson(rejections, reps) else c(NA_real_, NA_real_)
        calculated[[length(calculated) + 1L]] <- data.frame(cell_id = cell$cell_id, method = method,
          available = available, planned = if (available) reps else 0L, completed = completed,
          failed = failed, unsupported = unsupported_count, unavailable = if (available) 0L else reps,
          pending = if (available) reps - completed - failed - unsupported_count else 0L,
          rejections = rejections, complete_cell = complete, rejection_rate = rate,
          monte_carlo_se = if (complete) sqrt(rate * (1 - rate) / reps) else NA_real_,
          wilson_lower = interval[1L], wilson_upper = interval[2L], stringsAsFactors = FALSE)
        if (available && method != "proposed") {
          proposed <- cell_rows[cell_rows$method == "proposed" & cell_rows$status == "ok", , drop = FALSE]
          comparison <- records[records$status == "ok", , drop = FALSE]
          pair <- merge(proposed[, c("replication", "reject")], comparison[, c("replication", "reject")],
                        by = "replication", suffixes = c("_proposed", "_comparison"))
          difference <- as.integer(pair$reject_comparison) - as.integer(pair$reject_proposed)
          complete_pairs <- nrow(pair)
          pair_rate <- if (complete_pairs == reps) mean(difference) else NA_real_
          pair_se <- if (complete_pairs == reps && reps > 1L) stats::sd(difference) / sqrt(reps) else NA_real_
          half <- stats::qnorm(.975) * pair_se
          calculated_pairs[[length(calculated_pairs) + 1L]] <- data.frame(cell_id = cell$cell_id, method = method,
            reference = "proposed", planned = reps, complete_pairs = complete_pairs,
            complete_cell = complete_pairs == reps, rejection_difference = pair_rate,
            paired_monte_carlo_se = pair_se, observed_difference = if (length(difference)) mean(difference) else NA_real_,
            difference_lower = pmax(-1, pair_rate - half), difference_upper = pmin(1, pair_rate + half),
            stringsAsFactors = FALSE)
        }
      }
    }
    calculated <- do.call(rbind, calculated)
    check_table(table, calculated, c("cell_id", "method"), paste(profile, "summary"))
    # Require the design metadata in both summary tables to agree as well.
    for (column in setdiff(names(expected$design), "cell_id"))
      equal_values(table[[column]], expected$design[[column]][match(table$cell_id, expected$design$cell_id)],
                   paste(profile, "summary", column))
    paired <- read.csv(file.path(path, "paired_differences.csv"), stringsAsFactors = FALSE)
    calculated_pairs <- do.call(rbind, calculated_pairs)
    check_table(paired, calculated_pairs, c("cell_id", "method"), paste(profile, "paired comparisons"))
    for (column in setdiff(names(expected$design), "cell_id"))
      equal_values(paired[[column]], expected$design[[column]][match(paired$cell_id, expected$design$cell_id)],
                   paste(profile, "paired", column))
    failures <- read.csv(file.path(path, "failures.csv"), stringsAsFactors = FALSE)
    check_table(failures, raw[raw$status %in% c("error", "unsupported"), , drop = FALSE], c("cell_id", "method", "replication"),
                paste(profile, "failures"))
    pop <- read.csv(file.path(path, "population_constants.csv"), stringsAsFactors = FALSE)
    if (!all(c("cell_id", "status") %in% names(pop)) || nrow(pop) != nrow(expected$design) ||
        anyDuplicated(pop$cell_id) || !setequal(pop$cell_id, expected$design$cell_id))
      stop(profile, ": incomplete population constants.")
    summaries[[profile]] <- cbind(source_profile = profile, table)
    pairs[[profile]] <- cbind(source_profile = profile, paired)
    designs[[profile]] <- cbind(source_profile = profile, expected$design)
    constants[[profile]] <- cbind(source_profile = profile, pop)
    failures_all[[profile]] <- cbind(source_profile = rep(profile, nrow(failures)), failures)
    unsupported_all[[profile]] <- cbind(source_profile = rep(profile, sum(unsupported)), raw[unsupported, , drop = FALSE])
    coverage[[profile]] <- data.frame(profile = profile, cells = nrow(expected$design),
      replications_per_cell = reps, total_datasets = reps * nrow(expected$design),
      applicable_cell_method_results = sum(calculated$available),
      complete_cell_method_results = sum(calculated$complete_cell),
      completed_method_records = sum(calculated$completed), failed = sum(calculated$failed),
      unsupported = sum(calculated$unsupported), unavailable = sum(calculated$unavailable),
      pending = sum(calculated$pending), population_failures = sum(is.na(pop$status) | pop$status != "ok"),
      gaussian_draws = expected$settings$gaussian_draws, null_draws = expected$settings$null_draws,
      stringsAsFactors = FALSE)
    if (any(calculated$failed > 0L) || any(calculated$unsupported > 0L) ||
        any(calculated$pending > 0L) || any(!calculated$complete_cell[calculated$available]) ||
        anyNA(pop$status) || any(pop$status != "ok")) blocked <- c(blocked, profile)
    rm(raw, cell_rows)
  }
  # Discover every design field, including new treatment laws. Repeated settings
  # are identified without treating them as additional independent replications.
  all_design <- do.call(rbind, designs)
  settings_columns <- setdiff(names(all_design), c("source_profile", "cell_id", "study"))
  settings_keys <- apply(all_design[, settings_columns, drop = FALSE], 1L, paste, collapse = "|")
  first <- match(settings_keys, settings_keys)
  all_design$same_setting_as <- ifelse(first == seq_along(first), "", all_design$cell_id[first])
  name <- if (setequal(profiles, all_profiles)) "mechanism" else if (setequal(profiles, additions))
    "exploratory" else if (identical(profiles, "smoke")) "diagnostic" else "selected"
  collected <- file.path(output, name)
  dir.create(collected, recursive = TRUE, showWarnings = FALSE)
  combined <- do.call(rbind, summaries)
  completion <- do.call(rbind, coverage)
  helpers$simulation_atomic_csv(combined, file.path(collected, "all_rejection_results.csv"))
  helpers$simulation_atomic_csv(do.call(rbind, pairs), file.path(collected, "all_paired_differences.csv"))
  helpers$simulation_atomic_csv(all_design, file.path(collected, "all_designs.csv"))
  helpers$simulation_atomic_csv(do.call(rbind, constants), file.path(collected, "all_population_constants.csv"))
  helpers$simulation_atomic_csv(completion, file.path(collected, "completion_summary.csv"))
  helpers$simulation_atomic_csv(do.call(rbind, failures_all), file.path(collected, "all_failures.csv"))
  helpers$simulation_atomic_csv(do.call(rbind, unsupported_all), file.path(collected, "all_unsupported_results.csv"))
  helpers$make_simulation_figures(combined, file.path(collected, "figures"))
  helpers$describe_populations(file.path(collected,"population_mechanisms"))
  lines <- c(paste0("Source profiles: ", paste(profiles, collapse = ", "), "."),
    sprintf("Verified %d cells and %d datasets; replication counts and draw counts are listed per profile in completion_summary.csv.",
            sum(completion$cells), sum(completion$total_datasets)),
    sprintf("Method records: %d completed; %d failed; %d unsupported; %d inapplicable; %d pending.",
      sum(completion$completed_method_records), sum(completion$failed), sum(completion$unsupported),
      sum(completion$unavailable), sum(completion$pending)),
    sprintf("Complete applicable cell-method summaries: %d of %d; population failures: %d.",
      sum(completion$complete_cell_method_results), sum(completion$applicable_cell_method_results), sum(completion$population_failures)),
    "Design/settings, task completion, source hashes, fingerprints, raw records and recomputed summaries were verified.",
    "All source profiles remain separate. Repeated settings are never pooled.",
    "Rejection differences are comparator minus proposed on the same datasets; all applicable comparators are retained.",
    "Null rejection rates and distributional alternatives are shown separately with Monte Carlo uncertainty; incomplete results have no reported rate.",
    "Under mean-preserving spread and shape alternatives, the mean-change method remains under its own null; its rejection rate is not distributional power.",
    "Squared CDF is a custom finite-grid comparison using the same CDF coordinates and Gaussian draws; it is not an exact published CvM reproduction.",
    "The omitted-map procedure is an intentionally incomplete diagnostic, not a valid competing test when n/m has a positive finite limit.",
    "All polynomial alternatives preserve the mean; mean-change rejection is not power against a false mean null.",
    "Confirmation uses independent streams from exploration. Every prespecified mechanism, intensity and pairing setting is retained.",
    "An exact-zero covariance makes first-order inference unavailable; this guard does not establish uniform validity near zero.",
    "No observations are resampled. No fitting, bandwidth selection, method selection, or pooling occurs during collection.",
    if (identical(profiles, "smoke")) "Smoke is a computational diagnostic only; its small replication count cannot establish size or power.",
    if (identical(profiles, "explore")) "Exploratory results describe the complete candidate grid; no general superiority claim follows from this mechanism-focused design.",
    if (length(blocked)) paste0("TRANSFER ARCHIVE BLOCKED: failed, unsupported, incomplete or population-failure results in ",
                               paste(blocked, collapse = ", "), ". Collected records and figures are retained.") else
      "All selected prespecified results are complete without recorded failures or unsupported inference; eligible for a verified transfer archive.")
  writeLines(lines, file.path(collected, "RESULTS_README.txt"))
  if (length(blocked)) stop("Final archive blocked by failed, unsupported or incomplete results in ",
                            paste(blocked, collapse = ", "), "; collected CSVs and figures remain in ", collected)
  archive <- file.path(dirname(output), paste0(name, "_results.tar.gz"))
  old_directory <- getwd()
  on.exit(setwd(old_directory), add = TRUE)
  setwd(dirname(output))
  relative_output <- basename(output)
  files <- c(unlist(lapply(profiles, function(p) file.path(relative_output, p, required))),
    file.path(relative_output, name, list.files(collected, recursive = TRUE, full.names = FALSE)))
  temporary_archive <- tempfile(paste0(".", name, "-results-"), tmpdir = dirname(archive), fileext = ".tar.gz")
  on.exit(unlink(temporary_archive), add = TRUE)
  status <- withCallingHandlers(utils::tar(temporary_archive, files = files, compression = "gzip", tar = "internal"),
                               warning = function(w) stop(conditionMessage(w)))
  if ((is.numeric(status) && any(status != 0)) || !file.exists(temporary_archive) ||
      file.info(temporary_archive)$size <= 0) stop("Failed to create the transfer archive.")
  archived <- utils::untar(temporary_archive, list = TRUE)
  if (!setequal(sub("^\\./", "", archived), files)) stop("Transfer archive file listing is incomplete.")
  if (!file.rename(temporary_archive, archive)) stop("Cannot replace the transfer archive.")
  cat("Verified and collected profiles: ", paste(profiles, collapse = ", "), "\n", sep = "")
  cat("Collected results: ", collected, "\nTransfer archive: ", archive, "\n", sep = "")
  invisible(list(collected = collected, archive = archive, completion = completion))
}

if (sys.nframe() == 0L) {
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!length(script)) stop("Run with Rscript.")
  script_path <- sub("^--file=", "", script[1L])
  if (!file.exists(script_path)) script_path <- gsub("~+~", " ", script_path, fixed = TRUE)
  root <- dirname(dirname(normalizePath(script_path, mustWork = TRUE)))
  args <- commandArgs(TRUE)
  parsed <- list()
  i <- 1L
  while (i <= length(args)) {
    name <- args[i]
    if (!name %in% c("--output", "--profiles") || i == length(args) || !is.null(parsed[[name]]))
      stop("Usage: Rscript workflow/collect_paper_results.R --output DIRECTORY [--profiles comma_list]")
    parsed[[name]] <- args[i + 1L]
    i <- i + 2L
  }
  if (is.null(parsed[["--output"]])) stop("--output DIRECTORY is required.")
  profiles <- if (is.null(parsed[["--profiles"]]))
    "confirm" else
      strsplit(parsed[["--profiles"]], ",", fixed = TRUE)[[1L]]
  collect_simulation_results(root, parsed[["--output"]], profiles)
}
