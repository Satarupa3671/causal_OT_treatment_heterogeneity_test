#!/usr/bin/env Rscript
# Build the paper's figures and tables from completed results. Nothing is simulated.
# Usage, from the repository root:
#   Rscript --vanilla reproduce_figures.R                 # stored summaries in paper_results/
#   Rscript --vanilla reproduce_figures.R results/full    # after a complete full run
# Output: publication/figures/, publication/tables/ and publication/display_index.csv.
args <- commandArgs(trailingOnly = TRUE)
script <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)
repo <- dirname(normalizePath(script, mustWork = TRUE))
src <- normalizePath(if (length(args)) args[1] else file.path(repo, "paper_results"), mustWork = TRUE)
for (p in c("ggplot2", "data.table", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the R package ", p, " first.")
figs <- file.path(repo, "publication", "figures"); tabs <- file.path(repo, "publication", "tables")
supp <- file.path(repo, "publication", "figures", "all_main_study_figures")
for (d in c(figs, tabs, supp)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
needed <- c("main_study/confirm/summary.csv", "main_study/confirm/paired_differences.csv",
            "main_study/confirm/design.csv", "main_study/confirm/population_constants.csv",
            "transport_check/summary.csv", "transport_check/design.csv",
            "bootstrap_band/r2/boot_raw.csv.gz", "bootstrap_band/r2/summary/rejection_by_cell_method.csv",
            "joint_quantile/summary.csv", "null_rate_comparison/power.csv", "null_rate_comparison/heldout.csv",
            "additional_studies/A/tables/main_power_t050_m6.csv", "additional_studies/B/summary.csv",
            "additional_studies/B/tables/null_rates_pooled_over_mechanisms.csv",
            "additional_studies/C/tables/coverage_long.csv")
missing <- needed[!file.exists(file.path(src, needed))]
if (length(missing)) stop("Incomplete results in ", src, "; missing:\n  ", paste(missing, collapse = "\n  "))
cat("Reading results from", src, "\n")
run <- function(...) {
  arguments <- c("--vanilla", ...)
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(arguments))
  if (!identical(status, 0L)) stop("Failed: Rscript ", paste(arguments, collapse = " "))
}
main <- file.path(src, "main_study", "confirm")
rep_dir <- file.path(repo, "reporting")
run(file.path(rep_dir, "make_fig_motivation.R"), src, file.path(figs, "fig_motivation.pdf"))
run(file.path(rep_dir, "redraw_supplement_figures.R"), main, supp)
run(file.path(rep_dir, "redraw_skewness_intensity.R"), main, figs)
file.copy(file.path(supp, c("confirmation_population.pdf", "confirmation_main_power.pdf",
                            "confirmation_power_m6_r099.pdf")), figs, overwrite = TRUE)
run(file.path(rep_dir, "make_tables.R"), src, tabs)

# Figure 6 needs the wage data; copy it when run_data_analysis.R has been run.
wage <- file.path(repo, "data_analysis", "figures", c("min_wage_null_dist.pdf", "min_wage_separation.pdf"))
if (all(file.exists(wage))) file.copy(wage, figs, overwrite = TRUE) else
  cat("Figure 6 not copied: run run_data_analysis.R first (it needs the wage data).\n")

index <- data.frame(
  display = c("Figure 1", "Figure 3", "Figure 4", "Table 1", "Figure 5", "Figure 6",
              "Table F.1", "Table F.2", "Figure F.1", "Table F.3", "Numbers in Section 4 and Appendix F"),
  file = c("figures/fig_motivation.pdf", "figures/confirmation_population.pdf", "figures/confirmation_main_power.pdf",
           "tables/table1_transport.tex", "figures/confirmation_skewness_intensity.pdf",
           "figures/min_wage_null_dist.pdf, figures/min_wage_separation.pdf",
           "tables/tableF1_transport_and_band.tex", "tables/tableF2_null_pooled.tex",
           "figures/confirmation_power_m6_r099.pdf", "tables/tableF3_whole_line.tex", "tables/simulation_numbers.txt"),
  script = c("reporting/make_fig_motivation.R", "reporting/redraw_supplement_figures.R", "reporting/redraw_supplement_figures.R",
             "reporting/make_tables.R", "reporting/redraw_skewness_intensity.R", "data_analysis/wage_checks.R",
             "reporting/make_tables.R", "reporting/make_tables.R", "reporting/redraw_supplement_figures.R",
             "reporting/make_tables.R", "reporting/make_tables.R"))
write.csv(index, file.path(repo, "publication", "display_index.csv"), row.names = FALSE)
cat("\nDone. Figures in publication/figures/, tables in publication/tables/.\n")
