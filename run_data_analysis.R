#!/usr/bin/env Rscript
# Run the starting-wage application of Section 5 and Appendix G.
# Usage, from the repository root, after placing the data files (data_analysis/data/README.md):
#   Rscript --vanilla run_data_analysis.R
# The analysis takes well under a minute. It writes data_analysis/results/ and data_analysis/figures/.
script <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)
repo <- dirname(normalizePath(script, mustWork = TRUE))
app <- file.path(repo, "data_analysis")
for (p in c("foreign", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the R package ", p, " first.")
# Data files and their MD5 checksums (SHA-256 values are in data_analysis/data/SHA256SUMS).
expected <- c("data/m_wage.dta" = "03ecd5028eaec2b069dbbfe2e86b4d41",
              "data/author/njmin.zip" = "f55e5f242b4c4baba98094ac3c781ead",
              "data/author/public.dat" = "436a2d59fd175bb44bd3702e8a423457")
paths <- file.path(app, names(expected))
if (!all(file.exists(paths)))
  stop("Missing data files:\n  ", paste(names(expected)[!file.exists(paths)], collapse = "\n  "),
       "\nSee data_analysis/data/README.md.")
bad <- unname(tools::md5sum(paths)) != expected
if (any(bad)) stop("These data files differ from the files used in the paper: ",
                   paste(names(expected)[bad], collapse = ", "))
dir.create(file.path(app, "results"), showWarnings = FALSE)
dir.create(file.path(app, "figures"), showWarnings = FALSE)
for (s in c("run_application.R", "make_descriptives_and_figures.R", "check_application.R", "wage_checks.R", "run_effect_size.R")) {
  cat("\n>> Rscript --vanilla data_analysis/", s, "\n", sep = "")
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c("--vanilla", file.path(app, s))))
  if (!identical(status, 0L)) stop(s, " failed with status ", status, ".")
}
cat("\nFinished the starting-wage application. Figure 6 is data_analysis/figures/min_wage_*.pdf;",
    "the numbers of Section 5 are in data_analysis/results/checks/.\n")
