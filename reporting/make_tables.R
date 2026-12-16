#!/usr/bin/env Rscript
# Build the paper's simulation tables and the simulation numbers quoted in the text
# from completed summaries. Nothing is simulated or refitted.
# Usage: Rscript reporting/make_tables.R RESULTS_DIR OUTPUT_DIR
# RESULTS_DIR is results/full after a complete run, or paper_results/ for the stored run.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript reporting/make_tables.R RESULTS_DIR OUTPUT_DIR")
src <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
rd <- function(...) read.csv(file.path(src, ...), stringsAsFactors = FALSE)
f4 <- function(x) sprintf("%.4f", x)
rate <- function(s, cell, method) {
  v <- s$rejection_rate[s$cell_id == cell & s$method == method]
  if (length(v) != 1L) stop("Missing rate for ", cell, " / ", method); v
}
tex <- function(lines, name) writeLines(lines, file.path(out, name))
numbers <- character()
say <- function(...) numbers <<- c(numbers, paste0(...))

## Transport experiment: Table 1 and Table F.1 (n = 300, rho = 0.99) -------------------
td <- rd("transport_check", "design.csv"); ts <- rd("transport_check", "summary.csv")
td <- td[td$n == 300 & td$copula_treated == 0.99, ]
stopifnot(nrow(td) == 8L, all(td$cell_id %in% ts$cell_id))
key <- function(map, ratio, t) td$cell_id[td$map == map & td$ratio == ratio & td$depletion == t]
maps <- c(additive = "Additive", nonlinear = "Nonlinear")
rows1 <- rows_up <- character()
for (mp in names(maps)) for (r in c(1, 6)) {
  c0 <- key(mp, r, 0); c1 <- key(mp, r, 0.5)
  rows1 <- c(rows1, paste0(maps[mp], " & ", r, " & ", paste(f4(c(rate(ts, c0, "proposed"), rate(ts, c1, "proposed"),
    rate(ts, c0, "cdf_l2"), rate(ts, c1, "cdf_l2"), rate(ts, c0, "joint_quantile_wald"), rate(ts, c1, "joint_quantile_wald"))),
    collapse = " & "), "\\\\"))
  for (k in list(c("Null", c0), c("Power", c1))) rows_up <- c(rows_up, paste0(maps[mp], " & ", r, " & ", k[1], " & ",
    paste(f4(sapply(c("proposed", "cdf", "qte", "cdf_l2", "joint_quantile_wald", "known_map", "omit_control"),
      function(m) rate(ts, k[2], m))), collapse = " & "), " \\\\"))
}
tex(c("% Table 1 (tab:main-transport-check): Map, m/n, Proposed null/power, Integrated squared null/power, Joint-quantile Wald null/power",
      rows1), "table1_transport.tex")

## Bootstrap band in the same eight settings: lower panel of Table F.1 ---------------------
bb <- file.path(src, "bootstrap_band", "r2")
if (file.exists(file.path(bb, "boot_raw.csv.gz"))) {
  raw <- read.csv(gzfile(file.path(bb, "boot_raw.csv.gz")), stringsAsFactors = FALSE)
  bw <- read.csv(file.path(bb, "summary", "rejection_by_cell_method.csv"), stringsAsFactors = FALSE)
  brate <- function(cell, m) bw$rejection[bw$cell_id == cell & bw$method == m]
  # Matched level: reject when p <= cut, cut = 100th smallest of the 2,000 null p-values.
  matched <- function(c0, c1, m) {
    p0 <- sort(raw[[paste0(m, "_pvalue")]][raw$cell_id == c0]); stopifnot(length(p0) == 2000L)
    cut <- p0[100]; c(cut = cut, null = mean(p0 <= cut), power = mean(raw[[paste0(m, "_pvalue")]][raw$cell_id == c1] <= cut))
  }
  rows_low <- mlog <- character()
  for (mp in names(maps)) for (r in c(1, 6)) {
    c0 <- key(mp, r, 0); c1 <- key(mp, r, 0.5)
    mk <- matched(c0, c1, "boot_ks"); mc <- matched(c0, c1, "boot_cvm")
    rows_low <- c(rows_low, paste0(maps[mp], " & ", r, " & ", paste(f4(c(rate(ts, c0, "proposed"), rate(ts, c1, "proposed"),
      brate(c0, "boot_ks"), brate(c1, "boot_ks"), brate(c0, "boot_cvm"), brate(c1, "boot_cvm"), mk["power"], mc["power"])),
      collapse = " & "), "\\\\"))
    mlog <- c(mlog, sprintf("%s %d boot_ks cut=%.3f null=%.4f power=%.4f", mp, r, mk["cut"], mk["null"], mk["power"]),
                    sprintf("%s %d boot_cvm cut=%.3f null=%.4f power=%.4f", mp, r, mc["cut"], mc["null"], mc["power"]))
  }
  writeLines(mlog, file.path(out, "bootstrap_band_matched_level.txt"))
  say("Bootstrap band, matched level (m = 6n): power ", paste(sub(".*power=", "", mlog[grepl(" 6 boot_ks", mlog)]), collapse = " and "))
} else rows_low <- "% bootstrap band results not available"
tex(c("% Table F.1 (tab:transport-check), upper panel: Map, m/n, row, proposed, distribution max, quantile max, integrated, joint quantile, known map, omitted control",
      rows_up, "% lower panel: Map, m/n, proposed null/power, band null/power, integrated band null/power, matched power band/integrated",
      rows_low), "tableF1_transport_and_band.tex")

## Main study: Table F.2 (pooled null rejection) -----------------------------------------
ms <- rd("main_study", "confirm", "summary.csv")
stopifnot(length(unique(ms$cell_id)) == 216L, all(ms$completed[ms$method %in% c("proposed","cdf","qte","cdf_l2","did")] == 2000))
m4 <- c("proposed", "cdf", "qte", "cdf_l2")
null <- ms[ms$depletion == 0 & ms$method %in% m4, ]
pool <- aggregate(cbind(rejections, completed) ~ n + copula_treated + ratio + method, null, sum)
stopifnot(all(pool$completed == 6000))
rowsF2 <- character()
for (n in c(100, 300, 600)) for (rho in c(.5, .9, .99)) {
  v <- c(sapply(m4, function(m) { x <- pool[pool$n == n & pool$copula_treated == rho & pool$ratio == 1 & pool$method == m, ]; x$rejections / 6000 }),
         sapply(m4, function(m) { x <- pool[pool$n == n & pool$copula_treated == rho & pool$ratio == 6 & pool$method == m, ]; x$rejections / 6000 }))
  rowsF2 <- c(rowsF2, paste0(n, " & ", sprintf("%.2f", rho), " & ", paste(f4(v), collapse = " & "), " \\\\"))
}
tex(c("% Table F.2 (tab:sim-size-power): n, rho, then proposed, distribution max, quantile max, integrated for m = n and m = 6n",
      rowsF2), "tableF2_null_pooled.tex")
pn <- null[null$method == "proposed", ]
say(sprintf("Main study: proposed null frequency over the 54 zero-intensity settings, range %.4f to %.4f",
            min(pn$rejection_rate), max(pn$rejection_rate)))
cell <- function(s, n, r, rho, k, t) unique(s$cell_id[s$n == n & s$ratio == r & s$copula_treated == rho & s$mechanism == k & s$depletion == t])
for (n in c(100, 300, 600)) {
  c1 <- cell(ms, n, 6, .99, 3, .5)
  say(sprintf("Main study, skewness, t = 0.5, m = 6n, rho = 0.99, n = %d: proposed %.4f, distribution max %.4f, quantile max %.4f, integrated %.4f",
              n, rate(ms, c1, "proposed"), rate(ms, c1, "cdf"), rate(ms, c1, "qte"), rate(ms, c1, "cdf_l2")))
}
pd <- rd("main_study", "confirm", "paired_differences.csv")
for (n in c(300, 600)) {
  x <- pd[pd$cell_id == cell(ms, n, 6, .99, 3, .5) & pd$method == "cdf_l2" & pd$reference == "proposed", ]
  say(sprintf("Proposed minus integrated, skewness, rho = 0.99, m = 6n, n = %d: %.4f [%.4f, %.4f]",
              n, -x$rejection_difference, -x$difference_upper, -x$difference_lower))
}

## Joint-quantile Wald on the main-study datasets ------------------------------------------
jq <- rd("joint_quantile", "summary.csv")
for (n in c(300, 600)) for (t in c(0, .5)) {
  x <- jq[jq$n == n & jq$ratio == 6 & jq$copula_treated == .99 & jq$mechanism == 3 & jq$depletion == t, ]
  say(sprintf("Joint-quantile Wald, skewness, rho = 0.99, m = 6n, n = %d, t = %.1f: %.4f", n, t, x$rejection))
}

## Matched-level comparison on the main-study datasets ---------------------------------------
nr <- rd("null_rate_comparison", "power.csv")
for (n in c(300, 600)) for (m in c("proposed", "cdf_l2")) {
  x <- nr[nr$n == n & nr$ratio == 6 & nr$correlation == .99 & nr$mechanism == 3 & nr$depletion == .5 & nr$method == m, ]
  say(sprintf("Matched level, skewness, rho = 0.99, m = 6n, n = %d, %s: %.4f", n, m, x$adjusted_rejection))
}
ho <- rd("null_rate_comparison", "heldout.csv")
for (n in c(300, 600)) for (m in c("proposed", "cdf_l2")) {
  x <- ho[ho$n == n & ho$ratio == 6 & ho$correlation == .99 & ho$method == m, ]
  say(sprintf("Matched level, achieved null rate on held-out mechanisms 3-4, n = %d, %s: %.4f", n, m, x$adjusted_rejection))
}

## Whole-line statistics: Table F.3 ---------------------------------------------------------
wa <- rd("additional_studies", "A", "tables", "main_power_t050_m6.csv")
rowsF3 <- character(); lab <- c("2" = "Dispersion", "3" = "Skewness", "4" = "Fourth moment")
for (k in 2:4) { first <- TRUE
  for (rho in c(.5, .9, .99)) for (n in c(100, 300, 600)) {
    x <- wa[wa$mechanism == k & wa$copula_treated == rho & wa$n == n, ]; stopifnot(nrow(x) == 1L)
    # The proposed column is the main-study rate on the same datasets.
    v <- c(rate(ms, x$cell_id, "proposed"), x$energy_rate, x$cvm_normal_rate, x$cvm_obs_rate, x$laplace_rate)
    if (all(v == 1)) next
    rowsF3 <- c(rowsF3, paste0(if (first) lab[as.character(k)] else "", " & ", sprintf("%.2f", rho), " & ", n, " & ",
                               paste(f4(v), collapse = " & "), " \\\\")); first <- FALSE
  }
}
tex(c("% Table F.3 (tab:whole-line): change, rho, n, proposed, energy, CvM fixed weight, CvM plug-in weight, Laplace kernel",
      rowsF3), "tableF3_whole_line.tex")

## Stronger pairing (Study B) and coverage (Study C) -----------------------------------------
bs <- rd("additional_studies", "B", "summary.csv"); bm <- c("proposed", "cdf", "qte", "cdf_l2", "energy", "cvm_normal", "cvm_obs", "laplace")
for (rho in c(.995, .999)) {
  c1 <- cell(bs, 100, 6, rho, 3, .5); x <- bs[bs$cell_id == c1 & bs$method %in% bm, ]
  say(sprintf("Study B, skewness, t = 0.5, m = 6n, n = 100, rho = %.3f: proposed %.4f, best other %.4f", rho,
              x$rejection_rate[x$method == "proposed"], max(x$rejection_rate[x$method != "proposed"])))
}
bn <- rd("additional_studies", "B", "tables", "null_rates_pooled_over_mechanisms.csv")
x <- bn[bn$ratio == 6 & bn$method == "proposed", ]
say(sprintf("Study B, pooled proposed null, m = 6n: %.4f to %.4f", min(x$rejection_rate), max(x$rejection_rate)))
x <- bn[bn$ratio == 1 & bn$copula_treated == .999 & bn$n == 100 & bn$method %in% bm, ]
say(sprintf("Study B, pooled null, m = n, rho = 0.999, n = 100: %.4f to %.4f; proposed %.4f", min(x$rejection_rate),
            max(x$rejection_rate), x$rejection_rate[x$method == "proposed"]))
for (n in c(300, 600)) say(sprintf("Study B, pooled proposed null, m = n, rho = 0.999, n = %d: %.4f", n,
  bn$rejection_rate[bn$ratio == 1 & bn$copula_treated == .999 & bn$n == n & bn$method == "proposed"]))
cv <- rd("additional_studies", "C", "tables", "coverage_long.csv")
for (m in unique(cv$measure)) { x <- cv$rate[cv$measure == m]
  say(sprintf("Study C, %s: range %.4f to %.4f, mean %.4f over %d settings", m, min(x), max(x), mean(x), length(x))) }

writeLines(numbers, file.path(out, "simulation_numbers.txt"))
cat(numbers, sep = "\n")
