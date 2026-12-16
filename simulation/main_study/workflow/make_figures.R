#!/usr/bin/env Rscript
# Fixed summaries only: no data fitting, bandwidth selection, or winner selection.
# Rscript workflow/make_figures.R --summary OUTPUT/mechanism/all_rejection_results.csv --output OUTPUT/mechanism/figures

make_simulation_figures <- function(summary, outputdir, alpha = .05) {
  required <- c("source_profile", "cell_id", "method", "family", "n", "m", "ratio",
                "alternative", "regime", "delta", "planned", "complete_cell",
                "rejection_rate", "wilson_lower", "wilson_upper")
  if (!is.data.frame(summary) || !all(required %in% names(summary)))
    stop("Figure summary is missing required design or Monte Carlo columns.")
  if (anyDuplicated(paste(summary$source_profile, summary$cell_id, summary$method)))
    stop("Figure summary has duplicate profile-cell-method rows.")
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must lie strictly between zero and one.")
  dir.create(outputdir, recursive = TRUE, showWarnings = FALSE)
  previous_index <- file.path(outputdir, "figure_index.csv")
  if (file.exists(previous_index)) {
    previous <- read.csv(previous_index, stringsAsFactors = FALSE)
    if (all(c("pdf", "png") %in% names(previous))) {
      generated <- unique(c(previous$pdf, previous$png))
      generated <- generated[!is.na(generated) & basename(generated) == generated]
      unlink(file.path(outputdir, generated))
    }
  }
  methods <- c("proposed", "cdf", "qte", "did", "cdf_l2", "omit_control")
  labels <- c(proposed = "Proposed", cdf = "CDF maximum", qte = "Quantile maximum",
              did = "Mean change", cdf_l2 = "Squared CDF: fixed-grid mean",
              omit_control = "Omitted-map diagnostic (not a valid test)")
  colors <- c(proposed = "#0072B2", cdf = "#D55E00", qte = "#009E73",
              did = "#CC79A7", cdf_l2 = "#8C6517", omit_control = "#555555")
  symbols <- c(proposed = 16, cdf = 17, qte = 15, did = 18, cdf_l2 = 3, omit_control = 4)
  if (any(!summary$method %in% methods)) stop("Unknown method in figure summary.")
  if ("available" %in% names(summary)) applicable <- summary$available else
    applicable <- summary$planned > 0
  if (anyNA(applicable)) stop("Missing applicability in figure summary.")
  data <- summary[applicable, , drop = FALSE]
  # Atoms illustrate the proposed and mean-change procedures only. CDF-based
  # procedures are outside this figure's scope even if malformed input supplies them.
  if ("treated_law" %in% names(data)) {
    atom <- data$treated_law != "continuous"
    if (any(atom & !data$method %in% c("proposed", "did")))
      stop("Atom figures may contain only the proposed and mean-change procedures.")
  }
  if (!nrow(data)) stop("No applicable results to illustrate.")
  data$evidence <- ifelse(data$alternative == "null", "null", "power")
  index <- list()
  page_number <- 0L
  format_value <- function(x) if (is.numeric(x)) format(x, digits = 4, trim = TRUE) else as.character(x)
  # Every displayed cell keeps its own denominator. Plot groups are descriptive
  # arrangements only; results from distinct source profiles are never pooled.
  for (profile in unique(data$source_profile)) for (evidence in c("null", "power")) {
    part <- data[data$source_profile == profile & data$evidence == evidence, , drop = FALSE]
    if (!nrow(part)) next
    pdf_path <- file.path(outputdir, paste0(profile, "_", evidence, ".pdf"))
    grDevices::pdf(pdf_path, width = 12, height = 8, onefile = TRUE)
    pdf_device <- grDevices::dev.cur()
    tryCatch({
      group_fields <- intersect(c("family", "n", "regime", "study", "treated_law", "mechanism"), names(part))
      group_key <- do.call(paste, c(part[group_fields], sep = "|"))
      for (key in unique(group_key)) {
        group <- part[group_key == key, , drop = FALSE]
        cell_ids <- unique(group$cell_id)
        first <- group[match(cell_ids, group$cell_id), , drop = FALSE]
        cell_ids <- cell_ids[order(first$ratio, first$delta, first$cell_id)]
        for (start in seq.int(1L, length(cell_ids), by = 6L)) {
          selected <- cell_ids[start:min(start + 5L, length(cell_ids))]
          panel <- group[group$cell_id %in% selected, , drop = FALSE]
          cells <- panel[match(selected, panel$cell_id), , drop = FALSE]
          present <- methods[methods %in% panel$method]
          extra_fields <- intersect(c("variant", "treated_law", "rank_margin", "copula_control",
                                      "copula_treated", "kernel_multiplier", "density_multiplier"), names(cells))
          varying <- extra_fields[vapply(cells[extra_fields], function(x) length(unique(x)) > 1L, logical(1))]
          if ("variant" %in% varying && any(!varying %in% c("variant", "treated_law")))
            varying <- setdiff(varying, "variant")
          # All other new design columns are printed when they vary in a panel.
          known_non_design <- c("method", "planned", "completed", "failed", "unsupported", "unavailable",
            "available", "pending", "rejections", "complete_cell", "rejection_rate", "monte_carlo_se",
            "wilson_lower", "wilson_upper", "source_profile", "family", "n", "m", "ratio", "alternative",
            "regime", "C", "rate", "delta", "study", "evidence", extra_fields, "cell_id")
          additional <- setdiff(names(cells), known_non_design)
          varying <- c(varying, additional[vapply(cells[additional], function(x) length(unique(x)) > 1L, logical(1))])
          tick_labels <- vapply(seq_len(nrow(cells)), function(i) {
            if ("study" %in% names(cells) && cells$study[i] == "mechanism" &&
                cells$copula_control[i] == cells$copula_treated[i])
              return(paste(c(paste0("m/n = ", format_value(cells$ratio[i])),
                paste0("Density intensity = ", format_value(cells$depletion[i])),
                paste0("Latent correlation = ", format_value(cells$copula_control[i]))), collapse = "\n"))
            text <- c(paste0("m/n = ", format_value(cells$ratio[i])),
                      paste0("effect = ", format_value(cells$delta[i])))
            field_labels <- c(variant = "variant", treated_law = "treated law", rank_margin = "rank margin",
              copula_control = "control pairing", copula_treated = "treated pairing",
              kernel_multiplier = "kernel multiplier", density_multiplier = "density multiplier")
            for (field in varying) {
              label <- if (field %in% names(field_labels)) field_labels[field] else field
              text <- c(text, paste0(label, " = ", format_value(cells[[field]][i])))
            }
            paste(text, collapse = "\n")
          }, character(1))
          atom_panel <- "treated_law" %in% names(cells) && any(cells$treated_law != "continuous")
          panel_title <- paste(profile, cells$family[1L], paste0("n = ", cells$n[1L]),
                               cells$regime[1L], sep = " | ")
          if ("study" %in% names(cells) && profile == "smoke")
            panel_title <- paste(panel_title, cells$study[1L], sep = " | ")
          subtitle <- ""
          if (atom_panel) subtitle <- "Atoms: proposed and mean change only; no CDF inference claim."
          if ("omit_control" %in% present)
            subtitle <- "The omitted-map curve is an incomplete diagnostic, not a valid test."
          mean_null <- "did" %in% present && any(cells$alternative %in%
            c("spread", "smooth_shape", "moment_shape", "atom_spread", "polynomial_shape"))
          panel_notes <- c(if (nzchar(subtitle)) subtitle,
                           if (mean_null) "Mean-change null remains true in this setting.")
          top_margin <- 4.4 + 1.2 * max(0, length(panel_notes) - 1L)
          y_label <- if (evidence == "null") "Null rejection probability" else
            if (mean_null) "Rejection probability" else "Power"
          upper <- if (evidence == "null") {
            bounds <- panel$wilson_upper[panel$complete_cell & is.finite(panel$wilson_upper)]
            min(1, max(.15, if (length(bounds)) max(bounds) + .03 else .15))
          } else 1
          draw_panel <- function() {
            graphics::layout(matrix(1:2, ncol = 1), heights = c(1, .23))
            graphics::par(mar = c(max(5.5, 1.1 + 1.1 * max(lengths(strsplit(tick_labels, "\n")))), 4.8, top_margin, 1))
            graphics::plot(NA, xlim = c(.5, nrow(cells) + .5), ylim = c(0, upper), xaxt = "n",
              xlab = "", ylab = y_label,
              main = "")
            graphics::mtext(panel_title, side = 3, line = 3.1 + 1.2 * max(0, length(panel_notes) - 1L),
                            cex = 1.05, font = 2)
            for (j in seq_along(panel_notes))
              graphics::mtext(panel_notes[j], side = 3, line = 1.8 + 1.2 * (j - 1L), cex = .72)
            # Place each label line below the axis rather than centering a
            # multiline label across it, which can obscure low rejection rates.
            for (j in seq_along(tick_labels)) {
              label_lines <- strsplit(tick_labels[j], "\n")[[1L]]
              for (k in seq_along(label_lines))
                graphics::mtext(label_lines[k], side = 1, at = j,
                  line = .8 + (k - 1L) * .95, cex = .72)
            }
            graphics::abline(h = seq(0, 1, .2), col = "#EEEEEE")
            if (evidence == "null") graphics::abline(h = alpha, col = "#444444", lty = 2)
            offsets <- if (length(present) == 1L) 0 else seq(-.28, .28, length.out = length(present))
            for (i in seq_along(present)) {
              method <- present[i]
              rows <- panel[panel$method == method, , drop = FALSE]
              x <- match(rows$cell_id, selected) + offsets[i]
              valid <- rows$complete_cell & is.finite(rows$rejection_rate) &
                is.finite(rows$wilson_lower) & is.finite(rows$wilson_upper)
              if (any(valid)) {
                graphics::arrows(x[valid], rows$wilson_lower[valid], x[valid], rows$wilson_upper[valid],
                  angle = 90, code = 3, length = .04, col = colors[method])
                graphics::points(x[valid], rows$rejection_rate[valid], col = colors[method], pch = symbols[method], cex = 1.05)
              }
            }
            incomplete <- sum(!panel$complete_cell)
            note <- "Bars: 95% Wilson intervals for Monte Carlo rejection probabilities."
            if (evidence == "null") note <- paste(note, "Dashed line: nominal level.")
            if (incomplete) note <- paste(note, incomplete, "incomplete results are retained in the CSV; no rate is plotted.")
            graphics::mtext(note, side = 3, line = .4, cex = .7)
            graphics::par(mar = rep(0, 4))
            graphics::plot.new()
            graphics::legend("center", legend = labels[present], col = colors[present], pch = symbols[present],
                             ncol = 2, bty = "n", cex = .9)
          }
          grDevices::dev.set(pdf_device)
          draw_panel()
          page_number <- page_number + 1L
          png_name <- sprintf("%s_%s_%03d.png", profile, evidence, page_number)
          grDevices::png(file.path(outputdir, png_name), width = 1800, height = 1200, res = 150)
          tryCatch(draw_panel(), finally = grDevices::dev.off())
          index[[length(index) + 1L]] <- data.frame(source_profile = profile, evidence = evidence,
            family = cells$family[1L], n = cells$n[1L], regime = cells$regime[1L],
            cell_ids = paste(selected, collapse = ","), methods = paste(present, collapse = ","),
            pdf = basename(pdf_path), png = png_name, incomplete_method_results = sum(!panel$complete_cell),
            stringsAsFactors = FALSE)
        }
      }
    }, finally = grDevices::dev.off(pdf_device))
  }
  figure_index <- do.call(rbind, index)
  utils::write.csv(figure_index, file.path(outputdir, "figure_index.csv"), row.names = FALSE, na = "")
  utils::write.csv(data, file.path(outputdir, "figure_data.csv"), row.names = FALSE, na = "")
  writeLines(c("All applicable prespecified methods and cells are displayed; no winners are selected.",
    "Null rejection rates and distributional alternatives are in separate files. Source profiles are kept separate.",
    "Under mean-preserving spread/shape alternatives, the mean-change procedure remains under its own null; its rejection rate is not distributional power.",
    "Bars are 95% Wilson intervals for Monte Carlo rejection probabilities, not uncertainty from one dataset.",
    "CDF maximum and fixed-grid squared CDF use the existing CDF coordinates; quantile maximum uses its fixed quantile grid.",
    "The omitted-map result deliberately excludes control-map variation and is not a valid competing test.",
    "Atom panels show the proposed and mean-change procedures only, without a CDF inference claim.",
    "No rates are plotted for incomplete or unsupported method results; all rows remain in figure_data.csv."),
    file.path(outputdir, "FIGURES_README.txt"))
  invisible(figure_index)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 4L || args[1L] != "--summary" || args[3L] != "--output")
    stop("Usage: Rscript workflow/make_figures.R --summary SUMMARY.csv --output FIGURE_DIRECTORY")
  make_simulation_figures(read.csv(args[2L], stringsAsFactors = FALSE), args[4L])
}
