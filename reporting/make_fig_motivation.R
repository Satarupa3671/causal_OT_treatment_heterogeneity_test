# Motivating figure (page 2): a skewness change with unchanged mean and variance,
# and the rejection frequencies of six procedures on the same 2,000 datasets.
# Left panel: exact densities of the simulation design of Section 4 (mechanism k = 3, t = 0.5).
# Right panel: Table F.1 of the Appendix, additive map, n = 300, m = 6n, rho = 0.99, t = 0.5.
# Usage: Rscript reporting/make_fig_motivation.R RESULTS_DIR OUTPUT_PDF
# RESULTS_DIR is results/full or paper_results/; the rates are read from its transport and
# bootstrap-band summaries.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript reporting/make_fig_motivation.R RESULTS_DIR OUTPUT_PDF")
src <- normalizePath(args[1], mustWork = TRUE)
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
L  <- qnorm(0.9)
P3 <- function(x) (7 * x^3 - 3 * x) / 4
h  <- function(v, d) 6 * v * (1 - v) * (1 + d * P3(2 * v - 1))
fy <- function(y, d) { v <- (y - 3 + L) / (2 * L); ifelse(v > 0 & v < 1, h(v, d) / (2 * L), 0) }
y  <- seq(3 - L - 0.05, 3 + L + 0.05, length.out = 801)
dens <- rbind(data.frame(y = y, f = fy(y, 0),   law = "Counterfactual (no effect)"),
              data.frame(y = y, f = fy(y, 0.5), law = "Observed (skewness change)"))
mom <- function(d, k) integrate(function(y) y^k * fy(y, d), 3 - L, 3 + L)$value
m0 <- mom(0, 1); m1 <- mom(0.5, 1)
v0 <- mom(0, 2) - m0^2; v1 <- mom(0.5, 2) - m1^2
stopifnot(abs(m0 - m1) < 1e-8, abs(v0 - v1) < 1e-8)
cat(sprintf("mean %.4f %.4f  var %.4f %.4f\n", m0, m1, v0, v1))

blue <- "#257de0"; orange <- "#f47230"; grey <- "#9c9c9c"; ink <- "#3d3d3d"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "#e6e6e6"),
        axis.text = element_text(colour = ink, size = 8), axis.title = element_text(colour = ink, size = 8.5),
        plot.title = element_text(size = 9, face = "bold", colour = ink), legend.position = "bottom",
        legend.title = element_blank(), legend.text = element_text(size = 8, colour = ink),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 6, 2, 2))
pA <- ggplot(dens, aes(y, f, colour = law, linetype = law)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c(blue, orange)) + scale_linetype_manual(values = c("solid", "22")) +
  annotate("text", x = 3.5, y = 0.63, label = "Counterfactual\n(no effect)", colour = blue, size = 2.8, hjust = 0, lineheight = 0.9) +
  annotate("text", x = 1.7, y = 0.68, label = "Observed\n(skewness change)", colour = orange, size = 2.8, hjust = 0, lineheight = 0.9) +
  scale_y_continuous(limits = c(0, 0.74)) + scale_x_continuous(limits = c(1.65, 4.45)) +
  labs(x = "Post-period outcome", y = "Density",
       title = "Same mean and variance, different shape") + th + theme(legend.position = "none")

rej <- data.frame(proc = c("Proposed kernel test", "Integrated squared comparison",
                           "Distribution maximum", "Joint quantile (Wald)",
                           "Quantile maximum", "Bootstrap uniform band"),
                  p = NA_real_)
td <- read.csv(file.path(src, "transport_check", "design.csv"))
ts <- read.csv(file.path(src, "transport_check", "summary.csv"))
cell <- td$cell_id[td$map == "additive" & td$n == 300 & td$ratio == 6 & td$copula_treated == 0.99 & td$depletion == 0.5]
stopifnot(length(cell) == 1L)
r <- function(m) ts$rejection_rate[ts$cell_id == cell & ts$method == m]
band <- read.csv(file.path(src, "bootstrap_band", "r2", "summary", "rejection_by_cell_method.csv"))
rej$p <- c(r("proposed"), r("cdf_l2"), r("cdf"), r("joint_quantile_wald"), r("qte"),
           band$rejection[band$cell_id == cell & band$method == "boot_ks"])
stopifnot(!anyNA(rej$p))
rej$proc <- factor(rej$proc, levels = rev(rej$proc))
rej$ours <- rej$proc == "Proposed kernel test"
pB <- ggplot(rej, aes(p, proc, fill = ours)) +
  geom_col(width = 0.62) +
  geom_text(aes(x = pmax(p, 0.05), label = ifelse(p < 0.01, "<0.01", formatC(round(p + 1e-9, 2), format = "f", digits = 2))), hjust = -0.15, size = 2.9, colour = ink) +
  geom_vline(xintercept = 0.05, linewidth = 0.3, linetype = "22", colour = ink) +
  scale_fill_manual(values = c(`TRUE` = blue, `FALSE` = grey), guide = "none") +
  scale_x_continuous(limits = c(0, 0.86), breaks = c(0, 0.25, 0.5, 0.75), expand = c(0, 0)) +
  labs(x = "Rejection frequency at level 0.05", y = NULL, title = "Detection of the change") + th +
  theme(panel.grid.major.y = element_blank())
g <- pA + pB + plot_layout(widths = c(1, 1.25))
ggsave(args[2], g, width = 6.5, height = 2.15, device = cairo_pdf)
