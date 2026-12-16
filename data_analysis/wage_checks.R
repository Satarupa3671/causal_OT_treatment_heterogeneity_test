#!/usr/bin/env Rscript
# Pre-submission checks of 8 Dec 2026 for the starting-wage application.
# Reads the saved results of run_application.R in this folder and writes to
# results/checks/ and figures/. It
#  (1) runs the classical difference-in-differences mean test of Section S.6.3;
#  (2) re-expresses the saved reference calculations on the scale of the paper,
#      S = 2*omega*V^2 with omega = nm/(n+m), using the convention of Algorithm 1
#      (critical value = ceil((1-alpha)(B+1))-th smallest draw, p = (1+A)/(B+1));
#  (3) reruns the test with kernel widths and density bandwidth in units of the
#      control follow-up standard deviation (sensitivity check for item 4.2);
#  (4) regenerates the two panels of Figure 5 on the S scale with readable text.
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]), fixed = TRUE)))
bundle <- here  # repository copy: the application code sits in this folder
out <- file.path(here, "results", "checks"); figs <- file.path(here, "figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(figs, showWarnings = FALSE)
source(file.path(bundle, "R", "paired_wages.R"))
source(file.path(bundle, "R", "proposed_test.R"))
source(file.path(bundle, "R", "original_reference_simulation.R"))
source(file.path(bundle, "min_wage_revised.R"))

saved <- readRDS(file.path(bundle, "results", "application_results.rds"))
control <- saved$control; treated <- saved$treated
n <- nrow(treated); m <- nrow(control); B <- 100000L; alpha <- 0.05
to_S <- 2 * m / (n + m)   # Q = n V^2  ->  S = 2 nm/(n+m) V^2

## (1) Classical difference-in-differences mean test (Section S.6.3)
dt <- treated[, 2] - treated[, 1]; dc <- control[, 2] - control[, 1]
est <- mean(dt) - mean(dc); se <- sqrt(var(dt) / n + var(dc) / m)
mean_test <- data.frame(estimate = est, standard_error = se, z = est / se,
  two_sided_p = 2 * pnorm(-abs(est / se)), sd_treated_change = sd(dt),
  sd_control_change = sd(dc), n = n, m = m)
write.csv(mean_test, file.path(out, "did_mean_test.csv"), row.names = FALSE)
print(mean_test)

## (2) Saved calculations on the S scale with the convention of Algorithm 1
algo1 <- function(stat, draws) {
  k <- ceiling((1 - alpha) * (length(draws) + 1))
  A <- sum(draws >= stat)
  p <- (1 + A) / (length(draws) + 1)
  c(statistic = stat, critical_value = sort(draws)[k], exceedances = A,
    p_value = p, mc_se = sqrt(p * (1 - p) / length(draws)))
}
rows <- lapply(names(saved$results), function(nm) {
  r <- saved$results[[nm]]
  S <- to_S * r$Q; draws <- to_S * r$reference$S
  a <- algo1(S, draws)
  data.frame(setting = nm, density_bandwidth = r$density_bandwidth, t(a),
    reference_trace = 2 * r$spectrum$trace,
    control_trace = 2 * r$fit$control_trace, treated_trace = 2 * r$fit$treated_trace,
    Q_scale_statistic = r$Q, Q_scale_cutoff_interpolated = r$reference$crit,
    Q_scale_tail_A_over_B = r$reference$pval)
})
S_scale <- do.call(rbind, rows)
write.csv(S_scale, file.path(out, "reference_results_S_scale.csv"), row.names = FALSE)
print(S_scale, digits = 7)

## (3) Kernel widths and bandwidth in units of the control follow-up SD
s1 <- sd(control[, 2])
r_sd <- compute_revised_wage_result(control, treated,
  density_bandwidth = 1.5 * s1 * m^(-1/5), seed = 667L, Nsim = B,
  kernel_sigmas = c(.5, 1, 2, 4) * s1)
a_sd <- algo1(to_S * r_sd$Q, to_S * r_sd$reference$S)
sd_scaled <- data.frame(control_followup_sd = s1,
  kernel_widths = paste(signif(c(.5, 1, 2, 4) * s1, 4), collapse = ";"),
  density_bandwidth = 1.5 * s1 * m^(-1/5), t(a_sd),
  reference_trace = 2 * r_sd$spectrum$trace, control_trace = 2 * r_sd$fit$control_trace,
  positive_eigenvalues = length(r_sd$reference_weights))
write.csv(sd_scaled, file.path(out, "sd_scaled_sensitivity.csv"), row.names = FALSE)
print(sd_scaled, digits = 7)
saveRDS(list(mean_test = mean_test, S_scale = S_scale, sd_scaled = sd_scaled,
  sd_scaled_fit = r_sd), file.path(out, "presubmission_checks.rds"))

## (4) Figure 5 on the S scale, readable at the printed size
library(ggplot2)
r <- saved$results$primary
prim <- S_scale[S_scale$setting == "primary", ]
draws <- to_S * r$reference$S
dens <- density(draws, from = 0)
df <- data.frame(s = dens$x, density = dens$y)
xmax <- max(1.15 * prim$statistic, quantile(draws, 0.9995))
df <- df[df$s <= xmax, ]
base <- theme_bw(base_size = 11) +
  theme(plot.title = element_text(size = 11), axis.title = element_text(size = 10.5),
        axis.text = element_text(size = 10), legend.text = element_text(size = 10),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        legend.key.height = unit(11, "pt"), legend.spacing.y = unit(0, "pt"),
        panel.grid.minor = element_blank(), legend.position = "bottom")
p_null <- ggplot(df, aes(s, density)) +
  geom_line(linewidth = 0.8) +
  geom_vline(aes(xintercept = prim$critical_value, linetype = "95th percentile"),
             colour = "#C0392B", linewidth = 0.8) +
  geom_vline(aes(xintercept = prim$statistic, linetype = "Observed statistic"),
             colour = "#1F4E9A", linewidth = 0.8) +
  scale_linetype_manual(NULL, values = c("95th percentile" = "dashed",
                                         "Observed statistic" = "solid")) +
  guides(linetype = guide_legend(nrow = 2,
    override.aes = list(colour = c("#C0392B", "#1F4E9A")))) +
  annotate("text", x = prim$critical_value, y = max(df$density) * 0.97,
           label = sprintf("%.3f", prim$critical_value), colour = "#C0392B",
           hjust = -0.15, size = 3.5) +
  annotate("text", x = prim$statistic, y = max(df$density) * 0.97,
           label = sprintf("%.3f", prim$statistic), colour = "#1F4E9A",
           hjust = 1.15, size = 3.5) +
  scale_x_continuous(limits = c(0, xmax), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Fitted reference distribution", x = "Test statistic", y = "Density") + base
d1 <- density(r$fit$transported); d2 <- density(treated[, 2])
df_sep <- rbind(data.frame(x = d1$x, y = d1$y, who = "Franchise-implied"),
                data.frame(x = d2$x, y = d2$y, who = "Observed company-owned"))
p_sep <- ggplot(df_sep, aes(x, y, colour = who)) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(NULL, values = c("Franchise-implied" = "#C0392B",
                                       "Observed company-owned" = "#1F4E9A")) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "Follow-up starting wages", x = "Starting wage (dollars per hour)",
       y = "Density") + base
for (ext in c("pdf")) {
  ggsave(file.path(figs, paste0("min_wage_null_dist.", ext)), p_null,
         width = 3.1, height = 3.1, dpi = 300, bg = "white")
  ggsave(file.path(figs, paste0("min_wage_separation.", ext)), p_sep,
         width = 3.1, height = 3.1, dpi = 300, bg = "white")
}
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
