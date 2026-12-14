#!/usr/bin/env Rscript
# VPop outcome figures: Fig 6 and Fig S6

library(ggplot2)
library(patchwork)

# --- Path setup ---
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
if (length(script_path) > 0) {
  ROOT <- normalizePath(file.path(dirname(script_path), ".."))
} else {
  ROOT <- normalizePath("..")
}
if (!file.exists(file.path(ROOT, "results"))) ROOT <- getwd()
RESULTS <- file.path(ROOT, "results", "simulations")
FIGURES <- file.path(ROOT, "results", "figures")
dir.create(FIGURES, showWarnings = FALSE, recursive = TRUE)

# --- Theme & colours ---
theme_tb <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 11),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

reg_colors <- c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5",
                "HPZ" = "#00A087", "REMoxTB" = "#F39B7F")

# --- Load data ---
outcomes <- read.csv(file.path(RESULTS, "vpop_v9d_outcomes.csv"))
patients <- read.csv(file.path(RESULTS, "vpop_patients.csv"))
summary_df <- read.csv(file.path(RESULTS, "vpop_v9d_summary.csv"))

outcomes$regimen <- factor(outcomes$regimen,
                           levels = c("HPMZ", "HRZE", "HPZ", "REMoxTB"))

# Relapse in the v9d model comes from the end-of-treatment dormant (NRP-2) burden,
# B_effective (Eq. S8/S15); ODE bacteria at 12 months are an immune-contained latent
# equilibrium and are NOT used to classify relapse.
outcomes$log10_B_eot  <- log10(pmax(outcomes$B_total_eot, 1e-12))
outcomes$log10_B_12mo <- log10(pmax(outcomes$B_total_12mo, 1e-12))
outcomes$log10_B_eff  <- log10(pmax(outcomes$B_effective, 1e-2))
outcomes$converted <- !is.na(outcomes$conversion_day)

# ============================================================
# Fig 6A — End-of-treatment dormant burden (driver of microbiological relapse)
# ============================================================
fig6a <- ggplot(outcomes, aes(x = log10_B_eff, fill = regimen, colour = regimen)) +
  geom_density(alpha = 0.25, linewidth = 0.6, adjust = 1.5) +
  scale_fill_manual(values = reg_colors) +
  scale_colour_manual(values = reg_colors) +
  labs(x = expression(log[10]~"dormant (NRP-2) organisms at end of treatment, "*B[effective]),
       y = "Density", fill = "Regimen", colour = "Regimen",
       title = "Residual dormant burden across 10,000 virtual patients per regimen") +
  theme_tb

# ============================================================
# Fig 6B — Predicted vs observed outcome rates (bootstrap 95% CIs, script 14)
# ============================================================
ci <- read.csv(file.path(RESULTS, "vpop_confidence_intervals.csv"))
ci <- ci[ci$metric %in% c("P_unfav_pct", "P_micro_pct") & ci$regimen %in% c("HRZE", "HPMZ", "HPZ"), ]
ci$metric <- factor(ifelse(ci$metric == "P_unfav_pct", "Total unfavorable outcome",
                           "Microbiological relapse"),
                    levels = c("Total unfavorable outcome", "Microbiological relapse"))
ci$regimen <- factor(ci$regimen, levels = c("HRZE", "HPMZ", "HPZ"))
ci$role <- ifelse(ci$regimen == "HRZE", "HRZE: calibration anchor", "")

fig6b <- ggplot(ci, aes(x = regimen)) +
  geom_col(aes(y = point, fill = regimen), width = 0.6, alpha = 0.85) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.2) +
  geom_point(data = ci[!is.na(ci$clinical), ], aes(y = clinical, shape = "Clinical reference"),
             size = 3.2, colour = "black", fill = "white", stroke = 1.1) +
  geom_text(aes(y = point, label = sprintf("%.1f", point)), vjust = -1.4, size = 3) +
  facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = reg_colors, guide = "none") +
  scale_shape_manual(values = c("Clinical reference" = 23), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Patients (%)",
       title = "Study 31: model versus trial (calibration consistency)",
       caption = paste("Bars: model with 95% bootstrap CI; diamonds: Study 31 / Chang et al.",
                       "HRZE anchors p_escape; HPMZ/HRZE and HPZ/HPMZ microbiological ratios set the dormant clearance.",
                       sep = "\n")) +
  theme_tb

# ============================================================
# Fig 6C — REMoxTB external validation (not used in calibration)
# ============================================================
rv <- read.csv(file.path(RESULTS, "remox_validation.csv"))
rv$arm_label <- ifelse(rv$arm == "REMoxTB", "Isoniazid arm\n(2HRZM/2HRM)", "Ethambutol arm\n(2EMRZ/2MR)")
rv_long <- rbind(
  data.frame(arm = rv$arm_label, source = "REMoxTB trial", ratio = rv$ratio_obs,
             lo = rv$ratio_obs_lo, hi = rv$ratio_obs_hi,
             note = sprintf("%d/%d", rv$relapse_obs, rv$n_obs)),
  data.frame(arm = rv$arm_label, source = "Model", ratio = rv$ratio_model,
             lo = rv$ratio_model_lo, hi = rv$ratio_model_hi, note = ""))
rv_long$source <- factor(rv_long$source, levels = c("REMoxTB trial", "Model"))
rv_long$arm <- factor(rv_long$arm, levels = unique(rv$arm_label))

fig6c <- ggplot(rv_long, aes(x = arm, y = ratio, colour = source, shape = source)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5),
                  size = 0.6, linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", ratio)), position = position_dodge(width = 0.5),
            hjust = -0.35, size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c("REMoxTB trial" = "black", "Model" = "#F39B7F"), name = NULL) +
  scale_shape_manual(values = c("REMoxTB trial" = 18, "Model" = 16), name = NULL) +
  scale_y_log10(breaks = c(1, 2, 3, 5, 10)) +
  labs(x = NULL, y = "Relapse ratio vs the trial's own HRZE control (log scale)",
       title = "REMoxTB: external validation (not used in calibration)",
       caption = paste("Trial: per-protocol relapse after culture conversion (control 12/510);",
                       "95% CI by Katz log method. Model: 95% bootstrap CI.", sep = "\n")) +
  theme_tb

# --- Combine Fig 6 ---
fig6 <- fig6a / (fig6b + fig6c + plot_layout(widths = c(1.35, 1))) + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "A",
                  title = "Figure 6: Virtual Population Outcomes",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave(file.path(FIGURES, "fig6_vpop_outcomes.pdf"), fig6,
       width = 13, height = 10, dpi = 300)
ggsave(file.path(FIGURES, "fig6_vpop_outcomes.png"), fig6,
       width = 13, height = 10, dpi = 300)
cat("Saved Fig 6\n")

# ============================================================
# Fig S6A — 12-month ODE burden (immune-contained; not used for relapse)
# ============================================================
fig_s6a <- ggplot(outcomes, aes(x = log10_B_12mo, fill = regimen, colour = regimen)) +
  geom_density(alpha = 0.25, linewidth = 0.5) +
  scale_fill_manual(values = reg_colors) +
  scale_colour_manual(values = reg_colors) +
  labs(x = expression(log[10]~"ODE total burden at 12 months"),
       y = "Density", fill = "Regimen", colour = "Regimen",
       title = "12-month ODE burden (immune-contained latent equilibrium)") +
  theme_tb

# ============================================================
# Fig S6B — Cumulative conversion curves (Kaplan-Meier style)
# ============================================================
max_week <- 26
week_seq <- seq(0, max_week, by = 0.5)

km_data <- do.call(rbind, lapply(levels(outcomes$regimen), function(r) {
  d <- outcomes[outcomes$regimen == r, ]
  n <- nrow(d)
  pcts <- sapply(week_seq, function(w) {
    100 * sum(d$converted & (d$conversion_day / 7) <= w) / n
  })
  data.frame(week = week_seq, conversion_pct = pcts, regimen = r)
}))

fig_s6b <- ggplot(km_data, aes(x = week, y = conversion_pct, colour = regimen)) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = reg_colors) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Time (weeks)", y = "Cumulative sputum conversion (%)",
       colour = "Regimen",
       title = "Cumulative sputum conversion curves") +
  theme_tb

# ============================================================
# Fig S6C — End-of-treatment burden by regimen (boxplot)
# ============================================================
fig_s6c <- ggplot(outcomes, aes(x = regimen, y = log10_B_eot, fill = regimen)) +
  geom_boxplot(alpha = 0.6, outlier.size = 0.3, outlier.alpha = 0.3) +
  scale_fill_manual(values = reg_colors) +
  labs(x = NULL, y = expression(log[10]~"total burden at end of treatment"),
       title = "End-of-treatment bacterial burden") +
  theme_tb +
  theme(legend.position = "none")

# --- Combine Fig S6 ---
fig_s6 <- (fig_s6a | fig_s6b) / fig_s6c +
  plot_annotation(tag_levels = "A",
                  title = "Figure S6: Virtual Population Burden Distributions and Conversion",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave(file.path(FIGURES, "fig_s6_vpop_distributions.pdf"), fig_s6,
       width = 12, height = 10, dpi = 300)
ggsave(file.path(FIGURES, "fig_s6_vpop_distributions.png"), fig_s6,
       width = 12, height = 10, dpi = 300)
cat("Saved Fig S6\n")

cat("vpop_outcomes.R complete — 2 figure sets generated.\n")
