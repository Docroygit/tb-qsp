#!/usr/bin/env Rscript
# Resistance Emergence Analysis
# MPC/MSW comparison and sensitivity parameter importance

library(ggplot2)

cat("=== Resistance Analysis Figures ===\n")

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

theme_tb <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 11)
  )

msw <- read.csv(file.path(RESULTS, "msw_analysis.csv"), stringsAsFactors = FALSE)
sobol <- read.csv(file.path(RESULTS, "sobol_first_order.csv"), stringsAsFactors = FALSE)
morris <- read.csv(file.path(RESULTS, "morris_sensitivity.csv"), stringsAsFactors = FALSE)

# --- Panel A: MSW grouped bar chart ---
msw$drug_label <- gsub(" \\(slow\\)", "*", msw$drug)
msw$drug_label <- factor(msw$drug_label,
  levels = c("isoniazid*", "rifapentine", "pyrazinamide", "moxifloxacin",
             "rifampicin", "ethambutol"))

p_msw <- ggplot(msw, aes(x = drug_label, y = f_MSW_pct, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", f_MSW_pct)),
            position = position_dodge(width = 0.8), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "A. Time in Mutant Selection Window",
    subtitle = "Fraction of dosing interval between MIC and MPC",
    x = NULL, y = "% of dosing interval in MSW", fill = "Regimen"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  coord_cartesian(ylim = c(0, 60))

# --- Panel B: Sobol indices (parameter importance) ---
sobol_long <- data.frame(
  parameter = rep(sobol$parameter, 4),
  regimen = rep(c("HRZE", "HPMZ", "HPZ", "REMoxTB"), each = nrow(sobol)),
  S1 = c(sobol$S1_HRZE, sobol$S1_HPMZ, sobol$S1_HPZ, sobol$S1_REMoxTB),
  stringsAsFactors = FALSE
)
sobol_long <- sobol_long[sobol_long$S1 > 0.001, ]
sobol_long$parameter <- gsub("γ_", "gamma_", sobol_long$parameter)
sobol_long$parameter <- factor(sobol_long$parameter,
  levels = rev(unique(sobol_long$parameter[order(sobol_long$S1)])))

p_sobol <- ggplot(sobol_long, aes(x = S1, y = parameter, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c(
    "HRZE" = "#4DBBD5", "HPMZ" = "#E64B35", "HPZ" = "#00A087", "REMoxTB" = "#3C5488"
  )) +
  labs(
    title = "B. Sobol First-Order Sensitivity Indices",
    subtitle = "Fraction of P_micro variance explained by each parameter",
    x = "S1 index", y = NULL, fill = "Regimen"
  ) +
  theme_tb

# --- Panel C: Morris screening (mean |EE| vs std EE) ---
morris_long <- data.frame(
  parameter = rep(morris$parameter, 4),
  regimen = rep(c("HRZE", "HPMZ", "HPZ", "REMoxTB"), each = nrow(morris)),
  mean_ee = c(morris$HRZE_mean_abs_ee, morris$HPMZ_mean_abs_ee,
              morris$HPZ_mean_abs_ee, morris$REMoxTB_mean_abs_ee),
  std_ee = c(morris$HRZE_std_ee, morris$HPMZ_std_ee,
             morris$HPZ_std_ee, morris$REMoxTB_std_ee),
  stringsAsFactors = FALSE
)
morris_long$parameter <- gsub("γ_", "gamma_", morris_long$parameter)

p_morris <- ggplot(morris_long, aes(x = mean_ee, y = std_ee, color = regimen)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_text(aes(label = parameter), size = 2.2, vjust = -0.8, hjust = 0.5, check_overlap = TRUE) +
  scale_color_manual(values = c(
    "HRZE" = "#4DBBD5", "HPMZ" = "#E64B35", "HPZ" = "#00A087", "REMoxTB" = "#3C5488"
  )) +
  labs(
    title = "C. Morris Screening: Mean vs Spread of Elementary Effects",
    subtitle = "Upper-right = influential + nonlinear/interactive",
    x = "Mean |EE|", y = "Std(EE)", color = "Regimen"
  ) +
  theme_tb

suppressPackageStartupMessages(library(patchwork))
p_final <- p_msw / (p_sobol | p_morris) +
  plot_annotation(
    title = "Figure 2. Resistance Risk and Parameter Sensitivity",
    theme = theme(plot.title = element_text(face = "bold", size = 14))
  )

ggsave(file.path(FIGURES, "fig2_resistance_sensitivity.pdf"), p_final, width = 14, height = 11)
ggsave(file.path(FIGURES, "fig2_resistance_sensitivity.png"), p_final, width = 14, height = 11, dpi = 300)
cat("Saved: results/figures/fig2_resistance_sensitivity.pdf/.png\n")
