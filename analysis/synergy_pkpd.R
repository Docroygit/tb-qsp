#!/usr/bin/env Rscript
# PK/PD-Grounded Synergy Visualization
# Figures 3b: PK/PD indices, time-synergy profiles, coverage heatmap, composite score

library(ggplot2)

cat("=== PK/PD Synergy Figures ===\n")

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
    plot.title = element_text(face = "bold", size = 12),
    strip.text = element_text(face = "bold", size = 10)
  )

pkpd <- read.csv(file.path(RESULTS, "pkpd_indices.csv"), stringsAsFactors = FALSE)
time_syn <- read.csv(file.path(RESULTS, "time_synergy_profile.csv"), stringsAsFactors = FALSE)
coverage <- read.csv(file.path(RESULTS, "subpop_coverage.csv"), stringsAsFactors = FALSE)
composite <- read.csv(file.path(RESULTS, "composite_advantage.csv"), stringsAsFactors = FALSE)

# --- Panel A: PK/PD Index Comparison (AUC/MIC bar chart) ---
pkpd$drug <- factor(pkpd$drug,
  levels = c("isoniazid", "rifapentine", "rifampicin", "pyrazinamide", "moxifloxacin", "ethambutol"))
pkpd$regimen <- factor(pkpd$regimen, levels = c("HPMZ", "HRZE"))

p_pkpd <- ggplot(pkpd, aes(x = drug, y = AUC_MIC, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  annotate("text", x = 0.5, y = 120, label = "AUC/MIC = 100\n(efficacy threshold)",
           size = 2.5, color = "grey40", hjust = 0) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  scale_y_log10(labels = scales::comma_format()) +
  labs(
    title = "A. PK/PD Index: AUC₀₋τ / MIC",
    subtitle = "RPT AUC/MIC = 12,840 (10.9× RIF); ETB fails target (30 vs 119 needed)",
    x = NULL, y = "AUC/MIC (log scale)", fill = "Regimen"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 9))

# --- Panel B: Time-Varying Bliss SI (line plot) ---
time_syn$subpopulation <- factor(time_syn$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))

p_timesyn <- ggplot(time_syn, aes(x = time_h, y = SI, color = regimen)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  facet_wrap(~subpopulation, ncol = 2) +
  scale_color_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "B. Time-Varying Bliss Synergy Index (0–24h dosing interval)",
    subtitle = "HPMZ closer to additive across all subpopulations (SI closer to 0)",
    x = "Time (hours post-dose)", y = "Bliss SI", color = "Regimen"
  ) +
  theme_tb

# --- Panel C: Subpopulation Coverage Heatmap ---
coverage$subpopulation <- factor(coverage$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))
coverage$drug <- factor(coverage$drug,
  levels = c("isoniazid", "rifapentine", "rifampicin", "pyrazinamide", "moxifloxacin", "ethambutol"))

p_coverage <- ggplot(coverage, aes(x = drug, y = subpopulation, fill = pct_contribution)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = ifelse(pct_contribution > 0, sprintf("%.0f%%", pct_contribution), "")),
            size = 3, fontface = "bold") +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_gradient(low = "white", high = "#E64B35", limits = c(0, 60), name = "% of total kill") +
  labs(
    title = "C. Drug Contribution to Subpopulation Kill Rates",
    subtitle = "HPMZ: MOX dominates intracellular (50%); HRZE: RIF dominates intracellular (54%)",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
        panel.grid = element_blank())

# --- Panel D: Composite Advantage Score (normalized 0-1) ---
comp_plot <- composite
comp_plot$metric <- gsub("_", " ", comp_plot$metric)
comp_plot$metric <- factor(comp_plot$metric,
  levels = rev(unique(comp_plot$metric)))
comp_plot$regimen <- factor(comp_plot$regimen, levels = c("HPMZ", "HRZE"))

p_composite <- ggplot(comp_plot, aes(x = score, y = metric, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  scale_x_continuous(limits = c(0, 1.05), breaks = c(0, 0.5, 1.0)) +
  labs(
    title = "D. Normalized Composite Score (0-1 per metric)",
    subtitle = "HPMZ: 5.5/6.0 vs HRZE: 0.5/6.0 (83% net advantage)",
    x = "Score (0=worse, 0.5=equal, 1=better)", y = NULL, fill = "Regimen"
  ) +
  theme_tb

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_pkpd | p_timesyn) / (p_coverage | p_composite) +
  plot_annotation(
    title = "Figure 3b. PK/PD-Grounded Synergy Analysis: HPMZ vs HRZE",
    subtitle = paste0("HPMZ: 4/4 drugs meet PK/PD targets (HRZE: 3/4); ",
                      "MOX adds DNA gyrase coverage absent in HRZE; ",
                      "normalized composite 5.5/6 vs 0.5/6"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig3b_synergy_pkpd.pdf"), p_final, width = 15, height = 12)
ggsave(file.path(FIGURES, "fig3b_synergy_pkpd.png"), p_final, width = 15, height = 12, dpi = 300)
cat("Saved: results/figures/fig3b_synergy_pkpd.pdf/.png\n")
