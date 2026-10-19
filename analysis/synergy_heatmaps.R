#!/usr/bin/env Rscript
# Drug Synergy Heatmaps
# Bliss SI, Chou-Talalay CI, and Greco ratio across subpopulations
# Uses ggplot2 tile plots (no ComplexHeatmap dependency)

library(ggplot2)

cat("=== Synergy Heatmap Figures ===\n")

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
    panel.grid = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 11),
    axis.text = element_text(size = 10)
  )

syn <- read.csv(file.path(RESULTS, "synergy_analysis.csv"), stringsAsFactors = FALSE)
greco <- read.csv(file.path(RESULTS, "greco_analysis.csv"), stringsAsFactors = FALSE)

syn$subpopulation <- factor(syn$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))
greco$subpopulation <- factor(greco$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))

# --- Panel A: Bliss SI heatmap ---
p_bliss <- ggplot(syn, aes(x = regimen, y = subpopulation, fill = synergy_index)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%+.2f", synergy_index)), size = 4, fontface = "bold") +
  scale_fill_gradient2(
    low = "#DC0000", mid = "white", high = "#00A087",
    midpoint = 0, limits = c(-0.6, 0.2),
    name = "Synergy Index"
  ) +
  labs(
    title = "A. Bliss Independence Synergy Index",
    subtitle = "SI > 0 = synergistic, SI < 0 = antagonistic",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(legend.key.width = unit(1.5, "cm"))

# --- Panel B: Chou-Talalay CI heatmap ---
p_ct <- ggplot(syn, aes(x = regimen, y = subpopulation, fill = log10(CI))) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.1f", CI)), size = 4, fontface = "bold") +
  scale_fill_gradient2(
    low = "#00A087", mid = "#F39B7F", high = "#DC0000",
    midpoint = 0, limits = c(-0.5, 1.5),
    name = "log10(CI)"
  ) +
  labs(
    title = "B. Chou-Talalay Combination Index",
    subtitle = "CI < 1 = synergy, CI = 1 = additive, CI > 1 = antagonism",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(legend.key.width = unit(1.5, "cm"))

# --- Panel C: Greco ratio heatmap ---
p_greco <- ggplot(greco, aes(x = regimen, y = subpopulation, fill = ratio)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.2f", ratio)), size = 4, fontface = "bold") +
  scale_fill_gradient2(
    low = "#DC0000", mid = "white", high = "#00A087",
    midpoint = 1.0, limits = c(0.4, 1.2),
    name = "E_obs / E_greco"
  ) +
  labs(
    title = "C. Greco Model: Observed / Additive Expected",
    subtitle = "Ratio < 1 = sub-additive (independent action), > 1 = supra-additive",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(legend.key.width = unit(1.5, "cm"))

# --- Panel D: Kill rate comparison ---
kill_data <- data.frame(
  regimen = rep(syn$regimen, 1),
  subpopulation = rep(syn$subpopulation, 1),
  total_kill = syn$total_kill,
  stringsAsFactors = FALSE
)

p_kill <- ggplot(kill_data, aes(x = subpopulation, y = total_kill, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.3f", total_kill)),
            position = position_dodge(width = 0.7), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "D. Total Kill Rate by Subpopulation",
    subtitle = "Sum of individual drug kill rates (1/day)",
    x = NULL, y = "Total kill rate (1/day)", fill = "Regimen"
  ) +
  theme_tb +
  coord_cartesian(ylim = c(0, 1.1))

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_bliss | p_ct) / (p_greco | p_kill) +
  plot_annotation(
    title = "Figure 3. Drug Combination Synergy Analysis",
    subtitle = "HPMZ advantage in intracellular and persister compartments (MOX accumulation)",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig3_synergy_heatmaps.pdf"), p_final, width = 13, height = 11)
ggsave(file.path(FIGURES, "fig3_synergy_heatmaps.png"), p_final, width = 13, height = 11, dpi = 300)
cat("Saved: results/figures/fig3_synergy_heatmaps.pdf/.png\n")
