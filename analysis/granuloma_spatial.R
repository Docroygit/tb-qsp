#!/usr/bin/env Rscript
# Granuloma Spatial PK Visualization
# Figure 5: Drug distribution across granuloma compartments

library(ggplot2)

cat("=== Granuloma Spatial PK Figures ===\n")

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

conc <- read.csv(file.path(RESULTS, "granuloma_drug_concentrations.csv"), stringsAsFactors = FALSE)
kills <- read.csv(file.path(RESULTS, "granuloma_kill_rates.csv"), stringsAsFactors = FALSE)
coverage <- read.csv(file.path(RESULTS, "granuloma_coverage.csv"), stringsAsFactors = FALSE)
sterilization <- read.csv(file.path(RESULTS, "granuloma_sterilization.csv"), stringsAsFactors = FALSE)

comp_order <- c("Cellular rim", "Caseum core", "Cavity wall", "Fibrotic capsule")

# --- Panel A: Drug concentration heatmap ---
conc$compartment <- factor(conc$compartment, levels = comp_order)
conc$regimen <- factor(conc$regimen, levels = c("HPMZ", "HRZE"))

p_conc <- ggplot(conc, aes(x = drug, y = compartment, fill = log10(C_tissue + 0.001))) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", C_tissue)), size = 2.5, fontface = "bold") +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_gradient2(
    low = "#FFFFFF", mid = "#FDD49E", high = "#E64B35",
    midpoint = 0.5, name = "log10(C_tissue)"
  ) +
  labs(
    title = "A. Drug Tissue Concentrations Across Granuloma Layers",
    subtitle = "MOX accumulates 10x in cellular rim; ETB fails caseum (0.29 vs MIC 1.0)",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8))

# --- Panel B: Coverage map (drugs > MIC) ---
coverage$compartment <- factor(coverage$compartment, levels = comp_order)
coverage$regimen <- factor(coverage$regimen, levels = c("HPMZ", "HRZE"))

p_cov <- ggplot(coverage, aes(x = regimen, y = compartment, fill = n_drugs_above_MIC)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = paste0(n_drugs_above_MIC, "/4")), size = 4, fontface = "bold") +
  scale_fill_gradient(low = "#FEE8C8", high = "#2166AC", limits = c(2, 4), name = "Drugs >MIC") +
  labs(
    title = "B. Spatial Coverage: Drugs Above MIC",
    subtitle = "HPMZ 4/4 everywhere; HRZE loses ETB in caseum + fibrotic capsule",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(panel.grid = element_blank())

# --- Panel C: Sterilization time comparison ---
kills_2log <- kills[kills$time_to_2log_days < 999, ]
kills_2log$compartment <- factor(kills_2log$compartment, levels = comp_order)
kills_2log$regimen <- factor(kills_2log$regimen, levels = c("HPMZ", "HRZE"))
kills_2log$subpopulation <- factor(kills_2log$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))

p_steril <- ggplot(kills_2log, aes(x = subpopulation, y = time_to_2log_days, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  facet_wrap(~compartment, ncol = 2) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "C. Time to 2-log Kill by Compartment and Subpopulation",
    subtitle = "HPMZ 13-17 days for persisters vs HRZE 30-36 days (2x faster)",
    x = NULL, y = "Days to 2-log reduction", fill = "Regimen"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8))

# --- Panel D: Composite sterilization index ---
sterilization$compartment <- factor(sterilization$compartment, levels = comp_order)
sterilization$regimen <- factor(sterilization$regimen, levels = c("HPMZ", "HRZE"))

composite <- aggregate(weighted_sterilization_days ~ regimen, sterilization, sum)
names(composite)[2] <- "composite_index"

p_composite <- ggplot(composite, aes(x = regimen, y = composite_index, fill = regimen)) +
  geom_col(width = 0.5) +
  geom_text(aes(label = sprintf("%.1f days", composite_index)), vjust = -0.3, size = 4, fontface = "bold") +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "D. Composite Spatial Sterilization Index",
    subtitle = "HPMZ 8.2 vs HRZE 15.0 weighted days (1.8x faster)",
    x = NULL, y = "Burden-weighted sterilization (days)", fill = "Regimen"
  ) +
  theme_tb +
  coord_cartesian(ylim = c(0, max(composite$composite_index) * 1.2))

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_conc | p_cov) / (p_steril | p_composite) +
  plot_annotation(
    title = "Figure 5. Granuloma Spatial Pharmacokinetics: HPMZ vs HRZE",
    subtitle = paste0("HPMZ: 4/4 drugs above MIC in all compartments (HRZE: 3/4 in caseum+fibrotic); ",
                      "1.8x faster composite sterilization; MOX dominates intracellular niches"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig5a_granuloma_spatial.pdf"), p_final, width = 16, height = 12)
ggsave(file.path(FIGURES, "fig5a_granuloma_spatial.png"), p_final, width = 16, height = 12, dpi = 300)
cat("Saved: results/figures/fig5a_granuloma_spatial.pdf/.png\n")
