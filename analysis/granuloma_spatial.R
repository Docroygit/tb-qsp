#!/usr/bin/env Rscript
# Granuloma spatial PK (manuscript Figure 4), from script 10 outputs.
# A: steady-state peak free-drug concentration per drug x compartment, coloured by
#    pharmacodynamic zone (below MIC / mutant selection window / above MPC)
# B: days to 2-log kill by compartment and subpopulation
# C: burden-weighted sterilization index, split by compartment contribution

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

cat("=== Granuloma Spatial PK Figure (Fig. 4) ===\n")

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
ROOT <- if (length(script_path) > 0) normalizePath(file.path(dirname(script_path), "..")) else normalizePath("..")
if (!file.exists(file.path(ROOT, "results"))) ROOT <- getwd()
RESULTS <- file.path(ROOT, "results", "simulations")
FIGURES <- file.path(ROOT, "results", "figures")
dir.create(FIGURES, showWarnings = FALSE, recursive = TRUE)

theme_tb <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 12),
        strip.text = element_text(face = "bold", size = 10))

conc  <- read.csv(file.path(RESULTS, "granuloma_drug_concentrations.csv"), stringsAsFactors = FALSE)
kills <- read.csv(file.path(RESULTS, "granuloma_kill_rates.csv"), stringsAsFactors = FALSE)
steril <- read.csv(file.path(RESULTS, "granuloma_sterilization.csv"), stringsAsFactors = FALSE)

comp_order <- c("Cellular rim", "Cavity wall", "Fibrotic capsule", "Caseum core")
reg_cols <- c(HPMZ = "#E64B35", HRZE = "#4DBBD5")
drug_lab <- c(isoniazid = "Isoniazid", rifapentine = "Rifapentine", rifampicin = "Rifampicin",
              moxifloxacin = "Moxifloxacin", ethambutol = "Ethambutol", pyrazinamide = "Pyrazinamide")
is_true <- function(x) x %in% c(TRUE, "true", "TRUE")

# --- Panel A: free-drug peak concentration by pharmacodynamic zone ---
conc$zone <- ifelse(is_true(conc$above_MPC), "Above MPC",
             ifelse(is_true(conc$above_MIC), "MIC to MPC (MSW)", "Below MIC"))
conc$zone <- factor(conc$zone, levels = c("Below MIC", "MIC to MPC (MSW)", "Above MPC"))
conc$compartment <- factor(conc$compartment, levels = rev(comp_order))
conc$drug_label <- factor(drug_lab[conc$drug],
  levels = c("Isoniazid", "Rifapentine", "Rifampicin", "Moxifloxacin", "Ethambutol", "Pyrazinamide"))
conc$regimen <- factor(conc$regimen, levels = c("HPMZ", "HRZE"))
fmt_conc <- function(x) ifelse(x >= 10, sprintf("%.0f", x), ifelse(x >= 1, sprintf("%.1f", x), sprintf("%.2f", x)))

p_conc <- ggplot(conc, aes(x = drug_label, y = compartment, fill = zone)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = fmt_conc(C_tissue)), size = 3.2, fontface = "bold") +
  facet_wrap(~regimen, ncol = 2, scales = "free_x") +
  scale_fill_manual(values = c("Below MIC" = "#DC0000", "MIC to MPC (MSW)" = "#F39B7F",
                               "Above MPC" = "#00A087"), drop = FALSE, name = NULL) +
  labs(title = "Peak free-drug concentration by compartment (mg/L)", x = NULL, y = NULL) +
  theme_tb +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1))

# --- Panel B: days to 2-log kill ---
kills$compartment <- factor(kills$compartment, levels = comp_order)
kills$regimen <- factor(kills$regimen, levels = c("HPMZ", "HRZE"))
kills$subpopulation <- factor(kills$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"),
  labels = c("Replicating", "Non-replicating", "Intracellular", "Persister"))
kb <- kills[kills$time_to_2log_days < 999, ]

p_kill <- ggplot(kb, aes(x = subpopulation, y = time_to_2log_days, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  facet_wrap(~compartment, ncol = 2) +
  scale_fill_manual(values = reg_cols, name = NULL) +
  labs(title = "Days to 2-log kill", x = NULL, y = "Days") +
  theme_tb +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 9))

# --- Panel C: burden-weighted sterilization index by compartment contribution ---
# Compartment burden fractions sum to 1 (script 10), so the stacked total is the
# burden-weighted mean time to 2-log kill.
steril$compartment <- factor(steril$compartment, levels = rev(comp_order))
steril$regimen <- factor(steril$regimen, levels = c("HPMZ", "HRZE"))
totals <- aggregate(weighted_sterilization_days ~ regimen, steril, sum)
comp_fill <- c("Cellular rim" = "#8491B4", "Cavity wall" = "#91D1C2",
               "Fibrotic capsule" = "#B09C85", "Caseum core" = "#7E6148")

p_index <- ggplot(steril, aes(x = regimen, y = weighted_sterilization_days, fill = compartment)) +
  geom_col(width = 0.55, colour = "white") +
  geom_text(data = totals, aes(x = regimen, y = weighted_sterilization_days,
                               label = sprintf("%.1f days", weighted_sterilization_days)),
            inherit.aes = FALSE, vjust = -0.4, fontface = "bold", size = 4) +
  scale_fill_manual(values = comp_fill, breaks = comp_order, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Burden-weighted sterilization index", x = NULL, y = "Days") +
  theme_tb +
  guides(fill = guide_legend(nrow = 2))

p_final <- p_conc / (p_kill | p_index) +
  plot_layout(heights = c(1, 1.25)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(FIGURES, "fig5a_granuloma_spatial.pdf"), p_final, width = 13, height = 12)
ggsave(file.path(FIGURES, "fig5a_granuloma_spatial.png"), p_final, width = 13, height = 12, dpi = 300)
cat("Saved: results/figures/fig5a_granuloma_spatial.pdf/.png\n")
print(totals)
