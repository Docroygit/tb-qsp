#!/usr/bin/env Rscript
# DILI Risk Analysis
# Peak ALT distributions, NAT2 stratification, mechanism decomposition
# Uses ggplot2 (no forestplot dependency)

library(ggplot2)

cat("=== DILI Risk Figures ===\n")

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

dili <- read.csv(file.path(RESULTS, "dili_analysis.csv"), stringsAsFactors = FALSE)
dili_sum <- read.csv(file.path(RESULTS, "dili_summary.csv"), stringsAsFactors = FALSE)

ULN <- 40.0

# --- Panel A: Peak ALT distribution ---
p_alt <- ggplot(dili, aes(x = peak_ALT, fill = regimen)) +
  geom_histogram(bins = 50, alpha = 0.7, position = "identity") +
  geom_vline(xintercept = 3 * ULN, linetype = "dashed", color = "orange", linewidth = 0.6) +
  annotate("text", x = 3 * ULN + 2, y = Inf, label = "3x ULN", vjust = 1.5,
           size = 3, color = "orange", fontface = "bold") +
  geom_vline(xintercept = 5 * ULN, linetype = "dashed", color = "red", linewidth = 0.6) +
  annotate("text", x = 5 * ULN + 2, y = Inf, label = "5x ULN", vjust = 1.5,
           size = 3, color = "red", fontface = "bold") +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "A. Peak ALT Distribution (1000 patients/regimen)",
    x = "Peak ALT (U/L)", y = "Count", fill = "Regimen"
  ) +
  theme_tb

# --- Panel B: NAT2-stratified peak ALT ---
dili$NAT2 <- ifelse(dili$nat2_slow, "Slow acetylator", "Fast acetylator")

p_nat2 <- ggplot(dili, aes(x = regimen, y = peak_ALT, fill = NAT2)) +
  geom_boxplot(width = 0.6, outlier.size = 0.8, alpha = 0.8) +
  geom_hline(yintercept = ULN, linetype = "dotted", color = "grey50") +
  annotate("text", x = 0.5, y = ULN + 0.5, label = "ULN", size = 3, color = "grey50", hjust = 0) +
  scale_fill_manual(values = c("Slow acetylator" = "#F39B7F", "Fast acetylator" = "#91D1C2")) +
  labs(
    title = "B. Peak ALT by NAT2 Status",
    subtitle = "Slow acetylators have higher INH exposure (lower clearance)",
    x = NULL, y = "Peak ALT (U/L)", fill = NULL
  ) +
  theme_tb

# --- Panel C: Hepatocyte viability at end of treatment ---
p_viable <- ggplot(dili, aes(x = viable_fraction, fill = regimen)) +
  geom_histogram(bins = 40, alpha = 0.7, position = "identity") +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "C. Hepatocyte Viability at End of Treatment",
    subtitle = "HPMZ: shorter exposure preserves liver function",
    x = "Viable hepatocyte fraction", y = "Count", fill = "Regimen"
  ) +
  theme_tb

# --- Panel D: Mechanism decomposition bar chart ---
mech_data <- data.frame(
  mechanism = c("CYP2E1 induction\n(fold over baseline)",
                "BSEP activity\n(% uninhibited)",
                "MRP2 activity\n(% uninhibited)",
                "Bile acid level\n(relative)",
                "CYP2E1 induction\n(fold over baseline)",
                "BSEP activity\n(% uninhibited)",
                "MRP2 activity\n(% uninhibited)",
                "Bile acid level\n(relative)"),
  regimen = rep(c("HRZE", "HPMZ"), each = 4),
  value = c(3.5, 50, 40, 273,    # HRZE: RIF
            2.0, 58, 50, 27.6),  # HPMZ: RPT
  stringsAsFactors = FALSE
)
mech_data$mechanism <- factor(mech_data$mechanism,
  levels = unique(mech_data$mechanism[c(1,2,3,4)]))

p_mech <- ggplot(mech_data, aes(x = mechanism, y = value, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.1f", value)),
            position = position_dodge(width = 0.7), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "D. DILI Mechanism: RPT vs RIF",
    subtitle = "RPT induces CYP2E1 less and inhibits transporters less",
    x = NULL, y = "Value", fill = "Regimen"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(size = 9))

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_alt | p_nat2) / (p_viable | p_mech) +
  plot_annotation(
    title = "Figure 4. Drug-Induced Liver Injury Risk: HPMZ vs HRZE",
    subtitle = "HPMZ: lower CYP2E1 induction (2.0x vs 3.5x) + less transporter inhibition + shorter exposure",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig4_dili_risk.pdf"), p_final, width = 14, height = 11)
ggsave(file.path(FIGURES, "fig4_dili_risk.png"), p_final, width = 14, height = 11, dpi = 300)
cat("Saved: results/figures/fig4_dili_risk.pdf/.png\n")
