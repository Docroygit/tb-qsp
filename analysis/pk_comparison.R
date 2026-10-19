#!/usr/bin/env Rscript
# PK Profile Comparison: HPMZ vs HRZE
# Publication-quality concentration-time plots with MIC/MPC reference lines

library(ggplot2)

cat("=== PK Profile Comparison ===\n")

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
    strip.text = element_text(face = "bold", size = 11),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

pk <- read.csv(file.path(RESULTS, "pk_profiles.csv"), stringsAsFactors = FALSE)
msw <- read.csv(file.path(RESULTS, "msw_analysis.csv"), stringsAsFactors = FALSE)

# --- Panel A: Rifamycin comparison (RPT vs RIF) ---
rifa <- pk[pk$drug %in% c("rifampicin", "rifapentine") & pk$time_h <= 48, ]
rifa$Drug <- ifelse(rifa$drug == "rifapentine", "Rifapentine (HPMZ)", "Rifampicin (HRZE)")

mic_rif <- msw$MIC[msw$drug == "rifampicin"][1]
mpc_rif <- msw$MPC[msw$drug == "rifampicin"][1]
mic_rpt <- msw$MIC[msw$drug == "rifapentine"][1]
mpc_rpt <- msw$MPC[msw$drug == "rifapentine"][1]

p_rifa <- ggplot(rifa, aes(x = time_h, y = C_total_mg_L, color = Drug)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = mpc_rif, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  annotate("text", x = 46, y = mpc_rif * 1.3, label = "MPC (RIF)", size = 2.8, color = "grey40", hjust = 1) +
  geom_hline(yintercept = mic_rif, linetype = "dotted", color = "grey60", linewidth = 0.5) +
  annotate("text", x = 46, y = mic_rif * 1.5, label = "MIC (RIF)", size = 2.8, color = "grey60", hjust = 1) +
  scale_y_log10(limits = c(0.01, 100)) +
  scale_color_manual(values = c("Rifapentine (HPMZ)" = "#E64B35", "Rifampicin (HRZE)" = "#4DBBD5")) +
  labs(
    title = "A. Rifamycin PK: RPT vs RIF",
    x = "Time (hours)", y = "Plasma concentration (mg/L)",
    color = NULL
  ) +
  theme_tb

# --- Panel B: Companion drug comparison (MOX vs ETB) ---
comp <- pk[pk$drug %in% c("moxifloxacin", "ethambutol") & pk$time_h <= 24, ]
comp$Drug <- ifelse(comp$drug == "moxifloxacin", "Moxifloxacin (HPMZ)", "Ethambutol (HRZE)")

mic_mox <- msw$MIC[msw$drug == "moxifloxacin"][1]
mpc_mox <- msw$MPC[msw$drug == "moxifloxacin"][1]

p_comp <- ggplot(comp, aes(x = time_h, y = C_total_mg_L, color = Drug)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = mpc_mox, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  annotate("text", x = 22, y = mpc_mox * 1.3, label = "MPC (MOX)", size = 2.8, color = "grey40", hjust = 1) +
  geom_hline(yintercept = mic_mox, linetype = "dotted", color = "grey60", linewidth = 0.5) +
  annotate("text", x = 22, y = mic_mox * 1.5, label = "MIC (MOX)", size = 2.8, color = "grey60", hjust = 1) +
  scale_y_log10(limits = c(0.1, 50)) +
  scale_color_manual(values = c("Moxifloxacin (HPMZ)" = "#E64B35", "Ethambutol (HRZE)" = "#4DBBD5")) +
  labs(
    title = "B. Companion Drug PK: MOX vs ETB",
    x = "Time (hours)", y = "Plasma concentration (mg/L)",
    color = NULL
  ) +
  theme_tb

# --- Panel C: MSW stacked bar ---
msw$drug_label <- gsub(" \\(slow\\)", "*", msw$drug)
msw$Regimen <- msw$regimen

bar_data <- data.frame(
  drug = rep(msw$drug_label, 3),
  regimen = rep(msw$Regimen, 3),
  fraction = c(msw$f_above_MPC_pct, msw$f_MSW_pct, msw$f_below_MIC_pct),
  zone = rep(c("Above MPC", "MSW (MIC-MPC)", "Below MIC"), each = nrow(msw)),
  stringsAsFactors = FALSE
)
bar_data$zone <- factor(bar_data$zone, levels = c("Below MIC", "MSW (MIC-MPC)", "Above MPC"))

p_msw <- ggplot(bar_data, aes(x = drug, y = fraction, fill = zone)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_manual(values = c(
    "Above MPC" = "#00A087", "MSW (MIC-MPC)" = "#F39B7F", "Below MIC" = "#DC0000"
  )) +
  labs(
    title = "C. Time in Pharmacodynamic Zones",
    x = NULL, y = "% of dosing interval", fill = NULL
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8))

# --- Combine ---
suppressPackageStartupMessages(library(patchwork))
p_final <- (p_rifa | p_comp) / p_msw +
  plot_annotation(
    title = "Figure 1. Pharmacokinetic Comparison: HPMZ vs HRZE",
    subtitle = "RPT sustains concentrations above MPC; MOX achieves bactericidal levels",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig1_pk_comparison.pdf"), p_final, width = 12, height = 10)
ggsave(file.path(FIGURES, "fig1_pk_comparison.png"), p_final, width = 12, height = 10, dpi = 300)
cat("Saved: results/figures/fig1_pk_comparison.pdf/.png\n")
