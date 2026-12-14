#!/usr/bin/env Rscript
# Post-Antibiotic Effect & Pharmacodynamic Optimization Figures
# Figure 6: PAE-adjusted time-concentration curves, cumulative hours, PDI

library(ggplot2)

cat("=== PAE & Pharmacodynamic Optimization Figures ===\n")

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

profiles <- read.csv(file.path(RESULTS, "pae_drug_profiles.csv"), stringsAsFactors = FALSE)
cumul    <- read.csv(file.path(RESULTS, "pae_cumulative.csv"), stringsAsFactors = FALSE)
curves   <- read.csv(file.path(RESULTS, "pae_time_curves.csv"), stringsAsFactors = FALSE)
eff      <- read.csv(file.path(RESULTS, "pae_efficiency.csv"), stringsAsFactors = FALSE)

# --- Panel A: RPT vs RIF time-concentration-effect with PAE zones ---
rifas <- curves[curves$drug %in% c("rifapentine", "rifampicin"), ]
rifas$drug <- factor(rifas$drug, levels = c("rifapentine", "rifampicin"),
                     labels = c("RPT (HPMZ)", "RIF (HRZE)"))
rifas$zone <- factor(rifas$zone,
  levels = c("above_MPC", "above_MIC", "PAE", "SME", "no_effect"))

p_a <- ggplot(rifas, aes(x = time_h)) +
  geom_ribbon(data = rifas[rifas$zone == "PAE", ],
              aes(ymin = 0, ymax = max(rifas$concentration) * 0.05),
              fill = "#E64B35", alpha = 0.15) +
  geom_ribbon(data = rifas[rifas$zone == "SME", ],
              aes(ymin = 0, ymax = max(rifas$concentration) * 0.03),
              fill = "#F39B7F", alpha = 0.15) +
  geom_line(aes(y = concentration, color = drug), linewidth = 1) +
  geom_hline(aes(yintercept = 0.03), linetype = "dashed", color = "grey50", linewidth = 0.4) +
  annotate("text", x = 22, y = 0.045, label = "RPT MIC", size = 2.5, color = "grey50") +
  geom_hline(aes(yintercept = 0.06), linetype = "dotted", color = "grey60", linewidth = 0.4) +
  annotate("text", x = 22, y = 0.085, label = "RIF MIC", size = 2.5, color = "grey60") +
  scale_color_manual(values = c("RPT (HPMZ)" = "#E64B35", "RIF (HRZE)" = "#4DBBD5")) +
  scale_y_log10(limits = c(0.01, NA)) +
  facet_wrap(~drug, scales = "free_y") +
  labs(
    title = "A. Rifamycin Concentration Profiles (24h dosing interval)",
    subtitle = "RPT t½=13.5h vs RIF t½=2.5h; shaded = PAE/SME zones",
    x = "Time (hours)", y = "Concentration (µg/mL, log)", color = NULL
  ) +
  theme_tb

# --- Panel B: Effective bactericidal hours stacked bar ---
prof_bar <- profiles
prof_bar$drug <- factor(prof_bar$drug,
  levels = c("isoniazid", "rifapentine", "rifampicin", "pyrazinamide", "moxifloxacin", "ethambutol"))
prof_bar$component_mic <- prof_bar$T_above_MIC_h
prof_bar$component_pae <- pmin(prof_bar$PAE_h, prof_bar$T_effective_h - prof_bar$T_above_MIC_h)
prof_bar$component_pae[prof_bar$component_pae < 0] <- 0
prof_bar$component_sme <- prof_bar$T_effective_h - prof_bar$T_above_MIC_h - prof_bar$component_pae
prof_bar$component_sme[prof_bar$component_sme < 0] <- 0

bar_long <- data.frame(
  regimen = rep(prof_bar$regimen, 3),
  drug = rep(prof_bar$drug, 3),
  component = rep(c("T>MIC", "PAE", "SME"), each = nrow(prof_bar)),
  hours = c(prof_bar$component_mic, prof_bar$component_pae, prof_bar$component_sme),
  stringsAsFactors = FALSE
)
bar_long$component <- factor(bar_long$component, levels = c("SME", "PAE", "T>MIC"))

p_b <- ggplot(bar_long, aes(x = drug, y = hours, fill = component)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 24, linetype = "dashed", color = "grey40", linewidth = 0.4) +
  annotate("text", x = 0.5, y = 24.5, label = "τ = 24h", size = 2.5, color = "grey40", hjust = 0) +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_manual(values = c("T>MIC" = "#3C5488", "PAE" = "#E64B35", "SME" = "#F39B7F")) +
  labs(
    title = "B. Effective Bactericidal Hours per Dosing Interval",
    subtitle = "HPMZ total 73.1h vs HRZE 57.6h per day (+27% daily bactericidal work)",
    x = NULL, y = "Effective hours", fill = "Component"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 9))

# --- Panel C: Cumulative effective hours over treatment ---
cumul_drugs <- cumul[cumul$drug != "TOTAL", ]

days_seq <- c(1, 30, 60, 90, 119, 150, 182)
line_data <- data.frame()
tot <- cumul[cumul$drug == "TOTAL", ]
tot_h <- setNames(tot$cumulative_eff_hours, tot$regimen)
tot_d <- setNames(tot$treatment_days, tot$regimen)
daily_h <- setNames(tot$daily_eff_hours, tot$regimen)
cumul_pct <- 100 * tot_h[["HPMZ"]] / tot_h[["HRZE"]]
time_pct <- 100 * tot_d[["HPMZ"]] / tot_d[["HRZE"]]
for (reg in c("HPMZ", "HRZE")) {
  sub <- cumul_drugs[cumul_drugs$regimen == reg, ]
  tx_days <- max(sub$treatment_days)
  # each drug accrues its daily effective hours only on the days it is given (treatment_days per drug)
  for (d in c(days_seq[days_seq <= tx_days], 56)) {
    line_data <- rbind(line_data, data.frame(
      regimen = reg, day = d, cumul_hours = sum(sub$daily_eff_hours * pmin(d, sub$treatment_days)),
      stringsAsFactors = FALSE
    ))
  }
}

line_data <- line_data[order(line_data$regimen, line_data$day), ]
p_c <- ggplot(line_data, aes(x = day, y = cumul_hours, color = regimen)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  geom_vline(xintercept = 119, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  annotate("text", x = 121, y = max(line_data$cumul_hours) * 0.5,
           label = "HPMZ\nend (d119)", size = 2.8, color = "#E64B35", hjust = 0) +
  scale_color_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 119, 150, 182)) +
  labs(
    title = "C. Cumulative Effective Bactericidal Hours",
    subtitle = sprintf("HPMZ: %s h in %d d (%.0f%% of HRZE total in %.0f%% of the time); PZA/ETB stop at day 56",
                       format(tot_h[["HPMZ"]], big.mark = ","), tot_d[["HPMZ"]], cumul_pct, time_pct),
    x = "Treatment day", y = "Cumulative effective hours", color = "Regimen"
  ) +
  theme_tb

# --- Panel D: PDI bar chart ---
eff_plot <- eff
eff_plot$regimen <- factor(eff_plot$regimen, levels = c("HPMZ", "HRZE"))

p_d <- ggplot(eff_plot, aes(x = regimen, y = PDI, fill = regimen)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1f h/day", PDI)), vjust = -0.3, size = 4, fontface = "bold") +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "D. Pharmacodynamic Efficiency Index",
    subtitle = sprintf("Intensive phase: HPMZ %+.0f%% bactericidal work per day vs HRZE",
                       100 * (daily_h[["HPMZ"]] / daily_h[["HRZE"]] - 1)),
    x = NULL, y = "PDI (effective bactericidal h/day)", fill = "Regimen"
  ) +
  theme_tb +
  theme(legend.position = "none") +
  ylim(0, max(eff_plot$PDI) * 1.15)

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_a | p_b) / (p_c | p_d) +
  plot_annotation(
    title = "Figure 6. Post-Antibiotic Effect & Pharmacodynamic Optimization: HPMZ vs HRZE",
    subtitle = sprintf(paste0("RPT t½=13.5h (PAE 8h) + MOX t½=12h (PAE 4h) → intensive phase: HPMZ %.1f ",
                              "effective h/day vs HRZE %.1f; %.0f%% of HRZE cumulative work in %.0f%% of treatment time"),
                       daily_h[["HPMZ"]], daily_h[["HRZE"]], cumul_pct, time_pct),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig6_pae_optimization.pdf"), p_final, width = 15, height = 12)
ggsave(file.path(FIGURES, "fig6_pae_optimization.png"), p_final, width = 15, height = 12, dpi = 300)
cat("Saved: results/figures/fig6_pae_optimization.pdf/.png\n")
