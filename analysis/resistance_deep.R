#!/usr/bin/env Rscript
# Deep Resistance Analysis Visualization
# Figure 2b: Time-to-resistance, VPop incidence, resistance tax, continuation phase

library(ggplot2)

cat("=== Deep Resistance Figures ===\n")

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

time_prof <- read.csv(file.path(RESULTS, "resistance_time_profile.csv"), stringsAsFactors = FALSE)
vpop <- read.csv(file.path(RESULTS, "resistance_vpop.csv"), stringsAsFactors = FALSE)
tax <- read.csv(file.path(RESULTS, "resistance_tax.csv"), stringsAsFactors = FALSE)
profiles <- read.csv(file.path(RESULTS, "resistance_profiles.csv"), stringsAsFactors = FALSE)

# End-of-treatment INH resistance-free fraction and P(any resistance), from the outputs
eot_day <- c(HPMZ = 119, HRZE = 182, HPZ = 119, REMoxTB = 119)
inh_free <- sapply(names(eot_day), function(r)
  100 * (1 - time_prof$cumulative_P_resist[time_prof$regimen == r & time_prof$drug == "isoniazid" &
                                            time_prof$day == eot_day[[r]]]))
p_any <- setNames(profiles$P_any_resistance, profiles$regimen)
tax_val <- function(metric, reg) tax[[reg]][tax$metric == metric]

reg_colors <- c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5", "HPZ" = "#00A087", "REMoxTB" = "#F39B7F")

# --- Panel A: Time-to-resistance survival curves (1 - cumulative P) ---
# Focus on INH and rifamycin resistance
time_inh <- time_prof[time_prof$drug %in% c("isoniazid") & time_prof$cumulative_P_resist > 0, ]
time_inh$survival <- 1 - time_inh$cumulative_P_resist
time_inh$regimen <- factor(time_inh$regimen, levels = c("HPMZ", "HRZE", "HPZ", "REMoxTB"))

p_surv <- ggplot(time_inh, aes(x = day, y = survival * 100, color = regimen)) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = reg_colors) +
  scale_y_continuous(limits = c(93, 100), breaks = seq(93, 100, 1)) +
  labs(
    title = "A. Resistance-Free Survival: INH Monoresistance",
    subtitle = sprintf("HPMZ: %.1f%% resistance-free vs HRZE: %.1f%% at end of treatment",
                       inh_free[["HPMZ"]], inh_free[["HRZE"]]),
    x = "Day of treatment", y = "Resistance-free (%)", color = "Regimen"
  ) +
  geom_vline(xintercept = 56, linetype = "dotted", color = "grey50", linewidth = 0.4) +
  annotate("text", x = 58, y = 93.5, label = "Continuation\nphase", size = 2.5, hjust = 0, color = "grey40") +
  geom_vline(xintercept = 119, linetype = "dashed", color = "#E64B35", linewidth = 0.3) +
  annotate("text", x = 121, y = 94, label = "HPMZ\nend tx", size = 2.5, hjust = 0, color = "#E64B35") +
  theme_tb

# --- Panel B: VPop resistance incidence by regimen and first drug ---
vpop_emerged <- vpop[vpop$any_resistance == "true" | vpop$any_resistance == TRUE, ]
if (nrow(vpop_emerged) > 0) {
  vpop_summary <- aggregate(patient ~ regimen + first_drug_resistant, data = vpop_emerged, FUN = length)
  names(vpop_summary)[3] <- "count"

  totals <- aggregate(patient ~ regimen, data = vpop, FUN = length)
  names(totals)[2] <- "total"
  vpop_summary <- merge(vpop_summary, totals, by = "regimen")
  vpop_summary$pct <- vpop_summary$count / vpop_summary$total * 100
} else {
  vpop_summary <- data.frame(regimen = character(), first_drug_resistant = character(),
                              count = numeric(), total = numeric(), pct = numeric())
}

vpop_summary$regimen <- factor(vpop_summary$regimen, levels = c("HPMZ", "HRZE", "HPZ", "REMoxTB"))

p_vpop <- ggplot(vpop_summary, aes(x = regimen, y = pct, fill = first_drug_resistant)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), position = position_stack(vjust = 0.5), size = 3) +
  scale_fill_brewer(palette = "Set2", name = "First drug resistant") +
  labs(
    title = "B. Resistance Incidence (1000 Virtual Patients)",
    subtitle = "Share of patients with any emergent resistance, by first drug affected",
    x = NULL, y = "Patients with resistance (%)"
  ) +
  theme_tb

# --- Panel C: Resistance tax comparison ---
tax_long <- data.frame(
  metric = rep(c("Treatment\ndays", "Total\nMSW-days", "P(any\nresist) x1000", "Continuation\nphase days"),
               each = 2),
  regimen = rep(c("HPMZ", "HRZE"), 4),
  value = c(tax_val("Treatment days", "HPMZ"), tax_val("Treatment days", "HRZE"),
            tax_val("Total MSW-days (all drugs)", "HPMZ"), tax_val("Total MSW-days (all drugs)", "HRZE"),
            tax_val("P(any resistance)", "HPMZ") * 1000, tax_val("P(any resistance)", "HRZE") * 1000,
            tax_val("Continuation phase days", "HPMZ"), tax_val("Continuation phase days", "HRZE")),
  stringsAsFactors = FALSE
)
tax_long$metric <- factor(tax_long$metric,
  levels = c("Treatment\ndays", "Total\nMSW-days", "P(any\nresist) x1000", "Continuation\nphase days"))
tax_long$regimen <- factor(tax_long$regimen, levels = c("HPMZ", "HRZE"))

p_tax <- ggplot(tax_long, aes(x = metric, y = value, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = round(value, 1)), position = position_dodge(width = 0.7),
            vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "C. Resistance Tax: Treatment Shortening",
    subtitle = sprintf("HPMZ vs HRZE: days %+.0f%%, MSW-days %+.0f%%, P(any resistance) %+.0f%%",
                       100 * (tax_val("Treatment days", "HPMZ") / tax_val("Treatment days", "HRZE") - 1),
                       100 * (tax_val("Total MSW-days (all drugs)", "HPMZ") / tax_val("Total MSW-days (all drugs)", "HRZE") - 1),
                       100 * (tax_val("P(any resistance)", "HPMZ") / tax_val("P(any resistance)", "HRZE") - 1)),
    x = NULL, y = "Value", fill = "Regimen"
  ) +
  theme_tb

# --- Panel D: Active drug coverage timeline ---
# Trial schedules (src/regimens.jl): intensive days 1-56, then continuation
phase_rows <- function(reg, drug, days) data.frame(drug = drug, day = days, regimen = reg, active = 1,
                                                   stringsAsFactors = FALSE)
hrze_drugs <- rbind(phase_rows("HRZE", "INH", 1:182), phase_rows("HRZE", "RIF", 1:182),
                    phase_rows("HRZE", "PZA", 1:56), phase_rows("HRZE", "ETB", 1:56))
hpmz_drugs <- rbind(phase_rows("HPMZ", "INH", 1:119), phase_rows("HPMZ", "RPT", 1:119),
                    phase_rows("HPMZ", "PZA", 1:56), phase_rows("HPMZ", "MOX", 1:119))
timeline <- rbind(hrze_drugs, hpmz_drugs)
timeline$drug <- factor(timeline$drug, levels = c("INH", "RIF", "RPT", "PZA", "ETB", "MOX"))
timeline$regimen <- factor(timeline$regimen, levels = c("HPMZ", "HRZE"))

drug_cols <- c("INH" = "#E64B35", "RIF" = "#4DBBD5", "RPT" = "#3C5488",
               "PZA" = "#F39B7F", "ETB" = "#B09C85", "MOX" = "#00A087")

p_timeline <- ggplot(timeline, aes(x = day, y = drug, fill = drug)) +
  geom_tile(height = 0.7) +
  facet_wrap(~regimen, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = drug_cols, guide = "none") +
  geom_vline(xintercept = 56, linetype = "dashed", color = "grey30", linewidth = 0.4) +
  annotate("text", x = 58, y = 0.5, label = "Intensive -> Continuation",
           size = 2.5, hjust = 0, color = "grey30") +
  labs(
    title = "D. Drug Coverage Timeline",
    subtitle = "Both regimens drop PZA at week 8; HRZE continues H+R (18 wk), HPMZ continues H+P+M (9 wk)",
    x = "Day of treatment", y = NULL
  ) +
  theme_tb +
  theme(panel.grid = element_blank())

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_surv | p_vpop) / (p_tax | p_timeline)

ggsave(file.path(FIGURES, "fig2b_resistance_deep.pdf"), p_final, width = 15, height = 12)
ggsave(file.path(FIGURES, "fig2b_resistance_deep.png"), p_final, width = 15, height = 12, dpi = 300)
cat("Saved: results/figures/fig2b_resistance_deep.pdf/.png\n")
