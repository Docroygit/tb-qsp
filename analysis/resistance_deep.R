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
    subtitle = "HPMZ: 98.6% resistance-free vs HRZE: 95.8% at end of treatment",
    x = "Day of treatment", y = "Resistance-free (%)", color = "Regimen"
  ) +
  geom_vline(xintercept = 56, linetype = "dotted", color = "grey50", linewidth = 0.4) +
  annotate("text", x = 58, y = 93.5, label = "HRZE\ncont. phase", size = 2.5, hjust = 0, color = "grey40") +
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
    subtitle = "INH monoresistance dominates; HPMZ has lowest overall risk",
    x = NULL, y = "Patients with resistance (%)"
  ) +
  theme_tb

# --- Panel C: Resistance tax comparison ---
tax_plot <- tax[tax$metric %in% c("Treatment days", "Total MSW-days (all drugs)",
                                    "P(any resistance)", "Continuation phase days (INH+RIF only)"), ]
tax_long <- data.frame(
  metric = rep(c("Treatment\ndays", "Total\nMSW-days", "P(any\nresist) x1000", "Continuation\nphase days"),
               each = 2),
  regimen = rep(c("HPMZ", "HRZE"), 4),
  value = c(119, 182,
            tax_plot$HPMZ[2], tax_plot$HRZE[2],
            tax_plot$HPMZ[3] * 1000, tax_plot$HRZE[3] * 1000,
            0, 126),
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
    subtitle = "HPMZ: -35% days, -4% MSW-days, -75% P(resist), no continuation phase",
    x = NULL, y = "Value", fill = "Regimen"
  ) +
  theme_tb

# --- Panel D: Active drug coverage timeline ---
hrze_drugs <- data.frame(
  drug = c(rep("INH", 182), rep("RIF", 182), rep("PZA", 56), rep("ETB", 56)),
  day = c(1:182, 1:182, 1:56, 1:56),
  regimen = "HRZE",
  active = 1,
  stringsAsFactors = FALSE
)
hpmz_drugs <- data.frame(
  drug = c(rep("INH", 119), rep("RPT", 119), rep("PZA", 119), rep("MOX", 119)),
  day = c(1:119, 1:119, 1:119, 1:119),
  regimen = "HPMZ",
  active = 1,
  stringsAsFactors = FALSE
)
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
    subtitle = "HRZE loses PZA+ETB at month 2; HPMZ maintains 4-drug coverage throughout",
    x = "Day of treatment", y = NULL
  ) +
  theme_tb +
  theme(panel.grid = element_blank())

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_surv | p_vpop) / (p_tax | p_timeline) +
  plot_annotation(
    title = "Figure 2b. Deep Resistance Analysis: Stochastic Emergence & Resistance Tax",
    subtitle = paste0("HPMZ P(any)=1.4% vs HRZE 5.7% (4.1x lower); ",
                      "RPT: 0% MSW (RIF: 31.7%); ",
                      "no continuation phase vulnerability"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig2b_resistance_deep.pdf"), p_final, width = 15, height = 12)
ggsave(file.path(FIGURES, "fig2b_resistance_deep.png"), p_final, width = 15, height = 12, dpi = 300)
cat("Saved: results/figures/fig2b_resistance_deep.pdf/.png\n")
