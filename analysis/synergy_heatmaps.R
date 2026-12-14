#!/usr/bin/env Rscript
# Drug Synergy & PK-PD Analysis Figures
# Panel A: Bliss SI heatmap
# Panel B: Drug contribution decomposition (stacked bars)
# Panel C: PK-PD linkage radar (AUC/MIC, Cmax/MIC, T>MIC, T>MPC)
# Panel D: Time-varying combination kill rate over dosing interval
# Panel E: Drug dispensability (leave-one-out)
# Panel F: Portfolio coverage comparison

library(ggplot2)

cat("=== Enhanced Synergy & PK-PD Figures ===\n")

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
    plot.title = element_text(face = "bold", size = 12),
    strip.text = element_text(face = "bold", size = 10),
    axis.text = element_text(size = 9)
  )

# Load data
syn <- read.csv(file.path(RESULTS, "synergy_analysis.csv"), stringsAsFactors = FALSE,
                 row.names = NULL, check.names = FALSE)
# Fix column shift caused by unquoted commas in ct_interpretation
if ("row.names" %in% names(syn)) {
  names(syn) <- c("regimen", "subpopulation", "total_kill", "sum_kmax",
                   "E_observed", "E_bliss", "synergy_index", "bliss_interpretation",
                   "CI", "ct_interpretation", "ct_extra")
  syn$ct_interpretation <- paste0(syn$ct_interpretation, syn$ct_extra)
  syn$ct_extra <- NULL
}
contrib <- read.csv(file.path(RESULTS, "synergy_drug_contributions.csv"), stringsAsFactors = FALSE)
pkpd <- read.csv(file.path(RESULTS, "synergy_pkpd_indices.csv"), stringsAsFactors = FALSE)
tkill <- read.csv(file.path(RESULTS, "synergy_time_kill.csv"), stringsAsFactors = FALSE)
disp <- read.csv(file.path(RESULTS, "synergy_dispensability.csv"), stringsAsFactors = FALSE)
portfolio <- read.csv(file.path(RESULTS, "synergy_portfolio.csv"), stringsAsFactors = FALSE)

syn$subpopulation <- factor(syn$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))

# Drug display names
drug_labels <- c(
  "isoniazid" = "INH", "rifampicin" = "RIF", "rifapentine" = "RPT",
  "pyrazinamide" = "PZA", "moxifloxacin" = "MOX", "ethambutol" = "ETB"
)
subpop_labels <- c(
  "replicating" = "Replicating\n(B_r)",
  "nonreplicating" = "Non-replicating\n(B_nr, caseum)",
  "intracellular" = "Intracellular\n(B_i, macrophage)",
  "persister" = "Persister\n(B_p)"
)

# --- Panel A: Bliss SI + Kill Rate Heatmap ---
heat_data <- data.frame(
  regimen = rep(syn$regimen, 2),
  subpopulation = rep(syn$subpopulation, 2),
  metric = rep(c("Synergy Index (SI)", "Total Kill (1/d)"), each = nrow(syn)),
  value = c(syn$synergy_index, syn$total_kill),
  label = c(sprintf("%+.2f", syn$synergy_index), sprintf("%.3f", syn$total_kill)),
  stringsAsFactors = FALSE
)
heat_data$subpopulation <- factor(heat_data$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))

p_bliss <- ggplot(syn, aes(x = regimen, y = subpopulation, fill = synergy_index)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%+.2f", synergy_index)), size = 3.8, fontface = "bold") +
  geom_text(aes(label = sprintf("\n\n(k=%.3f)", total_kill)),
            size = 2.5, color = "grey30") +
  scale_fill_gradient2(
    low = "#DC0000", mid = "white", high = "#00A087",
    midpoint = 0, limits = c(-0.6, 0.2),
    name = "Synergy Index"
  ) +
  scale_y_discrete(labels = subpop_labels) +
  labs(
    title = "A. Bliss Independence Synergy Index",
    subtitle = "SI > 0 = synergistic; values in parentheses = total kill rate (1/day)",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(legend.key.width = unit(1.2, "cm"))


# --- Panel B: Drug Contribution Decomposition ---
contrib$drug_label <- drug_labels[contrib$drug]
contrib$subpopulation <- factor(contrib$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))
contrib$drug_label <- factor(contrib$drug_label,
  levels = c("INH", "RIF", "RPT", "PZA", "MOX", "ETB"))

drug_colors <- c(
  "INH" = "#E64B35", "RIF" = "#4DBBD5", "RPT" = "#00A087",
  "PZA" = "#F39B7F", "MOX" = "#3C5488", "ETB" = "#B09C85"
)

p_contrib <- ggplot(contrib, aes(x = subpopulation, y = pct_contribution,
                                  fill = drug_label)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_manual(values = drug_colors) +
  scale_x_discrete(labels = c("replicating"="B_r", "nonreplicating"="B_nr",
                               "intracellular"="B_i", "persister"="B_p")) +
  labs(
    title = "B. Drug Contribution to Combination Kill (%)",
    subtitle = "Persisters: RPT 59% + MOX 29% of HPMZ kill; ETB contributes in B_r and B_i only (<3% in B_nr, B_p)",
    x = NULL, y = "% of total kill rate", fill = "Drug"
  ) +
  theme_tb +
  theme(strip.text = element_text(face = "bold"))


# --- Panel C: PK-PD Linkage Indices (grouped bars) ---
pkpd$drug_label <- drug_labels[pkpd$drug]
pkpd_long <- data.frame(
  regimen = rep(pkpd$regimen, 4),
  drug_label = rep(pkpd$drug_label, 4),
  index = rep(c("AUC/MIC", "Cmax/MIC", "T>MIC (%)", "T>MPC (%)"), each = nrow(pkpd)),
  value = c(
    pmin(pkpd$AUC_MIC / 100, 10),  # scale for visualization
    pmin(pkpd$Cmax_MIC / 10, 10),
    pkpd$T_above_MIC_pct / 10,
    pkpd$T_above_MPC_pct / 10
  ),
  raw = c(
    sprintf("%.0f", pkpd$AUC_MIC),
    sprintf("%.1f", pkpd$Cmax_MIC),
    sprintf("%.0f%%", pkpd$T_above_MIC_pct),
    sprintf("%.0f%%", pkpd$T_above_MPC_pct)
  ),
  stringsAsFactors = FALSE
)

# PAI heatmap for C panel instead
pai <- read.csv(file.path(RESULTS, "synergy_pai_matrix.csv"), stringsAsFactors = FALSE)
pai$drug_label <- drug_labels[pai$drug]
pai$subpopulation <- factor(pai$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))
pai$drug_label <- factor(pai$drug_label,
  levels = c("INH", "RIF", "RPT", "PZA", "MOX", "ETB"))
pai$log_PAI <- log10(pmax(pai$PAI, 0.01))

p_pai <- ggplot(pai, aes(x = drug_label, y = subpopulation, fill = log_PAI)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.1f", PAI)), size = 3, fontface = "bold") +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_gradient2(
    low = "#DC0000", mid = "#FFFFCC", high = "#006837",
    midpoint = 0.5, limits = c(-2, 2),
    name = expression(log[10]*"(PAI)")
  ) +
  scale_y_discrete(labels = c("replicating"="B_r", "nonreplicating"="B_nr",
                               "intracellular"="B_i", "persister"="B_p")) +
  labs(
    title = "C. Pharmacodynamic Activity Index (PAI = C_site / EC50)",
    subtitle = "PAI > 1: drug concentration exceeds EC50 at site",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(strip.text = element_text(face = "bold"),
        legend.key.width = unit(1.2, "cm"))


# --- Panel D: Time-Varying Combination Kill Rate ---
tkill$subpopulation <- factor(tkill$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))

# Subset to key compartments for clarity
tkill_sub <- tkill[tkill$subpopulation %in% c("intracellular", "persister"), ]
tkill_sub$label <- paste0(tkill_sub$regimen, " — ",
  ifelse(tkill_sub$subpopulation == "intracellular", "B_i", "B_p"))

p_tkill <- ggplot(tkill_sub, aes(x = time_h, y = total_kill_rate,
                                  color = regimen, linetype = subpopulation)) +
  geom_line(linewidth = 0.9) +
  geom_hline(yintercept = 0.05, linetype = "dotted", color = "grey50", linewidth = 0.4) +
  annotate("text", x = 23, y = 0.07, label = "bactericidal\nthreshold",
           size = 2.5, color = "grey50", hjust = 1) +
  scale_color_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  scale_linetype_manual(values = c("intracellular" = "solid", "persister" = "dashed"),
                        labels = c("intracellular" = "B_i (intracellular)",
                                   "persister" = "B_p (persister)")) +
  labs(
    title = "D. Time-Varying Combination Kill Rate (B_i + B_p)",
    subtitle = "HPMZ sustains higher kill throughout dosing interval",
    x = "Time after dose (hours)", y = "Total kill rate (1/day)",
    color = "Regimen", linetype = "Compartment"
  ) +
  theme_tb +
  coord_cartesian(ylim = c(0, 0.8))


# --- Panel E: Drug Dispensability (Leave-One-Out) ---
disp$drug_label <- drug_labels[disp$drug_removed]
disp$subpopulation <- factor(disp$subpopulation,
  levels = c("replicating", "nonreplicating", "intracellular", "persister"))
disp$drug_label <- factor(disp$drug_label,
  levels = c("INH", "RIF", "RPT", "PZA", "MOX", "ETB"))
disp$class_color <- ifelse(disp$dispensability_class == "critical", "#DC0000",
                    ifelse(disp$dispensability_class == "important", "#F39B7F",
                    ifelse(disp$dispensability_class == "contributing", "#4DBBD5", "#B09C85")))

p_disp <- ggplot(disp, aes(x = drug_label, y = pct_lost, fill = dispensability_class)) +
  geom_col(width = 0.7) +
  facet_grid(subpopulation ~ regimen,
             labeller = labeller(subpopulation = c(
               "replicating"="B_r", "nonreplicating"="B_nr",
               "intracellular"="B_i", "persister"="B_p"))) +
  geom_text(aes(label = sprintf("%.0f%%", pct_lost)),
            vjust = -0.3, size = 2.3) +
  scale_fill_manual(values = c(
    "critical" = "#DC0000", "important" = "#F39B7F",
    "contributing" = "#4DBBD5", "dispensable" = "#B09C85"
  )) +
  labs(
    title = "E. Drug Dispensability (% Kill Lost if Removed)",
    subtitle = "RPT critical for HPMZ persister kill; PZA critical in B_nr for both; ETB dispensable in B_nr and B_p",
    x = NULL, y = "% kill lost", fill = "Class"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.text = element_text(size = 9)) +
  coord_cartesian(ylim = c(0, 75))


# --- Panel F: Portfolio Coverage Comparison ---
port_wide <- reshape(portfolio, idvar = "regimen", timevar = "metric",
                     direction = "wide")
names(port_wide) <- gsub("value\\.", "", names(port_wide))
port_long <- data.frame(
  regimen = rep(port_wide$regimen, 4),
  metric = rep(c("Weighted Kill\nScore", "Coverage\nBreadth",
                  "Kill Balance\n(1/HHI ÷ 4)", "Effective N\n(÷ 4)"), each = nrow(port_wide)),
  value = c(
    port_wide$weighted_kill_score,
    port_wide$coverage_breadth,
    1.0 / port_wide$kill_HHI / 4,
    port_wide$effective_N_compartments / 4
  ),
  stringsAsFactors = FALSE
)

p_port <- ggplot(port_long, aes(x = metric, y = value, fill = regimen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.2f", value)),
            position = position_dodge(width = 0.7), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")) +
  labs(
    title = "F. Cross-Compartment Portfolio Coverage",
    subtitle = sprintf("HPMZ: %.0f%% higher weighted kill, more balanced distribution",
                       100 * (port_wide$weighted_kill_score[port_wide$regimen == "HPMZ"] /
                              port_wide$weighted_kill_score[port_wide$regimen == "HRZE"] - 1)),
    x = NULL, y = "Score (normalized)", fill = "Regimen"
  ) +
  theme_tb +
  coord_cartesian(ylim = c(0, 1.0))


# --- Combine all panels ---
suppressPackageStartupMessages(library(patchwork))
p_final <- (p_bliss | p_contrib) / (p_pai | p_tkill) / (p_disp | p_port)

ggsave(file.path(FIGURES, "fig3_synergy_pkpd.pdf"), p_final, width = 16, height = 18)
ggsave(file.path(FIGURES, "fig3_synergy_pkpd.png"), p_final, width = 16, height = 18, dpi = 300)
cat("Saved: results/figures/fig3_synergy_pkpd.pdf/.png\n")
