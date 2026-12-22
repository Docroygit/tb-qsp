#!/usr/bin/env Rscript
# Figure 1B: steady-state PK profiles, HPMZ vs HRZE (script 01 and script 03 outputs)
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

# --- Steady-state plasma profiles: total (solid; window basis of Table 3) and free (faded) ---
# Script 01 simulates 14 daily doses; the last two dosing intervals (288-336 h)
# are at steady state. Free concentration = total x fu (fu from msw_analysis.csv).
N_DOSES <- 14; TAU <- 24
ss_end <- N_DOSES * TAU; ss_start <- ss_end - 2 * TAU
fu_of <- function(d) msw$fu[grepl(paste0("^", d), msw$drug)][1]
mic_of <- function(d) msw$MIC[grepl(paste0("^", d), msw$drug)][1]
mpc_of <- function(d) msw$MPC[grepl(paste0("^", d), msw$drug)][1]

ss_free <- function(drugs, labels) {
  d <- pk[pk$profile_id %in% drugs & pk$time_h >= ss_start & pk$time_h <= ss_end, ]
  d$time_ss <- d$time_h - ss_start
  d$C_free <- d$C_total_mg_L * sapply(d$drug, fu_of)
  d$Drug <- labels[d$drug]
  d
}
thresholds <- function(drugs, labels) {
  do.call(rbind, lapply(drugs, function(dr) data.frame(
    Drug = labels[[dr]], what = c("MIC", "MPC"), value = c(mic_of(dr), mpc_of(dr)),
    side = "right")))
}

pk_panel <- function(drugs, labels, cols, title, ylims) {
  d <- ss_free(drugs, labels)
  th <- thresholds(drugs, labels)
  th$lab <- paste0(th$what, " (", sub(" .*", "", th$Drug), ")")
  # labels sit in a right margin past 48 h; separate thresholds that share a value
  th$nudge <- 1
  dup <- duplicated(th$value) | duplicated(th$value, fromLast = TRUE)
  th$nudge[dup] <- ifelse(duplicated(th$value)[dup], 0.78, 1.28)
  ggplot(d, aes(x = time_ss, y = C_free, color = Drug)) +
    geom_segment(data = th, aes(x = 0, xend = 48, y = value, yend = value, color = Drug, linetype = what),
                 linewidth = 0.5, alpha = 0.8, show.legend = FALSE) +
    geom_text(data = th, aes(x = 49, y = value * nudge, label = lab, color = Drug),
              hjust = 0, size = 2.7, show.legend = FALSE) +
    geom_line(aes(y = C_total_mg_L), linewidth = 1) +
    geom_line(linewidth = 0.7, alpha = 0.4) +
    scale_linetype_manual(values = c(MIC = "dotted", MPC = "dashed")) +
    scale_y_log10(limits = ylims) +
    scale_x_continuous(breaks = seq(0, 48, 12), limits = c(0, 64)) +
    scale_color_manual(values = cols) +
    labs(title = title, x = "Time at steady state (hours)",
         y = "Plasma concentration (mg/L)\nsolid: total; faded: free", color = NULL) +
    theme_tb
}

rif_labels <- c(rifapentine = "Rifapentine (HPMZ, 1200 mg)", rifampicin = "Rifampicin (HRZE, 600 mg)")
p_rifa <- pk_panel(c("rifapentine", "rifampicin"), rif_labels,
                   setNames(c("#E64B35", "#4DBBD5"), rif_labels),
                   "Rifamycins: rifapentine vs rifampicin", c(0.001, 60))

comp_labels <- c(moxifloxacin = "Moxifloxacin (HPMZ, 400 mg)", ethambutol = "Ethambutol (HRZE, 1100 mg)")
p_comp <- pk_panel(c("moxifloxacin", "ethambutol"), comp_labels,
                   setNames(c("#E64B35", "#4DBBD5"), comp_labels),
                   "Companion drugs: moxifloxacin vs ethambutol", c(0.01, 20))

# --- Panel C: MSW stacked bar ---
msw$drug_label <- gsub(" \\(slow\\)", "\n(slow acetylator)", msw$drug)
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
  facet_wrap(~regimen, ncol = 2, scales = "free_x") +
  scale_fill_manual(values = c(
    "Above MPC" = "#00A087", "MSW (MIC-MPC)" = "#F39B7F", "Below MIC" = "#DC0000"
  )) +
  labs(
    title = "Time in pharmacodynamic zones, total concentration (Table 3)",
    x = NULL, y = "% of dosing interval", fill = NULL
  ) +
  theme_tb +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8))

# --- Combine ---
suppressPackageStartupMessages(library(patchwork))
p_final <- (p_rifa | p_comp) / p_msw +
  plot_annotation(tag_levels = list(c("B1", "B2", "B3"))) &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(FIGURES, "Figure_1B.pdf"), p_final, width = 12, height = 10)
ggsave(file.path(FIGURES, "Figure_1B.png"), p_final, width = 12, height = 10, dpi = 300)
cat("Saved: results/figures/Figure_1B.pdf/.png\n")
