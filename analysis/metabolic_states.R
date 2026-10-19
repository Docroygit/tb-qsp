#!/usr/bin/env Rscript
# Metabolic State-Switching & NRP Clearance Visualization
# Figure 5: 4-panel figure for Wayne dormancy model analysis

library(ggplot2)

cat("=== Metabolic State-Switching Figures ===\n")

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

state_colors <- c(
  "replicating" = "#2166AC", "NRP1" = "#92C5DE",
  "NRP2" = "#F4A582", "resuscitating" = "#B2182B"
)
state_labels <- c(
  "replicating" = "Replicating (R)", "NRP1" = "NRP-1",
  "NRP2" = "NRP-2 (dormant)", "resuscitating" = "Rpf+ (resuscitating)"
)
reg_colors <- c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5")

dynamics <- read.csv(file.path(RESULTS, "metabolic_state_dynamics.csv"), stringsAsFactors = FALSE)
coverage <- read.csv(file.path(RESULTS, "metabolic_state_coverage.csv"), stringsAsFactors = FALSE)
escape   <- read.csv(file.path(RESULTS, "metabolic_escape_probability.csv"), stringsAsFactors = FALSE)
gap      <- read.csv(file.path(RESULTS, "metabolic_continuation_gap.csv"), stringsAsFactors = FALSE)

# --- Panel A: Stacked area of bacterial state distribution over time ---
dyn_long <- reshape(dynamics,
  direction = "long",
  varying = c("N_R", "N_NRP1", "N_NRP2", "N_Rpf"),
  v.names = "N",
  timevar = "state",
  times = c("replicating", "NRP1", "NRP2", "resuscitating"),
  idvar = c("regimen", "time_days"))

dyn_long$state <- factor(dyn_long$state,
  levels = c("resuscitating", "NRP2", "NRP1", "replicating"))
dyn_long$N_log <- log10(pmax(dyn_long$N, 1))

dyn_long$state_label <- factor(
  state_labels[as.character(dyn_long$state)],
  levels = unname(state_labels[c("resuscitating", "NRP2", "NRP1", "replicating")]))

label_colors <- setNames(unname(state_colors), unname(state_labels))

p_dynamics <- ggplot(dyn_long, aes(x = time_days, y = N_log, fill = state_label)) +
  geom_area(alpha = 0.85, position = "stack") +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_manual(values = label_colors, name = "Metabolic State") +
  geom_vline(data = data.frame(regimen = "HRZE", x = 56),
             aes(xintercept = x), linetype = "dashed", color = "grey30", linewidth = 0.5) +
  annotate("text", x = 60, y = 6.5, label = "PZA/ETB\ndropped",
           size = 2.5, color = "grey30", hjust = 0) +
  labs(
    title = "A. Bacterial State Distribution Over Treatment",
    subtitle = "HPMZ clears all states by day 119; HRZE NRP-2 pool persists through continuation",
    x = "Treatment Day", y = expression(log[10] ~ "Bacteria")
  ) +
  theme_tb

# --- Panel B: Heatmap of drug efficacy x metabolic state ---
efficacy_data <- data.frame(
  drug = rep(c("INH", "RPT/RIF", "PZA", "MOX/ETB"), each = 4),
  state = rep(c("Replicating", "NRP-1", "NRP-2", "Rpf+"), 4),
  HPMZ = c(1.0, 0.20, 0.01, 0.80,
            1.0, 0.70, 0.15, 0.70,
            0.30, 0.80, 0.90, 0.30,
            0.80, 0.50, 0.10, 0.90),
  HRZE = c(1.0, 0.20, 0.01, 0.80,
            1.0, 0.60, 0.05, 0.70,
            0.30, 0.80, 0.90, 0.30,
            0.70, 0.15, 0.02, 0.40),
  stringsAsFactors = FALSE
)

eff_long <- reshape(efficacy_data,
  direction = "long",
  varying = c("HPMZ", "HRZE"),
  v.names = "efficacy",
  timevar = "regimen",
  times = c("HPMZ", "HRZE"),
  idvar = c("drug", "state"))

eff_long$state <- factor(eff_long$state,
  levels = c("Replicating", "NRP-1", "NRP-2", "Rpf+"))
eff_long$drug <- factor(eff_long$drug,
  levels = c("INH", "RPT/RIF", "PZA", "MOX/ETB"))

p_heatmap <- ggplot(eff_long, aes(x = state, y = drug, fill = efficacy)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.0f%%", efficacy * 100)),
            size = 3.2, fontface = "bold") +
  facet_wrap(~regimen, ncol = 2) +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#FEE08B", high = "#D73027",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "Fraction of\nmax kill") +
  labs(
    title = "B. Drug Efficacy by Metabolic State",
    subtitle = "MOX: 90% efficacy at resuscitation (vs ETB 40%); RPT: 15% at NRP-2 (vs RIF 5%)",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 25, hjust = 1, size = 9))

# --- Panel C: Phenotypic escape probability comparison ---
escape$regimen_label <- c("HPMZ\n(all intensive)", "HRZE\n(intensive)", "HRZE\n(continuation)")
escape$regimen_label <- factor(escape$regimen_label,
  levels = c("HPMZ\n(all intensive)", "HRZE\n(intensive)", "HRZE\n(continuation)"))
escape$fill_col <- c("HPMZ", "HRZE", "HRZE")

p_escape <- ggplot(escape, aes(x = regimen_label, y = P_escape_per_cycle, fill = fill_col)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1e", P_escape_per_cycle)),
            vjust = -0.3, size = 3, fontface = "bold") +
  scale_fill_manual(values = reg_colors, guide = "none") +
  scale_y_log10() +
  labs(
    title = "C. Phenotypic Escape Probability",
    subtitle = "Probability of surviving full R→NRP-1→NRP-2→Rpf+→R cycle",
    x = NULL, y = "P(escape per cycle, log scale)"
  ) +
  theme_tb

# --- Panel D: Continuation phase kill rate gap ---
gap_hrze <- gap[gap$regimen == "HRZE", ]
gap_hpmz <- gap[gap$regimen == "HPMZ", ]

gap_plot <- rbind(
  data.frame(regimen = "HPMZ", phase = "Intensive\n(all 119d)",
             state = gap_hpmz$state, kill_rate = gap_hpmz$kill_rate,
             stringsAsFactors = FALSE),
  data.frame(regimen = "HRZE", phase = rep(c("Intensive\n(d 1-56)", "Continuation\n(d 57-182)"), each = 4),
             state = rep(gap_hrze$state[1:4], 2),
             kill_rate = gap_hrze$kill_rate,
             stringsAsFactors = FALSE)
)
gap_plot$state <- factor(
  state_labels[gap_plot$state],
  levels = unname(state_labels[c("replicating", "NRP1", "NRP2", "resuscitating")]))
gap_plot$phase <- factor(gap_plot$phase,
  levels = c("Intensive\n(all 119d)", "Intensive\n(d 1-56)", "Continuation\n(d 57-182)"))

p_gap <- ggplot(gap_plot, aes(x = phase, y = kill_rate, fill = state)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = label_colors, name = "Metabolic State") +
  labs(
    title = "D. Kill Rate by Treatment Phase",
    subtitle = "HRZE continuation: NRP-1 kill drops 65%, NRP-2 drops 89%",
    x = NULL, y = "Kill rate (/day)"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(size = 9))

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_dynamics | p_heatmap) / (p_escape | p_gap) +
  plot_annotation(
    title = "Figure 5. Metabolic State-Switching & Phenotypic Tolerance Escape",
    subtitle = paste0("Wayne dormancy model: HPMZ MSCI=0.75 vs HRZE 0.54; ",
                      "HPMZ escape probability 1183× lower; ",
                      "HRZE continuation creates NRP-2 sanctuary"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

ggsave(file.path(FIGURES, "fig5b_metabolic_states.pdf"), p_final, width = 16, height = 12)
ggsave(file.path(FIGURES, "fig5b_metabolic_states.png"), p_final, width = 16, height = 12, dpi = 300)
cat("Saved: results/figures/fig5b_metabolic_states.pdf/.png\n")
