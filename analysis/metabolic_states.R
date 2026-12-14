#!/usr/bin/env Rscript
# Metabolic State-Switching & NRP Clearance Visualization
# Manuscript Figure 5: 4-panel figure for the Wayne dormancy model (script 11 outputs)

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
msci     <- read.csv(file.path(RESULTS, "metabolic_state_index.csv"), stringsAsFactors = FALSE)
esc_m    <- setNames(escape$P_escape_per_month, escape$regimen)
cont_ratio_month <- esc_m[["HRZE_continuation"]] / esc_m[["HPMZ_continuation"]]

# --- Panel A: bacteria in each metabolic state over treatment (log scale) ---
dyn_long <- reshape(dynamics,
  direction = "long",
  varying = c("N_R", "N_NRP1", "N_NRP2", "N_Rpf"),
  v.names = "N",
  timevar = "state",
  times = c("replicating", "NRP1", "NRP2", "resuscitating"),
  idvar = c("regimen", "time_days"))
dyn_long$state_label <- factor(
  state_labels[as.character(dyn_long$state)],
  levels = unname(state_labels[c("replicating", "NRP1", "NRP2", "resuscitating")]))
label_colors <- setNames(unname(state_colors), unname(state_labels))

p_dynamics <- ggplot(dyn_long, aes(x = time_days, y = pmax(N, 1), colour = state_label)) +
  geom_line(linewidth = 1) +
  geom_line(data = dynamics, aes(x = time_days, y = pmax(N_total, 1)), inherit.aes = FALSE,
            colour = "grey20", linetype = "dashed", linewidth = 0.7) +
  facet_wrap(~regimen, ncol = 2) +
  geom_vline(xintercept = 56, linetype = "dotted", colour = "grey40", linewidth = 0.5) +
  scale_y_log10(labels = scales::label_math(10^.x, format = log10),
                breaks = 10^seq(0, 8, 2)) +
  scale_colour_manual(values = label_colors, name = NULL) +
  labs(title = "Bacteria in each metabolic state",
       subtitle = "Dashed: total. Dotted line: end of intensive phase (day 56)",
       x = "Treatment day", y = "Bacteria (log scale)") +
  theme_tb +
  guides(colour = guide_legend(nrow = 2))

# --- Panel B: input efficacy fraction by drug and metabolic state (script 11) ---
eff <- read.csv(file.path(RESULTS, "metabolic_state_efficacy.csv"), stringsAsFactors = FALSE)
reg_drugs <- list(HPMZ = c("isoniazid", "rifapentine", "pyrazinamide", "moxifloxacin"),
                  HRZE = c("isoniazid", "rifampicin", "pyrazinamide", "ethambutol"))
eff_long <- do.call(rbind, lapply(names(reg_drugs), function(r)
  cbind(regimen = r, eff[eff$drug %in% reg_drugs[[r]], ])))
state_short <- c(replicating = "Replicating", NRP1 = "NRP-1", NRP2 = "NRP-2", resuscitating = "Rpf+")
eff_long$state <- factor(state_short[eff_long$state], levels = unname(state_short))
drug_short <- c(isoniazid = "INH", rifapentine = "RPT", rifampicin = "RIF",
                pyrazinamide = "PZA", moxifloxacin = "MOX", ethambutol = "ETB")
eff_long$drug <- factor(drug_short[eff_long$drug],
                        levels = rev(c("INH", "RPT", "RIF", "PZA", "MOX", "ETB")))
eff_long$efficacy <- eff_long$efficacy_fraction

p_heatmap <- ggplot(eff_long, aes(x = state, y = drug, fill = efficacy)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.0f%%", efficacy * 100)),
            size = 3.2, fontface = "bold") +
  facet_wrap(~regimen, ncol = 2, scales = "free_y") +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#FEE08B", high = "#D73027",
                       midpoint = 0.5, limits = c(0, 1),
                       name = "Fraction of\nmax kill") +
  labs(
    title = "Fraction of maximal kill retained by state (model input)",
    x = NULL, y = NULL
  ) +
  theme_tb +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 25, hjust = 1, size = 9))

# --- Panel C: Phenotypic escape probability comparison ---
esc_labels <- c(HPMZ_intensive = "HPMZ\n(intensive)", HPMZ_continuation = "HPMZ\n(continuation)",
                HRZE_intensive = "HRZE\n(intensive)", HRZE_continuation = "HRZE\n(continuation)")
escape$regimen_label <- factor(esc_labels[escape$regimen], levels = unname(esc_labels))
escape$fill_col <- sub("_.*", "", escape$regimen)

fold <- c(intensive = esc_m[["HRZE_intensive"]] / esc_m[["HPMZ_intensive"]],
          continuation = cont_ratio_month)
p_escape <- ggplot(escape, aes(x = regimen_label, y = P_escape_per_month, fill = fill_col)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.3f", P_escape_per_month)),
            vjust = -0.4, size = 3.4, fontface = "bold") +
  scale_fill_manual(values = reg_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "Phenotypic escape probability per month",
    subtitle = sprintf("HRZE/HPMZ: %.1f-fold (intensive), %.1f-fold (continuation)",
                       fold[["intensive"]], fold[["continuation"]]),
    x = NULL, y = "P(escape) per month"
  ) +
  theme_tb

# --- Panel D: Continuation phase kill rate gap ---
gap_hrze <- gap[gap$regimen == "HRZE", ]
gap_hpmz <- gap[gap$regimen == "HPMZ", ]

phase_lab <- function(reg, ph) ifelse(ph == "intensive", paste0(reg, " intensive\n(d 1-56)"),
                                      paste0(reg, " continuation\n(d 57-", ifelse(reg == "HPMZ", 119, 182), ")"))
gap_plot <- data.frame(regimen = gap$regimen, phase = phase_lab(gap$regimen, gap$phase),
                       state = gap$state, kill_rate = gap$kill_rate, stringsAsFactors = FALSE)
phase_levels <- c(phase_lab("HPMZ", "intensive"), phase_lab("HPMZ", "continuation"),
                  phase_lab("HRZE", "intensive"), phase_lab("HRZE", "continuation"))
gap_plot$state <- factor(
  state_labels[gap_plot$state],
  levels = unname(state_labels[c("replicating", "NRP1", "NRP2", "resuscitating")]))
gap_plot$phase <- factor(gap_plot$phase, levels = phase_levels)

p_gap <- ggplot(gap_plot, aes(x = phase, y = kill_rate, fill = state)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = label_colors, name = NULL) +
  labs(
    title = "Combination kill rate by state and treatment phase",
    x = NULL, y = "Kill rate (/day)"
  ) +
  theme_tb +
  theme(axis.text.x = element_text(size = 9))

suppressPackageStartupMessages(library(patchwork))
p_final <- (p_dynamics | p_heatmap) / (p_escape | p_gap) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(FIGURES, "fig5b_metabolic_states.pdf"), p_final, width = 16, height = 12)
ggsave(file.path(FIGURES, "fig5b_metabolic_states.png"), p_final, width = 16, height = 12, dpi = 300)
cat("Saved: results/figures/fig5b_metabolic_states.pdf/.png\n")
