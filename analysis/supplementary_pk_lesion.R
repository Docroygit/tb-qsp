#!/usr/bin/env Rscript
# Supplementary Figures S1 (steady-state free plasma PK, all six drugs) and
# S2 (steady-state free lesion concentrations relative to MIC, four model compartments).
# Inputs: results/simulations/pk_profiles.csv (script 01), lesion_pk_profiles.csv (script 06),
#         msw_analysis.csv (script 03: fu, MIC, MPC).

suppressPackageStartupMessages({
  library(ggplot2)
})

# --- Path setup ---
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
ROOT <- if (length(script_path) > 0) normalizePath(file.path(dirname(script_path), "..")) else normalizePath("..")
if (!file.exists(file.path(ROOT, "results"))) ROOT <- getwd()
RESULTS <- file.path(ROOT, "results", "simulations")
FIGURES <- file.path(ROOT, "results", "figures")
dir.create(FIGURES, showWarnings = FALSE, recursive = TRUE)

theme_tb <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 13),
        strip.text = element_text(face = "bold", size = 10))

pk  <- read.csv(file.path(RESULTS, "pk_profiles.csv"), stringsAsFactors = FALSE)
les <- read.csv(file.path(RESULTS, "lesion_pk_profiles.csv"), stringsAsFactors = FALSE)
msw <- read.csv(file.path(RESULTS, "msw_analysis.csv"), stringsAsFactors = FALSE)

# Steady state: last dosing interval of the 14 daily doses simulated by script 01
N_DOSES <- 14; TAU <- 24
SS_START <- (N_DOSES - 1) * TAU; SS_END <- N_DOSES * TAU

drug_info <- data.frame(
  drug = c("isoniazid", "rifapentine", "rifampicin", "moxifloxacin", "pyrazinamide", "ethambutol"),
  label = c("Isoniazid 300 mg (both)", "Rifapentine 1200 mg (HPMZ)", "Rifampicin 600 mg (HRZE)",
            "Moxifloxacin 400 mg (HPMZ)", "Pyrazinamide 1500 mg (both)", "Ethambutol 1100 mg (HRZE)"),
  stringsAsFactors = FALSE)
pick <- function(d, col) msw[[col]][grepl(paste0("^", d), msw$drug)][1]
drug_info$fu  <- sapply(drug_info$drug, pick, col = "fu")
drug_info$MIC <- sapply(drug_info$drug, pick, col = "MIC")
drug_info$MPC <- sapply(drug_info$drug, pick, col = "MPC")
drug_info$label <- factor(drug_info$label, levels = drug_info$label)

# ============================================================
# Figure S1 — steady-state free plasma concentration, all six drugs
# ============================================================
ss <- pk[pk$time_h >= SS_START & pk$time_h <= SS_END, ]
ss$t <- ss$time_h - SS_START
ss <- merge(ss, drug_info, by = "drug")
ss$C_free <- ss$C_total_mg_L * ss$fu
ss$profile <- ifelse(ss$profile_id == "isoniazid_fast", "Fast acetylator",
               ifelse(ss$profile_id == "isoniazid_slow", "Slow acetylator", "Typical patient"))
ss$label <- factor(ss$label, levels = levels(drug_info$label))

thr <- rbind(data.frame(label = drug_info$label, what = "MIC", value = drug_info$MIC),
             data.frame(label = drug_info$label, what = "MPC", value = drug_info$MPC))

fig_s1 <- ggplot(ss, aes(x = t, y = C_free)) +
  geom_rect(data = drug_info, aes(xmin = 0, xmax = 24, ymin = MIC, ymax = MPC),
            inherit.aes = FALSE, fill = "#F39B7F", alpha = 0.25) +
  geom_hline(data = thr, aes(yintercept = value, linetype = what), colour = "grey35", linewidth = 0.4) +
  geom_line(aes(colour = profile), linewidth = 0.9) +
  facet_wrap(~label, ncol = 3, scales = "free_y") +
  scale_y_log10() +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  scale_colour_manual(values = c("Typical patient" = "#3C5488", "Slow acetylator" = "#E64B35",
                                 "Fast acetylator" = "#4DBBD5"), name = NULL) +
  scale_linetype_manual(values = c(MIC = "dotted", MPC = "dashed"), name = NULL) +
  labs(x = "Time after dose at steady state (hours)", y = "Free plasma concentration (mg/L, log scale)",
       title = "Steady-state free plasma pharmacokinetics",
       caption = "Shaded band: mutant selection window (MIC to MPC).") +
  theme_tb

ggsave(file.path(FIGURES, "fig_s1_pk_profiles.pdf"), fig_s1, width = 11, height = 7.5)
ggsave(file.path(FIGURES, "fig_s1_pk_profiles.png"), fig_s1, width = 11, height = 7.5, dpi = 300)
cat("Saved Fig S1\n")

# ============================================================
# Figure S2 — free lesion concentration / MIC, four model compartments
# ============================================================
# lesion_pk_profiles.csv already holds the steady-state interval (time 0-24 h; script 06)
lss <- les[les$profile_id != "isoniazid_fast", ]
summ <- do.call(rbind, lapply(split(lss, list(lss$drug, lss$compartment), drop = TRUE), function(d) {
  d <- d[order(d$time_h), ]
  d <- d[!duplicated(d$time_h), ]
  # time-average over the dosing interval (trapezoid rule)
  avg <- sum(diff(d$time_h) * (head(d$C_lesion_free, -1) + tail(d$C_lesion_free, -1)) / 2) /
         (max(d$time_h) - min(d$time_h))
  data.frame(drug = d$drug[1], compartment = d$compartment[1],
             Kp = d$Kp[1], fu = d$fu[1],
             C_min = min(d$C_lesion_free), C_avg = avg, C_max = max(d$C_lesion_free))
}))
summ <- merge(summ, drug_info[, c("drug", "label", "MIC", "MPC")], by = "drug")
summ$ratio_avg <- summ$C_avg / summ$MIC
summ$ratio_min <- summ$C_min / summ$MIC
summ$ratio_max <- summ$C_max / summ$MIC
summ$mpc_ratio <- summ$MPC / summ$MIC
summ$frac_above_MPC_note <- ifelse(summ$C_max > summ$MPC, "peak above MPC", "peak below MPC")
comp_lab <- c(cellular_granuloma = "Cellular\ngranuloma", cavity_wall = "Cavity\nwall",
              caseum = "Caseum", macrophage = "Macrophage\ninterior")
summ$comp <- factor(comp_lab[summ$compartment], levels = comp_lab)
summ$label <- factor(summ$label, levels = levels(drug_info$label))
write.csv(summ[order(summ$drug, summ$compartment), ],
          file.path(RESULTS, "lesion_free_drug_summary.csv"), row.names = FALSE)

mpc_lines <- unique(summ[, c("label", "mpc_ratio")])

fig_s2 <- ggplot(summ, aes(x = comp, y = ratio_avg)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey35") +
  geom_hline(data = mpc_lines, aes(yintercept = mpc_ratio), linetype = "dashed", colour = "grey35") +
  geom_pointrange(aes(ymin = ratio_min, ymax = ratio_max), colour = "#3C5488", size = 0.6, linewidth = 0.9) +
  facet_wrap(~label, ncol = 3) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  labs(x = NULL, y = "Free lesion concentration / MIC (log scale)",
       title = "Steady-state free-drug exposure in the model's lesion compartments",
       caption = paste("Points: interval-average; lines: trough to peak. Dotted line: MIC; dashed line: MPC.",
                       "Isoniazid: slow acetylator.", sep = "\n")) +
  theme_tb

ggsave(file.path(FIGURES, "fig_s2_lesion_penetration.pdf"), fig_s2, width = 11, height = 7.5)
ggsave(file.path(FIGURES, "fig_s2_lesion_penetration.png"), fig_s2, width = 11, height = 7.5, dpi = 300)
cat("Saved Fig S2\n")

# Values quoted in the legends
key <- summ[order(summ$drug, summ$compartment),
            c("drug", "compartment", "Kp", "fu", "ratio_min", "ratio_avg", "ratio_max", "mpc_ratio")]
print(format(key, digits = 3), row.names = FALSE)
cat("supplementary_pk_lesion.R complete\n")
