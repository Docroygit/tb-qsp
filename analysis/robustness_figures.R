#!/usr/bin/env Rscript
# Supplementary figures for the sensitivity and robustness analyses
#   Fig S7  Global sensitivity analysis of the full ODE model   (script 21)
#   Fig S8  Parametric uncertainty of the relapse predictions    (script 15)
#   Fig S9  Relapse-model sensitivity: Hill OAT, Sobol, Morris   (script 09)
#   Fig S10 Robustness checks: P_non-micro, RPT kmax, k_immune   (script 18)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# --- Path setup (no hard-coded paths) ---
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
ROOT <- if (length(script_path) > 0) normalizePath(file.path(dirname(script_path), "..")) else normalizePath("..")
if (!file.exists(file.path(ROOT, "results"))) ROOT <- getwd()
RESULTS <- file.path(ROOT, "results", "simulations")
PARAMS  <- file.path(ROOT, "data", "parameters")
FIGURES <- file.path(ROOT, "results", "figures")
dir.create(FIGURES, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.csv(file.path(RESULTS, f), check.names = FALSE, stringsAsFactors = FALSE)

# --- Theme & colours (match the other figure scripts) ---
theme_tb <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 10.5),
        strip.text = element_text(face = "bold", size = 9),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 8.5),
        plot.tag = element_text(face = "bold", size = 12))
reg_colors <- c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5",
                "HPZ" = "#00A087", "REMoxTB" = "#F39B7F")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
  cat("Saved", name, "\n")
}

drug_abbr <- c(isoniazid = "INH", rifampicin = "RIF", rifapentine = "RPT",
               pyrazinamide = "PZA", moxifloxacin = "MOX", ethambutol = "ETB")
subpop_lab <- c(replicating = "replicating", nonreplicating = "non-replicating",
                intracellular = "intracellular", persister = "persister")
core_lab <- c(g_r = "Growth rate g_r", K = "Carrying capacity K",
              mu_rn = "Transition r→nr", mu_nr = "Transition nr→r",
              phi_i = "Uptake r→i", phi_e = "Escape i→r",
              sigma_rp = "Transition r→p", sigma_pr = "Transition p→r",
              sigma_np = "Transition nr→p", sigma_pn = "Transition p→nr",
              f_imm_nr = "Immune access, nr", f_imm_i = "Immune access, i",
              f_imm_p = "Immune access, p", k_immune_max = "Max immune kill",
              alpha = "Immune activation α", T_cell_half_max = "T-cell half-max",
              M_activated_baseline = "Activated macrophages", B_r0 = "Initial B_r",
              B_nr0 = "Initial B_nr", B_i0 = "Initial B_i", B_p0 = "Initial B_p",
              B_DETECT = "Detection threshold")
pretty_param <- function(p) {
  out <- p
  for (k in seq_along(p)) {
    x <- p[k]
    if (x %in% names(core_lab)) { out[k] <- core_lab[[x]]; next }
    m <- regmatches(x, regexec("^(kmax|EC50|hill)_([a-z]+)_([a-z]+)$", x))[[1]]
    if (length(m) == 4) {
      what <- c(kmax = "kmax", EC50 = "EC50", hill = "Hill")[[m[2]]]
      out[k] <- paste0(drug_abbr[[m[3]]], " ", what, ", ", subpop_lab[[m[4]]])
    }
  }
  out
}
param_class <- function(p) {
  ifelse(grepl("_persister$", p), "Persister kill",
  ifelse(grepl("_nonreplicating$", p), "Non-replicating (caseum) kill",
  ifelse(grepl("_intracellular$", p), "Intracellular kill",
  ifelse(grepl("_replicating$", p), "Replicating kill", "Bacterial / immune / burden"))))
}
class_cols <- c("Persister kill" = "#8E44AD", "Non-replicating (caseum) kill" = "#B07D2B",
                "Intracellular kill" = "#2E86C1", "Replicating kill" = "#7F8C8D",
                "Bacterial / immune / burden" = "#BDC3C7")

# =============================================================================
# Fig S7 - Global sensitivity analysis of the full ODE model (script 21)
# =============================================================================
smp <- rd("ode_global_sensitivity_samples_combined.csv")
summ <- rd("ode_global_sensitivity_summary_combined.csv")
prcc <- rd("ode_global_sensitivity_prcc_combined.csv")
ok <- smp$HRZE_ok == "true" & smp$HPMZ_ok == "true" & smp$HPZ_ok == "true"
smp <- smp[ok, ]
fl <- 1e-12
r_hrze <- log10(pmax(smp$HPMZ_B_eot, fl) / pmax(smp$HRZE_B_eot, fl))
r_hpz  <- log10(pmax(smp$HPMZ_B_eot, fl) / pmax(smp$HPZ_B_eot, fl))
pct_hrze <- 100 * mean(smp$HPMZ_lower_eot == "true")
pct_hpz  <- 100 * mean(smp$HPMZ_lower_eot_HPZ == "true")
dist <- rbind(data.frame(cmp = sprintf("HPMZ vs HRZE (HPMZ lower in %.1f%%)", pct_hrze), r = r_hrze),
              data.frame(cmp = sprintf("HPMZ vs HPZ (HPMZ lower in %.1f%%)", pct_hpz), r = r_hpz))
dist$cmp <- factor(dist$cmp, levels = unique(dist$cmp))
lim <- quantile(dist$r, c(0.002, 0.998))
s7a <- ggplot(dist, aes(r, fill = cmp)) +
  geom_histogram(bins = 70, colour = NA, alpha = 0.85) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~cmp, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("#E64B35", "#00A087"), guide = "none") +
  coord_cartesian(xlim = lim) +
  labs(x = expression(log[10]~"(HPMZ / comparator end-of-treatment burden)"),
       y = "Parameter sets", title = "Regimen comparison across 10,000 parameter sets") +
  annotate("text", x = lim[1], y = Inf, label = "← HPMZ lower", hjust = 0, vjust = 1.6, size = 3) +
  theme_tb

pr <- data.frame(parameter = prcc$parameter, prcc = prcc$log10_eot_ratio_HPMZ_vs_HRZE)
pr <- pr[order(-abs(pr$prcc)), ][1:15, ]
pr$label <- pretty_param(pr$parameter)
pr$class <- factor(param_class(pr$parameter), levels = names(class_cols))
pr$label <- factor(pr$label, levels = rev(pr$label))
s7b <- ggplot(pr, aes(prcc, label, fill = class)) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = class_cols, name = NULL, drop = TRUE) +
  labs(x = "PRCC with log10 end-of-treatment burden ratio (HPMZ/HRZE)", y = NULL,
       title = "Top 15 drivers of the HPMZ advantage",
       subtitle = "Negative PRCC = larger HPMZ advantage") +
  theme_tb + theme(legend.position = "bottom") + guides(fill = guide_legend(ncol = 2))

hm <- prcc[grepl("^kmax_", prcc$parameter), c("parameter", "log10_eot_ratio_HPMZ_vs_HRZE")]
names(hm)[2] <- "prcc"
m <- do.call(rbind, regmatches(hm$parameter, regexec("^kmax_([a-z]+)_([a-z]+)$", hm$parameter)))
hm$drug <- factor(drug_abbr[m[, 2]], levels = c("RPT", "MOX", "PZA", "INH", "RIF", "ETB"))
hm$sub <- factor(subpop_lab[m[, 3]], levels = c("replicating", "intracellular", "non-replicating", "persister"))
s7c <- ggplot(hm, aes(sub, drug, fill = prcc)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", prcc)), size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1),
                       name = "PRCC") +
  labs(x = "Bacterial subpopulation", y = NULL,
       title = "kmax PRCC by drug and subpopulation",
       subtitle = "Negative PRCC = larger HPMZ advantage") +
  theme_tb + theme(panel.grid = element_blank(), legend.position = "right",
                   axis.text.x = element_text(angle = 20, hjust = 1))

keep <- c("Gate 2 pass (HRZE EBA)" = "Gate 2 passed (HRZE early kill)",
          "Gate 3 pass (HRZE conversion 6-10 wk, no relapse)" = "Gate 3 passed (HRZE conversion)",
          "Gate 4 pass (HPMZ conversion <= 8 wk, no relapse)" = "Gate 4 passed (HPMZ prediction)",
          "HPMZ converts earlier than HRZE" = "HPMZ converts earlier than HRZE",
          "HPMZ lower end-of-treatment burden than HRZE" = "HPMZ lower burden than HRZE",
          "HPMZ lower end-of-treatment burden than HPZ" = "HPMZ lower burden than HPZ",
          "HPMZ no relapse at 12 months" = "HPMZ no relapse at 12 months",
          "HRZE no relapse at 12 months" = "HRZE no relapse at 12 months")
sm <- summ[summ$metric %in% names(keep), ]
sm$lab <- factor(keep[sm$metric], levels = rev(unname(keep)))
sm$grp <- ifelse(grepl("^Gate [23]|^HRZE", sm$lab), "HRZE checks", "HPMZ outcomes")
s7d <- ggplot(sm, aes(all_samples_pct, lab, fill = grp)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", all_samples_pct)), hjust = -0.1, size = 2.9) +
  scale_fill_manual(values = c("HPMZ outcomes" = "#E64B35", "HRZE checks" = "#4DBBD5"), name = NULL) +
  scale_x_continuous(limits = c(0, 115), breaks = seq(0, 100, 25)) +
  labs(x = "% of 10,000 parameter sets", y = NULL, title = "Outcome frequencies") +
  theme_tb

fig_s7 <- (s7a | s7d) / (s7b | s7c) + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "A")
save_fig(fig_s7, "fig_s7_global_sensitivity", 11, 9.5)

# =============================================================================
# Fig S8 - Parametric uncertainty of the relapse predictions (script 15)
# =============================================================================
pi <- rd("parametric_uncertainty_intervals.csv")
p1 <- pi[pi$regimen %in% c("HPMZ", "HPZ") & pi$metric %in% c("P_micro", "P_total"), ]
p1$metric <- factor(ifelse(p1$metric == "P_micro", "Microbiological relapse", "Unfavourable outcome"),
                    levels = c("Microbiological relapse", "Unfavourable outcome"))
p1$regimen <- factor(p1$regimen, levels = c("HPMZ", "HPZ"))
for (v in c("point", "pi_lo", "pi_hi", "clinical")) p1[[v]] <- 100 * p1[[v]]
s8a <- ggplot(p1, aes(y = regimen, colour = regimen)) +
  geom_errorbarh(aes(xmin = pi_lo, xmax = pi_hi), height = 0.25, linewidth = 0.8) +
  geom_point(aes(x = point), size = 2.6) +
  geom_point(aes(x = clinical, shape = "Study 31"), colour = "black", fill = "gold", size = 3) +
  facet_wrap(~metric, ncol = 1) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30, 100), labels = c("0.1", "0.3", "1", "3", "10", "30", "100")) +
  scale_colour_manual(values = reg_colors, guide = "none") +
  scale_shape_manual(values = c("Study 31" = 23), name = NULL) +
  labs(x = "% of patients (log scale)", y = NULL,
       title = "Median and 95% PI vs Study 31") +
  theme_tb

p2 <- pi[pi$metric == "relapse_ratio_vs_HRZE", ]
p2$arm <- factor(ifelse(p2$regimen == "REMoxTB", "Isoniazid arm", "Ethambutol arm"),
                 levels = c("Isoniazid arm", "Ethambutol arm"))
s8b <- ggplot(p2, aes(y = arm)) +
  geom_vline(xintercept = 1, colour = "grey60", linetype = "dotted") +
  geom_errorbarh(aes(xmin = pi_lo, xmax = pi_hi), height = 0.25, linewidth = 0.8, colour = "#F39B7F") +
  geom_point(aes(x = point), size = 2.6, colour = "#F39B7F") +
  geom_point(aes(x = clinical, shape = "REMoxTB trial"), colour = "black", fill = "gold", size = 3) +
  scale_x_log10() +
  scale_shape_manual(values = c("REMoxTB trial" = 23), name = NULL) +
  labs(x = "Relapse ratio vs trial's own HRZE control (log scale)", y = NULL,
       title = "REMoxTB relapse ratios (external)") +
  theme_tb

pp <- rd("parametric_prcc.csv")
pp$maxabs <- pmax(abs(pp$prcc_HPMZ), abs(pp$prcc_HPZ), abs(pp$prcc_REMoxTB))
pp <- pp[order(-pp$maxabs), ][1:12, ]
lab8 <- function(x) {
  x <- sub("^k_immune_dorm$", "k_immune,dorm (dormant immune clearance)", x)
  x <- sub("^f_drug_dorm$", "f_drug,dorm (drug share of dormant clearance)", x)
  x <- sub("^log10_F_DORMANT$|^F_DORMANT.*", "Initial dormant fraction", x)
  x <- sub("^gamma_([a-z]+)_persist$", "\\1 Hill, persister", x)
  for (d in names(drug_abbr)) x <- sub(paste0("^", d, " Hill"), paste(drug_abbr[[d]], "Hill"), x)
  ifelse(grepl("^(kmax|EC50|hill)_", x), pretty_param(x), x)
}
pp$label <- factor(lab8(pp$parameter), levels = rev(lab8(pp$parameter)))
pl <- rbind(data.frame(label = pp$label, regimen = "HPMZ", prcc = pp$prcc_HPMZ),
            data.frame(label = pp$label, regimen = "HPZ", prcc = pp$prcc_HPZ),
            data.frame(label = pp$label, regimen = "REMoxTB", prcc = pp$prcc_REMoxTB))
pl$regimen <- factor(pl$regimen, levels = c("HPMZ", "HPZ", "REMoxTB"))
s8c <- ggplot(pl, aes(prcc, label, colour = regimen)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_point(size = 2.3, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = reg_colors, name = NULL) +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(x = "PRCC with microbiological relapse", y = NULL,
       title = "Top 12 drivers of predicted relapse") +
  theme_tb

orr <- rd("parametric_ordering_robustness.csv")
orr$lab <- c("HPMZ relapse > HRZE", "HPZ relapse > HPMZ",
             "Full order HRZE < HPMZ < HPZ", "HPMZ non-inferior to HRZE (6.6-pp margin)")
orr$lab <- factor(orr$lab, levels = rev(orr$lab))
s8d <- ggplot(orr, aes(100 * fraction_correct, lab)) +
  geom_col(width = 0.65, fill = "#E64B35") +
  geom_text(aes(label = sprintf("%.1f%%", 100 * fraction_correct)), hjust = -0.1, size = 3) +
  scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 25)) +
  labs(x = "% of 500 samples matching the clinical result", y = NULL,
       title = "Regimen ordering robustness") +
  theme_tb

fig_s8 <- (s8a | s8b) / (s8c | s8d) + plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "A")
save_fig(fig_s8, "fig_s8_parametric_uncertainty", 11, 8.5)

# =============================================================================
# Fig S9 - Relapse-model sensitivity (script 09)
# =============================================================================
hill <- rd("hill_sensitivity_persister_oat.csv")
hl <- do.call(rbind, lapply(c("HRZE", "HPMZ", "HPZ", "REMoxTB"), function(r)
  data.frame(drug = hill$drug, gamma = hill$gamma, regimen = r, p = 100 * hill[[paste0("Pmicro_", r)]])))
hl$drug <- factor(drug_abbr[hl$drug], levels = c("INH", "RIF", "RPT", "PZA", "MOX", "ETB"))
hl$regimen <- factor(hl$regimen, levels = names(reg_colors))
s9a <- ggplot(hl, aes(gamma, p, colour = regimen)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~drug, nrow = 1) +
  scale_colour_manual(values = reg_colors, name = NULL) +
  labs(x = "Persister Hill coefficient (γ)", y = "Microbiological relapse (%)",
       title = "One-at-a-time variation of each persister Hill coefficient") +
  theme_tb

lab9 <- function(x) {
  x <- sub("^γ_([A-Z]+)_persist$", "γ \\1, persister", x)
  x <- sub("^k_immune_dorm$", "k_immune,dorm", x)
  x <- sub("^f_drug_dorm$", "f_drug,dorm", x)
  sub("^log10_F_DORMANT$", "Initial dormant fraction", x)
}
sob <- rd("sobol_first_order.csv")
sl <- do.call(rbind, lapply(c("HRZE", "HPMZ", "HPZ", "REMoxTB"), function(r) rbind(
  data.frame(parameter = sob$parameter, regimen = r, index = "First-order S1",
             v = sob[[paste0("S1_", r)]], lo = sob[[paste0("S1_lo_", r)]], hi = sob[[paste0("S1_hi_", r)]]),
  data.frame(parameter = sob$parameter, regimen = r, index = "Total-effect ST",
             v = sob[[paste0("ST_", r)]], lo = sob[[paste0("ST_lo_", r)]], hi = sob[[paste0("ST_hi_", r)]]))))
sl$label <- factor(lab9(sl$parameter), levels = rev(lab9(sob$parameter)))
sl$regimen <- factor(sl$regimen, levels = names(reg_colors))
sl$v <- pmax(sl$v, 0); sl$lo <- pmax(sl$lo, 0); sl$hi <- pmax(sl$hi, 0)
s9b <- ggplot(sl, aes(v, label, colour = index)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.3, position = position_dodge(width = 0.5)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.5)) +
  facet_wrap(~regimen, nrow = 1) +
  scale_colour_manual(values = c("First-order S1" = "#7F8C8D", "Total-effect ST" = "#2C3E50"), name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Sobol index (95% bootstrap CI)", y = NULL,
       title = "Sobol variance decomposition of microbiological relapse") +
  theme_tb

mor <- rd("morris_sensitivity.csv")
ml <- do.call(rbind, lapply(c("HRZE", "HPMZ", "HPZ", "REMoxTB"), function(r)
  data.frame(parameter = mor$parameter, regimen = r,
             mu = mor[[paste0(r, "_mean_abs_ee")]], sd = mor[[paste0(r, "_std_ee")]])))
ml <- ml[ml$mu > 0 & ml$sd > 0, ]
ml$label <- lab9(ml$parameter)
ml$regimen <- factor(ml$regimen, levels = names(reg_colors))
s9c <- ggplot(ml, aes(mu, sd, colour = regimen)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey60") +
  geom_point(size = 2.2) +
  geom_text(data = ml[ml$mu > 0.02, ], aes(label = label), size = 2.5, vjust = -0.8,
            show.legend = FALSE, check_overlap = TRUE) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = reg_colors, name = NULL) +
  labs(x = "Morris μ* (mean absolute elementary effect, log)", y = "Morris σ (log)",
       title = "Morris screening (parameters with zero effect omitted)") +
  theme_tb

fig_s9 <- s9a / s9b / s9c + plot_layout(heights = c(0.8, 1.1, 1)) +
  plot_annotation(tag_levels = "A")
save_fig(fig_s9, "fig_s9_relapse_sensitivity", 11, 11)

# =============================================================================
# Fig S10 - Robustness checks (script 18)
# =============================================================================
pnm <- rd("pnm_sensitivity.csv")
pw <- unique(pnm[, c("scenario", "HPMZ_advantage_pp")])
pw$diff <- -pw$HPMZ_advantage_pp           # HPMZ minus HRZE unfavourable outcome (pp)
slab <- c(nominal = "Nominal", "HPMZ_+3pp" = "HPMZ +3", "HPMZ_-3pp" = "HPMZ −3",
          "HRZE_+3pp" = "HRZE +3", "HRZE_-3pp" = "HRZE −3", "all_+3pp" = "All +3",
          "all_-3pp" = "All −3", "HPMZ+3_HRZE-3" = "HPMZ +3, HRZE −3",
          "HPMZ-3_HRZE+3" = "HPMZ −3, HRZE +3")
pw$lab <- factor(slab[pw$scenario], levels = rev(unname(slab)))
pw$status <- ifelse(pw$diff < 6.6, "Within margin", "Outside margin")
n_in <- sum(pw$diff < 6.6)
s10a <- ggplot(pw, aes(diff, lab, fill = status)) +
  geom_col(width = 0.65) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_vline(xintercept = 6.6, linetype = "dashed", colour = "black") +
  annotate("text", x = 6.6, y = 8.5, label = "6.6-pp\nmargin", hjust = 1.08, size = 2.9) +
  scale_fill_manual(values = c("Within margin" = "#E64B35", "Outside margin" = "grey55"), name = NULL) +
  labs(x = "HPMZ − HRZE unfavourable outcome (percentage points)",
       y = "Non-microbiological rate change (pp)",
       title = sprintf("Non-microbiological rate ±3 pp: within margin in %d of %d", n_in, nrow(pw))) +
  theme_tb

kt <- rd("rpt_kmax_threshold.csv")
kl <- rbind(data.frame(x = kt$rpt_kmax_persist, regimen = "HPMZ", p = 100 * kt$P_micro_hpmz),
            data.frame(x = kt$rpt_kmax_persist, regimen = "HPZ", p = 100 * kt$P_micro_hpz),
            data.frame(x = kt$rpt_kmax_persist, regimen = "HRZE", p = 100 * kt$P_micro_hrze))
kl$regimen <- factor(kl$regimen, levels = c("HPMZ", "HRZE", "HPZ"))
kr <- read.csv(file.path(PARAMS, "kill_rate_params.csv"), stringsAsFactors = FALSE)
k_nom <- kr$kmax_per_day[kr$drug == "rifapentine" & kr$subpopulation == "persister"]
thr <- min(kt$rpt_kmax_persist[kt$hpmz_better_than_hpz == "true"])
s10b <- ggplot(kl, aes(x, p, colour = regimen)) +
  annotate("rect", xmin = thr, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#E64B35", alpha = 0.06) +
  geom_line(linewidth = 0.9) + geom_point(size = 1.6) +
  geom_vline(xintercept = k_nom, linetype = "dashed") +
  annotate("text", x = k_nom, y = Inf, label = sprintf("nominal %.2f", k_nom), vjust = 1.5, hjust = -0.08, size = 2.9) +
  scale_colour_manual(values = reg_colors, name = NULL) +
  labs(x = expression("Rifapentine persister"~k[max]~"(day"^-1*")"),
       y = "Microbiological relapse (%)",
       title = sprintf("Rifapentine persister kill: HPMZ beats HPZ from %.2f", thr)) +
  theme_tb

im <- rd("immune_sensitivity.csv")
im$regimen <- factor(im$regimen, levels = names(reg_colors))
dc <- rd("dormant_clearance_params.csv")
k_imm <- dc$value[dc$parameter == "k_immune_dorm"]
ord_from <- min(im$k_immune_dorm[im$ordering_preserved == "true"])
s10c <- ggplot(im, aes(k_immune_dorm, 100 * P_micro, colour = regimen)) +
  annotate("rect", xmin = ord_from, xmax = Inf, ymin = 0, ymax = Inf, fill = "grey50", alpha = 0.07) +
  geom_line(linewidth = 0.9) + geom_point(size = 1.6) +
  geom_vline(xintercept = k_imm, linetype = "dashed") +
  annotate("text", x = k_imm, y = Inf, label = sprintf("calibrated %.3f", k_imm), vjust = 1.5, hjust = -0.08, size = 2.9) +
  scale_y_log10() +
  scale_colour_manual(values = reg_colors, name = NULL) +
  labs(x = expression("Dormant immune clearance"~k[immune*","*dorm]~"(day"^-1*")"),
       y = "Microbiological relapse (%, log)",
       title = sprintf("Immune clearance: clinical order kept from %.2f (shaded)", ord_from)) +
  theme_tb

fig_s10 <- s10a / (s10b | s10c) + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A")
save_fig(fig_s10, "fig_s10_robustness", 11, 8.5)
