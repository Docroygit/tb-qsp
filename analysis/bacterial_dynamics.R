#!/usr/bin/env Rscript
# Bacterial dynamics figures: Fig 2, S3, S4, S5

library(ggplot2)
library(patchwork)

# --- Path setup ---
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

# --- Theme & colours ---
theme_tb <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 11),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

reg_colors <- c("HPMZ" = "#E64B35", "HRZE" = "#4DBBD5",
                "HPZ" = "#00A087", "REMoxTB" = "#F39B7F")

subpop_colors <- c("B_r" = "#E64B35", "B_nr" = "#4DBBD5",
                    "B_i" = "#00A087", "B_p" = "#F39B7F",
                    "B_total" = "#3C5488")

subpop_labels <- c("B_r" = "Replicating",
                    "B_nr" = "Non-replicating",
                    "B_i" = "Intracellular",
                    "B_p" = "Persister",
                    "B_total" = "Total")

# --- Load data ---
load_traj <- function(regimen) {
  fname <- switch(regimen,
    "REMoxTB" = "remox",
    tolower(regimen)
  )
  f <- file.path(RESULTS, paste0("bacterial_trajectory_", fname, ".csv"))
  d <- read.csv(f)
  d$regimen <- regimen
  d$time_weeks <- d$time_days / 7
  d$time_months <- d$time_days / 30.44
  d
}

hrze   <- load_traj("HRZE")
hpmz   <- load_traj("HPMZ")
hpz    <- load_traj("HPZ")
remox  <- load_traj("REMoxTB")
all_df <- rbind(hrze, hpmz, hpz, remox)

to_long <- function(df) {
  pops <- c("B_r", "B_nr", "B_i", "B_p", "B_total")
  frames <- lapply(pops, function(p) {
    data.frame(time_days = df$time_days, time_weeks = df$time_weeks,
               time_months = df$time_months, regimen = df$regimen,
               subpop = p, value = df[[p]])
  })
  do.call(rbind, frames)
}

hrze_long <- to_long(hrze)
hpmz_long <- to_long(hpmz)
all_long  <- to_long(all_df)

# --- Immune-finishing threshold (1 CFU) ---
immune_thresh <- 1.0

# ============================================================
# Fig 2A — Four-subpopulation trajectories: HPMZ vs HRZE
# ============================================================
df_fig2a <- rbind(hrze_long, hpmz_long)
df_fig2a <- df_fig2a[df_fig2a$subpop != "B_total", ]

fig2a <- ggplot(df_fig2a, aes(x = time_months, y = log10(pmax(value, 1e-12)),
                               colour = subpop, linetype = regimen)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = subpop_colors, labels = subpop_labels) +
  scale_linetype_manual(values = c("HRZE" = "dashed", "HPMZ" = "solid")) +
  geom_hline(yintercept = log10(immune_thresh), linetype = "dotted",
             colour = "grey40", linewidth = 0.5) +
  annotate("text", x = 8, y = log10(immune_thresh) + 0.5,
           label = "1 CFU", size = 3, colour = "grey40") +
  labs(x = "Time (months)", y = expression(log[10]~"bacterial burden"),
       colour = "Subpopulation", linetype = "Regimen",
       title = "Subpopulation dynamics: HPMZ vs HRZE") +
  theme_tb +
  theme(legend.box = "vertical")

# ============================================================
# Fig 2B — Persister pool divergence with immune-finishing
# ============================================================
df_persist <- rbind(
  data.frame(time_months = hrze$time_months, B_p = hrze$B_p, regimen = "HRZE"),
  data.frame(time_months = hpmz$time_months, B_p = hpmz$B_p, regimen = "HPMZ")
)

# Find approximate month where B_p crosses immune threshold
cross_hrze <- hrze$time_months[which(hrze$B_p <= immune_thresh)[1]]
cross_hpmz <- hpmz$time_months[which(hpmz$B_p <= immune_thresh)[1]]

fig2b <- ggplot(df_persist, aes(x = time_months, y = log10(pmax(B_p, 1e-12)),
                                 colour = regimen)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = reg_colors) +
  geom_hline(yintercept = log10(immune_thresh), linetype = "dotted",
             colour = "grey40", linewidth = 0.5) +
  labs(x = "Time (months)", y = expression(log[10]~"persister burden ("*B[p]*")"),
       colour = "Regimen",
       title = "Persister pool clearance") +
  theme_tb

if (!is.na(cross_hpmz)) {
  fig2b <- fig2b +
    geom_vline(xintercept = cross_hpmz, linetype = "dashed",
               colour = reg_colors["HPMZ"], alpha = 0.5) +
    annotate("text", x = cross_hpmz + 0.3, y = 2,
             label = paste0("HPMZ: ~", round(cross_hpmz, 1), " mo"),
             size = 3, colour = reg_colors["HPMZ"], hjust = 0)
}
if (!is.na(cross_hrze)) {
  fig2b <- fig2b +
    geom_vline(xintercept = cross_hrze, linetype = "dashed",
               colour = reg_colors["HRZE"], alpha = 0.5) +
    annotate("text", x = cross_hrze + 0.3, y = 3,
             label = paste0("HRZE: ~", round(cross_hrze, 1), " mo"),
             size = 3, colour = reg_colors["HRZE"], hjust = 0)
}

# --- Combine Fig 2 ---
fig2 <- fig2a / fig2b +
  plot_annotation(tag_levels = "A")

ggsave(file.path(FIGURES, "fig2_bacterial_dynamics.pdf"), fig2,
       width = 10, height = 10, dpi = 300)
ggsave(file.path(FIGURES, "fig2_bacterial_dynamics.png"), fig2,
       width = 10, height = 10, dpi = 300)
cat("Saved Fig 2\n")

# ============================================================
# Fig S3 — HRZE calibration trajectories with EBA annotations
# ============================================================
hrze_sub <- hrze_long[hrze_long$subpop != "B_total", ]
hrze_total <- hrze_long[hrze_long$subpop == "B_total", ]

# EBA values from calibration
gates <- read.csv(file.path(RESULTS, "gate_summary.csv"), stringsAsFactors = FALSE)
eba_0_2  <- round(gates$EBA_0_2[gates$regimen == "HRZE"], 3)   # log10 CFU/mL/day, days 0-2 (Gate 2)
eba_2_14 <- round(gates$EBA_2_14[gates$regimen == "HRZE"], 3)  # log10 CFU/mL/day, days 2-14

fig_s3 <- ggplot() +
  geom_line(data = hrze_sub,
            aes(x = time_days, y = log10(pmax(value, 1e-12)), colour = subpop),
            linewidth = 0.6, alpha = 0.7) +
  geom_line(data = hrze_total,
            aes(x = time_days, y = log10(pmax(value, 1e-12))),
            colour = subpop_colors["B_total"], linewidth = 1.0) +
  scale_colour_manual(values = subpop_colors, labels = subpop_labels) +
  geom_hline(yintercept = log10(immune_thresh), linetype = "dotted",
             colour = "grey40") +
  # EBA annotation boxes

  annotate("rect", xmin = 0, xmax = 2, ymin = -1, ymax = 0.5,
           fill = "#4DBBD5", alpha = 0.15) +
  annotate("text", x = 1, y = 0, size = 2.8, fontface = "italic",
           label = paste0("EBA 0–2d\n", eba_0_2, " log10/day")) +
  annotate("rect", xmin = 2, xmax = 14, ymin = -1, ymax = 0.5,
           fill = "#E64B35", alpha = 0.15) +
  annotate("text", x = 8, y = 0, size = 2.8, fontface = "italic",
           label = paste0("EBA 2–14d\n", eba_2_14, " log10/day")) +
  # Treatment end marker at 6 months
  geom_vline(xintercept = 182, linetype = "dashed", colour = "grey50") +
  annotate("text", x = 185, y = 6, label = "HRZE end\n(6 mo)",
           size = 2.8, hjust = 0, colour = "grey50") +
  coord_cartesian(xlim = c(0, 365)) +
  labs(x = "Time (days)", y = expression(log[10]~"bacterial burden"),
       colour = "Subpopulation",
       title = "Figure S3: HRZE Calibration — Subpopulation Trajectories") +
  theme_tb

ggsave(file.path(FIGURES, "fig_s3_hrze_calibration.pdf"), fig_s3,
       width = 10, height = 6, dpi = 300)
ggsave(file.path(FIGURES, "fig_s3_hrze_calibration.png"), fig_s3,
       width = 10, height = 6, dpi = 300)
cat("Saved Fig S3\n")

# ============================================================
# Fig S4 — HPMZ forward prediction trajectories
# ============================================================
hpmz_sub   <- hpmz_long[hpmz_long$subpop != "B_total", ]
hpmz_total <- hpmz_long[hpmz_long$subpop == "B_total", ]

fig_s4 <- ggplot() +
  geom_line(data = hpmz_sub,
            aes(x = time_days, y = log10(pmax(value, 1e-12)), colour = subpop),
            linewidth = 0.6, alpha = 0.7) +
  geom_line(data = hpmz_total,
            aes(x = time_days, y = log10(pmax(value, 1e-12))),
            colour = subpop_colors["B_total"], linewidth = 1.0) +
  scale_colour_manual(values = subpop_colors, labels = subpop_labels) +
  geom_hline(yintercept = log10(immune_thresh), linetype = "dotted",
             colour = "grey40") +
  # Treatment end marker at 4 months (17 weeks ≈ 119 days)
  geom_vline(xintercept = 119, linetype = "dashed", colour = "#E64B35") +
  annotate("text", x = 125, y = 6, label = "HPMZ end\n(17 wk)",
           size = 2.8, hjust = 0, colour = "#E64B35") +
  # Conversion annotation
  annotate("text", x = 250, y = -5,
           label = "Forward prediction\n(no parameter refitting)",
           size = 3.2, fontface = "italic", colour = "grey40") +
  coord_cartesian(xlim = c(0, 365)) +
  labs(x = "Time (days)", y = expression(log[10]~"bacterial burden"),
       colour = "Subpopulation",
       title = "Figure S4: HPMZ Prediction — Subpopulation Trajectories") +
  theme_tb

ggsave(file.path(FIGURES, "fig_s4_hpmz_prediction.pdf"), fig_s4,
       width = 10, height = 6, dpi = 300)
ggsave(file.path(FIGURES, "fig_s4_hpmz_prediction.png"), fig_s4,
       width = 10, height = 6, dpi = 300)
cat("Saved Fig S4\n")

# ============================================================
# Fig S5 — Four-regimen total burden overlay
# ============================================================
df_total <- all_long[all_long$subpop == "B_total", ]
df_total$regimen <- factor(df_total$regimen,
                           levels = c("HPMZ", "HRZE", "HPZ", "REMoxTB"))

# Treatment end markers
tx_ends <- data.frame(
  regimen = c("HPMZ", "HRZE", "HPZ", "REMoxTB"),
  end_day = c(119, 182, 119, 119),
  label   = c("17 wk", "6 mo", "17 wk", "17 wk")
)

fig_s5 <- ggplot(df_total, aes(x = time_days, y = log10(pmax(value, 1e-12)),
                                colour = regimen)) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = reg_colors) +
  geom_hline(yintercept = log10(immune_thresh), linetype = "dotted",
             colour = "grey40") +
  annotate("text", x = 340, y = log10(immune_thresh) + 0.5,
           label = "1 CFU", size = 2.8, colour = "grey40") +
  labs(x = "Time (days)",
       y = expression(log[10]~"total bacterial burden ("*B[total]*")"),
       colour = "Regimen",
       title = "Figure S5: Four-Regimen Total Burden Comparison") +
  theme_tb

ggsave(file.path(FIGURES, "fig_s5_four_regimen_overlay.pdf"), fig_s5,
       width = 10, height = 6, dpi = 300)
ggsave(file.path(FIGURES, "fig_s5_four_regimen_overlay.png"), fig_s5,
       width = 10, height = 6, dpi = 300)
cat("Saved Fig S5\n")

cat("bacterial_dynamics.R complete — 4 figure sets generated.\n")
