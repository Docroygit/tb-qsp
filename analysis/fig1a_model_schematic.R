#!/usr/bin/env Rscript
# Figure 1A: schematic of the multi-scale QSP model and the hypotheses it tests.
#
# Drawn with base grid so every arrow matches the model code:
#   - bacterial states and transitions: coupled_bact_standard! in
#     scripts/07c_vpop_v9d_dormant_only.jl (B_r<->B_nr, B_r<->B_i, B_r<->B_p, B_nr<->B_p)
#   - site of action for each state: src/pk/lesion_pk.jl
#     (B_r cellular granuloma, B_nr caseum, B_i and B_p macrophage)
#   - immune weights f_imm (1.0, 0.1, 0.5, 0.02): default_bact_params()
#   - conversion rule B_r < 500 CFU and the dormant relapse layer: script 07c
#
# Output: results/figures/Figure_1A.pdf and Figure_1A.png (600 dpi)

suppressPackageStartupMessages(library(grid))

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
ROOT <- if (length(script_path) > 0) {
  normalizePath(file.path(dirname(script_path), ".."))
} else {
  normalizePath(".")
}
FIGURES <- file.path(ROOT, "results", "figures")
dir.create(FIGURES, showWarnings = FALSE, recursive = TRUE)

W <- 7.0
H <- 9.0

# ---- palette (matches the regimen colours used in the other figures) ----
COL <- list(
  hpmz = "#E64B35", hrze = "#4DBBD5", shared = "#7E6148",
  hpmz_f = "#FBE3DF", hrze_f = "#DFF3F8", shared_f = "#EFE9E3",
  band = "#FAFAFA", band_b = "#D9D9D9", head = "#333333", text = "#222222",
  gran = "#3C8D5A", gran_f = "#E7F3EB",
  cas = "#B9802A", cas_f = "#FBF1DE",
  mac = "#6F5FA8", mac_f = "#EEEBF6",
  state = "#3C5488",
  kill = "#C62828", imm = "#00A087", imm_f = "#E0F3EF",
  trans = "#7F7F7F", flow = "#555555",
  out_f = "#F4F4F4", out_b = "#8C8C8C"
)

# ---- drawing helpers (all coordinates in inches from bottom-left) ----
N <- function(v) unit(v, "native")
rbox <- function(x0, x1, y0, y1, fill, col, lwd = 0.9, r = 0.06, lty = 1) {
  grid.roundrect(x = N((x0 + x1) / 2), y = N((y0 + y1) / 2),
                 width = N(x1 - x0), height = N(y1 - y0), r = unit(r, "inches"),
                 gp = gpar(fill = fill, col = col, lwd = lwd, lty = lty))
}
tx <- function(lab, x, y, size = 7, face = "plain", col = COL$text,
               hjust = 0.5, vjust = 0.5) {
  grid.text(lab, N(x), N(y), hjust = hjust, vjust = vjust,
            gp = gpar(fontsize = size, fontface = face, col = col))
}
arr <- function(x0, y0, x1, y1, col = COL$flow, lwd = 0.9, ends = "last", len = 0.065) {
  grid.segments(N(x0), N(y0), N(x1), N(y1),
                arrow = arrow(angle = 22, length = unit(len, "inches"),
                              type = "closed", ends = ends),
                gp = gpar(col = col, fill = col, lwd = lwd))
}
blunt <- function(x0, y0, x1, y1, col, lwd = 1.5, bar = 0.055) {
  grid.segments(N(x0), N(y0), N(x1), N(y1), gp = gpar(col = col, lwd = lwd))
  d <- c(x1 - x0, y1 - y0); d <- d / sqrt(sum(d^2)); p <- c(-d[2], d[1])
  grid.segments(N(x1 + p[1] * bar), N(y1 + p[2] * bar),
                N(x1 - p[1] * bar), N(y1 - p[2] * bar),
                gp = gpar(col = col, lwd = lwd))
}
band <- function(y0, y1, title) {
  rbox(0.25, 4.95, y0, y1, COL$band, COL$band_b, lwd = 0.8, r = 0.08)
  tx(title, 0.37, y1 - 0.13, size = 8, face = "bold", col = COL$head, hjust = 0)
}
chip <- function(x, y, letter, fill, col) {
  rbox(x - 0.14, x + 0.14, y - 0.12, y + 0.12, fill, col, lwd = 1, r = 0.04)
  tx(letter, x, y, size = 8, face = "bold", col = col)
}
state <- function(x, y, sym, sub, w = 1.25, h = 0.55) {
  rbox(x - w / 2, x + w / 2, y - h / 2, y + h / 2, "white", COL$state, lwd = 1.3, r = 0.05)
  tx(sym, x, y + 0.09, size = 9.5, col = COL$state)
  tx(sub, x, y - 0.13, size = 6.8, col = COL$text)
}

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))

  # ================= Regimens =================
  regimen <- function(x0, x1, name, months, letters, kinds) {
    col <- if (name == "HPMZ") COL$hpmz else COL$hrze
    fill <- if (name == "HPMZ") COL$hpmz_f else COL$hrze_f
    rbox(x0, x1, 8.22, 8.86, "white", col, lwd = 1.4, r = 0.08)
    tx(name, x0 + 0.14, 8.66, size = 9.5, face = "bold", col = col, hjust = 0)
    tx(months, x1 - 0.14, 8.66, size = 7.5, col = COL$text, hjust = 1)
    xs <- seq(x0 + 0.42, x1 - 0.42, length.out = 4)
    for (k in 1:4) {
      if (kinds[k] == "shared") chip(xs[k], 8.39, letters[k], COL$shared_f, COL$shared)
      else chip(xs[k], 8.39, letters[k], fill, col)
    }
  }
  regimen(0.25, 2.5, "HPMZ", "4 months", c("H", "P", "M", "Z"),
          c("shared", "own", "own", "shared"))
  regimen(2.7, 4.95, "HRZE", "6 months", c("H", "R", "Z", "E"),
          c("shared", "own", "shared", "own"))
  tx("H isoniazid   P rifapentine   M moxifloxacin   Z pyrazinamide   R rifampicin   E ethambutol",
     2.6, 8.07, size = 6.5, col = "#555555")
  arr(2.6, 7.97, 2.6, 7.83)

  # ================= Module 1: PK =================
  band(6.97, 7.81, "1   Pharmacokinetics")
  tx("Population PK for each drug: first-order absorption,", 2.6, 7.44, size = 7)
  tx("one- or two-compartment disposition", 2.6, 7.29, size = 7)
  tx("Rifapentine: dose-dependent bioavailability and auto-induction", 2.6, 7.13, size = 7)
  arr(2.6, 6.95, 2.6, 6.80)

  # ================= Modules 2-3: lesion + bacteria =================
  band(3.15, 6.78, "2   Lesion penetration   and   3   Bacterial dynamics")
  tx(expression("Site concentration  " * C[site] == C[plasma] ~ "\u00d7" ~ f[u] ~ "\u00d7" ~ K[p]),
     2.6, 6.39, size = 7.2)
  tx(expression("Drug kill  " * k == k[max] ~ C[site]^gamma / (EC[50]^gamma + C[site]^gamma) *
                  ",  summed over drugs"),
     2.6, 6.16, size = 7.2)

  # compartments (backgrounds) and the states that live in them
  rbox(0.40, 2.00, 4.82, 5.97, COL$gran_f, COL$gran, lwd = 1.0, r = 0.07)
  tx("Cellular granuloma", 0.50, 5.86, size = 7, face = "bold", col = COL$gran, hjust = 0)
  rbox(2.20, 3.80, 4.82, 5.97, COL$cas_f, COL$cas, lwd = 1.0, r = 0.07)
  tx("Caseum", 2.30, 5.86, size = 7, face = "bold", col = COL$cas, hjust = 0)
  rbox(0.40, 3.80, 3.28, 4.62, COL$mac_f, COL$mac, lwd = 1.0, r = 0.07)
  tx("Macrophage", 0.50, 4.51, size = 7, face = "bold", col = COL$mac, hjust = 0)

  xL <- 1.20; xR <- 3.00; yT <- 5.28; yB <- 3.84; hh <- 0.275
  # phenotypic transitions (both directions), drawn under the boxes
  arr(xL + 0.625, yT, xR - 0.625, yT, col = COL$trans, ends = "both")          # r <-> nr
  arr(xL, yT - hh, xL, yB + hh, col = COL$trans, ends = "both")               # r <-> i
  arr(xR, yT - hh, xR, yB + hh, col = COL$trans, ends = "both")               # nr <-> p
  arr(xL + 0.42, yT - hh, xR - 0.42, yB + hh, col = COL$trans, ends = "both") # r <-> p

  state(xL, yT, expression(B[r]), "replicating, grows")
  state(xR, yT, expression(B[nr]), "non-replicating")
  state(xL, yB, expression(B[i]), "intracellular")
  state(xR, yB, expression(B[p]), "persister")

  # drug kill at the local site concentration
  for (xy in list(c(xL, yT), c(xR, yT), c(xL, yB), c(xR, yB))) {
    blunt(xy[1] + 0.40, xy[2] + hh + 0.17, xy[1] + 0.40, xy[2] + hh + 0.01, COL$kill)
  }

  # host immunity
  rbox(3.97, 4.85, 3.28, 5.97, COL$imm_f, COL$imm, lwd = 1.0, r = 0.07)
  tx("Host", 4.41, 5.40, size = 7.5, face = "bold", col = COL$imm)
  tx("immunity", 4.41, 5.26, size = 7.5, face = "bold", col = COL$imm)
  tx("kill diluted", 4.41, 5.03, size = 6.6)
  tx("by burden;", 4.41, 4.90, size = 6.6)
  tx("weight per", 4.41, 4.77, size = 6.6)
  tx("state:", 4.41, 4.64, size = 6.6)
  tx(expression(B[r] ~ "1.0"), 4.41, 4.40, size = 6.8)
  tx(expression(B[nr] ~ "0.1"), 4.41, 4.20, size = 6.8)
  tx(expression(B[i] ~ "0.5"), 4.41, 4.00, size = 6.8)
  tx(expression(B[p] ~ "0.02"), 4.41, 3.80, size = 6.8)
  blunt(3.97, 5.40, 3.82, 5.40, COL$imm)
  blunt(3.97, 3.62, 3.82, 3.62, COL$imm)

  # ================= Module 4: outcomes =================
  band(0.55, 3.08, "4   Outcomes")
  arr(1.55, 3.27, 1.55, 2.73)
  arr(3.525, 3.27, 3.525, 2.73)
  # conversion
  rbox(0.40, 2.00, 2.02, 2.71, COL$out_f, COL$out_b)
  tx("Culture conversion", 1.20, 2.50, size = 7.3, face = "bold")
  tx("when replicating bacteria", 1.20, 2.31, size = 6.8)
  tx(expression("fall below 500 CFU (" * B[r] * ")"), 1.20, 2.16, size = 6.8)
  # dormant sanctuary
  rbox(2.20, 4.85, 2.02, 2.71, COL$out_f, COL$out_b)
  tx("Dormant sanctuary", 3.525, 2.50, size = 7.3, face = "bold")
  tx("cleared by immunity and partial drug reach:", 3.525, 2.31, size = 6.8)
  tx(expression(k[immune * "," * dorm] ~ "+" ~ f[drug * "," * dorm] ~ "\u00d7" ~ "persister kill"),
     3.525, 2.14, size = 6.8)
  arr(3.525, 2.00, 3.525, 1.84)
  # relapse
  rbox(2.20, 4.85, 1.19, 1.82, COL$out_f, COL$out_b)
  tx("Relapse and unfavourable outcome", 3.525, 1.62, size = 7.3, face = "bold")
  tx("dormant bacteria surviving treatment,", 3.525, 1.44, size = 6.8)
  tx("plus non-microbiological events", 3.525, 1.30, size = 6.8)
  # calibration
  rbox(0.40, 2.00, 1.19, 1.82, "white", COL$out_b, lty = 2)
  tx("Calibration", 1.20, 1.62, size = 7.3, face = "bold")
  tx("HRZE: EBA, conversion", 1.20, 1.44, size = 6.6)
  tx("relapse layer: Study 31", 1.20, 1.30, size = 6.6)
  # virtual population
  rbox(0.40, 4.85, 0.67, 1.07, "white", COL$state, lwd = 1.0)
  tx("Virtual population: 10,000 patients per regimen", 2.625, 0.94, size = 7.3, face = "bold")
  tx(expression("variability in PK, adherence, initial burden, " * K[p] * " and " * EC[50] *
                  ";  external test: REMoxTB"),
     2.625, 0.78, size = 6.6)

  # ================= Hypotheses column =================
  tx("Hypotheses tested", 6.00, 8.72, size = 8.5, face = "bold", col = COL$head)
  hyp <- list(
    list("H1", "Sustained exposure", c("Rifapentine vs rifampicin:", "sterilization and time", "above the MPC"), "Module 1"),
    list("H2", "Intracellular activity", c("Moxifloxacin vs ethambutol", "in macrophages; HPZ", "ablation control"), "Modules 2-3"),
    list("H3", "Combination coverage", c("Each drug's share of", "kill in each state;", "synergy indices"), "Module 3"),
    list("H4", "Lesion penetration", c("Drug coverage across", "granuloma", "compartments"), "Module 2"),
    list("H5", "Persistence and relapse", c("Dormant clearance by", "immunity; metabolic", "state escape"), "Module 4")
  )
  top <- 8.52; hcard <- 1.42; gap <- 0.17
  for (k in seq_along(hyp)) {
    h <- hyp[[k]]
    y1 <- top - (k - 1) * (hcard + gap); y0 <- y1 - hcard
    rbox(5.15, 6.85, y0, y1, "white", "#BFBFBF", lwd = 0.9, r = 0.07)
    tx(h[[1]], 5.27, y1 - 0.20, size = 10, face = "bold", col = COL$state, hjust = 0)
    tx(h[[2]], 5.60, y1 - 0.20, size = 7.0, face = "bold", hjust = 0)
    for (j in seq_along(h[[3]])) tx(h[[3]][j], 5.27, y1 - 0.46 - (j - 1) * 0.16, size = 6.8, hjust = 0)
    rbox(5.27, 6.13, y0 + 0.10, y0 + 0.30, "#F2F2F2", "#BFBFBF", lwd = 0.6, r = 0.04)
    tx(h[[4]], 5.70, y0 + 0.20, size = 6.3, col = "#444444")
  }

  # ================= Key =================
  ky <- 0.27
  arr(0.30, ky, 0.62, ky, col = COL$trans, ends = "both")
  tx("phenotypic transition", 0.70, ky, size = 6.6, hjust = 0)
  blunt(1.98, ky, 2.28, ky, COL$kill)
  tx("drug kill", 2.36, ky, size = 6.6, hjust = 0)
  blunt(2.95, ky, 3.25, ky, COL$imm)
  tx("immune kill", 3.33, ky, size = 6.6, hjust = 0)
  chip(4.25, ky, "", COL$hpmz_f, COL$hpmz); tx("HPMZ only", 4.45, ky, size = 6.6, hjust = 0)
  chip(5.25, ky, "", COL$hrze_f, COL$hrze); tx("HRZE only", 5.45, ky, size = 6.6, hjust = 0)
  chip(6.25, ky, "", COL$shared_f, COL$shared); tx("shared", 6.45, ky, size = 6.6, hjust = 0)

  popViewport()
}

cairo_pdf(file.path(FIGURES, "Figure_1A.pdf"), width = W, height = H, family = "sans")
draw_figure()
invisible(dev.off())
png(file.path(FIGURES, "Figure_1A.png"), width = W, height = H, units = "in",
    res = 600, type = "cairo", family = "sans")
draw_figure()
invisible(dev.off())
cat("Saved Figure_1A.pdf and Figure_1A.png to", FIGURES, "\n")
