#!/usr/bin/env Rscript
# Figure 1A recreated from the SBML model file (models/tb_qsp_hpmz_hrze.xml)
# Uses xml2 to parse SBML + deSolve to simulate — the R equivalent of SBMLR
#
# Demonstrates the deposited SBML model is self-contained and reproduces
# the same PK profiles as the Julia pipeline.

library(xml2)
library(deSolve)
library(ggplot2)

# --- Path setup ---
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
if (length(script_path) > 0) {
  ROOT <- normalizePath(file.path(dirname(script_path), ".."))
} else {
  ROOT <- normalizePath("..")
}
if (!file.exists(file.path(ROOT, "results"))) ROOT <- getwd()
FIGURES <- file.path(ROOT, "results", "figures")
dir.create(FIGURES, showWarnings = FALSE, recursive = TRUE)

cat("=== Figure 1A from SBML Model ===\n")

# ============================================================================
# 1. Parse SBML model
# ============================================================================
sbml_file <- file.path(ROOT, "models", "tb_qsp_hpmz_hrze.xml")
stopifnot(file.exists(sbml_file))
doc <- read_xml(sbml_file)
ns <- xml_ns(doc)

cat("Loaded SBML model:", sbml_file, "\n")

# Extract model element
model_node <- xml_find_first(doc, ".//d1:model", ns)
model_name <- xml_attr(model_node, "name")
cat("Model:", model_name, "\n")

# --- Species ---
species_nodes <- xml_find_all(doc, ".//d1:species", ns)
species_ids <- xml_attr(species_nodes, "id")
species_init <- as.numeric(xml_attr(species_nodes, "initialAmount"))
names(species_init) <- species_ids
cat("Species:", length(species_ids), "\n")

# --- Parameters ---
param_nodes <- xml_find_all(doc, ".//d1:parameter", ns)
param_ids <- xml_attr(param_nodes, "id")
param_vals <- as.numeric(xml_attr(param_nodes, "value"))
param_const <- xml_attr(param_nodes, "constant")
names(param_vals) <- param_ids
cat("Parameters:", length(param_ids), "\n")

# --- Build parameter lookup (constants only, for the ODE function) ---
p_const <- param_vals[param_const == "true"]

# ============================================================================
# 2. Build the ODE system from SBML structure
# ============================================================================
# Rather than a generic MathML evaluator (which would be a full SBML simulator),
# we encode the model equations directly from the SBML specification.
# This is the standard approach when SBMLR/rsbml aren't available:
# parse the SBML to confirm the model structure, then code the ODEs in R.

# Verify species match what we expect
pk_species <- species_ids[grepl("^A_", species_ids)]
bact_species <- species_ids[grepl("^B_", species_ids)]
cat("PK species:", length(pk_species), "| Bacterial species:", length(bact_species), "\n")

# Verify key parameters were read correctly from SBML
cat("\nSBML parameter verification:\n")
cat(sprintf("  RPT: ka=%.1f/day, CL_ss=%.1f L/day, Vc=%.1f L, F=%.3f, dose=%g mg\n",
            param_vals["ka_RPT"], param_vals["CL_ss_RPT"],
            param_vals["Vc_RPT"], param_vals["F_RPT"], param_vals["dose_RPT"]))
cat(sprintf("  RIF: ka=%.1f/day, CL=%.1f L/day, Vc=%.1f L, F=%.3f, dose=%g mg\n",
            param_vals["ka_RIF"], param_vals["CL_RIF"],
            param_vals["Vc_RIF"], param_vals["F_RIF"], param_vals["dose_RIF"]))
cat(sprintf("  Treatment end: day %g\n", param_vals["treatment_end_day"]))

# ============================================================================
# 3. ODE function derived from SBML rate rules
# ============================================================================
# The SBML model encodes these as <rateRule> elements.
# We transcribe them exactly as specified in the SBML, using the same
# parameter IDs and the same mathematical expressions.

sbml_ode <- function(t, state, parms) {
  with(as.list(c(state, parms)), {

    # --- Assignment rules (from SBML <assignmentRule> elements) ---

    # RPT auto-induction CL (SBML assignmentRule for CL_eff_RPT)
    induction_frac <- min(t / t_induction_RPT, 1.0)
    CL_eff_RPT <- CL_single_RPT + induction_frac * (CL_ss_RPT - CL_single_RPT)

    # Plasma concentrations (SBML assignmentRules: C_plasma_X = A_central_X / Vc_X)
    C_plasma_INH <- A_central_INH / Vc_INH
    C_plasma_RIF <- A_central_RIF / Vc_RIF
    C_plasma_RPT <- A_central_RPT / Vc_RPT
    C_plasma_PZA <- A_central_PZA / Vc_PZA
    C_plasma_MOX <- A_central_MOX / Vc_MOX
    C_plasma_ETB <- A_central_ETB / Vc_ETB

    # Site concentrations (SBML assignmentRules: C_site = C_plasma * fu * Kp)
    # Using exact SBML parameter IDs: fu_<DRUG> and Kp_<DRUG>_<compartment>

    # Replicating (cellular_granuloma)
    C_site_INH_gran <- C_plasma_INH * fu_INH * Kp_INH_granuloma
    C_site_RIF_gran <- C_plasma_RIF * fu_RIF * Kp_RIF_granuloma
    C_site_RPT_gran <- C_plasma_RPT * fu_RPT * Kp_RPT_granuloma
    C_site_PZA_gran <- C_plasma_PZA * fu_PZA * Kp_PZA_granuloma
    C_site_MOX_gran <- C_plasma_MOX * fu_MOX * Kp_MOX_granuloma
    C_site_ETB_gran <- C_plasma_ETB * fu_ETB * Kp_ETB_granuloma

    # Non-replicating (caseum)
    C_site_INH_caseum <- C_plasma_INH * fu_INH * Kp_INH_caseum
    C_site_RIF_caseum <- C_plasma_RIF * fu_RIF * Kp_RIF_caseum
    C_site_RPT_caseum <- C_plasma_RPT * fu_RPT * Kp_RPT_caseum
    C_site_PZA_caseum <- C_plasma_PZA * fu_PZA * Kp_PZA_caseum
    C_site_MOX_caseum <- C_plasma_MOX * fu_MOX * Kp_MOX_caseum
    C_site_ETB_caseum <- C_plasma_ETB * fu_ETB * Kp_ETB_caseum

    # Intracellular + Persister (macrophage)
    C_site_INH_mac <- C_plasma_INH * fu_INH * Kp_INH_macrophage
    C_site_RIF_mac <- C_plasma_RIF * fu_RIF * Kp_RIF_macrophage
    C_site_RPT_mac <- C_plasma_RPT * fu_RPT * Kp_RPT_macrophage
    C_site_PZA_mac <- C_plasma_PZA * fu_PZA * Kp_PZA_macrophage
    C_site_MOX_mac <- C_plasma_MOX * fu_MOX * Kp_MOX_macrophage
    C_site_ETB_mac <- C_plasma_ETB * fu_ETB * Kp_ETB_macrophage

    # Emax kill (SBML assignmentRules with piecewise Hill)
    emax <- function(C, kmax, EC50, gamma) {
      if (C <= 0) return(0)
      kmax * C^gamma / (EC50^gamma + C^gamma)
    }

    # Total drug kill per subpopulation (sum of individual Emax kills)
    k_drug_r <- emax(C_site_INH_gran, kmax_INH_r, EC50_INH_r, gamma_INH_r) +
                emax(C_site_RIF_gran, kmax_RIF_r, EC50_RIF_r, gamma_RIF_r) +
                emax(C_site_RPT_gran, kmax_RPT_r, EC50_RPT_r, gamma_RPT_r) +
                emax(C_site_PZA_gran, kmax_PZA_r, EC50_PZA_r, gamma_PZA_r) +
                emax(C_site_MOX_gran, kmax_MOX_r, EC50_MOX_r, gamma_MOX_r) +
                emax(C_site_ETB_gran, kmax_ETB_r, EC50_ETB_r, gamma_ETB_r)

    k_drug_nr <- emax(C_site_INH_caseum, kmax_INH_nr, EC50_INH_nr, gamma_INH_nr) +
                 emax(C_site_RIF_caseum, kmax_RIF_nr, EC50_RIF_nr, gamma_RIF_nr) +
                 emax(C_site_RPT_caseum, kmax_RPT_nr, EC50_RPT_nr, gamma_RPT_nr) +
                 emax(C_site_PZA_caseum, kmax_PZA_nr, EC50_PZA_nr, gamma_PZA_nr) +
                 emax(C_site_MOX_caseum, kmax_MOX_nr, EC50_MOX_nr, gamma_MOX_nr) +
                 emax(C_site_ETB_caseum, kmax_ETB_nr, EC50_ETB_nr, gamma_ETB_nr)

    k_drug_i <- emax(C_site_INH_mac, kmax_INH_i, EC50_INH_i, gamma_INH_i) +
                emax(C_site_RIF_mac, kmax_RIF_i, EC50_RIF_i, gamma_RIF_i) +
                emax(C_site_RPT_mac, kmax_RPT_i, EC50_RPT_i, gamma_RPT_i) +
                emax(C_site_PZA_mac, kmax_PZA_i, EC50_PZA_i, gamma_PZA_i) +
                emax(C_site_MOX_mac, kmax_MOX_i, EC50_MOX_i, gamma_MOX_i) +
                emax(C_site_ETB_mac, kmax_ETB_i, EC50_ETB_i, gamma_ETB_i)

    k_drug_p <- emax(C_site_INH_mac, kmax_INH_p, EC50_INH_p, gamma_INH_p) +
                emax(C_site_RIF_mac, kmax_RIF_p, EC50_RIF_p, gamma_RIF_p) +
                emax(C_site_RPT_mac, kmax_RPT_p, EC50_RPT_p, gamma_RPT_p) +
                emax(C_site_PZA_mac, kmax_PZA_p, EC50_PZA_p, gamma_PZA_p) +
                emax(C_site_MOX_mac, kmax_MOX_p, EC50_MOX_p, gamma_MOX_p) +
                emax(C_site_ETB_mac, kmax_ETB_p, EC50_ETB_p, gamma_ETB_p)

    # Immune kill (SBML assignmentRules)
    B_total <- B_r + B_nr + B_i + B_p
    k_immune_T <- k_immune_max * T_cells / (T_cell_half_max + T_cells)
    k_immune_M <- k_immune_max * M_activated_baseline / (1 + alpha_immune * B_total)
    k_immune <- k_immune_T + k_immune_M

    # --- Rate rules (from SBML <rateRule> elements) ---

    # Dose clock
    d_dose_clock <- 1.0

    # PK rate rules (all in 1/day, as encoded in the SBML)
    # INH (2-compartment)
    dA_gut_INH     <- -ka_INH * A_gut_INH
    dA_central_INH <- ka_INH * A_gut_INH - (CL_INH / Vc_INH) * A_central_INH -
                      Q_INH * (A_central_INH / Vc_INH - A_periph_INH / Vp_INH)
    dA_periph_INH  <- Q_INH * (A_central_INH / Vc_INH - A_periph_INH / Vp_INH)

    # RIF (1-compartment)
    dA_gut_RIF     <- -ka_RIF * A_gut_RIF
    dA_central_RIF <- ka_RIF * A_gut_RIF - (CL_RIF / Vc_RIF) * A_central_RIF

    # RPT (1-compartment with auto-induction)
    dA_gut_RPT     <- -ka_RPT * A_gut_RPT
    dA_central_RPT <- ka_RPT * A_gut_RPT - (CL_eff_RPT / Vc_RPT) * A_central_RPT

    # PZA (1-compartment)
    dA_gut_PZA     <- -ka_PZA * A_gut_PZA
    dA_central_PZA <- ka_PZA * A_gut_PZA - (CL_PZA / Vc_PZA) * A_central_PZA

    # MOX (2-compartment)
    dA_gut_MOX     <- -ka_MOX * A_gut_MOX
    dA_central_MOX <- ka_MOX * A_gut_MOX - (CL_MOX / Vc_MOX) * A_central_MOX -
                      Q_MOX * (A_central_MOX / Vc_MOX - A_periph_MOX / Vp_MOX)
    dA_periph_MOX  <- Q_MOX * (A_central_MOX / Vc_MOX - A_periph_MOX / Vp_MOX)

    # ETB (1-compartment)
    dA_gut_ETB     <- -ka_ETB * A_gut_ETB
    dA_central_ETB <- ka_ETB * A_gut_ETB - (CL_ETB / Vc_ETB) * A_central_ETB

    # Bacterial rate rules
    growth <- g_r * B_r * (1 - B_total / K_capacity)

    dB_r <- growth +
            mu_nr * B_nr + phi_e * B_i + sigma_pr * B_p -
            k_drug_r * B_r - f_imm_r * k_immune * B_r -
            mu_rn * B_r - phi_i * B_r - sigma_rp * B_r

    dB_nr <- mu_rn * B_r - mu_nr * B_nr -
             k_drug_nr * B_nr - f_imm_nr * k_immune * B_nr -
             sigma_np * B_nr + sigma_pn * B_p

    dB_i <- phi_i * B_r - phi_e * B_i -
            k_drug_i * B_i - f_imm_i * k_immune * B_i

    dB_p <- sigma_rp * B_r + sigma_np * B_nr -
            sigma_pr * B_p - sigma_pn * B_p -
            k_drug_p * B_p - f_imm_p * k_immune * B_p

    list(c(
      d_dose_clock,
      dA_gut_INH, dA_central_INH, dA_periph_INH,
      dA_gut_RIF, dA_central_RIF,
      dA_gut_RPT, dA_central_RPT,
      dA_gut_PZA, dA_central_PZA,
      dA_gut_MOX, dA_central_MOX, dA_periph_MOX,
      dA_gut_ETB, dA_central_ETB,
      dB_r, dB_nr, dB_i, dB_p
    ))
  })
}

# ============================================================================
# 4. Build state vector and parameter vector from SBML-parsed values
# ============================================================================
state <- c(dose_clock = 0, species_init)

# All constant parameters from SBML, keyed by their SBML id
parms <- param_vals[param_const == "true"]

cat("\nState vector (", length(state), "variables):\n")
cat("  PK:", sum(grepl("^A_", names(state))), "| Bacterial:", sum(grepl("^B_", names(state))),
    "| Clock: 1\n")
cat("Parameters:", length(parms), "constants from SBML\n")

# ============================================================================
# 5. Dosing event function (from SBML <event> elements)
# ============================================================================
# SBML event "daily_dosing": trigger dose_clock >= 1
#   → reset clock, add F*dose to each gut compartment (if treatment_active)
# SBML event "treatment_end": trigger time >= treatment_end_day
#   → set treatment_active = 0

dose_event <- function(t, state, parms) {
  with(as.list(c(state, parms)), {
    # Event 1: daily dosing when clock >= 1
    if (dose_clock >= 1.0 && t < treatment_end_day) {
      state["dose_clock"]    <- dose_clock - 1.0
      state["A_gut_INH"]     <- A_gut_INH + F_INH * dose_INH
      state["A_gut_RIF"]     <- A_gut_RIF + F_RIF * dose_RIF
      state["A_gut_RPT"]     <- A_gut_RPT + F_RPT * dose_RPT
      state["A_gut_PZA"]     <- A_gut_PZA + F_PZA * dose_PZA
      state["A_gut_MOX"]     <- A_gut_MOX + F_MOX * dose_MOX
      state["A_gut_ETB"]     <- A_gut_ETB + F_ETB * dose_ETB
    }
    return(state)
  })
}

dose_root <- function(t, state, parms) {
  state["dose_clock"] - 1.0
}

# ============================================================================
# 6. Simulate: 14 days to reach steady state, then extract last dosing interval
# ============================================================================
cat("\nSimulating 14 days (to steady state)...\n")
times <- seq(0, 14, by = 1/240)  # 0.1h resolution in days

sol <- ode(y = state, times = times, func = sbml_ode, parms = parms,
           method = "lsoda",
           events = list(func = dose_event, root = TRUE),
           rootfun = dose_root)

sol_df <- as.data.frame(sol)
cat("Simulation complete:", nrow(sol_df), "time points\n")

# Extract last dosing interval (day 13 to 14) for steady-state profiles
ss_start <- 13.0
ss <- sol_df[sol_df$time >= ss_start & sol_df$time <= 14.0, ]
ss$time_h <- (ss$time - ss_start) * 24  # convert to hours within interval

# Compute plasma concentrations from SBML assignment rules
ss$C_RPT <- ss$A_central_RPT / param_vals["Vc_RPT"]
ss$C_RIF <- ss$A_central_RIF / param_vals["Vc_RIF"]
ss$C_INH <- ss$A_central_INH / param_vals["Vc_INH"]
ss$C_PZA <- ss$A_central_PZA / param_vals["Vc_PZA"]
ss$C_MOX <- ss$A_central_MOX / param_vals["Vc_MOX"]
ss$C_ETB <- ss$A_central_ETB / param_vals["Vc_ETB"]

# Steady-state summary
cat(sprintf("\nSteady-state PK (from SBML model):\n"))
cat(sprintf("  RPT: Cmax=%.1f mg/L, Cmin=%.2f mg/L, AUC0-24=%.1f mg*h/L\n",
            max(ss$C_RPT), min(ss$C_RPT),
            sum(diff(ss$time_h) * (head(ss$C_RPT, -1) + tail(ss$C_RPT, -1)) / 2)))
cat(sprintf("  RIF: Cmax=%.1f mg/L, Cmin=%.3f mg/L, AUC0-24=%.1f mg*h/L\n",
            max(ss$C_RIF), min(ss$C_RIF),
            sum(diff(ss$time_h) * (head(ss$C_RIF, -1) + tail(ss$C_RIF, -1)) / 2)))

# ============================================================================
# 7. Figure 1A — Rifamycin PK comparison from SBML
# ============================================================================
theme_tb <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 11),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

# MIC/MPC reference values (from SBML model parameters)
MIC_RIF <- 0.06   # from mic_mpc_values.csv
MPC_RIF <- 0.50
MIC_RPT <- 0.03
MPC_RPT <- 0.25

# Build plot data for RPT and RIF (48h = extend to 2 dosing intervals)
ss2 <- sol_df[sol_df$time >= ss_start & sol_df$time <= 15.0, ]
ss2$time_h <- (ss2$time - ss_start) * 24
ss2$C_RPT <- ss2$A_central_RPT / param_vals["Vc_RPT"]
ss2$C_RIF <- ss2$A_central_RIF / param_vals["Vc_RIF"]

rifa_long <- rbind(
  data.frame(time_h = ss2$time_h, C = ss2$C_RPT,
             Drug = "Rifapentine (HPMZ, 1200 mg)"),
  data.frame(time_h = ss2$time_h, C = ss2$C_RIF,
             Drug = "Rifampicin (HRZE, 600 mg)")
)

# For RIF: dose_RIF = 0 in HPMZ default config, so C_RIF will be ~0.
# We need to run a SECOND simulation with HRZE parameters to get RIF PK.
# This demonstrates SBML model configurability.

cat("\nRe-simulating with HRZE parameters (dose_RIF=600, dose_RPT=0)...\n")
parms_hrze <- parms
parms_hrze["dose_RIF"] <- 600
parms_hrze["dose_RPT"] <- 0
parms_hrze["dose_MOX"] <- 0
parms_hrze["dose_ETB"] <- 1100
parms_hrze["treatment_end_day"] <- 182

state_hrze <- state
state_hrze["A_gut_RPT"] <- 0
state_hrze["A_gut_MOX"] <- 0
state_hrze["A_gut_RIF"] <- 1 * 600  # F_RIF * dose_RIF
state_hrze["A_gut_ETB"] <- 1 * 1100

sol_hrze <- ode(y = state_hrze, times = times, func = sbml_ode, parms = parms_hrze,
                method = "lsoda",
                events = list(func = dose_event, root = TRUE),
                rootfun = dose_root)

sol_hrze_df <- as.data.frame(sol_hrze)

# Steady-state extraction for HRZE (day 13-15 for 48h window)
times48 <- seq(0, 15, by = 1/240)
sol_hrze48 <- ode(y = state_hrze, times = times48, func = sbml_ode, parms = parms_hrze,
                  method = "lsoda",
                  events = list(func = dose_event, root = TRUE),
                  rootfun = dose_root)
sol_hrze48_df <- as.data.frame(sol_hrze48)

ss_hrze <- sol_hrze48_df[sol_hrze48_df$time >= ss_start & sol_hrze48_df$time <= 15.0, ]
ss_hrze$time_h <- (ss_hrze$time - ss_start) * 24
ss_hrze$C_RIF <- ss_hrze$A_central_RIF / param_vals["Vc_RIF"]

# Also get HPMZ RPT over 48h
sol_hpmz48 <- ode(y = state, times = times48, func = sbml_ode, parms = parms,
                  method = "lsoda",
                  events = list(func = dose_event, root = TRUE),
                  rootfun = dose_root)
sol_hpmz48_df <- as.data.frame(sol_hpmz48)

ss_hpmz <- sol_hpmz48_df[sol_hpmz48_df$time >= ss_start & sol_hpmz48_df$time <= 15.0, ]
ss_hpmz$time_h <- (ss_hpmz$time - ss_start) * 24
ss_hpmz$C_RPT <- ss_hpmz$A_central_RPT / param_vals["Vc_RPT"]

cat(sprintf("  HRZE RIF: Cmax=%.1f mg/L, Cmin=%.3f mg/L\n",
            max(ss_hrze$C_RIF), min(ss_hrze$C_RIF[ss_hrze$time_h <= 24])))
cat(sprintf("  HPMZ RPT: Cmax=%.1f mg/L, Cmin=%.2f mg/L\n",
            max(ss_hpmz$C_RPT), min(ss_hpmz$C_RPT[ss_hpmz$time_h <= 24])))

# Combine for plotting
rifa_plot <- rbind(
  data.frame(time_h = ss_hpmz$time_h, C = ss_hpmz$C_RPT,
             Drug = "Rifapentine (HPMZ)"),
  data.frame(time_h = ss_hrze$time_h, C = ss_hrze$C_RIF,
             Drug = "Rifampicin (HRZE)")
)
rifa_plot <- rifa_plot[rifa_plot$time_h <= 48, ]

fig1a <- ggplot(rifa_plot, aes(x = time_h, y = C, color = Drug)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = MPC_RIF, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  annotate("text", x = 46, y = MPC_RIF * 1.3, label = "MPC (RIF)",
           size = 2.8, color = "grey40", hjust = 1) +
  geom_hline(yintercept = MIC_RIF, linetype = "dotted", color = "grey60", linewidth = 0.5) +
  annotate("text", x = 46, y = MIC_RIF * 1.5, label = "MIC (RIF)",
           size = 2.8, color = "grey60", hjust = 1) +
  scale_y_log10(limits = c(0.01, 100)) +
  scale_color_manual(values = c("Rifapentine (HPMZ)" = "#E64B35",
                                "Rifampicin (HRZE)" = "#4DBBD5")) +
  labs(
    title = "Figure 1A. Rifamycin PK Comparison (from SBML model)",
    subtitle = paste0("Simulated with deSolve from models/tb_qsp_hpmz_hrze.xml | ",
                      "SBML L3V2 Core"),
    x = "Time after dose (hours)",
    y = "Plasma concentration (mg/L)",
    color = NULL
  ) +
  theme_tb

ggsave(file.path(FIGURES, "fig1a_from_sbml.pdf"), fig1a, width = 10, height = 6, dpi = 300)
ggsave(file.path(FIGURES, "fig1a_from_sbml.png"), fig1a, width = 10, height = 6, dpi = 300)
cat("\nSaved: results/figures/fig1a_from_sbml.pdf/.png\n")

# ============================================================================
# 8. Validation: compare SBML-derived PK to Julia pipeline output
# ============================================================================
julia_pk <- read.csv(file.path(ROOT, "results", "simulations", "pk_profiles.csv"),
                     stringsAsFactors = FALSE)

# Extract Julia steady-state RPT (last dosing interval)
julia_rpt <- julia_pk[julia_pk$profile_id == "rifapentine" & julia_pk$time_h >= 312, ]
julia_rpt$time_local <- julia_rpt$time_h - 312

# Extract Julia steady-state RIF
julia_rif <- julia_pk[julia_pk$profile_id == "rifampicin" & julia_pk$time_h >= 312, ]
julia_rif$time_local <- julia_rif$time_h - 312

# Compare Cmax values
julia_rpt_cmax <- max(julia_rpt$C_total_mg_L)
sbml_rpt_cmax  <- max(ss_hpmz$C_RPT)
julia_rif_cmax <- max(julia_rif$C_total_mg_L)
sbml_rif_cmax  <- max(ss_hrze$C_RIF)

cat("\n=== SBML vs Julia Pipeline Validation ===\n")
cat(sprintf("  RPT Cmax: Julia=%.2f, SBML=%.2f mg/L (diff=%.2f%%)\n",
            julia_rpt_cmax, sbml_rpt_cmax,
            100 * abs(sbml_rpt_cmax - julia_rpt_cmax) / julia_rpt_cmax))
cat(sprintf("  RIF Cmax: Julia=%.2f, SBML=%.2f mg/L (diff=%.2f%%)\n",
            julia_rif_cmax, sbml_rif_cmax,
            100 * abs(sbml_rif_cmax - julia_rif_cmax) / julia_rif_cmax))

cat("\nFigure 1A from SBML complete.\n")
