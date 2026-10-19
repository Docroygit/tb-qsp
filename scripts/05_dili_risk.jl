"""
Script 05: Enhanced DILI Risk Assessment — DILIsym-inspired PBPK model (v2).

11-state hepatic ODE with analytical PK forcing. Key design features:
  - AcHz branching: CYP2E1 (toxic) vs NAT2-dependent detox (safe) pathway
  - CYP2E1 induction SHIFTS branching toward toxic metabolites (RIF > RPT)
  - Direct INH hepatotoxicity: slow acetylators get more INH → more mito damage
  - Stress-ALT: sublethal oxidative stress causes ALT leakage (not just necrosis)
  - Positive feedback: viable↓ → GSH synthesis↓ → ROS clearance↓ → more injury
  - Hill-function injury: steep sigmoidal response creates right-skewed ALT distribution

Calibration targets (Saukkonen 2006): HRZE ALT>3×ULN 5-10%, ALT>5×ULN 2-3%.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using DifferentialEquations, CSV, DataFrames, Printf, Random, Statistics

println("=" ^ 70)
println("Script 05: Enhanced DILI Risk — DILIsym PBPK Model v2")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")
const RESULTS_DIR = joinpath(ROOT, "results", "simulations")
mkpath(RESULTS_DIR)

# ============================================================================
# 1. Parameters
# ============================================================================
dili_df = CSV.read(joinpath(ROOT, "data", "parameters", "dili_params.csv"), DataFrame)
function get_param(df, pname)
    row = filter(r -> r.parameter == pname, df)
    nrow(row) == 0 && error("Parameter $pname not found")
    return row.value[1]
end

const NAT2_VMAX_SLOW = get_param(dili_df, "NAT2_Vmax_slow")   # 3.2
const NAT2_VMAX_FAST = get_param(dili_df, "NAT2_Vmax_fast")   # 8.5
const NAT2_KM        = 85.0
const CYP2E1_VMAX    = get_param(dili_df, "CYP2E1_Vmax_INH")  # 12.5
const CYP2E1_KM      = get_param(dili_df, "CYP2E1_Km_INH")    # 85
const CYP2E1_EMAX_RIF = get_param(dili_df, "CYP2E1_induction_Emax_RIF") # 3.5
const CYP2E1_EMAX_RPT = get_param(dili_df, "CYP2E1_induction_Emax_RPT") # 2.0

const BSEP_IC50_RIF = get_param(dili_df, "BSEP_IC50_RIF")    # 12
const BSEP_IC50_RPT = get_param(dili_df, "BSEP_IC50_RPT")    # 25
const MRP2_IC50_RIF = get_param(dili_df, "MRP2_IC50_RIF")     # 8
const MRP2_IC50_RPT = get_param(dili_df, "MRP2_IC50_RPT")     # 18

const GSH_SYNTHESIS  = get_param(dili_df, "GSH_synthesis_rate")   # 0.35
const GSH_BASELINE   = get_param(dili_df, "GSH_baseline")         # 7.0
const ALT_HALFLIFE   = get_param(dili_df, "ALT_halflife")          # 47

const ULN            = 40.0
const TX_DAYS_HRZE   = 182.0
const TX_DAYS_HPMZ   = 119.0
const N_PATIENTS     = 1000
const FRAC_NAT2_SLOW = 0.60

const KP_LIVER_INH   = 3.0
const INH_MW         = 137.1

# INH metabolism cascade
const K_HYDROLYSIS   = 0.15      # AcINH → AcHz (1/h)
const K_DETOX_ACHZ   = 0.25      # AcHz non-toxic clearance (NAT2-dependent detox)
const K_RM_CLEAR     = 0.3       # RM elimination
const K_RM_GSH       = 0.06      # RM-GSH conjugation

# Oxidative stress
const K_ROS_RM       = 0.5       # RM → ROS production (v3: reduced from 1.2)
const K_ROS_MITO     = 0.3       # mito_dmg → ROS (v3: reduced from 0.5)
const K_ROS_INH      = 3.0       # direct INH → ROS, dominates NAT2 risk (v3: from 0.20)
const K_ROS_CLEAR    = 0.55      # ROS clearance (GSH- and viable-dependent)
const K_NRF2_ACT     = 0.12
const K_NRF2_DECAY   = 0.05
const GSH_NRF2_THRESH = 5.0

# Injury
const K_NEC_ROS      = 0.0005    # ROS-driven necrosis (per hour)
const ROS_NEC_HALF   = 2.0       # Hill function EC50 for ROS necrosis
const NEC_HILL       = 4.0       # steep sigmoidal
const K_NEC_BA       = 0.0001    # bile acid necrosis (v3: reduced, secondary)
const BA_NEC_THRESH  = 3.0       # bile acid threshold
const K_APOPT        = 0.0002    # mitochondrial apoptosis
const MITO_APOPT_THRESH = 2.0

# ALT release: stress-mediated membrane leakage (dominant) + necrotic release
const K_STRESS_ALT   = 0.003     # sublethal stress → ALT leakage (v3: from 0.006)
const ALT_STRESS_GAIN = 300.0    # scaling for stress-ALT (v3: from 350)
const ROS_STRESS_THRESH = 1.5    # v3: buffer zone — moderate ROS doesn't leak ALT
const K_NEC_ALT      = 0.015     # necrosis → ALT release
const ALT_NEC_GAIN   = 2000.0    # scaling for necrotic ALT

# Bile acid dynamics
const K_BA_SYNTH     = 1.0
const K_BA_EFFLUX    = 0.6

# CYP2E1 induction time constants
const CYP2E1_TAU_RIF = 168.0    # 7 days
const CYP2E1_TAU_RPT = 240.0    # 10 days

# Mitochondrial damage
const K_PZA_MITO     = 0.012     # PZA mitochondrial damage
const K_INH_MITO     = 0.05      # direct INH → mito damage (v3: from 0.020, stronger NAT2 effect)
const K_MITO_REPAIR  = 0.05      # mitochondrial repair (v3: from 0.03, prevents accumulation)

println("\nKey parameters:")
@printf("  CYP2E1 induction: RIF %.1f-fold (tau=%.0fd), RPT %.1f-fold (tau=%.0fd)\n",
        CYP2E1_EMAX_RIF, CYP2E1_TAU_RIF/24, CYP2E1_EMAX_RPT, CYP2E1_TAU_RPT/24)
@printf("  BSEP/MRP2 IC50: RIF %.0f/%.0f µM, RPT %.0f/%.0f µM\n",
        BSEP_IC50_RIF, MRP2_IC50_RIF, BSEP_IC50_RPT, MRP2_IC50_RPT)

# ============================================================================
# 2. Analytical PK Forcing Functions
# ============================================================================
struct PKForcing
    dose_mg::Float64
    F::Float64
    ka::Float64
    Vc_base::Float64
    CL_base::Float64
    tau::Float64
    n_lookback::Int
end

const PK_INH_SLOW = PKForcing(300.0, 1.0, 2.5, 30.5, 10.4, 24.0, 12)
const PK_INH_FAST = PKForcing(300.0, 1.0, 2.5, 30.5, 23.0, 24.0, 8)
const PK_RIF      = PKForcing(600.0, 1.0, 2.0, 30.7, 8.5, 24.0, 12)
const PK_RPT      = PKForcing(1200.0, 0.775, 2.0, 41.0, 2.1, 24.0, 4)

function plasma_conc(t::Float64, pk::PKForcing, wt::Float64)
    Vc = pk.Vc_base * (wt / 70.0)
    CL = pk.CL_base * (wt / 70.0)^0.75
    ke = CL / Vc
    ka = pk.ka
    abs(ka - ke) < 1e-10 && (ka += 0.01)
    coeff = pk.dose_mg * pk.F * ka / (Vc * (ka - ke))

    c = 0.0
    dose_num = floor(Int, t / pk.tau)
    d_start = max(0, dose_num - pk.n_lookback + 1)
    for d in d_start:dose_num
        t_since = t - d * pk.tau
        t_since < 0.0 && continue
        c += coeff * (exp(-ke * t_since) - exp(-ka * t_since))
    end
    return max(c, 0.0)
end

function inh_hepatic_uM(t::Float64, pk::PKForcing, wt::Float64)
    return plasma_conc(t, pk, wt) * KP_LIVER_INH / INH_MW * 1000.0
end

function rif_hepatic_uM(t::Float64, pk::PKForcing, wt::Float64)
    c_p = plasma_conc(t, pk, wt)
    mw = pk.dose_mg > 800 ? 877.0 : 823.0
    portal = pk.dose_mg > 800 ? 2.5 : 3.5
    return c_p * portal / mw * 1000.0
end

# ============================================================================
# 3. Patient Parameters
# ============================================================================
struct PatientParams
    nat2_slow::Bool
    nat2_vmax::Float64
    pk_inh::PKForcing
    pk_rif::PKForcing
    cyp2e1_scale::Float64
    weight_kg::Float64
    baseline_alt::Float64
    gsh_scale::Float64
    regen_scale::Float64
    cyp2e1_emax::Float64
    cyp2e1_tau::Float64
    bsep_ic50::Float64
    mrp2_ic50::Float64
    fu_rif::Float64       # v3: free fraction for transporter inhibition (RIF=0.20, RPT=0.023)
    tx_hours::Float64
end

# ============================================================================
# 4. 11-State DILI ODE
# ============================================================================
# [AcINH, AcHz, RM, GSH, ROS, Nrf2, viable, ALT, BA, CYP2E1, mito_dmg]

function dili_ode!(du, u, p::PatientParams, t)
    AcINH    = max(u[1], 0.0)
    AcHz     = max(u[2], 0.0)
    RM       = max(u[3], 0.0)
    GSH      = max(u[4], 0.1)
    ROS      = max(u[5], 0.01)
    Nrf2     = max(u[6], 0.0)
    viable   = clamp(u[7], 0.05, 1.0)
    ALT      = max(u[8], 0.0)
    BA       = max(u[9], 0.01)
    CYP2E1   = max(u[10], 1.0)
    mito_dmg = max(u[11], 0.0)

    # --- Analytical PK forcing ---
    C_inh = inh_hepatic_uM(t, p.pk_inh, p.weight_kg)
    C_rif = rif_hepatic_uM(t, p.pk_rif, p.weight_kg)

    # --- INH metabolism with AcHz branching ---
    v_nat2   = p.nat2_vmax * C_inh / (NAT2_KM + C_inh)
    v_cyp    = CYP2E1_VMAX * p.cyp2e1_scale * CYP2E1 * AcHz / (CYP2E1_KM + AcHz)
    v_detox  = K_DETOX_ACHZ * AcHz

    du[1] = v_nat2 - K_HYDROLYSIS * AcINH
    du[2] = K_HYDROLYSIS * AcINH - v_cyp - v_detox
    du[3] = v_cyp - K_RM_CLEAR * RM - K_RM_GSH * RM * GSH

    # --- GSH: synthesis depends on viable fraction (positive feedback) ---
    gsh_base = GSH_BASELINE * p.gsh_scale
    gsh_synth_eff = GSH_SYNTHESIS * p.gsh_scale * viable * (1.0 + 2.0 * Nrf2)
    du[4] = gsh_synth_eff - K_RM_GSH * RM * GSH - 0.01 * (GSH - gsh_base)

    # --- ROS: direct INH toxicity dominates NAT2 differentiation (v3) ---
    inh_ros = K_ROS_INH * (C_inh / 200.0)
    du[5] = K_ROS_RM * RM + K_ROS_MITO * mito_dmg + inh_ros -
            K_ROS_CLEAR * ROS * (GSH / max(gsh_base, 0.1)) * viable

    # --- Nrf2 adaptive response ---
    du[6] = K_NRF2_ACT * max(0.0, GSH_NRF2_THRESH - GSH) - K_NRF2_DECAY * Nrf2

    # --- Hepatocyte viability: Hill-function necrosis ---
    ros_ratio = (ROS / ROS_NEC_HALF)^NEC_HILL
    nec_ros = K_NEC_ROS * ros_ratio / (1.0 + ros_ratio) * viable
    nec_ba  = K_NEC_BA * max(0.0, BA - BA_NEC_THRESH) * viable
    apopt   = K_APOPT * max(0.0, mito_dmg - MITO_APOPT_THRESH) * viable
    regen   = p.regen_scale * 0.01 * max(0.0, 1.0 - viable) * viable  # v3: 10× faster

    du[7] = -nec_ros - nec_ba - apopt + regen

    # --- ALT: stress leakage (dominant) + necrotic release ---
    stress_alt = K_STRESS_ALT * max(0.0, ROS - ROS_STRESS_THRESH) * viable * ALT_STRESS_GAIN
    nec_alt    = K_NEC_ALT * (nec_ros + nec_ba + apopt) * ALT_NEC_GAIN
    alt_clear  = log(2) / ALT_HALFLIFE
    du[8] = stress_alt + nec_alt - alt_clear * (ALT - p.baseline_alt)

    # --- Bile acid: FREE drug at transporters (v3: protein binding correction) ---
    C_rif_free = C_rif * p.fu_rif
    bsep_act = 1.0 / (1.0 + C_rif_free / p.bsep_ic50)
    mrp2_act = 1.0 / (1.0 + C_rif_free / p.mrp2_ic50)
    du[9] = K_BA_SYNTH - K_BA_EFFLUX * bsep_act * mrp2_act * BA

    # --- CYP2E1 induction (first-order approach to Emax) ---
    du[10] = (p.cyp2e1_emax - CYP2E1) / p.cyp2e1_tau

    # --- Mitochondrial damage: PZA + direct INH (concentration-dependent) ---
    du[11] = K_PZA_MITO + K_INH_MITO * (C_inh / 200.0) - K_MITO_REPAIR * mito_dmg

    nothing
end

# ============================================================================
# 5. Single-Patient Simulation
# ============================================================================
function simulate_patient(pp::PatientParams; save_trajectory::Bool=false)
    gsh_base = GSH_BASELINE * pp.gsh_scale
    u0 = Float64[
        0.0,             # AcINH
        0.0,             # AcHz
        0.0,             # RM
        gsh_base,        # GSH
        1.0,             # ROS (baseline)
        0.0,             # Nrf2
        1.0,             # viable
        pp.baseline_alt, # ALT
        1.0,             # BA (baseline)
        1.0,             # CYP2E1 (uninduced)
        0.0              # mito_dmg
    ]

    tspan = (0.0, pp.tx_hours)
    prob = ODEProblem(dili_ode!, u0, tspan, pp)

    saveat_val = save_trajectory ? 24.0 : 12.0
    sol = solve(prob, Tsit5();
                abstol=1e-8, reltol=1e-6,
                maxiters=500_000,
                save_everystep=false,
                saveat=saveat_val)

    if !(sol.retcode == :Success || string(sol.retcode) == "Success")
        return (peak_ALT=pp.baseline_alt, final_ALT=pp.baseline_alt,
                final_GSH=gsh_base, final_viable=1.0,
                peak_BA=1.0, peak_ROS=1.0, peak_CYP2E1=1.0,
                time_to_peak_alt_days=0.0, trajectory=nothing)
    end

    peak_alt = pp.baseline_alt
    peak_alt_time = 0.0
    peak_ba = 1.0; peak_ros = 1.0; peak_cyp = 1.0

    for i in eachindex(sol.t)
        alt_val = sol[8, i]
        if alt_val > peak_alt
            peak_alt = alt_val
            peak_alt_time = sol.t[i]
        end
        peak_ba  = max(peak_ba, sol[9, i])
        peak_ros = max(peak_ros, sol[5, i])
        peak_cyp = max(peak_cyp, sol[10, i])
    end

    final = sol.u[end]
    traj = nothing
    if save_trajectory
        traj = DataFrame(
            time_days = sol.t ./ 24.0,
            ALT       = [sol[8, i] for i in eachindex(sol.t)],
            GSH       = [sol[4, i] for i in eachindex(sol.t)],
            ROS       = [sol[5, i] for i in eachindex(sol.t)],
            viable    = [sol[7, i] for i in eachindex(sol.t)],
            bile_acid = [sol[9, i] for i in eachindex(sol.t)],
            CYP2E1    = [sol[10, i] for i in eachindex(sol.t)]
        )
    end

    return (peak_ALT=peak_alt, final_ALT=final[8],
            final_GSH=final[4], final_viable=final[7],
            peak_BA=peak_ba, peak_ROS=peak_ros, peak_CYP2E1=peak_cyp,
            time_to_peak_alt_days=peak_alt_time / 24.0,
            trajectory=traj)
end

# ============================================================================
# 6. Population Simulation
# ============================================================================
println("\n" * "=" ^ 70)
println("Running DILI PBPK: $N_PATIENTS patients × 2 regimens")
println("=" ^ 70)

Random.seed!(42)

nat2_status   = [rand() < FRAC_NAT2_SLOW for _ in 1:N_PATIENTS]
cyp2e1_scales = [exp(randn() * 0.40) for _ in 1:N_PATIENTS]    # 40% CV
weights       = [clamp(70.0 + randn() * 12.0, 40.0, 120.0) for _ in 1:N_PATIENTS]
baseline_alts = [max(8.0, exp(log(22.0) + randn() * 0.35)) for _ in 1:N_PATIENTS]
gsh_scales    = [exp(randn() * 0.30) for _ in 1:N_PATIENTS]    # 30% CV
regen_scales  = [exp(randn() * 0.20) for _ in 1:N_PATIENTS]

results_all = DataFrame(
    patient_id=Int[], regimen=String[], nat2_slow=Bool[],
    cyp2e1_scale=Float64[], weight_kg=Float64[], baseline_alt=Float64[],
    gsh_scale=Float64[], regen_scale=Float64[],
    peak_ALT=Float64[], final_ALT=Float64[], final_GSH=Float64[],
    final_viable=Float64[], peak_BA=Float64[], peak_ROS=Float64[],
    peak_CYP2E1=Float64[], time_to_peak_alt_days=Float64[])

const FU_RIF = 0.20    # rifampicin free fraction
const FU_RPT = 0.023   # rifapentine free fraction (97.7% bound)

regimen_configs = [
    ("HRZE", TX_DAYS_HRZE, PK_RIF, CYP2E1_EMAX_RIF, CYP2E1_TAU_RIF, BSEP_IC50_RIF, MRP2_IC50_RIF, FU_RIF),
    ("HPMZ", TX_DAYS_HPMZ, PK_RPT, CYP2E1_EMAX_RPT, CYP2E1_TAU_RPT, BSEP_IC50_RPT, MRP2_IC50_RPT, FU_RPT),
]

for (reg_name, tx_days, pk_rif, cyp_emax, cyp_tau, bsep_ic50, mrp2_ic50, fu_rif) in regimen_configs
    println("\n  Simulating $reg_name ($N_PATIENTS patients, $(Int(tx_days)) days)...")
    tx_hours = tx_days * 24.0
    n_done = Threads.Atomic{Int}(0)
    patient_results = Vector{Any}(undef, N_PATIENTS)

    Threads.@threads for i in 1:N_PATIENTS
        pk_inh = nat2_status[i] ? PK_INH_SLOW : PK_INH_FAST
        pp = PatientParams(
            nat2_status[i],
            nat2_status[i] ? NAT2_VMAX_SLOW : NAT2_VMAX_FAST,
            pk_inh, pk_rif,
            cyp2e1_scales[i], weights[i], baseline_alts[i],
            gsh_scales[i], regen_scales[i],
            cyp_emax, cyp_tau, bsep_ic50, mrp2_ic50, fu_rif, tx_hours)

        patient_results[i] = simulate_patient(pp; save_trajectory=false)

        n = Threads.atomic_add!(n_done, 1) + 1
        n % 250 == 0 && @printf("    Progress: %d/%d\n", n, N_PATIENTS)
    end

    for i in 1:N_PATIENTS
        res = patient_results[i]
        push!(results_all, (
            patient_id=i, regimen=reg_name,
            nat2_slow=nat2_status[i],
            cyp2e1_scale=cyp2e1_scales[i],
            weight_kg=weights[i],
            baseline_alt=baseline_alts[i],
            gsh_scale=gsh_scales[i],
            regen_scale=regen_scales[i],
            peak_ALT=res.peak_ALT, final_ALT=res.final_ALT,
            final_GSH=res.final_GSH, final_viable=res.final_viable,
            peak_BA=res.peak_BA, peak_ROS=res.peak_ROS,
            peak_CYP2E1=res.peak_CYP2E1,
            time_to_peak_alt_days=res.time_to_peak_alt_days))
    end
    println("    Done.")
end

CSV.write(joinpath(RESULTS_DIR, "dili_pbpk_patients.csv"), results_all)
println("\nSaved: results/simulations/dili_pbpk_patients.csv")

# ============================================================================
# 7. Trajectory Extraction (10 representative patients)
# ============================================================================
println("\nExtracting representative trajectories...")
all_trajectories = DataFrame()

for reg_name in ["HRZE", "HPMZ"]
    sub = results_all[results_all.regimen .== reg_name, :]
    sorted_idx = sortperm(sub.peak_ALT)

    selections = [
        ("median", sorted_idx[div(length(sorted_idx), 2)]),
        ("P75",    sorted_idx[round(Int, 0.75 * length(sorted_idx))]),
        ("P90",    sorted_idx[round(Int, 0.90 * length(sorted_idx))]),
        ("P95",    sorted_idx[round(Int, 0.95 * length(sorted_idx))]),
        ("max",    sorted_idx[end]),
    ]

    pk_rif_cfg = reg_name == "HRZE" ? PK_RIF : PK_RPT
    cyp_emax   = reg_name == "HRZE" ? CYP2E1_EMAX_RIF : CYP2E1_EMAX_RPT
    cyp_tau    = reg_name == "HRZE" ? CYP2E1_TAU_RIF : CYP2E1_TAU_RPT
    bsep_ic50  = reg_name == "HRZE" ? BSEP_IC50_RIF : BSEP_IC50_RPT
    mrp2_ic50  = reg_name == "HRZE" ? MRP2_IC50_RIF : MRP2_IC50_RPT
    fu_rif_cfg = reg_name == "HRZE" ? FU_RIF : FU_RPT
    tx_hours   = reg_name == "HRZE" ? TX_DAYS_HRZE * 24.0 : TX_DAYS_HPMZ * 24.0

    for (label, idx) in selections
        row = sub[idx, :]
        pk_inh = row.nat2_slow ? PK_INH_SLOW : PK_INH_FAST

        pp = PatientParams(
            row.nat2_slow,
            row.nat2_slow ? NAT2_VMAX_SLOW : NAT2_VMAX_FAST,
            pk_inh, pk_rif_cfg,
            row.cyp2e1_scale, row.weight_kg, row.baseline_alt,
            row.gsh_scale, row.regen_scale,
            cyp_emax, cyp_tau, bsep_ic50, mrp2_ic50, fu_rif_cfg, tx_hours)

        res = simulate_patient(pp; save_trajectory=true)
        if res.trajectory !== nothing
            traj = copy(res.trajectory)
            traj[!, :patient_id] .= row.patient_id
            traj[!, :regimen] .= reg_name
            traj[!, :percentile] .= label
            append!(all_trajectories, traj; cols=:union)
        end
    end
end

CSV.write(joinpath(RESULTS_DIR, "dili_trajectories.csv"), all_trajectories)
println("Saved: results/simulations/dili_trajectories.csv")

# ============================================================================
# 8. Analysis and Reporting
# ============================================================================
println("\n" * "=" ^ 70)
println("DILI PBPK RISK COMPARISON: HPMZ vs HRZE")
println("=" ^ 70)

function dili_summary(df, reg)
    sub = df[df.regimen .== reg, :]
    n = nrow(sub)
    pa = sub.peak_ALT
    return (
        regimen=reg, n=n,
        median_peak=median(pa), mean_peak=mean(pa),
        p90_peak=quantile(pa, 0.90), p95_peak=quantile(pa, 0.95),
        max_peak=maximum(pa),
        frac_3xULN  = count(x -> x > 3*ULN, pa) / n,
        frac_5xULN  = count(x -> x > 5*ULN, pa) / n,
        frac_10xULN = count(x -> x > 10*ULN, pa) / n,
        median_gsh  = median(sub.final_GSH),
        median_viable = median(sub.final_viable),
        median_ttpeak = median(sub.time_to_peak_alt_days),
    )
end

hrze_s = dili_summary(results_all, "HRZE")
hpmz_s = dili_summary(results_all, "HPMZ")

println("\n  Peak ALT Distribution (U/L):")
println("  " * "-"^70)
@printf("  %-8s  %8s  %8s  %8s  %8s  %8s\n", "Regimen", "Median", "Mean", "P90", "P95", "Max")
println("  " * "-"^70)
for s in [hrze_s, hpmz_s]
    @printf("  %-8s  %8.1f  %8.1f  %8.1f  %8.1f  %8.1f\n",
            s.regimen, s.median_peak, s.mean_peak, s.p90_peak, s.p95_peak, s.max_peak)
end

println("\n  DILI Incidence (% of patients):")
println("  " * "-"^55)
@printf("  %-8s  %10s  %10s  %10s\n", "Regimen", ">3×ULN", ">5×ULN", ">10×ULN")
println("  " * "-"^55)
for s in [hrze_s, hpmz_s]
    @printf("  %-8s  %9.1f%%  %9.1f%%  %9.1f%%\n",
            s.regimen, s.frac_3xULN*100, s.frac_5xULN*100, s.frac_10xULN*100)
end

println("\n  Time to peak ALT (median, days):")
for s in [hrze_s, hpmz_s]
    @printf("  %-8s  %.1f days\n", s.regimen, s.median_ttpeak)
end
println("\n  Clinical reference (Saukkonen 2006): HRZE ALT>3×ULN = 5-10%, ALT>5×ULN = 2-3%")

println("\n  NAT2-Stratified DILI Incidence:")
println("  " * "-"^65)
@printf("  %-8s  %-12s  %10s  %10s  %10s\n", "Regimen", "NAT2", "Median ALT", ">3×ULN", ">5×ULN")
println("  " * "-"^65)
for reg in ["HRZE", "HPMZ"]
    for (status, label) in [(true, "slow"), (false, "fast")]
        sub = results_all[(results_all.regimen .== reg) .& (results_all.nat2_slow .== status), :]
        n = nrow(sub)
        n == 0 && continue
        med = median(sub.peak_ALT)
        f3 = count(x -> x > 3*ULN, sub.peak_ALT) / n
        f5 = count(x -> x > 5*ULN, sub.peak_ALT) / n
        @printf("  %-8s  %-12s  %8.1f    %8.1f%%  %8.1f%%\n", reg, label, med, f3*100, f5*100)
    end
end

println("\n  CYP2E1 Induction (median peak fold):")
for reg in ["HRZE", "HPMZ"]
    sub = results_all[results_all.regimen .== reg, :]
    @printf("  %-8s  %.2f-fold\n", reg, median(sub.peak_CYP2E1))
end

println("\n  Bile Acid (median peak, baseline=1.0):")
for reg in ["HRZE", "HPMZ"]
    sub = results_all[results_all.regimen .== reg, :]
    @printf("  %-8s  %.2f\n", reg, median(sub.peak_BA))
end

# ============================================================================
# 9. Save Summary CSVs
# ============================================================================
summary_df = DataFrame(metric=String[], HRZE=Float64[], HPMZ=Float64[])
push!(summary_df, ("median_peak_ALT", hrze_s.median_peak, hpmz_s.median_peak))
push!(summary_df, ("mean_peak_ALT", hrze_s.mean_peak, hpmz_s.mean_peak))
push!(summary_df, ("P90_peak_ALT", hrze_s.p90_peak, hpmz_s.p90_peak))
push!(summary_df, ("P95_peak_ALT", hrze_s.p95_peak, hpmz_s.p95_peak))
push!(summary_df, ("frac_3xULN", hrze_s.frac_3xULN, hpmz_s.frac_3xULN))
push!(summary_df, ("frac_5xULN", hrze_s.frac_5xULN, hpmz_s.frac_5xULN))
push!(summary_df, ("frac_10xULN", hrze_s.frac_10xULN, hpmz_s.frac_10xULN))
push!(summary_df, ("median_final_GSH", hrze_s.median_gsh, hpmz_s.median_gsh))
push!(summary_df, ("median_viable_fraction", hrze_s.median_viable, hpmz_s.median_viable))
push!(summary_df, ("median_time_to_peak_days", hrze_s.median_ttpeak, hpmz_s.median_ttpeak))

CSV.write(joinpath(RESULTS_DIR, "dili_pbpk_summary.csv"), summary_df)
CSV.write(joinpath(RESULTS_DIR, "dili_summary.csv"), summary_df)
println("\nSaved: dili_pbpk_summary.csv, dili_summary.csv")

compat_df = DataFrame(
    patient_id=results_all.patient_id, regimen=results_all.regimen,
    nat2_slow=results_all.nat2_slow, cyp2e1_scale=results_all.cyp2e1_scale,
    peak_ALT=results_all.peak_ALT, final_ALT=results_all.final_ALT,
    final_GSH=results_all.final_GSH, viable_fraction=results_all.final_viable,
    bile_acid=results_all.peak_BA)
CSV.write(joinpath(RESULTS_DIR, "dili_analysis.csv"), compat_df)
println("Saved: dili_analysis.csv (backward-compatible)")

println("\n" * "=" ^ 70)
println("Script 05 complete.")
println("=" ^ 70)
