"""
Script 05: DILI Risk Assessment — HPMZ vs HRZE.

Compares drug-induced liver injury risk using a mechanistic cascade:
  INH metabolism (NAT2 → CYP2E1) → reactive metabolites → GSH depletion →
  oxidative stress → hepatocyte necrosis → ALT elevation.
  + Bile acid transport inhibition (BSEP/MRP2) by rifamycins.

Key hypothesis: HPMZ has lower DILI risk because:
  1. RPT induces CYP2E1 less (2.0× vs RIF 3.5×) → fewer reactive INH metabolites
  2. RPT inhibits BSEP/MRP2 less (higher IC50) → less cholestatic injury
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "dili", "reactive_metabolites.jl"))
include(joinpath(@__DIR__, "..", "src", "dili", "oxidative_stress.jl"))
include(joinpath(@__DIR__, "..", "src", "dili", "bile_acid_transport.jl"))
include(joinpath(@__DIR__, "..", "src", "dili", "hepatocyte_viability.jl"))
using .ReactiveMetabolites, .OxidativeStress, .BileAcidTransport, .HepatocyteViability

using DifferentialEquations, CSV, DataFrames, Printf, Random, Statistics

println("=" ^ 70)
println("Script 05: DILI Risk Assessment — HPMZ vs HRZE")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Parameters from dili_params.csv and literature
# ============================================================================
dili_df = CSV.read(joinpath(ROOT, "data", "parameters", "dili_params.csv"), DataFrame)
function get_param(df, param_name)
    row = filter(r -> r.parameter == param_name, df)
    nrow(row) == 0 && error("Parameter $param_name not found in dili_params.csv")
    return row.value[1]
end

# INH metabolism
const NAT2_KM        = 85.0   # µM
const NAT2_VMAX_SLOW = get_param(dili_df, "NAT2_Vmax_slow")   # 3.2 nmol/min/mg
const NAT2_VMAX_FAST = get_param(dili_df, "NAT2_Vmax_fast")   # 8.5 nmol/min/mg
const CYP2E1_VMAX    = get_param(dili_df, "CYP2E1_Vmax_INH")  # 12.5 nmol/min/mg
const CYP2E1_KM      = get_param(dili_df, "CYP2E1_Km_INH")    # 85 µM

# CYP2E1 induction by rifamycins
const CYP2E1_INDUCTION_RIF = get_param(dili_df, "CYP2E1_induction_Emax_RIF")  # 3.5-fold
const CYP2E1_INDUCTION_RPT = get_param(dili_df, "CYP2E1_induction_Emax_RPT")  # 2.0-fold

# Bile acid transport
const BSEP_IC50_RIF = get_param(dili_df, "BSEP_IC50_RIF")   # 12 µM
const BSEP_IC50_RPT = get_param(dili_df, "BSEP_IC50_RPT")   # 25 µM
const MRP2_IC50_RIF = get_param(dili_df, "MRP2_IC50_RIF")    # 8 µM
const MRP2_IC50_RPT = get_param(dili_df, "MRP2_IC50_RPT")    # 18 µM

# Oxidative stress
const GSH_SYNTHESIS  = get_param(dili_df, "GSH_synthesis_rate")   # 0.35 mM/h
const GSH_BASELINE   = get_param(dili_df, "GSH_baseline")         # 7.0 mM
const GSH_THRESHOLD  = get_param(dili_df, "GSH_depletion_threshold") # 3.5 mM
const INH_MITO_STRESS = get_param(dili_df, "INH_mitochondrial_stress")  # 3.0-fold
const PZA_MITO_STRESS = get_param(dili_df, "PZA_mitochondrial_stress")  # 2.5-fold

# ALT / hepatocyte
const ALT_BASELINE     = get_param(dili_df, "ALT_baseline")         # 25 U/L
const ALT_HALFLIFE     = get_param(dili_df, "ALT_halflife")          # 47 h
const ALT_RELEASE_RATE = get_param(dili_df, "ALT_release_rate")      # 0.015 fraction/h
const HEPT_REGEN       = get_param(dili_df, "hepatocyte_regeneration_rate") # 0.02 fraction/day

# Rifamycin portal vein concentrations (µM, total drug)
const C_PORTAL_RIF = 12.0   # ~10 µg/mL × MW≈823
const C_PORTAL_RPT = 18.0   # ~16 µg/mL × MW≈877

# INH Cmax (µM) — dose 300 mg, MW 137.1, ka=2.5/h, Vc≈30.5 L
# Cmax_slow ≈ Dose×ka/(Vc×(ka-ke)) ≈ 8 µg/mL ≈ 58 µM
# Cmax_fast ≈ 4 µg/mL ≈ 29 µM (higher CL)
const INH_CMAX_SLOW = 58.0  # µM
const INH_CMAX_FAST = 29.0  # µM

# Population parameters
const N_PATIENTS = 1000
const FRAC_SLOW  = 0.60   # NAT2 slow acetylator frequency
const ULN        = 40.0   # upper limit of normal ALT (U/L)
const TX_DAYS_HRZE = 182.0
const TX_DAYS_HPMZ = 119.0

println("\nKey parameters:")
@printf("  CYP2E1 induction: RIF %.1f-fold,  RPT %.1f-fold\n", CYP2E1_INDUCTION_RIF, CYP2E1_INDUCTION_RPT)
@printf("  BSEP IC50:        RIF %.0f µM,     RPT %.0f µM\n", BSEP_IC50_RIF, BSEP_IC50_RPT)
@printf("  MRP2 IC50:        RIF %.0f µM,     RPT %.0f µM\n", MRP2_IC50_RIF, MRP2_IC50_RPT)
@printf("  NAT2 slow/fast:   %.0f%%/%.0f%%\n", FRAC_SLOW*100, (1-FRAC_SLOW)*100)

# ============================================================================
# 2. Coupled DILI ODE
# ============================================================================
# State vector [9]:
#   u[1] = INH (µM)
#   u[2] = AcINH (µM) — acetylisoniazid
#   u[3] = AcHz (µM)  — acetylhydrazine
#   u[4] = reactive metabolite (µM)
#   u[5] = GSH (mM)
#   u[6] = ROS (relative)
#   u[7] = Nrf2 (relative)
#   u[8] = viable hepatocyte fraction
#   u[9] = ALT plasma (U/L)

function dili_ode!(du, u, p, t)
    INH_conc, AcINH, AcHz, reactive, GSH, ROS, Nrf2, viable, ALT = u
    nat2_vmax, cyp2e1_vmax_eff, hydrolysis_rate, reactive_clearance,
        gsh_synth, gsh_baseline, gsh_deplete_thresh,
        ros_clearance, nrf2_ec50, rm_gsh_rate,
        mito_ros, bile_acid_level,
        necrosis_ros, necrosis_bile, apoptosis_mito,
        alt_release, alt_clearance, alt_baseline, regen_rate = p

    INH_conc = max(INH_conc, 0.0)
    AcINH    = max(AcINH, 0.0)
    AcHz     = max(AcHz, 0.0)
    reactive = max(reactive, 0.0)
    GSH      = max(GSH, 0.0)
    ROS      = max(ROS, 0.0)
    Nrf2     = max(Nrf2, 0.0)
    viable   = clamp(viable, 0.01, 1.0)
    ALT      = max(ALT, 0.0)

    # --- INH metabolism ---
    v_nat2   = nat2_vmax * INH_conc / (NAT2_KM + INH_conc)
    v_hydrol = hydrolysis_rate * AcINH
    v_cyp    = cyp2e1_vmax_eff * AcHz / (CYP2E1_KM + AcHz)

    du[1] = -v_nat2
    du[2] = v_nat2 - v_hydrol
    du[3] = v_hydrol - v_cyp
    du[4] = v_cyp - reactive_clearance * reactive

    # --- Oxidative stress ---
    gsh_conjugation   = rm_gsh_rate * reactive * GSH
    nrf2_upregulation = 1.0 + 2.0 * Nrf2
    du[5] = gsh_synth * nrf2_upregulation - gsh_conjugation -
            0.01 * (GSH - gsh_baseline)

    du[6] = mito_ros + reactive * 0.5 -
            ros_clearance * ROS * (GSH / max(gsh_baseline, 0.1))

    du[7] = max(0.0, (nrf2_ec50 - GSH)) * 0.1 - 0.05 * Nrf2

    # --- Hepatocyte viability ---
    necrosis  = necrosis_ros * max(0.0, ROS - 1.5) * viable +
                necrosis_bile * max(0.0, bile_acid_level - 50.0) * viable
    apoptosis = apoptosis_mito * max(0.0, mito_ros - 2.0) * viable
    regen     = regen_rate * (1.0 - viable)

    du[8] = -necrosis - apoptosis + regen

    # --- ALT release ---
    injury_flux = (necrosis + apoptosis)
    du[9] = alt_release * injury_flux * 1000.0 -
            alt_clearance * (ALT - alt_baseline)

    nothing
end

# ============================================================================
# 3. Single-patient DILI simulation
# ============================================================================
function simulate_dili_patient(;
        nat2_slow::Bool,
        cyp2e1_scale::Float64,
        regimen::Symbol,
        tx_days::Float64)

    nat2_vmax = nat2_slow ? NAT2_VMAX_SLOW : NAT2_VMAX_FAST
    inh_cmax  = nat2_slow ? INH_CMAX_SLOW  : INH_CMAX_FAST

    cyp2e1_induction = regimen == :HRZE ? CYP2E1_INDUCTION_RIF : CYP2E1_INDUCTION_RPT
    cyp2e1_vmax_eff  = CYP2E1_VMAX * cyp2e1_induction * cyp2e1_scale

    bsep_ic50 = regimen == :HRZE ? BSEP_IC50_RIF : BSEP_IC50_RPT
    mrp2_ic50 = regimen == :HRZE ? MRP2_IC50_RIF : MRP2_IC50_RPT
    c_portal  = regimen == :HRZE ? C_PORTAL_RIF  : C_PORTAL_RPT

    bsep_frac = 1.0 / (1.0 + c_portal / bsep_ic50)
    mrp2_frac = 1.0 / (1.0 + c_portal / mrp2_ic50)
    bile_synthesis_rate = 100.0  # relative
    efflux = (bsep_frac + mrp2_frac) * bile_synthesis_rate
    bile_acid_level = max(0.0, bile_synthesis_rate - efflux) * 24.0 +
                      30.0 * (2.0 - bsep_frac - mrp2_frac)

    mito_ros = INH_MITO_STRESS + PZA_MITO_STRESS - 1.0

    hydrolysis_rate    = 0.15      # AcINH → AcHz (1/h)
    reactive_clearance = 0.5       # reactive metabolite elimination (1/h)
    ros_clearance      = 0.8       # ROS clearance (1/h)
    nrf2_ec50          = 5.0       # GSH level triggering Nrf2
    rm_gsh_rate        = 0.02      # reactive-GSH conjugation rate
    necrosis_ros       = 0.001     # ROS-driven necrosis
    necrosis_bile      = 0.0005    # bile acid-driven necrosis
    apoptosis_mito     = 0.0008    # mitochondrial apoptosis
    alt_clearance      = log(2) / ALT_HALFLIFE
    regen_rate_h       = HEPT_REGEN / 24.0

    params = (nat2_vmax, cyp2e1_vmax_eff, hydrolysis_rate, reactive_clearance,
              GSH_SYNTHESIS, GSH_BASELINE, GSH_THRESHOLD,
              ros_clearance, nrf2_ec50, rm_gsh_rate,
              mito_ros, bile_acid_level,
              necrosis_ros, necrosis_bile, apoptosis_mito,
              ALT_RELEASE_RATE, alt_clearance, ALT_BASELINE, regen_rate_h)

    u0 = [inh_cmax, 0.0, 0.0, 0.0,
          GSH_BASELINE, 1.0, 0.0,
          1.0, ALT_BASELINE]

    # Simulate repeated daily dosing: run 24h cycles for n_cycles days,
    # carrying GSH/ROS/Nrf2/viable/ALT state forward and resetting INH bolus
    n_cycles = min(Int(ceil(tx_days / 7.0)), 26)  # sample weekly for speed
    cycle_tspan = (0.0, 24.0 * 7.0)  # 7-day blocks
    peak_alt = ALT_BASELINE
    state = copy(u0)

    for cycle in 1:n_cycles
        state[1] = inh_cmax  # daily INH dose (re-dose at each cycle start)

        prob = ODEProblem(dili_ode!, state, cycle_tspan, params)
        sol = solve(prob, Tsit5(); abstol=1e-8, reltol=1e-6,
                    maxiters=50_000, save_everystep=false,
                    saveat=1.0)  # hourly saves within block

        for i in eachindex(sol.t)
            alt_val = sol[9, i]
            peak_alt = max(peak_alt, alt_val)
        end

        state = copy(sol.u[end])
        state[1] = max(state[1], 0.0)
        state[5] = max(state[5], 0.1)
        state[6] = max(state[6], 0.0)
        state[7] = max(state[7], 0.0)
        state[8] = clamp(state[8], 0.01, 1.0)
        state[9] = max(state[9], 0.0)
    end

    final_alt   = state[9]
    final_gsh   = state[5]
    final_viable = state[8]

    return (peak_ALT=peak_alt, final_ALT=final_alt,
            final_GSH=final_gsh, viable_fraction=final_viable,
            bile_acid=bile_acid_level)
end

# ============================================================================
# 4. Population simulation
# ============================================================================
println("\n" * "=" ^ 70)
println("Running DILI simulations: $N_PATIENTS patients × 2 regimens")
println("=" ^ 70)

Random.seed!(42)

nat2_status   = [rand() < FRAC_SLOW for _ in 1:N_PATIENTS]
cyp2e1_scales = [exp(randn() * 0.3) for _ in 1:N_PATIENTS]  # ~30% CV

results = DataFrame(
    patient_id=Int[], regimen=String[], nat2_slow=Bool[],
    cyp2e1_scale=Float64[], peak_ALT=Float64[], final_ALT=Float64[],
    final_GSH=Float64[], viable_fraction=Float64[], bile_acid=Float64[])

for (reg_sym, reg_name, tx_days) in [(:HRZE, "HRZE", TX_DAYS_HRZE),
                                      (:HPMZ, "HPMZ", TX_DAYS_HPMZ)]
    println("\n  Simulating $reg_name ($N_PATIENTS patients)...")
    n_done = Threads.Atomic{Int}(0)

    patient_results = Vector{Any}(undef, N_PATIENTS)

    Threads.@threads for i in 1:N_PATIENTS
        res = simulate_dili_patient(
            nat2_slow=nat2_status[i],
            cyp2e1_scale=cyp2e1_scales[i],
            regimen=reg_sym,
            tx_days=tx_days)
        patient_results[i] = res

        n = Threads.atomic_add!(n_done, 1) + 1
        if n % 250 == 0
            @printf("    Progress: %d/%d\n", n, N_PATIENTS)
        end
    end

    for i in 1:N_PATIENTS
        res = patient_results[i]
        push!(results, (
            patient_id=i, regimen=reg_name, nat2_slow=nat2_status[i],
            cyp2e1_scale=cyp2e1_scales[i],
            peak_ALT=res.peak_ALT, final_ALT=res.final_ALT,
            final_GSH=res.final_GSH, viable_fraction=res.viable_fraction,
            bile_acid=res.bile_acid))
    end
    println("    Done.")
end

CSV.write(joinpath(ROOT, "results", "simulations", "dili_analysis.csv"), results)
println("\nSaved: results/simulations/dili_analysis.csv")

# ============================================================================
# 5. Analysis and reporting
# ============================================================================
println("\n" * "=" ^ 70)
println("DILI RISK COMPARISON: HPMZ vs HRZE")
println("=" ^ 70)

function dili_summary(df, regimen_name)
    sub = df[df.regimen .== regimen_name, :]
    n = nrow(sub)
    peak_alts = sub.peak_ALT
    return (
        regimen  = regimen_name,
        n        = n,
        median_peak_alt = median(peak_alts),
        mean_peak_alt   = mean(peak_alts),
        p90_peak_alt    = quantile(peak_alts, 0.90),
        p95_peak_alt    = quantile(peak_alts, 0.95),
        max_peak_alt    = maximum(peak_alts),
        frac_3xULN  = count(x -> x > 3 * ULN, peak_alts) / n,
        frac_5xULN  = count(x -> x > 5 * ULN, peak_alts) / n,
        frac_10xULN = count(x -> x > 10 * ULN, peak_alts) / n,
        median_gsh  = median(sub.final_GSH),
        median_viable = median(sub.viable_fraction),
    )
end

hrze_s = dili_summary(results, "HRZE")
hpmz_s = dili_summary(results, "HPMZ")

println("\n  Peak ALT (U/L):")
println("  " * "-"^60)
@printf("  %-12s  %-10s  %-10s  %-10s  %-10s\n",
        "Regimen", "Median", "Mean", "P90", "P95")
println("  " * "-"^60)
for s in [hrze_s, hpmz_s]
    @printf("  %-12s  %8.1f  %8.1f  %8.1f  %8.1f\n",
            s.regimen, s.median_peak_alt, s.mean_peak_alt,
            s.p90_peak_alt, s.p95_peak_alt)
end

println("\n  DILI incidence (fraction of patients):")
println("  " * "-"^55)
@printf("  %-12s  %10s  %10s  %10s\n",
        "Regimen", ">3×ULN", ">5×ULN", ">10×ULN")
println("  " * "-"^55)
for s in [hrze_s, hpmz_s]
    @printf("  %-12s  %9.1f%%  %9.1f%%  %9.1f%%\n",
            s.regimen, s.frac_3xULN*100, s.frac_5xULN*100, s.frac_10xULN*100)
end

println("\n  Hepatocyte and GSH status at end of treatment:")
println("  " * "-"^50)
@printf("  %-12s  %-15s  %-15s\n", "Regimen", "Median GSH (mM)", "Median viable")
println("  " * "-"^50)
for s in [hrze_s, hpmz_s]
    @printf("  %-12s  %12.2f     %12.3f\n",
            s.regimen, s.median_gsh, s.median_viable)
end

# NAT2 stratified analysis
println("\n  NAT2-stratified peak ALT:")
println("  " * "-"^60)
@printf("  %-12s  %-12s  %-15s  %-15s\n",
        "Regimen", "NAT2", "Median ALT", ">3×ULN")
println("  " * "-"^60)
for reg in ["HRZE", "HPMZ"]
    for (status, label) in [(true, "slow"), (false, "fast")]
        sub = results[(results.regimen .== reg) .& (results.nat2_slow .== status), :]
        n = nrow(sub)
        n == 0 && continue
        med = median(sub.peak_ALT)
        frac3 = count(x -> x > 3 * ULN, sub.peak_ALT) / n
        @printf("  %-12s  %-12s  %12.1f    %12.1f%%\n",
                reg, label, med, frac3 * 100)
    end
end

# Bile acid comparison
println("\n  Bile acid accumulation (steady-state estimate):")
println("  " * "-"^50)
for reg in ["HRZE", "HPMZ"]
    sub = results[results.regimen .== reg, :]
    ba = median(sub.bile_acid)
    @printf("  %-12s  median bile acid level = %.1f (relative)\n", reg, ba)
end

# ============================================================================
# 6. Mechanism decomposition
# ============================================================================
println("\n" * "=" ^ 70)
println("MECHANISM DECOMPOSITION")
println("=" ^ 70)

bsep_frac_rif = 1.0 / (1.0 + C_PORTAL_RIF / BSEP_IC50_RIF)
bsep_frac_rpt = 1.0 / (1.0 + C_PORTAL_RPT / BSEP_IC50_RPT)
mrp2_frac_rif = 1.0 / (1.0 + C_PORTAL_RIF / MRP2_IC50_RIF)
mrp2_frac_rpt = 1.0 / (1.0 + C_PORTAL_RPT / MRP2_IC50_RPT)

println("\n  Transporter inhibition at portal vein concentrations:")
@printf("    BSEP activity: RIF → %.0f%%,  RPT → %.0f%%  (100%% = uninhibited)\n",
        bsep_frac_rif * 100, bsep_frac_rpt * 100)
@printf("    MRP2 activity: RIF → %.0f%%,  RPT → %.0f%%\n",
        mrp2_frac_rif * 100, mrp2_frac_rpt * 100)

println("\n  CYP2E1 induction (drives INH → reactive metabolites):")
@printf("    HRZE (RIF):  %.1f-fold CYP2E1 induction\n", CYP2E1_INDUCTION_RIF)
@printf("    HPMZ (RPT):  %.1f-fold CYP2E1 induction\n", CYP2E1_INDUCTION_RPT)
@printf("    Reactive metabolite production ratio: HPMZ/HRZE ≈ %.1f%%\n",
        CYP2E1_INDUCTION_RPT / CYP2E1_INDUCTION_RIF * 100)

# Save summary
summary_df = DataFrame(
    metric=String[], HRZE=Float64[], HPMZ=Float64[])
push!(summary_df, ("median_peak_ALT", hrze_s.median_peak_alt, hpmz_s.median_peak_alt))
push!(summary_df, ("mean_peak_ALT", hrze_s.mean_peak_alt, hpmz_s.mean_peak_alt))
push!(summary_df, ("P90_peak_ALT", hrze_s.p90_peak_alt, hpmz_s.p90_peak_alt))
push!(summary_df, ("P95_peak_ALT", hrze_s.p95_peak_alt, hpmz_s.p95_peak_alt))
push!(summary_df, ("frac_3xULN", hrze_s.frac_3xULN, hpmz_s.frac_3xULN))
push!(summary_df, ("frac_5xULN", hrze_s.frac_5xULN, hpmz_s.frac_5xULN))
push!(summary_df, ("frac_10xULN", hrze_s.frac_10xULN, hpmz_s.frac_10xULN))
push!(summary_df, ("median_final_GSH", hrze_s.median_gsh, hpmz_s.median_gsh))
push!(summary_df, ("median_viable_fraction", hrze_s.median_viable, hpmz_s.median_viable))

CSV.write(joinpath(ROOT, "results", "simulations", "dili_summary.csv"), summary_df)
println("\nSaved: results/simulations/dili_summary.csv")

println("\n" * "=" ^ 70)
println("Script 05 complete.")
println("=" ^ 70)
