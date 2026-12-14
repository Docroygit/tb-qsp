"""
Script 07c v9d: Dormant-only B_effective model.

Key insight from v9c: Standard ODE gives HRZE B_total_12mo ≈ 221 CFU (latent TB
equilibrium, net decay -0.0013/day). This drowns out the dormant signal for 4-month
arms (HPMZ dormant ≈ 494), collapsing the micro ratio to ~1.01. Fix: B_effective
= N_dormant_eot only. ODE bacteria at 12mo are at immune-contained latent equilibrium
(not relapse risk). Relapse comes exclusively from NRP-2 sanctuary site persisters.

Dormant biology: NRP-2 persisters in avascular caseum sanctuary sites where
drug penetration ≈ 0 (assumed; context: Dartois & Barry 2013). Cleared by immune surveillance
(k_immune_dorm) + partial drug reach (f_drug_dorm × k_persist). Longer treatment
→ more clearance → less relapse. Better persister drugs → more clearance.

Data-derived P_NON_MICRO (Chang et al. 2024): HRZE=11.5%, HPMZ=9.8%, HPZ=8.2%
Target P_MICRO (Chang 2024): HRZE=3.1%, HPMZ=5.7%, HPZ=9.6%
External validation: REMoxTB (Gillespie et al. 2014), per-protocol relapse after
culture conversion, compared within trial: control 2HRZE/4HR 12/510, isoniazid arm
2HRZM/2HRM 46/514, ethambutol arm 2EMRZ/2MR 64/524. REMoxTB is not used for
calibration; the model's relapse ratios (arm / HRZE) are compared with the observed
ratios (section 9; results/simulations/remox_validation.csv).

Implementation (methods as specified in Supplementary Methods SM6, Eq. S8):
- Regimens follow the trial phase structure (src/regimens.jl).
- Patients are sampled from the maximin Latin hypercube plan built by script 07b,
  mapped to each marginal distribution by the inverse CDF (Eq. S14).
- Each patient's dormant clearance uses the persister kill delivered by that
  patient's own regimen phases, PK (clearance), EC50, macrophage Kp and missed
  doses: N_eot = N_0 exp(-(k_immune_dorm·T + f_drug_dorm·I_patient)).
- k_immune_dorm and f_drug_dorm are solved analytically (typical patient, all
  doses taken) from the Chang 2024 micro-relapse ratios HPMZ/HRZE and HPZ/HPMZ,
  and saved to results/simulations/dormant_clearance_params.csv for later scripts.
- Random numbers come from a per-patient StableRNG stream, so results do not
  depend on the number of threads.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "immune_interaction.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "regimens.jl"))
using .DrugKillRates, .ImmuneInteraction, .LesionPK
using .Regimens: REGIMEN_LIST, active_drugs, regimen_duration, site_profiles, persister_exposure

using DifferentialEquations, CSV, DataFrames, Printf, Random, Statistics, Distributions, StableRNGs

println("=" ^ 70)
println("Script 07c v9d: Dormant-only B_effective model")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Load reference data
# ============================================================================
pk_df = CSV.read(joinpath(ROOT, "results", "simulations", "pk_profiles.csv"), DataFrame)
kill_params  = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
lesion_params = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))
immune_p_ref  = default_immune_params()

const TAU_H      = 24.0
const N_DOSES_PK = 14

function build_ss_interp(df, profile_id)
    d = df[df.profile_id .== profile_id, :]
    ss_start = (N_DOSES_PK - 1) * TAU_H
    ss = d[d.time_h .>= ss_start, :]
    t_local = collect(ss.time_h .- ss_start)
    C       = collect(ss.C_total_mg_L)
    n       = length(t_local)
    function interp(t_h::Float64)
        t_mod = mod(t_h, TAU_H)
        idx   = searchsortedfirst(t_local, t_mod)
        idx <= 1 && return C[1]
        idx > n  && return C[n]
        i = idx - 1
        frac = (t_mod - t_local[i]) / (t_local[i+1] - t_local[i])
        return C[i] + frac * (C[i+1] - C[i])
    end
end

const C_INH_slow = build_ss_interp(pk_df, "isoniazid_slow")
const C_INH_fast = build_ss_interp(pk_df, "isoniazid_fast")
const C_RIF = build_ss_interp(pk_df, "rifampicin")
const C_RPT = build_ss_interp(pk_df, "rifapentine")
const C_PZA = build_ss_interp(pk_df, "pyrazinamide")
const C_MOX = build_ss_interp(pk_df, "moxifloxacin")
const C_ETB = build_ss_interp(pk_df, "ethambutol")

const CL_REF = Dict(   # reference only (mirror of data/parameters/pk_params.csv); not used below
    :isoniazid_slow => 9.70, :isoniazid_fast => 21.6,
    :rifampicin => 19.2, :rifapentine => 2.1,
    :pyrazinamide => 3.42, :moxifloxacin => 9.18,
    :ethambutol => 39.9
)

const DRUG_PERSISTENCE = Dict(
    :isoniazid => 0.0, :rifampicin => 0.0, :rifapentine => 0.40,
    :pyrazinamide => 0.15, :moxifloxacin => 0.30, :ethambutol => 0.0,
)

# ============================================================================
# DATA-DERIVED P_NON_MICRO (Chang et al. 2024 Nat Commun)
# ============================================================================
const P_NON_MICRO = Dict(
    :HRZE    => 0.115,  # (46+42)/768 = 11.5%
    :HPMZ    => 0.098,  # (43+35)/791 = 9.8%
    :HPZ     => 0.082,  # (32+32)/784 = 8.2%
    :REMoxTB => 0.100,  # estimated
)

# ============================================================================
# DORMANT CLEARANCE MODEL — 2 parameters
# N_dormant_initial ~ Poisson(B0 × F_DORMANT_BASE × dormant_var)
# N_dormant_eot = N_dormant_initial × exp(-(k_immune_dorm + f_drug_dorm × k_persist) × tx_dur)
# ============================================================================
const F_DORMANT_BASE = 5e-4  # NRP-2 fraction (assumed; context: Dartois & Barry 2013)

# Treatment durations (trial phase structure, src/regimens.jl)
const TX_DURATION = Dict(reg => regimen_duration(reg) for reg in [REGIMEN_LIST; :REMoxTB_E])

# Chang 2024 microbiological-relapse targets used for the analytic calibration
const TARGET_MICRO_CHANG = Dict(:HRZE => 0.031, :HPMZ => 0.057, :HPZ => 0.096)

# Persister-site (macrophage) steady-state free-drug profiles over one dosing interval
const MAC_PROFILES_SLOW = site_profiles(pk_df, lesion_params, :macrophage; inh_profile = "isoniazid_slow")
const MAC_PROFILES_FAST = site_profiles(pk_df, lesion_params, :macrophage; inh_profile = "isoniazid_fast")

persister_kill_typical(drug, C) =
    haskey(kill_params, (drug, :persister)) ? emax_kill(C, kill_params[(drug, :persister)]) : 0.0

# Typical-patient cumulative persister drug exposure I (all doses taken, slow acetylator)
const I_TYPICAL = Dict(reg => persister_exposure(reg, MAC_PROFILES_SLOW, persister_kill_typical)
                       for reg in [REGIMEN_LIST; :REMoxTB_E])

# Analytic calibration (same method as before, now with phase-correct exposure):
#   clearance_reg = a·T_reg + b·I_reg ;  P_micro ∝ exp(-clearance)
#   HPMZ/HRZE micro ratio R1:  a(T_HRZE − T_HPMZ) + b(I_HRZE − I_HPMZ) = ln R1
#   HPZ/HPMZ  micro ratio R2:  a(T_HPMZ − T_HPZ)  + b(I_HPMZ − I_HPZ)  = ln R2
const R1 = TARGET_MICRO_CHANG[:HPMZ] / TARGET_MICRO_CHANG[:HRZE]
const R2 = TARGET_MICRO_CHANG[:HPZ]  / TARGET_MICRO_CHANG[:HPMZ]
let A = [TX_DURATION[:HRZE] - TX_DURATION[:HPMZ]  I_TYPICAL[:HRZE] - I_TYPICAL[:HPMZ];
         TX_DURATION[:HPMZ] - TX_DURATION[:HPZ]   I_TYPICAL[:HPMZ] - I_TYPICAL[:HPZ]],
    rhs = [log(R1), log(R2)]
    global const DORMANT_SOLUTION = A \ rhs
end
const K_IMMUNE_DORM = DORMANT_SOLUTION[1]   # 1/day
const F_DRUG_DORM   = DORMANT_SOLUTION[2]   # dimensionless
(K_IMMUNE_DORM > 0 && F_DRUG_DORM > 0) ||
    error("Dormant calibration gave non-positive parameters: k_immune_dorm=$(K_IMMUNE_DORM), f_drug_dorm=$(F_DRUG_DORM)")

println("\nDormant clearance model (analytic calibration, typical patient):")
@printf("  F_DORMANT_BASE = %.1e\n", F_DORMANT_BASE)
@printf("  k_immune_dorm  = %.5f /day\n", K_IMMUNE_DORM)
@printf("  f_drug_dorm    = %.5f\n", F_DRUG_DORM)
println("\n  Regimen exposure (typical patient):")
for reg in REGIMEN_LIST
    T = TX_DURATION[reg]; I = I_TYPICAL[reg]
    cl = K_IMMUNE_DORM * T + F_DRUG_DORM * I
    @printf("    %-10s  T=%5.0f d  mean persister kill=%.4f /day  I=%.2f  clearance=%.3f  immune share=%.0f%%\n",
            reg, T, I / T, I, cl, 100 * K_IMMUNE_DORM * T / cl)
end
let cl(reg) = K_IMMUNE_DORM * TX_DURATION[reg] + F_DRUG_DORM * I_TYPICAL[reg]
    println("\n  Typical-patient micro ratios vs HRZE:")
    for reg in [:HPMZ, :HPZ, :REMoxTB, :REMoxTB_E]
        @printf("    %-10s  %.2f\n", reg, exp(cl(:HRZE) - cl(reg)))
    end
end

dormant_df = DataFrame(parameter = ["k_immune_dorm", "f_drug_dorm", "F_DORMANT_BASE",
                                    "target_ratio_HPMZ_HRZE", "target_ratio_HPZ_HPMZ"],
                       value = [K_IMMUNE_DORM, F_DRUG_DORM, F_DORMANT_BASE, R1, R2])
CSV.write(joinpath(ROOT, "results", "simulations", "dormant_clearance_params.csv"), dormant_df)
exposure_df = DataFrame(regimen = String.(REGIMEN_LIST),
                        duration_days = [TX_DURATION[r] for r in REGIMEN_LIST],
                        persister_exposure_typical = [I_TYPICAL[r] for r in REGIMEN_LIST],
                        mean_persister_kill_per_day = [I_TYPICAL[r] / TX_DURATION[r] for r in REGIMEN_LIST])
CSV.write(joinpath(ROOT, "results", "simulations", "regimen_persister_exposure.csv"), exposure_df)
println("Saved: results/simulations/dormant_clearance_params.csv, regimen_persister_exposure.csv")

println("\nData-derived P_NON_MICRO: HRZE=$(P_NON_MICRO[:HRZE]), HPMZ=$(P_NON_MICRO[:HPMZ]), HPZ=$(P_NON_MICRO[:HPZ]), REMoxTB=$(P_NON_MICRO[:REMoxTB])")

# ============================================================================
# 2. Bacterial dynamics (Approach A ODE only)
# ============================================================================
struct BactParams
    g_r::Float64; K::Float64
    mu_rn::Float64; mu_nr::Float64
    phi_i::Float64; phi_e::Float64
    sigma_rp::Float64; sigma_pr::Float64
    sigma_np::Float64; sigma_pn::Float64
    f_imm_r::Float64; f_imm_nr::Float64
    f_imm_i::Float64; f_imm_p::Float64
end

function default_bact_params()
    BactParams(0.05, 1e9, 0.01, 0.005, 0.02, 0.005,
               0.001, 0.0005, 0.001, 0.0003,
               1.0, 0.1, 0.5, 0.02)
end

const SUBPOP_SITE = Dict(
    :replicating => :cellular_granuloma, :nonreplicating => :caseum,
    :intracellular => :macrophage, :persister => :macrophage)

function site_drug_kill(drug::Symbol, subpop::Symbol, C_plasma::Float64, kp, lp,
                        kp_scales::Dict{Symbol,Float64}, ec50_scale::Float64)
    key_k = (drug, subpop)
    haskey(kp, key_k) || return 0.0
    site  = SUBPOP_SITE[subpop]
    key_l = (drug, site)
    site_scale = get(kp_scales, site, 1.0)
    C_free = haskey(lp, key_l) ? C_plasma * lp[key_l].fu * lp[key_l].Kp * site_scale : C_plasma
    C_free <= 0.0 && return 0.0
    pr = kp[key_k]
    ec50_adj = pr.EC50 * ec50_scale
    return pr.kmax * C_free^pr.gamma / (ec50_adj^pr.gamma + C_free^pr.gamma)
end

function total_site_kill(C_dict::Dict{Symbol,Float64}, subpop::Symbol, kp, lp,
                         kp_scales::Dict{Symbol,Float64}, ec50_scale::Float64)
    s = 0.0
    for (drug, C_p) in C_dict
        s += site_drug_kill(drug, subpop, C_p, kp, lp, kp_scales, ec50_scale)
    end
    return s
end

# Standard 4-state ODE (no immune engagement — immune_kill_rate applied directly)
function coupled_bact_standard!(du, u, p, t)
    bp, drug_fn, kp, lp, ip, kp_scales, ec50_scale = p
    B_r  = max(u[1], 0.0); B_nr = max(u[2], 0.0)
    B_i  = max(u[3], 0.0); B_p  = max(u[4], 0.0)
    B_total = B_r + B_nr + B_i + B_p

    C_plasma  = drug_fn(t)
    k_drug_r  = total_site_kill(C_plasma, :replicating,    kp, lp, kp_scales, ec50_scale)
    k_drug_nr = total_site_kill(C_plasma, :nonreplicating, kp, lp, kp_scales, ec50_scale)
    k_drug_i  = total_site_kill(C_plasma, :intracellular,  kp, lp, kp_scales, ec50_scale)
    k_drug_p  = total_site_kill(C_plasma, :persister,      kp, lp, kp_scales, ec50_scale)

    k_imm = immune_kill_rate(B_total, ip)

    growth = bp.g_r * B_r * (1.0 - B_total / bp.K)

    du[1] = growth - k_drug_r * B_r - bp.f_imm_r * k_imm * B_r -
            bp.mu_rn * B_r + bp.mu_nr * B_nr -
            bp.phi_i * B_r + bp.phi_e * B_i -
            bp.sigma_rp * B_r + bp.sigma_pr * B_p
    du[2] = bp.mu_rn * B_r - bp.mu_nr * B_nr -
            k_drug_nr * B_nr - bp.f_imm_nr * k_imm * B_nr -
            bp.sigma_np * B_nr + bp.sigma_pn * B_p
    du[3] = bp.phi_i * B_r - bp.phi_e * B_i -
            k_drug_i * B_i - bp.f_imm_i * k_imm * B_i
    du[4] = bp.sigma_rp * B_r + bp.sigma_np * B_nr -
            bp.sigma_pr * B_p - bp.sigma_pn * B_p -
            k_drug_p * B_p - bp.f_imm_p * k_imm * B_p
    nothing
end

# ============================================================================
# 3. Patient sampling: maximin Latin hypercube plan (script 07b) + inverse CDF (Eq. S14)
# ============================================================================
const N_PATIENTS = 10_000
const IIV = Dict(
    # Between-patient CV of CL/F from each drug's population PK model (Table numbers):
    # INH Wilkins 2011 T2; RIF Wilkins 2008 T3; RPT Savic 2014 T1; PZA Wilkins 2006 T2
    # (sqrt 0.0351); MOX Zvada 2012 T1; ETB Jönsson 2011 T2.
    :CL_inh => 0.184, :CL_rif => 0.528, :CL_rpt => 0.369,
    :CL_pza => 0.187, :CL_mox => 0.126, :CL_etb => 0.20,
    :k_immune => 0.30, :B_total_0 => 0.30,
    :Kp_granuloma => 0.40, :Kp_caseum => 1.00, :Kp_macrophage => 0.80,
    :EC50 => 0.40,
)
const FRAC_SLOW_ACETYLATOR = 0.60

design_path = joinpath(ROOT, "results", "simulations", "vpop_lhs_design.csv")
isfile(design_path) || error("Missing $(design_path): run scripts/07b_vpop_lhs_design.jl first.")
design = CSV.read(design_path, DataFrame)
nrow(design) == N_PATIENTS || error("LHS design has $(nrow(design)) rows, expected $(N_PATIENTS)")

u(col) = (design[!, col] .- 0.5) ./ N_PATIENTS           # cell midpoints in (0, 1)
z(col) = quantile.(Normal(), u(col))                      # standard-normal quantiles
lognormal_scale(col, cv) = exp.(z(col) .* sqrt(log(1 + cv^2)))   # median-1 log-normal

patients = DataFrame(
    id = 1:N_PATIENTS,
    nat2_slow = u("nat2") .< FRAC_SLOW_ACETYLATOR,
    CL_inh_scale  = lognormal_scale("CL_inh", IIV[:CL_inh]),
    CL_rif_scale  = lognormal_scale("CL_rif", IIV[:CL_rif]),
    CL_rpt_scale  = lognormal_scale("CL_rpt", IIV[:CL_rpt]),
    CL_pza_scale  = lognormal_scale("CL_pza", IIV[:CL_pza]),
    CL_mox_scale  = lognormal_scale("CL_mox", IIV[:CL_mox]),
    CL_etb_scale  = lognormal_scale("CL_etb", IIV[:CL_etb]),
    k_immune_scale = lognormal_scale("k_immune", IIV[:k_immune]),
    B_total_0_log10 = 8.0 .+ z("B_total_0") .* IIV[:B_total_0],
    Kp_granuloma_scale  = lognormal_scale("Kp_granuloma", IIV[:Kp_granuloma]),
    Kp_caseum_scale     = lognormal_scale("Kp_caseum", IIV[:Kp_caseum]),
    Kp_macrophage_scale = lognormal_scale("Kp_macrophage", IIV[:Kp_macrophage]),
    EC50_scale          = lognormal_scale("EC50", IIV[:EC50]),
    adherence = clamp.(0.93 .+ 0.05 .* z("adherence"), 0.50, 1.0),
    dormant_var = lognormal_scale("dormant_var", 1.0),
)

println("Sampled $(N_PATIENTS) patients from the maximin LHS plan")
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_patients.csv"), patients)

# ============================================================================
# 4. Regimen definitions
# ============================================================================
const B_DETECT          = 500.0
const tspan             = (0.0, 365.0)
const bp                = default_bact_params()

function sample_poisson(lambda::Float64, rng)
    lambda <= 0.0 && return 0
    if lambda > 20.0
        return max(0, round(Int, lambda + sqrt(lambda) * randn(rng)))
    end
    L = exp(-lambda)
    k = 0; p = 1.0
    while true
        k += 1; p *= rand(rng)
        p < L && return k - 1
    end
end

const CL_SCALE_COL = Dict(:isoniazid => :CL_inh_scale, :rifampicin => :CL_rif_scale,
                          :rifapentine => :CL_rpt_scale, :pyrazinamide => :CL_pza_scale,
                          :moxifloxacin => :CL_mox_scale, :ethambutol => :CL_etb_scale)

"Exposure multiplier for each drug in this patient (exposure ∝ 1/CL)."
exposure_scales(pat) = Dict(d => 1.0 / pat[col] for (d, col) in CL_SCALE_COL)

function make_conc_fn(regimen::Symbol, pat, missed_days::Set{Int})
    inh_interp = pat.nat2_slow ? C_INH_slow : C_INH_fast
    interp = Dict(:isoniazid => inh_interp, :rifampicin => C_RIF, :rifapentine => C_RPT,
                  :pyrazinamide => C_PZA, :moxifloxacin => C_MOX, :ethambutol => C_ETB)
    scale = exposure_scales(pat)
    return function(t_days::Float64)
        concs = Dict{Symbol, Float64}()
        drugs = active_drugs(regimen, t_days)
        isempty(drugs) && return concs
        missed = floor(Int, t_days) in missed_days
        t_h = t_days * 24.0
        for d in drugs
            concs[d] = interp[d](t_h) * scale[d] * (missed ? DRUG_PERSISTENCE[d] : 1.0)
        end
        return concs
    end
end

# ============================================================================
# 5. Simulation engine
# ============================================================================
struct PatientOutcome
    id::Int; regimen::Symbol
    B_total_end_tx::Float64; B_total_12mo::Float64; conversion_day::Float64
    B_r_eot::Float64
    n_missed_days::Int
    N_dormant_initial::Int; N_dormant_eot::Float64
    B_effective::Float64
    persister_exposure::Float64
    n_missed_intensive::Int
    n_missed_continuation::Int
end

function simulate_patient(pat, regimen::Symbol, kp, lp, rng)
    B0 = 10.0^pat.B_total_0_log10
    u0 = [0.50, 0.30, 0.15, 0.05] .* B0

    ip = ImmuneParams(
        immune_p_ref.k_immune_max * pat.k_immune_scale,
        immune_p_ref.alpha, immune_p_ref.T_cells, immune_p_ref.T_cell_half_max,
        immune_p_ref.M_activated_baseline, immune_p_ref.B_containment,
        immune_p_ref.sigma_reactivation)

    tx_end = TX_DURATION[regimen]
    n_tx_days = ceil(Int, tx_end)

    # Dormant initial pool (drawn first, so it is the same for this patient in every regimen)
    lambda_dormant = B0 * F_DORMANT_BASE * pat.dormant_var
    N_dormant_initial = sample_poisson(lambda_dormant, rng)

    # Daily dose taking (same day-by-day pattern across regimens for this patient)
    missed_days = Set{Int}()
    for d in 0:(n_tx_days - 1)
        rand(rng) > pat.adherence && push!(missed_days, d)
    end

    # Dormant clearance (Eq. S8) with this patient's persister drug exposure
    ec50_s = pat.EC50_scale
    killfn(drug, C) = haskey(kp, (drug, :persister)) ?
        (pr = kp[(drug, :persister)];
         C <= 0.0 ? 0.0 : pr.kmax * C^pr.gamma / ((pr.EC50 * ec50_s)^pr.gamma + C^pr.gamma)) : 0.0
    conc_scale = Dict(d => s * pat.Kp_macrophage_scale for (d, s) in exposure_scales(pat))
    profiles = pat.nat2_slow ? MAC_PROFILES_SLOW : MAC_PROFILES_FAST
    I_pat = persister_exposure(regimen, profiles, killfn; conc_scale = conc_scale,
                               missed_days = missed_days, missed_factor = DRUG_PERSISTENCE)
    N_dormant_eot = Float64(N_dormant_initial) * exp(-(K_IMMUNE_DORM * tx_end + F_DRUG_DORM * I_pat))
    n_miss_int  = count(<(56), missed_days)
    n_miss_cont = length(missed_days) - n_miss_int

    kp_scales = Dict{Symbol,Float64}(
        :cellular_granuloma => pat.Kp_granuloma_scale,
        :caseum => pat.Kp_caseum_scale,
        :macrophage => pat.Kp_macrophage_scale)
    ec50_scale = pat.EC50_scale

    conc_fn = make_conc_fn(regimen, pat, missed_days)
    p_ode = (bp, conc_fn, kp, lp, ip, kp_scales, ec50_scale)

    prob = ODEProblem(coupled_bact_standard!, u0, tspan, p_ode)
    sol = solve(prob, Tsit5();
                saveat = [0.0, 56.0, 119.0, 182.0, 365.0],
                abstol = 1.0, reltol = 1e-4,
                isoutofdomain = (u, p, t) -> any(x -> x < 0, u),
                maxiters = 2_000_000)

    if sol.retcode != ReturnCode.Success
        return PatientOutcome(pat.id, regimen, NaN, NaN, NaN, NaN,
                              length(missed_days), N_dormant_initial, NaN, NaN, I_pat,
                              n_miss_int, n_miss_cont)
    end

    u_eot = sol(tx_end)
    B_r_eot = max(u_eot[1], 0.0)
    B_total_eot = sum(max.(u_eot[1:4], 0.0))

    u_12 = sol(365.0)
    B_total_12mo = sum(max.(u_12[1:4], 0.0))

    B_effective = N_dormant_eot

    # Sputum conversion (B_r < B_DETECT)
    conv_day = NaN
    for t_check in [56.0, 119.0, 182.0, 365.0]
        t_check > tx_end + 30 && break
        if max(sol(t_check)[1], 0.0) < B_DETECT
            conv_day = t_check
            break
        end
    end
    if !isnan(conv_day) && conv_day > 0.0
        t_lo = conv_day == 56.0 ? 0.0 : (conv_day == 119.0 ? 56.0 : 119.0)
        t_hi = conv_day
        for _ in 1:10
            t_mid = (t_lo + t_hi) / 2
            max(sol(t_mid)[1], 0.0) < B_DETECT ? (t_hi = t_mid) : (t_lo = t_mid)
        end
        conv_day = t_hi
    end

    return PatientOutcome(pat.id, regimen, B_total_eot, B_total_12mo, conv_day,
                          B_r_eot, length(missed_days),
                          N_dormant_initial, N_dormant_eot, B_effective, I_pat,
                          n_miss_int, n_miss_cont)
end

# ============================================================================
# 6. Run simulations
# ============================================================================
regimens = REGIMEN_LIST
n_total = N_PATIENTS * length(regimens)

println("\n" * "=" ^ 70)
println("RUNNING: Standard ODE + 2-parameter dormant clearance")
println("  $(N_PATIENTS) patients × $(length(regimens)) regimens = $(n_total) simulations")
println("=" ^ 70)


outcomes = Vector{PatientOutcome}(undef, n_total)
progress = Threads.Atomic{Int}(0)
t_start = time()

Threads.@threads for idx in 1:n_total
    pat_idx = ((idx - 1) % N_PATIENTS) + 1
    reg_idx = ((idx - 1) ÷ N_PATIENTS) + 1
    pat = patients[pat_idx, :]
    reg = regimens[reg_idx]
    rng = StableRNG(42_000 + pat.id)   # per-patient stream: thread-count independent

    outcomes[idx] = simulate_patient(pat, reg, kill_params, lesion_params, rng)

    done = Threads.atomic_add!(progress, 1) + 1
    if done % 5000 == 0
        elapsed = time() - t_start
        @printf("  Progress: %d/%d (%.0f/s)\n", done, n_total, done/elapsed)
    end
end

elapsed = time() - t_start
n_failed = count(o -> isnan(o.B_total_12mo), outcomes)
@printf("Completed %d sims in %.1f s (%.0f/s), %d failed\n", n_total, elapsed, n_total/elapsed, n_failed)

# ============================================================================
# 7. Results analysis
# ============================================================================
println("\n" * "=" ^ 70)
println("RESULTS: v9d — Dormant-only B_effective model")
println("=" ^ 70)

outcome_df = DataFrame(
    patient_id = [o.id for o in outcomes],
    regimen    = [String(o.regimen) for o in outcomes],
    B_total_eot = [o.B_total_end_tx for o in outcomes],
    B_total_12mo = [o.B_total_12mo for o in outcomes],
    conversion_day = [o.conversion_day for o in outcomes],
    B_r_eot    = [o.B_r_eot for o in outcomes],
    N_dormant_initial = [o.N_dormant_initial for o in outcomes],
    N_dormant_eot = [o.N_dormant_eot for o in outcomes],
    B_effective = [o.B_effective for o in outcomes],
    n_missed_days = [o.n_missed_days for o in outcomes],
    persister_exposure = [o.persister_exposure for o in outcomes],
    n_missed_intensive = [o.n_missed_intensive for o in outcomes],
    n_missed_continuation = [o.n_missed_continuation for o in outcomes],
)

# Save outcomes CSV
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_v9d_outcomes.csv"), outcome_df)
println("\nSaved: results/simulations/vpop_v9d_outcomes.csv")

# Median B_total and dormant counts
println("\n  Median values at key timepoints:")
@printf("  %-10s  %12s  %12s  %14s  %14s  %12s\n",
        "Regimen", "B_eot", "B_12mo", "N_dorm_init", "N_dorm_eot", "B_eff")
println("  " * "-" ^ 80)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
    @printf("  %-10s  %12.4e  %12.4e  %14.1f  %14.4e  %12.4e\n",
            reg, median(d.B_total_eot), median(d.B_total_12mo),
            median(d.N_dormant_initial), median(d.N_dormant_eot),
            median(d.B_effective))
end

# B_effective quantiles
println("\n  B_effective quantiles (log10):")
@printf("  %-10s  %8s  %8s  %8s  %8s  %8s\n", "Regimen", "P25", "P50", "P75", "P90", "P95")
println("  " * "-" ^ 55)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
    vals = log10.(max.(d.B_effective, 1e-15))
    @printf("  %-10s  %8.2f  %8.2f  %8.2f  %8.2f  %8.2f\n",
            reg, quantile(vals, 0.25), quantile(vals, 0.50),
            quantile(vals, 0.75), quantile(vals, 0.90), quantile(vals, 0.95))
end

# N_dormant_eot dominance check
println("\n  Dormant vs ODE contribution to B_effective (medians):")
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
    med_ode = median(d.B_total_12mo)
    med_dorm = median(d.N_dormant_eot)
    med_beff = median(d.B_effective)
    pct_dorm = 100.0 * med_dorm / max(med_beff, 1e-15)
    @printf("  %-10s  ODE=%.2e  Dormant=%.2e  %%dormant=%.1f%%\n",
            reg, med_ode, med_dorm, pct_dorm)
end

# ============================================================================
# 8. Calibrate p_escape and predict
# ============================================================================
target_unfav = 0.146
p_nm_hrze = P_NON_MICRO[:HRZE]
target_micro = 1.0 - (1.0 - target_unfav) / (1.0 - p_nm_hrze)

hrze_d = outcome_df[(outcome_df.regimen .== "HRZE") .& .!isnan.(outcome_df.B_effective), :]
hrze_beff = hrze_d.B_effective

function calibrate_p_escape(b_vec, target_m)
    lo, hi = -20.0, 5.0
    for _ in 1:200
        mid = (lo + hi) / 2.0
        mp = mean(1.0 .- exp.(-b_vec .* 10.0^mid))
        mp < target_m ? (lo = mid) : (hi = mid)
    end
    return 10.0^((lo + hi) / 2.0)
end

p_escape = calibrate_p_escape(hrze_beff, target_micro)
@printf("\n  Calibrated p_escape = %.6e (target HRZE micro = %.2f%%)\n",
        p_escape, 100.0 * target_micro)

# (total unfavourable %, microbiological relapse %); REMoxTB: isoniazid arm per-protocol
# (Gillespie 2014), no micro target available
clinical_targets = Dict("HRZE" => (14.6, 3.1), "HPMZ" => (15.5, 5.7),
                        "HPZ" => (17.7, 9.6), "REMoxTB" => (15.0, NaN))

println("\n  " * "-" ^ 95)
@printf("  %-10s  %7s  %7s  %7s  %8s  %8s  %10s  %10s\n",
        "Regimen", "Conv%", "P_micro", "P_total", "Tgt_mic", "Tgt_tot", "Δ_micro", "Δ_total")
println("  " * "-" ^ 95)

summary_rows = []
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
    n_conv = count(x -> !isnan(x) && x <= 56.0, d.conversion_day)
    conv_pct = 100.0 * n_conv / nrow(d)

    p_nm = P_NON_MICRO[Symbol(reg)]
    p_micro_vec = 1.0 .- exp.(-d.B_effective .* p_escape)
    p_total_vec = 1.0 .- (1.0 .- p_micro_vec) .* (1.0 - p_nm)

    mean_micro = 100.0 * mean(p_micro_vec)
    mean_total = 100.0 * mean(p_total_vec)
    tgt_tot, tgt_mic = clinical_targets[reg]

    tm_str = isnan(tgt_mic) ? "    n/a" : @sprintf("%6.1f%%", tgt_mic)
    dm_str = isnan(tgt_mic) ? "       n/a" : @sprintf("%+8.1fpp", mean_micro - tgt_mic)
    @printf("  %-10s  %6.1f%%  %6.1f%%  %6.1f%%  %s  %7.1f%%  %s  %+9.1fpp\n",
            reg, conv_pct, mean_micro, mean_total, tm_str, tgt_tot, dm_str, mean_total - tgt_tot)

    push!(summary_rows, (regimen=reg, conv_pct=conv_pct, p_micro=mean_micro,
                         p_total=mean_total, tgt_micro=tgt_mic, tgt_total=tgt_tot,
                         delta_micro=mean_micro - tgt_mic, delta_total=mean_total - tgt_tot))
end

# Save summary CSV
summary_df = DataFrame(summary_rows)
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_v9d_summary.csv"), summary_df)
println("\nSaved: results/simulations/vpop_v9d_summary.csv")

# Score
score = sum((isnan(r.delta_micro) ? 0.0 : abs(r.delta_micro)) + abs(r.delta_total) for r in summary_rows)
@printf("\n  Overall deviation score (sum of |Δ|, available targets): %.1f pp\n", score)

# ============================================================================
# 9. REMoxTB external validation (within-trial relapse ratios)
# ============================================================================
# REMoxTB is not used for calibration. Absolute rates differ between trials
# (REMoxTB control relapse 2.4% vs Study 31 HRZE micro 3.1%), so the comparison
# is the relapse ratio of each 4-month arm to the trial's own HRZE control.
println("\n" * "=" ^ 70)
println("REMoxTB EXTERNAL VALIDATION (not used in calibration)")
println("=" ^ 70)

# Ethambutol arm (2EMRZ/2MR), simulated for the same patients; saved separately so the
# main outcome file keeps the four study regimens.
remox_e = Vector{PatientOutcome}(undef, N_PATIENTS)
Threads.@threads for i in 1:N_PATIENTS
    pat = patients[i, :]
    remox_e[i] = simulate_patient(pat, :REMoxTB_E, kill_params, lesion_params, StableRNG(42_000 + pat.id))
end
remox_e_df = DataFrame(patient_id = [o.id for o in remox_e], regimen = "REMoxTB_E",
                       B_effective = [o.B_effective for o in remox_e],
                       conversion_day = [o.conversion_day for o in remox_e],
                       persister_exposure = [o.persister_exposure for o in remox_e])
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_remox_ethambutol_arm.csv"), remox_e_df)

# Observed per-protocol relapse after culture conversion (Gillespie 2014, Table 2)
const REMOX_OBS = Dict("HRZE" => (12, 510), "REMoxTB" => (46, 514), "REMoxTB_E" => (64, 524))

pmicro(beff) = 1.0 .- exp.(-beff .* p_escape)
pm = Dict(
    "HRZE"      => pmicro(sort(outcome_df[outcome_df.regimen .== "HRZE", :], :patient_id).B_effective),
    "REMoxTB"   => pmicro(sort(outcome_df[outcome_df.regimen .== "REMoxTB", :], :patient_id).B_effective),
    "REMoxTB_E" => pmicro(sort(remox_e_df, :patient_id).B_effective))
ok = .!isnan.(pm["HRZE"]) .& .!isnan.(pm["REMoxTB"]) .& .!isnan.(pm["REMoxTB_E"])

const N_BOOT_REMOX = 2000
boot_rng = StableRNG(2024)
idx_ok = findall(ok)
boot = Dict(a => zeros(N_BOOT_REMOX) for a in ["REMoxTB", "REMoxTB_E"])
for b in 1:N_BOOT_REMOX
    s_idx = rand(boot_rng, idx_ok, length(idx_ok))
    base = mean(pm["HRZE"][s_idx])
    for a in keys(boot)
        boot[a][b] = mean(pm[a][s_idx]) / base
    end
end

ctrl_x, ctrl_n = REMOX_OBS["HRZE"]
@printf("  %-22s  %-20s  %-22s  %s\n", "Arm", "Observed ratio", "Model ratio", "Model relapse if control = 2.4%")
println("  " * "-" ^ 95)
remox_rows = []
for (a, label) in [("REMoxTB", "Isoniazid arm (HRZM)"), ("REMoxTB_E", "Ethambutol arm (EMRZ)")]
    x, n = REMOX_OBS[a]
    obs = (x / n) / (ctrl_x / ctrl_n)
    se = sqrt(1 / x - 1 / n + 1 / ctrl_x - 1 / ctrl_n)          # Katz log method
    obs_lo, obs_hi = obs * exp(-1.96 * se), obs * exp(1.96 * se)
    mod = mean(pm[a][ok]) / mean(pm["HRZE"][ok])
    mod_lo, mod_hi = quantile(boot[a], 0.025), quantile(boot[a], 0.975)
    within = obs_lo <= mod <= obs_hi
    @printf("  %-22s  %.2f (%.2f–%.2f)     %.2f (%.2f–%.2f)       %.1f%% (observed %.1f%%)  %s\n",
            label, obs, obs_lo, obs_hi, mod, mod_lo, mod_hi,
            100 * mod * ctrl_x / ctrl_n, 100 * x / n, within ? "within observed 95% CI" : "OUTSIDE observed 95% CI")
    push!(remox_rows, (arm = a, label = label, relapse_obs = x, n_obs = n,
                       ratio_obs = obs, ratio_obs_lo = obs_lo, ratio_obs_hi = obs_hi,
                       ratio_model = mod, ratio_model_lo = mod_lo, ratio_model_hi = mod_hi,
                       model_relapse_at_trial_control_pct = 100 * mod * ctrl_x / ctrl_n,
                       within_obs_ci = within))
end
remox_val_df = DataFrame(remox_rows)
CSV.write(joinpath(ROOT, "results", "simulations", "remox_validation.csv"), remox_val_df)
println("  Control (HRZE): observed $(ctrl_x)/$(ctrl_n) = $(round(100 * ctrl_x / ctrl_n, digits = 2))%")
println("  Saved: results/simulations/remox_validation.csv, vpop_remox_ethambutol_arm.csv")

# ============================================================================
# 10. Parameter summary
# ============================================================================
println("\n" * "=" ^ 70)
println("PARAMETER SUMMARY")
println("=" ^ 70)
println("  ODE: Standard 4-state (no immune engagement)")
@printf("  F_DORMANT_BASE = %.1e (NRP-2 sanctuary fraction)\n", F_DORMANT_BASE)
@printf("  k_immune_dorm  = %.5f /day (immune clearance of dormant)\n", K_IMMUNE_DORM)
@printf("  f_drug_dorm    = %.5f (drug contribution scaling)\n", F_DRUG_DORM)
@printf("  p_escape       = %.6e (calibrated to HRZE 14.6%%)\n", p_escape)
println("  P_NON_MICRO: data-derived from Chang 2024")
@printf("    HRZE=%.1f%%, HPMZ=%.1f%%, HPZ=%.1f%%, REMoxTB=%.1f%%\n",
        100*P_NON_MICRO[:HRZE], 100*P_NON_MICRO[:HPMZ],
        100*P_NON_MICRO[:HPZ], 100*P_NON_MICRO[:REMoxTB])
println("\n  Calibration constraints:")
println("    1. HRZE P_total = 14.6% → p_escape (1 parameter)")
println("    2. HPMZ/HRZE P_micro ratio = 1.84 → combined with (3)")
println("    3. HPZ/HPMZ P_micro ratio = 1.68 → k_immune_dorm, f_drug_dorm (2 params)")
println("    4. REMoxTB: external validation, within-trial relapse ratios (not used in calibration)")

println("\n" * "=" ^ 70)
println("Script 07c v9d complete.")
println("=" ^ 70)
