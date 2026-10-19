"""
Script 07c v9b: VPop v9b — Approach A ODE + 2-parameter dormant clearance.

Key insight from v9: Approach A (immune engagement) preserves correct conversion
rates but ODE drug kill drives B_total to ~0.001 CFU, making post-treatment
mechanisms irrelevant. Relapse must come from bacteria BELOW ODE resolution:
NRP-2 dormant persisters in drug-sanctuary caseum sites (Dartois & Barry 2007).

Model:
  - ODE: Approach A with immune engagement (B_ENGAGE=1e3, N_ENGAGE=1.5)
  - Dormant: N_dormant_initial ~ Poisson(B0 × F_DORMANT_BASE × dormant_var)
  - Clearance: N_dormant_eot = N_dormant_initial × exp(-(k_immune_dorm + f_drug_dorm × k_persist) × tx_dur)
  - B_effective = B_total_12mo + N_dormant_eot

Calibrated parameters:
  k_immune_dorm: immune clearance of dormant bacteria (1/day)
  f_drug_dorm:   scaling for drug contribution to dormant clearance

Data-derived P_NON_MICRO (Chang et al. 2024 Nat Commun):
  HRZE=11.5%, HPMZ=9.8%, HPZ=8.2%, REMoxTB≈10%

Target P_MICRO (Chang 2024):
  HRZE=3.1%, HPMZ=5.7%, HPZ=9.6%, REMoxTB≈8% (REMoxTB is prediction)
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "immune_interaction.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
using .DrugKillRates, .ImmuneInteraction, .LesionPK

using DifferentialEquations, CSV, DataFrames, Printf, Random, Statistics

println("=" ^ 70)
println("Script 07c v9b: Approach A ODE + 2-parameter dormant clearance")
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

const CL_REF = Dict(
    :isoniazid_slow => 10.4, :isoniazid_fast => 23.0,
    :rifampicin => 8.5, :rifapentine => 2.1,
    :pyrazinamide => 3.4, :moxifloxacin => 11.5,
    :ethambutol => 36.0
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
const F_DORMANT_BASE = 5e-4  # NRP-2 fraction (Dartois & Barry 2007)

# Regimen-specific persister kill rates (from Gate 4-6 validation)
const K_PERSIST_REGIMEN = Dict(
    :HRZE    => 0.126,  # /day
    :HPMZ    => 0.338,  # /day
    :HPZ     => 0.246,  # /day
    :REMoxTB => 0.218,  # /day
)

# Treatment durations
const TX_DURATION = Dict(
    :HRZE    => 182.0,  # 6 months
    :HPMZ    => 119.0,  # 4 months
    :HPZ     => 119.0,  # 4 months
    :REMoxTB => 119.0,  # 4 months
)

# Analytical calibration of k_immune_dorm and f_drug_dorm:
#
# Target micro ratios from Chang 2024:
#   HPMZ/HRZE = 5.7/3.1 = 1.84
#   HPZ/HPMZ  = 9.6/5.7 = 1.68
#
# At the population level (ignoring IIV for the calibration):
#   E[P_micro] ≈ E[N_dormant_eot] × p_escape  (for small probabilities)
#   E[N_dormant_eot|reg] = E[N_dormant_initial] × exp(-(k_imm_d + f_d × k_p[reg]) × T[reg])
#
# Since N_dormant_initial is shared across regimens (same B0 distribution),
# the micro RATIO between regimens depends only on clearance:
#   ratio(reg1/reg2) = exp(-(k_imm_d + f_d × k_p[reg2]) × T[reg2]) / exp(-(k_imm_d + f_d × k_p[reg1]) × T[reg1])
#
# Two equations, two unknowns. Solved analytically (see below).
#
# Let a = k_imm_d, b = f_d
# Let R1 = ln(1.84), exponents: HRZE = (a + 0.126b)×182, HPMZ = (a + 0.338b)×119
# R1 = (a + 0.338b)×119 - (a + 0.126b)×182  ... wait, higher micro = LESS clearance
# Actually: higher N_dormant_eot → higher P_micro
# So HPMZ micro > HRZE micro means HPMZ has less clearance of dormant
# That is: exp(-(a + 0.338b)×119) > exp(-(a + 0.126b)×182) × (ratio)
#
# Let's define: clearance_reg = (k_imm_d + f_d × k_persist[reg]) × tx_dur[reg]
#   N_dormant_eot_reg ∝ exp(-clearance_reg)
#   P_micro_reg ∝ exp(-clearance_reg)
#
# ratio(HPMZ/HRZE) = exp(-clearance_HPMZ) / exp(-clearance_HRZE) = 1.84
#   → clearance_HRZE - clearance_HPMZ = ln(1.84) = 0.6098
#   → (a + 0.126b)×182 - (a + 0.338b)×119 = 0.6098
#   → 182a + 22.932b - 119a - 40.222b = 0.6098
#   → 63a - 17.290b = 0.6098  ... (eq1)
#
# ratio(HPZ/HPMZ) = exp(-clearance_HPZ) / exp(-clearance_HPMZ) = 1.68
#   → clearance_HPMZ - clearance_HPZ = ln(1.68) = 0.5188
#   → (a + 0.338b)×119 - (a + 0.246b)×119 = 0.5188
#   → 119 × 0.092b = 0.5188
#   → b = 0.5188 / 10.948 = 0.04739
#
# From eq1: 63a = 0.6098 + 17.290 × 0.04739 = 0.6098 + 0.8194 = 1.4292
#   → a = 1.4292 / 63 = 0.02269
#
# Verify: clearance_HRZE = (0.02269 + 0.04739×0.126)×182 = (0.02269 + 0.005971)×182 = 0.02866 × 182 = 5.217
#         clearance_HPMZ = (0.02269 + 0.04739×0.338)×119 = (0.02269 + 0.016018)×119 = 0.03871 × 119 = 4.606
#         clearance_HPZ  = (0.02269 + 0.04739×0.246)×119 = (0.02269 + 0.011658)×119 = 0.03435 × 119 = 4.088
#         clearance_REMOX= (0.02269 + 0.04739×0.218)×119 = (0.02269 + 0.010331)×119 = 0.03302 × 119 = 3.930
#
#  HPMZ/HRZE: exp(5.217 - 4.606) = exp(0.611) = 1.84 ✓
#  HPZ/HPMZ:  exp(4.606 - 4.088) = exp(0.518) = 1.68 ✓
#  HPZ/HRZE:  exp(5.217 - 4.088) = exp(1.129) = 3.09 → 9.6/3.1 = 3.10 ✓
#
# REMoxTB prediction:
#  REMOX/HRZE: exp(5.217 - 3.930) = exp(1.287) = 3.62 → predicts ~3.62×3.1% = 11.2%
#  Target ~8%, but REMoxTB is cross-trial so some deviation acceptable

const K_IMMUNE_DORM = 0.02269  # 1/day
const F_DRUG_DORM   = 0.04739  # dimensionless scaling

println("\nDormant clearance model:")
@printf("  F_DORMANT_BASE = %.1e\n", F_DORMANT_BASE)
@printf("  k_immune_dorm  = %.5f /day\n", K_IMMUNE_DORM)
@printf("  f_drug_dorm    = %.5f\n", F_DRUG_DORM)
println("\n  Regimen-specific clearance exponents:")
for reg in [:HRZE, :HPMZ, :HPZ, :REMoxTB]
    kp = K_PERSIST_REGIMEN[reg]
    td = TX_DURATION[reg]
    clearance = (K_IMMUNE_DORM + F_DRUG_DORM * kp) * td
    surv_frac = exp(-clearance)
    @printf("    %-10s  k_persist=%.3f  tx_dur=%.0f  clearance=%.3f  survival=%.4e\n",
            reg, kp, td, clearance, surv_frac)
end

println("\n  Expected micro ratios (vs HRZE=1.0):")
cl_hrze = (K_IMMUNE_DORM + F_DRUG_DORM * K_PERSIST_REGIMEN[:HRZE]) * TX_DURATION[:HRZE]
for reg in [:HPMZ, :HPZ, :REMoxTB]
    cl_reg = (K_IMMUNE_DORM + F_DRUG_DORM * K_PERSIST_REGIMEN[reg]) * TX_DURATION[reg]
    ratio = exp(cl_hrze - cl_reg)
    @printf("    %-10s  ratio = %.2f  (predicted micro ≈ %.1f%%)\n",
            reg, ratio, 3.1 * ratio)
end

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

# Approach A: Immune engagement ODE
const B_ENGAGE = 1e3
const N_ENGAGE = 1.5

function coupled_bact_engage!(du, u, p, t)
    bp, drug_fn, kp, lp, ip, kp_scales, ec50_scale = p
    B_r  = max(u[1], 0.0); B_nr = max(u[2], 0.0)
    B_i  = max(u[3], 0.0); B_p  = max(u[4], 0.0)
    B_total = B_r + B_nr + B_i + B_p

    C_plasma  = drug_fn(t)
    k_drug_r  = total_site_kill(C_plasma, :replicating,    kp, lp, kp_scales, ec50_scale)
    k_drug_nr = total_site_kill(C_plasma, :nonreplicating, kp, lp, kp_scales, ec50_scale)
    k_drug_i  = total_site_kill(C_plasma, :intracellular,  kp, lp, kp_scales, ec50_scale)
    k_drug_p  = total_site_kill(C_plasma, :persister,      kp, lp, kp_scales, ec50_scale)

    k_imm_raw = immune_kill_rate(B_total, ip)
    engage = B_total^N_ENGAGE / (B_ENGAGE^N_ENGAGE + B_total^N_ENGAGE)
    k_imm = k_imm_raw * engage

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
# 3. Patient sampling (same seed=42 as v9)
# ============================================================================
const N_PATIENTS = 10_000
const IIV = Dict(
    :CL_inh => 0.40, :CL_rif => 0.40, :CL_rpt => 0.35,
    :CL_pza => 0.25, :CL_mox => 0.30, :CL_etb => 0.40,
    :k_immune => 0.30, :B_total_0 => 0.30,
    :Kp_granuloma => 0.40, :Kp_caseum => 1.00, :Kp_macrophage => 0.80,
    :EC50 => 0.40,
)
const FRAC_SLOW_ACETYLATOR = 0.60

Random.seed!(42)

lognormal_factor(cv, rng) = exp(randn(rng) * sqrt(log(1 + cv^2)))

patients = DataFrame(
    id = 1:N_PATIENTS,
    nat2_slow = [rand() < FRAC_SLOW_ACETYLATOR for _ in 1:N_PATIENTS],
    CL_inh_scale  = [lognormal_factor(IIV[:CL_inh], Random.default_rng()) for _ in 1:N_PATIENTS],
    CL_rif_scale  = [lognormal_factor(IIV[:CL_rif], Random.default_rng()) for _ in 1:N_PATIENTS],
    CL_rpt_scale  = [lognormal_factor(IIV[:CL_rpt], Random.default_rng()) for _ in 1:N_PATIENTS],
    CL_pza_scale  = [lognormal_factor(IIV[:CL_pza], Random.default_rng()) for _ in 1:N_PATIENTS],
    CL_mox_scale  = [lognormal_factor(IIV[:CL_mox], Random.default_rng()) for _ in 1:N_PATIENTS],
    CL_etb_scale  = [lognormal_factor(IIV[:CL_etb], Random.default_rng()) for _ in 1:N_PATIENTS],
    k_immune_scale = [lognormal_factor(IIV[:k_immune], Random.default_rng()) for _ in 1:N_PATIENTS],
    B_total_0_log10 = [8.0 + randn() * IIV[:B_total_0] for _ in 1:N_PATIENTS],
    Kp_granuloma_scale = [lognormal_factor(IIV[:Kp_granuloma], Random.default_rng()) for _ in 1:N_PATIENTS],
    Kp_caseum_scale    = [lognormal_factor(IIV[:Kp_caseum], Random.default_rng()) for _ in 1:N_PATIENTS],
    Kp_macrophage_scale = [lognormal_factor(IIV[:Kp_macrophage], Random.default_rng()) for _ in 1:N_PATIENTS],
    EC50_scale         = [lognormal_factor(IIV[:EC50], Random.default_rng()) for _ in 1:N_PATIENTS],
    adherence = [clamp(0.93 + 0.05 * randn(), 0.50, 1.0) for _ in 1:N_PATIENTS],
    dormant_var = [lognormal_factor(1.0, Random.default_rng()) for _ in 1:N_PATIENTS],
)

println("Sampled $(N_PATIENTS) patients (seed=42)")

# ============================================================================
# 4. Regimen definitions
# ============================================================================
const INTENSIVE_DAYS    = 56.0
const CONTINUATION_DAYS = 182.0
const FOUR_MONTH_DAYS   = 119.0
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

function make_conc_fn(regimen::Symbol, pat, missed_days::Set{Int})
    inh_interp = pat.nat2_slow ? C_INH_slow : C_INH_fast
    inh_scale = 1.0 / pat.CL_inh_scale
    rif_scale = 1.0 / pat.CL_rif_scale
    rpt_scale = 1.0 / pat.CL_rpt_scale
    pza_scale = 1.0 / pat.CL_pza_scale
    mox_scale = 1.0 / pat.CL_mox_scale
    etb_scale = 1.0 / pat.CL_etb_scale

    if regimen == :HRZE
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= CONTINUATION_DAYS && return concs
            day_idx = floor(Int, t_days)
            missed = day_idx in missed_days
            t_h = t_days * 24.0
            concs[:isoniazid]  = inh_interp(t_h) * inh_scale * (missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0)
            concs[:rifampicin] = C_RIF(t_h) * rif_scale * (missed ? DRUG_PERSISTENCE[:rifampicin] : 1.0)
            if t_days < INTENSIVE_DAYS
                concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * (missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0)
                concs[:ethambutol]   = C_ETB(t_h) * etb_scale * (missed ? DRUG_PERSISTENCE[:ethambutol] : 1.0)
            end
            return concs
        end
    elseif regimen == :HPMZ
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            day_idx = floor(Int, t_days)
            missed = day_idx in missed_days
            t_h = t_days * 24.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale * (missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0)
            concs[:rifapentine]  = C_RPT(t_h) * rpt_scale * (missed ? DRUG_PERSISTENCE[:rifapentine] : 1.0)
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * (missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0)
            concs[:moxifloxacin] = C_MOX(t_h) * mox_scale * (missed ? DRUG_PERSISTENCE[:moxifloxacin] : 1.0)
            return concs
        end
    elseif regimen == :HPZ
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            day_idx = floor(Int, t_days)
            missed = day_idx in missed_days
            t_h = t_days * 24.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale * (missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0)
            concs[:rifapentine]  = C_RPT(t_h) * rpt_scale * (missed ? DRUG_PERSISTENCE[:rifapentine] : 1.0)
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * (missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0)
            return concs
        end
    elseif regimen == :REMoxTB
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            day_idx = floor(Int, t_days)
            missed = day_idx in missed_days
            t_h = t_days * 24.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale * (missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0)
            concs[:rifampicin]   = C_RIF(t_h) * rif_scale * (missed ? DRUG_PERSISTENCE[:rifampicin] : 1.0)
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * (missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0)
            concs[:moxifloxacin] = C_MOX(t_h) * mox_scale * (missed ? DRUG_PERSISTENCE[:moxifloxacin] : 1.0)
            return concs
        end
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
end

function simulate_patient(pat, regimen::Symbol, kp, lp, rng)
    B0 = 10.0^pat.B_total_0_log10
    u0 = [0.50, 0.30, 0.15, 0.05] .* B0

    ip = ImmuneParams(
        immune_p_ref.k_immune_max * pat.k_immune_scale,
        immune_p_ref.alpha, immune_p_ref.T_cells, immune_p_ref.T_cell_half_max,
        immune_p_ref.M_activated_baseline, immune_p_ref.B_containment,
        immune_p_ref.sigma_reactivation)

    tx_end = regimen == :HRZE ? CONTINUATION_DAYS : FOUR_MONTH_DAYS
    n_tx_days = ceil(Int, tx_end)

    missed_days = Set{Int}()
    for d in 0:(n_tx_days - 1)
        rand(rng) > pat.adherence && push!(missed_days, d)
    end

    # Dormant initial pool
    lambda_dormant = B0 * F_DORMANT_BASE * pat.dormant_var
    N_dormant_initial = sample_poisson(lambda_dormant, rng)

    # Dormant clearance: 2-parameter model
    k_persist = K_PERSIST_REGIMEN[regimen]
    tx_dur = TX_DURATION[regimen]
    clearance_rate = K_IMMUNE_DORM + F_DRUG_DORM * k_persist
    N_dormant_eot = Float64(N_dormant_initial) * exp(-clearance_rate * tx_dur)

    kp_scales = Dict{Symbol,Float64}(
        :cellular_granuloma => pat.Kp_granuloma_scale,
        :caseum => pat.Kp_caseum_scale,
        :macrophage => pat.Kp_macrophage_scale)
    ec50_scale = pat.EC50_scale

    conc_fn = make_conc_fn(regimen, pat, missed_days)
    p_ode = (bp, conc_fn, kp, lp, ip, kp_scales, ec50_scale)

    prob = ODEProblem(coupled_bact_engage!, u0, tspan, p_ode)
    sol = solve(prob, Tsit5();
                saveat = [0.0, 56.0, 119.0, 182.0, 365.0],
                abstol = 1.0, reltol = 1e-4,
                isoutofdomain = (u, p, t) -> any(x -> x < 0, u),
                maxiters = 2_000_000)

    if sol.retcode != ReturnCode.Success
        return PatientOutcome(pat.id, regimen, NaN, NaN, NaN, NaN,
                              length(missed_days), N_dormant_initial, NaN, NaN)
    end

    u_eot = sol(tx_end)
    B_r_eot = max(u_eot[1], 0.0)
    B_total_eot = sum(max.(u_eot[1:4], 0.0))

    u_12 = sol(365.0)
    B_total_12mo = sum(max.(u_12[1:4], 0.0))

    B_effective = B_total_12mo + N_dormant_eot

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
                          N_dormant_initial, N_dormant_eot, B_effective)
end

# ============================================================================
# 6. Run simulations
# ============================================================================
regimens = [:HRZE, :HPMZ, :HPZ, :REMoxTB]
n_total = N_PATIENTS * length(regimens)

println("\n" * "=" ^ 70)
println("RUNNING: Approach A ODE + 2-parameter dormant clearance")
println("  $(N_PATIENTS) patients × $(length(regimens)) regimens = $(n_total) simulations")
println("=" ^ 70)

n_rng_slots = max(Threads.nthreads() * 2, 16)
thread_rngs = [Random.MersenneTwister(42 + i) for i in 1:n_rng_slots]

outcomes = Vector{PatientOutcome}(undef, n_total)
progress = Threads.Atomic{Int}(0)
t_start = time()

Threads.@threads for idx in 1:n_total
    pat_idx = ((idx - 1) % N_PATIENTS) + 1
    reg_idx = ((idx - 1) ÷ N_PATIENTS) + 1
    pat = patients[pat_idx, :]
    reg = regimens[reg_idx]
    rng = thread_rngs[Threads.threadid()]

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
println("RESULTS: v9b — Approach A + 2-parameter dormant clearance")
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
)

# Save outcomes CSV
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_v9b_outcomes.csv"), outcome_df)
println("\nSaved: results/simulations/vpop_v9b_outcomes.csv")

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

clinical_targets = Dict("HRZE" => (14.6, 3.1), "HPMZ" => (15.5, 5.7),
                        "HPZ" => (17.7, 9.6), "REMoxTB" => (14.0, 8.0))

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

    @printf("  %-10s  %6.1f%%  %6.1f%%  %6.1f%%  %6.1f%%  %7.1f%%  %+9.1fpp  %+9.1fpp\n",
            reg, conv_pct, mean_micro, mean_total, tgt_mic, tgt_tot,
            mean_micro - tgt_mic, mean_total - tgt_tot)

    push!(summary_rows, (regimen=reg, conv_pct=conv_pct, p_micro=mean_micro,
                         p_total=mean_total, tgt_micro=tgt_mic, tgt_total=tgt_tot,
                         delta_micro=mean_micro - tgt_mic, delta_total=mean_total - tgt_tot))
end

# Save summary CSV
summary_df = DataFrame(summary_rows)
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_v9b_summary.csv"), summary_df)
println("\nSaved: results/simulations/vpop_v9b_summary.csv")

# Score
score = sum(abs(r.delta_micro) + abs(r.delta_total) for r in summary_rows)
@printf("\n  Overall deviation score: %.1f pp\n", score)
@printf("  (v9 Approach A was 38.0 pp, Approach B was 24.9 pp)\n")

# ============================================================================
# 9. REMoxTB prediction analysis
# ============================================================================
println("\n" * "=" ^ 70)
println("REMoxTB PREDICTION ANALYSIS")
println("=" ^ 70)
println("  REMoxTB was NOT used for calibration (k_immune_dorm, f_drug_dorm)")
println("  calibrated from HPMZ/HRZE and HPZ/HPMZ ratios only.")
remox_row = summary_rows[4]
@printf("  Predicted P_micro: %.1f%%  (target ≈ 8.0%%)\n", remox_row.p_micro)
@printf("  Predicted P_total: %.1f%%  (target ≈ 14.0%%)\n", remox_row.p_total)
@printf("  Deviation: micro %+.1fpp, total %+.1fpp\n",
        remox_row.delta_micro, remox_row.delta_total)
if abs(remox_row.delta_total) < 3.0
    println("  → REMoxTB prediction within 3pp of clinical target ✅")
else
    println("  → REMoxTB deviation > 3pp (cross-trial comparison, partially expected)")
end

# ============================================================================
# 10. Parameter summary
# ============================================================================
println("\n" * "=" ^ 70)
println("PARAMETER SUMMARY")
println("=" ^ 70)
@printf("  ODE: Approach A (immune engagement, B_ENGAGE=%.0e, N_ENGAGE=%.1f)\n", B_ENGAGE, N_ENGAGE)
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
println("    4. REMoxTB: FREE PREDICTION (not used in calibration)")

println("\n" * "=" ^ 70)
println("Script 07c v9b complete.")
println("=" ^ 70)
