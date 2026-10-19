"""
Script 07c: VPop v9 — Two mechanistic approaches compared.

Both use data-derived P_NON_MICRO from Chang et al. 2024 (Nat Commun):
  HRZE=11.5%, HPMZ=9.8%, HPZ=8.2%, REMoxTB≈10%
  (not-TB-related unfavorable + non-assessable/LTFU)

Target P_MICRO (TB-related unfavorable, Chang 2024):
  HRZE=3.1%, HPMZ=5.7%, HPZ=9.6%, REMoxTB≈8%

Approach A: Immune engagement — immune kill rate depends on bacterial burden.
  When B_total drops below ~10^3, immune activity wanes (loss of antigenic
  stimulation). Post-treatment, immune system cannot sterilize very small
  populations. 4-month arms have more time for bacteria to regrow.

Approach B: 5th bacterial state (B_t, treatment-emergent tolerant).
  Drug stress induces phenotypic tolerance proportional to kill intensity.
  B_t are drug-indifferent and nearly immune-invisible. After treatment
  ends, B_t slowly revert to B_r. More aggressive treatment → more B_t
  accumulation during treatment → but also less B_r remaining.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "immune_interaction.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
using .DrugKillRates, .ImmuneInteraction, .LesionPK

using DifferentialEquations, CSV, DataFrames, Printf, Random, Statistics

println("=" ^ 70)
println("Script 07c: VPop v9 — Approach A vs B comparison")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Load reference data (same as v8)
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
# DATA-DERIVED P_NON_MICRO (Chang et al. 2024 Nat Commun, Study 31 decomposition)
# = (not-TB-related unfavorable + non-assessable/LTFU) / micro-eligible N
# ============================================================================
const P_NON_MICRO = Dict(
    :HRZE    => 0.115,  # (46+42)/768 = 11.5%
    :HPMZ    => 0.098,  # (43+35)/791 = 9.8%
    :HPZ     => 0.082,  # (32+32)/784 = 8.2%
    :REMoxTB => 0.100,  # estimated (4-month RIF regimen, Gillespie 2014)
)

# Dormant model: smaller base (ODE should carry micro signal now)
const F_DORMANT_BASE = 1e-6  # Wayne NRP2 fraction (back to physiological estimate)

println("Data-derived P_NON_MICRO: HRZE=$(P_NON_MICRO[:HRZE]), HPMZ=$(P_NON_MICRO[:HPMZ]), HPZ=$(P_NON_MICRO[:HPZ]), REMoxTB=$(P_NON_MICRO[:REMoxTB])")
println("F_DORMANT_BASE = $F_DORMANT_BASE (physiological)")

# ============================================================================
# 2. Shared bacterial dynamics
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

# ============================================================================
# APPROACH A: Immune engagement ODE
# Immune kill rate scales with burden via Hill function.
# When B_total << B_ENGAGE, immune cannot clear residual bacteria.
# ============================================================================
const B_ENGAGE = 1e3     # burden for half-max immune engagement
const N_ENGAGE = 1.5     # Hill coefficient for engagement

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
    # Burden-dependent immune engagement: immune needs antigen to stay active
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
# APPROACH B: 5th state ODE — treatment-emergent tolerant bacteria
# B_t: formed under drug stress, drug-indifferent, slowly revert post-tx
# ============================================================================
const ALPHA_TOL = 0.005    # fraction of kill flux that enters B_t
const SIGMA_REVERT = 0.003 # B_t→B_r reversion rate (1/day, half-life ~231 days)
const F_IMM_T = 0.01       # immune sensitivity of B_t (nearly invisible)
const F_DRUG_T = 0.02      # drug sensitivity of B_t (highly resistant)

function coupled_bact_5state!(du, u, p, t)
    bp, drug_fn, kp, lp, ip, kp_scales, ec50_scale = p
    B_r  = max(u[1], 0.0); B_nr = max(u[2], 0.0)
    B_i  = max(u[3], 0.0); B_p  = max(u[4], 0.0)
    B_t  = max(u[5], 0.0)
    B_total = B_r + B_nr + B_i + B_p + B_t

    C_plasma  = drug_fn(t)
    k_drug_r  = total_site_kill(C_plasma, :replicating,    kp, lp, kp_scales, ec50_scale)
    k_drug_nr = total_site_kill(C_plasma, :nonreplicating, kp, lp, kp_scales, ec50_scale)
    k_drug_i  = total_site_kill(C_plasma, :intracellular,  kp, lp, kp_scales, ec50_scale)
    k_drug_p  = total_site_kill(C_plasma, :persister,      kp, lp, kp_scales, ec50_scale)

    k_imm = immune_kill_rate(B_total, ip)
    growth = bp.g_r * B_r * (1.0 - B_total / bp.K)

    # Stress-induced tolerance: proportional to drug kill flux across all states
    tol_influx = ALPHA_TOL * (k_drug_r * B_r + k_drug_nr * B_nr +
                              k_drug_i * B_i + k_drug_p * B_p)

    du[1] = growth - k_drug_r * B_r - bp.f_imm_r * k_imm * B_r -
            bp.mu_rn * B_r + bp.mu_nr * B_nr -
            bp.phi_i * B_r + bp.phi_e * B_i -
            bp.sigma_rp * B_r + bp.sigma_pr * B_p +
            SIGMA_REVERT * B_t  # reversion from B_t
    du[2] = bp.mu_rn * B_r - bp.mu_nr * B_nr -
            k_drug_nr * B_nr - bp.f_imm_nr * k_imm * B_nr -
            bp.sigma_np * B_nr + bp.sigma_pn * B_p
    du[3] = bp.phi_i * B_r - bp.phi_e * B_i -
            k_drug_i * B_i - bp.f_imm_i * k_imm * B_i
    du[4] = bp.sigma_rp * B_r + bp.sigma_np * B_nr -
            bp.sigma_pr * B_p - bp.sigma_pn * B_p -
            k_drug_p * B_p - bp.f_imm_p * k_imm * B_p
    du[5] = tol_influx - SIGMA_REVERT * B_t -
            F_DRUG_T * (k_drug_r + k_drug_nr) * B_t -
            F_IMM_T * k_imm * B_t
    nothing
end

# ============================================================================
# 3. Patient sampling (identical to v8, same seed)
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
# 5. Simulation engine — parameterized by approach
# ============================================================================
struct PatientOutcome
    id::Int; regimen::Symbol
    B_total_end_tx::Float64; B_total_12mo::Float64; conversion_day::Float64
    B_r_eot::Float64; B_t_12mo::Float64  # B_t only for approach B
    n_missed_days::Int; N_dormant::Int; B_effective::Float64
end

function simulate_patient(pat, regimen::Symbol, approach::Symbol, kp, lp, rng)
    B0 = 10.0^pat.B_total_0_log10
    n_states = approach == :B ? 5 : 4
    u0_base = [0.50, 0.30, 0.15, 0.05] .* B0
    u0 = n_states == 5 ? vcat(u0_base, [0.0]) : u0_base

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

    lambda_dormant = B0 * F_DORMANT_BASE * pat.dormant_var
    N_dormant = sample_poisson(lambda_dormant, rng)

    kp_scales = Dict{Symbol,Float64}(
        :cellular_granuloma => pat.Kp_granuloma_scale,
        :caseum => pat.Kp_caseum_scale,
        :macrophage => pat.Kp_macrophage_scale)
    ec50_scale = pat.EC50_scale

    conc_fn = make_conc_fn(regimen, pat, missed_days)
    p_ode = (bp, conc_fn, kp, lp, ip, kp_scales, ec50_scale)

    ode_fn = approach == :A ? coupled_bact_engage! : coupled_bact_5state!

    prob = ODEProblem(ode_fn, u0, tspan, p_ode)
    sol = solve(prob, Tsit5();
                saveat = [0.0, 56.0, 119.0, 182.0, 365.0],
                abstol = 1.0, reltol = 1e-4,
                isoutofdomain = (u, p, t) -> any(x -> x < 0, u),
                maxiters = 2_000_000)

    if sol.retcode != ReturnCode.Success
        return PatientOutcome(pat.id, regimen, NaN, NaN, NaN, NaN, NaN,
                              length(missed_days), N_dormant, NaN)
    end

    u_eot = sol(tx_end)
    B_r_eot = max(u_eot[1], 0.0)
    B_total_eot = sum(max.(u_eot[1:min(n_states,4)], 0.0))
    if n_states == 5
        B_total_eot += max(u_eot[5], 0.0)
    end

    u_12 = sol(365.0)
    B_total_12mo = sum(max.(u_12[1:n_states], 0.0))
    B_t_12mo = n_states == 5 ? max(u_12[5], 0.0) : 0.0

    B_effective = B_total_12mo + Float64(N_dormant)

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
                          B_r_eot, B_t_12mo, length(missed_days), N_dormant, B_effective)
end

# ============================================================================
# 6. Run both approaches
# ============================================================================
regimens = [:HRZE, :HPMZ, :HPZ, :REMoxTB]
n_total = N_PATIENTS * length(regimens)

function run_approach(approach::Symbol)
    label = approach == :A ? "Immune Engagement" : "5th State (B_t)"
    println("\n" * "=" ^ 70)
    println("RUNNING APPROACH $approach: $label")
    println("=" ^ 70)

    # Fresh per-thread RNGs (same seeds for reproducibility across approaches)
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

        outcomes[idx] = simulate_patient(pat, reg, approach, kill_params, lesion_params, rng)

        done = Threads.atomic_add!(progress, 1) + 1
        if done % 5000 == 0
            elapsed = time() - t_start
            @printf("  Progress: %d/%d (%.0f/s)\n", done, n_total, done/elapsed)
        end
    end

    elapsed = time() - t_start
    n_failed = count(o -> isnan(o.B_total_12mo), outcomes)
    @printf("Completed %d sims in %.1f s (%.0f/s), %d failed\n", n_total, elapsed, n_total/elapsed, n_failed)

    return outcomes
end

outcomes_A = run_approach(:A)
outcomes_B = run_approach(:B)

# ============================================================================
# 7. Enriched relapse model — calibrate each approach independently
# ============================================================================
function calibrate_and_predict(outcomes, approach_label)
    println("\n" * "=" ^ 70)
    println("RESULTS: $approach_label")
    println("=" ^ 70)

    outcome_df = DataFrame(
        patient_id = [o.id for o in outcomes],
        regimen    = [String(o.regimen) for o in outcomes],
        B_total_eot = [o.B_total_end_tx for o in outcomes],
        B_total_12mo = [o.B_total_12mo for o in outcomes],
        conversion_day = [o.conversion_day for o in outcomes],
        B_r_eot    = [o.B_r_eot for o in outcomes],
        B_t_12mo   = [o.B_t_12mo for o in outcomes],
        N_dormant  = [o.N_dormant for o in outcomes],
        B_effective = [o.B_effective for o in outcomes],
    )

    # Median B_total at key timepoints
    println("\n  Median B_total at end-of-treatment and 12 months:")
    @printf("  %-12s  %14s  %14s  %14s  %14s\n", "Regimen", "B_eot", "B_12mo", "B_eff", "B_t_12mo")
    println("  " * "-" ^ 70)
    for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
        d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
        @printf("  %-12s  %14.4e  %14.4e  %14.4e  %14.4e\n",
                reg, median(d.B_total_eot), median(d.B_total_12mo),
                median(d.B_effective), median(d.B_t_12mo))
    end

    # B_effective quantiles (log10)
    println("\n  B_effective quantiles (log10):")
    @printf("  %-12s  %8s  %8s  %8s  %8s  %8s\n", "Regimen", "P25", "P50", "P75", "P90", "P95")
    println("  " * "-" ^ 55)
    for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
        d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
        vals = log10.(max.(d.B_effective, 1e-15))
        @printf("  %-12s  %8.2f  %8.2f  %8.2f  %8.2f  %8.2f\n",
                reg, quantile(vals, 0.25), quantile(vals, 0.50),
                quantile(vals, 0.75), quantile(vals, 0.90), quantile(vals, 0.95))
    end

    # Calibrate p_escape to HRZE 14.6%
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

    # Predict all regimens
    clinical_targets = Dict("HRZE" => (14.6, 3.1), "HPMZ" => (15.5, 5.7),
                            "HPZ" => (17.7, 9.6), "REMoxTB" => (14.0, 8.0))

    println("\n  " * "-" ^ 95)
    @printf("  %-10s  %7s  %7s  %7s  %8s  %8s  %10s  %10s\n",
            "Regimen", "Conv%", "P_micro", "P_total", "Tgt_mic", "Tgt_tot", "Δ_micro", "Δ_total")
    println("  " * "-" ^ 95)

    results = Dict{String, NamedTuple}()
    for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
        d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
        n_conv = count(x -> !isnan(x) && x <= 56.0, d.conversion_day)
        conv_pct = 100.0 * n_conv / nrow(d)

        p_nm = P_NON_MICRO[Symbol(reg)]
        p_micro = 1.0 .- exp.(-d.B_effective .* p_escape)
        p_total = 1.0 .- (1.0 .- p_micro) .* (1.0 - p_nm)

        mean_micro = 100.0 * mean(p_micro)
        mean_total = 100.0 * mean(p_total)
        tgt_tot, tgt_mic = clinical_targets[reg]

        @printf("  %-10s  %6.1f%%  %6.1f%%  %6.1f%%  %6.1f%%  %7.1f%%  %+9.1fpp  %+9.1fpp\n",
                reg, conv_pct, mean_micro, mean_total, tgt_mic, tgt_tot,
                mean_micro - tgt_mic, mean_total - tgt_tot)

        results[reg] = (conv=conv_pct, micro=mean_micro, total=mean_total,
                        tgt_mic=tgt_mic, tgt_tot=tgt_tot)
    end

    return results, p_escape
end

results_A, pe_A = calibrate_and_predict(outcomes_A, "APPROACH A: Immune Engagement")
results_B, pe_B = calibrate_and_predict(outcomes_B, "APPROACH B: 5th State (B_t)")

# ============================================================================
# 8. Head-to-head comparison
# ============================================================================
println("\n" * "=" ^ 70)
println("HEAD-TO-HEAD COMPARISON")
println("=" ^ 70)

println("\n  Data-derived targets (Chang 2024):")
println("    P_MICRO:     HRZE=3.1%  HPMZ=5.7%  HPZ=9.6%  REMoxTB≈8%")
println("    P_NON_MICRO: HRZE=11.5% HPMZ=9.8%  HPZ=8.2%  REMoxTB≈10%")
println("    P_TOTAL:     HRZE=14.6% HPMZ=15.5% HPZ=17.7% REMoxTB≈14%")

@printf("\n  %-10s  │  %18s  │  %18s  │  %10s\n",
        "Regimen", "Approach A (micro%)", "Approach B (micro%)", "Target mic%")
println("  " * "-" ^ 70)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    rA = results_A[reg]; rB = results_B[reg]
    @printf("  %-10s  │  %6.1f%% (Δ%+5.1f)  │  %6.1f%% (Δ%+5.1f)  │  %6.1f%%\n",
            reg, rA.micro, rA.micro - rA.tgt_mic, rB.micro, rB.micro - rB.tgt_mic, rA.tgt_mic)
end

@printf("\n  %-10s  │  %18s  │  %18s  │  %10s\n",
        "Regimen", "Approach A (total%)", "Approach B (total%)", "Target tot%")
println("  " * "-" ^ 70)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    rA = results_A[reg]; rB = results_B[reg]
    @printf("  %-10s  │  %6.1f%% (Δ%+5.1f)  │  %6.1f%% (Δ%+5.1f)  │  %6.1f%%\n",
            reg, rA.total, rA.total - rA.tgt_tot, rB.total, rB.total - rB.tgt_tot, rA.tgt_tot)
end

@printf("\n  %-10s  │  %12s  │  %12s  │  %12s\n",
        "Regimen", "Conv A", "Conv B", "Clinical")
println("  " * "-" ^ 55)
clin_conv = Dict("HRZE"=>77.0, "HPMZ"=>92.0, "HPZ"=>74.2, "REMoxTB"=>78.5)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    @printf("  %-10s  │  %10.1f%%  │  %10.1f%%  │  %10.1f%%\n",
            reg, results_A[reg].conv, results_B[reg].conv, clin_conv[reg])
end

# Score: sum of |Δ_micro| + |Δ_total| across regimens
score_A = sum(abs(results_A[r].micro - results_A[r].tgt_mic) +
              abs(results_A[r].total - results_A[r].tgt_tot) for r in ["HRZE","HPMZ","HPZ","REMoxTB"])
score_B = sum(abs(results_B[r].micro - results_B[r].tgt_mic) +
              abs(results_B[r].total - results_B[r].tgt_tot) for r in ["HRZE","HPMZ","HPZ","REMoxTB"])

@printf("\n  Overall deviation score (lower is better):\n")
@printf("    Approach A: %.1f pp total deviation\n", score_A)
@printf("    Approach B: %.1f pp total deviation\n", score_B)
winner = score_A < score_B ? "A (Immune Engagement)" : "B (5th State)"
@printf("    Winner: Approach %s\n", winner)

println("\n" * "=" ^ 70)
println("Script 07c complete.")
println("=" ^ 70)
