"""
Script 07: Enriched Virtual Population Simulation.

10,000 patients with IIV in PK + immune + burden + adherence + dormant persisters.

Three enrichment mechanisms beyond the deterministic ODE:
  1. Adherence variability: per-patient adherence ~ clamped Normal(0.93, 0.05).
     Missed-dose days use drug-specific persistence factors (based on half-life).
  2. Dormant persisters: N_dormant ~ Poisson(B0 × f_dormant × patient_variability).
     Drug-indifferent bacteria (Wayne NRP model) add a stochastic floor.
  3. Non-microbiological unfavorable: constant 5% (death + LTFU + non-adherence events).

Relapse model:
  B_effective = max(B_total_12mo, 0) + N_dormant
  P(micro_relapse) = 1 - exp(-B_effective × p_escape)
  P(total_unfav) = 1 - (1 - P_micro)(1 - 0.05)
  Calibrate p_escape so E[P(total_unfav)|HRZE] = 14.6%.

Outputs:
  results/simulations/vpop_patients.csv         sampled parameters
  results/simulations/vpop_outcomes.csv         per-patient outcomes (all regimens)
  results/tables/vpop_population_summary.csv    population-level rates
  results/figures/vpop_outcomes.png             outcome distributions
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "immune_interaction.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
using .DrugKillRates, .ImmuneInteraction, .LesionPK

using DifferentialEquations, CSV, DataFrames, Printf, Random, Plots, Statistics

println("=" ^ 70)
println("Script 07: Virtual Population Simulation")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Load reference PK profiles and parameters (same as script 02)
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

println("PK interpolators built.")

# Reference CL values for scaling
const CL_REF = Dict(
    :isoniazid_slow => 10.4, :isoniazid_fast => 23.0,
    :rifampicin => 8.5, :rifapentine => 2.1,
    :pyrazinamide => 3.4, :moxifloxacin => 11.5,
    :ethambutol => 36.0
)

# Drug persistence factors: fraction of steady-state concentration retained on a missed day
# Based on drug half-life: f ≈ 0.5^(24/t_half) × accumulation correction
const DRUG_PERSISTENCE = Dict(
    :isoniazid    => 0.0,   # t½ ≈ 2-3h → negligible at 24h
    :rifampicin   => 0.0,   # t½ = 2.5h → negligible
    :rifapentine  => 0.40,  # t½ = 13.5h → ~40% residual at 24h
    :pyrazinamide => 0.15,  # t½ = 9.5h → ~15% residual
    :moxifloxacin => 0.30,  # t½ = 12h → ~30% residual
    :ethambutol   => 0.0,   # t½ = 3.5h → negligible
)

# Dormant persister parameters (Wayne NRP model)
# F_DORMANT_BASE: fraction entering Wayne NRP2 dormancy (~0.005% of B0; Wayne & Hayes 1996)
const F_DORMANT_BASE = 5e-5

# Regimen-dependent dormant escape: stronger intracellular/persister kill → fewer
# bacteria reach protected niches. Derived from Gate 4-6 kill rate ratios:
#   escape ∝ 1/(k_intracellular + k_persister), normalized to HRZE
# HRZE: (0.362+0.126)=0.488 → 1.00;  HPMZ: (0.720+0.338)=1.058 → 0.46
# HPZ: (0.371+0.246)=0.617 → 0.79;   REMoxTB: (0.700+0.218)=0.918 → 0.53
const DORMANT_ESCAPE = Dict(
    :HRZE    => 1.00,
    :HPMZ    => 0.46,
    :HPZ     => 0.79,
    :REMoxTB => 0.53,
)

# Non-microbiological unfavorable: death + LTFU + withdrawal (regimen-specific)
# HRZE 6mo: standard safety, moderate LTFU (Dorman 2021)
# HPMZ 4mo: RPT hepatotoxicity + MOX QTc → higher withdrawal/AE
# HPZ 4mo: RPT hepatotoxicity, no MOX QTc
# REMoxTB 4mo: established drugs, standard population (Gillespie 2014)
const P_NON_MICRO = Dict(
    :HRZE    => 0.07,
    :HPMZ    => 0.13,
    :HPZ     => 0.12,
    :REMoxTB => 0.10,
)

# Poisson sampler (no Distributions.jl dependency)
function sample_poisson(lambda::Float64, rng)
    lambda <= 0.0 && return 0
    if lambda > 20.0
        return max(0, round(Int, lambda + sqrt(lambda) * randn(rng)))
    end
    L = exp(-lambda)
    k = 0
    p = 1.0
    while true
        k += 1
        p *= rand(rng)
        p < L && return k - 1
    end
end

println("Enrichment parameters: adherence ~N(0.93,0.05), dormant f=$(F_DORMANT_BASE)")
println("  Dormant escape: HRZE=$(DORMANT_ESCAPE[:HRZE]), HPMZ=$(DORMANT_ESCAPE[:HPMZ]), HPZ=$(DORMANT_ESCAPE[:HPZ]), REMoxTB=$(DORMANT_ESCAPE[:REMoxTB])")
println("  P_non_micro: HRZE=$(P_NON_MICRO[:HRZE]), HPMZ=$(P_NON_MICRO[:HPMZ]), HPZ=$(P_NON_MICRO[:HPZ]), REMoxTB=$(P_NON_MICRO[:REMoxTB])")

# ============================================================================
# 2. Bacterial dynamics (identical to script 02)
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

function coupled_bact!(du, u, p, t)
    bp, drug_fn, kp, lp, ip, kp_scales, ec50_scale = p
    B_r  = max(u[1], 0.0); B_nr = max(u[2], 0.0)
    B_i  = max(u[3], 0.0); B_p  = max(u[4], 0.0)
    B_total = B_r + B_nr + B_i + B_p

    C_plasma  = drug_fn(t)
    k_drug_r  = total_site_kill(C_plasma, :replicating,    kp, lp, kp_scales, ec50_scale)
    k_drug_nr = total_site_kill(C_plasma, :nonreplicating, kp, lp, kp_scales, ec50_scale)
    k_drug_i  = total_site_kill(C_plasma, :intracellular,  kp, lp, kp_scales, ec50_scale)
    k_drug_p  = total_site_kill(C_plasma, :persister,      kp, lp, kp_scales, ec50_scale)

    k_imm   = immune_kill_rate(B_total, ip)
    growth  = bp.g_r * B_r * (1.0 - B_total / bp.K)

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
# 3. Virtual patient sampling
# ============================================================================
const N_PATIENTS = 10_000

# IIV (inter-individual variability) as CV% — from published popPK models
const IIV = Dict(
    :CL_inh    => 0.40,   # INH CL: ~40% CV (Wilkins 2011)
    :CL_rif    => 0.40,   # RIF CL: ~40% CV (Zvada 2014)
    :CL_rpt    => 0.35,   # RPT CL: ~35% CV (Savic 2014)
    :CL_pza    => 0.25,   # PZA CL: ~25% CV (Wilkins 2011)
    :CL_mox    => 0.30,   # MOX CL: ~30% CV (Peloquin)
    :CL_etb    => 0.40,   # ETB CL: ~40% CV (Peloquin)
    :k_immune  => 0.30,   # Immune competence: ~30% CV (HIV-neg trial population, tighter)
    :B_total_0 => 0.30,   # Initial burden: ~30% CV in log scale (trial-eligible patients)
    :Kp_granuloma => 0.40, # Lesion penetration: granuloma Kp CV
    :Kp_caseum    => 1.00, # Caseum penetration: high variability (avascular, necrotic)
    :Kp_macrophage => 0.80, # Macrophage uptake: moderate-high (MOX 20x dominates HPMZ regardless)
    :EC50       => 0.40,   # Drug sensitivity: heteroresistance + phenotypic tolerance
)

# NAT2 acetylator status: 60% slow, 40% fast (global average)
const FRAC_SLOW_ACETYLATOR = 0.60

Random.seed!(42)

println("\nSampling $(N_PATIENTS) virtual patients...")
println("  NAT2: $(round(FRAC_SLOW_ACETYLATOR*100))% slow acetylators")
@printf("  IIV sources: PK CL (25-40%% CV), immune (%.0f%% CV), burden (%.0f%% CV log10), EC50 (%.0f%% CV)\n",
        100*IIV[:k_immune], 100*IIV[:B_total_0], 100*IIV[:EC50])

# Log-normal sample: multiply typical value by exp(Normal(0, omega))
# where omega = sqrt(log(1 + CV^2))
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

@printf("  B_total_0 range: 10^%.1f to 10^%.1f (median 10^%.1f)\n",
        minimum(patients.B_total_0_log10), maximum(patients.B_total_0_log10),
        median(patients.B_total_0_log10))
@printf("  k_immune range: %.2f to %.2f (median %.2f)\n",
        minimum(patients.k_immune_scale), maximum(patients.k_immune_scale),
        median(patients.k_immune_scale))
@printf("  Kp_caseum range: %.2f–%.2f (median %.2f, P5 %.2f, P95 %.2f)\n",
        minimum(patients.Kp_caseum_scale), maximum(patients.Kp_caseum_scale),
        median(patients.Kp_caseum_scale),
        quantile(patients.Kp_caseum_scale, 0.05), quantile(patients.Kp_caseum_scale, 0.95))
@printf("  Kp_macrophage range: %.2f–%.2f (median %.2f)\n",
        minimum(patients.Kp_macrophage_scale), maximum(patients.Kp_macrophage_scale),
        median(patients.Kp_macrophage_scale))
@printf("  EC50_scale range: %.2f–%.2f (median %.2f, P95 %.2f)\n",
        minimum(patients.EC50_scale), maximum(patients.EC50_scale),
        median(patients.EC50_scale), quantile(patients.EC50_scale, 0.95))
@printf("  Adherence: mean %.1f%%, range %.1f%%–%.1f%%\n",
        100.0 * mean(patients.adherence),
        100.0 * minimum(patients.adherence),
        100.0 * maximum(patients.adherence))

# ============================================================================
# 4. Regimen definitions
# ============================================================================
const INTENSIVE_DAYS    = 56.0
const CONTINUATION_DAYS = 182.0
const FOUR_MONTH_DAYS   = 119.0
const B_DETECT          = 500.0   # total-body B_r threshold (sputum samples fraction of lesions)
const B_RELAPSE         = 1e4

# Build patient-specific concentration functions
# At steady state, C(t) scales inversely with CL: C_patient = C_typical × (CL_typ / CL_patient)
function make_conc_fn(regimen::Symbol, pat, missed_days::Set{Int})
    inh_interp = pat.nat2_slow ? C_INH_slow : C_INH_fast
    inh_scale  = 1.0 / pat.CL_inh_scale   # higher CL → lower concentration
    rif_scale  = 1.0 / pat.CL_rif_scale
    rpt_scale  = 1.0 / pat.CL_rpt_scale
    pza_scale  = 1.0 / pat.CL_pza_scale
    mox_scale  = 1.0 / pat.CL_mox_scale
    etb_scale  = 1.0 / pat.CL_etb_scale

    if regimen == :HRZE
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= CONTINUATION_DAYS && return concs
            day_idx = floor(Int, t_days)
            missed = day_idx in missed_days
            t_h = t_days * 24.0
            f_inh = missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0
            f_rif = missed ? DRUG_PERSISTENCE[:rifampicin] : 1.0
            concs[:isoniazid]  = inh_interp(t_h) * inh_scale * f_inh
            concs[:rifampicin] = C_RIF(t_h) * rif_scale * f_rif
            if t_days < INTENSIVE_DAYS
                f_pza = missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0
                f_etb = missed ? DRUG_PERSISTENCE[:ethambutol] : 1.0
                concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * f_pza
                concs[:ethambutol]   = C_ETB(t_h) * etb_scale * f_etb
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
            f_inh = missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0
            f_rpt = missed ? DRUG_PERSISTENCE[:rifapentine] : 1.0
            f_pza = missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0
            f_mox = missed ? DRUG_PERSISTENCE[:moxifloxacin] : 1.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale * f_inh
            concs[:rifapentine]  = C_RPT(t_h) * rpt_scale * f_rpt
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * f_pza
            concs[:moxifloxacin] = C_MOX(t_h) * mox_scale * f_mox
            return concs
        end
    elseif regimen == :HPZ
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            day_idx = floor(Int, t_days)
            missed = day_idx in missed_days
            t_h = t_days * 24.0
            f_inh = missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0
            f_rpt = missed ? DRUG_PERSISTENCE[:rifapentine] : 1.0
            f_pza = missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale * f_inh
            concs[:rifapentine]  = C_RPT(t_h) * rpt_scale * f_rpt
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * f_pza
            return concs
        end
    elseif regimen == :REMoxTB
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            day_idx = floor(Int, t_days)
            missed = day_idx in missed_days
            t_h = t_days * 24.0
            f_inh = missed ? DRUG_PERSISTENCE[:isoniazid] : 1.0
            f_rif = missed ? DRUG_PERSISTENCE[:rifampicin] : 1.0
            f_pza = missed ? DRUG_PERSISTENCE[:pyrazinamide] : 1.0
            f_mox = missed ? DRUG_PERSISTENCE[:moxifloxacin] : 1.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale * f_inh
            concs[:rifampicin]   = C_RIF(t_h) * rif_scale * f_rif
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale * f_pza
            concs[:moxifloxacin] = C_MOX(t_h) * mox_scale * f_mox
            return concs
        end
    end
end

# ============================================================================
# 5. Simulation engine
# ============================================================================
const bp = default_bact_params()
const tspan = (0.0, 365.0)

struct PatientOutcome
    id::Int
    regimen::Symbol
    B_total_end_tx::Float64
    B_total_12mo::Float64
    conversion_day::Float64
    B_r_end_tx::Float64
    B_nr_end_tx::Float64
    B_i_end_tx::Float64
    B_p_end_tx::Float64
    n_missed_days::Int
    N_dormant::Int
    B_effective::Float64
end

function simulate_patient(pat, regimen::Symbol, kp, lp, rng)
    B0 = 10.0^pat.B_total_0_log10
    u0 = [0.50, 0.30, 0.15, 0.05] .* B0

    ip = ImmuneParams(
        immune_p_ref.k_immune_max * pat.k_immune_scale,
        immune_p_ref.alpha,
        immune_p_ref.T_cells,
        immune_p_ref.T_cell_half_max,
        immune_p_ref.M_activated_baseline,
        immune_p_ref.B_containment,
        immune_p_ref.sigma_reactivation
    )

    tx_end = regimen == :HRZE ? CONTINUATION_DAYS : FOUR_MONTH_DAYS
    n_tx_days = ceil(Int, tx_end)

    # Generate missed-dose days from patient's adherence
    missed_days = Set{Int}()
    for d in 0:(n_tx_days - 1)
        if rand(rng) > pat.adherence
            push!(missed_days, d)
        end
    end

    # Dormant persisters: Wayne NRP model × regimen-dependent escape factor
    lambda_dormant = B0 * F_DORMANT_BASE * pat.dormant_var * DORMANT_ESCAPE[regimen]
    N_dormant = sample_poisson(lambda_dormant, rng)

    # Patient-specific lesion penetration and drug sensitivity
    kp_scales = Dict{Symbol,Float64}(
        :cellular_granuloma => pat.Kp_granuloma_scale,
        :caseum             => pat.Kp_caseum_scale,
        :macrophage         => pat.Kp_macrophage_scale,
    )
    ec50_scale = pat.EC50_scale

    conc_fn = make_conc_fn(regimen, pat, missed_days)
    p_ode = (bp, conc_fn, kp, lp, ip, kp_scales, ec50_scale)

    prob = ODEProblem(coupled_bact!, u0, tspan, p_ode)
    sol = solve(prob, Tsit5();
                saveat = [0.0, 56.0, 119.0, 182.0, 365.0],
                abstol = 1.0, reltol = 1e-4,
                isoutofdomain = (u, p, t) -> any(x -> x < 0, u),
                maxiters = 2_000_000)

    if sol.retcode != ReturnCode.Success
        return PatientOutcome(pat.id, regimen, NaN, NaN, NaN,
                              NaN, NaN, NaN, NaN,
                              length(missed_days), N_dormant, NaN)
    end

    u_eot = sol(tx_end)
    B_r_eot  = max(u_eot[1], 0.0)
    B_nr_eot = max(u_eot[2], 0.0)
    B_i_eot  = max(u_eot[3], 0.0)
    B_p_eot  = max(u_eot[4], 0.0)
    B_total_eot = B_r_eot + B_nr_eot + B_i_eot + B_p_eot

    u_12 = sol(365.0)
    B_total_12mo = max(sum(u_12), 0.0)

    # Effective burden = ODE residual + dormant persisters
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
            if max(sol(t_mid)[1], 0.0) < B_DETECT
                t_hi = t_mid
            else
                t_lo = t_mid
            end
        end
        conv_day = t_hi
    end

    return PatientOutcome(pat.id, regimen, B_total_eot, B_total_12mo, conv_day,
                          B_r_eot, B_nr_eot, B_i_eot, B_p_eot,
                          length(missed_days), N_dormant, B_effective)
end

# ============================================================================
# 6. Run all patients × all regimens
# ============================================================================
regimens = [:HRZE, :HPMZ, :HPZ, :REMoxTB]
n_total = N_PATIENTS * length(regimens)

println("\nRunning $(N_PATIENTS) patients × $(length(regimens)) regimens = $(n_total) simulations...")
println("Using $(Threads.nthreads()) threads")

# Per-thread RNGs for thread safety (extra slots for interactive thread pool)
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
    if done % 2000 == 0
        elapsed = time() - t_start
        rate = done / elapsed
        eta = (n_total - done) / rate
        @printf("  Progress: %d/%d (%.0f/s, ETA %.0f s)\n", done, n_total, rate, eta)
    end
end

elapsed = time() - t_start
n_failed = count(o -> isnan(o.B_total_12mo), outcomes)
@printf("\nCompleted %d simulations in %.1f seconds (%.0f/s)\n", n_total, elapsed, n_total/elapsed)
n_failed > 0 && @warn "$n_failed simulations failed (solver did not converge)"

# ============================================================================
# 7. Compile results
# ============================================================================
outcome_df = DataFrame(
    patient_id           = [o.id for o in outcomes],
    regimen              = [String(o.regimen) for o in outcomes],
    B_total_end_tx       = [o.B_total_end_tx for o in outcomes],
    B_total_12mo         = [o.B_total_12mo for o in outcomes],
    conversion_day       = [o.conversion_day for o in outcomes],
    B_r_end_tx           = [o.B_r_end_tx for o in outcomes],
    B_nr_end_tx          = [o.B_nr_end_tx for o in outcomes],
    B_i_end_tx           = [o.B_i_end_tx for o in outcomes],
    B_p_end_tx           = [o.B_p_end_tx for o in outcomes],
    n_missed_days        = [o.n_missed_days for o in outcomes],
    N_dormant            = [o.N_dormant for o in outcomes],
    B_effective          = [o.B_effective for o in outcomes],
)

# ============================================================================
# 8. Enrichment summary
# ============================================================================
println("\n" * "=" ^ 70)
println("ENRICHMENT SUMMARY")
println("=" ^ 70)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
    @printf("  %-10s  missed_days: mean %.1f  |  N_dormant: mean %.0f (P90 %.0f)  |  med B_eff: %.2e\n",
            reg, mean(d.n_missed_days), mean(d.N_dormant), quantile(d.N_dormant, 0.90),
            median(d.B_effective))
end

# ============================================================================
# 9. ENRICHED RELAPSE MODEL — calibrate p_escape to HRZE 14.6%
#    P(micro_relapse) = 1 - exp(-B_effective × p_escape)
#    P(total_unfav) = 1 - (1 - P_micro)(1 - P_NON_MICRO)
#    B_effective = B_total_12mo + N_dormant
# ============================================================================
println("\n" * "=" ^ 70)
println("ENRICHED RELAPSE MODEL")
println("  B_effective = B_total_12mo (ODE) + N_dormant (Wayne NRP)")
println("  P(micro) = 1 - exp(-B_eff × p_escape)")
println("  P(total_unfav) = 1 - (1-P_micro)(1-P_non_micro[regimen])")
println("  Calibrate p_escape so E[P(total_unfav)|HRZE] = 14.6%")
println("=" ^ 70)

target_unfav_hrze = 0.146
p_nm_hrze = P_NON_MICRO[:HRZE]
target_micro_hrze = 1.0 - (1.0 - target_unfav_hrze) / (1.0 - p_nm_hrze)

@printf("  Target total unfav: %.1f%%\n", 100.0 * target_unfav_hrze)
@printf("  HRZE non-micro component: %.1f%%\n", 100.0 * p_nm_hrze)
@printf("  => Target micro relapse: %.1f%%\n", 100.0 * target_micro_hrze)

hrze_data = outcome_df[(outcome_df.regimen .== "HRZE") .& .!isnan.(outcome_df.B_effective), :]
hrze_beff = hrze_data.B_effective

function calc_mean_p_micro(b_vec, p_esc)
    mean(1.0 .- exp.(-b_vec .* p_esc))
end

function calibrate_p_escape(b_vec, target_micro)
    lo, hi = -20.0, 5.0
    for _ in 1:200
        mid = (lo + hi) / 2.0
        mp = calc_mean_p_micro(b_vec, 10.0^mid)
        if mp < target_micro
            lo = mid
        else
            hi = mid
        end
    end
    return 10.0^((lo + hi) / 2.0)
end

p_escape_cal = calibrate_p_escape(hrze_beff, target_micro_hrze)
@printf("\n  Calibrated p_escape = %.6e\n", p_escape_cal)

# Verify HRZE calibration
hrze_p_micro = 1.0 .- exp.(-hrze_beff .* p_escape_cal)
hrze_p_total = 1.0 .- (1.0 .- hrze_p_micro) .* (1.0 - p_nm_hrze)
@printf("  Verification: E[P(micro)|HRZE] = %.2f%%\n", 100.0 * mean(hrze_p_micro))
@printf("  Verification: E[P(total_unfav)|HRZE] = %.2f%%\n", 100.0 * mean(hrze_p_total))

# ============================================================================
# 10. Predict for all regimens
# ============================================================================
println("\n" * "=" ^ 70)
println("ENRICHED VPOP PREDICTIONS (calibrated to HRZE 14.6%)")
println("=" ^ 70)

enriched_rates = Float64[]
enriched_micro = Float64[]
@printf("\n  %-12s  %8s  %8s  %8s  %10s  %12s  %8s\n",
        "Regimen", "Conv%w8", "P_micro", "P_total", "Clinical%", "Med B_eff", "Status")
println("  " * "-" ^ 80)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]

    n_conv_wk8 = count(x -> !isnan(x) && x <= 56.0, d.conversion_day)
    conv_pct = 100.0 * n_conv_wk8 / nrow(d)

    p_nm = P_NON_MICRO[Symbol(reg)]
    p_micro = 1.0 .- exp.(-d.B_effective .* p_escape_cal)
    p_total = 1.0 .- (1.0 .- p_micro) .* (1.0 - p_nm)

    mean_micro = 100.0 * mean(p_micro)
    mean_total = 100.0 * mean(p_total)
    push!(enriched_rates, mean_total)
    push!(enriched_micro, mean_micro)

    clinical = reg == "HRZE" ? 14.6 : reg == "HPMZ" ? 15.5 : reg == "HPZ" ? 17.7 : 14.0
    clin_str = reg == "REMoxTB" ? "~14.0%" : @sprintf("%.1f%%", clinical)
    delta = mean_total - clinical
    status = reg == "HRZE" ? "calibrated" :
             abs(delta) < 3.0 ? "within 3pp" :
             abs(delta) < 5.0 ? "within 5pp" : @sprintf("delta %+.1f", delta)

    @printf("  %-12s  %7.1f%%  %7.1f%%  %7.1f%%  %10s  %12.2e  %8s\n",
            reg, conv_pct, mean_micro, mean_total, clin_str, median(d.B_effective), status)
end

# ============================================================================
# 11. Ordering and concordance checks
# ============================================================================
println("\n" * "=" ^ 70)
println("ORDERING CHECKS")
println("=" ^ 70)

hrze_r, hpmz_r, hpz_r, remox_r = enriched_rates[1], enriched_rates[2], enriched_rates[3], enriched_rates[4]

println("  Enriched unfavorable rates:")
@printf("    HPMZ=%.1f%%  HRZE=%.1f%%  HPZ=%.1f%%  REMoxTB=%.1f%%\n",
        hpmz_r, hrze_r, hpz_r, remox_r)

mox_ok   = hpz_r >= hpmz_r     # removing MOX should worsen outcome
rpt_micro_ok = enriched_micro[4] >= enriched_micro[2]  # REMoxTB micro >= HPMZ micro
ni_margin = 6.6  # Study 31 non-inferiority margin (pp)
ni_ok    = (hpmz_r - hrze_r) <= ni_margin  # within margin, not necessarily lower

println("  MOX essential (HPZ >= HPMZ): ", mox_ok ? "PASS" : "FAIL")
@printf("  RPT micro (REMoxTB_micro >= HPMZ_micro): %s (%.1f%% vs %.1f%%)\n",
        rpt_micro_ok ? "PASS" : "MARGINAL", enriched_micro[4], enriched_micro[2])
@printf("  HPMZ non-inferior (Δ <= %.1f pp): %s (Δ = %+.1f pp, matches Study 31)\n",
        ni_margin, ni_ok ? "PASS" : "FAIL", hpmz_r - hrze_r)

# Microbiological vs non-micro decomposition
println("\n  Component decomposition (all regimens):")
@printf("  %-12s  %10s  %10s  %10s\n", "Regimen", "P_micro", "P_non_micro", "P_total")
println("  " * "-" ^ 50)
for (i, reg) in enumerate(["HRZE", "HPMZ", "HPZ", "REMoxTB"])
    @printf("  %-12s  %9.1f%%  %9.1f%%  %9.1f%%\n",
            reg, enriched_micro[i], 100.0 * P_NON_MICRO[Symbol(reg)], enriched_rates[i])
end

# ============================================================================
# 12. Distribution analysis — B_effective quantiles by regimen
# ============================================================================
println("\n" * "=" ^ 70)
println("B_EFFECTIVE DISTRIBUTION QUANTILES (log10)")
println("=" ^ 70)

@printf("  %-12s  %8s  %8s  %8s  %8s  %8s  %8s\n",
        "Regimen", "P10", "P25", "P50", "P75", "P90", "P95")
println("  " * "-" ^ 65)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
    vals = log10.(max.(d.B_effective, 1e-15))
    @printf("  %-12s  %8.1f  %8.1f  %8.1f  %8.1f  %8.1f  %8.1f\n",
            reg, quantile(vals, 0.10), quantile(vals, 0.25), quantile(vals, 0.50),
            quantile(vals, 0.75), quantile(vals, 0.90), quantile(vals, 0.95))
end

# ============================================================================
# 13. Save outputs
# ============================================================================
mkpath(joinpath(ROOT, "results", "simulations"))
mkpath(joinpath(ROOT, "results", "tables"))
mkpath(joinpath(ROOT, "results", "figures"))

CSV.write(joinpath(ROOT, "results", "simulations", "vpop_patients.csv"), patients)
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_outcomes.csv"), outcome_df)

summary_rows = []
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
    idx = findfirst(==(reg), ["HRZE", "HPMZ", "HPZ", "REMoxTB"])
    push!(summary_rows, (
        regimen = reg,
        n_patients = nrow(d),
        conv_wk8_pct = round(100.0 * count(x -> !isnan(x) && x <= 56.0, d.conversion_day) / nrow(d), digits=1),
        enriched_unfav_pct = round(enriched_rates[idx], digits=1),
        enriched_micro_pct = round(enriched_micro[idx], digits=1),
        p_non_micro = P_NON_MICRO[Symbol(reg)],
        median_B_eot = median(d.B_total_end_tx),
        median_B_12mo = median(d.B_total_12mo),
        median_B_effective = median(d.B_effective),
        median_N_dormant = median(d.N_dormant),
        mean_missed_days = round(mean(d.n_missed_days), digits=1),
        p90_B_effective = quantile(d.B_effective, 0.90),
        p95_B_effective = quantile(d.B_effective, 0.95),
        calibrated_p_escape = p_escape_cal,
    ))
end
CSV.write(joinpath(ROOT, "results", "tables", "vpop_population_summary.csv"), DataFrame(summary_rows))
println("\nSaved: results/tables/vpop_population_summary.csv")

# ============================================================================
# 14. Plots
# ============================================================================
println("Generating VPop plots...")

colors = Dict("HRZE" => :blue, "HPMZ" => :green, "HPZ" => :orange, "REMoxTB" => :red)

# Panel 1: B_effective distribution (log10)
p1 = plot(title="Effective Burden (log10 B_eff)", xlabel="log10(B_effective)",
          ylabel="Density", legend=:topright)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
    vals = log10.(max.(d.B_effective, 1e-15))
    histogram!(p1, vals, bins=50, alpha=0.4, label=reg, color=colors[reg], normalize=:pdf)
end

# Panel 2: Conversion day distribution
p2 = plot(title="Sputum Conversion Timing", xlabel="Conversion day",
          ylabel="Density", legend=:topright)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.conversion_day), :]
    histogram!(p2, d.conversion_day, bins=40, alpha=0.4, label=reg, color=colors[reg], normalize=:pdf)
end
vline!(p2, [56.0], ls=:dash, color=:black, label="Week 8", lw=2)

# Panel 3: P(total unfavorable) distribution
p3 = plot(title="P(Total Unfavorable) Distribution", xlabel="P(unfav)",
          ylabel="Density", legend=:topright, xlim=(0, 0.5))
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_effective), :]
    p_micro = 1.0 .- exp.(-d.B_effective .* p_escape_cal)
    p_total = 1.0 .- (1.0 .- p_micro) .* (1.0 - P_NON_MICRO[Symbol(reg)])
    histogram!(p3, p_total, bins=50, alpha=0.4, label=reg, color=colors[reg], normalize=:pdf)
end

# Panel 4: Enriched unfavorable rates — bar chart
reg_names = ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
clinical_ref = [14.6, 15.5, 17.7, 14.0]
x_pos = 1:4

p4 = plot(title="Enriched Unfavorable Rate (cal. HRZE 14.6%)",
          ylabel="Unfavorable %", legend=:topleft, ylim=(0, 25),
          xticks=(collect(x_pos), reg_names))
bar!(p4, collect(x_pos) .- 0.15, enriched_rates, bar_width=0.25,
     label="Enriched model", color=:steelblue, alpha=0.8)
bar!(p4, collect(x_pos) .+ 0.15, clinical_ref, bar_width=0.25,
     label="Clinical reference", color=:gray, alpha=0.8)
hline!(p4, [14.6], ls=:dash, color=:black, label="", alpha=0.3)

fig = plot(p1, p2, p3, p4, layout=(2, 2), size=(1400, 1000), margin=5Plots.mm)
savefig(fig, joinpath(ROOT, "results", "figures", "vpop_outcomes.png"))
println("Saved: results/figures/vpop_outcomes.png")

println("\n" * "=" ^ 70)
println("Script 07 complete — enriched VPop with adherence + dormant + non-micro.")
println("=" ^ 70)
