"""
Script 07: Virtual population simulation — two approaches.

Approach A: Deterministic threshold VPop
  10,000 patients with IIV in PK + immune + burden.
  Relapse = B_total > 10^4 at 12 months (binary).

Approach B: Probabilistic relapse VPop
  Same 10,000 patients, same ODE through treatment.
  After treatment: analytical P(relapse) based on residual burden,
  immune capacity, and stochastic persister reactivation rate.
  Captures the biological reality that relapse is a probabilistic event.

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

function site_drug_kill(drug::Symbol, subpop::Symbol, C_plasma::Float64, kp, lp)
    key_k = (drug, subpop)
    haskey(kp, key_k) || return 0.0
    site  = SUBPOP_SITE[subpop]
    key_l = (drug, site)
    C_free = haskey(lp, key_l) ? C_plasma * lp[key_l].fu * lp[key_l].Kp : C_plasma
    return emax_kill(C_free, kp[key_k])
end

function total_site_kill(C_dict::Dict{Symbol,Float64}, subpop::Symbol, kp, lp)
    s = 0.0
    for (drug, C_p) in C_dict
        s += site_drug_kill(drug, subpop, C_p, kp, lp)
    end
    return s
end

function coupled_bact!(du, u, p, t)
    bp, drug_fn, kp, lp, ip = p
    B_r  = max(u[1], 0.0); B_nr = max(u[2], 0.0)
    B_i  = max(u[3], 0.0); B_p  = max(u[4], 0.0)
    B_total = B_r + B_nr + B_i + B_p

    C_plasma  = drug_fn(t)
    k_drug_r  = total_site_kill(C_plasma, :replicating,    kp, lp)
    k_drug_nr = total_site_kill(C_plasma, :nonreplicating, kp, lp)
    k_drug_i  = total_site_kill(C_plasma, :intracellular,  kp, lp)
    k_drug_p  = total_site_kill(C_plasma, :persister,      kp, lp)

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
    :k_immune  => 0.50,   # Immune competence: ~50% CV (high — reflects HIV-neg range)
    :B_total_0 => 0.50,   # Initial burden: ~50% CV in log scale
)

# NAT2 acetylator status: 60% slow, 40% fast (global average)
const FRAC_SLOW_ACETYLATOR = 0.60

Random.seed!(42)

println("\nSampling $(N_PATIENTS) virtual patients...")
println("  NAT2: $(round(FRAC_SLOW_ACETYLATOR*100))% slow acetylators")
println("  IIV sources: PK CL (25-40% CV), immune (50% CV), burden (50% CV)")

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
    B_total_0_log10 = [8.0 + randn() * 0.5 for _ in 1:N_PATIENTS],
)

@printf("  B_total_0 range: 10^%.1f to 10^%.1f (median 10^%.1f)\n",
        minimum(patients.B_total_0_log10), maximum(patients.B_total_0_log10),
        median(patients.B_total_0_log10))
@printf("  k_immune range: %.2f to %.2f (median %.2f)\n",
        minimum(patients.k_immune_scale), maximum(patients.k_immune_scale),
        median(patients.k_immune_scale))

# ============================================================================
# 4. Regimen definitions
# ============================================================================
const INTENSIVE_DAYS    = 56.0
const CONTINUATION_DAYS = 182.0
const FOUR_MONTH_DAYS   = 119.0
const B_DETECT          = 100.0
const B_RELAPSE         = 1e4

# Build patient-specific concentration functions
# At steady state, C(t) scales inversely with CL: C_patient = C_typical × (CL_typ / CL_patient)
function make_conc_fn(regimen::Symbol, pat)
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
            t_h = t_days * 24.0
            concs[:isoniazid]  = inh_interp(t_h) * inh_scale
            concs[:rifampicin] = C_RIF(t_h) * rif_scale
            if t_days < INTENSIVE_DAYS
                concs[:pyrazinamide] = C_PZA(t_h) * pza_scale
                concs[:ethambutol]   = C_ETB(t_h) * etb_scale
            end
            return concs
        end
    elseif regimen == :HPMZ
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            t_h = t_days * 24.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale
            concs[:rifapentine]  = C_RPT(t_h) * rpt_scale
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale
            concs[:moxifloxacin] = C_MOX(t_h) * mox_scale
            return concs
        end
    elseif regimen == :HPZ
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            t_h = t_days * 24.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale
            concs[:rifapentine]  = C_RPT(t_h) * rpt_scale
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale
            return concs
        end
    elseif regimen == :REMoxTB
        return function(t_days::Float64)
            concs = Dict{Symbol, Float64}()
            t_days >= FOUR_MONTH_DAYS && return concs
            t_h = t_days * 24.0
            concs[:isoniazid]    = inh_interp(t_h) * inh_scale
            concs[:rifampicin]   = C_RIF(t_h) * rif_scale
            concs[:pyrazinamide] = C_PZA(t_h) * pza_scale
            concs[:moxifloxacin] = C_MOX(t_h) * mox_scale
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
    relapse_deterministic::Bool   # Approach A: B_total > 10^4 at 12mo
    p_relapse_stochastic::Float64 # Approach B: analytical probability
    B_r_end_tx::Float64
    B_nr_end_tx::Float64
    B_i_end_tx::Float64
    B_p_end_tx::Float64
end

function simulate_patient(pat, regimen::Symbol, kp, lp)
    # Patient-specific initial burden
    B0 = 10.0^pat.B_total_0_log10
    u0 = [0.50, 0.30, 0.15, 0.05] .* B0  # same fractional distribution

    # Patient-specific immune parameters
    ip = ImmuneParams(
        immune_p_ref.k_immune_max * pat.k_immune_scale,
        immune_p_ref.alpha,
        immune_p_ref.T_cells,
        immune_p_ref.T_cell_half_max,
        immune_p_ref.M_activated_baseline,
        immune_p_ref.B_containment,
        immune_p_ref.sigma_reactivation
    )

    conc_fn = make_conc_fn(regimen, pat)
    p_ode = (bp, conc_fn, kp, lp, ip)

    prob = ODEProblem(coupled_bact!, u0, tspan, p_ode)
    sol = solve(prob, Tsit5();
                saveat = [0.0, 56.0, 119.0, 182.0, 365.0],
                abstol = 1.0, reltol = 1e-4,
                isoutofdomain = (u, p, t) -> any(x -> x < 0, u),
                maxiters = 2_000_000)

    if sol.retcode != ReturnCode.Success
        return PatientOutcome(pat.id, regimen, NaN, NaN, NaN, false, NaN,
                              NaN, NaN, NaN, NaN)
    end

    tx_end = regimen == :HRZE ? CONTINUATION_DAYS : FOUR_MONTH_DAYS

    # End-of-treatment state
    u_eot = sol(tx_end)
    B_r_eot  = max(u_eot[1], 0.0)
    B_nr_eot = max(u_eot[2], 0.0)
    B_i_eot  = max(u_eot[3], 0.0)
    B_p_eot  = max(u_eot[4], 0.0)
    B_total_eot = B_r_eot + B_nr_eot + B_i_eot + B_p_eot

    # 12-month state
    u_12 = sol(365.0)
    B_total_12mo = max(sum(u_12), 0.0)

    # Approach A: deterministic relapse threshold
    relapse_det = B_total_12mo > B_RELAPSE

    # Approach B: probabilistic relapse
    # P(relapse) = 1 - exp(-lambda)
    # lambda = N_residual × sigma_reactivation × T_post × (1 - p_intercept)
    # where p_intercept = immune_capacity / (immune_capacity + g_r)
    # This models: each residual bacterium reactivates at rate sigma,
    # immune system intercepts each reactivation with probability p_intercept,
    # relapse occurs if ANY bacterium escapes interception and regrows.
    sigma_r = ip.sigma_reactivation
    T_post_days = 365.0 - tx_end
    k_imm_eot = immune_kill_rate(B_total_eot, ip)
    p_intercept = k_imm_eot / (k_imm_eot + bp.g_r)
    lambda = B_total_eot * sigma_r * T_post_days * (1.0 - p_intercept)
    p_relapse = 1.0 - exp(-lambda)

    # Sputum conversion (B_r < B_DETECT)
    conv_day = NaN
    for t_check in [56.0, 119.0, 182.0, 365.0]
        t_check > tx_end + 30 && break
        if max(sol(t_check)[1], 0.0) < B_DETECT
            conv_day = t_check
            break
        end
    end
    # Refine conversion day with bisection if converted between checkpoints
    if !isnan(conv_day) && conv_day > 0.0
        t_lo = conv_day == 56.0 ? 0.0 : (conv_day == 119.0 ? 56.0 : 119.0)
        t_hi = conv_day
        for _ in 1:10  # bisection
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
                          relapse_det, p_relapse,
                          B_r_eot, B_nr_eot, B_i_eot, B_p_eot)
end

# ============================================================================
# 6. Run all patients × all regimens
# ============================================================================
regimens = [:HRZE, :HPMZ, :HPZ, :REMoxTB]
n_total = N_PATIENTS * length(regimens)

println("\nRunning $(N_PATIENTS) patients × $(length(regimens)) regimens = $(n_total) simulations...")
println("Using $(Threads.nthreads()) threads")

outcomes = Vector{PatientOutcome}(undef, n_total)
progress = Threads.Atomic{Int}(0)
t_start = time()

Threads.@threads for idx in 1:n_total
    pat_idx = ((idx - 1) % N_PATIENTS) + 1
    reg_idx = ((idx - 1) ÷ N_PATIENTS) + 1
    pat = patients[pat_idx, :]
    reg = regimens[reg_idx]

    outcomes[idx] = simulate_patient(pat, reg, kill_params, lesion_params)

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
    relapse_deterministic = [o.relapse_deterministic for o in outcomes],
    p_relapse_stochastic = [o.p_relapse_stochastic for o in outcomes],
    B_r_end_tx           = [o.B_r_end_tx for o in outcomes],
    B_nr_end_tx          = [o.B_nr_end_tx for o in outcomes],
    B_i_end_tx           = [o.B_i_end_tx for o in outcomes],
    B_p_end_tx           = [o.B_p_end_tx for o in outcomes],
)

# ============================================================================
# 8. Population-level summary — both approaches
# ============================================================================
# 8. Raw model output (pre-calibration)
# ============================================================================
println("\n" * "=" ^ 70)
println("RAW MODEL OUTPUT (before calibration)")
println("=" ^ 70)

@printf("  %-15s  %10s  %12s  %12s  %12s  %10s\n",
        "Regimen", "Conv wk8%", "Med B_eot", "P90 B_eot", "Med B_12mo", "Clinical%")
println("  " * "-" ^ 80)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]

    n_conv_wk8 = count(x -> !isnan(x) && x <= 56.0, d.conversion_day)
    conv_pct = 100.0 * n_conv_wk8 / nrow(d)

    med_b_eot = median(d.B_total_end_tx)
    p90_b_eot = quantile(d.B_total_end_tx, 0.90)
    med_b_12mo = median(d.B_total_12mo)

    clinical = reg == "HRZE" ? "14.6%" :
               reg == "HPMZ" ? "15.5%" :
               reg == "HPZ"  ? "17.7%" : "~14%"

    @printf("  %-15s  %9.1f%%  %12.2e  %12.2e  %12.2e  %10s\n",
            reg, conv_pct, med_b_eot, p90_b_eot, med_b_12mo, clinical)
end

# ============================================================================
# 9. CALIBRATED Approach A: HRZE-calibrated deterministic threshold
#    Principle: find threshold T such that P(B_12mo > T | HRZE) = 14.6%
#    Then PREDICT for HPMZ, HPZ, REMoxTB without refitting.
# ============================================================================
println("\n" * "=" ^ 70)
println("APPROACH A: HRZE-CALIBRATED DETERMINISTIC THRESHOLD")
println("  Calibrate threshold to HRZE 14.6%, then predict alternatives")
println("=" ^ 70)

target_unfav_hrze = 0.146
hrze_data = outcome_df[(outcome_df.regimen .== "HRZE") .& .!isnan.(outcome_df.B_total_12mo), :]
T_cal = quantile(hrze_data.B_total_12mo, 1.0 - target_unfav_hrze)
@printf("  Calibrated threshold: B_total_12mo > %.4e\n", T_cal)
@printf("  (= HRZE %.1fth percentile of 12-month burden)\n\n", 100.0 * (1.0 - target_unfav_hrze))

approach_a_rates = Float64[]
@printf("  %-15s  %10s  %10s  %10s  %12s\n",
        "Regimen", "Unfav%", "Clinical%", "Status", "Note")
println("  " * "-" ^ 65)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
    n_unfav = count(x -> x > T_cal, d.B_total_12mo)
    pct = 100.0 * n_unfav / nrow(d)
    push!(approach_a_rates, pct)

    clinical = reg == "HRZE" ? 14.6 : reg == "HPMZ" ? 15.5 : reg == "HPZ" ? 17.7 : 14.0
    clin_str = reg == "REMoxTB" ? "~14.0%" : @sprintf("%.1f%%", clinical)
    status = reg == "HRZE" ? "calibration" :
             abs(pct - clinical) < 5.0 ? "within 5pp" : "deviation"
    note = reg == "HRZE" ? "target" : "prediction"

    @printf("  %-15s  %9.1f%%  %10s  %10s  %12s\n", reg, pct, clin_str, status, note)
end

# ============================================================================
# 10. CALIBRATED Approach B: probabilistic relapse from 12-month burden
#     P(relapse) = 1 - exp(-B_total_12mo * p_escape)
#     p_escape calibrated so E[P(relapse)|HRZE] = 14.6%
# ============================================================================
println("\n" * "=" ^ 70)
println("APPROACH B: HRZE-CALIBRATED PROBABILISTIC RELAPSE")
println("  P(relapse) = 1 - exp(-B_12mo * p_escape)")
println("  Calibrate p_escape to HRZE 14.6%, then predict alternatives")
println("=" ^ 70)

hrze_b12 = hrze_data.B_total_12mo

function calc_mean_p_relapse(b_vec, p_esc)
    mean(1.0 .- exp.(-b_vec .* p_esc))
end

function calibrate_p_escape(b_vec, target)
    lo, hi = -20.0, 5.0
    for _ in 1:200
        mid = (lo + hi) / 2.0
        mp = calc_mean_p_relapse(b_vec, 10.0^mid)
        if mp < target
            lo = mid
        else
            hi = mid
        end
    end
    return 10.0^((lo + hi) / 2.0)
end

p_escape_cal = calibrate_p_escape(hrze_b12, target_unfav_hrze)
@printf("  Calibrated p_escape = %.6e\n", p_escape_cal)
@printf("  Verification: E[P(relapse)|HRZE] = %.2f%%\n\n",
        100.0 * calc_mean_p_relapse(hrze_b12, p_escape_cal))

approach_b_rates = Float64[]
@printf("  %-15s  %10s  %12s  %10s  %12s\n",
        "Regimen", "E[Unfav%]", "Med P(rel)", "Clinical%", "Note")
println("  " * "-" ^ 65)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
    p_rel = 1.0 .- exp.(-d.B_total_12mo .* p_escape_cal)
    expected_unfav = 100.0 * mean(p_rel)
    med_p = median(p_rel)
    push!(approach_b_rates, expected_unfav)

    clinical = reg == "HRZE" ? 14.6 : reg == "HPMZ" ? 15.5 : reg == "HPZ" ? 17.7 : 14.0
    clin_str = reg == "REMoxTB" ? "~14.0%" : @sprintf("%.1f%%", clinical)
    note = reg == "HRZE" ? "target" : "prediction"

    @printf("  %-15s  %9.1f%%  %12.4e  %10s  %12s\n",
            reg, expected_unfav, med_p, clin_str, note)
end

# ============================================================================
# 11. Concordance and ordering
# ============================================================================
println("\n" * "=" ^ 70)
println("CONCORDANCE: Approach A vs B (both calibrated to HRZE)")
println("=" ^ 70)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    idx = findfirst(==( reg), ["HRZE", "HPMZ", "HPZ", "REMoxTB"])
    @printf("  %-15s  A: %5.1f%%   B: %5.1f%%   Delta: %+.1f pp\n",
            reg, approach_a_rates[idx], approach_b_rates[idx],
            approach_b_rates[idx] - approach_a_rates[idx])
end

println("\n  Ordering check (critical validation — both approaches should show):")
println("    HPMZ <= HRZE <= HPZ  (moxifloxacin essential)")
println("    HPMZ <= HRZE <= REMoxTB  (rifapentine essential)")

for (name, rates_vec) in [("A (threshold)", approach_a_rates), ("B (probabilistic)", approach_b_rates)]
    hrze_r, hpmz_r, hpz_r, remox_r = rates_vec[1], rates_vec[2], rates_vec[3], rates_vec[4]
    mox_ok = hpz_r >= hpmz_r
    rpt_ok = remox_r >= hpmz_r
    println("  Approach $name: " *
            "HPMZ=$(round(hpmz_r,digits=1))% " *
            "HRZE=$(round(hrze_r,digits=1))% " *
            "HPZ=$(round(hpz_r,digits=1))% " *
            "REMoxTB=$(round(remox_r,digits=1))% " *
            (mox_ok && rpt_ok ? "  ordering correct" : "  ordering unexpected"))
end

# ============================================================================
# 12. Distribution analysis — burden quantiles by regimen
# ============================================================================
println("\n" * "=" ^ 70)
println("BURDEN DISTRIBUTION QUANTILES (log10 B_total at 12 months)")
println("=" ^ 70)

@printf("  %-15s  %10s  %10s  %10s  %10s  %10s\n",
        "Regimen", "P10", "P50", "P75", "P90", "P95")
println("  " * "-" ^ 65)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
    vals = log10.(max.(d.B_total_12mo, 1e-15))
    @printf("  %-15s  %10.1f  %10.1f  %10.1f  %10.1f  %10.1f\n",
            reg, quantile(vals, 0.10), quantile(vals, 0.50),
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
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
    idx = findfirst(==(reg), ["HRZE", "HPMZ", "HPZ", "REMoxTB"])
    push!(summary_rows, (
        regimen = reg,
        n_patients = nrow(d),
        conv_wk8_pct = round(100.0 * count(x -> !isnan(x) && x <= 56.0, d.conversion_day) / nrow(d), digits=1),
        unfav_approach_a_pct = round(approach_a_rates[idx], digits=1),
        unfav_approach_b_pct = round(approach_b_rates[idx], digits=1),
        median_B_eot = median(d.B_total_end_tx),
        median_B_12mo = median(d.B_total_12mo),
        p90_B_eot = quantile(d.B_total_end_tx, 0.90),
        p95_B_eot = quantile(d.B_total_end_tx, 0.95),
        p90_B_12mo = quantile(d.B_total_12mo, 0.90),
        p95_B_12mo = quantile(d.B_total_12mo, 0.95),
        calibrated_threshold = T_cal,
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

# Panel 1: 12-month burden distribution (log10)
p1 = plot(title="12-Month Bacterial Burden (log10)", xlabel="log10(B_total)",
          ylabel="Density", legend=:topright)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_12mo), :]
    vals = log10.(max.(d.B_total_12mo, 1e-15))
    histogram!(p1, vals, bins=50, alpha=0.4, label=reg, color=colors[reg], normalize=:pdf)
end
vline!(p1, [log10(T_cal)], ls=:dash, color=:red, label="Calibrated threshold", lw=2)

# Panel 2: End-of-treatment burden distribution
p2 = plot(title="End-of-Treatment Burden (log10)", xlabel="log10(B_total)",
          ylabel="Density", legend=:topright)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.B_total_end_tx), :]
    vals = log10.(max.(d.B_total_end_tx, 1e-15))
    histogram!(p2, vals, bins=50, alpha=0.4, label=reg, color=colors[reg], normalize=:pdf)
end

# Panel 3: Conversion day distribution
p3 = plot(title="Sputum Conversion Timing", xlabel="Conversion day",
          ylabel="Density", legend=:topright)
for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = outcome_df[(outcome_df.regimen .== reg) .& .!isnan.(outcome_df.conversion_day), :]
    histogram!(p3, d.conversion_day, bins=40, alpha=0.4, label=reg, color=colors[reg], normalize=:pdf)
end
vline!(p3, [56.0], ls=:dash, color=:black, label="Week 8", lw=2)

# Panel 4: Calibrated unfavorable rates — bar chart
reg_names = ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
clinical_ref = [14.6, 15.5, 17.7, 14.0]
x_pos = 1:4

p4 = plot(title="Unfavorable Rate (Calibrated to HRZE 14.6%)",
          ylabel="Unfavorable %", legend=:topleft, ylim=(0, 25),
          xticks=(collect(x_pos), reg_names))
bar!(p4, collect(x_pos) .- 0.22, approach_a_rates, bar_width=0.2,
     label="Approach A (threshold)", color=:steelblue, alpha=0.8)
bar!(p4, collect(x_pos), approach_b_rates, bar_width=0.2,
     label="Approach B (probabilistic)", color=:darkorange, alpha=0.8)
bar!(p4, collect(x_pos) .+ 0.22, clinical_ref, bar_width=0.2,
     label="Clinical reference", color=:gray, alpha=0.8)
hline!(p4, [14.6], ls=:dash, color=:black, label="", alpha=0.3)

fig = plot(p1, p2, p3, p4, layout=(2, 2), size=(1400, 1000), margin=5Plots.mm)
savefig(fig, joinpath(ROOT, "results", "figures", "vpop_outcomes.png"))
println("Saved: results/figures/vpop_outcomes.png")

println("\n" * "=" ^ 70)
println("Script 07 complete.")
println("=" ^ 70)
