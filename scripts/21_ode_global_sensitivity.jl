"""
Script 21: Global sensitivity of the full bacterial ODE model to the assumed
bacterial-dynamics, immune and initial-burden parameters.

Scripts 09 and 15 vary kill rates and dormant-clearance parameters in the relapse
layer only. This script varies the hand-set parameters of the coupled 4-state ODE
(script 02), which no other analysis varies, and re-solves the full PK -> kill ->
immune -> bacteria model for each sample and regimen.

Varied (22 parameters, Latin hypercube, 10,000 samples, log-uniform):
  - 13 BactParams (g_r, K, mu_rn, mu_nr, phi_i, phi_e, sigma_rp, sigma_pr,
    sigma_np, sigma_pn, f_imm_nr, f_imm_i, f_imm_p); f_imm_r = 1 is the reference
  - 4 immune parameters (k_immune_max, alpha, T_cell_half_max, M_activated_baseline);
    T_cells = 500 (immunocompetent host) is fixed
  - 4 initial burdens (B_r0, B_nr0, B_i0, B_p0)
  - B_DETECT (sputum detection threshold)
Ranges: rates and immune parameters 0.5x-2x nominal; K and initial burdens
0.33x-3x; B_DETECT 50-500 CFU; fractions capped at 1.
Kill rates, PK and penetration are held at their nominal values.

Outputs per sample: EBA 0-2 and 2-14 (HRZE), conversion week, end-of-treatment
and 12-month burden for HRZE, HPMZ and HPZ. Reported:
  - fraction of samples passing Gates 2-3 (HRZE) and Gate 4 (HPMZ)
  - regimen-ordering robustness (HPMZ vs HRZE; HPMZ vs HPZ), overall and among
    samples that pass Gates 2-3 (parameter sets consistent with the HRZE checks)
  - PRCC of each parameter with the main outputs
Combined mode (environment TBQSP_GSA_KILL=1): also varies all 72 kill-rate values
(kmax, EC50 and Hill coefficient for 24 drug x subpopulation pairs; kmax and EC50
0.5x-2x nominal, Hill 0.5x-2x capped to [0.5, 4.8]), 94 parameters in total. Outputs
then carry the suffix "_combined". Script 15 varies kill rates more widely (kmax 0-2x)
but only in the relapse layer.
Each sample is solved with Tsit5 as in script 02. Runs on CPU threads: the model
uses interpolated PK and Dict-based drug lookups, which DiffEqGPU kernels cannot run.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "immune_interaction.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "regimens.jl"))
using .DrugKillRates, .ImmuneInteraction, .LesionPK
using .Regimens: active_drugs
using DifferentialEquations, CSV, DataFrames, Printf, Random, Statistics, LatinHypercubeSampling
using Base.Threads

println("Julia threads: ", nthreads())
const ROOT = joinpath(@__DIR__, "..")
const OUT  = joinpath(ROOT, "results", "simulations")
const N_SAMPLES = parse(Int, get(ENV, "TBQSP_N_GSA", "10000"))
const VARY_KILL = get(ENV, "TBQSP_GSA_KILL", "0") == "1"
const SUFFIX    = VARY_KILL ? "_combined" : ""
println("Mode: ", VARY_KILL ? "combined (bacterial + immune + kill rates)" : "bacterial + immune only")

# ---------------------------------------------------------------------------
# Model (identical to script 02)
# ---------------------------------------------------------------------------
const KILL   = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
const LESION = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))
const IMM0   = default_immune_params()
const pk_df  = CSV.read(joinpath(OUT, "pk_profiles.csv"), DataFrame)
const TAU_H, N_DOSES_PK = 24.0, 14

function build_ss_interp(df, profile_id)
    d = df[df.profile_id .== profile_id, :]
    ss_start = (N_DOSES_PK - 1) * TAU_H
    ss = d[d.time_h .>= ss_start, :]
    t_local = collect(ss.time_h .- ss_start); C = collect(ss.C_total_mg_L); n = length(t_local)
    function interp(t_h::Float64)
        t_mod = mod(t_h, TAU_H)
        idx = searchsortedfirst(t_local, t_mod)
        idx <= 1 && return C[1]
        idx > n  && return C[n]
        i = idx - 1
        return C[i] + (t_mod - t_local[i]) / (t_local[i+1] - t_local[i]) * (C[i+1] - C[i])
    end
end
const C_FN = Dict(:isoniazid => build_ss_interp(pk_df, "isoniazid_slow"),
                  :rifampicin => build_ss_interp(pk_df, "rifampicin"),
                  :pyrazinamide => build_ss_interp(pk_df, "pyrazinamide"),
                  :ethambutol => build_ss_interp(pk_df, "ethambutol"),
                  :rifapentine => build_ss_interp(pk_df, "rifapentine"),
                  :moxifloxacin => build_ss_interp(pk_df, "moxifloxacin"))

function phased_concs(reg::Symbol, t_days::Float64)
    concs = Dict{Symbol, Float64}()
    for d in active_drugs(reg, t_days)
        concs[d] = C_FN[d](t_days * 24.0)
    end
    return concs
end
# script 02's HRZE schedule (2HRZE/4HR, 182 days)
function hrze_concs(t_days::Float64)
    concs = Dict{Symbol, Float64}()
    t_days >= 182.0 && return concs
    t_h = t_days * 24.0
    concs[:isoniazid] = C_FN[:isoniazid](t_h); concs[:rifampicin] = C_FN[:rifampicin](t_h)
    if t_days < 56.0
        concs[:pyrazinamide] = C_FN[:pyrazinamide](t_h); concs[:ethambutol] = C_FN[:ethambutol](t_h)
    end
    return concs
end
const DRUG_FN  = Dict(:HRZE => hrze_concs, :HPMZ => t -> phased_concs(:HPMZ, t), :HPZ => t -> phased_concs(:HPZ, t))
const TX_DAYS  = Dict(:HRZE => 182.0, :HPMZ => 119.0, :HPZ => 119.0)
const REGIMENS = [:HRZE, :HPMZ, :HPZ]

struct BactParams
    g_r::Float64; K::Float64; mu_rn::Float64; mu_nr::Float64; phi_i::Float64; phi_e::Float64
    sigma_rp::Float64; sigma_pr::Float64; sigma_np::Float64; sigma_pn::Float64
    f_imm_r::Float64; f_imm_nr::Float64; f_imm_i::Float64; f_imm_p::Float64
end
const SUBPOP_SITE = Dict(:replicating => :cellular_granuloma, :nonreplicating => :caseum,
                         :intracellular => :macrophage, :persister => :macrophage)

function site_drug_kill(drug::Symbol, subpop::Symbol, C_plasma::Float64, kp, lp)
    key_k = (drug, subpop)
    haskey(kp, key_k) || return 0.0
    key_l = (drug, SUBPOP_SITE[subpop])
    C_free = haskey(lp, key_l) ? C_plasma * lp[key_l].fu * lp[key_l].Kp : C_plasma
    return emax_kill(C_free, kp[key_k])
end
function total_site_kill(C_dict, subpop, kp, lp)
    s = 0.0
    for (drug, C_p) in C_dict
        s += site_drug_kill(drug, subpop, C_p, kp, lp)
    end
    return s
end

function coupled_bact!(du, u, p, t)
    bp, drug_fn, kp, lp, ip = p
    B_r = max(u[1], 0.0); B_nr = max(u[2], 0.0); B_i = max(u[3], 0.0); B_p = max(u[4], 0.0)
    B_total = B_r + B_nr + B_i + B_p
    C = drug_fn(t)
    k_r = total_site_kill(C, :replicating, kp, lp);    k_nr = total_site_kill(C, :nonreplicating, kp, lp)
    k_i = total_site_kill(C, :intracellular, kp, lp);  k_p  = total_site_kill(C, :persister, kp, lp)
    k_imm = immune_kill_rate(B_total, ip)
    growth = bp.g_r * B_r * (1.0 - B_total / bp.K)
    du[1] = growth - k_r * B_r - bp.f_imm_r * k_imm * B_r - bp.mu_rn * B_r + bp.mu_nr * B_nr -
            bp.phi_i * B_r + bp.phi_e * B_i - bp.sigma_rp * B_r + bp.sigma_pr * B_p
    du[2] = bp.mu_rn * B_r - bp.mu_nr * B_nr - k_nr * B_nr - bp.f_imm_nr * k_imm * B_nr -
            bp.sigma_np * B_nr + bp.sigma_pn * B_p
    du[3] = bp.phi_i * B_r - bp.phi_e * B_i - k_i * B_i - bp.f_imm_i * k_imm * B_i
    du[4] = bp.sigma_rp * B_r + bp.sigma_np * B_nr - bp.sigma_pr * B_p - bp.sigma_pn * B_p -
            k_p * B_p - bp.f_imm_p * k_imm * B_p
    nothing
end

# ---------------------------------------------------------------------------
# Parameters: name, nominal, low, high (all sampled log-uniformly)
# ---------------------------------------------------------------------------
const NOMINAL_BACT = (g_r = 0.05, K = 1e9, mu_rn = 0.01, mu_nr = 0.005, phi_i = 0.02, phi_e = 0.005,
                      sigma_rp = 0.001, sigma_pr = 0.0005, sigma_np = 0.001, sigma_pn = 0.0003,
                      f_imm_nr = 0.1, f_imm_i = 0.5, f_imm_p = 0.02)
PARAMS = Tuple{String, Float64, Float64, Float64}[]
for (k, v) in pairs(NOMINAL_BACT)
    lo, hi = k == :K ? (v / 3, v * 3) : (v / 2, v * 2)
    startswith(String(k), "f_imm") && (hi = min(hi, 1.0))
    push!(PARAMS, (String(k), v, lo, hi))
end
push!(PARAMS, ("k_immune_max", IMM0.k_immune_max, IMM0.k_immune_max / 2, IMM0.k_immune_max * 2))
push!(PARAMS, ("alpha", IMM0.alpha, IMM0.alpha / 2, IMM0.alpha * 2))
push!(PARAMS, ("T_cell_half_max", IMM0.T_cell_half_max, IMM0.T_cell_half_max / 2, IMM0.T_cell_half_max * 2))
push!(PARAMS, ("M_activated_baseline", IMM0.M_activated_baseline, IMM0.M_activated_baseline / 2, min(1.0, IMM0.M_activated_baseline * 2)))
for (nm, v) in (("B_r0", 5.0e7), ("B_nr0", 3.0e7), ("B_i0", 1.5e7), ("B_p0", 5.0e6))
    push!(PARAMS, (nm, v, v / 3, v * 3))
end
push!(PARAMS, ("B_DETECT", 100.0, 50.0, 500.0))
const KILL_KEYS = sort(collect(keys(KILL)))
if VARY_KILL
    for (d, sp) in KILL_KEYS
        kp = KILL[(d, sp)]
        push!(PARAMS, ("kmax_$(d)_$(sp)", kp.kmax, kp.kmax / 2, kp.kmax * 2))
        push!(PARAMS, ("EC50_$(d)_$(sp)", kp.EC50, kp.EC50 / 2, kp.EC50 * 2))
        push!(PARAMS, ("hill_$(d)_$(sp)", kp.gamma, max(0.5, kp.gamma / 2), min(4.8, kp.gamma * 2)))
    end
end
const NAMES = first.(PARAMS)
const NP = length(PARAMS)

function unpack(x::AbstractVector)
    d = Dict(NAMES[j] => x[j] for j in 1:NP)
    bp = BactParams(d["g_r"], d["K"], d["mu_rn"], d["mu_nr"], d["phi_i"], d["phi_e"],
                    d["sigma_rp"], d["sigma_pr"], d["sigma_np"], d["sigma_pn"],
                    1.0, d["f_imm_nr"], d["f_imm_i"], d["f_imm_p"])
    ip = ImmuneParams(d["k_immune_max"], d["alpha"], IMM0.T_cells, d["T_cell_half_max"],
                      d["M_activated_baseline"], IMM0.B_containment, IMM0.sigma_reactivation)
    u0 = [d["B_r0"], d["B_nr0"], d["B_i0"], d["B_p0"]]
    kill = VARY_KILL ? Dict(k => KillRateParams(d["kmax_$(k[1])_$(k[2])"], d["EC50_$(k[1])_$(k[2])"],
                                                d["hill_$(k[1])_$(k[2])"]) for k in KILL_KEYS) : KILL
    return bp, ip, u0, d["B_DETECT"], kill
end

"Solve one regimen; return EBA, conversion week, end-of-treatment and 12-month burden."
function simulate(x, reg::Symbol)
    bp, ip, u0, bdet, kill = unpack(x)
    prob = ODEProblem(coupled_bact!, u0, (0.0, 365.0), (bp, DRUG_FN[reg], kill, LESION, ip))
    sol = solve(prob, Tsit5(); saveat = 0.5, abstol = 1.0, reltol = 1e-4,
                isoutofdomain = (u, p, t) -> any(v -> v < 0, u), maxiters = 2_000_000)
    ok = sol.retcode == ReturnCode.Success
    sp(t) = max(sol(t)[1], 1.0)
    eba02 = (log10(sp(0.0)) - log10(sp(2.0))) / 2.0
    eba214 = (log10(sp(2.0)) - log10(sp(14.0))) / 12.0
    conv = NaN
    for t in 0.5:0.5:TX_DAYS[reg]
        if sp(t) < bdet
            conv = t / 7.0; break
        end
    end
    return (ok = ok, eba02 = eba02, eba214 = eba214, conv_wk = conv,
            B_eot = sum(sol(TX_DAYS[reg])), B_12 = sum(sol(365.0)))
end

# ---------------------------------------------------------------------------
# Nominal check against script 02
# ---------------------------------------------------------------------------
xnom = [p[2] for p in PARAMS]
println("\nNominal check (should match script 02):")
for reg in REGIMENS
    r = simulate(xnom, reg)
    @printf("  %-5s EBA %.3f / %.3f  conversion wk %.1f  B_eot %.2e  B_12mo %.2e\n",
            reg, r.eba02, r.eba214, r.conv_wk, r.B_eot, r.B_12)
end

# ---------------------------------------------------------------------------
# Latin hypercube design (log-uniform within bounds)
# ---------------------------------------------------------------------------
Random.seed!(20261215)
plan = randomLHC(N_SAMPLES, NP)                       # integer ranks 1..N
U = (plan .- rand(N_SAMPLES, NP)) ./ N_SAMPLES        # jitter within strata -> (0,1)
X = similar(U)
for j in 1:NP
    lo, hi = PARAMS[j][3], PARAMS[j][4]
    X[:, j] = exp.(log(lo) .+ U[:, j] .* (log(hi) - log(lo)))
end

println("\nSolving $(N_SAMPLES) samples x $(length(REGIMENS)) regimens on $(nthreads()) threads...")
res = Array{Any}(undef, N_SAMPLES, length(REGIMENS))
done = Atomic{Int}(0); t0 = time()
@threads for i in 1:N_SAMPLES
    for (k, reg) in enumerate(REGIMENS)
        res[i, k] = simulate(view(X, i, :), reg)
    end
    n = atomic_add!(done, 1) + 1
    n % 1000 == 0 && @printf("  %d / %d samples (%.0f s)\n", n, N_SAMPLES, time() - t0)
end

# ---------------------------------------------------------------------------
# Results table
# ---------------------------------------------------------------------------
df = DataFrame(X, Symbol.(NAMES))
for (k, reg) in enumerate(REGIMENS), f in (:ok, :eba02, :eba214, :conv_wk, :B_eot, :B_12)
    df[!, Symbol("$(reg)_$(f)")] = [getfield(res[i, k], f) for i in 1:N_SAMPLES]
end
relapse(B) = B > 1e4                                     # script 02 relapse criterion
df.gate2  = (0.20 .<= df.HRZE_eba02 .<= 0.60) .& (0.10 .<= df.HRZE_eba214 .<= 0.25)
df.gate3  = [!isnan(c) && 6.0 <= c <= 10.0 && !relapse(b) for (c, b) in zip(df.HRZE_conv_wk, df.HRZE_B_12)]
df.gate4  = [!isnan(c) && c <= 8.0 && !relapse(b) for (c, b) in zip(df.HPMZ_conv_wk, df.HPMZ_B_12)]
conv_or_inf(c) = isnan(c) ? Inf : c
df.HPMZ_faster_conv    = conv_or_inf.(df.HPMZ_conv_wk) .< conv_or_inf.(df.HRZE_conv_wk)
df.HPMZ_lower_eot      = df.HPMZ_B_eot .< df.HRZE_B_eot     # each at its own end of treatment
df.HPMZ_lower_eot_HPZ  = df.HPMZ_B_eot .< df.HPZ_B_eot
df.HPMZ_no_relapse     = .!relapse.(df.HPMZ_B_12)
CSV.write(joinpath(OUT, "ode_global_sensitivity_samples$(SUFFIX).csv"), df)

pct(v) = 100 * mean(v)
pass23 = df.gate2 .& df.gate3
summ = DataFrame(metric = String[], all_samples_pct = Float64[], among_gate2_3_pass_pct = Float64[])
for (nm, v) in (("Solver success (all regimens)", df.HRZE_ok .& df.HPMZ_ok .& df.HPZ_ok),
                ("Gate 2 pass (HRZE EBA)", df.gate2), ("Gate 3 pass (HRZE conversion 6-10 wk, no relapse)", df.gate3),
                ("Gates 2 and 3 pass", pass23), ("Gate 4 pass (HPMZ conversion <= 8 wk, no relapse)", df.gate4),
                ("HPMZ converts earlier than HRZE", df.HPMZ_faster_conv),
                ("HPMZ lower end-of-treatment burden than HRZE", df.HPMZ_lower_eot),
                ("HPMZ lower end-of-treatment burden than HPZ", df.HPMZ_lower_eot_HPZ),
                ("HPMZ no relapse at 12 months", df.HPMZ_no_relapse),
                ("HRZE no relapse at 12 months", .!relapse.(df.HRZE_B_12)))
    push!(summ, (nm, pct(v), any(pass23) ? pct(v[pass23]) : NaN))
end
CSV.write(joinpath(OUT, "ode_global_sensitivity_summary$(SUFFIX).csv"), summ)
println("\nSummary (", sum(pass23), " of ", N_SAMPLES, " samples pass Gates 2 and 3):")
for r in eachrow(summ)
    @printf("  %-52s all %5.1f%%   | gates 2-3 pass %5.1f%%\n", r.metric, r.all_samples_pct, r.among_gate2_3_pass_pct)
end

# ---------------------------------------------------------------------------
# PRCC (rank-based partial correlation)
# ---------------------------------------------------------------------------
ranks(v) = invperm(sortperm(v)) .|> Float64
function prcc(Xr, y)
    yr = ranks(y); out = zeros(size(Xr, 2))
    for j in 1:size(Xr, 2)
        Z = hcat(ones(size(Xr, 1)), Xr[:, setdiff(1:size(Xr, 2), j)])
        rx = Xr[:, j] .- Z * (Z \ Xr[:, j]); ry = yr .- Z * (Z \ yr)
        out[j] = cor(rx, ry)
    end
    out
end
Xr = hcat([ranks(log.(X[:, j])) for j in 1:NP]...)
cap(c) = isnan(c) ? 200.0 : c * 7                         # non-converters ranked last (days)
outputs = ["HRZE_EBA_0_2" => df.HRZE_eba02, "HRZE_EBA_2_14" => df.HRZE_eba214,
           "HRZE_conversion" => cap.(df.HRZE_conv_wk), "HPMZ_conversion" => cap.(df.HPMZ_conv_wk),
           "log10_eot_ratio_HPMZ_vs_HRZE" => log10.(max.(df.HPMZ_B_eot, 1e-12) ./ max.(df.HRZE_B_eot, 1e-12)),
           "log10_HPMZ_B_12mo" => log10.(max.(df.HPMZ_B_12, 1e-12))]
pr = DataFrame(parameter = NAMES)
for (nm, y) in outputs
    pr[!, Symbol(nm)] = prcc(Xr, y)
end
CSV.write(joinpath(OUT, "ode_global_sensitivity_prcc$(SUFFIX).csv"), pr)
println("\nTop PRCC drivers:")
for (nm, _) in outputs
    v = pr[!, Symbol(nm)]; o = sortperm(abs.(v), rev = true)[1:5]
    @printf("  %-30s %s\n", nm, join([@sprintf("%s %+.2f", NAMES[j], v[j]) for j in o], ", "))
end
println("\nSaved: results/simulations/ode_global_sensitivity_{samples,summary,prcc}$(SUFFIX).csv")
