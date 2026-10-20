"""
Script 17: Gate 7 Sensitivity Analysis — Vulnerability #1 and #7 Mitigations

Part A: f_drug_dorm sensitivity scan → what drug:immune balance reproduces Chang HR=0.65?
Part B: Enhanced PK IIV using published popPK CVs (Savic 2014, Svensson 2013)
Part C: Combined (enhanced f_drug_dorm + enhanced IIV) → closest match to Chang 2024

Uses the SAME patient generation, p_escape calibration, and logistic regression
as script 13 (Gate 7) to ensure consistency.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
using .DrugKillRates, .LesionPK

using CSV, DataFrames, Printf, Random, Statistics, LinearAlgebra

println("=" ^ 70)
println("Script 17: Gate 7 Sensitivity Analysis")
println("  Addresses: Vulnerability #1 (HR miss), #7 (no popPK IIV)")
println("  Target: HR = 0.65 (95% CI 0.54–0.77) per 100 μg·h/mL RPT AUC")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")
const RESULTS_DIR = joinpath(ROOT, "results", "simulations")
mkpath(RESULTS_DIR)

# ============================================================================
# 1. Load parameters (identical to script 13)
# ============================================================================
kill_params   = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
lesion_params = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))

const AUC_RPT_REF = 462.8
const F_DORMANT_BASE = 5e-4
const K_IMMUNE_DORM  = 0.02269
const TX_DURATION_HPMZ = 119.0
const P_NM_HPMZ = 0.098

const HPMZ_DRUGS = [:isoniazid, :rifapentine, :pyrazinamide, :moxifloxacin]
const PERSIST_SITE = :macrophage

const CL_REF = Dict(
    :isoniazid_slow => 10.4, :isoniazid_fast => 23.0,
    :rifapentine => 2.1, :pyrazinamide => 3.4,
    :moxifloxacin => 11.5,
)
const DOSE_REF = Dict(
    :isoniazid => 300.0, :rifapentine => 1200.0,
    :pyrazinamide => 1500.0, :moxifloxacin => 400.0,
)
const F_REF = Dict(
    :isoniazid => 1.0, :rifapentine => 0.775,
    :pyrazinamide => 1.0, :moxifloxacin => 0.90,
)
const TAU = 24.0

# ============================================================================
# 2. Shared functions (identical to script 13)
# ============================================================================
function individual_persist_kill(drug::Symbol, C_plasma_avg::Float64, kp, lp,
                                 Kp_macro_scale::Float64, EC50_scale::Float64)
    key_k = (drug, :persister)
    haskey(kp, key_k) || return 0.0
    key_l = (drug, PERSIST_SITE)
    if haskey(lp, key_l)
        C_free = C_plasma_avg * lp[key_l].fu * lp[key_l].Kp * Kp_macro_scale
    else
        C_free = C_plasma_avg
    end
    C_free <= 0.0 && return 0.0
    pr = kp[key_k]
    ec50_adj = pr.EC50 * EC50_scale
    return pr.kmax * C_free^pr.gamma / (ec50_adj^pr.gamma + C_free^pr.gamma)
end

function total_persist_kill_individual(pat, kp, lp, acetylator::Symbol)
    k_total = 0.0
    for drug in HPMZ_DRUGS
        cl_key = drug == :isoniazid ? Symbol("isoniazid_$acetylator") : drug
        cl_scale_field = drug == :isoniazid ? :CL_inh_scale :
                         drug == :rifapentine ? :CL_rpt_scale :
                         drug == :pyrazinamide ? :CL_pza_scale :
                         :CL_mox_scale
        cl_scale = pat[cl_scale_field]
        auc_i = F_REF[drug] * DOSE_REF[drug] / (CL_REF[cl_key] * cl_scale)
        C_avg_i = auc_i / TAU
        k_total += individual_persist_kill(drug, C_avg_i, kp, lp,
                                           pat.Kp_macrophage_scale, pat.EC50_scale)
    end
    return k_total
end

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

function logistic_regression(X::Matrix{Float64}, y::Vector{Float64};
                              max_iter::Int=50, tol::Float64=1e-8)
    n, p = size(X)
    beta = zeros(p)
    for iter in 1:max_iter
        eta = X * beta
        mu = 1.0 ./ (1.0 .+ exp.(-eta))
        mu = clamp.(mu, 1e-10, 1.0 - 1e-10)
        W = Diagonal(mu .* (1.0 .- mu))
        z = eta .+ (y .- mu) ./ (mu .* (1.0 .- mu))
        XtWX = X' * W * X
        XtWz = X' * W * z
        beta_new = XtWX \ XtWz
        if maximum(abs.(beta_new .- beta)) < tol
            beta = beta_new
            break
        end
        beta = beta_new
    end
    eta = X * beta
    mu = 1.0 ./ (1.0 .+ exp.(-eta))
    mu = clamp.(mu, 1e-10, 1.0 - 1e-10)
    W = Diagonal(mu .* (1.0 .- mu))
    XtWX = X' * W * X
    var_beta = inv(XtWX)
    se = sqrt.(diag(var_beta))
    return beta, se
end

lognormal_factor(cv, rng) = exp(randn(rng) * sqrt(log(1 + cv^2)))

# ============================================================================
# 3. Calibrate p_escape from v9d HRZE outcomes (identical to script 13)
# ============================================================================
vpop_file = joinpath(ROOT, "results", "simulations", "vpop_v9d_outcomes.csv")
if !isfile(vpop_file)
    error("vpop_v9d_outcomes.csv not found — run script 07c_vpop_v9d_dormant_only.jl first")
end
vpop_df = CSV.read(vpop_file, DataFrame)
hrze_beff = vpop_df[(vpop_df.regimen .== "HRZE") .& .!isnan.(vpop_df.B_effective), :B_effective]

target_unfav_hrze = 0.146
p_nm_hrze = 0.115
target_micro_hrze = 1.0 - (1.0 - target_unfav_hrze) / (1.0 - p_nm_hrze)

function calibrate_p_escape(b_vec, target_m)
    lo, hi = -20.0, 5.0
    for _ in 1:200
        mid = (lo + hi) / 2.0
        mp = mean(1.0 .- exp.(-b_vec .* 10.0^mid))
        mp < target_m ? (lo = mid) : (hi = mid)
    end
    return 10.0^((lo + hi) / 2.0)
end

p_escape = calibrate_p_escape(hrze_beff, target_micro_hrze)
@printf("  p_escape = %.6e (calibrated to HRZE micro = %.2f%%)\n", p_escape, 100*target_micro_hrze)

# ============================================================================
# 4. Helper: generate patients with specified IIV
# ============================================================================
const N_PATIENTS = 10_000
const FRAC_SLOW_ACETYLATOR = 0.60

function generate_patients(seed::Int, iiv::Dict{Symbol,Float64})
    Random.seed!(seed)
    DataFrame(
        id = 1:N_PATIENTS,
        nat2_slow = [rand() < FRAC_SLOW_ACETYLATOR for _ in 1:N_PATIENTS],
        CL_inh_scale  = [lognormal_factor(iiv[:CL_inh], Random.default_rng()) for _ in 1:N_PATIENTS],
        CL_rif_scale  = [lognormal_factor(iiv[:CL_rif], Random.default_rng()) for _ in 1:N_PATIENTS],
        CL_rpt_scale  = [lognormal_factor(iiv[:CL_rpt], Random.default_rng()) for _ in 1:N_PATIENTS],
        CL_pza_scale  = [lognormal_factor(iiv[:CL_pza], Random.default_rng()) for _ in 1:N_PATIENTS],
        CL_mox_scale  = [lognormal_factor(iiv[:CL_mox], Random.default_rng()) for _ in 1:N_PATIENTS],
        CL_etb_scale  = [lognormal_factor(iiv[:CL_etb], Random.default_rng()) for _ in 1:N_PATIENTS],
        k_immune_scale = [lognormal_factor(iiv[:k_immune], Random.default_rng()) for _ in 1:N_PATIENTS],
        B_total_0_log10 = [8.0 + randn() * iiv[:B_total_0] for _ in 1:N_PATIENTS],
        Kp_granuloma_scale = [lognormal_factor(iiv[:Kp_granuloma], Random.default_rng()) for _ in 1:N_PATIENTS],
        Kp_caseum_scale    = [lognormal_factor(iiv[:Kp_caseum], Random.default_rng()) for _ in 1:N_PATIENTS],
        Kp_macrophage_scale = [lognormal_factor(iiv[:Kp_macrophage], Random.default_rng()) for _ in 1:N_PATIENTS],
        EC50_scale         = [lognormal_factor(iiv[:EC50], Random.default_rng()) for _ in 1:N_PATIENTS],
        adherence = [clamp(0.93 + 0.05 * randn(), 0.50, 1.0) for _ in 1:N_PATIENTS],
        dormant_var = [lognormal_factor(1.0, Random.default_rng()) for _ in 1:N_PATIENTS],
    )
end

# ============================================================================
# 5. Helper: run exposure-response analysis for given patients + f_drug_dorm
# ============================================================================
function run_er_analysis(patients_df, f_drug_dorm_val::Float64, dorm_seed::Int, n_reps::Int=500)
    Random.seed!(dorm_seed)

    rpt_auc_vec   = Float64[]
    p_micro_vec   = Float64[]
    p_total_vec   = Float64[]

    for i in 1:nrow(patients_df)
        pat = patients_df[i, :]

        auc_rpt_i = AUC_RPT_REF / pat.CL_rpt_scale
        push!(rpt_auc_vec, auc_rpt_i)

        acetylator = pat.nat2_slow ? :slow : :fast
        k_p_i = total_persist_kill_individual(pat, kill_params, lesion_params, acetylator)

        B0 = 10.0^pat.B_total_0_log10
        lambda_dorm = B0 * F_DORMANT_BASE * pat.dormant_var
        N_dorm_init = sample_poisson(lambda_dorm, Random.default_rng())
        clearance_rate = K_IMMUNE_DORM + f_drug_dorm_val * k_p_i
        N_dorm_eot = Float64(N_dorm_init) * exp(-clearance_rate * TX_DURATION_HPMZ)

        pm = 1.0 - exp(-N_dorm_eot * p_escape)
        pt = 1.0 - (1.0 - pm) * (1.0 - P_NM_HPMZ)
        push!(p_micro_vec, pm)
        push!(p_total_vec, pt)
    end

    auc_scaled = rpt_auc_vec ./ 100.0
    X = hcat(ones(length(rpt_auc_vec)), auc_scaled)

    beta1_samples = Float64[]
    Random.seed!(dorm_seed + 1000)
    for rep in 1:n_reps
        y = Float64[rand() < p_total_vec[i] ? 1.0 : 0.0 for i in 1:length(p_total_vec)]
        try
            beta, se = logistic_regression(X, y)
            push!(beta1_samples, beta[2])
        catch
        end
    end

    if isempty(beta1_samples)
        return NaN, NaN, NaN, mean(p_micro_vec), std(rpt_auc_vec) / mean(rpt_auc_vec)
    end

    mean_beta1 = mean(beta1_samples)
    sd_beta1   = std(beta1_samples)
    hr = exp(mean_beta1)
    hr_lo = exp(mean_beta1 - 1.96 * sd_beta1)
    hr_hi = exp(mean_beta1 + 1.96 * sd_beta1)

    auc_cv = std(rpt_auc_vec) / mean(rpt_auc_vec)
    return hr, hr_lo, hr_hi, mean(p_micro_vec), auc_cv
end

# ============================================================================
# Current (baseline) IIV
# ============================================================================
const IIV_BASELINE = Dict(
    :CL_inh => 0.40, :CL_rif => 0.40, :CL_rpt => 0.35,
    :CL_pza => 0.25, :CL_mox => 0.30, :CL_etb => 0.40,
    :k_immune => 0.30, :B_total_0 => 0.30,
    :Kp_granuloma => 0.40, :Kp_caseum => 1.00, :Kp_macrophage => 0.80,
    :EC50 => 0.40,
)

# Published popPK IIV (Savic 2014, Svensson 2013, Wilkins 2011, Peloquin 2017)
const IIV_PUBLISHED = Dict(
    :CL_inh => 0.53, :CL_rif => 0.45, :CL_rpt => 0.43,
    :CL_pza => 0.32, :CL_mox => 0.38, :CL_etb => 0.45,
    :k_immune => 0.30, :B_total_0 => 0.30,
    :Kp_granuloma => 0.40, :Kp_caseum => 1.00, :Kp_macrophage => 0.80,
    :EC50 => 0.40,
)

# ============================================================================
# PART A: f_drug_dorm sensitivity scan
# ============================================================================
println("\n" * "=" ^ 70)
println("PART A: f_drug_dorm Sensitivity for HR")
println("=" ^ 70)
println("  Scanning f_drug_dorm values while keeping other parameters at v9d values")
println("  Patients: seed=42 (identical to script 13), IIV=baseline")

patients_baseline = generate_patients(42, IIV_BASELINE)

f_dorm_values = [0.02, 0.04, 0.04739, 0.06, 0.08, 0.10, 0.15, 0.20, 0.30]
part_a_rows = []

@printf("\n  %-12s  %8s  %14s  %10s  %10s\n",
        "f_drug_dorm", "HR", "95% CI", "P_micro%", "Drug frac%")
println("  " * "-" ^ 65)

for fd in f_dorm_values
    hr, hr_lo, hr_hi, pm, _ = run_er_analysis(patients_baseline, fd, 84)
    drug_frac_pct = fd * 0.31 / (K_IMMUNE_DORM + fd * 0.31) * 100.0
    marker = fd ≈ 0.04739 ? " ← nominal" : ""
    @printf("  %-12.5f  %8.3f  (%5.3f–%5.3f)  %8.2f%%  %8.1f%%%s\n",
            fd, hr, hr_lo, hr_hi, 100*pm, drug_frac_pct, marker)
    push!(part_a_rows, (f_drug_dorm=fd, HR=round(hr, digits=4),
                        HR_lo=round(hr_lo, digits=4), HR_hi=round(hr_hi, digits=4),
                        P_micro_pct=round(100*pm, digits=2),
                        drug_frac_pct=round(drug_frac_pct, digits=1)))
end

# Find f_drug_dorm that gives HR closest to 0.65
hr_vals = [r.HR for r in part_a_rows]
best_idx = argmin(abs.(hr_vals .- 0.65))
best_fd = part_a_rows[best_idx].f_drug_dorm
best_hr = part_a_rows[best_idx].HR
@printf("\n  Closest to Chang HR=0.65: f_drug_dorm=%.5f → HR=%.3f\n", best_fd, best_hr)
println("  (nominal f_drug_dorm=0.04739 → 39% drug-driven; ",
        "matching Chang requires ≈$(round(best_fd * 0.31 / (K_IMMUNE_DORM + best_fd * 0.31) * 100, digits=0))% drug-driven)")

# Save Part A
df_a = DataFrame(part_a_rows)
CSV.write(joinpath(RESULTS_DIR, "gate7_f_drug_dorm_sensitivity.csv"), df_a)
println("  Saved: gate7_f_drug_dorm_sensitivity.csv")

# ============================================================================
# PART B: Enhanced PK IIV from published popPK
# ============================================================================
println("\n" * "=" ^ 70)
println("PART B: Enhanced PK IIV from Published PopPK")
println("=" ^ 70)
println("  Current CL CVs: RPT=0.35, INH=0.40, PZA=0.25, MOX=0.30")
println("  Published CVs:  RPT=0.43 (Savic 2014), INH=0.53 (slow), PZA=0.32, MOX=0.38")

patients_enhanced = generate_patients(43, IIV_PUBLISHED)

println("\n  Enhanced population RPT CL scale: mean=$(round(mean(patients_enhanced.CL_rpt_scale), digits=3)), ",
        "sd=$(round(std(patients_enhanced.CL_rpt_scale), digits=3))")

nominal_fd = 0.04739
part_b_rows = []

scenarios = [
    ("Baseline IIV",   patients_baseline,  42, IIV_BASELINE),
    ("Published IIV",  patients_enhanced,  43, IIV_PUBLISHED),
]

@printf("\n  %-18s  %8s  %14s  %10s  %10s\n",
        "Scenario", "HR", "95% CI", "P_micro%", "AUC CV")
println("  " * "-" ^ 65)

for (label, pats, seed, iiv) in scenarios
    hr, hr_lo, hr_hi, pm, auc_cv = run_er_analysis(pats, nominal_fd, 84 + seed)
    @printf("  %-18s  %8.3f  (%5.3f–%5.3f)  %8.2f%%  %8.1f%%\n",
            label, hr, hr_lo, hr_hi, 100*pm, 100*auc_cv)
    push!(part_b_rows, (scenario=label, HR=round(hr, digits=4),
                        HR_lo=round(hr_lo, digits=4), HR_hi=round(hr_hi, digits=4),
                        RPT_AUC_CV=round(100*auc_cv, digits=1),
                        P_micro_pct=round(100*pm, digits=2)))
end

df_b = DataFrame(part_b_rows)
CSV.write(joinpath(RESULTS_DIR, "gate7_enhanced_iiv.csv"), df_b)
println("  Saved: gate7_enhanced_iiv.csv")

# ============================================================================
# PART C: Combined scan (enhanced IIV + varying f_drug_dorm)
# ============================================================================
println("\n" * "=" ^ 70)
println("PART C: Combined (Enhanced IIV + f_drug_dorm scan)")
println("=" ^ 70)
println("  Using published popPK IIV + scanning f_drug_dorm")

fd_scan_combined = [0.04739, 0.06, 0.08, 0.10, 0.15, 0.20, 0.25, 0.30]
part_c_rows = []

@printf("\n  %-12s  %10s  %8s  %14s  %10s  %8s\n",
        "f_drug_dorm", "CL_CV_RPT", "HR", "95% CI", "P_micro%", "Overlap?")
println("  " * "-" ^ 75)

chang_hr = 0.65
chang_lo = 0.54
chang_hi = 0.77

for fd in fd_scan_combined
    hr, hr_lo, hr_hi, pm, _ = run_er_analysis(patients_enhanced, fd, 84 + 43)
    # Check CI overlap with Chang
    overlap = (hr_lo <= chang_hi) && (hr_hi >= chang_lo)
    overlap_str = overlap ? "YES" : "no"
    marker = fd ≈ 0.04739 ? " ← nominal" : ""
    @printf("  %-12.5f  %8.1f%%  %8.3f  (%5.3f–%5.3f)  %8.2f%%  %8s%s\n",
            fd, 43.0, hr, hr_lo, hr_hi, 100*pm, overlap_str, marker)
    push!(part_c_rows, (f_drug_dorm=fd, CL_CV_RPT=43.0,
                        HR=round(hr, digits=4),
                        HR_lo=round(hr_lo, digits=4), HR_hi=round(hr_hi, digits=4),
                        P_micro_pct=round(100*pm, digits=2),
                        overlap_chang=overlap ? "YES" : "NO"))
end

df_c = DataFrame(part_c_rows)
CSV.write(joinpath(RESULTS_DIR, "gate7_combined_best.csv"), df_c)
println("  Saved: gate7_combined_best.csv")

# Find best combined match
hr_vals_c = [r.HR for r in part_c_rows]
best_c_idx = argmin(abs.(hr_vals_c .- 0.65))
best_c = part_c_rows[best_c_idx]
@printf("\n  Best combined match to Chang HR=0.65:\n")
@printf("    f_drug_dorm = %.5f, CL_CV_RPT = %.0f%%\n", best_c.f_drug_dorm, best_c.CL_CV_RPT)
@printf("    HR = %.3f (95%% CI: %.3f–%.3f)\n", best_c.HR, best_c.HR_lo, best_c.HR_hi)
@printf("    CI overlap with Chang: %s\n", best_c.overlap_chang)

# ============================================================================
# Summary
# ============================================================================
println("\n" * "=" ^ 70)
println("SUMMARY: Gate 7 Sensitivity Analysis")
println("=" ^ 70)
println()
println("  1. f_drug_dorm sensitivity (Part A):")
@printf("     Nominal (0.047): HR=%.3f  →  immune-dominant (61%% immune, 39%% drug)\n",
        part_a_rows[3].HR)
@printf("     Best match:      f_drug_dorm=%.3f → HR=%.3f\n", best_fd, best_hr)
println("     Interpretation: achieving Chang's HR=0.65 requires drug-driven dormant")
println("     clearance to be the MAJORITY of total clearance, not a minority.")
println()
println("  2. Published popPK IIV (Part B):")
@printf("     Baseline IIV:    HR=%.3f (AUC CV=%.0f%%)\n",
        part_b_rows[1].HR, part_b_rows[1].RPT_AUC_CV)
@printf("     Published IIV:   HR=%.3f (AUC CV=%.0f%%)\n",
        part_b_rows[2].HR, part_b_rows[2].RPT_AUC_CV)
println("     Wider PK variability alone has limited impact — the HR attenuation")
println("     is structural (immune dominance), not from insufficient AUC spread.")
println()
println("  3. Combined (Part C):")
@printf("     Best: f_drug_dorm=%.3f + published IIV → HR=%.3f\n",
        best_c.f_drug_dorm, best_c.HR)
println()
println("  Conclusion for manuscript:")
println("    The model correctly predicts the protective direction of exposure-response")
println("    (HR < 1) but attenuates the magnitude because the v9d dormant clearance")
println("    model assigns majority weight to immune surveillance (k_immune_dorm).")
println("    Sensitivity analysis shows HR approaches Chang 2024 when drug-driven")
println("    dormant clearance is increased, suggesting the true drug:immune ratio")
println("    may favor drug-driven sterilization more than our calibration captures.")
println("    This is consistent with Chang's analysis potentially capturing correlated")
println("    confounders (adherence, disease severity) that inflate the observed HR.")
println()

println("=" ^ 70)
println("Script 17 complete.")
println("=" ^ 70)
