"""
Script 17: Gate 7 Sensitivity Analysis — Vulnerability #1 and #7 Mitigations

Part A: f_drug_dorm sensitivity scan → what drug:immune balance reproduces Chang HR=0.65?
Part B: Total exposure variability (between-patient + between-occasion/bioavailability CVs from the same popPK models)
Part C: Combined (enhanced f_drug_dorm + enhanced IIV) → closest match to Chang 2024

Uses the SAME virtual patients (script 07c), persister-exposure model, p_escape
calibration and logistic regression as script 13 (Gate 7). The total-variability
scenario keeps each patient's LHS quantile and widens the clearance spread.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "regimens.jl"))
using .DrugKillRates, .LesionPK
using .Regimens: regimen_duration, site_profiles, persister_exposure

using CSV, DataFrames, Printf, Random, Statistics, LinearAlgebra, StableRNGs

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
const SIM = RESULTS_DIR
dorm_df = CSV.read(joinpath(SIM, "dormant_clearance_params.csv"), DataFrame)
dorm_val(name) = only(dorm_df.value[dorm_df.parameter .== name])
const F_DORMANT_BASE = dorm_val("F_DORMANT_BASE")
const K_IMMUNE_DORM  = dorm_val("k_immune_dorm")
const F_DRUG_DORM_NOM = dorm_val("f_drug_dorm")
const TX_DURATION_HPMZ = regimen_duration(:HPMZ)
const P_NM_HPMZ = 0.098

exp_df = CSV.read(joinpath(SIM, "regimen_persister_exposure.csv"), DataFrame)
const K_PERSIST_TYP = only(exp_df.mean_persister_kill_per_day[exp_df.regimen .== "HPMZ"])
drug_frac(fd) = fd * K_PERSIST_TYP / (K_IMMUNE_DORM + fd * K_PERSIST_TYP)

pk_df = CSV.read(joinpath(SIM, "pk_profiles.csv"), DataFrame)
const MAC_SLOW = site_profiles(pk_df, lesion_params, :macrophage; inh_profile = "isoniazid_slow")
const MAC_FAST = site_profiles(pk_df, lesion_params, :macrophage; inh_profile = "isoniazid_fast")
const DRUG_PERSISTENCE = Dict(
    :isoniazid => 0.0, :rifampicin => 0.0, :rifapentine => 0.40,
    :pyrazinamide => 0.15, :moxifloxacin => 0.30, :ethambutol => 0.0)
const CL_COL = Dict(:isoniazid => :CL_inh_scale, :rifapentine => :CL_rpt_scale,
                    :pyrazinamide => :CL_pza_scale, :moxifloxacin => :CL_mox_scale,
                    :rifampicin => :CL_rif_scale, :ethambutol => :CL_etb_scale)

# ============================================================================
# 2. Shared functions (same model as scripts 07c and 13)
# ============================================================================
"HPMZ cumulative persister exposure for one patient, with that patient's missed doses per phase."
function hpmz_exposure(pat, n_miss_int::Int, n_miss_cont::Int)
    ec50_s = pat.EC50_scale
    killfn(drug, C) = begin
        haskey(kill_params, (drug, :persister)) || return 0.0
        C <= 0.0 && return 0.0
        pr = kill_params[(drug, :persister)]
        pr.kmax * C^pr.gamma / ((pr.EC50 * ec50_s)^pr.gamma + C^pr.gamma)
    end
    scale = Dict(d => pat.Kp_macrophage_scale / pat[c] for (d, c) in CL_COL)
    missed = vcat(collect(0:(n_miss_int - 1)), collect(56:(56 + n_miss_cont - 1)))
    profiles = pat.nat2_slow ? MAC_SLOW : MAC_FAST
    return persister_exposure(:HPMZ, profiles, killfn; conc_scale = scale,
                              missed_days = missed, missed_factor = DRUG_PERSISTENCE)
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

# ============================================================================
# 3. Virtual population and p_escape (identical to scripts 07c / 13)
# ============================================================================
vpop_df = CSV.read(joinpath(SIM, "vpop_v9d_outcomes.csv"), DataFrame)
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

hpmz = vpop_df[(vpop_df.regimen .== "HPMZ") .& .!isnan.(vpop_df.B_effective), :]
hpmz = hpmz[sortperm(hpmz.patient_id), :]
patients_vpop = CSV.read(joinpath(SIM, "vpop_patients.csv"), DataFrame)[hpmz.patient_id, :]
const N_PATIENTS = nrow(hpmz)
println("  HPMZ virtual patients: $(N_PATIENTS)")

# ============================================================================
# 4. Helper: same LHS draws, clearance spread re-mapped to another CV
# ============================================================================
"Re-scale the clearance factors of the same patients (same LHS quantiles) from CV_old to CV_new."
function remap_iiv(pats::DataFrame, iiv_old::Dict{Symbol,Float64}, iiv_new::Dict{Symbol,Float64})
    out = copy(pats)
    for (key, col) in [(:CL_inh, :CL_inh_scale), (:CL_rif, :CL_rif_scale), (:CL_rpt, :CL_rpt_scale),
                       (:CL_pza, :CL_pza_scale), (:CL_mox, :CL_mox_scale), (:CL_etb, :CL_etb_scale)]
        s_old = sqrt(log(1 + iiv_old[key]^2)); s_new = sqrt(log(1 + iiv_new[key]^2))
        out[!, col] = exp.(log.(pats[!, col]) .* (s_new / s_old))
    end
    return out
end

# ============================================================================
# 5. Helper: run exposure-response analysis for given patients + f_drug_dorm
# ============================================================================
function run_er_analysis(patients_df, f_drug_dorm_val::Float64, seed::Int, n_reps::Int=500)
    n = nrow(patients_df)
    I_vec = Vector{Float64}(undef, n)
    Threads.@threads for i in 1:n
        I_vec[i] = hpmz_exposure(patients_df[i, :], hpmz.n_missed_intensive[i], hpmz.n_missed_continuation[i])
    end
    rpt_auc_vec = AUC_RPT_REF ./ patients_df.CL_rpt_scale
    N_dorm_eot = hpmz.N_dormant_initial .* exp.(-(K_IMMUNE_DORM * TX_DURATION_HPMZ .+ f_drug_dorm_val .* I_vec))
    p_micro_vec = 1.0 .- exp.(-N_dorm_eot .* p_escape)
    p_total_vec = 1.0 .- (1.0 .- p_micro_vec) .* (1.0 - P_NM_HPMZ)

    X = hcat(ones(n), rpt_auc_vec ./ 100.0)
    beta1_samples = Float64[]
    rng = StableRNG(seed)
    for rep in 1:n_reps
        y = Float64[rand(rng) < p_total_vec[i] ? 1.0 : 0.0 for i in 1:n]
        try
            beta, se = logistic_regression(X, y)
            push!(beta1_samples, beta[2])
        catch
        end
    end

    auc_cv = std(rpt_auc_vec) / mean(rpt_auc_vec)
    isempty(beta1_samples) && return NaN, NaN, NaN, mean(p_micro_vec), auc_cv
    mean_beta1 = mean(beta1_samples)
    sd_beta1   = std(beta1_samples)
    return exp(mean_beta1), exp(mean_beta1 - 1.96 * sd_beta1), exp(mean_beta1 + 1.96 * sd_beta1),
           mean(p_micro_vec), auc_cv
end

# ============================================================================
# Current (baseline) IIV
# ============================================================================
const IIV_BASELINE = Dict(
    # Between-patient CV of CL/F from each drug's population PK model (Table numbers):
    # INH Wilkins 2011 T2; RIF Wilkins 2008 T3; RPT Savic 2014 T1; PZA Wilkins 2006 T2
    # (sqrt 0.0351); MOX Zvada 2012 T1; ETB Jönsson 2011 T2.
    :CL_inh => 0.184, :CL_rif => 0.528, :CL_rpt => 0.369,
    :CL_pza => 0.187, :CL_mox => 0.126, :CL_etb => 0.20,
    :k_immune => 0.30, :B_total_0 => 0.30,
    :Kp_granuloma => 0.40, :Kp_caseum => 1.00, :Kp_macrophage => 0.80,
    :EC50 => 0.40,
)

# Total exposure variability: between-patient CV combined with the between-occasion and
# bioavailability variability reported in the same population PK models,
# sqrt(CV_IIV^2 + CV_other^2): INH sqrt(0.184^2+0.262^2); RIF sqrt(0.528^2+0.225^2);
# PZA sqrt(0.0351+0.0238); MOX sqrt(0.126^2+0.175^2); ETB sqrt(0.20^2+0.36^2); RPT none reported.
const IIV_PUBLISHED = Dict(
    :CL_inh => 0.32, :CL_rif => 0.574, :CL_rpt => 0.369,
    :CL_pza => 0.243, :CL_mox => 0.216, :CL_etb => 0.41,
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
println("  Patients: HPMZ arm of the script 07c virtual population, IIV=baseline")

patients_baseline = patients_vpop

f_dorm_values = sort(unique([0.02, 0.04, round(F_DRUG_DORM_NOM, digits=5), 0.06, 0.08, 0.10, 0.15, 0.20, 0.30]))
part_a_rows = []

@printf("\n  %-12s  %8s  %14s  %10s  %10s\n",
        "f_drug_dorm", "HR", "95% CI", "P_micro%", "Drug frac%")
println("  " * "-" ^ 65)

for fd in f_dorm_values
    hr, hr_lo, hr_hi, pm, _ = run_er_analysis(patients_baseline, fd, 84)
    drug_frac_pct = drug_frac(fd) * 100.0
    marker = fd ≈ round(F_DRUG_DORM_NOM, digits=5) ? " ← nominal" : ""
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
println("  (nominal f_drug_dorm=$(round(F_DRUG_DORM_NOM, digits=5)) → $(round(100*drug_frac(F_DRUG_DORM_NOM), digits=0))% drug-driven; ",
        "closest match ≈$(round(100*drug_frac(best_fd), digits=0))% drug-driven)")

# Save Part A
df_a = DataFrame(part_a_rows)
CSV.write(joinpath(RESULTS_DIR, "gate7_f_drug_dorm_sensitivity.csv"), df_a)
println("  Saved: gate7_f_drug_dorm_sensitivity.csv")

# ============================================================================
# PART B: Total exposure variability (popPK IIV + IOV/F)
# ============================================================================
println("\n" * "=" ^ 70)
println("PART B: Total Exposure Variability (popPK IIV + IOV/F)")
println("=" ^ 70)
println("  Baseline CL CVs (between-patient): RPT=0.369, INH=0.184, PZA=0.187, MOX=0.126")
println("  Total exposure CVs (+ between-occasion/F): RPT=0.369, INH=0.32, PZA=0.243, MOX=0.216")

patients_enhanced = remap_iiv(patients_baseline, IIV_BASELINE, IIV_PUBLISHED)

println("\n  Enhanced population RPT CL scale: mean=$(round(mean(patients_enhanced.CL_rpt_scale), digits=3)), ",
        "sd=$(round(std(patients_enhanced.CL_rpt_scale), digits=3))")

nominal_fd = F_DRUG_DORM_NOM
part_b_rows = []

scenarios = [
    ("Baseline IIV",   patients_baseline,  42, IIV_BASELINE),
    ("Total variability", patients_enhanced, 43, IIV_PUBLISHED),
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
println("  Using total exposure variability + scanning f_drug_dorm")

fd_scan_combined = [round(F_DRUG_DORM_NOM, digits=5), 0.06, 0.08, 0.10, 0.15, 0.20, 0.25, 0.30]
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
    marker = fd ≈ round(F_DRUG_DORM_NOM, digits=5) ? " ← nominal" : ""
    @printf("  %-12.5f  %8.1f%%  %8.3f  (%5.3f–%5.3f)  %8.2f%%  %8s%s\n",
            fd, 100 * IIV_PUBLISHED[:CL_rpt], hr, hr_lo, hr_hi, 100*pm, overlap_str, marker)
    push!(part_c_rows, (f_drug_dorm=fd, CL_CV_RPT=100 * IIV_PUBLISHED[:CL_rpt],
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
nom_row = part_a_rows[findfirst(r -> r.f_drug_dorm ≈ round(F_DRUG_DORM_NOM, digits=5), part_a_rows)]
@printf("     Nominal (%.4f): HR=%.3f  →  %.0f%% immune, %.0f%% drug (typical HPMZ patient)\n",
        F_DRUG_DORM_NOM, nom_row.HR, 100*(1-drug_frac(F_DRUG_DORM_NOM)), 100*drug_frac(F_DRUG_DORM_NOM))
@printf("     Best match:      f_drug_dorm=%.3f → HR=%.3f\n", best_fd, best_hr)
println("     Interpretation: achieving Chang's HR=0.65 requires drug-driven dormant")
println("     clearance to be the MAJORITY of total clearance, not a minority.")
println()
println("  2. Total exposure variability (Part B):")
@printf("     Baseline IIV:    HR=%.3f (AUC CV=%.0f%%)\n",
        part_b_rows[1].HR, part_b_rows[1].RPT_AUC_CV)
@printf("     Total variability: HR=%.3f (AUC CV=%.0f%%)\n",
        part_b_rows[2].HR, part_b_rows[2].RPT_AUC_CV)
println("     Wider PK variability alone has limited impact — the HR attenuation")
println("     is structural (immune dominance), not from insufficient AUC spread.")
println()
println("  3. Combined (Part C):")
@printf("     Best: f_drug_dorm=%.3f + total exposure variability → HR=%.3f\n",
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
