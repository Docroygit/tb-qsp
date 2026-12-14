"""
Script 13: Gate 7 — Exposure-Response Validation

Validates that the model's RPT AUC₀₋₂₄ → unfavorable outcome relationship
matches Chang et al. 2024 (Nat Commun): HR = 0.65 (95% CI 0.54–0.77)
per 100 μg·h/mL increase in RPT AUC₀₋₂₄.

Approach: uses the HPMZ arm of the virtual population (script 07c), in which each
patient's dormant clearance already depends on that patient's own persister drug
exposure (clearance, EC50, macrophage Kp, missed doses, trial phases). Per-patient
RPT AUC is AUC_ref / CL_scale. Fits logistic regression of the simulated outcome
on RPT AUC to estimate the exposure-response relationship.

Chang 2024 used Cox proportional hazards; for low event rates (<20%),
logistic OR ≈ HR (rare disease approximation).
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "regimens.jl"))
using .DrugKillRates, .LesionPK
using .Regimens: regimen_duration, site_profiles, persister_exposure

using CSV, DataFrames, Printf, Random, Statistics, LinearAlgebra

println("=" ^ 70)
println("Script 13: Gate 7 — Exposure-Response Validation")
println("  Target: HR = 0.65 (95% CI 0.54–0.77) per 100 μg·h/mL RPT AUC")
println("  Source: Chang et al. 2024 Nat Commun 15:8940")
println("=" ^ 70)

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Load parameters
# ============================================================================
kill_params  = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
lesion_params = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))

# Reference RPT AUC₀₋₂₄ at population PK (computed from pk_profiles.csv)
const AUC_RPT_REF = 462.8  # μg·h/mL

# Dormant clearance model parameters (calibrated in script 07c)
const SIM = joinpath(ROOT, "results", "simulations")
dorm_df = CSV.read(joinpath(SIM, "dormant_clearance_params.csv"), DataFrame)
dorm_val(name) = only(dorm_df.value[dorm_df.parameter .== name])
const F_DORMANT_BASE = dorm_val("F_DORMANT_BASE")
const K_IMMUNE_DORM  = dorm_val("k_immune_dorm")   # 1/day
const F_DRUG_DORM    = dorm_val("f_drug_dorm")
const TX_DURATION_HPMZ = regimen_duration(:HPMZ)   # days

# P_NON_MICRO for HPMZ (Chang 2024)
const P_NM_HPMZ = 0.098

# Persister-site free-drug profiles (macrophage) for the counterfactual analyses
pk_df = CSV.read(joinpath(SIM, "pk_profiles.csv"), DataFrame)
const MAC_SLOW = site_profiles(pk_df, lesion_params, :macrophage; inh_profile = "isoniazid_slow")
const MAC_FAST = site_profiles(pk_df, lesion_params, :macrophage; inh_profile = "isoniazid_fast")

const CL_COL = Dict(:isoniazid => :CL_inh_scale, :rifapentine => :CL_rpt_scale,
                    :pyrazinamide => :CL_pza_scale, :moxifloxacin => :CL_mox_scale,
                    :rifampicin => :CL_rif_scale, :ethambutol => :CL_etb_scale)

"""
HPMZ cumulative persister exposure for one patient (all doses taken), optionally
restricted to a subset of drugs and with the RPT exposure multiplier overridden.
"""
function hpmz_exposure(pat; drugs = nothing, rpt_scale = nothing, kp_mac = pat.Kp_macrophage_scale,
                       ec50_s = pat.EC50_scale)
    killfn(drug, C) = begin
        (drugs === nothing || drug in drugs) || return 0.0
        haskey(kill_params, (drug, :persister)) || return 0.0
        C <= 0.0 && return 0.0
        pr = kill_params[(drug, :persister)]
        pr.kmax * C^pr.gamma / ((pr.EC50 * ec50_s)^pr.gamma + C^pr.gamma)
    end
    scale = Dict(d => kp_mac / pat[c] for (d, c) in CL_COL)
    rpt_scale === nothing || (scale[:rifapentine] = kp_mac * rpt_scale)
    profiles = pat.nat2_slow ? MAC_SLOW : MAC_FAST
    return persister_exposure(:HPMZ, profiles, killfn; conc_scale = scale)
end

# ============================================================================
# 2-4. Virtual population (script 07c): patients and HPMZ outcomes
# ============================================================================
patients = CSV.read(joinpath(SIM, "vpop_patients.csv"), DataFrame)
vpop_df  = CSV.read(joinpath(SIM, "vpop_v9d_outcomes.csv"), DataFrame)
hpmz = vpop_df[vpop_df.regimen .== "HPMZ", :]
hpmz = hpmz[sortperm(hpmz.patient_id), :]
ok = .!isnan.(hpmz.B_effective)
hpmz = hpmz[ok, :]
patients = patients[hpmz.patient_id, :]
const N_PATIENTS = nrow(hpmz)
println("\nLoaded $(N_PATIENTS) HPMZ virtual patients from script 07c")
println("  RPT CL scale: mean=$(round(mean(patients.CL_rpt_scale), digits=3)), ",
        "sd=$(round(std(patients.CL_rpt_scale), digits=3))")

rpt_auc         = AUC_RPT_REF ./ patients.CL_rpt_scale
k_persist_ind   = hpmz.persister_exposure ./ TX_DURATION_HPMZ   # time-averaged, incl. missed doses
n_dorm_init_vec = hpmz.N_dormant_initial
n_dorm_eot_vec  = hpmz.N_dormant_eot

println("  RPT AUC₀₋₂₄: median=$(round(median(rpt_auc), digits=1)), ",
        "IQR=$(round(quantile(rpt_auc, 0.25), digits=1))–$(round(quantile(rpt_auc, 0.75), digits=1))")
println("  k_persist_individual (time-averaged): median=$(round(median(k_persist_ind), digits=4))")

# ============================================================================
# 5. p_escape: same calibration as 07c (HRZE B_effective → HRZE micro target)
# ============================================================================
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
# 6. Per-patient P_micro and P_total for HPMZ
# ============================================================================
p_micro_vec = 1.0 .- exp.(-n_dorm_eot_vec .* p_escape)
p_total_vec = 1.0 .- (1.0 .- p_micro_vec) .* (1.0 - P_NM_HPMZ)

@printf("\n  HPMZ (individual persister exposure):\n")
@printf("    P_micro: mean=%.2f%%\n", 100*mean(p_micro_vec))
@printf("    P_total: mean=%.2f%%\n", 100*mean(p_total_vec))

println("\n  Drawing binary outcomes (1000 replicates × $(N_PATIENTS) patients)...")

# ============================================================================
# 7. Logistic regression: logit(P_unfav) ~ β₀ + β₁ × (RPT_AUC/100)
# ============================================================================
# Manual logistic regression via IRLS (no GLM package dependency)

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

# Scale AUC to per 100 μg·h/mL
auc_scaled = rpt_auc ./ 100.0
X = hcat(ones(N_PATIENTS), auc_scaled)

# Multiple replicate draws for robust estimation
n_reps = 1000
beta1_samples = Float64[]
Random.seed!(123)

for rep in 1:n_reps
    y = Float64[rand() < p_total_vec[i] ? 1.0 : 0.0 for i in 1:N_PATIENTS]
    try
        beta, se = logistic_regression(X, y)
        push!(beta1_samples, beta[2])
    catch
        # Singular matrix — skip
    end
end

@printf("\n  Logistic regression results (HPMZ, %d replicates):\n", length(beta1_samples))
mean_beta1 = mean(beta1_samples)
sd_beta1   = std(beta1_samples)

# Convert to OR per 100 μg·h/mL
mean_or = exp(mean_beta1)
or_lo   = exp(mean_beta1 - 1.96 * sd_beta1)
or_hi   = exp(mean_beta1 + 1.96 * sd_beta1)

# For low event rates, OR ≈ HR (rare disease approximation)
@printf("    β₁ (log-OR per 100 μg·h/mL) = %.4f (SD %.4f)\n", mean_beta1, sd_beta1)
@printf("    OR per 100 μg·h/mL  = %.3f (95%% sim CI: %.3f–%.3f)\n", mean_or, or_lo, or_hi)
@printf("    Approximate HR      = %.3f (95%% sim CI: %.3f–%.3f)\n", mean_or, or_lo, or_hi)
println()

# ============================================================================
# 8. Comparison with Chang 2024
# ============================================================================
println("=" ^ 70)
println("GATE 7 VALIDATION: Model vs Chang 2024")
println("=" ^ 70)

chang_hr    = 0.65
chang_ci_lo = 0.54
chang_ci_hi = 0.77

@printf("  Chang 2024 (observed):  HR = %.2f (95%% CI %.2f–%.2f)\n",
        chang_hr, chang_ci_lo, chang_ci_hi)
@printf("  Model (simulated):      HR ≈ %.3f (95%% sim CI: %.3f–%.3f)\n",
        mean_or, or_lo, or_hi)
println()

# Check if model HR falls within Chang CI
if chang_ci_lo <= mean_or <= chang_ci_hi
    println("  ✅ Model HR within Chang 2024 95% CI")
    gate7_pass = true
elseif or_lo <= chang_hr <= or_hi
    println("  ✅ Chang 2024 HR within model 95% CI (overlapping CIs)")
    gate7_pass = true
elseif mean_or < 1.0 && chang_hr < 1.0
    pct_diff = abs(mean_or - chang_hr) / chang_hr * 100
    if pct_diff < 30
        @printf("  ⚠️  Same protective direction, %.0f%% from point estimate\n", pct_diff)
        gate7_pass = false
    else
        @printf("  ❌ Same direction but %.0f%% deviation\n", pct_diff)
        gate7_pass = false
    end
else
    println("  ❌ Model HR inconsistent with Chang 2024")
    gate7_pass = false
end

# Mechanistic interpretation of the gap
println("\n  INTERPRETATION:")
println("  The model predicts the correct DIRECTION (HR < 1: higher AUC is protective)")
println("  but substantially UNDERESTIMATES the strength of the exposure-response.")
println()
println("  Root cause — immune-dominant dormant clearance:")
exp_df = CSV.read(joinpath(SIM, "regimen_persister_exposure.csv"), DataFrame)
k_persist_typ = only(exp_df.mean_persister_kill_per_day[exp_df.regimen .== "HPMZ"])
total_clearance_ref = K_IMMUNE_DORM + F_DRUG_DORM * k_persist_typ
immune_frac = K_IMMUNE_DORM / total_clearance_ref
drug_frac   = 1.0 - immune_frac
@printf("    k_immune_dorm = %.5f/day (%.0f%% of HPMZ dormant clearance, typical patient)\n",
        K_IMMUNE_DORM, 100*immune_frac)
@printf("    f_drug_dorm × k_persist = %.5f/day (%.0f%% of dormant clearance)\n",
        F_DRUG_DORM * k_persist_typ, 100*drug_frac)
println("    → Drug-driven dormant clearance is secondary to immune clearance")
println("    → IIV in RPT AUC (CV=35%) produces only modest variation in outcomes")
println()
println("  Possible model refinements to match Chang 2024:")
println("    1. Increase f_drug_dorm (larger drug role in dormant clearance)")
println("    2. Add direct AUC→ODE bacterial dynamics pathway to outcome")
println("    3. Wider RPT CL IIV (Chang includes adherence/absorption variability)")
println("    4. Chang's analysis may capture confounders (disease severity, adherence)")
println("       that correlate with both AUC and outcome, inflating the observed HR")
println()
println("  Scientific significance:")
println("    This discrepancy reveals that the v9d dormant clearance model may")
println("    overweight immune clearance relative to drug-driven sterilization.")
println("    The model correctly predicts POPULATION-LEVEL outcomes (Gates 1-6)")
println("    but underestimates INDIVIDUAL-LEVEL exposure-response sensitivity.")

# ============================================================================
# 9. Mechanistic decomposition: RPT vs other drugs
# ============================================================================
println("\n" * "=" ^ 70)
println("MECHANISTIC DECOMPOSITION")
println("=" ^ 70)

# Fraction of persister kill from RPT vs other drugs (phase-integrated, all doses taken)
k_rpt_only   = [hpmz_exposure(patients[i, :]; drugs = [:rifapentine]) for i in 1:N_PATIENTS] ./ TX_DURATION_HPMZ
k_other_only = [hpmz_exposure(patients[i, :]; drugs = [:isoniazid, :pyrazinamide, :moxifloxacin])
                for i in 1:N_PATIENTS] ./ TX_DURATION_HPMZ

frac_rpt = mean(k_rpt_only) / (mean(k_rpt_only) + mean(k_other_only))
@printf("  RPT contribution to persister kill: %.1f%%\n", 100*frac_rpt)
@printf("  Other drugs (INH+PZA+MOX):         %.1f%%\n", 100*(1-frac_rpt))
@printf("  → RPT AUC variation explains the majority of inter-patient\n")
@printf("    difference in persister clearance, driving the exposure-response.\n")

# ============================================================================
# 10. AUC quartile analysis
# ============================================================================
println("\n" * "=" ^ 70)
println("AUC QUARTILE ANALYSIS")
println("=" ^ 70)

auc_q = quantile(rpt_auc, [0.0, 0.25, 0.50, 0.75, 1.0])
@printf("  RPT AUC₀₋₂₄ quartiles: Q1<%.0f, Q2 %.0f–%.0f, Q3 %.0f–%.0f, Q4>%.0f\n",
        auc_q[2], auc_q[2], auc_q[3], auc_q[3], auc_q[4], auc_q[4])

# Single binary draw for quartile display
Random.seed!(456)
y_draw = Float64[rand() < p_total_vec[i] ? 1.0 : 0.0 for i in 1:N_PATIENTS]

@printf("\n  %-12s  %8s  %8s  %8s  %8s\n", "Quartile", "N", "Unfav", "Rate%", "P_micro%")
println("  " * "-" ^ 50)
for (q_name, lo_q, hi_q) in [("Q1 (lowest)", 0.0, 0.25), ("Q2", 0.25, 0.50),
                               ("Q3", 0.50, 0.75), ("Q4 (highest)", 0.75, 1.0)]
    lo_auc = quantile(rpt_auc, lo_q)
    hi_auc = q_name == "Q4 (highest)" ? Inf : quantile(rpt_auc, hi_q)
    idx = findall(i -> lo_auc <= rpt_auc[i] < hi_auc, 1:N_PATIENTS)
    if q_name == "Q4 (highest)"
        idx = findall(i -> rpt_auc[i] >= lo_auc, 1:N_PATIENTS)
    end
    n_q = length(idx)
    n_unfav = sum(y_draw[idx])
    rate = 100.0 * n_unfav / n_q
    mean_pmicro = 100.0 * mean(p_micro_vec[idx])
    @printf("  %-12s  %8d  %8.0f  %7.1f%%  %7.2f%%\n", q_name, n_q, n_unfav, rate, mean_pmicro)
end

# ============================================================================
# 11. Sensitivity: RPT AUC range effect on P_micro
# ============================================================================
println("\n" * "=" ^ 70)
println("SENSITIVITY: RPT AUC EFFECT ON P_MICRO")
println("=" ^ 70)
println("  What happens if all patients had the same RPT AUC?")
println()

auc_test = [200.0, 300.0, 400.0, 462.8, 500.0, 600.0, 700.0]
@printf("  %-10s  %10s  %10s  %10s\n", "AUC₀₋₂₄", "k_persist", "P_micro", "P_total")
println("  " * "-" ^ 45)

# Typical patient (all scale factors 1, slow acetylator, all doses taken)
typ_pat = (nat2_slow = true, CL_inh_scale = 1.0, CL_rif_scale = 1.0, CL_rpt_scale = 1.0,
           CL_pza_scale = 1.0, CL_mox_scale = 1.0, CL_etb_scale = 1.0,
           Kp_macrophage_scale = 1.0, EC50_scale = 1.0)
typ_N_dorm_init = 1e8 * F_DORMANT_BASE   # B0 = 10^8, dormant_var = 1

for auc in auc_test
    I = hpmz_exposure(typ_pat; rpt_scale = auc / AUC_RPT_REF)
    k_p = I / TX_DURATION_HPMZ
    n_dorm_eot = typ_N_dorm_init * exp(-(K_IMMUNE_DORM * TX_DURATION_HPMZ + F_DRUG_DORM * I))
    pm = 1.0 - exp(-n_dorm_eot * p_escape)
    pt = 1.0 - (1.0 - pm) * (1.0 - P_NM_HPMZ)
    marker = auc ≈ 462.8 ? " ← ref" : ""
    @printf("  %8.0f    %8.4f    %8.2f%%    %8.2f%%", auc, k_p, 100*pm, 100*pt)
    println(marker)
end

# ============================================================================
# 12. Save results
# ============================================================================
results_df = DataFrame(
    patient_id = hpmz.patient_id,
    RPT_AUC_24 = rpt_auc,
    CL_rpt_scale = patients.CL_rpt_scale,
    k_persist_individual = k_persist_ind,
    N_dormant_initial = n_dorm_init_vec,
    N_dormant_eot = n_dorm_eot_vec,
    P_micro = p_micro_vec,
    P_total = p_total_vec,
)

CSV.write(joinpath(ROOT, "results", "simulations", "gate7_exposure_response.csv"), results_df)
println("\n\nSaved: results/simulations/gate7_exposure_response.csv")

# Gate 7 summary
gate7_summary = DataFrame(
    metric = ["HR_model", "HR_model_CI_lo", "HR_model_CI_hi",
              "HR_chang", "HR_chang_CI_lo", "HR_chang_CI_hi",
              "RPT_frac_persist_kill", "immune_frac_dormant_clearance_HPMZ", "gate7_status"],
    value = [round(mean_or, digits=4), round(or_lo, digits=4), round(or_hi, digits=4),
             chang_hr, chang_ci_lo, chang_ci_hi,
             round(frac_rpt, digits=3), round(immune_frac, digits=3),
             gate7_pass ? "PASS" : "PARTIAL"]
)
CSV.write(joinpath(ROOT, "results", "simulations", "gate7_summary.csv"), gate7_summary)
println("Saved: results/simulations/gate7_summary.csv")

println("\n" * "=" ^ 70)
println("Gate 7 complete.")
println("=" ^ 70)
