"""
Script 14: Confidence Intervals for Key VPop Predictions

Computes bootstrap 95% CIs for all key model predictions from the 10,000-patient
VPop v9d simulation. CIs allow comparison with published trial confidence intervals
and demonstrate the precision of model predictions.

Methods:
  - Non-parametric bootstrap (10,000 resamples) for all rate estimates
  - Percentile method for CI construction
  - CIs reported for: P_unfav, P_micro, conversion rate, conversion week,
    median B_effective, EBA metrics
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using CSV, DataFrames, Printf, Random, Statistics

println("=" ^ 70)
println("Script 14: Confidence Intervals for Key VPop Predictions")
println("=" ^ 70)

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Load VPop outcomes
# ============================================================================
vpop_df = CSV.read(joinpath(ROOT, "results", "simulations", "vpop_v9d_outcomes.csv"), DataFrame)
println("Loaded $(nrow(vpop_df)) patient-regimen outcomes")

# P_NON_MICRO (Chang 2024)
const P_NON_MICRO = Dict(
    "HRZE"    => 0.115,
    "HPMZ"    => 0.098,
    "HPZ"     => 0.082,
    "REMoxTB" => 0.100,
)

# Clinical references: unfavourable outcome (Study 31) and microbiological relapse (Chang 2024).
# REMoxTB is a different trial with a different control-arm baseline, so its absolute rates are
# not compared here; it is validated by within-trial relapse ratios (section 5b, from script 07c).
# No sourced week-8 conversion value -> NaN.
const CLINICAL = Dict(
    "HRZE"    => (unfav=14.6, micro=3.1, conv=NaN),
    "HPMZ"    => (unfav=15.5, micro=5.7, conv=NaN),
    "HPZ"     => (unfav=17.7, micro=9.6, conv=NaN),
    "REMoxTB" => (unfav=NaN, micro=NaN, conv=NaN),
)

# Calibrate p_escape (same as v9d)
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
@printf("  p_escape = %.6e\n", p_escape)

# ============================================================================
# 2. Compute per-patient probabilities
# ============================================================================
vpop_df.P_micro = 1.0 .- exp.(-vpop_df.B_effective .* p_escape)
vpop_df.P_total = [1.0 - (1.0 - vpop_df.P_micro[i]) * (1.0 - P_NON_MICRO[vpop_df.regimen[i]])
                   for i in 1:nrow(vpop_df)]

# Conversion at week 8 (day 56)
vpop_df.converted_wk8 = [!isnan(vpop_df.conversion_day[i]) && vpop_df.conversion_day[i] <= 56.0
                          for i in 1:nrow(vpop_df)]

# ============================================================================
# 3. Bootstrap function
# ============================================================================
const N_BOOT = 10_000

function bootstrap_ci(data::AbstractVector, stat_fn::Function;
                       n_boot::Int=N_BOOT, alpha::Float64=0.05, rng=Random.default_rng())
    n = length(data)
    boot_stats = Float64[]
    for _ in 1:n_boot
        idx = rand(rng, 1:n, n)
        push!(boot_stats, stat_fn(data[idx]))
    end
    sort!(boot_stats)
    lo = boot_stats[max(1, round(Int, alpha/2 * n_boot))]
    hi = boot_stats[min(n_boot, round(Int, (1 - alpha/2) * n_boot))]
    return (point=stat_fn(data), lo=lo, hi=hi)
end

function bootstrap_rate(binary_vec::AbstractVector; n_boot::Int=N_BOOT, rng=Random.default_rng())
    bootstrap_ci(Float64.(binary_vec), mean; n_boot=n_boot, rng=rng)
end

# ============================================================================
# 4. Main CI computation
# ============================================================================
println("\n" * "=" ^ 70)
println("BOOTSTRAP 95% CONFIDENCE INTERVALS ($(N_BOOT) resamples)")
println("=" ^ 70)

Random.seed!(2024)

results_all = DataFrame()

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    d = vpop_df[(vpop_df.regimen .== reg) .& .!isnan.(vpop_df.B_effective), :]

    println("\n  ──── $(reg) (n=$(nrow(d))) ────")
    clin = CLINICAL[reg]

    # P_micro
    pm_ci = bootstrap_ci(d.P_micro, x -> 100.0 * mean(x))
    @printf("    P_micro:      %5.1f%% (95%% CI: %5.1f%%–%5.1f%%)  [clinical: %.1f%%]\n",
            pm_ci.point, pm_ci.lo, pm_ci.hi, clin.micro)

    # P_total (unfavorable)
    pt_ci = bootstrap_ci(d.P_total, x -> 100.0 * mean(x))
    @printf("    P_unfavorable: %5.1f%% (95%% CI: %5.1f%%–%5.1f%%)  [clinical: %.1f%%]\n",
            pt_ci.point, pt_ci.lo, pt_ci.hi, clin.unfav)

    # Conversion rate at week 8
    conv_ci = bootstrap_ci(Float64.(d.converted_wk8), x -> 100.0 * mean(x))
    @printf("    Conv (wk 8):  %5.1f%% (95%% CI: %5.1f%%–%5.1f%%)  [clinical: %.1f%%]\n",
            conv_ci.point, conv_ci.lo, conv_ci.hi, clin.conv)

    # Median conversion day (among those who convert)
    conv_days = d[.!isnan.(d.conversion_day), :conversion_day]
    conv_wk_ci = bootstrap_ci(conv_days, x -> median(x) / 7.0)
    @printf("    Median conv week: %4.1f (95%% CI: %4.1f–%4.1f)\n",
            conv_wk_ci.point, conv_wk_ci.lo, conv_wk_ci.hi)

    # Median B_effective (log10)
    beff_ci = bootstrap_ci(d.B_effective, x -> log10(max(median(x), 1e-15)))
    @printf("    log10(B_eff): %5.2f (95%% CI: %5.2f–%5.2f)\n",
            beff_ci.point, beff_ci.lo, beff_ci.hi)

    # P90 B_effective
    beff_p90_ci = bootstrap_ci(d.B_effective, x -> log10(max(quantile(x, 0.90), 1e-15)))
    @printf("    log10(B_eff P90): %5.2f (95%% CI: %5.2f–%5.2f)\n",
            beff_p90_ci.point, beff_p90_ci.lo, beff_p90_ci.hi)

    push!(results_all, (regimen=reg, metric="P_micro_pct",
          point=pm_ci.point, ci_lo=pm_ci.lo, ci_hi=pm_ci.hi,
          clinical=clin.micro), promote=true)
    push!(results_all, (regimen=reg, metric="P_unfav_pct",
          point=pt_ci.point, ci_lo=pt_ci.lo, ci_hi=pt_ci.hi,
          clinical=clin.unfav), promote=true)
    push!(results_all, (regimen=reg, metric="conv_wk8_pct",
          point=conv_ci.point, ci_lo=conv_ci.lo, ci_hi=conv_ci.hi,
          clinical=clin.conv), promote=true)
    push!(results_all, (regimen=reg, metric="median_conv_week",
          point=conv_wk_ci.point, ci_lo=conv_wk_ci.lo, ci_hi=conv_wk_ci.hi,
          clinical=NaN), promote=true)
    push!(results_all, (regimen=reg, metric="log10_Beff_median",
          point=beff_ci.point, ci_lo=beff_ci.lo, ci_hi=beff_ci.hi,
          clinical=NaN), promote=true)
    push!(results_all, (regimen=reg, metric="log10_Beff_P90",
          point=beff_p90_ci.point, ci_lo=beff_p90_ci.lo, ci_hi=beff_p90_ci.hi,
          clinical=NaN), promote=true)
end

# ============================================================================
# 5. Between-regimen comparisons with CIs
# ============================================================================
println("\n" * "=" ^ 70)
println("BETWEEN-REGIMEN COMPARISONS (with CIs)")
println("=" ^ 70)

# HPMZ vs HRZE P_total difference
hpmz_pt = vpop_df[(vpop_df.regimen .== "HPMZ") .& .!isnan.(vpop_df.B_effective), :P_total]
hrze_pt = vpop_df[(vpop_df.regimen .== "HRZE") .& .!isnan.(vpop_df.B_effective), :P_total]

# Paired bootstrap (same patients across regimens)
Random.seed!(2025)
n_pts = min(length(hpmz_pt), length(hrze_pt))
hpmz_v = hpmz_pt[1:n_pts]
hrze_v = hrze_pt[1:n_pts]

diff_boot = Float64[]
for _ in 1:N_BOOT
    idx = rand(1:n_pts, n_pts)
    d_hpmz = 100.0 * mean(hpmz_v[idx])
    d_hrze = 100.0 * mean(hrze_v[idx])
    push!(diff_boot, d_hpmz - d_hrze)
end
sort!(diff_boot)
diff_point = 100.0 * mean(hpmz_v) - 100.0 * mean(hrze_v)
diff_lo = diff_boot[max(1, round(Int, 0.025 * N_BOOT))]
diff_hi = diff_boot[min(N_BOOT, round(Int, 0.975 * N_BOOT))]

@printf("\n  HPMZ vs HRZE P_unfav difference:\n")
@printf("    Δ = %+.1f pp (95%% CI: %+.1f to %+.1f pp)\n", diff_point, diff_lo, diff_hi)
@printf("    Clinical (Dorman 2021): Δ = +1.0 pp (95%% CI: -2.6 to +4.5 pp)\n")
if diff_lo <= 4.5 && diff_hi >= -2.6
    println("    → Model CI overlaps clinical CI")
else
    println("    → Model and clinical CIs do not overlap")
end

# Noninferiority margin check (6.6 pp margin from Study 31)
pct_above_margin = 100.0 * mean(diff_boot .> 6.6)
@printf("    P(Δ > 6.6 pp noninferiority margin) = %.1f%%\n", pct_above_margin)

# HPMZ vs HRZE P_micro difference
hpmz_pm = vpop_df[(vpop_df.regimen .== "HPMZ") .& .!isnan.(vpop_df.B_effective), :P_micro]
hrze_pm = vpop_df[(vpop_df.regimen .== "HRZE") .& .!isnan.(vpop_df.B_effective), :P_micro]

hpmz_pm_v = hpmz_pm[1:n_pts]
hrze_pm_v = hrze_pm[1:n_pts]

diff_micro_boot = Float64[]
for _ in 1:N_BOOT
    idx = rand(1:n_pts, n_pts)
    push!(diff_micro_boot, 100.0*mean(hpmz_pm_v[idx]) - 100.0*mean(hrze_pm_v[idx]))
end
sort!(diff_micro_boot)

@printf("\n  HPMZ vs HRZE P_micro difference:\n")
@printf("    Δ = %+.1f pp (95%% CI: %+.1f to %+.1f pp)\n",
        100*mean(hpmz_pm_v) - 100*mean(hrze_pm_v),
        diff_micro_boot[250], diff_micro_boot[9750])

# HPZ vs HPMZ
hpz_pt = vpop_df[(vpop_df.regimen .== "HPZ") .& .!isnan.(vpop_df.B_effective), :P_total]
hpz_v = hpz_pt[1:n_pts]

diff_hpz_boot = Float64[]
for _ in 1:N_BOOT
    idx = rand(1:n_pts, n_pts)
    push!(diff_hpz_boot, 100.0*mean(hpz_v[idx]) - 100.0*mean(hpmz_v[idx]))
end
sort!(diff_hpz_boot)

@printf("\n  HPZ vs HPMZ P_unfav difference:\n")
@printf("    Δ = %+.1f pp (95%% CI: %+.1f to %+.1f pp)\n",
        100*mean(hpz_v) - 100*mean(hpmz_v),
        diff_hpz_boot[250], diff_hpz_boot[9750])
@printf("    Clinical (Dorman 2021): Δ = +3.0 pp (HPZ vs HRZE)\n")

# ============================================================================
# 5b. REMoxTB external validation: within-trial relapse ratios (script 07c)
# ============================================================================
println("\n" * "=" ^ 70)
println("REMoxTB EXTERNAL VALIDATION (relapse ratio vs trial's own HRZE control)")
println("=" ^ 70)
remox_val = CSV.read(joinpath(ROOT, "results", "simulations", "remox_validation.csv"), DataFrame)
for r in eachrow(remox_val)
    @printf("  %-24s model %.2f (95%% CI %.2f–%.2f)   observed %.2f (95%% CI %.2f–%.2f)  [%d/%d]\n",
            r.label, r.ratio_model, r.ratio_model_lo, r.ratio_model_hi,
            r.ratio_obs, r.ratio_obs_lo, r.ratio_obs_hi, r.relapse_obs, r.n_obs)
    push!(results_all, (regimen=String(r.arm), metric="relapse_ratio_vs_HRZE",
          point=r.ratio_model, ci_lo=r.ratio_model_lo, ci_hi=r.ratio_model_hi,
          clinical=r.ratio_obs), promote=true)
end

# ============================================================================
# 6. Key metric summary table
# ============================================================================
println("\n" * "=" ^ 70)
println("SUMMARY: KEY PREDICTIONS WITH 95% CIs")
println("=" ^ 70)

@printf("\n  %-10s  %-18s  %20s  %12s  %8s\n",
        "Regimen", "Metric", "Model (95% CI)", "Clinical", "Match?")
println("  " * "-" ^ 75)

for reg in ["HRZE", "HPMZ", "HPZ", "REMoxTB"]
    for metric in ["P_unfav_pct", "P_micro_pct", "conv_wk8_pct"]
        row = results_all[(results_all.regimen .== reg) .& (results_all.metric .== metric), :]
        nrow(row) == 0 && continue
        r = row[1, :]
        label = metric == "P_unfav_pct" ? "P_unfavorable" :
                metric == "P_micro_pct" ? "P_micro" : "Conv wk8"
        clin_str = isnan(r.clinical) ? "—" : @sprintf("%.1f%%", r.clinical)
        match = isnan(r.clinical) ? "" :
                (r.ci_lo <= r.clinical <= r.ci_hi ? "✅" :
                 abs(r.point - r.clinical) < 3.0 ? "~" : "≠")
        @printf("  %-10s  %-18s  %5.1f%% (%5.1f–%5.1f%%)  %12s  %8s\n",
                reg, label, r.point, r.ci_lo, r.ci_hi, clin_str, match)
    end
    println("  " * "-" ^ 75)
end

# ============================================================================
# 7. Save results
# ============================================================================
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_confidence_intervals.csv"), results_all)
println("\nSaved: results/simulations/vpop_confidence_intervals.csv")

# Save comparison summary
comparison_df = DataFrame(
    comparison = ["HPMZ_vs_HRZE_Punfav", "HPMZ_vs_HRZE_Pmicro", "HPZ_vs_HPMZ_Punfav"],
    delta_pp = [diff_point,
                100*mean(hpmz_pm_v) - 100*mean(hrze_pm_v),
                100*mean(hpz_v) - 100*mean(hpmz_v)],
    ci_lo = [diff_lo, diff_micro_boot[250], diff_hpz_boot[250]],
    ci_hi = [diff_hi, diff_micro_boot[9750], diff_hpz_boot[9750]],
)
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_comparison_cis.csv"), comparison_df)
println("Saved: results/simulations/vpop_comparison_cis.csv")

println("\n" * "=" ^ 70)
println("Script 14 complete.")
println("=" ^ 70)
