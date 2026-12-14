"""
Script 08: Full Head-to-Head HPMZ vs HRZE Comparison.

Aggregates results from all modules into a comprehensive comparison:
- VPop outcomes (v9d): P_micro, P_total, conversion, dormant clearance
- Resistance (script 03): f_MSW, f>MPC for each drug
- Synergy (script 04): Bliss SI, Chou-Talalay CI per subpopulation
- Granuloma spatial PK (script 10), metabolic state (script 11), PAE (script 12)
- Sensitivity (script 09): parameter importance, Hill robustness
- Negative controls: HPZ, REMoxTB predictions vs clinical data
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using CSV, DataFrames, Printf, Statistics

println("=" ^ 70)
println("Script 08: Full Head-to-Head Regimen Comparison")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")
const RESULTS = joinpath(ROOT, "results", "simulations")

# ============================================================================
# 1. Load all module results
# ============================================================================
println("\n--- Loading module results ---")

# VPop v9d outcomes
vpop_outcomes = nothing
vpop_summary = nothing
try
    global vpop_outcomes = CSV.read(joinpath(RESULTS, "vpop_v9d_outcomes.csv"), DataFrame)
    global vpop_summary  = CSV.read(joinpath(RESULTS, "vpop_v9d_summary.csv"), DataFrame)
    println("  VPop v9d: $(nrow(vpop_outcomes)) outcomes loaded")
catch e
    println("  WARNING: VPop v9d results not found — run script 07c first")
end

# Resistance MSW
msw_results = nothing
try
    global msw_results = CSV.read(joinpath(RESULTS, "msw_analysis.csv"), DataFrame)
    println("  Resistance MSW: $(nrow(msw_results)) entries loaded")
catch e
    println("  WARNING: MSW results not found — run script 03 first")
end

# Synergy
synergy_results = nothing
try
    global synergy_results = CSV.read(joinpath(RESULTS, "synergy_analysis.csv"), DataFrame)
    println("  Synergy: $(nrow(synergy_results)) entries loaded")
catch e
    println("  WARNING: Synergy results not found — run script 04 first")
end

# (DILI module removed — replaced by granuloma spatial PK, metabolic state, and PAE analyses)

# Sensitivity
hill_results = nothing
sobol_results = nothing
try
    global hill_results  = CSV.read(joinpath(RESULTS, "hill_sensitivity_persister_oat.csv"), DataFrame)
    global sobol_results = CSV.read(joinpath(RESULTS, "sobol_first_order.csv"), DataFrame)
    println("  Sensitivity: Hill OAT + Sobol loaded")
catch e
    println("  WARNING: Sensitivity results not found — run script 09 first")
end

# ============================================================================
# 2. Clinical trial reference data
# ============================================================================
println("\n" * "=" ^ 70)
println("CLINICAL REFERENCE DATA")
println("=" ^ 70)

const CLINICAL = Dict(
    :HRZE => (
        source="Study 31 (Dorman 2021 NEJM)",
        P_micro=0.031, P_non_micro=0.115, P_total=0.146,
        conv_wk8=0.770, duration=182, n=768,
        drugs="INH+RIF+PZA+ETB → INH+RIF"),
    :HPMZ => (
        source="Study 31 (Dorman 2021 NEJM)",
        P_micro=0.057, P_non_micro=0.098, P_total=0.155,
        conv_wk8=0.920, duration=119, n=791,
        drugs="INH+RPT+PZA+MOX → INH+RPT+MOX"),
    :HPZ => (
        source="Study 31 (Dorman 2021 NEJM)",
        P_micro=0.096, P_non_micro=0.082, P_total=0.177,
        conv_wk8=0.742, duration=119, n=784,
        drugs="INH+RPT+PZA+ETB → INH+RPT"),
    :REMoxTB => (
        source="REMoxTB (Gillespie 2014 NEJM), isoniazid arm, per-protocol",
        P_micro=NaN, P_non_micro=0.100, P_total=0.150,   # no micro split reported; P_non_micro assumed
        conv_wk8=0.785, duration=119, n=566,
        drugs="INH+RIF+PZA+MOX → INH+RIF+MOX"),
)

println("\n  Study 31 + REMoxTB reference outcomes:")
println("  " * "-"^85)
@printf("  %-10s  %-6s  %-9s  %-9s  %-9s  %-8s  %s\n",
        "Regimen", "N", "P_micro", "P_non_µ", "P_total", "Conv", "Duration")
println("  " * "-"^85)
for reg in [:HRZE, :HPMZ, :HPZ, :REMoxTB]
    c = CLINICAL[reg]
    @printf("  %-10s  %-6d  %6.1f%%    %6.1f%%    %6.1f%%    %5.1f%%   %dd\n",
            reg, c.n, c.P_micro*100, c.P_non_micro*100, c.P_total*100,
            c.conv_wk8*100, c.duration)
end

# ============================================================================
# 3. VPop v9d Predictions vs Clinical
# ============================================================================
println("\n\n" * "=" ^ 70)
println("MODULE 1: VPop v9d — Unfavorable Outcome Predictions")
println("=" ^ 70)

if vpop_summary !== nothing
    println("\n  Model predictions vs clinical data:")
    println("  " * "-"^90)
    @printf("  %-10s  %-10s  %-10s  %-10s  %-10s  %-10s  %-10s\n",
            "Regimen", "P_micro", "Target", "P_total", "Target", "Conv%", "Clinical")
    println("  " * "-"^90)

    for row in eachrow(vpop_summary)
        reg = Symbol(row.regimen)
        c = CLINICAL[reg]
        @printf("  %-10s  %6.1f%%    %6.1f%%    %6.1f%%    %6.1f%%    %5.1f%%    %5.1f%%\n",
                row.regimen, row.p_micro, c.P_micro*100,
                row.p_total, c.P_total*100,
                row.conv_pct, c.conv_wk8*100)
    end

    dorm = CSV.read(joinpath(RESULTS, "dormant_clearance_params.csv"), DataFrame)
    dv(n) = only(dorm.value[dorm.parameter .== n])
    println("\n  Dormant clearance model parameters (v9d, script 07c):")
    @printf("    k_immune_dorm = %.5f /day (immune clearance of NRP-2 sanctuaries)\n", dv("k_immune_dorm"))
    @printf("    f_drug_dorm   = %.5f      (drug contribution scaling)\n", dv("f_drug_dorm"))
    @printf("    F_DORMANT_BASE = %.1e      (NRP-2 fraction, assumed)\n", dv("F_DORMANT_BASE"))
    println("    Calibrated from HPMZ/HRZE and HPZ/HPMZ micro ratios (Chang 2024)")
    println("    REMoxTB = free prediction (not used in calibration)")
else
    println("  [VPop v9d results not available]")
end

# ============================================================================
# 4. Resistance Profile
# ============================================================================
println("\n\n" * "=" ^ 70)
println("MODULE 2: Resistance Risk — MPC/MSW Analysis")
println("=" ^ 70)

if msw_results !== nothing
    println("\n  Mutant Selection Window analysis (fraction of dosing interval):")
    println("  " * "-"^70)
    @printf("  %-20s  %-10s  %-10s  %-10s\n", "Drug", "f_MSW", "f>MPC", "f<MIC")
    println("  " * "-"^70)

    for row in eachrow(msw_results)
        @printf("  %-20s  %6.1f%%    %6.1f%%    %6.1f%%\n",
                row.drug, row.f_MSW_pct, row.f_above_MPC_pct, row.f_below_MIC_pct)
    end

    println("\n  Key substitution effects:")
    g(reg, drug, col) = first(msw_results[(msw_results.regimen .== reg) .& startswith.(msw_results.drug, drug), col])
    @printf("    RIF→RPT: f_MSW %.1f%%→%.1f%%, f>MPC %.1f%%→%.1f%%\n",
            g("HRZE", "rifampicin", :f_MSW_pct), g("HPMZ", "rifapentine", :f_MSW_pct),
            g("HRZE", "rifampicin", :f_above_MPC_pct), g("HPMZ", "rifapentine", :f_above_MPC_pct))
    @printf("    ETB→MOX: f>MPC %.1f%%→%.1f%%\n",
            g("HRZE", "ethambutol", :f_above_MPC_pct), g("HPMZ", "moxifloxacin", :f_above_MPC_pct))
else
    println("  [MSW results not available]")
end

# ============================================================================
# 5. Synergy Profile
# ============================================================================
println("\n\n" * "=" ^ 70)
println("MODULE 3: Drug Combination Synergy")
println("=" ^ 70)

if synergy_results !== nothing
    println("\n  Bliss Independence synergy index (SI > 0 = synergistic):")
    println("  " * "-"^70)
    @printf("  %-12s  %-16s  %10s  %10s  %+10s  %s\n",
            "Regimen", "Subpopulation", "E_obs", "E_bliss", "SI", "Interpretation")
    println("  " * "-"^70)

    for row in eachrow(synergy_results)
        @printf("  %-12s  %-16s  %10.4f  %10.4f  %+10.3f  %s\n",
                row.regimen, row.subpopulation,
                row.E_observed, row.E_bliss, row.synergy_index,
                row.bliss_interpretation)
    end

    if hasproperty(synergy_results, :CI)
        println("\n  Chou-Talalay Combination Index (CI < 1 = synergy):")
        println("  " * "-"^70)
        for row in eachrow(synergy_results)
            ci_val = ismissing(row.CI) ? NaN : row.CI
            ci_interp = ismissing(row.ct_interpretation) ? "N/A" : row.ct_interpretation
            @printf("  %-12s  %-16s  CI=%8.3f  (%s)\n",
                    row.regimen, row.subpopulation, ci_val, ci_interp)
        end
    end
else
    println("  [Synergy results not available — run script 04]")
end

# Enhanced synergy — PK-PD indices and portfolio
contrib_results = nothing
portfolio_results = nothing
disp_results = nothing
try
    global contrib_results = CSV.read(joinpath(RESULTS, "synergy_drug_contributions.csv"), DataFrame)
    global portfolio_results = CSV.read(joinpath(RESULTS, "synergy_portfolio.csv"), DataFrame)
    global disp_results = CSV.read(joinpath(RESULTS, "synergy_dispensability.csv"), DataFrame)
    println("\n  Enhanced synergy data loaded (contributions, portfolio, dispensability)")
catch e
    println("  [Enhanced synergy results not found — run script 04 (v2)]")
end

if contrib_results !== nothing
    println("\n  Drug contribution to kill rate (% of total, key compartments):")
    println("  " * "-"^70)
    @printf("  %-10s  %-16s  %-10s  %8s  %8s\n",
            "Regimen", "Compartment", "Drug", "% Kill", "PAI")
    println("  " * "-"^70)
    for row in eachrow(contrib_results)
        row.pct_contribution >= 10.0 || continue
        @printf("  %-10s  %-16s  %-10s  %7.1f%%  %8.1f\n",
                row.regimen, row.subpopulation, row.drug,
                row.pct_contribution, row.PAI)
    end
end

if portfolio_results !== nothing
    println("\n  Portfolio coverage comparison:")
    println("  " * "-"^50)
    for row in eachrow(portfolio_results)
        @printf("  %-10s  %-30s  %.3f\n", row.regimen, row.metric, row.value)
    end
end

# ============================================================================
# 6. Novel Mechanistic Hypotheses (scripts 10-12)
# ============================================================================
println("\n\n" * "=" ^ 70)
println("MODULE 4: Novel Mechanistic Hypotheses")
println("=" ^ 70)

# 6a. Granuloma Spatial PK
gran_coverage = nothing
gran_steril = nothing
try
    global gran_coverage = CSV.read(joinpath(RESULTS, "granuloma_coverage.csv"), DataFrame)
    global gran_steril = CSV.read(joinpath(RESULTS, "granuloma_sterilization.csv"), DataFrame)
    println("\n  [A] Granuloma Spatial PK (Dartois/Prideaux MALDI-MSI data):")
    println("  " * "-"^70)
    for row in eachrow(gran_coverage)
        @printf("    %-18s  %-6s  drugs>MIC=%d/4  drugs>MPC=%d/4\n",
                row.compartment, row.regimen, row.n_drugs_above_MIC, row.n_drugs_above_MPC)
    end
    hpmz_idx = sum(gran_steril[gran_steril.regimen .== "HPMZ", :weighted_sterilization_days])
    hrze_idx = sum(gran_steril[gran_steril.regimen .== "HRZE", :weighted_sterilization_days])
    @printf("\n    Composite spatial sterilization: HPMZ %.1f vs HRZE %.1f days (%.1f× faster)\n",
            hpmz_idx, hrze_idx, hrze_idx / hpmz_idx)
catch e
    println("  [Granuloma results not available — run script 10]")
end

# 6b. Metabolic State-Switching
meta_escape = nothing
meta_index = nothing
try
    global meta_escape = CSV.read(joinpath(RESULTS, "metabolic_escape_probability.csv"), DataFrame)
    global meta_index = CSV.read(joinpath(RESULTS, "metabolic_state_index.csv"), DataFrame)
    println("\n  [B] Metabolic State-Switching (Wayne NRP model):")
    println("  " * "-"^70)
    for row in eachrow(meta_escape)
        @printf("    %-20s  P_escape/cycle=%.2e  P_escape/month=%.4f\n",
                row.regimen, row.P_escape_per_cycle, row.P_escape_per_month)
    end
    println("\n    HPMZ/HRZE escape ratio: $(meta_escape.ratio[end])")
catch e
    println("  [Metabolic state results not available — run script 11]")
end

# 6c. Post-Antibiotic Effect
pae_eff = nothing
try
    global pae_eff = CSV.read(joinpath(RESULTS, "pae_efficiency.csv"), DataFrame)
    println("\n  [C] Post-Antibiotic Effect Optimization:")
    println("  " * "-"^70)
    for row in eachrow(pae_eff)
        @printf("    %-6s  daily_eff_hours=%.1f  cumulative=%d  PDI=%.1f  opt_ratio=%.3f\n",
                row.regimen, row.total_daily_eff_hours, row.cumulative_hours,
                row.PDI, row.optimization_ratio)
    end
catch e
    println("  [PAE results not available — run script 12]")
end

# ============================================================================
# 7. Sensitivity Analysis Summary
# ============================================================================
println("\n\n" * "=" ^ 70)
println("MODULE 5: Sensitivity Analysis")
println("=" ^ 70)

if sobol_results !== nothing
    println("\n  Sobol first-order indices (fraction of P_micro variance):")
    println("  " * "-"^70)
    @printf("  %-20s  %-10s  %-10s  %-10s\n",
            "Parameter", "HRZE", "HPMZ", "HPZ")
    println("  " * "-"^70)

    sorted = sort(sobol_results, :S1_HRZE, rev=true)
    for row in eachrow(sorted)
        @printf("  %-20s  %8.3f    %8.3f    %8.3f\n",
                row.parameter, row.S1_HRZE, row.S1_HPMZ, row.S1_HPZ)
    end

    println("\n  Hill coefficient robustness:")
    gam = sobol_results[startswith.(sobol_results.parameter, "γ"), :]
    max_s1 = maximum(maximum(gam[!, c]) for c in names(gam) if startswith(c, "S1_") && !occursin("_lo_", c) && !occursin("_hi_", c))
    max_st = maximum(maximum(gam[!, c]) for c in names(gam) if startswith(c, "ST_") && !occursin("_lo_", c) && !occursin("_hi_", c))
    @printf("    Persister gammas: max first-order S1 = %.4f, max total-effect ST = %.4f of P_micro variance\n", max_s1, max_st)
    println("    (one-at-a-time ranges over literature gamma values: see hill_sensitivity_persister_oat.csv)")
else
    println("  [Sensitivity results not available — run script 09]")
end

# ============================================================================
# 8. Immune-Finishing Hypothesis Summary
# ============================================================================
println("\n\n" * "=" ^ 70)
println("KEY MECHANISM: Immune-Finishing Hypothesis")
println("=" ^ 70)

println("""
  HPMZ achieves treatment shortening NOT by superior caseum sterilization:
    RPT caseum Kp×fu = 0.25 × 0.023 = 0.006 (poor penetration)
    RIF caseum Kp×fu = 1.11 × 0.20  = 0.222 (39× better than RPT)

  Instead, HPMZ succeeds via FASTER INTRACELLULAR CLEARANCE:
    MOX macrophage Kp×fu = 15.0 × 0.50 = 7.5  (Kisich 2007; Vallet 2011)
    ETB macrophage Kp×fu = 14.5 × 0.80 = 11.6 (Zimmerman 2017 Table 1)
    Both drugs accumulate in macrophages; the intracellular difference comes from
    rifapentine and moxifloxacin together (moxifloxacin anchored to Gumbo 2023
    hollow-fibre data, HRZM/HRZE 1.19), not from accumulation.

  This frees immune capacity to contain residual B_nr in caseum.
  Dynamic cure threshold: month 4 (HPMZ) vs month 6 (HRZE).

  The 4-month regimen's higher relapse rate (5.7% vs 3.1% microbiological)
  comes from NRP-2 sanctuary site persisters (assumed; context: Dartois & Barry 2013):
    63 fewer days of clearance × slightly better drug potency
    = net ~1.84× higher dormant survival for HPMZ vs HRZE
""")

# ============================================================================
# 9. Comprehensive Comparison Table
# ============================================================================
println("=" ^ 70)
println("COMPREHENSIVE COMPARISON: HPMZ vs HRZE")
println("=" ^ 70)

vs = Dict(Symbol(r.regimen) => r for r in eachrow(vpop_summary))
expo = CSV.read(joinpath(RESULTS, "regimen_persister_exposure.csv"), DataFrame)
kpt(reg) = only(expo.mean_persister_kill_per_day[expo.regimen .== String(reg)])
Ityp(reg) = only(expo.persister_exposure_typical[expo.regimen .== String(reg)])
dorm8 = CSV.read(joinpath(RESULTS, "dormant_clearance_params.csv"), DataFrame)
kimm8 = only(dorm8.value[dorm8.parameter .== "k_immune_dorm"]); fd8 = only(dorm8.value[dorm8.parameter .== "f_drug_dorm"])
clexp(reg) = kimm8 * (reg == :HRZE ? 182.0 : 119.0) + fd8 * Ityp(reg)
msw(reg, drug) = msw_results[(msw_results.regimen .== reg) .& (msw_results.drug .== drug), :]

@printf("  %-24s  %-22s  %-22s\n", "", "HPMZ (4-month)", "HRZE (6-month)")
@printf("  %-24s  %5.1f%% (clin %4.1f%%)     %5.1f%% (clin %4.1f%%)\n", "Wk8 conversion",
        vs[:HPMZ].conv_pct, 100*CLINICAL[:HPMZ].conv_wk8, vs[:HRZE].conv_pct, 100*CLINICAL[:HRZE].conv_wk8)
@printf("  %-24s  %5.1f%% (clin %4.1f%%)     %5.1f%% (clin %4.1f%%)\n", "P_micro",
        vs[:HPMZ].p_micro, 100*CLINICAL[:HPMZ].P_micro, vs[:HRZE].p_micro, 100*CLINICAL[:HRZE].P_micro)
@printf("  %-24s  %5.1f%% (clin %4.1f%%)     %5.1f%% (clin %4.1f%%)\n", "P_total",
        vs[:HPMZ].p_total, 100*CLINICAL[:HPMZ].P_total, vs[:HRZE].p_total, 100*CLINICAL[:HRZE].P_total)
@printf("  %-24s  %.3f/day                %.3f/day\n", "Mean persister kill", kpt(:HPMZ), kpt(:HRZE))
@printf("  %-24s  %.2f                    %.2f\n", "Dormant clearance exp.", clexp(:HPMZ), clexp(:HRZE))
if msw_results !== nothing
    r_rpt = msw("HPMZ", "rifapentine"); r_rif = msw("HRZE", "rifampicin")
    if nrow(r_rpt) == 1 && nrow(r_rif) == 1
        @printf("  %-24s  %5.1f%% (RPT)             %5.1f%% (RIF)\n", "Rifamycin f_MSW", r_rpt.f_MSW_pct[1], r_rif.f_MSW_pct[1])
        @printf("  %-24s  %5.1f%% (RPT)             %5.1f%% (RIF)\n", "Rifamycin f>MPC", r_rpt.f_above_MPC_pct[1], r_rif.f_above_MPC_pct[1])
    end
end
println()

# ============================================================================
# 9b. HRZE Pharmacological Advantages
# ============================================================================
println("\n" * "=" ^ 70)
println("HRZE-SPECIFIC PHARMACOLOGICAL ADVANTAGES")
println("=" ^ 70)

println("""
  While HPMZ shows advantages in intracellular/persister clearance and
  treatment shortening, HRZE has distinct pharmacological strengths:

  1. SUPERIOR CASEUM/EXTRACELLULAR STERILIZATION:
     RIF free-drug caseum penetration (Kp×fu = 1.11 × 0.20 = 0.222) is
     39× higher than RPT (0.25 × 0.023 = 0.006). In cavitary TB with
     large necrotic burden, RIF delivers vastly more active drug where
     most extracellular bacilli reside (Rifat 2018, Prideaux 2015).

  2. ETHAMBUTOL TISSUE ACCUMULATION:
     ETB achieves lesion:plasma ratios of 8-10 at steady state (Zimmerman
     2017 AAC) — the highest of any first-line TB drug. While bacteriostatic
     (arabinosyl transferase inhibition), ETB ensures cell-wall suppression
     throughout the granuloma including fibrotic and caseous compartments.

  3. DUAL CELL-WALL PATHWAY COVERAGE:
     INH (mycolic acid synthesis, InhA/KatG) + ETB (arabinosyl transferase,
     embB) target distinct cell-wall biosynthesis enzymes. This provides
     mutual resistance suppression: ETB-susceptible bacteria cannot
     accumulate InhA mutations freely, and vice versa.

  4. PROVEN 6-MONTH EFFICACY:
     HRZE is the WHO-recommended standard with decades of clinical
     validation. The 6-month regimen achieves the lowest microbiological
     relapse rate (3.1% vs HPMZ 5.7%), despite higher total unfavorable
     outcomes due to treatment length and adherence challenges.

  5. LONGER DORMANT CLEARANCE WINDOW:
     182-day treatment provides 63 additional days of drug-immune cooperative
     clearance of NRP-2 sanctuary persisters (see dormant clearance exponents above).
""")

# ============================================================================
# 10. Negative Control Validation
# ============================================================================
println("=" ^ 70)
println("NEGATIVE CONTROL VALIDATION")
println("=" ^ 70)

for reg in [:HPZ, :REMoxTB]
    r = vs[reg]; c = CLINICAL[reg]
    println("  $(reg) ($(c.drugs)):")
    if isnan(c.P_micro)
        @printf("    Predicted P_micro = %.1f%%  (no clinical micro target)\n", r.p_micro)
    else
        @printf("    Predicted P_micro = %.1f%%  (clinical %.1f%%)  Δ %+.1fpp\n", r.p_micro, 100*c.P_micro, r.p_micro - 100*c.P_micro)
    end
    @printf("    Predicted P_total = %.1f%%  (clinical %.1f%%)  Δ %+.1fpp\n", r.p_total, 100*c.P_total, r.p_total - 100*c.P_total)
    @printf("    Week-8 conversion = %.1f%%  (clinical %.1f%%)\n", r.conv_pct, 100*c.conv_wk8)
end
println()

# ============================================================================
# 11. Save comprehensive results
# ============================================================================
comparison_df = DataFrame(
    metric = String[],
    HPMZ_predicted = String[],
    HPMZ_clinical = String[],
    HRZE_predicted = String[],
    HRZE_clinical = String[],
    delta = String[],
)

f1(v) = @sprintf("%.1f", v); f3(v) = @sprintf("%.3f", v)
metrics = [
    ("Wk8 conversion (%)", f1(vs[:HPMZ].conv_pct), f1(100*CLINICAL[:HPMZ].conv_wk8), f1(vs[:HRZE].conv_pct), f1(100*CLINICAL[:HRZE].conv_wk8), "model"),
    ("P_micro (%)", f1(vs[:HPMZ].p_micro), f1(100*CLINICAL[:HPMZ].P_micro), f1(vs[:HRZE].p_micro), f1(100*CLINICAL[:HRZE].P_micro), "model"),
    ("P_non_micro (%)", f1(100*CLINICAL[:HPMZ].P_non_micro), f1(100*CLINICAL[:HPMZ].P_non_micro), f1(100*CLINICAL[:HRZE].P_non_micro), f1(100*CLINICAL[:HRZE].P_non_micro), "input (Chang 2024)"),
    ("P_total (%)", f1(vs[:HPMZ].p_total), f1(100*CLINICAL[:HPMZ].P_total), f1(vs[:HRZE].p_total), f1(100*CLINICAL[:HRZE].P_total), "model"),
    ("Treatment days", "119", "119", "182", "182", "HPMZ -63 days"),
    ("Mean persister kill (/day)", f3(kpt(:HPMZ)), "N/A", f3(kpt(:HRZE)), "N/A", "phase-averaged, macrophage site"),
    ("Dormant clearance exp", @sprintf("%.2f", clexp(:HPMZ)), "N/A", @sprintf("%.2f", clexp(:HRZE)), "N/A", "typical patient"),
]
if msw_results !== nothing
    r_rpt = msw("HPMZ", "rifapentine"); r_rif = msw("HRZE", "rifampicin")
    if nrow(r_rpt) == 1 && nrow(r_rif) == 1
        push!(metrics, ("Rifamycin f_MSW (%)", f1(r_rpt.f_MSW_pct[1]), "N/A", f1(r_rif.f_MSW_pct[1]), "N/A", "RPT vs RIF"))
        push!(metrics, ("Rifamycin f>MPC (%)", f1(r_rpt.f_above_MPC_pct[1]), "N/A", f1(r_rif.f_above_MPC_pct[1]), "N/A", "RPT vs RIF"))
    end
end

for (m, hp, hc, zp, zc, d) in metrics
    push!(comparison_df, (m, hp, hc, zp, zc, d))
end

CSV.write(joinpath(RESULTS, "full_comparison.csv"), comparison_df)
println("Saved: results/simulations/full_comparison.csv")

println("\n" * "=" ^ 70)
println("Script 08 complete.")
println("=" ^ 70)
