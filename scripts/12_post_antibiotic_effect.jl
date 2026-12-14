"""
Script 12: Post-Antibiotic Effect (PAE) and Pharmacodynamic Optimization

Hypothesis: HPMZ's pharmacodynamic profile (RPT long t½ + MOX extended PAE)
delivers more total "effective bactericidal hours" per treatment course than HRZE,
compensating for 63 fewer treatment days. Daily values refer to the intensive
phase (all four drugs); cumulative hours follow the trial schedules, so PZA (and ETB)
count only for the 56-day intensive phase.

PAE = continued growth suppression after drug C falls below MIC.
SME = sub-MIC effect: partial suppression at sub-MIC concentrations.

Literature:
  - Gumbo et al. AAC 2007: INH/RIF PAE in hollow-fiber system
  - Jindani et al. 2003: MOX fluoroquinolone PAE
  - Craig 1998: General PAE/SME framework
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using CSV, DataFrames, Printf, Statistics
include(joinpath(@__DIR__, "..", "src", "steady_state_pk.jl"))
using .SteadyStatePK
include(joinpath(@__DIR__, "..", "src", "mic_mpc.jl"))
using .MicMpc

println("=" ^ 70)
println("Script 12: Post-Antibiotic Effect & Pharmacodynamic Optimization")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")
const RESULTS_DIR = joinpath(ROOT, "results", "simulations")
mkpath(RESULTS_DIR)

# ============================================================================
# 1. Drug Parameters
# ============================================================================
struct DrugPK
    name::String
    regimen::Symbol
    Cmax::Float64       # µg/mL
    t_half::Float64     # hours
    tau::Float64        # dosing interval (h)
    MIC::Float64        # µg/mL
    MPC::Float64        # µg/mL
    PAE::Float64        # hours (post-antibiotic effect)
    SME::Float64        # hours (sub-MIC effect)
end

const DRUGS = [
    DrugPK("isoniazid",    :HPMZ, 5.79,  1.5, 24.0, mic_of(:isoniazid), mpc_of(:isoniazid),  2.0, 1.5),
    # RPT PAE=8.0h: extrapolated from rifamycin class (RIF PAE=3.0h measured, Gumbo 2007)
    DrugPK("rifapentine",  :HPMZ, 21.32, 13.5, 24.0, mic_of(:rifapentine), mpc_of(:rifapentine), 8.0, 3.0),
    DrugPK("pyrazinamide", :HPMZ, 32.23, 9.0, 24.0, mic_of(:pyrazinamide), mpc_of(:pyrazinamide), 1.0, 0.5),
    DrugPK("moxifloxacin", :HPMZ, 2.71,  12.0, 24.0, mic_of(:moxifloxacin), mpc_of(:moxifloxacin),  4.0, 2.0),
    DrugPK("isoniazid",    :HRZE, 5.79,  1.5, 24.0, mic_of(:isoniazid), mpc_of(:isoniazid),  2.0, 1.5),
    DrugPK("rifampicin",   :HRZE, 14.22, 2.5, 24.0, mic_of(:rifampicin), mpc_of(:rifampicin),  3.0, 1.0),
    DrugPK("pyrazinamide", :HRZE, 32.23, 9.0, 24.0, mic_of(:pyrazinamide), mpc_of(:pyrazinamide), 1.0, 0.5),
    DrugPK("ethambutol",   :HRZE, 4.06,  3.5, 24.0, mic_of(:ethambutol), mpc_of(:ethambutol),  0.5, 0.5),
]

include(joinpath(@__DIR__, "..", "src", "regimens.jl"))
import .Regimens
const TREATMENT_DAYS = Dict(r => round(Int, Regimens.regimen_duration(r)) for r in (:HPMZ, :HRZE))
# Days each drug is actually given under the trial schedule (PZA/ETB stop after the 8-week intensive phase)
drug_days(reg::Symbol, drug::String) =
    sum(round(Int, dur) for (dur, drugs) in Regimens.REGIMEN_PHASES[reg] if Symbol(drug) in drugs; init = 0)

# Kill-rate parameters per subpopulation
struct KillParams
    drug::String
    subpop::String
    kmax::Float64
    EC50::Float64
    gamma::Float64
end

# Read from data/parameters/kill_rate_params.csv so this analysis uses the model's kill rates
const KILL_PARAMS = let df = CSV.read(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"), DataFrame)
    [KillParams(String(r.drug), String(r.subpopulation), Float64(r.kmax_per_day),
                Float64(r.EC50_ug_mL), Float64(r.hill_gamma)) for r in eachrow(df)]
end

# ============================================================================
# 2. PK Functions
# ============================================================================
# Total plasma concentration from the model's steady-state PK (script 01; last of 14
# daily doses). The Cmax / t_half fields of DrugPK are not used for concentrations.
concentration(t::Float64, d::DrugPK) = ss_conc(d.name, t)

function time_above_threshold(d::DrugPK, threshold::Float64; dt::Float64=0.05)
    t_above = 0.0
    t = 0.0
    while t <= d.tau
        c = concentration(t, d)
        if c >= threshold
            t_above += dt
        end
        t += dt
    end
    return min(t_above, d.tau)
end

function emax_kill(C::Float64, kp::KillParams)
    C <= 0.0 && return 0.0
    num = kp.kmax * C^kp.gamma
    den = kp.EC50^kp.gamma + C^kp.gamma
    return num / den
end

# ============================================================================
# 3. Section 1: Effective Bactericidal Time per Dosing Interval
# ============================================================================
println("\n" * "=" ^ 70)
println("SECTION 1: Effective Bactericidal Time per Dosing Interval")
println("=" ^ 70)

profiles_df = DataFrame(
    regimen=String[], drug=String[],
    T_above_MIC_h=Float64[], T_above_MPC_h=Float64[],
    PAE_h=Float64[], SME_h=Float64[],
    T_effective_h=Float64[], pct_of_interval=Float64[]
)

println("\n  Drug              Regimen  T>MIC    T>MPC    PAE     SME     T_eff    %τ")
println("  " * "-"^78)

for d in DRUGS
    t_mic = time_above_threshold(d, d.MIC)
    t_mpc = time_above_threshold(d, d.MPC)
    t_eff = min(d.tau, t_mic + d.PAE + d.SME)
    pct = t_eff / d.tau * 100.0

    push!(profiles_df, (
        regimen=String(d.regimen), drug=d.name,
        T_above_MIC_h=round(t_mic, digits=1),
        T_above_MPC_h=round(t_mpc, digits=1),
        PAE_h=d.PAE, SME_h=d.SME,
        T_effective_h=round(t_eff, digits=1),
        pct_of_interval=round(pct, digits=1)
    ))

    @printf("  %-18s %-6s   %5.1fh   %5.1fh   %4.1fh   %4.1fh   %5.1fh   %5.1f%%\n",
            d.name, d.regimen, t_mic, t_mpc, d.PAE, d.SME, t_eff, pct)
end

CSV.write(joinpath(RESULTS_DIR, "pae_drug_profiles.csv"), profiles_df)
println("\n  Saved: pae_drug_profiles.csv")

# ============================================================================
# 4. Section 2: Cumulative Effective Bactericidal Hours over Treatment
# ============================================================================
println("\n" * "=" ^ 70)
println("SECTION 2: Cumulative Effective Bactericidal Hours")
println("=" ^ 70)

cumul_df = DataFrame(
    regimen=String[], drug=String[],
    daily_eff_hours=Float64[], treatment_days=Int[],
    cumulative_eff_hours=Float64[]
)

for reg in [:HPMZ, :HRZE]
    tx_days = TREATMENT_DAYS[reg]
    reg_drugs = filter(d -> d.regimen == reg, DRUGS)

    println("\n  $reg ($tx_days days):")
    for d in reg_drugs
        t_mic = time_above_threshold(d, d.MIC)
        t_eff = min(d.tau, t_mic + d.PAE + d.SME)
        cumul = t_eff * drug_days(reg, d.name)

        push!(cumul_df, (
            regimen=String(reg), drug=d.name,
            daily_eff_hours=round(t_eff, digits=1),
            treatment_days=drug_days(reg, d.name),
            cumulative_eff_hours=round(cumul, digits=0)
        ))

        @printf("    %-14s  daily=%5.1fh  × %d days  = %7.0f cumulative hours\n",
                d.name, t_eff, drug_days(reg, d.name), cumul)
    end

    total_daily = sum(min(d.tau, time_above_threshold(d, d.MIC) + d.PAE + d.SME)
                      for d in reg_drugs)
    total_cumul = sum(min(d.tau, time_above_threshold(d, d.MIC) + d.PAE + d.SME) * drug_days(reg, d.name)
                      for d in reg_drugs)
    @printf("    %-14s  daily=%5.1fh (intensive)  %d days  = %7.0f total hours\n",
            "TOTAL", total_daily, tx_days, total_cumul)

    push!(cumul_df, (
        regimen=String(reg), drug="TOTAL",
        daily_eff_hours=round(total_daily, digits=1),
        treatment_days=tx_days,
        cumulative_eff_hours=round(total_cumul, digits=0)
    ))
end

CSV.write(joinpath(RESULTS_DIR, "pae_cumulative.csv"), cumul_df)
println("\n  Saved: pae_cumulative.csv")

# ============================================================================
# 5. Section 3: PAE-Adjusted Kill Rate
# ============================================================================
println("\n" * "=" ^ 70)
println("SECTION 3: PAE-Adjusted Kill Rate by Subpopulation")
println("=" ^ 70)

adj_kill_df = DataFrame(
    regimen=String[], subpopulation=String[], drug=String[],
    k_kill_standard=Float64[], T_eff_fraction=Float64[],
    k_kill_adjusted=Float64[]
)

for reg in [:HPMZ, :HRZE]
    reg_drugs = filter(d -> d.regimen == reg, DRUGS)

    println("\n  $reg:")
    @printf("  %-14s %-15s  k_std    T_eff/τ  k_adj\n", "Drug", "Subpopulation")
    println("  " * "-"^60)

    for d in reg_drugs
        t_mic = time_above_threshold(d, d.MIC)
        t_eff = min(d.tau, t_mic + d.PAE + d.SME)
        t_eff_frac = t_eff / d.tau

        for kp in filter(k -> k.drug == d.name, KILL_PARAMS)
            k_adj = kp.kmax * t_eff_frac

            push!(adj_kill_df, (
                regimen=String(reg), subpopulation=kp.subpop, drug=d.name,
                k_kill_standard=kp.kmax,
                T_eff_fraction=round(t_eff_frac, digits=3),
                k_kill_adjusted=round(k_adj, digits=4)
            ))

            @printf("  %-14s %-15s  %6.3f   %5.3f    %6.4f\n",
                    d.name, kp.subpop, kp.kmax, t_eff_frac, k_adj)
        end
    end
end

CSV.write(joinpath(RESULTS_DIR, "pae_adjusted_kill.csv"), adj_kill_df)
println("\n  Saved: pae_adjusted_kill.csv")

# ============================================================================
# 6. Section 4: Pharmacodynamic Efficiency Index
# ============================================================================
println("\n" * "=" ^ 70)
println("SECTION 4: Pharmacodynamic Efficiency Index (PDI)")
println("=" ^ 70)

eff_df = DataFrame(
    regimen=String[],
    total_daily_eff_hours=Float64[],
    treatment_days=Int[],
    cumulative_hours=Float64[],
    PDI=Float64[],
    optimization_ratio=Float64[]
)

pdi_values = Dict{Symbol, Float64}()
cumul_values = Dict{Symbol, Float64}()

for reg in [:HPMZ, :HRZE]
    tx_days = TREATMENT_DAYS[reg]
    reg_drugs = filter(d -> d.regimen == reg, DRUGS)

    total_daily = sum(min(d.tau, time_above_threshold(d, d.MIC) + d.PAE + d.SME)
                      for d in reg_drugs)
    total_cumul = sum(min(d.tau, time_above_threshold(d, d.MIC) + d.PAE + d.SME) * drug_days(reg, d.name)
                      for d in reg_drugs)
    pdi = total_daily  # hours of bactericidal work per day of the intensive phase

    pdi_values[reg] = pdi
    cumul_values[reg] = total_cumul
end

hpmz_ratio = pdi_values[:HPMZ] / pdi_values[:HRZE]
hrze_ratio = 1.0

for reg in [:HPMZ, :HRZE]
    tx_days = TREATMENT_DAYS[reg]
    opt_ratio = reg == :HPMZ ? hpmz_ratio : hrze_ratio

    push!(eff_df, (
        regimen=String(reg),
        total_daily_eff_hours=round(pdi_values[reg], digits=1),
        treatment_days=tx_days,
        cumulative_hours=round(cumul_values[reg], digits=0),
        PDI=round(pdi_values[reg], digits=1),
        optimization_ratio=round(opt_ratio, digits=3)
    ))
end

CSV.write(joinpath(RESULTS_DIR, "pae_efficiency.csv"), eff_df)

println("\n  Pharmacodynamic Efficiency Comparison:")
println("  " * "-"^65)
@printf("  %-8s  Daily eff hours  Tx days  Cumul hours  PDI    Ratio\n", "Regimen")
println("  " * "-"^65)
for row in eachrow(eff_df)
    @printf("  %-8s  %13.1f    %5d    %9.0f    %5.1f   %5.3f\n",
            row.regimen, row.total_daily_eff_hours, row.treatment_days,
            row.cumulative_hours, row.PDI, row.optimization_ratio)
end

pdi_advantage = (pdi_values[:HPMZ] / pdi_values[:HRZE] - 1.0) * 100
cumul_ratio = cumul_values[:HPMZ] / cumul_values[:HRZE]
println("\n  → HPMZ PDI advantage: +$(round(pdi_advantage, digits=1))% more bactericidal work per day")
println("  → HPMZ cumulative ratio: $(round(cumul_ratio, digits=2))× of HRZE total hours")
println("  → Despite $(TREATMENT_DAYS[:HRZE] - TREATMENT_DAYS[:HPMZ]) fewer treatment days")

println("\n  Saved: pae_efficiency.csv")

# ============================================================================
# 7. Section 5: Time-Concentration-Effect Curves
# ============================================================================
println("\n" * "=" ^ 70)
println("SECTION 5: Time-Concentration-Effect Curves (24h dosing interval)")
println("=" ^ 70)

curves_df = DataFrame(
    regimen=String[], drug=String[], time_h=Float64[],
    concentration=Float64[], kill_rate=Float64[],
    in_PAE_zone=Bool[], in_SME_zone=Bool[], zone=String[]
)

for d in DRUGS
    kp_repl = filter(k -> k.drug == d.name && k.subpop == "replicating", KILL_PARAMS)
    isempty(kp_repl) && continue
    kp = kp_repl[1]

    t_mic = time_above_threshold(d, d.MIC)
    pae_start = t_mic
    pae_end = min(d.tau, t_mic + d.PAE)
    sme_end = min(d.tau, pae_end + d.SME)

    dt = 0.1
    t = 0.0
    while t <= d.tau
        c = concentration(t, d)
        k = emax_kill(c, kp)

        in_pae = (c < d.MIC) && (t >= pae_start) && (t < pae_end)
        in_sme = (c < d.MIC) && (t >= pae_end) && (t < sme_end)

        if in_pae
            k = kp.kmax * 0.3  # 30% of kmax during PAE
        elseif in_sme
            k = kp.kmax * 0.1  # 10% of kmax during SME
        end

        zone_label = if c >= d.MPC
            "above_MPC"
        elseif c >= d.MIC
            "above_MIC"
        elseif in_pae
            "PAE"
        elseif in_sme
            "SME"
        else
            "no_effect"
        end

        push!(curves_df, (
            regimen=String(d.regimen), drug=d.name,
            time_h=round(t, digits=1),
            concentration=round(c, digits=4),
            kill_rate=round(k, digits=4),
            in_PAE_zone=in_pae, in_SME_zone=in_sme,
            zone=zone_label
        ))

        t += dt
    end
end

CSV.write(joinpath(RESULTS_DIR, "pae_time_curves.csv"), curves_df)
println("  Generated time-concentration-effect curves for $(length(DRUGS)) drugs")
println("  Saved: pae_time_curves.csv")

# ============================================================================
# 8. Section 6: Comparative Summary
# ============================================================================
println("\n" * "=" ^ 70)
println("COMPARATIVE SUMMARY: POST-ANTIBIOTIC EFFECT ANALYSIS")
println("=" ^ 70)

println("\n  Key findings:")
println("  " * "-"^65)

hpmz_drugs = filter(d -> d.regimen == :HPMZ, DRUGS)
hrze_drugs = filter(d -> d.regimen == :HRZE, DRUGS)

hpmz_total_pae = sum(d.PAE for d in hpmz_drugs)
hrze_total_pae = sum(d.PAE for d in hrze_drugs)

println("\n  1. PAE advantage:")
@printf("     HPMZ total PAE: %.1f h/interval (RPT %.1f + MOX %.1f + INH %.1f + PZA %.1f)\n",
        hpmz_total_pae, 8.0, 4.0, 2.0, 1.0)
@printf("     HRZE total PAE: %.1f h/interval (RIF %.1f + INH %.1f + PZA %.1f + ETB %.1f)\n",
        hrze_total_pae, 3.0, 2.0, 1.0, 0.5)
@printf("     → HPMZ +%.1f hours additional growth suppression per dosing interval\n",
        hpmz_total_pae - hrze_total_pae)

println("\n  2. RPT vs RIF — pharmacodynamic driver:")
rpt = filter(d -> d.name == "rifapentine", DRUGS)[1]
rif = filter(d -> d.name == "rifampicin", DRUGS)[1]
t_mic_rpt = time_above_threshold(rpt, rpt.MIC)
t_mic_rif = time_above_threshold(rif, rif.MIC)
t_eff_rpt = min(rpt.tau, t_mic_rpt + rpt.PAE + rpt.SME)
t_eff_rif = min(rif.tau, t_mic_rif + rif.PAE + rif.SME)
@printf("     RPT: T>MIC=%.1fh + PAE=%.1fh + SME=%.1fh = T_eff=%.1fh (%.0f%% of τ)\n",
        t_mic_rpt, rpt.PAE, rpt.SME, t_eff_rpt, t_eff_rpt/rpt.tau*100)
@printf("     RIF: T>MIC=%.1fh + PAE=%.1fh + SME=%.1fh = T_eff=%.1fh (%.0f%% of τ)\n",
        t_mic_rif, rif.PAE, rif.SME, t_eff_rif, t_eff_rif/rif.tau*100)
@printf("     → RPT delivers %.1f× more effective bactericidal hours than RIF\n",
        t_eff_rpt / t_eff_rif)

println("\n  3. Treatment shortening pharmacodynamic justification:")
@printf("     HPMZ: %.0f cumul hours over %d days; intensive-phase PDI %.1f h/day\n",
        cumul_values[:HPMZ], TREATMENT_DAYS[:HPMZ], pdi_values[:HPMZ])
@printf("     HRZE: %.0f cumul hours over %d days; intensive-phase PDI %.1f h/day\n",
        cumul_values[:HRZE], TREATMENT_DAYS[:HRZE], pdi_values[:HRZE])
@printf("     → HPMZ achieves %.0f%% of HRZE's cumulative hours in %.0f%% of the time\n",
        cumul_ratio * 100, TREATMENT_DAYS[:HPMZ] / TREATMENT_DAYS[:HRZE] * 100)

println("\n  4. MOX vs ETB — PAE differential:")
mox = filter(d -> d.name == "moxifloxacin", DRUGS)[1]
etb = filter(d -> d.name == "ethambutol", DRUGS)[1]
t_eff_mox = min(mox.tau, time_above_threshold(mox, mox.MIC) + mox.PAE + mox.SME)
t_eff_etb = min(etb.tau, time_above_threshold(etb, etb.MIC) + etb.PAE + etb.SME)
@printf("     MOX: T_eff=%.1fh (PAE=%.1fh, SME=%.1fh)\n", t_eff_mox, mox.PAE, mox.SME)
@printf("     ETB: T_eff=%.1fh (PAE=%.1fh, SME=%.1fh)\n", t_eff_etb, etb.PAE, etb.SME)
@printf("     → MOX provides %.1f× more effective time than ETB\n", t_eff_mox / t_eff_etb)

# ============================================================================
# 9. Section 7: SENSITIVITY ANALYSIS — RPT PAE Assumption
# ============================================================================
println("\n" * "=" ^ 70)
println("SECTION 7: SENSITIVITY ANALYSIS — RPT PAE Assumption")
println("=" ^ 70)

println("""
  NOTE: RPT PAE = 8.0h is EXTRAPOLATED from rifamycin class data.
  Measured value is for RIF (PAE = 3.0h; Gumbo et al. AAC 2007).
  No direct hollow-fiber or in vivo PAE measurement exists for RPT.
  The extrapolation rationale (longer t½ → longer PAE) is plausible
  but unvalidated. Testing conservative assumption RPT PAE = 3.0h below.
""")

rpt_conservative = DrugPK("rifapentine", :HPMZ, 21.32, 13.5, 24.0, mic_of(:rifapentine), mpc_of(:rifapentine), 3.0, 1.0)
hpmz_drugs_cons = [
    DrugPK("isoniazid",    :HPMZ, 5.79,  1.5, 24.0, mic_of(:isoniazid), mpc_of(:isoniazid),  2.0, 1.5),
    rpt_conservative,
    DrugPK("pyrazinamide", :HPMZ, 32.23, 9.0, 24.0, mic_of(:pyrazinamide), mpc_of(:pyrazinamide), 1.0, 0.5),
    DrugPK("moxifloxacin", :HPMZ, 2.71,  12.0, 24.0, mic_of(:moxifloxacin), mpc_of(:moxifloxacin),  4.0, 2.0),
]

println("  Comparison: baseline RPT PAE=8.0h vs conservative RPT PAE=3.0h\n")
@printf("  %-26s  %12s  %12s  %8s\n", "Parameter", "Baseline", "Conservative", "Change")
println("  " * "-" ^ 62)

t_mic_rpt_base = time_above_threshold(rpt, rpt.MIC)
t_eff_rpt_base = min(rpt.tau, t_mic_rpt_base + rpt.PAE + rpt.SME)
t_mic_rpt_cons = time_above_threshold(rpt_conservative, rpt_conservative.MIC)
t_eff_rpt_cons = min(rpt_conservative.tau, t_mic_rpt_cons + rpt_conservative.PAE + rpt_conservative.SME)

@printf("  %-26s  %10.1fh    %10.1fh    %+6.1fh\n",
        "RPT T_effective", t_eff_rpt_base, t_eff_rpt_cons, t_eff_rpt_cons - t_eff_rpt_base)

daily_base = sum(min(d.tau, time_above_threshold(d, d.MIC) + d.PAE + d.SME)
                 for d in hpmz_drugs)
daily_cons = sum(min(d.tau, time_above_threshold(d, d.MIC) + d.PAE + d.SME)
                 for d in hpmz_drugs_cons)
@printf("  %-26s  %10.1fh    %10.1fh    %+6.1fh\n",
        "HPMZ daily eff hours", daily_base, daily_cons, daily_cons - daily_base)

pdi_cons = daily_cons
hrze_pdi = pdi_values[:HRZE]
pdi_ratio_base = pdi_values[:HPMZ] / hrze_pdi
pdi_ratio_cons = pdi_cons / hrze_pdi
@printf("  %-26s  %10.3f     %10.3f     %+6.3f\n",
        "HPMZ/HRZE PDI ratio", pdi_ratio_base, pdi_ratio_cons, pdi_ratio_cons - pdi_ratio_base)

cumul_cons = daily_cons * TREATMENT_DAYS[:HPMZ]
cumul_ratio_base = cumul_values[:HPMZ] / cumul_values[:HRZE]
cumul_ratio_cons = cumul_cons / cumul_values[:HRZE]
@printf("  %-26s  %10.2f     %10.2f     %+6.2f\n",
        "HPMZ/HRZE cumul ratio", cumul_ratio_base, cumul_ratio_cons,
        cumul_ratio_cons - cumul_ratio_base)

still_higher = pdi_cons > hrze_pdi
println("\n  Conclusion:")
if still_higher
    @printf("  Even with conservative RPT PAE = 3.0h, HPMZ daily PDI (%.1fh) remains\n", pdi_cons)
    @printf("  above HRZE (%.1fh), a +%.1f%% advantage (vs +%.1f%% at baseline).\n",
            hrze_pdi, (pdi_cons/hrze_pdi - 1)*100, (pdi_values[:HPMZ]/hrze_pdi - 1)*100)
    println("  The PDI advantage is primarily driven by RPT's long T>MIC (t½=13.5h),")
    println("  not the extrapolated PAE. Result is robust to PAE assumption.")
else
    @printf("  With conservative RPT PAE = 3.0h, HPMZ daily PDI (%.1fh) falls below\n", pdi_cons)
    @printf("  HRZE (%.1fh). The RPT PAE extrapolation is a critical assumption.\n", hrze_pdi)
    println("  Experimental PAE measurement for RPT is needed to confirm this advantage.")
end

sens_pae_df = DataFrame(
    parameter=["RPT_PAE_h", "RPT_PAE_h"],
    assumption=["baseline_extrapolated_8h", "conservative_RIF_parity_3h"],
    RPT_T_eff_h=[t_eff_rpt_base, t_eff_rpt_cons],
    HPMZ_daily_eff_h=[daily_base, daily_cons],
    HPMZ_HRZE_PDI_ratio=[pdi_ratio_base, pdi_ratio_cons],
    HPMZ_HRZE_cumul_ratio=[cumul_ratio_base, cumul_ratio_cons],
)
CSV.write(joinpath(RESULTS_DIR, "pae_sensitivity_rpt.csv"), sens_pae_df)
println("\n  Saved: pae_sensitivity_rpt.csv")

println("\n" * "=" ^ 70)
println("Script 12 complete. Outputs saved to results/simulations/pae_*.csv")
println("=" ^ 70)
