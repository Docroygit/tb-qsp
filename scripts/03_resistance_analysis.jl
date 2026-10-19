"""
Script 03: Resistance Analysis — Mutant Selection Window (MSW) comparison.

Computes the fraction of each dosing interval spent within the Mutant Selection
Window (MIC < C < MPC) for every drug in HPMZ and HRZE. Drugs with long t½
(RPT 13.5h vs RIF 2.5h) spend less time below MIC but potentially more in MSW.

PK: analytical 1-compartment oral at steady state (superposition of 10 prior doses).
MIC/MPC: data/parameters/mic_mpc_values.csv (H37Rv reference strain).
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "resistance", "mpc_msw_analysis.jl"))
using .MPC_MSW

using Printf, CSV, DataFrames

println("=" ^ 70)
println("Script 03: Resistance Analysis — MPC/MSW Comparison")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Drug PK parameters (1-compartment oral)
# ============================================================================
struct PKParams
    name::String
    dose_mg::Float64
    F::Float64          # bioavailability
    ka::Float64         # absorption rate (1/h)
    Vc::Float64         # central volume (L)
    CL::Float64         # clearance (L/h)
end

ke(p::PKParams) = p.CL / p.Vc  # elimination rate

pk_drugs = Dict{Symbol, PKParams}(
    :INH_slow => PKParams("isoniazid (slow)",   300.0, 1.0,  2.5,  30.5,  10.4),
    :INH_fast => PKParams("isoniazid (fast)",   300.0, 1.0,  2.5,  30.5,  23.0),
    :RIF      => PKParams("rifampicin",         600.0, 1.0,  2.0,  30.7,   8.5),
    :RPT      => PKParams("rifapentine",       1200.0, 0.775, 2.0, 41.0,   2.1),
    :PZA      => PKParams("pyrazinamide",      1500.0, 1.0,  1.8,  40.0,   3.4),
    :MOX      => PKParams("moxifloxacin",       400.0, 1.0,  2.1, 110.0,  11.5),
    :ETB      => PKParams("ethambutol",        1100.0, 1.0,  1.0, 181.8,  36.0),
)

# ============================================================================
# 2. MIC / MPC values (H37Rv)
# ============================================================================
msw_params = Dict{Symbol, MSWParams}(
    :INH_slow => MSWParams(0.05,  0.5),
    :INH_fast => MSWParams(0.05,  0.5),
    :RIF      => MSWParams(0.06,  0.5),
    :RPT      => MSWParams(0.03,  0.25),
    :PZA      => MSWParams(16.0,  64.0),
    :MOX      => MSWParams(0.25,  1.0),
    :ETB      => MSWParams(1.0,   8.0),
)

# ============================================================================
# 3. Steady-state concentration profile (superposition of N_PRIOR doses)
# ============================================================================
const TAU = 24.0         # dosing interval (h)
const DT  = 0.1          # resolution (h)
const N_PRIOR = 10       # doses contributing to steady state

function ss_profile(pk::PKParams; tau=TAU, dt=DT, n_prior=N_PRIOR)
    k_e = ke(pk)
    k_a = pk.ka
    coeff = (pk.dose_mg * pk.F * k_a) / (pk.Vc * (k_a - k_e))

    times = collect(0.0:dt:tau)
    conc  = zeros(length(times))

    for (idx, t) in enumerate(times)
        c = 0.0
        for d in 0:(n_prior - 1)
            t_since = t + d * tau
            c += coeff * (exp(-k_e * t_since) - exp(-k_a * t_since))
        end
        conc[idx] = max(c, 0.0)
    end
    return times, conc
end

# ============================================================================
# 4. Compute f_MSW for every drug
# ============================================================================
println("\n  PK and MSW metrics per drug:")
println("  " * "-"^90)
@printf("  %-22s  %7s  %7s  %7s  %7s  %7s  %7s  %7s\n",
        "Drug", "t½ (h)", "Cmax", "Cmin", "MIC", "MPC", "f_MSW", "f>MPC")
println("  " * "-"^90)

drug_order = [:INH_slow, :INH_fast, :RIF, :RPT, :PZA, :MOX, :ETB]

results_per_drug = Dict{Symbol, NamedTuple}()

for dk in drug_order
    pk   = pk_drugs[dk]
    msw  = msw_params[dk]
    t, c = ss_profile(pk)
    thalf = log(2) / ke(pk)

    res = compute_f_msw(c, t, msw)
    cmax = maximum(c)
    cmin = minimum(c)

    results_per_drug[dk] = (drug=pk.name, thalf=thalf, cmax=cmax, cmin=cmin,
                            MIC=msw.MIC, MPC=msw.MPC,
                            f_msw=res.f_msw, f_above_mpc=res.f_above_mpc,
                            f_below_mic=res.f_below_mic)

    @printf("  %-22s  %5.1f    %7.2f  %7.3f  %6.2f  %6.2f  %5.1f%%  %5.1f%%\n",
            pk.name, thalf, cmax, cmin, msw.MIC, msw.MPC,
            res.f_msw * 100, res.f_above_mpc * 100)
end

# ============================================================================
# 5. Regimen-level comparison
# ============================================================================
println("\n\n  Regimen-level MSW comparison:")
println("  " * "="^70)

const REGIMEN_DRUGS = Dict(
    :HRZE => [:INH_slow, :RIF, :PZA, :ETB],
    :HPMZ => [:INH_slow, :RPT, :PZA, :MOX],
)

rows = DataFrame(
    regimen=String[], drug=String[],
    thalf_h=Float64[], Cmax_ug_mL=Float64[], Cmin_ug_mL=Float64[],
    MIC=Float64[], MPC=Float64[],
    f_MSW_pct=Float64[], f_above_MPC_pct=Float64[], f_below_MIC_pct=Float64[])

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=first)
    println("\n  --- $reg ---")
    @printf("  %-22s  %7s  %7s  %7s  %7s  %7s\n",
            "Drug", "f_MSW", "f>MPC", "f<MIC", "Cmax", "Cmin")
    println("  " * "-"^65)

    total_msw = 0.0
    for dk in drugs
        r = results_per_drug[dk]
        @printf("  %-22s  %5.1f%%  %5.1f%%  %5.1f%%  %7.2f  %7.3f\n",
                r.drug, r.f_msw*100, r.f_above_mpc*100, r.f_below_mic*100,
                r.cmax, r.cmin)
        total_msw += r.f_msw

        push!(rows, (regimen=String(reg), drug=r.drug,
                     thalf_h=r.thalf, Cmax_ug_mL=r.cmax, Cmin_ug_mL=r.cmin,
                     MIC=r.MIC, MPC=r.MPC,
                     f_MSW_pct=r.f_msw*100,
                     f_above_MPC_pct=r.f_above_mpc*100,
                     f_below_MIC_pct=r.f_below_mic*100))
    end
    avg_msw = total_msw / length(drugs)
    @printf("  %-22s  %5.1f%%  (mean across drugs)\n", "AVERAGE", avg_msw*100)
end

CSV.write(joinpath(ROOT, "results", "simulations", "msw_analysis.csv"), rows)
println("\n\nSaved: results/simulations/msw_analysis.csv")

# ============================================================================
# 6. Head-to-head drug substitution analysis
# ============================================================================
println("\n\n  Head-to-head substitution analysis:")
println("  " * "="^70)

subs = [
    (:RIF, :RPT, "Rifampicin → Rifapentine"),
    (:ETB, :MOX, "Ethambutol → Moxifloxacin"),
]

for (dk_old, dk_new, label) in subs
    ro = results_per_drug[dk_old]
    rn = results_per_drug[dk_new]

    println("\n  $label:")
    @printf("    %-14s  t½ %5.1fh → %5.1fh\n", "", ro.thalf, rn.thalf)
    @printf("    %-14s  Cmax %6.2f → %6.2f µg/mL\n", "", ro.cmax, rn.cmax)
    @printf("    %-14s  f_MSW   %5.1f%% → %5.1f%%  (Δ %+.1fpp)\n",
            "", ro.f_msw*100, rn.f_msw*100, (rn.f_msw - ro.f_msw)*100)
    @printf("    %-14s  f>MPC   %5.1f%% → %5.1f%%  (Δ %+.1fpp)\n",
            "", ro.f_above_mpc*100, rn.f_above_mpc*100,
            (rn.f_above_mpc - ro.f_above_mpc)*100)
    @printf("    %-14s  f<MIC   %5.1f%% → %5.1f%%  (Δ %+.1fpp)\n",
            "", ro.f_below_mic*100, rn.f_below_mic*100,
            (rn.f_below_mic - ro.f_below_mic)*100)

    if rn.f_above_mpc > ro.f_above_mpc
        println("    → NET BENEFIT: more time above MPC (resistance fully suppressed)")
    elseif rn.f_msw < ro.f_msw
        println("    → NET BENEFIT: less time in MSW (reduced selection pressure)")
    else
        println("    → MIXED: check both metrics in context")
    end
end

# ============================================================================
# 7. NAT2 acetylator impact on INH MSW
# ============================================================================
println("\n\n  NAT2 acetylator impact on INH MSW:")
println("  " * "-"^50)

for dk in [:INH_slow, :INH_fast]
    r = results_per_drug[dk]
    @printf("  %-22s  f_MSW=%5.1f%%  f>MPC=%5.1f%%  f<MIC=%5.1f%%\n",
            r.drug, r.f_msw*100, r.f_above_mpc*100, r.f_below_mic*100)
end

diff_msw = results_per_drug[:INH_fast].f_msw - results_per_drug[:INH_slow].f_msw
diff_below = results_per_drug[:INH_fast].f_below_mic - results_per_drug[:INH_slow].f_below_mic
@printf("  Δ (fast−slow):           f_MSW %+.1fpp    f<MIC %+.1fpp\n",
        diff_msw*100, diff_below*100)
println("  Fast acetylators clear INH faster → more time below MIC → higher resistance risk")

# ============================================================================
# Summary
# ============================================================================
println("\n\n" * "=" ^ 70)
println("RESISTANCE ANALYSIS SUMMARY")
println("=" ^ 70)
println("""
  Key findings:

  1. RIFAPENTINE vs RIFAMPICIN:
     RPT t½ = 13.5h vs RIF t½ = 2.5h. RPT maintains concentrations above
     MPC for a larger fraction of the dosing interval, reducing resistance
     selection pressure despite the narrower MSW (lower MPC).

  2. MOXIFLOXACIN vs ETHAMBUTOL:
     MOX achieves higher Cmax/MPC ratio. ETB has unfavorable PK for resistance
     prevention (very high clearance, short exposure above MPC).

  3. NAT2 PHARMACOGENOMICS:
     Fast acetylators have ~2× higher INH clearance → more time below MIC →
     increased monotherapy window → higher INH resistance risk. This is
     relevant for both HPMZ and HRZE.

  4. OVERALL:
     HPMZ has a potentially favorable resistance profile due to RPT's
     sustained exposure and MOX's bactericidal potency, partially offsetting
     the shorter 4-month treatment duration.
""")

println("=" ^ 70)
println("Script 03 complete.")
println("=" ^ 70)
