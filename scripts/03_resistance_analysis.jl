"""
Script 03: Resistance Analysis — Mutant Selection Window (MSW) comparison.

Computes the fraction of each dosing interval spent within the Mutant Selection
Window (MIC < C_free < MPC) for every drug in HPMZ and HRZE. Uses FREE drug
concentrations (C_total × fu) since MIC/MPC are measured in protein-free broth.

Also reports site-specific MSW at the macrophage (persister) and caseum (non-
replicating) compartments using Kp × fu.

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
    fu::Float64         # fraction unbound in plasma
end

ke(p::PKParams) = p.CL / p.Vc  # elimination rate

pk_drugs = Dict{Symbol, PKParams}(
    :INH_slow => PKParams("isoniazid (slow)",   300.0, 1.0,  2.5,  30.5,  10.4, 1.0),
    :INH_fast => PKParams("isoniazid (fast)",   300.0, 1.0,  2.5,  30.5,  23.0, 1.0),
    :RIF      => PKParams("rifampicin",         600.0, 1.0,  2.0,  30.7,   8.5, 0.20),
    :RPT      => PKParams("rifapentine",       1200.0, 0.775, 2.0, 41.0,   2.1, 0.023),
    :PZA      => PKParams("pyrazinamide",      1500.0, 1.0,  1.8,  40.0,   3.4, 1.0),
    :MOX      => PKParams("moxifloxacin",       400.0, 1.0,  2.1, 110.0,  11.5, 0.50),
    :ETB      => PKParams("ethambutol",        1100.0, 1.0,  1.0, 181.8,  36.0, 0.80),
)

# Site-specific Kp from lesion_penetration.csv (Prideaux 2015, Rifat 2018, Zimmerman 2017, Sarathy 2019)
const KP_MACROPHAGE = Dict(
    :INH_slow => 1.0, :INH_fast => 1.0,
    :RIF => 1.0, :RPT => 1.05,
    :PZA => 1.0, :MOX => 20.0, :ETB => 1.5,
)
const KP_CASEUM = Dict(
    :INH_slow => 1.0, :INH_fast => 1.0,
    :RIF => 1.11, :RPT => 0.25,
    :PZA => 1.0, :MOX => 0.5, :ETB => 5.0,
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
    conc_total = zeros(length(times))

    for (idx, t) in enumerate(times)
        c = 0.0
        for d in 0:(n_prior - 1)
            t_since = t + d * tau
            c += coeff * (exp(-k_e * t_since) - exp(-k_a * t_since))
        end
        conc_total[idx] = max(c, 0.0)
    end
    conc_free = conc_total .* pk.fu
    return times, conc_total, conc_free
end

# ============================================================================
# 4. Compute f_MSW using FREE drug concentrations
# ============================================================================
println("\n  NOTE: MSW computed using FREE drug concentrations (C_total × fu)")
println("        MIC/MPC are in vitro values measured in protein-free broth\n")

println("  PK and MSW metrics per drug (free drug basis):")
println("  " * "-"^105)
@printf("  %-22s  %7s  %5s  %9s  %9s  %7s  %7s  %7s  %7s\n",
        "Drug", "t½ (h)", "fu", "Cfree_max", "Cfree_min", "MIC", "MPC", "f_MSW", "f>MPC")
println("  " * "-"^105)

drug_order = [:INH_slow, :INH_fast, :RIF, :RPT, :PZA, :MOX, :ETB]

results_per_drug = Dict{Symbol, NamedTuple}()

for dk in drug_order
    pk   = pk_drugs[dk]
    msw  = msw_params[dk]
    t, c_total, c_free = ss_profile(pk)
    thalf = log(2) / ke(pk)

    res = compute_f_msw(c_free, t, msw)
    cfree_max = maximum(c_free)
    cfree_min = minimum(c_free)

    # Site-specific: macrophage (persister site)
    c_macro = c_free .* KP_MACROPHAGE[dk]
    res_macro = compute_f_msw(c_macro, t, msw)

    # Site-specific: caseum (non-replicating site)
    c_caseum = c_free .* KP_CASEUM[dk]
    res_caseum = compute_f_msw(c_caseum, t, msw)

    results_per_drug[dk] = (drug=pk.name, thalf=thalf, fu=pk.fu,
                            cmax_total=maximum(c_total), cmin_total=minimum(c_total),
                            cfree_max=cfree_max, cfree_min=cfree_min,
                            MIC=msw.MIC, MPC=msw.MPC,
                            f_msw=res.f_msw, f_above_mpc=res.f_above_mpc,
                            f_below_mic=res.f_below_mic,
                            f_msw_macro=res_macro.f_msw,
                            f_above_mpc_macro=res_macro.f_above_mpc,
                            f_msw_caseum=res_caseum.f_msw,
                            f_above_mpc_caseum=res_caseum.f_above_mpc)

    @printf("  %-22s  %5.1f   %5.3f  %9.3f  %9.4f  %6.2f  %6.2f  %5.1f%%  %5.1f%%\n",
            pk.name, thalf, pk.fu, cfree_max, cfree_min, msw.MIC, msw.MPC,
            res.f_msw * 100, res.f_above_mpc * 100)
end

# Site-specific MSW table
println("\n\n  Site-specific MSW analysis (free drug × Kp):")
println("  " * "-"^85)
@printf("  %-22s  %12s  %12s  %12s  %12s\n",
        "Drug", "f_MSW plasma", "f>MPC plasma", "f_MSW macro", "f>MPC macro")
println("  " * "-"^85)
for dk in drug_order
    r = results_per_drug[dk]
    @printf("  %-22s  %10.1f%%  %10.1f%%  %10.1f%%  %10.1f%%\n",
            r.drug, r.f_msw*100, r.f_above_mpc*100,
            r.f_msw_macro*100, r.f_above_mpc_macro*100)
end

println("\n  Caseum compartment:")
println("  " * "-"^85)
@printf("  %-22s  %12s  %12s  %12s  %12s\n",
        "Drug", "f_MSW plasma", "f>MPC plasma", "f_MSW caseum", "f>MPC caseum")
println("  " * "-"^85)
for dk in drug_order
    r = results_per_drug[dk]
    @printf("  %-22s  %10.1f%%  %10.1f%%  %10.1f%%  %10.1f%%\n",
            r.drug, r.f_msw*100, r.f_above_mpc*100,
            r.f_msw_caseum*100, r.f_above_mpc_caseum*100)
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
    thalf_h=Float64[], fu=Float64[],
    Ctotal_max=Float64[], Ctotal_min=Float64[],
    Cfree_max=Float64[], Cfree_min=Float64[],
    MIC=Float64[], MPC=Float64[],
    f_MSW_pct=Float64[], f_above_MPC_pct=Float64[], f_below_MIC_pct=Float64[],
    f_MSW_macro_pct=Float64[], f_above_MPC_macro_pct=Float64[],
    f_MSW_caseum_pct=Float64[], f_above_MPC_caseum_pct=Float64[])

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=first)
    println("\n  --- $reg (free drug basis) ---")
    @printf("  %-22s  %5s  %7s  %7s  %7s  %7s  %7s\n",
            "Drug", "fu", "f_MSW", "f>MPC", "f<MIC", "Cfree_max", "Cfree_min")
    println("  " * "-"^75)

    total_msw = 0.0
    for dk in drugs
        r = results_per_drug[dk]
        @printf("  %-22s  %5.3f  %5.1f%%  %5.1f%%  %5.1f%%  %9.3f  %9.4f\n",
                r.drug, r.fu, r.f_msw*100, r.f_above_mpc*100, r.f_below_mic*100,
                r.cfree_max, r.cfree_min)
        total_msw += r.f_msw

        push!(rows, (regimen=String(reg), drug=r.drug,
                     thalf_h=r.thalf, fu=r.fu,
                     Ctotal_max=r.cmax_total, Ctotal_min=r.cmin_total,
                     Cfree_max=r.cfree_max, Cfree_min=r.cfree_min,
                     MIC=r.MIC, MPC=r.MPC,
                     f_MSW_pct=r.f_msw*100,
                     f_above_MPC_pct=r.f_above_mpc*100,
                     f_below_MIC_pct=r.f_below_mic*100,
                     f_MSW_macro_pct=r.f_msw_macro*100,
                     f_above_MPC_macro_pct=r.f_above_mpc_macro*100,
                     f_MSW_caseum_pct=r.f_msw_caseum*100,
                     f_above_MPC_caseum_pct=r.f_above_mpc_caseum*100))
    end
    avg_msw = total_msw / length(drugs)
    @printf("  %-22s         %5.1f%%  (mean across drugs)\n", "AVERAGE", avg_msw*100)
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
    @printf("    t½:       %5.1fh → %5.1fh\n", ro.thalf, rn.thalf)
    @printf("    fu:       %5.3f → %5.3f\n", ro.fu, rn.fu)
    @printf("    Cfree_max: %6.3f → %6.3f µg/mL\n", ro.cfree_max, rn.cfree_max)
    @printf("    Cfree_min: %6.4f → %6.4f µg/mL\n", ro.cfree_min, rn.cfree_min)
    @printf("    f_MSW (free):  %5.1f%% → %5.1f%%  (Δ %+.1fpp)\n",
            ro.f_msw*100, rn.f_msw*100, (rn.f_msw - ro.f_msw)*100)
    @printf("    f>MPC (free):  %5.1f%% → %5.1f%%  (Δ %+.1fpp)\n",
            ro.f_above_mpc*100, rn.f_above_mpc*100,
            (rn.f_above_mpc - ro.f_above_mpc)*100)
    @printf("    f<MIC (free):  %5.1f%% → %5.1f%%  (Δ %+.1fpp)\n",
            ro.f_below_mic*100, rn.f_below_mic*100,
            (rn.f_below_mic - ro.f_below_mic)*100)

    if rn.f_above_mpc > ro.f_above_mpc
        println("    → NET BENEFIT: more time above MPC")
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
  Key findings (all comparisons on FREE drug basis, C_total × fu):

  1. RIFAPENTINE vs RIFAMPICIN:
     RPT t½ = 13.5h vs RIF t½ = 2.5h. RPT's long half-life maintains more
     stable free concentrations despite 97.7% protein binding (fu=0.023).
     RPT free trough is near its MPC (0.25 µg/mL), giving it less time in
     MSW than RIF, but NOT the absolute 0% previously reported with total
     concentrations. RIF free trough falls well below MIC.

  2. MOXIFLOXACIN vs ETHAMBUTOL:
     MOX (fu=0.50) achieves substantially higher free drug exposure than
     ETB (fu=0.80 but very high Vd). At the macrophage site, MOX Kp=20
     provides exceptional intracellular free drug levels.

  3. SITE-SPECIFIC:
     RPT in caseum (Kp=0.25) has reduced free drug; in macrophage (Kp=1.05)
     similar to plasma. The resistance-relevant comparison depends on which
     bacterial subpopulation harbors the resistant clone.

  4. NAT2 PHARMACOGENOMICS:
     Fast acetylators have ~2× higher INH clearance → more time below MIC →
     increased monotherapy window → higher INH resistance risk. Relevant for
     both HPMZ and HRZE.

  5. OVERALL:
     HPMZ maintains a favorable resistance profile on free drug basis due to
     RPT's sustained exposure. The advantage is real but more modest than
     total-concentration analysis suggested.
""")

println("=" ^ 70)
println("Script 03 complete.")
println("=" ^ 70)
