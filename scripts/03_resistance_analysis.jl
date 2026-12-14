"""
Script 03: Resistance Analysis — Mutant Selection Window (MSW) comparison.

Computes the fraction of each dosing interval spent within the Mutant Selection
Window (MIC < C < MPC) for every drug in HPMZ and HRZE. The concentration basis is set
per drug in data/parameters/mic_mpc_values.csv (msw_basis). All drugs use TOTAL plasma
concentration, because the MIC/MPC values come from albumin-containing media; the
free-drug basis (C_total × fu) is available as a sensitivity setting.

Also reports site-specific MSW at the macrophage (persister) and caseum (non-
replicating) compartments using Kp × fu.

PK: the model's steady-state plasma profiles from script 01 (last of 14 daily doses;
src/steady_state_pk.jl), so exposure matches manuscript Table 1.
MIC/MPC: data/parameters/mic_mpc_values.csv via src/mic_mpc.jl (MIC50/MPC50 of drug-susceptible
isolates; MPC assumed for rifapentine, pyrazinamide and ethambutol).
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "resistance", "mpc_msw_analysis.jl"))
using .MPC_MSW
include(joinpath(@__DIR__, "..", "src", "steady_state_pk.jl"))
using .SteadyStatePK
include(joinpath(@__DIR__, "..", "src", "mic_mpc.jl"))
using .MicMpc

using Printf, CSV, DataFrames

println("=" ^ 70)
println("Script 03: Resistance Analysis — MPC/MSW Comparison")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Drug PK parameters (mirror of data/parameters/pk_params.csv; central volume only.
#    Concentrations are taken from the script 01 profiles, not computed from this table.)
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

ke(p::PKParams) = p.CL / p.Vc  # elimination rate (reference only; concentrations come from script 01)
const PROFILE_OF = Dict(:INH_slow => "isoniazid_slow", :INH_fast => "isoniazid_fast",
    :RIF => "rifampicin", :RPT => "rifapentine", :PZA => "pyrazinamide",
    :MOX => "moxifloxacin", :ETB => "ethambutol")

pk_drugs = Dict{Symbol, PKParams}(
    :INH_slow => PKParams("isoniazid (slow)",   300.0, 1.0,  1.85, 57.7,   9.70, 1.0),
    :INH_fast => PKParams("isoniazid (fast)",   300.0, 1.0,  1.85, 57.7,  21.6, 1.0),
    :RIF      => PKParams("rifampicin",         600.0, 1.0,  2.0,  53.2,  19.2, 0.20),
    :RPT      => PKParams("rifapentine",       1200.0, 0.775, 2.0, 41.0,   2.1, 0.023),
    :PZA      => PKParams("pyrazinamide",      1500.0, 1.0,  1.8,  29.2,   3.42, 1.0),
    :MOX      => PKParams("moxifloxacin",       400.0, 1.0,  1.85, 114.0,  9.18, 0.50),
    :ETB      => PKParams("ethambutol",        1100.0, 1.0,  0.474, 82.4, 39.9, 0.80),
)

# Site-specific Kp from lesion_penetration.csv (Prideaux 2015, Rifat 2018, Zimmerman 2017, Sarathy 2019)
const KP_MACROPHAGE = Dict(
    :INH_slow => 1.0, :INH_fast => 1.0,
    :RIF => 1.0, :RPT => 1.05,
    :PZA => 1.0, :MOX => 15.0, :ETB => 14.5,
)
const KP_CASEUM = Dict(
    :INH_slow => 1.0, :INH_fast => 1.0,
    :RIF => 1.11, :RPT => 0.25,
    :PZA => 1.0, :MOX => 0.5, :ETB => 5.0,
)

# ============================================================================
# 2. MIC / MPC values (data/parameters/mic_mpc_values.csv)
# ============================================================================
msw_params = Dict{Symbol, MSWParams}(
    k => MSWParams(mic_of(d), mpc_of(d)) for (k, d) in (
        :INH_slow => :isoniazid, :INH_fast => :isoniazid, :RIF => :rifampicin,
        :RPT => :rifapentine, :PZA => :pyrazinamide, :MOX => :moxifloxacin, :ETB => :ethambutol)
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
# 4. Compute f_MSW (concentration basis per drug from mic_mpc_values.csv)
# ============================================================================
println("\n  Window basis override (TBQSP_MSW_BASIS): ", get(ENV, "TBQSP_MSW_BASIS", "none (file setting)"))
println("\n  NOTE: MSW computed on the basis set in mic_mpc_values.csv (total plasma")
println("        concentration for all drugs; MIC/MPC from albumin-containing media)\n")

println("  PK and MSW metrics per drug (columns 'Cfree' = concentration compared with MIC/MPC):")
println("  " * "-"^105)
@printf("  %-22s  %7s  %5s  %9s  %9s  %7s  %7s  %7s  %7s\n",
        "Drug", "t½ (h)", "fu", "Cfree_max", "Cfree_min", "MIC", "MPC", "f_MSW", "f>MPC")
println("  " * "-"^105)

drug_order = [:INH_slow, :INH_fast, :RIF, :RPT, :PZA, :MOX, :ETB]

results_per_drug = Dict{Symbol, NamedTuple}()

for dk in drug_order
    pk   = pk_drugs[dk]
    msw  = msw_params[dk]
    prof = SteadyStatePK.ss_profile(PROFILE_OF[dk])          # model steady state (script 01)
    t, c_total = prof.t, prof.C
    # Window basis from mic_mpc_values.csv: "total" (MIC/MPC measured in albumin-containing medium) or "free" (C_total x fu)
    basis = window_basis(startswith(PROFILE_OF[dk], "isoniazid") ? "isoniazid" : PROFILE_OF[dk], pk.fu)
    c_free = basis == "total" ? copy(c_total) : c_total .* pk.fu   # "c_free" = concentration compared with MIC/MPC
    thalf = ss_thalf(PROFILE_OF[dk])

    res = compute_f_msw(c_free, t, msw)
    cfree_max = maximum(c_free)
    cfree_min = minimum(c_free)

    # Site-specific: macrophage (persister site)
    c_macro = c_free .* KP_MACROPHAGE[dk]
    res_macro = compute_f_msw(c_macro, t, msw)

    # Site-specific: caseum (non-replicating site)
    c_caseum = c_free .* KP_CASEUM[dk]
    res_caseum = compute_f_msw(c_caseum, t, msw)

    results_per_drug[dk] = (drug=pk.name, basis=basis, thalf=thalf, fu=pk.fu,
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
println("\n\n  Site-specific MSW analysis (plasma basis × Kp):")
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
    f_MSW_caseum_pct=Float64[], f_above_MPC_caseum_pct=Float64[], window_basis=String[])

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=first)
    println("\n  --- $reg (window basis: total plasma concentration; see mic_mpc_values.csv) ---")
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
                     f_above_MPC_caseum_pct=r.f_above_mpc_caseum*100,
                     window_basis=r.basis))
    end
    avg_msw = total_msw / length(drugs)
    @printf("  %-22s         %5.1f%%  (mean across drugs)\n", "AVERAGE", avg_msw*100)
end

CSV.write(joinpath(ROOT, "results", "simulations", "msw_analysis.csv"), rows)
println("\n\nSaved: results/simulations/msw_analysis.csv")

# Sensitivity: the same window analysis on a FREE plasma basis (C_total x fu) for every drug
free_rows = DataFrame(drug=String[], fu=Float64[], MIC=Float64[], MPC=Float64[],
                      f_MSW_pct=Float64[], f_above_MPC_pct=Float64[], f_below_MIC_pct=Float64[])
println("\n  Sensitivity: free plasma basis (C_total x fu)")
for dk in drug_order
    pk = pk_drugs[dk]; msw = msw_params[dk]
    prof = SteadyStatePK.ss_profile(PROFILE_OF[dk])
    r = compute_f_msw(prof.C .* pk.fu, prof.t, msw)
    push!(free_rows, (pk.name, pk.fu, msw.MIC, msw.MPC, 100r.f_msw, 100r.f_above_mpc, 100r.f_below_mic))
    @printf("  %-22s  window %5.1f%%  above MPC %5.1f%%  below MIC %5.1f%%\n",
            pk.name, 100r.f_msw, 100r.f_above_mpc, 100r.f_below_mic)
end
CSV.write(joinpath(ROOT, "results", "simulations", "msw_free_basis_sensitivity.csv"), free_rows)
println("Saved: results/simulations/msw_free_basis_sensitivity.csv")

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
  Key findings (total plasma concentration vs MIC/MPC; see mic_mpc_values.csv):

  1. RIFAPENTINE vs RIFAMPICIN:
     RPT t½ = 13.5h vs RIF t½ = 1.9h. Total RPT stays above its MPC for the
     whole dosing interval; total RIF is above its MPC for about 30% of it and
     below its MIC for much of the remainder. On a free-drug basis (sensitivity
     setting) the RPT result reverses, because free RPT (fu = 0.023) peaks below
     the assumed MPC: the conclusion depends on the concentration basis and on
     the assumed RPT MPC.

  2. MOXIFLOXACIN vs ETHAMBUTOL:
     MOX (fu=0.50) achieves substantially higher free drug exposure than
     ETB (fu=0.80 but very high Vd). At the macrophage site both accumulate
     (MOX Kp=15, ETB Kp=14.5; Kisich 2007, Zimmerman 2017).

  3. SITE-SPECIFIC:
     Site concentrations are plasma basis × Kp. RPT in caseum (Kp=0.25) is
     lower; in macrophage (Kp=1.05) similar to plasma. The resistance-relevant comparison depends on which
     bacterial subpopulation harbors the resistant clone.

  4. NAT2 PHARMACOGENOMICS:
     Fast acetylators have ~2× higher INH clearance → more time below MIC →
     increased monotherapy window → higher INH resistance risk. Relevant for
     both HPMZ and HRZE.

  5. OVERALL:
     HPMZ's window profile is favourable on a total-concentration basis, driven
     by RPT's sustained exposure and MOX's low MIC. It depends on the assumed
     RPT MPC and on the concentration basis (see free-drug sensitivity).
""")

println("=" ^ 70)
println("Script 03 complete.")
println("=" ^ 70)
