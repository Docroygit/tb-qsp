"""
Script 04: Drug Combination Synergy Analysis — HPMZ vs HRZE.

Evaluates whether HPMZ is more synergistic than HRZE across bacterial
subpopulations using three complementary frameworks:
  1. Bliss Independence — probabilistic null for independent drug action
  2. Chou-Talalay CI — dose-based combination index (CI < 1 = synergy)
  3. Greco multi-drug model — interaction parameter α (0 = additivity)

Key biological hypotheses:
  - HPMZ advantage in intracellular/persister compartments via MOX macrophage
    accumulation (Kp×fu = 10.0) vs ETB (Kp×fu = 1.2)
  - HRZE advantage in caseum via RIF penetration (Kp×fu = 0.222) vs RPT
    (Kp×fu = 0.006)

Data: steady-state PK concentrations, lesion penetration (Sarathy 2018,
Prideaux 2015), Emax kill rates (kill_rate_params.csv).
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "synergy", "bliss_independence.jl"))
include(joinpath(@__DIR__, "..", "src", "synergy", "chou_talalay.jl"))
include(joinpath(@__DIR__, "..", "src", "synergy", "greco_multi_drug.jl"))

using .DrugKillRates, .LesionPK, .BlissSynergy, .ChouTalalay, .GrecoMultiDrug
using CSV, DataFrames, Printf, Statistics

println("=" ^ 70)
println("Script 04: Drug Combination Synergy Analysis")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Load parameters
# ============================================================================
kill_params   = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
lesion_params = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))

# Steady-state average plasma concentrations (ug/mL)
const C_AVG_PLASMA = Dict(
    :isoniazid   => 1.20,   # 300 mg / (CL_slow 10.4 × τ 24)
    :rifampicin  => 2.94,   # 600 mg / (8.5 × 24)
    :rifapentine => 18.45,  # 1200 mg × F_0.775 / (2.1 × 24)
    :pyrazinamide => 18.38, # 1500 mg / (3.4 × 24)
    :moxifloxacin => 1.45,  # 400 mg / (11.5 × 24)
    :ethambutol  => 1.27,   # 1100 mg / (36 × 24)
)

const SUBPOPS = [:replicating, :nonreplicating, :intracellular, :persister]
const SUBPOP_SITE = Dict(
    :replicating    => :cellular_granuloma,
    :nonreplicating => :caseum,
    :intracellular  => :macrophage,
    :persister      => :macrophage,
)

const REGIMEN_DRUGS = Dict(
    :HRZE => [:isoniazid, :rifampicin, :pyrazinamide, :ethambutol],
    :HPMZ => [:isoniazid, :rifapentine, :pyrazinamide, :moxifloxacin],
)

# ============================================================================
# 2. Compute site concentrations and individual kill rates
# ============================================================================
function site_conc(drug::Symbol, subpop::Symbol)
    C_p = C_AVG_PLASMA[drug]
    site = SUBPOP_SITE[subpop]
    key = (drug, site)
    if haskey(lesion_params, key)
        lp = lesion_params[key]
        return C_p * lp.fu * lp.Kp
    end
    return C_p
end

function drug_kill(drug::Symbol, subpop::Symbol)
    key = (drug, subpop)
    haskey(kill_params, key) || return 0.0
    C = site_conc(drug, subpop)
    return emax_kill(C, kill_params[key])
end

function drug_frac_effect(drug::Symbol, subpop::Symbol)
    key = (drug, subpop)
    haskey(kill_params, key) || return 0.0
    kp = kill_params[key]
    kp.kmax <= 0.0 && return 0.0
    return emax_kill(site_conc(drug, subpop), kp) / kp.kmax
end

println("\n" * "=" ^ 70)
println("INDIVIDUAL DRUG KILL RATES AT LESION SITES")
println("=" ^ 70)

println("\n  Site concentrations (ug/mL free drug) and kill rates (1/day):\n")
for subpop in SUBPOPS
    site = SUBPOP_SITE[subpop]
    println("  [$subpop] — site: $site")
    @printf("    %-14s  %8s  %8s  %8s  %8s  %8s\n",
            "Drug", "C_site", "kmax", "EC50", "γ", "k_kill")
    println("    " * "-"^60)
    for drug in [:isoniazid, :rifampicin, :rifapentine, :pyrazinamide, :moxifloxacin, :ethambutol]
        key = (drug, subpop)
        haskey(kill_params, key) || continue
        kp = kill_params[key]
        C = site_conc(drug, subpop)
        k = emax_kill(C, kp)
        @printf("    %-14s  %8.4f  %8.3f  %8.3f  %8.1f  %8.5f\n",
                drug, C, kp.kmax, kp.EC50, kp.gamma, k)
    end
    println()
end

# ============================================================================
# 3. Bliss Independence Analysis
# ============================================================================
println("=" ^ 70)
println("BLISS INDEPENDENCE SYNERGY ANALYSIS")
println("=" ^ 70)

bliss_rows = DataFrame(
    regimen=Symbol[], subpopulation=Symbol[],
    total_kill=Float64[], sum_kmax=Float64[],
    E_observed=Float64[], E_bliss=Float64[],
    synergy_index=Float64[], interpretation=String[])

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg ($( join(string.(drugs), " + ") ))")
    @printf("    %-16s  %8s  %8s  %8s  %8s  %s\n",
            "Subpopulation", "E_obs", "E_bliss", "SI", "Σk_kill", "Interpret")
    println("    " * "-"^72)

    for subpop in SUBPOPS
        kills = Float64[]
        fracs = Float64[]
        kmaxs = Float64[]
        for drug in drugs
            key = (drug, subpop)
            haskey(kill_params, key) || continue
            kp = kill_params[key]
            k = drug_kill(drug, subpop)
            fe = kp.kmax > 0 ? k / kp.kmax : 0.0
            push!(kills, k)
            push!(fracs, fe)
            push!(kmaxs, kp.kmax)
        end

        total_kill = sum(kills)
        sum_kmax   = sum(kmaxs)
        E_obs      = sum_kmax > 0 ? min(total_kill / sum_kmax, 0.999) : 0.0

        # Bliss expected: E_bliss = 1 - ∏(1 - E_i)
        E_bliss_val = 1.0 - prod(1.0 .- fracs)
        E_bliss_val = max(E_bliss_val, 1e-10)

        SI = (E_obs - E_bliss_val) / E_bliss_val

        interp = SI > 0.1  ? "synergistic" :
                 SI < -0.1 ? "antagonistic" : "additive"

        push!(bliss_rows, (regimen=reg, subpopulation=subpop,
            total_kill=total_kill, sum_kmax=sum_kmax,
            E_observed=E_obs, E_bliss=E_bliss_val,
            synergy_index=SI, interpretation=interp))

        @printf("    %-16s  %8.4f  %8.4f  %+7.3f  %8.4f  %s\n",
                subpop, E_obs, E_bliss_val, SI, total_kill, interp)
    end
end

# ============================================================================
# 4. Chou-Talalay Combination Index
# ============================================================================
println("\n\n" * "=" ^ 70)
println("CHOU-TALALAY COMBINATION INDEX")
println("=" ^ 70)

ct_rows = DataFrame(
    regimen=Symbol[], subpopulation=Symbol[],
    CI=Float64[], interpretation=String[])

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")
    @printf("    %-16s  %8s  %s\n", "Subpopulation", "CI", "Interpretation")
    println("    " * "-"^50)

    for subpop in SUBPOPS
        concs   = Float64[]
        Dm_vals = Float64[]
        hills   = Float64[]
        any_active = false

        for drug in drugs
            key = (drug, subpop)
            haskey(kill_params, key) || continue
            kp = kill_params[key]
            C = site_conc(drug, subpop)
            kp.kmax <= 0.0 && continue
            push!(concs, C)
            push!(Dm_vals, kp.EC50)
            push!(hills, kp.gamma)
            any_active = true
        end

        if !any_active || isempty(concs)
            push!(ct_rows, (regimen=reg, subpopulation=subpop, CI=NaN, interpretation="N/A"))
            @printf("    %-16s  %8s  %s\n", subpop, "N/A", "no active drugs")
            continue
        end

        total_kill = sum(drug_kill(d, subpop) for d in drugs if haskey(kill_params, (d, subpop)))
        sum_kmax = sum(kill_params[(d, subpop)].kmax
                       for d in drugs if haskey(kill_params, (d, subpop)) && kill_params[(d, subpop)].kmax > 0)
        fa = min(total_kill / sum_kmax, 0.999)
        fa = max(fa, 0.001)

        CI = try
            combination_index(concs, Dm_vals, hills, fa)
        catch
            NaN
        end

        interp = isnan(CI) ? "N/A" : ci_interpretation(CI)
        push!(ct_rows, (regimen=reg, subpopulation=subpop, CI=CI, interpretation=interp))
        @printf("    %-16s  %8.3f  %s\n", subpop, CI, interp)
    end
end

# ============================================================================
# 5. Greco Multi-Drug Interaction Model (alpha = 0 baseline)
# ============================================================================
println("\n\n" * "=" ^ 70)
println("GRECO MULTI-DRUG MODEL (additivity baseline α=0)")
println("=" ^ 70)

greco_rows = DataFrame(
    regimen=Symbol[], subpopulation=Symbol[],
    E_greco_additive=Float64[], E_observed_fractional=Float64[],
    ratio=Float64[])

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")
    @printf("    %-16s  %10s  %10s  %8s\n",
            "Subpopulation", "E_greco(α=0)", "E_observed", "Ratio")
    println("    " * "-"^52)

    for subpop in SUBPOPS
        concs_v  = Float64[]
        IC50s_v  = Float64[]
        gammas_v = Float64[]

        for drug in drugs
            key = (drug, subpop)
            haskey(kill_params, key) || continue
            kp = kill_params[key]
            kp.kmax <= 0.0 && continue
            C = site_conc(drug, subpop)
            push!(concs_v, C)
            push!(IC50s_v, kp.EC50)
            push!(gammas_v, kp.gamma)
        end

        n = length(concs_v)
        if n == 0
            push!(greco_rows, (regimen=reg, subpopulation=subpop,
                E_greco_additive=0.0, E_observed_fractional=0.0, ratio=NaN))
            @printf("    %-16s  %10s  %10s  %8s\n", subpop, "N/A", "N/A", "N/A")
            continue
        end

        alphas = zeros(n, n)  # pure additivity
        E_greco = GrecoMultiDrug.greco_effect(concs_v, IC50s_v, gammas_v, alphas)

        total_kill = sum(drug_kill(d, subpop) for d in drugs if haskey(kill_params, (d, subpop)))
        sum_kmax = sum(kill_params[(d, subpop)].kmax
                       for d in drugs if haskey(kill_params, (d, subpop)) && kill_params[(d, subpop)].kmax > 0)
        E_obs = sum_kmax > 0 ? min(total_kill / sum_kmax, 0.999) : 0.0

        ratio = E_greco > 0 ? E_obs / E_greco : NaN

        push!(greco_rows, (regimen=reg, subpopulation=subpop,
            E_greco_additive=E_greco, E_observed_fractional=E_obs, ratio=ratio))
        @printf("    %-16s  %10.4f  %10.4f  %8.3f\n", subpop, E_greco, E_obs, ratio)
    end
end

# ============================================================================
# 6. Head-to-head comparison: HPMZ vs HRZE
# ============================================================================
println("\n\n" * "=" ^ 70)
println("HEAD-TO-HEAD: HPMZ vs HRZE SYNERGY COMPARISON")
println("=" ^ 70)

println("\n  Bliss Synergy Index (SI > 0 = synergistic, SI < 0 = antagonistic):")
@printf("    %-16s  %10s  %10s  %10s\n", "Subpopulation", "HRZE SI", "HPMZ SI", "Advantage")
println("    " * "-"^52)

for subpop in SUBPOPS
    hrze_row = bliss_rows[(bliss_rows.regimen .== :HRZE) .& (bliss_rows.subpopulation .== subpop), :]
    hpmz_row = bliss_rows[(bliss_rows.regimen .== :HPMZ) .& (bliss_rows.subpopulation .== subpop), :]
    si_hrze = nrow(hrze_row) > 0 ? hrze_row.synergy_index[1] : NaN
    si_hpmz = nrow(hpmz_row) > 0 ? hpmz_row.synergy_index[1] : NaN
    adv = si_hpmz > si_hrze ? "HPMZ" : "HRZE"
    @printf("    %-16s  %+9.3f  %+9.3f   %s\n", subpop, si_hrze, si_hpmz, adv)
end

println("\n  Chou-Talalay CI (lower = more synergistic):")
@printf("    %-16s  %10s  %10s  %10s\n", "Subpopulation", "HRZE CI", "HPMZ CI", "Advantage")
println("    " * "-"^52)

for subpop in SUBPOPS
    hrze_row = ct_rows[(ct_rows.regimen .== :HRZE) .& (ct_rows.subpopulation .== subpop), :]
    hpmz_row = ct_rows[(ct_rows.regimen .== :HPMZ) .& (ct_rows.subpopulation .== subpop), :]
    ci_hrze = nrow(hrze_row) > 0 ? hrze_row.CI[1] : NaN
    ci_hpmz = nrow(hpmz_row) > 0 ? hpmz_row.CI[1] : NaN
    adv = isnan(ci_hrze) || isnan(ci_hpmz) ? "N/A" : (ci_hpmz < ci_hrze ? "HPMZ" : "HRZE")
    ci_h = isnan(ci_hrze) ? "N/A" : @sprintf("%.3f", ci_hrze)
    ci_p = isnan(ci_hpmz) ? "N/A" : @sprintf("%.3f", ci_hpmz)
    @printf("    %-16s  %10s  %10s   %s\n", subpop, ci_h, ci_p, adv)
end

println("\n  Total kill rate comparison (1/day, sum across all drugs):")
@printf("    %-16s  %10s  %10s  %8s  %s\n",
        "Subpopulation", "HRZE Σk", "HPMZ Σk", "Ratio", "Winner")
println("    " * "-"^58)

for subpop in SUBPOPS
    k_hrze = sum(drug_kill(d, subpop) for d in REGIMEN_DRUGS[:HRZE] if haskey(kill_params, (d, subpop)))
    k_hpmz = sum(drug_kill(d, subpop) for d in REGIMEN_DRUGS[:HPMZ] if haskey(kill_params, (d, subpop)))
    ratio = k_hrze > 0 ? k_hpmz / k_hrze : NaN
    winner = k_hpmz > k_hrze ? "HPMZ" : "HRZE"
    @printf("    %-16s  %10.5f  %10.5f  %7.2fx  %s\n", subpop, k_hrze, k_hpmz, ratio, winner)
end

# ============================================================================
# 7. Pairwise drug interaction matrix (Bliss)
# ============================================================================
println("\n\n" * "=" ^ 70)
println("PAIRWISE BLISS INTERACTION MATRICES")
println("=" ^ 70)

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")
    for subpop in SUBPOPS
        active = Symbol[]
        effects = Dict{Symbol,Float64}()
        for d in drugs
            key = (d, subpop)
            haskey(kill_params, key) || continue
            fe = drug_frac_effect(d, subpop)
            if fe > 1e-6
                push!(active, d)
                effects[d] = fe
            end
        end
        length(active) < 2 && continue

        println("\n    [$subpop]")
        # Pairwise Bliss expected vs sum
        @printf("      %-14s × %-14s  %8s  %8s  %8s\n",
                "Drug A", "Drug B", "E_bliss", "E_sum", "SI_pair")
        println("      " * "-"^62)
        for i in 1:length(active)
            for j in (i+1):length(active)
                ea = effects[active[i]]
                eb = effects[active[j]]
                e_bliss = bliss_expected(ea, eb)
                e_sum = ea + eb
                si_pair = e_bliss > 0 ? (e_sum - e_bliss) / e_bliss : 0.0
                @printf("      %-14s × %-14s  %8.4f  %8.4f  %+7.3f\n",
                        active[i], active[j], e_bliss, e_sum, si_pair)
            end
        end
    end
end

# ============================================================================
# 8. Save combined results
# ============================================================================
combined = outerjoin(
    rename(bliss_rows, :interpretation => :bliss_interpretation),
    rename(ct_rows, :interpretation => :ct_interpretation),
    on=[:regimen, :subpopulation])

CSV.write(joinpath(ROOT, "results", "simulations", "synergy_analysis.csv"), combined)
println("\n\nSaved: results/simulations/synergy_analysis.csv")

CSV.write(joinpath(ROOT, "results", "simulations", "greco_analysis.csv"), greco_rows)
println("Saved: results/simulations/greco_analysis.csv")

# ============================================================================
# Summary
# ============================================================================
println("\n" * "=" ^ 70)
println("SYNERGY ANALYSIS SUMMARY")
println("=" ^ 70)

println("""
  Frameworks applied:
    1. Bliss Independence — probabilistic null (independent drug action)
    2. Chou-Talalay CI — dose-based combination index
    3. Greco multi-drug — interaction parameter model (α=0 additivity)

  Biological interpretation:
    - Intracellular/persister compartments: HPMZ gains from MOX macrophage
      accumulation (Kp×fu = 10.0) vs ETB (Kp×fu = 1.2), delivering
      higher effective concentrations where INH penetration is shared.
    - Caseum (nonreplicating): HRZE benefits from RIF caseum penetration
      (Kp×fu = 0.222) vs RPT (Kp×fu = 0.006). PZA and INH penetrate
      caseum equally in both regimens.
    - The immune-finishing hypothesis is consistent with synergy data:
      HPMZ's advantage is intracellular kill, not caseum sterilization.
""")

println("=" ^ 70)
println("Script 04 complete.")
println("=" ^ 70)
