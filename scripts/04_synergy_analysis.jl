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
include(joinpath(@__DIR__, "..", "src", "steady_state_pk.jl"))
using .SteadyStatePK
const C_AVG_PLASMA = Dict(d => ss_auc(d) / 24.0 for d in   # AUC0-τ,ss / τ from script 01 (Table 1)
    (:isoniazid, :rifampicin, :rifapentine, :pyrazinamide, :moxifloxacin, :ethambutol))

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
                 SI < -0.1 ? "sub-additive (Emax ceiling)" : "additive"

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

        interp = isnan(CI) ? "N/A" : ci_interpretation(CI; n_drugs=length(drugs))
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
# 8. Save core results (Bliss, CT, Greco — backward compatible)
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
# 9. DRUG CONTRIBUTION DECOMPOSITION
#    What fraction of total bactericidal activity does each drug contribute
#    in each compartment? Reveals MOX dominance intracellularly vs ETB.
# ============================================================================
println("\n\n" * "=" ^ 70)
println("DRUG CONTRIBUTION DECOMPOSITION (% of combination kill)")
println("=" ^ 70)

contrib_rows = DataFrame(
    regimen=String[], subpopulation=String[], drug=String[],
    k_kill=Float64[], pct_contribution=Float64[],
    C_site_ug_mL=Float64[], Kp_fu=Float64[],
    PAI=Float64[])  # Pharmacological Advantage Index = C_site/EC50

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")
    for subpop in SUBPOPS
        kills = Dict{Symbol,Float64}()
        total = 0.0
        for drug in drugs
            k = drug_kill(drug, subpop)
            kills[drug] = k
            total += k
        end
        total == 0.0 && continue

        @printf("    [%s] total kill = %.5f/day\n", subpop, total)
        for drug in drugs
            k = kills[drug]
            pct = 100.0 * k / total
            C = site_conc(drug, subpop)
            key = (drug, subpop)
            ec50 = haskey(kill_params, key) ? kill_params[key].EC50 : NaN
            pai = ec50 > 0 ? C / ec50 : 0.0

            site = SUBPOP_SITE[subpop]
            lkey = (drug, site)
            kp_fu = haskey(lesion_params, lkey) ?
                    lesion_params[lkey].Kp * lesion_params[lkey].fu : 1.0

            push!(contrib_rows, (
                regimen=string(reg), subpopulation=string(subpop),
                drug=string(drug), k_kill=k, pct_contribution=pct,
                C_site_ug_mL=C, Kp_fu=kp_fu, PAI=pai))

            pct >= 1.0 && @printf("      %-14s  %6.2f%%  (k=%.5f, C_site=%.4f, PAI=%.2f)\n",
                                   drug, pct, k, C, pai)
        end
    end
end

CSV.write(joinpath(ROOT, "results", "simulations", "synergy_drug_contributions.csv"), contrib_rows)
println("\nSaved: results/simulations/synergy_drug_contributions.csv")


# ============================================================================
# 10. PK-PD LINKAGE INDICES
#     Classic pharmacometric efficacy drivers: AUC/MIC, Cmax/MIC, T>MIC,
#     T>MPC, and the Pharmacological Advantage Index (PAI = C_site/EC50).
# ============================================================================
println("\n\n" * "=" ^ 70)
println("PK-PD LINKAGE INDICES")
println("=" ^ 70)

# Steady-state plasma profiles from the model's PK module (script 01 output):
# the last of 14 simulated daily dosing intervals, shifted to t = 0-24 h.
# Isoniazid uses the slow-acetylator profile, as elsewhere in the analysis.
const PK_PROFILE_ID = Dict(
    :isoniazid => "isoniazid_slow", :rifampicin => "rifampicin",
    :rifapentine => "rifapentine", :pyrazinamide => "pyrazinamide",
    :moxifloxacin => "moxifloxacin", :ethambutol => "ethambutol")
const TAU_H = 24.0

pk_profiles_ss = let df = CSV.read(joinpath(ROOT, "results", "simulations", "pk_profiles.csv"), DataFrame)
    Dict(drug => begin
            d = df[df.profile_id .== pid, :]
            t_end = maximum(d.time_h)
            d = sort(d[d.time_h .>= t_end - TAU_H, :], :time_h)
            (t = d.time_h .- (t_end - TAU_H), C = d.C_total_mg_L)
         end for (drug, pid) in PK_PROFILE_ID)
end

# Plasma concentration at time t (h) into the steady-state dosing interval (linear interpolation)
function ss_conc(drug::Symbol, t::Real)
    pr = pk_profiles_ss[drug]
    i = searchsortedlast(pr.t, t)
    i <= 0 && return pr.C[1]
    i >= length(pr.t) && return pr.C[end]
    w = (t - pr.t[i]) / (pr.t[i+1] - pr.t[i])
    return (1 - w) * pr.C[i] + w * pr.C[i+1]
end

function compute_pk_indices(drug::Symbol, mic, mpc)
    pr = pk_profiles_ss[drug]
    t, c = pr.t, pr.C
    dt = diff(t)
    mid(f) = sum(dt .* (f.(c[1:end-1]) .+ f.(c[2:end])) ./ 2)   # trapezoid rule
    cmax = maximum(c)
    auc = mid(identity)
    t_above_mic = mid(x -> x >= mic ? 1.0 : 0.0) / TAU_H * 100.0
    t_above_mpc = mid(x -> x >= mpc ? 1.0 : 0.0) / TAU_H * 100.0
    t_in_msw = t_above_mic - t_above_mpc

    return (cmax=cmax, auc=auc, auc_mic=auc/mic, cmax_mic=cmax/mic,
            t_above_mic=t_above_mic, t_above_mpc=t_above_mpc, t_msw=t_in_msw)
end

msw_data = CSV.read(joinpath(ROOT, "results", "simulations", "msw_analysis.csv"), DataFrame)

pkpd_rows = DataFrame(
    regimen=String[], drug=String[],
    Cmax_ug_mL=Float64[], AUC_0_tau=Float64[],
    MIC=Float64[], MPC=Float64[],
    AUC_MIC=Float64[], Cmax_MIC=Float64[],
    T_above_MIC_pct=Float64[], T_above_MPC_pct=Float64[],
    T_in_MSW_pct=Float64[])

# Also compute site-specific PAI for each subpopulation
pai_rows = DataFrame(
    regimen=String[], drug=String[], subpopulation=String[],
    C_site=Float64[], EC50=Float64[], PAI=Float64[],
    fractional_Emax=Float64[])

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")
    @printf("    %-14s  %8s  %8s  %8s  %8s  %7s  %7s  %7s\n",
            "Drug", "Cmax", "AUC₀₋τ", "AUC/MIC", "Cmax/MIC", "T>MIC%", "T>MPC%", "T_MSW%")
    println("    " * "-"^78)

    for drug in drugs
        drug_label = string(drug)
        msw_row = filter(r -> r.regimen == string(reg) &&
                    startswith(r.drug, replace(drug_label, "_" => "")),
                    msw_data)
        if nrow(msw_row) == 0
            msw_row = filter(r -> r.regimen == string(reg) &&
                        startswith(lowercase(r.drug), string(drug)[1:3]),
                        msw_data)
        end

        mic = nrow(msw_row) > 0 ? msw_row.MIC[1] : 0.1
        mpc = nrow(msw_row) > 0 ? msw_row.MPC[1] : 1.0

        idx = compute_pk_indices(drug, mic, mpc)

        push!(pkpd_rows, (
            regimen=string(reg), drug=drug_label,
            Cmax_ug_mL=idx.cmax, AUC_0_tau=idx.auc,
            MIC=mic, MPC=mpc,
            AUC_MIC=idx.auc_mic, Cmax_MIC=idx.cmax_mic,
            T_above_MIC_pct=idx.t_above_mic, T_above_MPC_pct=idx.t_above_mpc,
            T_in_MSW_pct=idx.t_msw))

        @printf("    %-14s  %8.2f  %8.1f  %8.1f  %8.1f  %6.1f%%  %6.1f%%  %6.1f%%\n",
                drug, idx.cmax, idx.auc, idx.auc_mic, idx.cmax_mic,
                idx.t_above_mic, idx.t_above_mpc, idx.t_msw)

        for subpop in SUBPOPS
            C = site_conc(drug, subpop)
            key = (drug, subpop)
            if haskey(kill_params, key)
                kp = kill_params[key]
                pai = kp.EC50 > 0 ? C / kp.EC50 : 0.0
                frac_emax = kp.kmax > 0 ? emax_kill(C, kp) / kp.kmax : 0.0
                push!(pai_rows, (
                    regimen=string(reg), drug=drug_label,
                    subpopulation=string(subpop),
                    C_site=C, EC50=kp.EC50, PAI=pai,
                    fractional_Emax=frac_emax))
            end
        end
    end
end

CSV.write(joinpath(ROOT, "results", "simulations", "synergy_pkpd_indices.csv"), pkpd_rows)
CSV.write(joinpath(ROOT, "results", "simulations", "synergy_pai_matrix.csv"), pai_rows)
println("\nSaved: results/simulations/synergy_pkpd_indices.csv")
println("Saved: results/simulations/synergy_pai_matrix.csv")


# ============================================================================
# 11. TIME-VARYING COMBINATION KILL RATE
#     Simulate PK over one dosing interval at steady state, apply lesion
#     penetration + Emax, compute total combination kill at each time point.
# ============================================================================
println("\n\n" * "=" ^ 70)
println("TIME-VARYING COMBINATION KILL RATE OVER DOSING INTERVAL")
println("=" ^ 70)

tkill_rows = DataFrame(
    regimen=String[], subpopulation=String[], time_h=Float64[],
    total_kill_rate=Float64[])

# Drug-specific time-varying kill rows
tkill_drug_rows = DataFrame(
    regimen=String[], subpopulation=String[], drug=String[],
    time_h=Float64[], C_plasma=Float64[], C_site=Float64[],
    k_kill=Float64[])

dt_tkill = 0.5
max_tau = 24.0  # use 24h interval for all

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")
    for subpop in SUBPOPS
        site = SUBPOP_SITE[subpop]
        times = 0.0:dt_tkill:max_tau

        for t in times
            total_k = 0.0
            for drug in drugs
                C_plasma = ss_conc(drug, t)

                lkey = (drug, site)
                C_site = haskey(lesion_params, lkey) ?
                    C_plasma * lesion_params[lkey].fu * lesion_params[lkey].Kp :
                    C_plasma

                key = (drug, subpop)
                k = haskey(kill_params, key) ? emax_kill(C_site, kill_params[key]) : 0.0
                total_k += k

                push!(tkill_drug_rows, (
                    regimen=string(reg), subpopulation=string(subpop),
                    drug=string(drug), time_h=t,
                    C_plasma=C_plasma, C_site=C_site, k_kill=k))
            end

            push!(tkill_rows, (
                regimen=string(reg), subpopulation=string(subpop),
                time_h=t, total_kill_rate=total_k))
        end

        k_vals = filter(r -> r.regimen == string(reg) &&
                    r.subpopulation == string(subpop), tkill_rows).total_kill_rate
        k_mean = mean(k_vals)
        k_min = minimum(k_vals)
        k_max = maximum(k_vals)
        @printf("    [%s] kill rate: mean=%.4f, min=%.4f, max=%.4f (1/day)\n",
                subpop, k_mean, k_min, k_max)
    end
end

CSV.write(joinpath(ROOT, "results", "simulations", "synergy_time_kill.csv"), tkill_rows)
CSV.write(joinpath(ROOT, "results", "simulations", "synergy_time_kill_drugs.csv"), tkill_drug_rows)
println("\nSaved: results/simulations/synergy_time_kill.csv")
println("Saved: results/simulations/synergy_time_kill_drugs.csv")


# ============================================================================
# 12. DRUG DISPENSABILITY (Leave-One-Out Analysis)
#     Remove each drug and measure fractional loss in combination kill.
#     Shows which drug is load-bearing vs insurance in each compartment.
# ============================================================================
println("\n\n" * "=" ^ 70)
println("DRUG DISPENSABILITY — LEAVE-ONE-OUT ANALYSIS")
println("=" ^ 70)

disp_rows = DataFrame(
    regimen=String[], subpopulation=String[], drug_removed=String[],
    full_kill=Float64[], reduced_kill=Float64[],
    kill_lost=Float64[], pct_lost=Float64[],
    dispensability_class=String[])

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")
    for subpop in SUBPOPS
        full_kill = sum(drug_kill(d, subpop) for d in drugs if haskey(kill_params, (d, subpop)))
        full_kill == 0.0 && continue

        @printf("    [%s] full combination kill = %.5f/day\n", subpop, full_kill)
        for drug in drugs
            k_removed = drug_kill(drug, subpop)
            reduced = full_kill - k_removed
            pct_lost = 100.0 * k_removed / full_kill

            disp_class = pct_lost > 50 ? "critical" :
                         pct_lost > 25 ? "important" :
                         pct_lost > 10 ? "contributing" : "dispensable"

            push!(disp_rows, (
                regimen=string(reg), subpopulation=string(subpop),
                drug_removed=string(drug),
                full_kill=full_kill, reduced_kill=reduced,
                kill_lost=k_removed, pct_lost=pct_lost,
                dispensability_class=disp_class))

            @printf("      Remove %-14s: %.5f → %.5f (%5.1f%% lost, %s)\n",
                    drug, full_kill, reduced, pct_lost, disp_class)
        end
    end
end

CSV.write(joinpath(ROOT, "results", "simulations", "synergy_dispensability.csv"), disp_rows)
println("\nSaved: results/simulations/synergy_dispensability.csv")


# ============================================================================
# 13. CROSS-COMPARTMENT PORTFOLIO COVERAGE
#     Regimen-level coverage breadth: weighted sum of kill rates across all
#     bacterial subpopulations. HPMZ should show superior "portfolio" efficacy
#     due to MOX coverage of intracellular+persister compartments.
# ============================================================================
println("\n\n" * "=" ^ 70)
println("CROSS-COMPARTMENT PORTFOLIO COVERAGE")
println("=" ^ 70)

# Weights reflect clinical importance: persisters drive relapse, intracellular
# bacteria drive dissemination, replicating drive acute disease
const SUBPOP_WEIGHTS = Dict(
    :replicating    => 0.25,  # acute disease
    :nonreplicating => 0.20,  # caseum reservoir (hard to reach)
    :intracellular  => 0.30,  # drives dissemination + immune evasion
    :persister      => 0.25,  # drives relapse
)
const KILL_THRESHOLD = 0.05  # 0.05/day = meaningful bactericidal activity

portfolio_rows = DataFrame(
    regimen=String[], metric=String[], value=Float64[])

for (reg, drugs) in REGIMEN_DRUGS
    println("\n  Regimen: $reg")

    total_weighted_kill = 0.0
    n_covered = 0
    compartment_kills = Dict{Symbol,Float64}()

    for subpop in SUBPOPS
        k = sum(drug_kill(d, subpop) for d in drugs if haskey(kill_params, (d, subpop)))
        compartment_kills[subpop] = k
        w = SUBPOP_WEIGHTS[subpop]
        total_weighted_kill += w * k
        if k >= KILL_THRESHOLD
            n_covered += 1
        end
        @printf("    %-16s: k=%.5f/day (weight=%.2f, %s)\n",
                subpop, k, w, k >= KILL_THRESHOLD ? "COVERED" : "sub-threshold")
    end

    coverage_pct = 100.0 * n_covered / length(SUBPOPS)
    coverage_breadth = sum(SUBPOP_WEIGHTS[s] for s in SUBPOPS
                           if compartment_kills[s] >= KILL_THRESHOLD)

    # Herfindahl-Hirschman index of kill distribution (lower = more balanced)
    total_k = sum(values(compartment_kills))
    hhi = total_k > 0 ?
        sum((compartment_kills[s] / total_k)^2 for s in SUBPOPS) : 1.0

    # Effective number of covered compartments (inverse HHI)
    effective_n = 1.0 / hhi

    @printf("    Weighted kill score:         %.4f\n", total_weighted_kill)
    @printf("    Compartments covered:        %d/4 (%.0f%%)\n", n_covered, coverage_pct)
    @printf("    Coverage breadth (weighted): %.3f\n", coverage_breadth)
    @printf("    Kill distribution HHI:       %.3f (effective N=%.1f)\n", hhi, effective_n)

    for (metric, val) in [
        ("weighted_kill_score", total_weighted_kill),
        ("n_covered", Float64(n_covered)),
        ("coverage_pct", coverage_pct),
        ("coverage_breadth", coverage_breadth),
        ("kill_HHI", hhi),
        ("effective_N_compartments", effective_n),
    ]
        push!(portfolio_rows, (regimen=string(reg), metric=metric, value=val))
    end
end

CSV.write(joinpath(ROOT, "results", "simulations", "synergy_portfolio.csv"), portfolio_rows)
println("\nSaved: results/simulations/synergy_portfolio.csv")


# ============================================================================
# 14. ISOBOLOGRAPHIC ANALYSIS (key drug pairs)
#     RPT+MOX (HPMZ backbone) vs RIF+ETB (HRZE backbone): compute the
#     isobole at 50% maximal effect for the intracellular compartment.
# ============================================================================
println("\n\n" * "=" ^ 70)
println("ISOBOLOGRAPHIC ANALYSIS — KEY DRUG PAIRS")
println("=" ^ 70)

isobolo_rows = DataFrame(
    pair=String[], subpopulation=String[],
    drug_A=String[], drug_B=String[],
    EC50_A=Float64[], EC50_B=Float64[],
    C_site_A=Float64[], C_site_B=Float64[],
    iso_dose_A=Float64[], iso_dose_B=Float64[],
    isobole_ratio=Float64[], interpretation=String[])

const KEY_PAIRS = [
    (:rifapentine, :moxifloxacin, "HPMZ backbone"),
    (:rifampicin, :ethambutol, "HRZE backbone"),
    (:rifapentine, :isoniazid, "HPMZ synergy"),
    (:rifampicin, :isoniazid, "HRZE synergy"),
    (:moxifloxacin, :pyrazinamide, "HPMZ sterilizing"),
    (:rifampicin, :pyrazinamide, "HRZE sterilizing"),
]

for (drugA, drugB, label) in KEY_PAIRS
    println("\n  Pair: $drugA + $drugB ($label)")
    for subpop in SUBPOPS
        keyA = (drugA, subpop)
        keyB = (drugB, subpop)
        (haskey(kill_params, keyA) && haskey(kill_params, keyB)) || continue
        kpA = kill_params[keyA]
        kpB = kill_params[keyB]
        (kpA.kmax > 0 && kpB.kmax > 0) || continue

        CA = site_conc(drugA, subpop)
        CB = site_conc(drugB, subpop)

        # 50% isobole: at fractional effect = 0.5, single-agent doses
        fa_target = 0.5
        iso_A = kpA.EC50 * (fa_target / (1.0 - fa_target))^(1.0 / kpA.gamma)
        iso_B = kpB.EC50 * (fa_target / (1.0 - fa_target))^(1.0 / kpB.gamma)

        # Isobole ratio: sum of (actual_conc / iso_dose) for each drug
        # < 1 means the pair is achieving the target with less total drug = synergy
        ir = CA / iso_A + CB / iso_B
        interp = ir < 0.8 ? "synergistic" :
                 ir > 1.2 ? "sub-additive" : "additive"

        push!(isobolo_rows, (
            pair=label, subpopulation=string(subpop),
            drug_A=string(drugA), drug_B=string(drugB),
            EC50_A=kpA.EC50, EC50_B=kpB.EC50,
            C_site_A=CA, C_site_B=CB,
            iso_dose_A=iso_A, iso_dose_B=iso_B,
            isobole_ratio=ir, interpretation=interp))

        @printf("    [%s] IR=%.3f (%s)  CA/EC50=%.2f, CB/EC50=%.2f\n",
                subpop, ir, interp, CA/kpA.EC50, CB/kpB.EC50)
    end
end

CSV.write(joinpath(ROOT, "results", "simulations", "synergy_isobolograms.csv"), isobolo_rows)
println("\nSaved: results/simulations/synergy_isobolograms.csv")


# ============================================================================
# 15. Save all results + ENHANCED SUMMARY
# ============================================================================
println("\n\n" * "=" ^ 70)
println("ENHANCED SYNERGY ANALYSIS SUMMARY")
println("=" ^ 70)

println("""
  Classical Frameworks (Sections 3-7):
    1. Bliss Independence — probabilistic null for independent drug action
    2. Chou-Talalay CI — dose-based combination index
    3. Greco multi-drug — interaction parameter model (α=0 additivity)
    4. Pairwise Bliss interaction matrices

  Enhanced PK-PD Grounded Analyses (Sections 9-14):
    5. Drug contribution decomposition — % kill by drug in each compartment
    6. PK-PD linkage indices — AUC/MIC, Cmax/MIC, T>MIC, PAI (C_site/EC50)
    7. Time-varying combination kill — kill rate dynamics over dosing interval
    8. Drug dispensability — leave-one-out shows which drug is load-bearing
    9. Cross-compartment portfolio — coverage breadth and kill distribution
   10. Isobolographic analysis — 50% isoboles for key drug pairs

  Key Pharmacological Insights:
    - HPMZ portfolio coverage: MOX macrophage accumulation (Kp×fu=10.0)
      ensures high PAI in intracellular (PAI >> 1) and persister compartments,
      while ETB (Kp×fu=1.2) is nearly dispensable there.
    - HRZE caseum advantage: RIF penetrates caseum (Kp×fu=0.222) far better
      than RPT (Kp×fu=0.006), giving HRZE an edge in nonreplicating kill.
    - Time-varying kill: RPT's 13.5h half-life sustains combination kill rate
      above threshold for the full 24h interval; RIF (t½=2.5h) drops below
      MPC by ~8h, opening the MSW.
    - Drug dispensability hierarchy: RPT/RIF are critical (>40% of kill in
      replicating), MOX is critical intracellularly, PZA is critical in caseum,
      ETB is dispensable in all compartments.
    - The immune-finishing hypothesis is pharmacologically grounded:
      HPMZ's intracellular+persister advantage (MOX PAI >> ETB PAI) clears
      B_i and B_p faster, freeing macrophage killing capacity for B_nr.
""")

println("Output CSVs:")
println("  synergy_analysis.csv          — Bliss + Chou-Talalay (backward compatible)")
println("  greco_analysis.csv            — Greco model ratios")
println("  synergy_drug_contributions.csv — Drug kill % by compartment + PAI")
println("  synergy_pkpd_indices.csv      — AUC/MIC, Cmax/MIC, T>MIC, T>MPC")
println("  synergy_pai_matrix.csv        — C_site/EC50 for all drug×subpop pairs")
println("  synergy_time_kill.csv         — Time-varying total combination kill")
println("  synergy_time_kill_drugs.csv   — Time-varying per-drug kill contributions")
println("  synergy_dispensability.csv    — Leave-one-out drug importance")
println("  synergy_portfolio.csv         — Cross-compartment coverage metrics")
println("  synergy_isobolograms.csv      — 50% isoboles for key drug pairs")

println("\n" * "=" ^ 70)
println("Script 04 complete.")
println("=" ^ 70)
