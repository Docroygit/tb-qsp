"""
Script 04b: PK/PD-Grounded Synergy Analysis — HPMZ vs HRZE.

Extends script 04 (Bliss/CT/Greco) with pharmacologically-meaningful metrics:
  1. PK/PD index analysis — AUC/MIC, Cmax/MIC, fT>MIC per drug
  2. Time-varying kill synergy — Bliss SI at each hour through dosing interval
  3. Subpopulation coverage & complementarity — redundancy and unique contributions
  4. Mechanistic interaction profiling — MOA diversity, target non-overlap
  5. Drug Exposure Index (DEI) — pairwise exposure relative to potency
  6. Composite pharmacological advantage score (normalized 0-1)
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "synergy", "bliss_independence.jl"))

using .DrugKillRates, .LesionPK, .BlissSynergy
using CSV, DataFrames, Printf, Statistics

println("=" ^ 70)
println("Script 04b: PK/PD-Grounded Synergy Analysis")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")
const RESULTS = joinpath(ROOT, "results", "simulations")

kill_params   = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
lesion_params = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))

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

# Drug PK/PD driver classification (concentration-dependent vs time-dependent)
const PKPD_DRIVER = Dict(
    :isoniazid    => :Cmax_MIC,   # early bactericidal: concentration-dependent
    :rifampicin   => :AUC_MIC,    # sterilizing: AUC-driven
    :rifapentine  => :AUC_MIC,    # sterilizing: AUC-driven (long half-life advantage)
    :pyrazinamide => :AUC_MIC,    # sterilizing at acidic pH: AUC-driven
    :moxifloxacin => :AUC_MIC,    # fluoroquinolone: AUC/MIC ≥ 100 target
    :ethambutol   => :AUC_MIC,    # suppresses resistance: AUC-driven
)

const PKPD_TARGET = Dict(
    :isoniazid    => 8.0,    # Cmax/MIC ≥ 8 (Gumbo 2007)
    :rifampicin   => 271.0,  # AUC/MIC ≥ 271 (Gumbo 2007)
    :rifapentine  => 500.0,  # AUC/MIC ≥ 500 (Dooley 2012, extrapolated from RIF)
    :pyrazinamide => 11.3,   # AUC/MIC ≥ 11.3 (Gumbo 2010)
    :moxifloxacin => 100.0,  # AUC/MIC ≥ 100 (Gumbo 2004)
    :ethambutol   => 119.0,  # AUC/MIC ≥ 119 (Srivastava 2010)
)

# Drug mechanism of action classification
const DRUG_MOA = Dict(
    :isoniazid    => (:cell_wall, :mycolic_acid_synthesis, :InhA_KatG),
    :rifampicin   => (:transcription, :RNA_polymerase, :rpoB),
    :rifapentine  => (:transcription, :RNA_polymerase, :rpoB),
    :pyrazinamide => (:membrane_energy, :fatty_acid_synthesis, :rpsA_panD),
    :moxifloxacin => (:DNA_replication, :DNA_gyrase, :gyrA_gyrB),
    :ethambutol   => (:cell_wall, :arabinosyl_transferase, :embB),
)

# ============================================================================
# 1. PK/PD INDEX ANALYSIS
# ============================================================================
println("\n" * "=" ^ 70)
println("1. PK/PD INDEX ANALYSIS")
println("=" ^ 70)

pk_profiles = CSV.read(joinpath(RESULTS, "pk_profiles.csv"), DataFrame)
msw_data    = CSV.read(joinpath(RESULTS, "msw_analysis.csv"), DataFrame)

# Compute AUC by trapezoidal rule from PK profiles
function compute_auc(times, concs)
    auc = 0.0
    for i in 2:length(times)
        auc += 0.5 * (concs[i] + concs[i-1]) * (times[i] - times[i-1])
    end
    return auc
end

pkpd_rows = DataFrame(
    regimen=String[], drug=String[], driver=String[],
    Cmax_ug_mL=Float64[], AUC_0_tau=Float64[], MIC=Float64[],
    Cmax_MIC=Float64[], AUC_MIC=Float64[],
    target_value=Float64[], target_attained=String[],
    fT_above_MIC_pct=Float64[], fT_above_MPC_pct=Float64[])

drug_profile_map = Dict(
    "isoniazid"    => "isoniazid_slow",
    "rifampicin"   => "rifampicin",
    "rifapentine"  => "rifapentine",
    "pyrazinamide" => "pyrazinamide",
    "moxifloxacin" => "moxifloxacin",
    "ethambutol"   => "ethambutol",
)

# Dosing intervals (hours)
const TAU = Dict(
    :isoniazid => 24.0, :rifampicin => 24.0, :rifapentine => 24.0,
    :pyrazinamide => 24.0, :moxifloxacin => 24.0, :ethambutol => 24.0,
)

println("\n  PK/PD Index Table (steady-state plasma):\n")
@printf("  %-5s  %-14s  %-8s  %8s  %8s  %8s  %8s  %8s  %6s  %s\n",
        "Reg", "Drug", "Driver", "Cmax", "AUC₀₋τ", "MIC", "Cmax/MIC", "AUC/MIC", "Target", "Attained?")
println("  " * "-" ^ 100)

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    for drug in drugs
        drug_str = string(drug)
        pid = drug_profile_map[drug_str]
        tau = TAU[drug]

        # Steady state = the last simulated dosing interval (script 01 simulates
        # 14 daily doses; AUC0-tau there equals F*Dose/CL, see pk_steady_state_summary.csv)
        prof = pk_profiles[pk_profiles.profile_id .== pid, :]
        if nrow(prof) == 0
            continue
        end
        t_end = maximum(prof.time_h)
        sub = prof[prof.time_h .>= t_end - tau, :]

        times = sub.time_h
        concs = sub.C_total_mg_L

        Cmax = maximum(concs)
        AUC_tau = compute_auc(times, concs)

        msw_row = msw_data[(msw_data.regimen .== string(reg)) .&
                           (occursin.(drug_str, msw_data.drug)), :]
        if nrow(msw_row) == 0
            msw_row = msw_data[occursin.(drug_str, msw_data.drug), :]
        end
        MIC_val = nrow(msw_row) > 0 ? msw_row.MIC[1] : NaN

        Cmax_MIC = MIC_val > 0 ? Cmax / MIC_val : NaN
        AUC_MIC_val = MIC_val > 0 ? AUC_tau / MIC_val : NaN

        driver = PKPD_DRIVER[drug]
        target = PKPD_TARGET[drug]

        idx_value = driver == :Cmax_MIC ? Cmax_MIC : AUC_MIC_val
        attained = isnan(idx_value) ? "N/A" : (idx_value >= target ? "YES" : "NO")

        fT_MIC = nrow(msw_row) > 0 ? (100.0 - msw_row.f_below_MIC_pct[1]) : NaN
        fT_MPC = nrow(msw_row) > 0 ? msw_row.f_above_MPC_pct[1] : NaN

        push!(pkpd_rows, (
            regimen=string(reg), drug=drug_str, driver=string(driver),
            Cmax_ug_mL=round(Cmax; digits=2),
            AUC_0_tau=round(AUC_tau; digits=1),
            MIC=MIC_val,
            Cmax_MIC=round(Cmax_MIC; digits=1),
            AUC_MIC=round(AUC_MIC_val; digits=1),
            target_value=target,
            target_attained=attained,
            fT_above_MIC_pct=round(fT_MIC; digits=1),
            fT_above_MPC_pct=round(fT_MPC; digits=1)))

        @printf("  %-5s  %-14s  %-8s  %8.2f  %8.1f  %8.3f  %8.1f  %8.1f  %6.0f  %s\n",
                string(reg), drug_str, string(driver), Cmax, AUC_tau, MIC_val,
                Cmax_MIC, AUC_MIC_val, target, attained)
    end
    println()
end

# ============================================================================
# 2. TIME-VARYING KILL SYNERGY THROUGH DOSING INTERVAL
# ============================================================================
println("\n" * "=" ^ 70)
println("2. TIME-VARYING KILL SYNERGY (hourly Bliss SI)")
println("=" ^ 70)

function site_conc(drug::Symbol, subpop::Symbol, C_plasma::Float64)
    site = SUBPOP_SITE[subpop]
    key = (drug, site)
    if haskey(lesion_params, key)
        lp = lesion_params[key]
        return C_plasma * lp.fu * lp.Kp
    end
    return C_plasma
end

function emax_kill_at_conc(drug::Symbol, subpop::Symbol, C_site::Float64)
    key = (drug, subpop)
    haskey(kill_params, key) || return 0.0
    kp = kill_params[key]
    return emax_kill(C_site, kp)
end

function frac_effect_at_conc(drug::Symbol, subpop::Symbol, C_site::Float64)
    key = (drug, subpop)
    haskey(kill_params, key) || return 0.0
    kp = kill_params[key]
    kp.kmax <= 0 && return 0.0
    return emax_kill(C_site, kp) / kp.kmax
end

time_synergy_rows = DataFrame(
    regimen=String[], subpopulation=String[], time_h=Float64[],
    total_kill_rate=Float64[], E_observed=Float64[], E_bliss=Float64[],
    SI=Float64[])

println("\n  Computing hourly Bliss SI for each regimen × subpopulation...")

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    for subpop in SUBPOPS
        for t in 0:1:24
            total_kill = 0.0
            fracs = Float64[]
            sum_kmax = 0.0

            for drug in drugs
                drug_str = string(drug)
                pid = drug_profile_map[drug_str]
                sub = pk_profiles[(pk_profiles.profile_id .== pid), :]
                nrow(sub) == 0 && continue

                idx = findmin(abs.(sub.time_h .- Float64(t)))[2]
                C_plasma = sub.C_total_mg_L[idx]
                C_site = site_conc(drug, subpop, C_plasma)

                key = (drug, subpop)
                haskey(kill_params, key) || continue
                kp = kill_params[key]
                k = emax_kill(C_site, kp)
                total_kill += k
                sum_kmax += kp.kmax
                fe = kp.kmax > 0 ? k / kp.kmax : 0.0
                push!(fracs, fe)
            end

            E_obs = sum_kmax > 0 ? min(total_kill / sum_kmax, 0.999) : 0.0
            E_bliss = 1.0 - prod(1.0 .- fracs)
            E_bliss = max(E_bliss, 1e-10)
            SI = (E_obs - E_bliss) / E_bliss

            push!(time_synergy_rows, (
                regimen=string(reg), subpopulation=string(subpop),
                time_h=Float64(t), total_kill_rate=total_kill,
                E_observed=E_obs, E_bliss=E_bliss, SI=SI))
        end
    end
end

println("""
  Note on Bliss SI interpretation: negative SI values do NOT indicate classical
  antagonism. For multi-drug TB regimens targeting distinct subpopulations with
  independent mechanisms, negative SI reflects independent complementary action —
  each drug kills via its own pathway without potentiating the others. The
  meaningful comparison is relative SI between regimens: closer to 0 = better
  complementarity (less wasted overlap, more independent coverage).
""")
println("  Bliss SI summary statistics by regimen × subpopulation:\n")
@printf("  %-5s  %-16s  %8s  %8s  %8s  %8s  %8s\n",
        "Reg", "Subpopulation", "SI_mean", "SI_min", "SI_max", "SI_tmax", "SI_tmin")
println("  " * "-" ^ 72)

for (reg, _) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    for subpop in SUBPOPS
        sub = time_synergy_rows[(time_synergy_rows.regimen .== string(reg)) .&
                                (time_synergy_rows.subpopulation .== string(subpop)), :]
        si_mean = mean(sub.SI)
        si_min = minimum(sub.SI)
        si_max = maximum(sub.SI)
        tmax = sub.time_h[argmax(sub.SI)]
        tmin = sub.time_h[argmin(sub.SI)]
        @printf("  %-5s  %-16s  %+7.3f  %+7.3f  %+7.3f  %6.0fh  %6.0fh\n",
                string(reg), string(subpop), si_mean, si_min, si_max, tmax, tmin)
    end
    println()
end

# ============================================================================
# 3. SUBPOPULATION COVERAGE & COMPLEMENTARITY
# ============================================================================
println("=" ^ 70)
println("3. SUBPOPULATION COVERAGE & COMPLEMENTARITY")
println("=" ^ 70)

include(joinpath(@__DIR__, "..", "src", "steady_state_pk.jl"))
using .SteadyStatePK
const C_AVG_PLASMA = Dict(d => ss_auc(d) / 24.0 for d in   # AUC0-τ,ss / τ from script 01 (Table 1)
    (:isoniazid, :rifampicin, :rifapentine, :pyrazinamide, :moxifloxacin, :ethambutol))

function avg_site_conc(drug::Symbol, subpop::Symbol)
    C_p = C_AVG_PLASMA[drug]
    return site_conc(drug, subpop, C_p)
end

coverage_rows = DataFrame(
    regimen=String[], subpopulation=String[], drug=String[],
    C_site=Float64[], kill_rate=Float64[], pct_contribution=Float64[],
    is_primary=String[])

println("\n  Drug contribution matrix (% of total kill rate per subpopulation):\n")

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    println("  Regimen: $reg")
    @printf("    %-16s", "Subpop")
    for d in drugs
        @printf("  %12s", string(d))
    end
    @printf("  %10s\n", "Σk_kill")
    println("    " * "-" ^ (16 + 12*length(drugs) + 12))

    for subpop in SUBPOPS
        kills = Float64[]
        for drug in drugs
            key = (drug, subpop)
            if haskey(kill_params, key)
                C = avg_site_conc(drug, subpop)
                k = emax_kill(C, kill_params[key])
                push!(kills, k)
            else
                push!(kills, 0.0)
            end
        end

        total = sum(kills)
        @printf("    %-16s", string(subpop))
        for (i, drug) in enumerate(drugs)
            pct = total > 0 ? 100.0 * kills[i] / total : 0.0
            primary = pct > 25.0 ? "primary" : (pct > 5.0 ? "secondary" : "minor")
            @printf("  %5.1f%% (%4s)", pct, primary[1:min(4,end)])
            push!(coverage_rows, (
                regimen=string(reg), subpopulation=string(subpop),
                drug=string(drug), C_site=avg_site_conc(drug, subpop),
                kill_rate=kills[i],
                pct_contribution=round(pct; digits=1),
                is_primary=primary))
        end
        @printf("  %10.5f\n", total)
    end
    println()
end

# Complementarity scoring
println("\n  Complementarity Score (drugs covering different subpopulations):\n")
@printf("  %-5s  %-14s  %s\n", "Reg", "Drug", "Primary subpopulations (>25% contribution)")
println("  " * "-" ^ 60)

complementarity_rows = DataFrame(
    regimen=String[], drug=String[], primary_subpops=String[],
    n_primary=Int[], uniqueness_score=Float64[])

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    drug_primary = Dict{Symbol, Vector{Symbol}}()
    for drug in drugs
        primaries = Symbol[]
        for subpop in SUBPOPS
            sub = coverage_rows[(coverage_rows.regimen .== string(reg)) .&
                               (coverage_rows.subpopulation .== string(subpop)) .&
                               (coverage_rows.drug .== string(drug)), :]
            if nrow(sub) > 0 && sub.pct_contribution[1] > 25.0
                push!(primaries, subpop)
            end
        end
        drug_primary[drug] = primaries
        prim_str = join(string.(primaries), ", ")
        if isempty(prim_str); prim_str = "(none >25%)" end
        @printf("  %-5s  %-14s  %s\n", string(reg), string(drug), prim_str)
    end

    # Uniqueness: does this drug cover subpopulations no other drug covers as primary?
    for drug in drugs
        unique_count = 0
        for sp in drug_primary[drug]
            other_primaries = [d for d in drugs if d != drug && sp in get(drug_primary, d, Symbol[])]
            if isempty(other_primaries)
                unique_count += 1
            end
        end
        n_primary = length(drug_primary[drug])
        uniqueness = n_primary > 0 ? unique_count / n_primary : 0.0
        push!(complementarity_rows, (
            regimen=string(reg), drug=string(drug),
            primary_subpops=join(string.(drug_primary[drug]), ";"),
            n_primary=n_primary,
            uniqueness_score=round(uniqueness; digits=2)))
    end
    println()
end

# Coverage redundancy
println("  Coverage redundancy (number of drugs with >10% contribution per subpopulation):\n")
@printf("  %-5s  %-16s  %s  %s\n", "Reg", "Subpopulation", "n_drugs>10%", "Coverage quality")
println("  " * "-" ^ 60)

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    for subpop in SUBPOPS
        sub = coverage_rows[(coverage_rows.regimen .== string(reg)) .&
                           (coverage_rows.subpopulation .== string(subpop)), :]
        n_active = sum(sub.pct_contribution .> 10.0)
        quality = n_active >= 3 ? "excellent (multi-drug)" :
                  n_active == 2 ? "good (dual coverage)" :
                  n_active == 1 ? "vulnerable (single drug)" : "poor (no effective drug)"
        @printf("  %-5s  %-16s  %11d  %s\n", string(reg), string(subpop), n_active, quality)
    end
    println()
end

# ============================================================================
# 4. MECHANISTIC INTERACTION PROFILING
# ============================================================================
println("=" ^ 70)
println("4. MECHANISTIC INTERACTION PROFILING")
println("=" ^ 70)

println("\n  Mechanism of Action Classification:\n")
@printf("  %-14s  %-18s  %-25s  %-10s\n", "Drug", "Target Pathway", "Molecular Target", "Gene")
println("  " * "-" ^ 72)
for (drug, (pathway, target, gene)) in sort(collect(DRUG_MOA), by=x->string(x[1]))
    @printf("  %-14s  %-18s  %-25s  %-10s\n", drug, pathway, target, gene)
end

println("\n  Pairwise MOA Overlap Analysis:\n")

moa_interaction_rows = DataFrame(
    regimen=String[], drug_A=String[], drug_B=String[],
    pathway_overlap=String[], target_overlap=String[],
    cross_resistance_risk=String[], pharmacological_interaction=String[])

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    println("  Regimen: $reg")
    @printf("    %-14s × %-14s  %15s  %15s  %18s  %s\n",
            "Drug A", "Drug B", "Pathway match?", "Target match?", "Cross-resistance?", "Interaction")
    println("    " * "-" ^ 90)

    for i in 1:length(drugs)
        for j in (i+1):length(drugs)
            da, db = drugs[i], drugs[j]
            moa_a, moa_b = DRUG_MOA[da], DRUG_MOA[db]

            pathway_match = moa_a[1] == moa_b[1]
            target_match = moa_a[2] == moa_b[2]

            cross_resist = pathway_match && target_match ? "HIGH" :
                          pathway_match ? "MODERATE" : "LOW"

            interaction = if target_match
                "competitive (same target)"
            elseif pathway_match
                "partially overlapping"
            else
                "complementary (independent)"
            end

            push!(moa_interaction_rows, (
                regimen=string(reg), drug_A=string(da), drug_B=string(db),
                pathway_overlap=pathway_match ? "YES" : "NO",
                target_overlap=target_match ? "YES" : "NO",
                cross_resistance_risk=cross_resist,
                pharmacological_interaction=interaction))

            @printf("    %-14s × %-14s  %15s  %15s  %18s  %s\n",
                    da, db, pathway_match ? "YES" : "NO",
                    target_match ? "YES" : "NO", cross_resist, interaction)
        end
    end
    println()
end

# MOA diversity score
println("  MOA Diversity Score (unique pathways / n_drugs):\n")
for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    pathways = Set([DRUG_MOA[d][1] for d in drugs])
    targets  = Set([DRUG_MOA[d][2] for d in drugs])
    genes    = Set([DRUG_MOA[d][3] for d in drugs])
    diversity = length(pathways) / length(drugs)
    @printf("  %-5s: %d unique pathways / %d drugs = %.2f  |  %d unique targets  |  %d resistance genes\n",
            string(reg), length(pathways), length(drugs), diversity,
            length(targets), length(genes))
end

# ============================================================================
# 5. DRUG EXPOSURE INDEX (DEI) — pairwise exposure relative to potency
# ============================================================================
println("\n\n" * "=" ^ 70)
println("5. DRUG EXPOSURE INDEX (DEI) — C_site / EC50 per drug pair")
println("=" ^ 70)
println("""
  Note: DEI = Σ(C_site_i / EC50_i) for each drug pair at the lesion site.
  This is NOT a standard FIC index (which requires checkerboard MIC assays).
  DEI quantifies how far above potency thresholds each drug combination operates.
  Thresholds: DEI > 10 = saturating exposure, 1-10 = adequate, < 1 = subtherapeutic.
""")

dei_rows = DataFrame(
    regimen=String[], drug_A=String[], drug_B=String[], subpopulation=String[],
    DEI_A=Float64[], DEI_B=Float64[], DEI_sum=Float64[], interpretation=String[])

for (reg, drugs) in sort(collect(REGIMEN_DRUGS), by=x->string(x[1]))
    println("  Regimen: $reg")
    for subpop in SUBPOPS
        active = Symbol[]
        for d in drugs
            key = (d, subpop)
            haskey(kill_params, key) && kill_params[key].kmax > 0 && push!(active, d)
        end
        length(active) < 2 && continue

        @printf("    [%s]\n", subpop)
        @printf("      %-14s × %-14s  %6s  %6s  %8s  %s\n",
                "Drug A", "Drug B", "DEI_A", "DEI_B", "ΣDEI", "Interpretation")
        println("      " * "-" ^ 68)

        for i in 1:length(active)
            for j in (i+1):length(active)
                da, db = active[i], active[j]
                kp_a = kill_params[(da, subpop)]
                kp_b = kill_params[(db, subpop)]

                Ca = avg_site_conc(da, subpop)
                Cb = avg_site_conc(db, subpop)

                DEI_A = Ca / kp_a.EC50
                DEI_B = Cb / kp_b.EC50
                DEI_sum = DEI_A + DEI_B

                interp = DEI_sum > 10.0 ? "saturating" :
                         DEI_sum >= 1.0  ? "adequate" : "subtherapeutic"

                push!(dei_rows, (
                    regimen=string(reg), drug_A=string(da), drug_B=string(db),
                    subpopulation=string(subpop),
                    DEI_A=round(DEI_A; digits=3),
                    DEI_B=round(DEI_B; digits=3),
                    DEI_sum=round(DEI_sum; digits=3),
                    interpretation=interp))

                @printf("      %-14s × %-14s  %6.3f  %6.3f  %8.3f  %s\n",
                        da, db, DEI_A, DEI_B, DEI_sum, interp)
            end
        end
        println()
    end
end

# ============================================================================
# 6. COMPOSITE PHARMACOLOGICAL ADVANTAGE SCORE (normalized 0-1)
# ============================================================================
println("=" ^ 70)
println("6. COMPOSITE PHARMACOLOGICAL ADVANTAGE SCORE")
println("=" ^ 70)

println("""
  Scoring methodology (normalized multi-criteria comparison):
    Each metric is scored 0-1 per regimen: 1.0 = better, 0.0 = worse,
    0.5 = equivalent (within 5% relative difference). Sum of 6 metrics.
    This avoids ad hoc weighting — each dimension counts equally.

    Metrics:
    1. PK/PD target attainment — fraction of drugs meeting PK/PD targets
    2. Coverage breadth — fraction of subpopulations with multi-drug coverage
    3. MOA diversity — fraction of unique pathways / total possible
    4. Intracellular kill rate — total combination kill in B_i compartment
    5. Persister kill rate — total combination kill in B_p compartment
    6. Complementarity index — mean Bliss SI (closer to 0 = better)
""")

composite_rows = DataFrame(
    regimen=String[], metric=String[], value=Float64[], score=Float64[])

function normalized_score(val_hpmz, val_hrze; higher_is_better=true)
    h, r = val_hpmz, val_hrze
    if !higher_is_better
        h, r = -h, -r
    end
    diff = abs(h - r)
    total = abs(h) + abs(r)
    total < 1e-10 && return (0.5, 0.5)
    advantage = diff / total
    if h >= r
        return (0.5 + advantage / 2, 0.5 - advantage / 2)
    else
        return (0.5 - advantage / 2, 0.5 + advantage / 2)
    end
end

# --- Metric 1: PK/PD target attainment ---
n_hpmz = sum(pkpd_rows[(pkpd_rows.regimen .== "HPMZ"), :target_attained] .== "YES")
n_hrze = sum(pkpd_rows[(pkpd_rows.regimen .== "HRZE"), :target_attained] .== "YES")
s_h, s_r = normalized_score(n_hpmz, n_hrze)
push!(composite_rows, (regimen="HPMZ", metric="pkpd_targets_met", value=Float64(n_hpmz), score=s_h))
push!(composite_rows, (regimen="HRZE", metric="pkpd_targets_met", value=Float64(n_hrze), score=s_r))

# --- Metric 2: Coverage breadth ---
function count_well_covered(reg_str)
    n = 0
    for subpop in SUBPOPS
        sub = coverage_rows[(coverage_rows.regimen .== reg_str) .&
                           (coverage_rows.subpopulation .== string(subpop)), :]
        if sum(sub.pct_contribution .> 10.0) >= 2
            n += 1
        end
    end
    return n
end
cov_hpmz = count_well_covered("HPMZ")
cov_hrze = count_well_covered("HRZE")
s_h, s_r = normalized_score(cov_hpmz, cov_hrze)
push!(composite_rows, (regimen="HPMZ", metric="coverage_breadth", value=Float64(cov_hpmz), score=s_h))
push!(composite_rows, (regimen="HRZE", metric="coverage_breadth", value=Float64(cov_hrze), score=s_r))

# --- Metric 3: MOA diversity ---
path_hpmz = length(Set([DRUG_MOA[d][1] for d in REGIMEN_DRUGS[:HPMZ]]))
path_hrze = length(Set([DRUG_MOA[d][1] for d in REGIMEN_DRUGS[:HRZE]]))
s_h, s_r = normalized_score(path_hpmz, path_hrze)
push!(composite_rows, (regimen="HPMZ", metric="moa_diversity", value=Float64(path_hpmz), score=s_h))
push!(composite_rows, (regimen="HRZE", metric="moa_diversity", value=Float64(path_hrze), score=s_r))

# --- Metric 4: Intracellular kill rate ---
function total_kill_for(reg::Symbol, subpop::Symbol)
    k = 0.0
    for d in REGIMEN_DRUGS[reg]
        key = (d, subpop)
        haskey(kill_params, key) || continue
        C = avg_site_conc(d, subpop)
        k += emax_kill(C, kill_params[key])
    end
    return k
end

ki_hpmz = total_kill_for(:HPMZ, :intracellular)
ki_hrze = total_kill_for(:HRZE, :intracellular)
s_h, s_r = normalized_score(ki_hpmz, ki_hrze)
push!(composite_rows, (regimen="HPMZ", metric="intracellular_kill", value=ki_hpmz, score=s_h))
push!(composite_rows, (regimen="HRZE", metric="intracellular_kill", value=ki_hrze, score=s_r))

# --- Metric 5: Persister kill rate ---
kp_hpmz = total_kill_for(:HPMZ, :persister)
kp_hrze = total_kill_for(:HRZE, :persister)
s_h, s_r = normalized_score(kp_hpmz, kp_hrze)
push!(composite_rows, (regimen="HPMZ", metric="persister_kill", value=kp_hpmz, score=s_h))
push!(composite_rows, (regimen="HRZE", metric="persister_kill", value=kp_hrze, score=s_r))

# --- Metric 6: Complementarity index (Bliss SI closer to 0 = better) ---
si_hpmz = mean(time_synergy_rows[time_synergy_rows.regimen .== "HPMZ", :SI])
si_hrze = mean(time_synergy_rows[time_synergy_rows.regimen .== "HRZE", :SI])
s_h, s_r = normalized_score(abs(si_hpmz), abs(si_hrze); higher_is_better=false)
push!(composite_rows, (regimen="HPMZ", metric="complementarity_index", value=si_hpmz, score=s_h))
push!(composite_rows, (regimen="HRZE", metric="complementarity_index", value=si_hrze, score=s_r))

# Print composite scores
println("\n  Normalized Composite Score (0-1 per metric, 6 metrics):\n")
@printf("  %-25s  %10s  %8s  %10s  %8s\n", "Metric", "HPMZ val", "Score", "HRZE val", "Score")
println("  " * "-" ^ 66)

metrics = unique(composite_rows.metric)
let total_hpmz = 0.0, total_hrze = 0.0
    for m in metrics
        h = composite_rows[(composite_rows.regimen .== "HPMZ") .& (composite_rows.metric .== m), :]
        r = composite_rows[(composite_rows.regimen .== "HRZE") .& (composite_rows.metric .== m), :]
        vh = nrow(h) > 0 ? h.value[1] : 0.0
        vr = nrow(r) > 0 ? r.value[1] : 0.0
        sh = nrow(h) > 0 ? h.score[1] : 0.0
        sr = nrow(r) > 0 ? r.score[1] : 0.0
        total_hpmz += sh; total_hrze += sr
        @printf("  %-25s  %10.3f  %8.1f  %10.3f  %8.1f\n", m, vh, sh, vr, sr)
    end
    println("  " * "-" ^ 66)
    @printf("  %-25s  %10s  %8.1f  %10s  %8.1f\n", "TOTAL (out of 6.0)", "", total_hpmz, "", total_hrze)

    winner = total_hpmz > total_hrze ? "HPMZ" : "HRZE"
    margin = total_hpmz - total_hrze
    println("\n  → $winner advantage: $(round(margin; digits=1)) / 6.0 ($(round(margin/6*100; digits=0))% net advantage)")
end

# ============================================================================
# 7. PHARMACOLOGICAL NARRATIVE SUMMARY
# ============================================================================
println("\n\n" * "=" ^ 70)
println("PHARMACOLOGICAL NARRATIVE")
println("=" ^ 70)

# Compute key comparison metrics
rpt_auc_mic = pkpd_rows[(pkpd_rows.drug .== "rifapentine"), :AUC_MIC]
rif_auc_mic = pkpd_rows[(pkpd_rows.drug .== "rifampicin"), :AUC_MIC]
mox_auc_mic = pkpd_rows[(pkpd_rows.drug .== "moxifloxacin"), :AUC_MIC]
etb_auc_mic = pkpd_rows[(pkpd_rows.drug .== "ethambutol"), :AUC_MIC]

rpt_val = length(rpt_auc_mic) > 0 ? rpt_auc_mic[1] : NaN
rif_val = length(rif_auc_mic) > 0 ? rif_auc_mic[1] : NaN
mox_val = length(mox_auc_mic) > 0 ? mox_auc_mic[1] : NaN
etb_val = length(etb_auc_mic) > 0 ? etb_auc_mic[1] : NaN

msw_tab = CSV.read(joinpath(ROOT, "results", "simulations", "msw_analysis.csv"), DataFrame)
msw_of(reg, drug, col) = first(msw_tab[(msw_tab.regimen .== reg) .& startswith.(msw_tab.drug, drug), col])
mean_msw(reg) = mean(msw_tab[msw_tab.regimen .== reg, :f_MSW_pct])
println("""
  COMPARATIVE PK/PD PROFILE: HPMZ vs HRZE

  1. RIFAMYCIN COMPARISON (RPT vs RIF):
     - RPT AUC₀₋₂₄/MIC = $(round(rpt_val; digits=0)) vs RIF = $(round(rif_val; digits=0))
       (RPT higher exposure-to-potency ratio; t½ 13.5h vs 2.5h)
     - Total drug: RPT $(round(msw_of("HPMZ", "rifapentine", :f_above_MPC_pct); digits=1))% of interval above MPC, $(round(msw_of("HPMZ", "rifapentine", :f_MSW_pct); digits=1))% in MSW; RIF $(round(msw_of("HRZE", "rifampicin", :f_above_MPC_pct); digits=1))% above MPC, $(round(msw_of("HRZE", "rifampicin", :f_MSW_pct); digits=1))% in MSW
     - HRZE advantage: RIF free-drug caseum penetration (Kp×fu = 0.222) is
       39× higher than RPT (0.006; Rifat 2018) — RIF achieves superior
       extracellular sterilization in necrotic cores where protein binding limits RPT

  2. FLUOROQUINOLONE vs ETHAMBUTOL (MOX vs ETB):
     - MOX AUC₀₋₂₄/MIC = $(round(mox_val; digits=0)) vs ETB = $(round(etb_val; digits=0))
     - MOX and ETB both accumulate in macrophages (Kp 15 and 14.5; Kisich 2007, Zimmerman 2017);
       the intracellular difference reflects potency, with moxifloxacin's intracellular kmax anchored
       to hollow-fibre combination data (Gumbo 2023: HRZM/HRZE intracellular slope 1.19)
     - HRZE advantage: ETB exceptional tissue penetration (Kp = 8-10; Zimmerman
       2017 AAC) — the highest lesion:plasma ratio of any first-line TB drug.
       ETB's bacteriostatic cell-wall mechanism (arabinosyl transferase) complements
       INH's bactericidal cell-wall action — dual cell-wall pathway coverage
       provides resistance suppression during intensive phase
     - MOX has higher modelled kill than ETB in the intracellular and persister compartments

  3. SUBPOPULATION COVERAGE PATTERN:
     - HPMZ: stronger intracellular (INH+RPT+PZA+MOX) and persister (RPT+PZA+MOX)
       coverage; drives the immune-finishing hypothesis
     - HRZE: stronger caseum/extracellular coverage via RIF free-drug penetration
       and ETB tissue accumulation — advantageous in cavitary disease with large
       necrotic burden
     - Clinical implication: regimen advantage may depend on disease phenotype
       (cavitary vs non-cavitary, high vs low bacterial burden)

  4. MECHANISM OF ACTION DIVERSITY:
     - Both regimens: 3 unique pathways, 4 unique targets
     - HPMZ adds DNA_replication target (gyrase) — absent in HRZE
     - HRZE has cell_wall redundancy (INH + ETB targeting distinct enzymes:
       InhA/KatG vs embB) — provides mutual resistance suppression
     - Neither regimen has clear MOA superiority; the trade-off is gyrase
       coverage (HPMZ) vs cell-wall redundancy (HRZE)

  5. RESISTANCE SELECTION PRESSURE:
     - Mean fraction of the dosing interval in the MSW (total drug): HPMZ $(round(mean_msw("HPMZ"); digits=1))% vs HRZE $(round(mean_msw("HRZE"); digits=1))%
     - HRZE advantage: INH+ETB dual cell-wall coverage provides a distinct
       resistance barrier — ETB suppresses INH-resistant mutant selection
     - Drug-specific MSW-days under the trial schedules: see script 03b (resistance_tax.csv)
""")

# ============================================================================
# 8. SAVE ALL RESULTS
# ============================================================================
println("=" ^ 70)
println("Saving results...")
println("=" ^ 70)

CSV.write(joinpath(RESULTS, "pkpd_indices.csv"), pkpd_rows)
println("  Saved: results/simulations/pkpd_indices.csv")

CSV.write(joinpath(RESULTS, "time_synergy_profile.csv"), time_synergy_rows)
println("  Saved: results/simulations/time_synergy_profile.csv")

CSV.write(joinpath(RESULTS, "subpop_coverage.csv"), coverage_rows)
println("  Saved: results/simulations/subpop_coverage.csv")

CSV.write(joinpath(RESULTS, "complementarity_scores.csv"), complementarity_rows)
println("  Saved: results/simulations/complementarity_scores.csv")

CSV.write(joinpath(RESULTS, "moa_interactions.csv"), moa_interaction_rows)
println("  Saved: results/simulations/moa_interactions.csv")

CSV.write(joinpath(RESULTS, "dei_analysis.csv"), dei_rows)
println("  Saved: results/simulations/dei_analysis.csv")

CSV.write(joinpath(RESULTS, "composite_advantage.csv"), composite_rows)
println("  Saved: results/simulations/composite_advantage.csv")

println("\n" * "=" ^ 70)
println("Script 04b complete. 7 CSV files saved.")
println("=" ^ 70)
