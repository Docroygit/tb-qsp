"""
Script 06: Lesion-Compartment PK Analysis

Computes drug concentrations at each TB lesion site (cellular granuloma,
cavity wall, caseum, macrophage interior) for both regimens.

Key output: site-specific free drug concentrations that feed into:
  - Module 2 (bacterial dynamics) for compartment-resolved kill rates
  - Module 3 (resistance) for site-specific MPC/MSW analysis
  - The immune-finishing hypothesis test (caseum vs non-caseum clearance)

Inputs:
  results/simulations/pk_profiles.csv (from script 01)
  data/parameters/lesion_penetration.csv

Outputs:
  results/simulations/lesion_pk_profiles.csv
  results/tables/lesion_pk_summary.csv
  results/figures/lesion_pk_comparison.png
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
using .LesionPK
using CSV, DataFrames, Plots, Printf, Statistics

println("=" ^ 60)
println("Script 06: Lesion-Compartment PK Analysis")
println("=" ^ 60)

const ROOT = joinpath(@__DIR__, "..")

# Load systemic PK profiles and lesion penetration parameters
pk = CSV.read(joinpath(ROOT, "results", "simulations", "pk_profiles.csv"), DataFrame)
lesion_params = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))

# Use steady-state interval (last dosing period from script 01)
max_time = maximum(pk.time_h)
tau = 24.0
ss_start = max_time - tau
ss_pk = pk[pk.time_h .>= ss_start, :]

# Define regimen-drug mapping
# Use isoniazid_slow as the representative INH profile (conservative: slower clearance)
HPMZ_profiles = ["isoniazid_slow", "rifapentine", "pyrazinamide", "moxifloxacin"]
HRZE_profiles = ["isoniazid_slow", "rifampicin", "pyrazinamide", "ethambutol"]

# Map profile_id back to drug name for lesion parameter lookup
profile_to_drug = Dict(
    "isoniazid_slow" => :isoniazid, "isoniazid_fast" => :isoniazid,
    "rifapentine" => :rifapentine, "rifampicin" => :rifampicin,
    "pyrazinamide" => :pyrazinamide, "moxifloxacin" => :moxifloxacin,
    "ethambutol" => :ethambutol,
)

# --------------------------------------------------------------------------
# Compute lesion concentrations for each drug × compartment × timepoint
# --------------------------------------------------------------------------
lesion_df = DataFrame()

for profile_id in unique(ss_pk.profile_id)
    drug_sym = profile_to_drug[profile_id]
    drug_pk = ss_pk[ss_pk.profile_id .== profile_id, :]

    for compartment in COMPARTMENTS
        key = (drug_sym, compartment)
        haskey(lesion_params, key) || continue
        p = lesion_params[key]

        C_lesion = [lesion_concentration(c, p) for c in drug_pk.C_total_mg_L]

        append!(lesion_df, DataFrame(
            profile_id = profile_id,
            drug = String(drug_sym),
            compartment = String(compartment),
            time_h = drug_pk.time_h .- ss_start,
            C_plasma_total = drug_pk.C_total_mg_L,
            C_lesion_free = C_lesion,
            fu = p.fu,
            Kp = p.Kp,
        ))
    end
end

# --------------------------------------------------------------------------
# Summary table: Cmax, Cmin, AUC at each lesion site
# --------------------------------------------------------------------------
trapz(t, y) = sum((t[i+1] - t[i]) * (y[i+1] + y[i]) / 2 for i in 1:length(t)-1)

summary_rows = DataFrame()
for g in groupby(lesion_df, [:profile_id, :drug, :compartment])
    t = g.time_h
    C = g.C_lesion_free
    push!(summary_rows, (
        profile_id = g.profile_id[1],
        drug = g.drug[1],
        compartment = g.compartment[1],
        Cmax_free = maximum(C),
        Cmin_free = minimum(C),
        AUC_free = trapz(t, C),
        fu = g.fu[1],
        Kp = g.Kp[1],
    ))
end

println("\nFree drug concentrations at lesion sites (mg/L):")
println("-" ^ 90)
@printf("%-15s %-22s %8s %8s %10s  fu    Kp\n",
        "Drug", "Compartment", "Cmax", "Cmin", "AUC₀₋₂₄")
println("-" ^ 90)
for r in eachrow(summary_rows)
    @printf("%-15s %-22s %8.4f %8.4f %10.3f  %.3f  %.2f\n",
            r.profile_id, r.compartment, r.Cmax_free, r.Cmin_free,
            r.AUC_free, r.fu, r.Kp)
end

# --------------------------------------------------------------------------
# Key comparison: RPT vs RIF in caseum (Prediction P1 of immune-finishing hypothesis)
# --------------------------------------------------------------------------
println("\n" * "=" ^ 60)
println("KEY COMPARISON: Rifamycin free concentrations in CASEUM")
println("=" ^ 60)
for drug in ["rifapentine", "rifampicin"]
    r = filter(row -> row.profile_id == drug && row.compartment == "caseum", summary_rows)
    if nrow(r) > 0
        r = r[1, :]
        @printf("  %-12s: Cmax_free = %.4f, Cmin_free = %.4f, AUC_free = %.3f mg·h/L\n",
                drug, r.Cmax_free, r.Cmin_free, r.AUC_free)
    end
end
println("\nPrediction P1: RPT caseum free AUC should be ≤ RIF caseum free AUC")

println("\n" * "=" ^ 60)
println("KEY COMPARISON: MOX vs ETB intracellular (macrophage)")
println("=" ^ 60)
for drug in ["moxifloxacin", "ethambutol"]
    r = filter(row -> row.profile_id == drug && row.compartment == "macrophage", summary_rows)
    if nrow(r) > 0
        r = r[1, :]
        @printf("  %-12s: Cmax_free = %.4f, Cmin_free = %.4f, AUC_free = %.3f mg·h/L\n",
                drug, r.Cmax_free, r.Cmin_free, r.AUC_free)
    end
end

# --------------------------------------------------------------------------
# Save outputs
# --------------------------------------------------------------------------
CSV.write(joinpath(ROOT, "results", "simulations", "lesion_pk_profiles.csv"), lesion_df)
CSV.write(joinpath(ROOT, "results", "tables", "lesion_pk_summary.csv"), summary_rows)

# --------------------------------------------------------------------------
# Plots: one panel per compartment, comparing HPMZ vs HRZE drugs
# --------------------------------------------------------------------------
function compartment_panel(comp, profiles, regimen_name)
    plt = plot(title="$regimen_name — $comp",
               xlabel="Time after dose (h)", ylabel="C free (mg/L)",
               yscale=:log10, legend=:topright, ylims=(1e-4, 1e2))
    for pid in profiles
        drug_sym = profile_to_drug[pid]
        d = lesion_df[(lesion_df.profile_id .== pid) .&
                      (lesion_df.compartment .== String(comp)), :]
        nrow(d) == 0 && continue
        keep = d.C_lesion_free .> 0
        nrow(d[keep, :]) == 0 && continue
        plot!(plt, d.time_h[keep], d.C_lesion_free[keep], label=pid, lw=2)
    end
    plt
end

panels = []
for comp in ["cellular_granuloma", "caseum", "macrophage"]
    push!(panels, compartment_panel(comp, HPMZ_profiles, "HPMZ"))
    push!(panels, compartment_panel(comp, HRZE_profiles, "HRZE"))
end

fig = plot(panels..., layout=(3, 2), size=(1200, 900), margin=5Plots.mm)
savefig(fig, joinpath(ROOT, "results", "figures", "lesion_pk_comparison.png"))

println("\nLesion PK analysis complete. Output saved to results/")
