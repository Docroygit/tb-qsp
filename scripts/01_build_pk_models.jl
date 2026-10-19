"""
Script 01: Build and validate PopPK models for all drugs in HPMZ and HRZE.
Outputs steady-state PK profiles for each drug.

Outputs:
  results/simulations/pk_profiles.csv       full time course (total / free / intracellular)
  results/tables/pk_steady_state_summary.csv Cmax, Cmin, AUC0-τ at steady state + t½ check
  results/figures/pk_profiles_diagnostic.png quick-look plot (publication figures: analysis/pk_comparison.R)

Assumptions (data/parameters/pk_params.csv has no F; CL values are apparent CL/F):
  - F = 1.0 for all drugs
  - pyrazinamide has only Vd → one-compartment (Q = 0, negligible Vp)
  - isoniazid simulated separately for NAT2 slow and fast acetylators
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "pk", "popPK_models.jl"))
using .PopPK
using CUDA, Plots, CSV, DataFrames, Printf

println("=" ^ 60)
println("Script 01: Building PopPK models")
println("=" ^ 60)
println("CUDA functional: ", CUDA.functional(), " (not used here: 7 deterministic solves)")

const ROOT = joinpath(@__DIR__, "..")
const TAU = 24.0        # all drugs dosed once daily in both regimens
const N_DOSES = 14      # 14 days ≫ 5 terminal half-lives for every drug → steady state

pk_data = CSV.read(joinpath(ROOT, "data", "parameters", "pk_params.csv"), DataFrame)

function getp(drug, parameter; default=nothing)
    rows = pk_data[(pk_data.drug .== drug) .& (pk_data.parameter .== parameter), :]
    if nrow(rows) == 0
        default === nothing && error("missing parameter $parameter for $drug")
        return default
    end
    return Float64(rows.value[1])
end

regimen_of(drug) = String(pk_data.regimen[findfirst(==(drug), pk_data.drug)])

# ---------------------------------------------------------------------------
# Construct TwoCompartmentParams for each drug
# ---------------------------------------------------------------------------
function build_params(drug; CL_name="CL")
    CL = getp(drug, CL_name)
    if drug == "pyrazinamide"
        # One-compartment: route everything through Vc, disconnect peripheral
        return TwoCompartmentParams(getp(drug, "ka"), CL, getp(drug, "Vd"), 1e-6, 0.0,
                                    1.0, getp(drug, "dose"), TAU)
    end
    return TwoCompartmentParams(getp(drug, "ka"), CL, getp(drug, "Vc"), getp(drug, "Vp"),
                                getp(drug, "Q"), 1.0, getp(drug, "dose"), TAU)
end

rpt_params = RifapentineParams(
    getp("rifapentine", "ka"),
    getp("rifapentine", "CL"),              # 2.1 L/h steady-state
    getp("rifapentine", "CL_single_dose"),  # 1.18 L/h before induction
    getp("rifapentine", "Vc"),
    getp("rifapentine", "dose"),
    TAU,
    1.0,                                     # F_ref at 300 mg
    getp("rifapentine", "F_dose_slope"),     # -0.025 per 100 mg
    300.0,                                   # reference dose
    14.0 * 24.0,                             # 14 days to full induction
)

profiles_standard = [
    ("isoniazid_slow", "isoniazid", build_params("isoniazid"; CL_name="CL_slow")),
    ("isoniazid_fast", "isoniazid", build_params("isoniazid"; CL_name="CL_fast")),
    ("rifampicin",     "rifampicin",   build_params("rifampicin")),
    ("pyrazinamide",   "pyrazinamide", build_params("pyrazinamide")),
    ("moxifloxacin",   "moxifloxacin", build_params("moxifloxacin")),
    ("ethambutol",     "ethambutol",   build_params("ethambutol")),
]

# Terminal (β) half-life implied by the disposition parameters
function terminal_half_life(p::TwoCompartmentParams)
    k10, k12, k21 = p.CL / p.Vc, p.Q / p.Vc, p.Q / p.Vp
    p.Q == 0.0 && return log(2) / k10   # one-compartment
    a = k10 + k12 + k21
    β = 0.5 * (a - sqrt(a^2 - 4 * k10 * k21))
    return log(2) / β
end

trapz(t, y) = sum((t[i+1] - t[i]) * (y[i+1] + y[i]) / 2 for i in 1:length(t)-1)

# ---------------------------------------------------------------------------
# Solve PK to steady state
# ---------------------------------------------------------------------------
profile_df = DataFrame()
summary_df = DataFrame()
tspan = (0.0, N_DOSES * TAU)

# --- Standard drugs (constant CL, F=1) ---
for (id, drug, p) in profiles_standard
    sol = solve_pk(p, tspan, N_DOSES; saveat=0.1)
    t, C = get_concentration_profile(sol, p.Vc)

    fu = 1.0 - getp(drug, "protein_binding"; default=NaN) / 100
    ic_ratio = getp(drug, "intracellular_ratio"; default=NaN)

    append!(profile_df, DataFrame(
        profile_id = id, drug = drug, regimen = regimen_of(drug),
        time_h = t, C_total_mg_L = C,
        C_free_mg_L = C .* fu,
        C_intracellular_mg_L = C .* ic_ratio,
    ))

    ss = t .>= (N_DOSES - 1) * TAU
    t_ss, C_ss = t[ss], C[ss]
    auc_ss = trapz(t_ss, C_ss)
    first_day = t .<= TAU
    auc_d1 = trapz(t[first_day], C[first_day])

    t_half_model = terminal_half_life(p)
    t_half_ref = getp(drug, "t_half"; default=NaN)

    append!(summary_df, DataFrame(
        profile_id = id, drug = drug, regimen = regimen_of(drug), dose_mg = p.dose,
        Cmax_ss = maximum(C_ss), Tmax_ss_h = t_ss[argmax(C_ss)] - (N_DOSES - 1) * TAU,
        Cmin_ss = C_ss[end], AUC0_tau_ss = auc_ss,
        accumulation_ratio = auc_ss / auc_d1,
        fu = fu, Cmax_free_ss = maximum(C_ss) * fu, AUC_free_ss = auc_ss * fu,
        t_half_model_h = t_half_model, t_half_reference_h = t_half_ref,
        ss_check_AUC_vs_dose_over_CL = auc_ss / (p.F * p.dose / p.CL),
    ))
end

# --- Rifapentine (dose-dependent F + auto-induction CL) ---
begin
    rpt_sol = solve_rpt_pk(rpt_params, tspan, N_DOSES; saveat=0.1)
    rpt_t, rpt_C = get_concentration_profile(rpt_sol, rpt_params.Vc)

    rpt_fu = 1.0 - getp("rifapentine", "protein_binding") / 100
    F_eff_rpt = rpt_bioavailability(rpt_params)

    append!(profile_df, DataFrame(
        profile_id = "rifapentine", drug = "rifapentine", regimen = regimen_of("rifapentine"),
        time_h = rpt_t, C_total_mg_L = rpt_C,
        C_free_mg_L = rpt_C .* rpt_fu,
        C_intracellular_mg_L = fill(NaN, length(rpt_t)),
    ))

    ss = rpt_t .>= (N_DOSES - 1) * TAU
    t_ss, C_ss = rpt_t[ss], rpt_C[ss]
    auc_ss = trapz(t_ss, C_ss)
    first_day = rpt_t .<= TAU
    auc_d1 = trapz(rpt_t[first_day], rpt_C[first_day])

    t_half_model_rpt = log(2) / (rpt_params.CL_ss / rpt_params.Vc)
    t_half_ref_rpt = getp("rifapentine", "t_half")

    append!(summary_df, DataFrame(
        profile_id = "rifapentine", drug = "rifapentine",
        regimen = regimen_of("rifapentine"), dose_mg = rpt_params.dose,
        Cmax_ss = maximum(C_ss),
        Tmax_ss_h = t_ss[argmax(C_ss)] - (N_DOSES - 1) * TAU,
        Cmin_ss = C_ss[end], AUC0_tau_ss = auc_ss,
        accumulation_ratio = auc_ss / auc_d1,
        fu = rpt_fu, Cmax_free_ss = maximum(C_ss) * rpt_fu,
        AUC_free_ss = auc_ss * rpt_fu,
        t_half_model_h = t_half_model_rpt, t_half_reference_h = t_half_ref_rpt,
        ss_check_AUC_vs_dose_over_CL = auc_ss / (F_eff_rpt * rpt_params.dose / rpt_params.CL_ss),
    ))

    @printf("\n  Rifapentine dose-dependent F: %.3f (at %d mg, slope %.3f/100mg from %d mg ref)\n",
            F_eff_rpt, rpt_params.dose, rpt_params.F_dose_slope, rpt_params.dose_ref)
    @printf("  Rifapentine auto-induction: CL %.2f → %.2f L/h over %d days\n",
            rpt_params.CL_single, rpt_params.CL_ss, rpt_params.t_induction / 24)
end

# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------
println("\nSteady-state summary (total concentrations, mg/L):")
for r in eachrow(summary_df)
    @printf("  %-15s Cmax %7.2f  Cmin %7.3f  AUC0-24 %8.1f  t½ model %5.1f h (ref %s)\n",
            r.profile_id, r.Cmax_ss, r.Cmin_ss, r.AUC0_tau_ss, r.t_half_model_h,
            isnan(r.t_half_reference_h) ? "  n/a" : @sprintf("%4.1f h", r.t_half_reference_h))
end

# At steady state AUC0-τ must equal F·Dose/CL (skip RPT — its CL varies with time)
non_rpt = summary_df[summary_df.profile_id .!= "rifapentine", :]
bad_ss = non_rpt[abs.(non_rpt.ss_check_AUC_vs_dose_over_CL .- 1) .> 0.02, :profile_id]
isempty(bad_ss) ? println("\n✓ Steady state reached: AUC0-τ = F·Dose/CL within 2% for all non-RPT drugs") :
                  @warn "Steady state not reached (AUC0-τ ≠ F·Dose/CL) for: $(join(bad_ss, ", "))"

mismatch = filter(r -> !isnan(r.t_half_reference_h) &&
                       abs(r.t_half_model_h / r.t_half_reference_h - 1) > 0.25, summary_df)
for r in eachrow(mismatch)
    @warn @sprintf("%s: t½ implied by CL/V/Q = %.1f h vs reference %.1f h — check pk_params.csv",
                   r.profile_id, r.t_half_model_h, r.t_half_reference_h)
end

# ---------------------------------------------------------------------------
# Save outputs
# ---------------------------------------------------------------------------
mkpath(joinpath(ROOT, "results", "simulations"))
mkpath(joinpath(ROOT, "results", "tables"))
mkpath(joinpath(ROOT, "results", "figures"))
CSV.write(joinpath(ROOT, "results", "simulations", "pk_profiles.csv"), profile_df)
CSV.write(joinpath(ROOT, "results", "tables", "pk_steady_state_summary.csv"), summary_df)

# Quick-look plot of the steady-state interval
ss_df = profile_df[profile_df.time_h .>= (N_DOSES - 1) * TAU, :]
panel(ids, title) = begin
    plt = plot(title=title, xlabel="Time after dose (h)", ylabel="C total (mg/L)",
               yscale=:log10, legend=:topright)
    for id in ids
        d = ss_df[ss_df.profile_id .== id, :]
        keep = d.C_total_mg_L .> 0
        plot!(plt, d.time_h[keep] .- (N_DOSES - 1) * TAU, d.C_total_mg_L[keep], label=id, lw=2)
    end
    plt
end
fig = plot(panel(["rifapentine", "rifampicin"], "Rifamycins"),
           panel(["moxifloxacin", "ethambutol"], "Companion drugs"),
           panel(["isoniazid_slow", "isoniazid_fast", "pyrazinamide"], "Shared drugs"),
           layout=(1, 3), size=(1500, 450), margin=5Plots.mm)
savefig(fig, joinpath(ROOT, "results", "figures", "pk_profiles_diagnostic.png"))

println("\nPopPK models built. Profiles saved to results/simulations/")
