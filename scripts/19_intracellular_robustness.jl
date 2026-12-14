#!/usr/bin/env julia
"""
Script 19: Robustness of the HPMZ vs HRZE intracellular kill advantage
=======================================================================

The intracellular (macrophage) kill parameters are assumed values: no study reports
drug kill rates for intracellular M. tuberculosis in human lesions
(docs/parameter_audit.md, section 3). This script tests whether the model's HPMZ
advantage depends on those assumptions.

Main model:
  - ethambutol intracellular = ethambutol replicating (Zimmerman 2017: similar activity);
  - rifapentine intracellular = rifampicin intracellular;
  - moxifloxacin intracellular EC50/Hill = moxifloxacin replicating, with kmax anchored so the
    model reproduces the hollow-fibre intracellular kill-slope ratio HRZM/HRZE = 1.19
    (Gumbo 2023 JAC 78:953, Table 4: 0.243 / 0.205 log10 CFU/mL/day);
  - macrophage accumulation from measured intracellular/extracellular ratios (moxifloxacin 15,
    Kisich 2007 / Vallet 2011; ethambutol 14.5, Zimmerman 2017 Table 1).

Part A compares the model's combination kill with Gumbo 2023 Table 4 (log-phase and
intracellular states; regimens HRZE, HRZM, RMZE).

Scenarios (Part B)
  1  main model
  2  moxifloxacin intracellular kmax not anchored (0.30, equal to replicating)
  3  moxifloxacin intracellular kill set to zero
  4  ethambutol given moxifloxacin's intracellular kmax/EC50/Hill
  grid  moxifloxacin intracellular kmax x0.1-2, EC50 x0.25-8; macrophage accumulation
        over the measured ranges (moxifloxacin 11-17.5, ethambutol 5-22)

Kill is the model's Emax law at the free macrophage concentration, computed two ways:
at the 24 h average plasma concentration (the manuscript's intracellular-kill metric,
script 04b) and averaged over the 24 h steady-state profile (script 01).
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "steady_state_pk.jl"))
using .DrugKillRates, .LesionPK, .SteadyStatePK
using CSV, DataFrames, Printf

println("=" ^ 70)
println("Script 19: Intracellular kill advantage — robustness to assumed potencies")
println("=" ^ 70)
println("Threads: ", Threads.nthreads())

const ROOT = joinpath(@__DIR__, "..")
const OUT  = joinpath(ROOT, "results", "simulations")
mkpath(OUT)

const KP0 = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
const LP0 = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))
const REGIMEN_DRUGS = Dict(:HRZE => [:isoniazid, :rifampicin, :pyrazinamide, :ethambutol],
                           :HPMZ => [:isoniazid, :rifapentine, :pyrazinamide, :moxifloxacin])
const TGRID = collect(0.0:0.25:23.75)

kpfu(d, lp) = lp[(d, :macrophage)].fu * lp[(d, :macrophage)].Kp
kill_avg(d, kp, lp)  = emax_kill(ss_auc(d) / 24.0 * kpfu(d, lp), kp[(d, :intracellular)])
kill_time(d, kp, lp) = sum(emax_kill(ss_conc(d, t) * kpfu(d, lp), kp[(d, :intracellular)])
                           for t in TGRID) / length(TGRID)
regimen_kill(reg, f, kp, lp) = sum(f(d, kp, lp) for d in REGIMEN_DRUGS[reg])

function set_ic(kp, pairs...)
    k = copy(kp)
    for (d, v) in pairs
        k[(d, :intracellular)] = v
    end
    return k
end
function set_kp(lp, d, Kp)
    l = copy(lp)
    l[(d, :macrophage)] = LesionPenetrationParams(Kp, l[(d, :macrophage)].fu)
    return l
end

rows = DataFrame(scenario=String[], mox_kmax_mult=Float64[], mox_ec50_mult=Float64[],
                 mox_Kp=Float64[], etb_Kp=Float64[],
                 HPMZ_avg=Float64[], HRZE_avg=Float64[], ratio_avg=Float64[],
                 HPMZ_time=Float64[], HRZE_time=Float64[], ratio_time=Float64[],
                 mox_share_time=Float64[])

function record!(name, kp, lp; mk = 1.0, me = 1.0)
    ha, ra = regimen_kill(:HPMZ, kill_avg, kp, lp), regimen_kill(:HRZE, kill_avg, kp, lp)
    ht, rt = regimen_kill(:HPMZ, kill_time, kp, lp), regimen_kill(:HRZE, kill_time, kp, lp)
    push!(rows, (name, mk, me, lp[(:moxifloxacin, :macrophage)].Kp, lp[(:ethambutol, :macrophage)].Kp,
                 ha, ra, ha / ra, ht, rt, ht / rt, kill_time(:moxifloxacin, kp, lp) / ht))
end

# ----------------------------------------------------------------------------
# Part A: model combination kill vs hollow-fibre kill slopes (Gumbo 2023 Table 4)
# Hollow-fibre slopes are net log10 CFU/mL/day (positive = decline); compared as ratios to HRZE.
# ----------------------------------------------------------------------------
const SITE = Dict(:replicating => :cellular_granuloma, :intracellular => :macrophage)
const HF_REGIMENS = [("HRZE", [:isoniazid, :rifampicin, :pyrazinamide, :ethambutol]),
                     ("HRZM", [:isoniazid, :rifampicin, :pyrazinamide, :moxifloxacin]),
                     ("RMZE", [:rifampicin, :moxifloxacin, :pyrazinamide, :ethambutol])]
const HF_SLOPE = Dict(("replicating", "HRZE") => 0.365, ("replicating", "HRZM") => 0.448,
                      ("replicating", "RMZE") => 0.390, ("intracellular", "HRZE") => 0.205,
                      ("intracellular", "HRZM") => 0.243, ("intracellular", "RMZE") => 0.216)
site_kpfu(d, s) = (k = (d, SITE[s]); haskey(LP0, k) ? LP0[k].fu * LP0[k].Kp : 1.0)
kill_time_s(d, s) = sum(emax_kill(ss_conc(d, t) * site_kpfu(d, s), KP0[(d, s)]) for t in TGRID) / length(TGRID)

hf = DataFrame(state=String[], regimen=String[], hf_slope_log10=Float64[], hf_ratio=Float64[],
               model_kill_log10=Float64[], model_ratio=Float64[])
for s in (:replicating, :intracellular)
    ref = sum(kill_time_s(d, s) for d in HF_REGIMENS[1][2])
    for (r, ds) in HF_REGIMENS
        k = sum(kill_time_s(d, s) for d in ds)
        push!(hf, (String(s), r, HF_SLOPE[(String(s), r)], HF_SLOPE[(String(s), r)] / HF_SLOPE[(String(s), "HRZE")],
                   k / log(10), k / ref))
    end
end
CSV.write(joinpath(OUT, "hollow_fibre_comparison.csv"), hf)
println("\nPart A: model vs hollow-fibre combination kill (Gumbo 2023 Table 4), ratio to HRZE")
for r in eachrow(hf)
    @printf("  %-13s %-5s  HF %.3f (ratio %.2f)   model %.3f log10/day (ratio %.2f)\n",
            r.state, r.regimen, r.hf_slope_log10, r.hf_ratio, r.model_kill_log10, r.model_ratio)
end

# ----------------------------------------------------------------------------
# Part B: HPMZ vs HRZE intracellular kill under alternative assumptions
# ----------------------------------------------------------------------------
mox = KP0[(:moxifloxacin, :intracellular)]
mox_rep = KP0[(:moxifloxacin, :replicating)]

record!("1 main model", KP0, LP0)
record!("2 moxifloxacin intracellular kmax not anchored (= replicating)",
        set_ic(KP0, :moxifloxacin => KillRateParams(mox_rep.kmax, mox.EC50, mox.gamma)), LP0)
record!("3 moxifloxacin intracellular kill = 0",
        set_ic(KP0, :moxifloxacin => KillRateParams(0.0, mox.EC50, mox.gamma)), LP0)
record!("4 ethambutol intracellular potency = moxifloxacin",
        set_ic(KP0, :ethambutol => mox), LP0)

for mk in (0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0), me in (0.25, 0.5, 1.0, 2.0, 4.0, 8.0),
    mKp in (11.0, 15.0, 17.5), eKp in (5.0, 14.5, 22.0)
    kp = set_ic(KP0, :moxifloxacin => KillRateParams(mox.kmax * mk, mox.EC50 * me, mox.gamma))
    lp = set_kp(set_kp(LP0, :moxifloxacin, mKp), :ethambutol, eKp)
    record!("grid", kp, lp; mk = mk, me = me)
end

CSV.write(joinpath(OUT, "intracellular_robustness.csv"), rows)

println("\nNamed scenarios (intracellular kill, /day; time-averaged over 24 h):")
for r in eachrow(filter(r -> r.scenario != "grid", rows))
    @printf("  %-52s HPMZ %.3f  HRZE %.3f  ratio %.2f  (average-concentration ratio %.2f)  MOX share %.0f%%\n",
            r.scenario, r.HPMZ_time, r.HRZE_time, r.ratio_time, r.ratio_avg, 100 * r.mox_share_time)
end

g = filter(r -> r.scenario == "grid", rows)
med(v) = sort(v)[cld(length(v), 2)]
summary = DataFrame(metric = String[], value = Float64[])
for (lab, v) in (("time", g.ratio_time), ("avg", g.ratio_avg))
    push!(summary, ("grid_n", nrow(g)))
    push!(summary, ("ratio_$(lab)_min", minimum(v)))
    push!(summary, ("ratio_$(lab)_median", med(v)))
    push!(summary, ("ratio_$(lab)_max", maximum(v)))
    push!(summary, ("ratio_$(lab)_pct_above_1", 100 * count(>(1.0), v) / length(v)))
end
# Smallest moxifloxacin kmax multiplier at which HPMZ stays ahead in every grid cell
for (lab, col) in (("time", :ratio_time), ("avg", :ratio_avg))
    ok = [mk for mk in sort(unique(g.mox_kmax_mult)) if all(g[g.mox_kmax_mult .== mk, col] .> 1.0)]
    push!(summary, ("min_mox_kmax_mult_all_above_1_$(lab)", isempty(ok) ? NaN : minimum(ok)))
end
unique!(summary, :metric)
CSV.write(joinpath(OUT, "intracellular_robustness_summary.csv"), summary)

println()
for r in eachrow(summary)
    @printf("  %-42s %.3f\n", r.metric, r.value)
end
println("\nSaved: results/simulations/intracellular_robustness.csv, intracellular_robustness_summary.csv")
