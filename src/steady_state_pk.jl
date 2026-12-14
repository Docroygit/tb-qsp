"""
SteadyStatePK — read the model's steady-state plasma PK written by script 01.

Downstream analyses must use the same exposure as the PK module (manuscript
Table 1) instead of private analytical approximations. Profiles are the last of
the 14 simulated daily dosing intervals (results/simulations/pk_profiles.csv),
shifted to t = 0-24 h; summary values come from
results/tables/pk_steady_state_summary.csv. Concentrations are total plasma
(mg/L = µg/mL). Isoniazid defaults to the slow-acetylator profile.
"""
module SteadyStatePK

using CSV, DataFrames

export ss_profile_id, ss_profile, ss_conc, ss_time_above, ss_cmax, ss_auc, ss_thalf

const ROOT = joinpath(@__DIR__, "..")
const TAU_H = 24.0

const PROFILE_ID = Dict(
    "isoniazid" => "isoniazid_slow", "isoniazid_slow" => "isoniazid_slow",
    "isoniazid_fast" => "isoniazid_fast", "rifampicin" => "rifampicin",
    "rifapentine" => "rifapentine", "pyrazinamide" => "pyrazinamide",
    "moxifloxacin" => "moxifloxacin", "ethambutol" => "ethambutol")

ss_profile_id(drug) = PROFILE_ID[String(drug)]

const PROFILES = let df = CSV.read(joinpath(ROOT, "results", "simulations", "pk_profiles.csv"), DataFrame)
    Dict(pid => begin
            d = df[df.profile_id .== pid, :]
            t_end = maximum(d.time_h)
            d = unique(sort(d[d.time_h .>= t_end - TAU_H, :], :time_h), :time_h)
            (t = d.time_h .- (t_end - TAU_H), C = Float64.(d.C_total_mg_L))
         end for pid in unique(df.profile_id))
end

const SUMMARY = let df = CSV.read(joinpath(ROOT, "results", "tables", "pk_steady_state_summary.csv"), DataFrame)
    Dict(r.profile_id => (cmax = r.Cmax_ss, auc = r.AUC0_tau_ss, thalf = r.t_half_model_h)
         for r in eachrow(df))
end

"Steady-state profile (t in 0-24 h, total plasma C) for a drug name or profile id."
ss_profile(drug) = PROFILES[ss_profile_id(drug)]

"Total plasma concentration at time t (h) into the steady-state interval (linear interpolation; periodic in τ)."
function ss_conc(drug, t::Real)
    pr = ss_profile(drug)
    t = mod(t, TAU_H)
    i = searchsortedlast(pr.t, t)
    i <= 0 && return pr.C[1]
    i >= length(pr.t) && return pr.C[end]
    w = (t - pr.t[i]) / (pr.t[i+1] - pr.t[i])
    return (1 - w) * pr.C[i] + w * pr.C[i+1]
end

"Hours per steady-state dosing interval with (scale × total plasma C) ≥ threshold (trapezoid rule)."
function ss_time_above(drug, threshold::Real; scale::Real = 1.0)
    pr = ss_profile(drug)
    above = [scale * c >= threshold ? 1.0 : 0.0 for c in pr.C]
    return sum(diff(pr.t) .* (above[1:end-1] .+ above[2:end]) ./ 2)
end

ss_cmax(drug)  = SUMMARY[ss_profile_id(drug)].cmax
ss_auc(drug)   = SUMMARY[ss_profile_id(drug)].auc
ss_thalf(drug) = SUMMARY[ss_profile_id(drug)].thalf

end # module
