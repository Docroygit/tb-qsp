"""
    Regimens

Single definition of the four treatment regimens, with their trial phase
structure, and of the drug exposure that drives dormant (NRP-2) clearance.

Regimens (8-week intensive phase, then continuation):
- HRZE    : 8 wk H+R+Z+E, then 18 wk H+R          (Study 31 control; 26 wk)
- HPMZ    : 8 wk H+P+Z+M, then 9 wk H+P+M          (Study 31 rifapentine–moxifloxacin arm; 17 wk)
- HPZ     : 8 wk H+P+Z+E, then 9 wk H+P            (Study 31 rifapentine arm; 17 wk)
- REMoxTB : 8 wk H+R+Z+M, then 9 wk H+R+M          (REMoxTB isoniazid arm, Gillespie 2014; 17 wk)
- REMoxTB_E: 8 wk E+R+Z+M, then 9 wk R+M           (REMoxTB ethambutol arm; calibration only)

Dormant-clearance drug exposure (Supplementary Methods Eq. S8): the persister
kill rate delivered by the drugs active in each phase, averaged over the 24-h
steady-state dosing interval at the persister site (macrophage), and summed
over treatment days. Missed doses use the residual-concentration factors
supplied by the caller.
"""
module Regimens

using CSV, DataFrames

export INTENSIVE_DAYS, TAU_H, REGIMEN_PHASES, REGIMEN_LIST, regimen_duration,
       active_drugs, regimen_drugs, build_ss_interp, PK_PROFILE_ID,
       site_profiles, mean_interval_kill, persister_exposure

const INTENSIVE_DAYS = 56.0
const TAU_H = 24.0
const N_DOSES_PK = 14          # doses simulated in script 01 (last interval = steady state)

const REGIMEN_LIST = [:HRZE, :HPMZ, :HPZ, :REMoxTB]

const REGIMEN_PHASES = Dict{Symbol, Vector{Tuple{Float64, Vector{Symbol}}}}(
    :HRZE    => [(56.0,  [:isoniazid, :rifampicin, :pyrazinamide, :ethambutol]),
                 (126.0, [:isoniazid, :rifampicin])],
    :HPMZ    => [(56.0,  [:isoniazid, :rifapentine, :pyrazinamide, :moxifloxacin]),
                 (63.0,  [:isoniazid, :rifapentine, :moxifloxacin])],
    :HPZ     => [(56.0,  [:isoniazid, :rifapentine, :pyrazinamide, :ethambutol]),
                 (63.0,  [:isoniazid, :rifapentine])],
    :REMoxTB => [(56.0,  [:isoniazid, :rifampicin, :pyrazinamide, :moxifloxacin]),
                 (63.0,  [:isoniazid, :rifampicin, :moxifloxacin])],
    # REMoxTB ethambutol arm (moxifloxacin replaces isoniazid; Gillespie 2014).
    # Used only for the REMoxTB-based dormant-clearance calibration (not in REGIMEN_LIST).
    :REMoxTB_E => [(56.0, [:ethambutol, :rifampicin, :pyrazinamide, :moxifloxacin]),
                   (63.0, [:rifampicin, :moxifloxacin])],
)

"Total treatment duration (days)."
regimen_duration(reg::Symbol) = sum(first, REGIMEN_PHASES[reg])

"Drugs taken on treatment day `t_days` (empty after the end of treatment)."
function active_drugs(reg::Symbol, t_days::Real)
    t0 = 0.0
    for (dur, drugs) in REGIMEN_PHASES[reg]
        t_days < t0 + dur && return drugs
        t0 += dur
    end
    return Symbol[]
end

"All drugs used at any point in the regimen."
regimen_drugs(reg::Symbol) = unique(reduce(vcat, last.(REGIMEN_PHASES[reg])))

"Profile id in results/simulations/pk_profiles.csv for each drug (slow acetylator = typical)."
const PK_PROFILE_ID = Dict(
    :isoniazid => "isoniazid_slow", :rifampicin => "rifampicin",
    :rifapentine => "rifapentine", :pyrazinamide => "pyrazinamide",
    :moxifloxacin => "moxifloxacin", :ethambutol => "ethambutol",
)

"""
    build_ss_interp(df, profile_id)

Periodic linear interpolant of the steady-state plasma concentration (last
dosing interval simulated by script 01). Argument is time in hours.
"""
function build_ss_interp(df, profile_id)
    d = df[df.profile_id .== profile_id, :]
    ss_start = (N_DOSES_PK - 1) * TAU_H
    ss = d[d.time_h .>= ss_start, :]
    t_local = collect(Float64, ss.time_h .- ss_start)
    C = collect(Float64, ss.C_total_mg_L)
    n = length(t_local)
    function interp(t_h::Float64)
        t_mod = mod(t_h, TAU_H)
        idx = searchsortedfirst(t_local, t_mod)
        idx <= 1 && return C[1]
        idx > n && return C[n]
        i = idx - 1
        frac = (t_mod - t_local[i]) / (t_local[i + 1] - t_local[i])
        return C[i] + frac * (C[i + 1] - C[i])
    end
    return interp
end

"""
    site_profiles(pk_df, lesion_params, site; ngrid=241, inh_profile="isoniazid_slow")

Free-drug concentration at `site` (C_plasma × fu × Kp) on an evenly spaced
grid over one steady-state dosing interval, for every drug. Returns
Dict(drug => Vector{Float64}) with `ngrid` points from 0 to 24 h inclusive.
"""
function site_profiles(pk_df, lesion_params, site::Symbol; ngrid::Int = 241,
                       inh_profile::String = "isoniazid_slow")
    grid = range(0.0, TAU_H; length = ngrid)
    out = Dict{Symbol, Vector{Float64}}()
    for (drug, pid) in PK_PROFILE_ID
        pid = drug == :isoniazid ? inh_profile : pid
        f = build_ss_interp(pk_df, pid)
        key = (drug, site)
        scale = haskey(lesion_params, key) ? lesion_params[key].fu * lesion_params[key].Kp : 1.0
        out[drug] = [f(t) * scale for t in grid]
    end
    return out
end

"""
    mean_interval_kill(drugs, profiles, killfn; conc_scale=Dict())

Time-average over the dosing interval (trapezoid rule) of Σ_drugs killfn(drug, C(t)),
with each drug's concentration multiplied by `conc_scale[drug]` (default 1).
"""
function mean_interval_kill(drugs, profiles::Dict{Symbol, Vector{Float64}}, killfn;
                            conc_scale = Dict{Symbol, Float64}())
    total = 0.0
    for drug in drugs
        haskey(profiles, drug) || continue
        c = profiles[drug]
        s = get(conc_scale, drug, 1.0)
        n = length(c)
        acc = 0.5 * (killfn(drug, c[1] * s) + killfn(drug, c[n] * s))
        for j in 2:(n - 1)
            acc += killfn(drug, c[j] * s)
        end
        total += acc / (n - 1)
    end
    return total
end

"""
    persister_exposure(reg, profiles, killfn; conc_scale=Dict(), missed_days=nothing,
                       missed_factor=Dict())

Cumulative drug-mediated persister kill over the whole regimen,
I = Σ_days k̄(day), in units of (1/day)·day. On a missed day each drug's
concentration is multiplied by `missed_factor[drug]` (residual exposure).
Without `missed_days`, every dose is taken.
"""
function persister_exposure(reg::Symbol, profiles::Dict{Symbol, Vector{Float64}}, killfn;
                            conc_scale = Dict{Symbol, Float64}(),
                            missed_days = nothing,
                            missed_factor = Dict{Symbol, Float64}())
    I = 0.0
    t0 = 0
    for (dur, drugs) in REGIMEN_PHASES[reg]
        ndays = round(Int, dur)
        k_taken = mean_interval_kill(drugs, profiles, killfn; conc_scale = conc_scale)
        if missed_days === nothing
            I += ndays * k_taken
        else
            n_missed = count(d -> t0 <= d < t0 + ndays, missed_days)
            if n_missed > 0
                miss_scale = Dict(d => get(conc_scale, d, 1.0) * get(missed_factor, d, 0.0) for d in drugs)
                k_missed = mean_interval_kill(drugs, profiles, killfn; conc_scale = miss_scale)
            else
                k_missed = 0.0
            end
            I += (ndays - n_missed) * k_taken + n_missed * k_missed
        end
        t0 += ndays
    end
    return I
end

end # module
