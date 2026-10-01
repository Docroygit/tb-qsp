"""
MPC/MSW analysis: fraction of dosing interval within the Mutant Selection Window.
Compares rifapentine vs rifampicin, moxifloxacin vs ethambutol.
"""
module MPC_MSW

export MSWParams, compute_f_msw, compare_regimens_msw

struct MSWParams
    MIC::Float64   # minimum inhibitory concentration (ug/mL)
    MPC::Float64   # mutant prevention concentration (ug/mL)
end

function compute_f_msw(concentration_profile::Vector{Float64},
                       time_points::Vector{Float64},
                       msw::MSWParams)
    tau = time_points[end] - time_points[1]
    tau <= 0.0 && return 0.0

    time_in_msw = 0.0
    time_above_mpc = 0.0
    time_below_mic = 0.0

    for i in 2:length(time_points)
        dt = time_points[i] - time_points[i-1]
        C_avg = (concentration_profile[i] + concentration_profile[i-1]) / 2.0

        if C_avg > msw.MIC && C_avg < msw.MPC
            time_in_msw += dt
        elseif C_avg >= msw.MPC
            time_above_mpc += dt
        else
            time_below_mic += dt
        end
    end

    f_msw = time_in_msw / tau
    f_above_mpc = time_above_mpc / tau
    f_below_mic = time_below_mic / tau

    return (f_msw=f_msw, f_above_mpc=f_above_mpc, f_below_mic=f_below_mic)
end

function compare_regimens_msw(hpmz_profiles, hrze_profiles, msw_params)
    results = Dict{String,Any}()
    for (drug, profile) in hpmz_profiles
        if haskey(msw_params, drug)
            results["HPMZ_$(drug)"] = compute_f_msw(
                profile.concentrations, profile.times, msw_params[drug])
        end
    end
    for (drug, profile) in hrze_profiles
        if haskey(msw_params, drug)
            results["HRZE_$(drug)"] = compute_f_msw(
                profile.concentrations, profile.times, msw_params[drug])
        end
    end
    return results
end

end # module
