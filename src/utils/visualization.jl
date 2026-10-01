"""
Julia plotting utilities for TB QSP project.
PK profiles, bacterial trajectories, synergy heatmaps.
"""
module Visualization

using Plots

export plot_pk_comparison, plot_bacterial_dynamics, plot_msw_analysis

function plot_pk_comparison(t_hpmz, C_hpmz, t_hrze, C_hrze, drug_name;
                            MIC=nothing, MPC=nothing)
    p = plot(t_hpmz, C_hpmz, label="HPMZ", lw=2, color=:blue)
    plot!(p, t_hrze, C_hrze, label="HRZE", lw=2, color=:red)

    if !isnothing(MIC)
        hline!(p, [MIC], label="MIC", ls=:dash, color=:green)
    end
    if !isnothing(MPC)
        hline!(p, [MPC], label="MPC", ls=:dash, color=:orange)
    end

    xlabel!(p, "Time (h)")
    ylabel!(p, "Concentration (ug/mL)")
    title!(p, "$drug_name PK: HPMZ vs HRZE")
    return p
end

function plot_bacterial_dynamics(t, Br, Bnr, Bi, Bp; regimen_name="")
    p = plot(t, log10.(max.(Br, 1.0)), label="Replicating", lw=2)
    plot!(p, t, log10.(max.(Bnr, 1.0)), label="Non-replicating", lw=2)
    plot!(p, t, log10.(max.(Bi, 1.0)), label="Intracellular", lw=2)
    plot!(p, t, log10.(max.(Bp, 1.0)), label="Persister", lw=2)

    xlabel!(p, "Time (days)")
    ylabel!(p, "log10 CFU")
    title!(p, "Bacterial Dynamics — $regimen_name")
    return p
end

function plot_msw_analysis(results::Dict)
    drugs = collect(keys(results))
    f_msw = [results[d].f_msw for d in drugs]
    f_above = [results[d].f_above_mpc for d in drugs]

    p = groupedbar(string.(drugs), hcat(f_above, f_msw),
                   label=["Above MPC" "Within MSW"],
                   bar_position=:stack,
                   color=[:green :orange])
    ylabel!(p, "Fraction of dosing interval")
    title!(p, "MPC/MSW Analysis")
    return p
end

end # module
