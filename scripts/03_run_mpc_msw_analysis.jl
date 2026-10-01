"""
Script 03: MPC/MSW analysis comparing HPMZ vs HRZE.
Calculates fraction of dosing interval within mutant selection window for each drug.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "resistance", "mpc_msw_analysis.jl"))

using .MPC_MSW
using CSV, DataFrames, Plots

println("=" ^ 60)
println("Script 03: MPC/MSW Analysis")
println("=" ^ 60)

msw_data = CSV.read(joinpath(@__DIR__, "..", "data", "parameters", "mic_mpc_values.csv"), DataFrame)

# TODO: Load steady-state PK profiles from Script 01
# TODO: Compute f_MSW for each drug in each regimen
# TODO: Compare rifapentine vs rifampicin f_MSW (key comparison)
# TODO: Compare moxifloxacin vs ethambutol f_MSW
# TODO: Generate bar plots and save to results/figures/

println("MPC/MSW analysis complete.")
