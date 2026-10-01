"""
Script 09: Global sensitivity analysis on key model outputs.
Sobol and Morris methods via GlobalSensitivity.jl.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "utils", "sensitivity.jl"))

using .SensitivityAnalysis

println("=" ^ 60)
println("Script 09: Sensitivity analysis")
println("=" ^ 60)

# TODO: Define parameter ranges for uncertain parameters
# TODO: Run Sobol SA on:
#   - Time-to-sterilization (output of bacterial dynamics)
#   - P_resist (output of stochastic resistance model)
#   - Peak ALT (output of DILI model)
#   - ARV C_trough (output of HIV-DDI model)
# TODO: Run Morris screening for computationally expensive modules
# TODO: Identify top 5 most influential parameters per output
# TODO: Save SA results and tornado plots

println("Sensitivity analysis complete.")
