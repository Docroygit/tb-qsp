"""
Script 04: Drug synergy analysis — Bliss, Chou-Talalay, Greco.
Compares HPMZ vs HRZE synergy across bacterial subpopulations.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "synergy", "bliss_independence.jl"))
include(joinpath(@__DIR__, "..", "src", "synergy", "chou_talalay.jl"))
include(joinpath(@__DIR__, "..", "src", "synergy", "greco_multi_drug.jl"))

using .BlissSynergy, .ChouTalalay, .GrecoMultiDrug

println("=" ^ 60)
println("Script 04: Drug synergy analysis")
println("=" ^ 60)

# TODO: Compute pairwise Bliss synergy indices for HPMZ drugs across 4 subpopulations
# TODO: Compute pairwise Bliss synergy indices for HRZE drugs across 4 subpopulations
# TODO: Calculate Chou-Talalay CI for each 4-drug combination
# TODO: Fit Greco interaction parameters
# TODO: Generate synergy heatmaps and save to results/figures/

println("Synergy analysis complete.")
