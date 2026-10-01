"""
Script 07: Generate virtual population (N=10,000 + 800 HIV+).
Latin Hypercube Sampling with GPU ensemble validation.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using CUDA

include(joinpath(@__DIR__, "..", "src", "vpop", "lhs_sampling.jl"))
include(joinpath(@__DIR__, "..", "src", "vpop", "gpu_ensemble.jl"))
include(joinpath(@__DIR__, "..", "src", "vpop", "plausibility_filter.jl"))

using .LHSSampling, .GPUEnsemble, .PlausibilityFilter

println("=" ^ 60)
println("Script 07: Virtual population generation")
println("GPU: ", CUDA.functional() ? CUDA.name(CUDA.device()) : "NOT AVAILABLE")
println("=" ^ 60)

config = VPopConfig(
    10_000,
    800,
    joinpath(@__DIR__, "..", "data", "clinical", "vpop_demographics.csv")
)

# TODO: Generate LHS virtual population
# TODO: Run GPU ensemble for all virtual patients under HPMZ
# TODO: Run GPU ensemble for all virtual patients under HRZE
# TODO: Apply plausibility filter
# TODO: Save filtered VPop to results/simulations/

println("Virtual population generated.")
