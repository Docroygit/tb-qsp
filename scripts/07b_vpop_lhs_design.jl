"""
Script 07b: Latin hypercube design for the virtual population (Supplementary Methods SM6).

Builds a 10,000 × 15 Latin hypercube plan optimised for the maximin criterion
(LatinHypercubeSampling.jl, 100 generations of the genetic algorithm) and saves
the integer plan. Script 07c maps each column to its marginal distribution by
the inverse CDF (Eq. S14). Single-threaded with a StableRNG seed, so the plan
is identical on every machine.

Runtime: roughly 1–1.5 h on one core. The output is reused by 07c.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using LatinHypercubeSampling, StableRNGs, CSV, DataFrames, Printf

const ROOT = joinpath(@__DIR__, "..")
const N_PATIENTS = 10_000
const LHS_GENERATIONS = 100
const LHS_SEED = 42

# One column per sampled patient characteristic (order fixed; 07c relies on it)
const LHS_COLUMNS = [
    "nat2", "CL_inh", "CL_rif", "CL_rpt", "CL_pza", "CL_mox", "CL_etb",
    "k_immune", "B_total_0", "Kp_granuloma", "Kp_caseum", "Kp_macrophage",
    "EC50", "adherence", "dormant_var",
]

println("Script 07b: maximin LHS design, $(N_PATIENTS) × $(length(LHS_COLUMNS)), ",
        "$(LHS_GENERATIONS) generations (threads used: 1)")
t0 = time()
plan, fitness = LHCoptim(N_PATIENTS, length(LHS_COLUMNS), LHS_GENERATIONS;
                         rng = StableRNG(LHS_SEED), threading = false)
@printf("Done in %.1f min. Maximin fitness: initial %.4g -> final %.4g\n",
        (time() - t0) / 60, fitness[1], fitness[end])

out = DataFrame(plan, LHS_COLUMNS)
CSV.write(joinpath(ROOT, "results", "simulations", "vpop_lhs_design.csv"), out)
println("Saved: results/simulations/vpop_lhs_design.csv")
