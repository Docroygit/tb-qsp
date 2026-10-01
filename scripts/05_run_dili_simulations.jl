"""
Script 05: DILI/QST simulations comparing HPMZ vs HRZE hepatotoxicity.
Integrates reactive metabolites, bile acid transport, oxidative stress, hepatocyte viability.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "dili", "reactive_metabolites.jl"))
include(joinpath(@__DIR__, "..", "src", "dili", "bile_acid_transport.jl"))
include(joinpath(@__DIR__, "..", "src", "dili", "oxidative_stress.jl"))
include(joinpath(@__DIR__, "..", "src", "dili", "hepatocyte_viability.jl"))

using .ReactiveMetabolites, .BileAcidTransport, .OxidativeStress, .HepatocyteViability

println("=" ^ 60)
println("Script 05: DILI simulations")
println("=" ^ 60)

# TODO: Load PBPK hepatic concentrations from Module 1
# TODO: Run INH metabolism with RIF vs RPT CYP2E1 induction
# TODO: Compute bile acid accumulation (RIF vs RPT BSEP/MRP2 inhibition)
# TODO: Integrate oxidative stress dynamics
# TODO: Simulate hepatocyte viability and ALT release
# TODO: Compare ALT elevation incidence HPMZ vs HRZE across NAT2 phenotypes

println("DILI simulations complete.")
