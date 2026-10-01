"""
Script 06: HIV-TB coinfection analysis.
DDI modeling, immune dynamics, IRIS risk, composite outcomes.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "hiv_tb", "ddi_cyp_induction.jl"))
include(joinpath(@__DIR__, "..", "src", "hiv_tb", "arv_pk.jl"))
include(joinpath(@__DIR__, "..", "src", "hiv_tb", "immune_hiv.jl"))
include(joinpath(@__DIR__, "..", "src", "hiv_tb", "iris_model.jl"))

using .DDI_CYP, .ARV_PK, .ImmuneHIV, .IRISModel

println("=" ^ 60)
println("Script 06: HIV-TB coinfection analysis")
println("=" ^ 60)

# TODO: Model CYP3A4 induction time-course for RIF vs RPT
# TODO: Predict DTG and EFV trough concentrations under each rifamycin
# TODO: Simulate CD4 recovery under ART with concurrent TB treatment
# TODO: Couple immune dynamics with bacterial dynamics for HIV+ virtual patients
# TODO: Compute IRIS probability under HPMZ vs HRZE
# TODO: Compute composite outcome: TB cure + HIV viral suppression at 12 months

println("HIV-TB analysis complete.")
