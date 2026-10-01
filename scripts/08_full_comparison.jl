"""
Script 08: Full head-to-head HPMZ vs HRZE comparison.
Aggregates results from all modules into final comparison.
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using DataFrames, CSV, Plots, Statistics

println("=" ^ 60)
println("Script 08: Full regimen comparison")
println("=" ^ 60)

# TODO: Load results from all modules
# TODO: Compile comparison table:
#   - f_MSW for each drug in each regimen
#   - P_resist (resistance emergence probability)
#   - Synergy index (Bliss, CI) per subpopulation
#   - DILI incidence (ALT > 3x ULN, > 5x ULN) per regimen
#   - HIV composite outcome (TB cure + viral suppression)
#   - Time-to-sterilization (days to bacterial load < threshold)
# TODO: Generate comparison dashboard figures
# TODO: Save final results to results/tables/

println("Full comparison complete. Results in results/")
