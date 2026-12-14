# Summary of the window-basis sensitivity (run by scripts/20_msw_basis_sensitivity.sh).
# Reported metrics: total MSW-days per regimen, difference, % fewer for HPMZ,
# probability of any resistance and of rifamycin resistance.
using CSV, DataFrames, Printf
const DIR = joinpath(@__DIR__, "..", "results", "simulations", "msw_basis")
rows = DataFrame(basis=String[], MSW_days_HPMZ=Float64[], MSW_days_HRZE=Float64[],
                 MSW_days_difference=Float64[], HPMZ_pct_fewer=Float64[],
                 P_any_HPMZ_pct=Float64[], P_any_HRZE_pct=Float64[],
                 P_rifamycin_HPMZ_pct=Float64[], P_rifamycin_HRZE_pct=Float64[])
for b in ("total", "free", "hybrid")
    tax = CSV.read(joinpath(DIR, "$(b)_resistance_tax.csv"), DataFrame)
    t = tax[tax.metric .== "Total MSW-days (all drugs)", :][1, :]
    pr = CSV.read(joinpath(DIR, "$(b)_resistance_profiles.csv"), DataFrame)
    p(reg, col) = 100 * pr[pr.regimen .== reg, col][1]
    h, z = Float64(t.HPMZ), Float64(t.HRZE)
    push!(rows, (b, h, z, h - z, 100 * (1 - h / z),
                 p("HPMZ", :P_any_resistance), p("HRZE", :P_any_resistance),
                 p("HPMZ", :P_rifamycin_resistance), p("HRZE", :P_rifamycin_resistance)))
end
CSV.write(joinpath(@__DIR__, "..", "results", "tables", "msw_basis_summary.csv"), rows)
for r in eachrow(rows)
    @printf("%-6s MSW-days HPMZ %6.1f HRZE %6.1f (HPMZ %+.0f%% fewer) | P(any) %.3f%% vs %.3f%% | P(rif) %.4f%% vs %.4f%%\n",
            r.basis, r.MSW_days_HPMZ, r.MSW_days_HRZE, r.HPMZ_pct_fewer,
            r.P_any_HPMZ_pct, r.P_any_HRZE_pct, r.P_rifamycin_HPMZ_pct, r.P_rifamycin_HRZE_pct)
end
