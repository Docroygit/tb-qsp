"""
Drug concentration-dependent kill rates for each drug-subpopulation pair.
Emax (sigmoidal) model: k_kill = kmax * C^gamma / (EC50^gamma + C^gamma)
"""
module DrugKillRates

using CSV, DataFrames

export KillRateParams, emax_kill, load_kill_params, total_kill_rate

struct KillRateParams
    kmax::Float64   # maximum kill rate (1/day)
    EC50::Float64   # concentration for half-max kill (ug/mL)
    gamma::Float64  # Hill coefficient
end

function emax_kill(C::Float64, p::KillRateParams)
    C <= 0.0 && return 0.0
    return p.kmax * C^p.gamma / (p.EC50^p.gamma + C^p.gamma)
end

function total_kill_rate(concentrations::Dict{Symbol,Float64},
                         kill_params::Dict{Tuple{Symbol,Symbol},KillRateParams},
                         subpop::Symbol)
    total = 0.0
    for (drug, conc) in concentrations
        key = (drug, subpop)
        if haskey(kill_params, key)
            total += emax_kill(conc, kill_params[key])
        end
    end
    return total
end

function load_kill_params(filepath::String)
    df = CSV.read(filepath, DataFrame)
    params = Dict{Tuple{Symbol,Symbol},KillRateParams}()
    for row in eachrow(df)
        key = (Symbol(row.drug), Symbol(row.subpopulation))
        params[key] = KillRateParams(row.kmax_per_day, row.EC50_ug_mL, row.hill_gamma)
    end
    return params
end

end # module
