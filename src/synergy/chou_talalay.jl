"""
Chou-Talalay Combination Index (CI) for multi-drug synergy quantification.
CI < 1 = synergy, CI = 1 = additivity, CI > 1 = antagonism.
"""
module ChouTalalay

export combination_index, dose_for_effect, ci_interpretation

"""
    dose_for_effect(Dm, m, fa)

Median-effect equation inverted: the single-agent dose Dx that alone produces
fractional effect `fa`, i.e. Dx = Dm·(fa/(1−fa))^(1/m).
"""
function dose_for_effect(Dm::Float64, m::Float64, fa::Float64)
    0.0 < fa < 1.0 || error("fractional effect fa must be in (0, 1), got $fa")
    return Dm * (fa / (1.0 - fa))^(1.0 / m)
end

"""
    combination_index(concentrations, Dm_values, hill_slopes, effect_observed, effect_max=1.0)

Chou-Talalay CI = Σ Cᵢ / Dx,ᵢ, where Cᵢ is drug i's concentration in the combination
and Dx,ᵢ the single-agent dose giving the same fractional effect fa = effect_observed/effect_max.
"""
function combination_index(concentrations::Vector{Float64},
                            Dm_values::Vector{Float64},
                            hill_slopes::Vector{Float64},
                            effect_observed::Float64,
                            effect_max::Float64=1.0)
    length(concentrations) == length(Dm_values) == length(hill_slopes) ||
        error("concentrations, Dm and hill_slope vectors must be same length")

    fa = effect_observed / effect_max
    CI = 0.0
    for i in eachindex(concentrations)
        CI += concentrations[i] / dose_for_effect(Dm_values[i], hill_slopes[i], fa)
    end
    return CI
end

function ci_interpretation(CI::Float64; n_drugs::Int=2)
    CI < 0.1  && return "very strong synergy"
    CI < 0.3  && return "strong synergy"
    CI < 0.7  && return "synergy"
    CI < 0.85 && return "moderate synergy"
    CI < 0.9  && return "slight synergy"
    CI < 1.1  && return "nearly additive"
    CI < 1.2  && return "slight sub-additivity"
    CI < 1.45 && return "moderate sub-additivity"
    if n_drugs >= 3
        CI < 3.3 && return "sub-additive (Emax ceiling)"
        return "sub-additive (Emax ceiling, multi-drug)"
    end
    CI < 3.3  && return "antagonism"
    return "strong antagonism"
end

end # module
