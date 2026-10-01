"""
Bliss Independence model for drug combination synergy assessment.
Evaluates whether HPMZ is more synergistic than HRZE across bacterial subpopulations.
"""
module BlissSynergy

export bliss_expected, synergy_index, combination_synergy_matrix

function bliss_expected(E_d1::Float64, E_d2::Float64)
    return E_d1 + E_d2 - E_d1 * E_d2
end

function synergy_index(E_observed::Float64, E_d1::Float64, E_d2::Float64)
    E_exp = bliss_expected(E_d1, E_d2)
    E_exp <= 0.0 && return 0.0
    return (E_observed - E_exp) / E_exp
end

function combination_synergy_matrix(drugs::Vector{Symbol},
                                     effects::Dict{Symbol,Float64},
                                     combined_effects::Dict{Tuple{Symbol,Symbol},Float64})
    n = length(drugs)
    SI = zeros(n, n)
    for i in 1:n, j in (i+1):n
        key = (drugs[i], drugs[j])
        if haskey(combined_effects, key)
            SI[i,j] = synergy_index(combined_effects[key], effects[drugs[i]], effects[drugs[j]])
            SI[j,i] = SI[i,j]
        end
    end
    return SI
end

end # module
