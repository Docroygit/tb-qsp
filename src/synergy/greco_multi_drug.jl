"""
Greco interaction model for 4-drug combinations.
Parameterizes pairwise interaction terms alpha_ij.
"""
module GrecoMultiDrug

export greco_interaction, fit_interaction_params

function greco_effect(concentrations::Vector{Float64},
                      IC50s::Vector{Float64},
                      gammas::Vector{Float64},
                      alphas::Matrix{Float64})
    n = length(concentrations)
    numerator = 0.0
    for i in 1:n
        numerator += (concentrations[i] / IC50s[i])^gammas[i]
        for j in (i+1):n
            numerator += alphas[i,j] *
                (concentrations[i] / IC50s[i])^(gammas[i]/2) *
                (concentrations[j] / IC50s[j])^(gammas[j]/2)
        end
    end
    effect = numerator / (1.0 + numerator)
    return effect
end

end # module
