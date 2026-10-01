"""
IRIS (Immune Reconstitution Inflammatory Syndrome) risk model.
Probability depends on baseline CD4, rate of immune recovery, and Mtb antigen burden.
"""
module IRISModel

export iris_probability

function iris_probability(CD4_baseline::Float64,
                          CD4_recovery_rate::Float64,
                          bacterial_burden_log10::Float64)
    base_risk = if CD4_baseline < 200
        0.15
    elseif CD4_baseline < 350
        0.05
    else
        0.02
    end

    recovery_modifier = min(2.0, CD4_recovery_rate / 50.0)
    burden_modifier = max(0.5, bacterial_burden_log10 / 8.0)

    return min(0.5, base_risk * recovery_modifier * burden_modifier)
end

end # module
