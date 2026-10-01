"""
Plausibility filtering for virtual population.
Retains only virtual patients whose simulated outcomes fall within
clinically observed ranges from Study 31.
"""
module PlausibilityFilter

export ClinicalConstraints, filter_vpop

struct ClinicalConstraints
    sputum_conversion_week8_range::Tuple{Float64,Float64}  # (min, max) fraction
    relapse_12month_range::Tuple{Float64,Float64}          # (min, max) fraction
    peak_ALT_95pct_ULN_max::Float64                        # max 95th percentile ALT/ULN
end

function default_constraints()
    ClinicalConstraints(
        (0.75, 0.95),   # 75-95% sputum conversion by week 8
        (0.05, 0.20),   # 5-20% unfavorable outcomes at 12 months
        5.0             # 95th percentile peak ALT < 5x ULN
    )
end

function filter_vpop(simulated_outcomes, constraints::ClinicalConstraints)
    n = length(simulated_outcomes)
    plausible = trues(n)

    for i in 1:n
        outcome = simulated_outcomes[i]
        if !isnothing(outcome.sputum_conversion_week8)
            if !(constraints.sputum_conversion_week8_range[1] <=
                 outcome.sputum_conversion_week8 <=
                 constraints.sputum_conversion_week8_range[2])
                plausible[i] = false
            end
        end
    end

    n_retained = sum(plausible)
    println("Retained $n_retained / $n virtual patients ($(round(100*n_retained/n, digits=1))%)")
    return plausible
end

end # module
