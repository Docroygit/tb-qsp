"""
Hepatocyte viability model: necrosis, apoptosis, ALT release, liver regeneration.
Integrates outputs from reactive metabolite, bile acid, and oxidative stress modules.
"""
module HepatocyteViability

export ViabilityParams, hepatocyte_dynamics!, compute_alt_elevation

struct ViabilityParams
    necrosis_rate_ROS::Float64      # ROS-driven necrosis rate
    necrosis_rate_bile::Float64     # bile acid-driven necrosis rate
    apoptosis_rate_mito::Float64   # mitochondrial apoptosis rate
    ALT_release_per_necrosis::Float64  # ALT release per fraction necrotic
    ALT_clearance::Float64         # plasma ALT clearance (1/h)
    ALT_baseline::Float64          # baseline ALT (U/L)
    regeneration_rate::Float64     # hepatocyte regeneration (fraction/day)
    viable_fraction_init::Float64  # initial viable hepatocyte fraction
end

function hepatocyte_dynamics!(du, u, p::ViabilityParams, t,
                               ROS::Float64, bile_acid::Float64,
                               mito_stress::Float64)
    viable, ALT_plasma = u

    necrosis = p.necrosis_rate_ROS * max(0.0, ROS - 1.5) * viable +
               p.necrosis_rate_bile * max(0.0, bile_acid - 50.0) * viable
    apoptosis = p.apoptosis_rate_mito * max(0.0, mito_stress - 2.0) * viable
    regeneration = p.regeneration_rate * (1.0 - viable)

    du[1] = -necrosis - apoptosis + regeneration
    du[2] = p.ALT_release_per_necrosis * (necrosis + apoptosis) * 1000.0 -
            p.ALT_clearance * (ALT_plasma - p.ALT_baseline)
end

function compute_alt_elevation(ALT_timeseries, threshold_factor=3.0, ULN=40.0)
    threshold = threshold_factor * ULN
    peak_ALT = maximum(ALT_timeseries)
    exceeded = peak_ALT > threshold
    return (peak_ALT=peak_ALT, threshold=threshold, exceeded=exceeded)
end

end # module
