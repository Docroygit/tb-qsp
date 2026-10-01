"""
HIV-mediated immune modulation of TB bacterial dynamics.
Models CD4 recovery under ART and its impact on Mtb killing.
"""
module ImmuneHIV

using DifferentialEquations

export HIVImmuneParams, cd4_dynamics!, immune_kill_modifier

struct HIVImmuneParams
    CD4_nadir::Float64          # baseline CD4 at ART start (cells/uL)
    CD4_recovery_rate::Float64  # cells/uL/day recovery rate
    CD4_plateau::Float64        # steady-state CD4 on ART (cells/uL)
    macrophage_impairment::Float64  # fractional reduction in Mtb killing (0-1)
    CD4_threshold_immune::Float64   # CD4 below which adaptive immunity is severely impaired
end

function cd4_dynamics!(du, u, p::HIVImmuneParams, t)
    CD4 = u[1]
    du[1] = p.CD4_recovery_rate * (1.0 - CD4 / p.CD4_plateau)
end

function immune_kill_modifier(CD4::Float64, p::HIVImmuneParams)
    adaptive_fraction = min(1.0, CD4 / 500.0)
    macrophage_fraction = 1.0 - p.macrophage_impairment
    return adaptive_fraction * macrophage_fraction
end

end # module
