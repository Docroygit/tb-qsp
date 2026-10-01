"""
CYP3A4/UGT1A1 enzyme induction dynamics by rifamycins.
Models the time-course of enzyme induction and its effect on ARV metabolism.
"""
module DDI_CYP

using DifferentialEquations

export CYPInductionParams, cyp_induction!, steady_state_fold

struct CYPInductionParams
    Emax::Float64       # maximal fold-induction
    EC50::Float64       # inducer concentration for half-max induction (uM)
    kdeg::Float64       # enzyme degradation rate (1/h)
    ksyn_baseline::Float64  # baseline enzyme synthesis rate
end

function cyp_induction!(du, u, p::CYPInductionParams, t, C_inducer::Float64)
    enzyme = u[1]

    induction_fold = 1.0 + (p.Emax - 1.0) * C_inducer / (p.EC50 + C_inducer)
    ksyn = p.ksyn_baseline * induction_fold

    du[1] = ksyn - p.kdeg * enzyme
end

function steady_state_fold(C_inducer::Float64, p::CYPInductionParams)
    return 1.0 + (p.Emax - 1.0) * C_inducer / (p.EC50 + C_inducer)
end

end # module
