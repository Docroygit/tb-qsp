"""
PBPK extension for hepatic drug/metabolite concentrations.
Feeds into the DILI module (Module 5).
"""
module PBPK_Liver

using DifferentialEquations

export LiverPBPKParams, liver_pbpk!, solve_liver_pbpk

struct LiverPBPKParams
    Q_liver::Float64          # hepatic blood flow (L/h), ~90 L/h
    V_liver::Float64          # liver volume (L), ~1.5 L
    fu_blood::Float64         # fraction unbound in blood
    CL_int::Float64           # intrinsic clearance (L/h)
    CYP_induction_fold::Float64  # fold-induction of CYP enzymes
    Kp_liver::Float64         # liver-to-plasma partition coefficient
end

function liver_pbpk!(du, u, p::LiverPBPKParams, t)
    C_arterial = u[1]  # from systemic PK (input)
    A_liver = u[2]     # amount in liver
    A_metabolite = u[3] # reactive metabolite in liver

    C_liver = A_liver / p.V_liver
    C_liver_unbound = C_liver * p.fu_blood / p.Kp_liver

    CL_int_induced = p.CL_int * p.CYP_induction_fold

    du[1] = 0.0  # driven by systemic PK (coupled externally)
    du[2] = p.Q_liver * (C_arterial - C_liver / p.Kp_liver) -
            CL_int_induced * C_liver_unbound * p.V_liver
    du[3] = CL_int_induced * C_liver_unbound * p.V_liver * 0.1 -
            0.05 * A_metabolite  # 10% to reactive metabolite, first-order clearance
end

end # module
