"""
CYP-mediated reactive metabolite formation from INH.
INH -> acetylisoniazid (NAT2) -> acetylhydrazine -> toxic intermediates (CYP2E1).
Rifampicin induces CYP2E1, accelerating INH toxicity. Rifapentine induces less.
"""
module ReactiveMetabolites

using DifferentialEquations

export MetabolismParams, inh_metabolism!, solve_metabolism

struct MetabolismParams
    NAT2_Vmax::Float64     # NAT2 acetylation Vmax (nmol/min/mg)
    NAT2_Km::Float64       # NAT2 Km (uM)
    CYP2E1_Vmax::Float64  # CYP2E1 oxidation Vmax (nmol/min/mg)
    CYP2E1_Km::Float64    # CYP2E1 Km (uM)
    CYP2E1_induction::Float64  # fold-induction by rifamycin
    hydrolysis_rate::Float64   # acetylisoniazid -> acetylhydrazine (1/h)
    reactive_clearance::Float64 # reactive metabolite elimination (1/h)
end

function inh_metabolism!(du, u, p::MetabolismParams, t)
    INH, AcINH, AcHz, reactive = u

    # NAT2: INH -> acetylisoniazid
    v_nat2 = p.NAT2_Vmax * INH / (p.NAT2_Km + INH)

    # Hydrolysis: acetylisoniazid -> acetylhydrazine
    v_hydrol = p.hydrolysis_rate * AcINH

    # CYP2E1 (induced): acetylhydrazine -> reactive metabolite
    CYP2E1_Vmax_eff = p.CYP2E1_Vmax * p.CYP2E1_induction
    v_cyp = CYP2E1_Vmax_eff * AcHz / (p.CYP2E1_Km + AcHz)

    du[1] = -v_nat2                          # INH consumed
    du[2] = v_nat2 - v_hydrol                # acetylisoniazid
    du[3] = v_hydrol - v_cyp                 # acetylhydrazine
    du[4] = v_cyp - p.reactive_clearance * reactive  # reactive metabolite
end

end # module
