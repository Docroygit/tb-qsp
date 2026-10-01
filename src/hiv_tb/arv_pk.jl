"""
ARV PK models (dolutegravir, efavirenz) with rifamycin-mediated DDI.
Predicts ARV trough concentrations relative to efficacy thresholds.
"""
module ARV_PK

export DTG_params, EFV_params, arv_trough_with_ddi

struct ARVParams
    CL_baseline::Float64    # baseline clearance (L/h)
    Vc::Float64             # central volume (L)
    dose::Float64           # dose (mg)
    tau::Float64            # dosing interval (h)
    F::Float64              # bioavailability
    IC90_pa::Float64        # protein-adjusted IC90 (ug/mL)
    CYP_fraction::Float64  # fraction of CL mediated by CYP3A4/UGT
end

function arv_trough_with_ddi(p::ARVParams, cyp_fold_induction::Float64)
    CL_induced = p.CL_baseline * (1.0 + p.CYP_fraction * (cyp_fold_induction - 1.0))
    ke = CL_induced / p.Vc
    C_trough = (p.F * p.dose / p.Vc) * exp(-ke * p.tau) / (1.0 - exp(-ke * p.tau))
    above_ic90 = C_trough > p.IC90_pa
    return (C_trough=C_trough, IC90=p.IC90_pa, above_threshold=above_ic90,
            fold_CL_increase=CL_induced/p.CL_baseline)
end

DTG_params() = ARVParams(1.0, 17.4, 50.0, 24.0, 0.64, 0.064, 0.75)
EFV_params() = ARVParams(0.18, 252.0, 600.0, 24.0, 0.45, 0.051, 0.40)

end # module
