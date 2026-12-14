"""
    MicMpc

Single source of MIC and MPC values (µg/mL) for all scripts:
data/parameters/mic_mpc_values.csv (MIC50 and MPC50 of drug-susceptible isolates;
MPC assumed where noted in the file).
"""
module MicMpc
using CSV, DataFrames
export mic_of, mpc_of, msw_basis, window_basis, HIGH_BINDING_FU

const TABLE = let df = CSV.read(joinpath(@__DIR__, "..", "data", "parameters", "mic_mpc_values.csv"), DataFrame)
    Dict(Symbol(r.drug) => (MIC = Float64(r.MIC_ug_mL), MPC = Float64(r.MPC_ug_mL), basis = String(r.msw_basis)) for r in eachrow(df))
end

mic_of(drug) = TABLE[Symbol(drug)].MIC
mpc_of(drug) = TABLE[Symbol(drug)].MPC
"Concentration compared with MIC/MPC in the window analysis: \"free\" (C_total x fu) or \"total\"."
msw_basis(drug) = TABLE[Symbol(drug)].basis

"Drugs at or below this fraction unbound (>= 80% protein-bound) count as highly bound in the hybrid basis."
const HIGH_BINDING_FU = 0.20

"""
    window_basis(drug, fu)

Concentration basis for the window analysis. Default: the `msw_basis` column of
mic_mpc_values.csv. Sensitivity runs set the environment variable TBQSP_MSW_BASIS:
  "free"   - free concentration (C_total x fu) for every drug
  "total"  - total concentration for every drug
  "hybrid" - free for highly bound drugs (fu <= HIGH_BINDING_FU), total for the others
"""
function window_basis(drug, fu)
    o = lowercase(get(ENV, "TBQSP_MSW_BASIS", ""))
    o == "" && return msw_basis(drug)
    o == "hybrid" && return fu <= HIGH_BINDING_FU ? "free" : "total"
    o in ("free", "total") && return o
    error("TBQSP_MSW_BASIS must be free, total or hybrid (got $o)")
end
end
