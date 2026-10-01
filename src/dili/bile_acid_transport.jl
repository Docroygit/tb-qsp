"""
Bile acid transporter inhibition model.
BSEP and MRP2 inhibition by rifamycins -> cholestatic injury.
"""
module BileAcidTransport

export TransporterParams, bsep_activity, mrp2_activity, bile_acid_accumulation

struct TransporterParams
    BSEP_baseline::Float64  # baseline BSEP activity (relative)
    MRP2_baseline::Float64  # baseline MRP2 activity (relative)
    BSEP_IC50::Float64      # IC50 for BSEP inhibition (uM)
    MRP2_IC50::Float64      # IC50 for MRP2 inhibition (uM)
    bile_acid_synthesis::Float64  # bile acid synthesis rate
    bile_acid_toxicity_threshold::Float64  # threshold for cholestatic injury
end

function bsep_activity(C_drug::Float64, p::TransporterParams)
    return p.BSEP_baseline / (1.0 + C_drug / p.BSEP_IC50)
end

function mrp2_activity(C_drug::Float64, p::TransporterParams)
    return p.MRP2_baseline / (1.0 + C_drug / p.MRP2_IC50)
end

function bile_acid_accumulation(C_drug::Float64, p::TransporterParams, dt::Float64)
    efflux = bsep_activity(C_drug, p) + mrp2_activity(C_drug, p)
    net_accumulation = p.bile_acid_synthesis - efflux
    return max(0.0, net_accumulation * dt)
end

end # module
