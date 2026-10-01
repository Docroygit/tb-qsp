"""
GSH/ROS dynamics and oxidative stress model.
Integrating node for reactive metabolite burden and mitochondrial dysfunction.
"""
module OxidativeStress

using DifferentialEquations

export OxStressParams, oxidative_stress!

struct OxStressParams
    GSH_synthesis::Float64     # GSH synthesis rate (mM/h)
    GSH_baseline::Float64      # baseline GSH (mM)
    GSH_depletion_threshold::Float64  # threshold for escalated injury (mM)
    ROS_baseline::Float64      # baseline ROS (relative)
    ROS_clearance::Float64     # ROS clearance rate (1/h)
    Nrf2_activation_EC50::Float64  # GSH level for Nrf2 activation
    reactive_metabolite_GSH_rate::Float64  # reactive metabolite-GSH conjugation rate
end

function oxidative_stress!(du, u, p::OxStressParams, t,
                           reactive_metabolite::Float64,
                           mitochondrial_ROS::Float64)
    GSH, ROS, Nrf2 = u

    # GSH dynamics
    GSH_conjugation = p.reactive_metabolite_GSH_rate * reactive_metabolite * GSH
    Nrf2_upregulation = 1.0 + 2.0 * Nrf2  # Nrf2 increases GSH synthesis
    du[1] = p.GSH_synthesis * Nrf2_upregulation - GSH_conjugation -
            0.01 * (GSH - p.GSH_baseline)  # homeostatic term

    # ROS dynamics
    du[2] = mitochondrial_ROS + reactive_metabolite * 0.5 -
            p.ROS_clearance * ROS * (GSH / p.GSH_baseline)

    # Nrf2 activation (low GSH triggers Nrf2)
    du[3] = max(0.0, (p.Nrf2_activation_EC50 - GSH)) * 0.1 - 0.05 * Nrf2
end

end # module
