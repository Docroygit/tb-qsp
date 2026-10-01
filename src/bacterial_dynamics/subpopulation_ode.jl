"""
Within-host Mtb bacterial subpopulation dynamics.
4-state model: Replicating (Br), Non-replicating (Bnr), Intracellular (Bi), Persister (Bp).
"""
module BacterialDynamics

using DifferentialEquations

export BacterialParams, bacterial_dynamics!, solve_bacterial

struct BacterialParams
    g_r::Float64        # replicating growth rate (1/day)
    K::Float64          # carrying capacity (CFU)
    mu_rn::Float64      # replicating -> non-replicating transition rate
    mu_nr::Float64      # non-replicating -> replicating transition rate
    phi_i::Float64      # macrophage uptake rate (extracellular -> intracellular)
    phi_e::Float64      # macrophage release rate (intracellular -> extracellular)
    sigma_rp::Float64   # replicating -> persister switching rate
    sigma_pr::Float64   # persister -> replicating resuscitation rate
    sigma_np::Float64   # non-replicating -> persister rate
    sigma_pn::Float64   # persister -> non-replicating rate
    immune_r::Float64   # immune kill rate for replicating (adaptive)
    immune_i::Float64   # immune kill rate for intracellular (macrophage)
end

function emax_kill(C, kmax, EC50, gamma)
    return kmax * C^gamma / (EC50^gamma + C^gamma)
end

function bacterial_dynamics!(du, u, p, t)
    Br, Bnr, Bi, Bp = u
    params, drug_conc_fn = p

    C = drug_conc_fn(t)  # returns named tuple of drug concentrations
    B_total = Br + Bnr + Bi + Bp

    # Drug kill rates for each subpopulation (summed over all drugs)
    kill_r = sum_drug_kills(C, :replicating)
    kill_nr = sum_drug_kills(C, :nonreplicating)
    kill_i = sum_drug_kills(C, :intracellular)
    kill_p = sum_drug_kills(C, :persister)

    # Replicating
    du[1] = params.g_r * Br * (1.0 - B_total / params.K) -
            kill_r * Br -
            params.mu_rn * Br + params.mu_nr * Bnr -
            params.phi_i * Br + params.phi_e * Bi -
            params.sigma_rp * Br + params.sigma_pr * Bp -
            params.immune_r * Br

    # Non-replicating
    du[2] = params.mu_rn * Br - params.mu_nr * Bnr -
            kill_nr * Bnr -
            params.sigma_np * Bnr + params.sigma_pn * Bp

    # Intracellular
    du[3] = params.phi_i * Br - params.phi_e * Bi -
            kill_i * Bi -
            params.immune_i * Bi

    # Persister
    du[4] = params.sigma_rp * Br + params.sigma_np * Bnr -
            params.sigma_pr * Bp - params.sigma_pn * Bp -
            kill_p * Bp
end

function default_bacterial_params()
    BacterialParams(
        0.03,    # g_r: ~24h doubling time
        1e9,     # K: carrying capacity
        0.01,    # mu_rn
        0.005,   # mu_nr
        0.02,    # phi_i: macrophage uptake
        0.005,   # phi_e: macrophage release
        0.001,   # sigma_rp: persister formation
        0.0005,  # sigma_pr: persister resuscitation
        0.001,   # sigma_np
        0.0003,  # sigma_pn
        0.01,    # immune_r
        0.005    # immune_i
    )
end

end # module
