"""
Immune system interaction with Mtb bacterial populations.

Upgraded from constant kill rates to a dynamic immune capacity model:
- Immune killing scales with activated macrophages and T cells
- Capacity is diluted when total bacterial burden is high (immune system
  fights on multiple fronts)
- As drugs clear some compartments, freed capacity concentrates on survivors
- Post-treatment: immune surveillance determines whether caseum-emerging
  bacteria are intercepted or cause relapse

Key references:
  Gideon et al. PLoS Pathog 2015 — granuloma sterilization depends on
    local balance of pro/anti-inflammatory cytokines
  Marino et al. J Theor Biol 2004 — ODE model of Mtb immune containment
  Latent TB equilibrium — stable coexistence of bacteria and immune response
"""
module ImmuneInteraction

export ImmuneParams, ImmuneState,
       adaptive_kill_rate, macrophage_kill_rate,
       immune_kill_rate, update_immune_state!,
       default_immune_params

"""
Parameters for the dynamic immune model.

k_immune_max:  maximum per-capita immune kill rate when the immune system
               is fully focused on one compartment (1/day)
alpha:         burden-scaling parameter — higher α means immune capacity
               is diluted more steeply with increasing bacterial load
T_cells:       circulating CD4+ T cell count (cells/μL); set to ~500 for
               immunocompetent hosts
M_activated_baseline: baseline activated macrophage fraction (0-1)
B_containment: bacterial burden below which immune system can contain
               residual bacteria without drugs (CFU); corresponds to
               the latent TB equilibrium
sigma_reactivation: rate at which caseum-resident bacteria stochastically
               emerge into vascularized compartments (1/day)
"""
struct ImmuneParams
    k_immune_max::Float64           # max immune kill rate (1/day)
    alpha::Float64                  # burden dilution scaling
    T_cells::Float64                # CD4+ T cells (cells/μL)
    T_cell_half_max::Float64        # T cells for half-max immune effect
    M_activated_baseline::Float64   # baseline activated macrophage fraction
    B_containment::Float64          # immune containment threshold (CFU)
    sigma_reactivation::Float64     # caseum reactivation rate (1/day)
end

"""
Dynamic immune state tracked during simulation.
Updated each timestep based on current bacterial burden.
"""
mutable struct ImmuneState
    M_activated::Float64    # current activated macrophage fraction
    immune_capacity::Float64  # current available immune capacity (0-1)
end

function default_immune_params()
    ImmuneParams(
        0.05,    # k_immune_max: calibrate to latent TB equilibrium
        1e-7,    # alpha: calibrate — determines how steeply burden dilutes capacity
        500.0,   # T_cells: immunocompetent adult
        300.0,   # T_cell_half_max: T cell count for half-max killing
        0.3,     # M_activated_baseline: 30% of macrophages activated at steady state
        1e4,     # B_containment: ~10^4 CFU — below this, immune system wins
        0.001    # sigma_reactivation: ~1 bacterium per 1000 caseum bacteria per day
    )
end

"""
    adaptive_kill_rate(T_cells, p)

T-cell–mediated killing: saturating function of T cell count.
"""
function adaptive_kill_rate(T_cells::Float64, p::ImmuneParams)
    return p.k_immune_max * T_cells / (p.T_cell_half_max + T_cells)
end

"""
    macrophage_kill_rate(B_total, p)

Macrophage-mediated killing: decreases as total burden increases
(macrophages become saturated / exhausted).
"""
function macrophage_kill_rate(B_total::Float64, p::ImmuneParams)
    return p.k_immune_max * p.M_activated_baseline / (1.0 + p.alpha * B_total)
end

"""
    immune_kill_rate(B_total, p)

Combined immune kill rate for a single bacterial subpopulation.
Total capacity = T-cell component + macrophage component, both diluted
by total bacterial burden across all compartments.

The key mechanism: when B_total is high, immune capacity per compartment
is low. As drugs clear B_i and B_p, capacity frees up and concentrates
on surviving populations (B_nr in caseum).
"""
function immune_kill_rate(B_total::Float64, p::ImmuneParams)
    T_component = adaptive_kill_rate(p.T_cells, p)
    M_component = macrophage_kill_rate(B_total, p)
    return T_component + M_component
end

"""
    update_immune_state!(state, B_total, p)

Update the dynamic immune state based on current total burden.
Called each ODE timestep.
"""
function update_immune_state!(state::ImmuneState, B_total::Float64, p::ImmuneParams)
    # Macrophage activation increases with bacterial stimulation (up to a point)
    state.M_activated = p.M_activated_baseline + 0.5 * (1.0 - p.M_activated_baseline) *
                        B_total / (1e6 + B_total)

    # Overall immune capacity: high when burden is low, low when burden is high
    state.immune_capacity = 1.0 / (1.0 + p.alpha * B_total)
end

end # module
