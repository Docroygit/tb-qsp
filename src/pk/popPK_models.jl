"""
Population PK models for all drugs in HPMZ and HRZE regimens.
Two-compartment models with first-order absorption.
"""
module PopPK

using DifferentialEquations, DiffEqCallbacks, CSV, DataFrames

export IsoniazidPK, RifapentinePK, RifampicinPK, PyrazinamidePK,
       MoxifloxacinPK, EthambutolPK, TwoCompartmentParams,
       solve_pk, get_concentration_profile

struct TwoCompartmentParams
    ka::Float64      # absorption rate (1/h)
    CL::Float64      # clearance (L/h)
    Vc::Float64      # central volume (L)
    Vp::Float64      # peripheral volume (L)
    Q::Float64       # intercompartmental clearance (L/h)
    F::Float64       # bioavailability
    dose::Float64    # dose (mg)
    tau::Float64     # dosing interval (h)
end

function two_compartment!(du, u, p::TwoCompartmentParams, t)
    A_gut, A_central, A_peripheral = u

    C_central = A_central / p.Vc

    du[1] = -p.ka * A_gut

    if p.Q == 0.0 || p.Vp == 0.0
        du[2] = p.ka * A_gut - (p.CL / p.Vc) * A_central
        du[3] = 0.0
    else
        C_peripheral = A_peripheral / p.Vp
        du[2] = p.ka * A_gut - (p.CL / p.Vc) * A_central -
                p.Q * (C_central - C_peripheral)
        du[3] = p.Q * (C_central - C_peripheral)
    end
end

function dose_callback(p::TwoCompartmentParams, n_doses::Int)
    # First dose is supplied via u0 in solve_pk; callback handles doses 2..n
    dose_times = collect(p.tau:p.tau:(n_doses-1)*p.tau)
    affect!(integrator) = integrator.u[1] += p.F * p.dose
    PresetTimeCallback(dose_times, affect!)
end

function solve_pk(params::TwoCompartmentParams, tspan, n_doses; saveat=0.1)
    u0 = [params.F * params.dose, 0.0, 0.0]
    prob = ODEProblem(two_compartment!, u0, tspan, params)
    cb = dose_callback(params, n_doses)
    solve(prob, Tsit5(); callback=cb, saveat=saveat)
end

function get_concentration_profile(sol, Vc)
    t = sol.t
    C = [sol.u[i][2] / Vc for i in eachindex(sol.u)]
    return t, C
end

# Default parameter constructors from CSV will be added during calibration

end # module
