"""
Population PK models for all drugs in HPMZ and HRZE regimens.
Two-compartment models with first-order absorption.
"""
module PopPK

using DifferentialEquations, DiffEqCallbacks, CSV, DataFrames

export IsoniazidPK, RifapentinePK, RifampicinPK, PyrazinamidePK,
       MoxifloxacinPK, EthambutolPK, TwoCompartmentParams,
       RifapentineParams, solve_pk, solve_rpt_pk, rpt_bioavailability,
       get_concentration_profile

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

struct RifapentineParams
    ka::Float64
    CL_ss::Float64       # steady-state CL/F after auto-induction (L/h)
    CL_single::Float64   # single-dose CL/F before auto-induction (L/h)
    Vc::Float64
    dose::Float64
    tau::Float64
    F_ref::Float64       # bioavailability at reference dose (300 mg)
    F_dose_slope::Float64 # change in F per 100 mg above reference
    dose_ref::Float64    # reference dose for F calculation (mg)
    t_induction::Float64 # time to full auto-induction (hours)
end

function rpt_bioavailability(p::RifapentineParams)
    p.F_ref + p.F_dose_slope * (p.dose - p.dose_ref) / 100.0
end

function rpt_clearance(p::RifapentineParams, t_h::Float64)
    frac = clamp(t_h / p.t_induction, 0.0, 1.0)
    return p.CL_single + frac * (p.CL_ss - p.CL_single)
end

function rpt_one_compartment!(du, u, p::RifapentineParams, t)
    A_gut, A_central = u[1], u[2]
    CL_t = rpt_clearance(p, t)
    du[1] = -p.ka * A_gut
    du[2] = p.ka * A_gut - (CL_t / p.Vc) * A_central
    if length(u) > 2
        du[3] = 0.0
    end
end

function solve_rpt_pk(p::RifapentineParams, tspan, n_doses; saveat=0.1)
    F_eff = rpt_bioavailability(p)
    u0 = [F_eff * p.dose, 0.0, 0.0]
    dose_times = collect(p.tau:p.tau:(n_doses-1)*p.tau)
    affect!(integrator) = begin
        integrator.u[1] += rpt_bioavailability(integrator.p) * integrator.p.dose
    end
    cb = PresetTimeCallback(dose_times, affect!)
    prob = ODEProblem(rpt_one_compartment!, u0, tspan, p)
    solve(prob, Tsit5(); callback=cb, saveat=saveat)
end

end # module
