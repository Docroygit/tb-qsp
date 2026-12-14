"""
Lesion-Compartment Pharmacokinetics (Module 6).

Transforms systemic plasma concentrations into site-of-action concentrations
across distinct TB lesion compartments, accounting for protein binding and
tissue-specific penetration coefficients.

Compartments:
  cellular_granuloma — vascularized, immune-active granuloma rim
  cavity_wall        — fibrotic wall surrounding cavities
  caseum             — avascular necrotic core (passive diffusion only)
  macrophage         — phagolysosome interior

Key data sources:
  Sarathy et al. Sci Transl Med 2018 (rifamycin penetration coefficients)
  Prideaux et al. Nat Med 2015 (drug distribution in human lesions)
  Zimmerman et al. AAC 2017 (ethambutol partitioning)
  Sarathy et al. AAC 2019 (fluoroquinolone lesion penetration)
"""
module LesionPK

using CSV, DataFrames

export LesionPenetrationParams, load_lesion_params,
       lesion_concentration, all_lesion_concentrations,
       site_concentration_for_subpop,
       COMPARTMENTS, COMPARTMENT_TO_SUBPOP, SUBPOP_COMPARTMENT

"""The four lesion compartments modeled."""
const COMPARTMENTS = [:cellular_granuloma, :cavity_wall, :caseum, :macrophage]

"""
Mapping from lesion compartment to dominant bacterial subpopulation(s).
Used by the bacterial dynamics module to select the appropriate local
drug concentration for each kill term.
"""
const COMPARTMENT_TO_SUBPOP = Dict(
    :cellular_granuloma => [:replicating],          # B_r: actively growing bacteria
    :cavity_wall        => [:replicating],          # B_r at cavity surface
    :caseum             => [:nonreplicating],       # B_nr: dormant in acidic necrosis
    :macrophage         => [:intracellular, :persister],  # B_i and B_p
)

"""
Inverse: which compartment governs drug kill for each subpopulation.
"""
const SUBPOP_COMPARTMENT = Dict(
    :replicating    => :cellular_granuloma,
    :nonreplicating => :caseum,
    :intracellular  => :macrophage,
    :persister      => :macrophage,
)

struct LesionPenetrationParams
    Kp::Float64     # lesion-to-plasma penetration coefficient (on free-drug basis)
    fu::Float64     # fraction unbound in plasma
end

"""
    lesion_concentration(C_plasma, p::LesionPenetrationParams)

Compute the free drug concentration at a lesion site:
    C_site = C_plasma × fu × Kp
"""
function lesion_concentration(C_plasma::Float64, p::LesionPenetrationParams)
    return C_plasma * p.fu * p.Kp
end

"""
    load_lesion_params(filepath) → Dict{(Symbol,Symbol), LesionPenetrationParams}

Load penetration parameters from CSV. Returns a dictionary keyed by
(drug, compartment) tuples.
"""
function load_lesion_params(filepath::String)
    df = CSV.read(filepath, DataFrame)
    params = Dict{Tuple{Symbol,Symbol},LesionPenetrationParams}()
    for row in eachrow(df)
        key = (Symbol(row.drug), Symbol(row.compartment))
        params[key] = LesionPenetrationParams(
            Float64(row.Kp_free_basis),
            Float64(row.fu)
        )
    end
    return params
end

"""
    all_lesion_concentrations(C_plasma_dict, lesion_params) → Dict{(Symbol,Symbol), Float64}

Given a dictionary of total plasma concentrations {drug => C_plasma},
compute free lesion concentrations for every (drug, compartment) pair.
"""
function all_lesion_concentrations(
    C_plasma::Dict{Symbol,Float64},
    lesion_params::Dict{Tuple{Symbol,Symbol},LesionPenetrationParams}
)
    result = Dict{Tuple{Symbol,Symbol},Float64}()
    for ((drug, compartment), p) in lesion_params
        if haskey(C_plasma, drug)
            result[(drug, compartment)] = lesion_concentration(C_plasma[drug], p)
        end
    end
    return result
end

"""
    site_concentration_for_subpop(drug, subpop, C_plasma, lesion_params)

Convenience: look up the effective free concentration of `drug` at the lesion
site where `subpop` resides.
"""
function site_concentration_for_subpop(
    drug::Symbol,
    subpop::Symbol,
    C_plasma::Float64,
    lesion_params::Dict{Tuple{Symbol,Symbol},LesionPenetrationParams}
)
    compartment = SUBPOP_COMPARTMENT[subpop]
    key = (drug, compartment)
    haskey(lesion_params, key) || return C_plasma  # fallback to plasma if no data
    return lesion_concentration(C_plasma, lesion_params[key])
end

end # module
