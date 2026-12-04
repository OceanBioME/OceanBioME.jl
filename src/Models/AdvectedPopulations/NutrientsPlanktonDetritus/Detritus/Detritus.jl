module DetritusModels

export Detritus, DissolvedParticulate, InstantRemineralisationDetritus, CarbonNitrogenDissolvedParticulate

using Adapt
using Oceananigans.Grids: AbstractGrid
using OceanBioME: setup_velocity_fields, ExplicitSinking, ImplicitSinking, compute_implicit_sinking!

import OceanBioME: implicit_sinking_production

using ..NutrientsPlanktonDetritusModels:
    NutrientsPlanktonDetritus,
    NPD,
    carbon_ratio,
    nitrogen_ratio,
    phosphate_ratio,
    iron_ratio,
    silicon_ratio,
    calcium_carbonate_rain_ratio,
    hard_organic_production,
    hard_organic_remineralisation,
    sinking_flux_into,
    organic_matter_mass_per_carbon,
    nmol_per_cm²_per_mmol_per_m²

import ..NutrientsPlanktonDetritusModels: dissolved_waste, solid_waste, calcium_carbonate_dissolution, inorganic_waste, nutrient_uptake,
                                          sinking_particle_mass_flux, stores_sinking_flux, hard_organic_carbon_ratio,
                                          particulate_remineralisation

using ..NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients,
    SingleTracerNutrient,
    NitrateAmmonia

using ..NutrientsPlanktonDetritusModels.InorganicCarbonModels: NPD_ICC

import Adapt: adapt_structure
import Base: summary, show

import Oceananigans.Biogeochemistry:
    required_biogeochemical_tracers,
    required_biogeochemical_auxiliary_fields,
    biogeochemical_auxiliary_fields,
    biogeochemical_drift_velocity,
    update_biogeochemical_state!

import ..NutrientsPlanktonDetritusModels:
    inorganic_nitrogen_waste,
    inorganic_phosphate_waste,
    inorganic_iron_waste,
    inorganic_silicon_waste,
    component_tendency,
    component_drift_velocity,
    implicit_floor_fluxes

"""
    AbstractSinkingDetritus{SK}

Abstract supertype for detritus models that carry a `sinking :: SK` field, where `SK` is either
[`ExplicitSinking`](@ref) or [`ImplicitSinking`](@ref). Provides a shared
`update_biogeochemical_state!` implementation for implicit sinking.
"""
abstract type AbstractSinkingDetritus{SK} end

include("defaults.jl")
include("instant_remineralisation.jl")
include("single_detritus.jl")
include("single_element.jl")
include("carbon_nitrogen.jl")

update_biogeochemical_state!(model, detritus::AbstractSinkingDetritus{<:ImplicitSinking}, npd::NutrientsPlanktonDetritus) =
    compute_implicit_sinking!(model, detritus.sinking, detritus, npd)

implicit_floor_fluxes(detritus::AbstractSinkingDetritus, npd::NutrientsPlanktonDetritus) =
    class_floor_fluxes(detritus.sinking)

class_floor_fluxes(sinking::ImplicitSinking) = sinking.floor_flux
class_floor_fluxes(::ExplicitSinking) = NamedTuple()

# each particulate class also takes its share of the hard organic matter leaving with the calcium carbonate, whether
# it sinks implicitly or as a tracer
function implicit_floor_fluxes(detritus::DissolvedParticulate{<:Any, M, <:Any, PN}, npd::NPD_ICC) where {M, PN}
    inorganic_carbon = npd.inorganic_carbon

    hard_organic_floor_flux = inorganic_carbon.hard_organic_carbon_ratio / carbon_ratio(npd.plankton, npd) *
                              sum(values(inorganic_carbon.sinking.floor_flux))

    floor_fluxes = class_floor_fluxes(detritus.sinking)

    return NamedTuple{PN}(ntuple(m -> get(floor_fluxes, PN[m], 0) +
                                      detritus.particulate_waste_partitioning[m] * hard_organic_floor_flux, M))
end

# The sinking organic matter mass for `SimpleIron`'s `ParticleScavenging`, from the stored implicit sinking flux of
# single element detritus (in the plankton's units, so the plankton's carbon ratio gives its carbon)
const FluxStoringImplicitSinking = ImplicitSinking{<:Any, <:Any, <:Any, <:Any, <:NamedTuple}

const FluxStoringSingleElementDetritus = Union{Detritus{<:Any, <:FluxStoringImplicitSinking},
                                               DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:FluxStoringImplicitSinking}}

stores_sinking_flux(::FluxStoringSingleElementDetritus) = true

@inline sinking_particle_mass_flux(i, j, k, grid, detritus::FluxStoringSingleElementDetritus, bgc::NPD{FT}) where FT =
    sinking_flux_into(i, j, k, detritus.sinking.flux) * carbon_ratio(bgc.plankton, bgc) *
    convert(FT, nmol_per_cm²_per_mmol_per_m² * organic_matter_mass_per_carbon)

end # module
