module DetritusModels

export Detritus, DissolvedParticulate, InstantRemineralisationDetritus, CarbonNitrogenDissolvedParticulate, MultiElementRefractoryDissolvedParticulate
export ClassTransfers, AggregationTerm, Fragmentation, ReactivityContinuum, ImplicitBacterialRemineralisation, ImplicitBacterialIronUptake,
       SilicaDissolution, DepthDependantSinkingSpeed

using Adapt
using Oceananigans.Grids: AbstractGrid
using OceanBioME: setup_velocity_fields, ExplicitSinking, ImplicitSinking, compute_implicit_sinking!, compute_sinking_speeds!,
                  mixed_layer_depth
using OceanBioME.Light: euphotic_depth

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
    nmol_per_cm²_per_mmol_per_m²,
    tracer_name,
    solid_silicon_waste,
    particulate_iron_grazing,
    zooplankton_carbon,
    local_value,
    convert_parameter

import ..NutrientsPlanktonDetritusModels: dissolved_waste, solid_waste, calcium_carbonate_dissolution, inorganic_waste, nutrient_uptake,
                                          sinking_particle_mass_flux, stores_sinking_flux, hard_organic_carbon_ratio,
                                          particulate_remineralisation, fixed_organic_matter, class_transfer_rate,
                                          particulate_iron_production, particulate_iron_concentration, biogenic_silica_concentration

using ..NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients,
    SingleTracerNutrient,
    NitrateAmmonia,
    nitrogen_fixation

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

Supertype of the detritus components with sinking particulate classes. Their `sinking` field, of type
`SK`, is an [`ExplicitSinking`](@ref) or an [`ImplicitSinking`](@ref).
"""
abstract type AbstractSinkingDetritus{SK} end

include("defaults.jl")
include("class_transfers.jl")
include("instant_remineralisation.jl")
include("single_detritus.jl")
include("single_element.jl")
include("particle_contents.jl")
include("reactivity_continuum.jl")
include("implicit_bacterial_remineralisation.jl")
include("silica_dissolution.jl")
include("depth_dependant_sinking_speed.jl")
include("carbon_nitrogen.jl")
include("multi_element.jl")

update_sinking!(model, sinking::ImplicitSinking, detritus, npd) = compute_implicit_sinking!(model, sinking, detritus, npd)
update_sinking!(model, sinking::ExplicitSinking, detritus, npd) = compute_sinking_speeds!(model, sinking, npd)

function update_biogeochemical_state!(model, detritus::AbstractSinkingDetritus, npd::NutrientsPlanktonDetritus)
    update_column_properties!(model, detritus)

    return update_sinking!(model, detritus.sinking, detritus, npd)
end

# the particulate rates and the silica dissolution may read the sinking speeds
function update_biogeochemical_state!(model, detritus::DissolvedParticulate, npd::NutrientsPlanktonDetritus)
    update_column_properties!(model, detritus)

    compute_remineralisation_rates!(model, detritus.dissolved_remineralisation_rate, detritus, npd)
    update_sinking!(model, detritus.sinking, detritus, npd)
    compute_remineralisation_rates!(model, detritus.particulate_remineralisation_rate, detritus, npd)
    compute_silica_dissolution!(model, detritus.silica_dissolution, detritus, npd)

    return nothing
end

OceanBioME.update_column_properties!(model, c::ReactivityContinuum) = update_column_properties!(model, c.mixed_layer)

OceanBioME.update_column_properties!(model, r::ImplicitBacterialRemineralisation) =
    update_column_properties!(model, (r.mixed_layer, r.euphotic_depth))

OceanBioME.update_column_properties!(model, detritus::DissolvedParticulate) =
    update_column_properties!(model, (detritus.dissolved_remineralisation_rate, detritus.particulate_remineralisation_rate,
                                      detritus.class_transfers, detritus.sinking, detritus.silica_dissolution))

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

const FluxStoringImplicitSinking = ImplicitSinking{<:Any, <:Any, <:Any, <:Any, <:NamedTuple}

const FluxStoringSingleElementDetritus = Union{Detritus{<:Any, <:FluxStoringImplicitSinking},
                                               DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:FluxStoringImplicitSinking}}

stores_sinking_flux(::FluxStoringSingleElementDetritus) = true

# ng cm⁻² s⁻¹, from the stored flux in the plankton's units
@inline sinking_particle_mass_flux(i, j, k, grid, detritus::FluxStoringSingleElementDetritus, bgc::NPD{FT}) where FT =
    sinking_flux_into(i, j, k, detritus.sinking.flux) * carbon_ratio(bgc.plankton, bgc) *
    convert(FT, nmol_per_cm²_per_mmol_per_m² * organic_matter_mass_per_carbon)

end # module
