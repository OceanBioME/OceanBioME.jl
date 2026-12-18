using Oceananigans.BoundaryConditions: getbc
using Oceananigans.Operators: Δzᶜᶜᶜ
using OceanBioME: DepthOxygenDependentDissolutionLength, ProportionalRemineralisation, convert_dissolution_length
using OceanBioME.Light: subcolumn_light, subcolumn_average

using ..NutrientsPlanktonDetritusModels:
    dissolved_phosphate_waste,
    dissolved_iron_waste,
    dissolved_silicon_waste,
    solid_phosphate_waste,
    solid_silicon_waste,
    hard_organic_carbon_flux_into

import OceanBioME: implicit_sinking_surface_flux, outgoing_sinking_flux, model_dissolution_length

"""
    MultiElementRefractoryDissolvedParticulate(grid; kwargs...)

A detritus component for the `detritus` slot of a [`NutrientsPlanktonDetritus`](@ref) model after MARBL (cesm2.2):
dissolved organic carbon, nitrogen and phosphorus, each in a semi-labile (`DOC`, `DON`, `DOP`) and a refractory
(`rDOC`, `rDON`, `rDOP`) pool, and sinking particulate organic carbon and phosphorus and biogenic silica (`POC`,
`POP`, `PSi`). The particulate nitrogen and iron are carried by the `POC` at the plankton's ratios to carbon.

A fraction of the plankton's dissolved waste of each element goes to its refractory pool and the rest to its
semi-labile pool, and a fraction of the particulate remineralisation goes to the refractory pool and the rest to
the nutrients and inorganic carbon. The iron and silicon of the dissolved waste go straight to the nutrients.
The semi-labile pools remineralise faster in the light, where the cell's mean `PAR` exceeds
`semi_labile_light_threshold`. In the surface cell the refractory pools are also photodegraded, at

    photodegradation_rate × photodegradation_light_coefficient × ln(max(PAR⁰, 1)) × photodegradation_reference_depth / Δz,

where `PAR⁰` (W/m²) is the `PAR` at the top face of the cell, so the model's light attenuation must record `PAR`
at the cell faces (e.g. `SingleBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; interface_field = ZFaceField(grid))`).
When the light is split between sub-columns (a [`SubcolumnPAR`](@ref OceanBioME.Light.SubcolumnPAR)) both the light or dark rate and the
photodegradation are averaged over the sub-columns, weighted by their area fractions, as in MARBL.

With `implicit_sinking = true` the particulate classes are not tracers: the solid waste is sunk and
remineralised down each column by an [`ImplicitSinking`](@ref) which stores its flux, as in MARBL's
`compute_particulate_terms`. The `POP` remineralises in proportion to the `POC` (a
[`ProportionalRemineralisation`](@ref)). The `POC` is all of the particulate organic carbon: as well as what
dissolves over its `dissolution_length`, the minerals carry `opal_hard_organic_carbon_ratio` times the `PSi` flux
and, with an [`ImplicitCalciumCarbonate`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels.ImplicitCalciumCarbonate) (which must store its flux), its `hard_organic_carbon_ratio` times
the calcium carbonate flux through every face, which are taken out of the production of the `POC` that dissolves.

With a `dust_deposition` there are also the classes `soft_dust` and `hard_dust` (kg/m²/s), fed at the surface, and
`dust_POC`, the part of the `POC` which the dust protects: up to `dust_hard_organic_carbon_ratio` times the dust
flux, taken from the production of the `POC` which the other minerals do not carry and lost as the dust dissolves.

The defaults are MARBL's (`marbl_settings_mod.F90` and `marbl_interior_tendency_mod.F90`, with years of 365 days),
except `sinking_speed` and `particulate_remineralisation_rate`, which are those of a single-class
[`DissolvedParticulate`](@ref).

Keyword Arguments
=================

- `grid`: (required) the geometry, needed to configure the sinking
- `semi_labile_light_remineralisation_rates`: a `NamedTuple` `(DOC = …, DON = …, DOP = …)` of the
  remineralisation rates of the semi-labile pools in the light (1/s; MARBL's `DOC_reminR_light`,
  `DON_reminR_light`, `DOP_reminR_light`)
- `semi_labile_dark_remineralisation_rates`: the same in the dark (1/s; MARBL's `DOx_reminR_dark`)
- `semi_labile_light_threshold`: the cell mean `PAR` above which the semi-labile pools remineralise at their
  rates in the light (W/m²; MARBL's literal in `compute_dissolved_organic_matter`)
- `refractory_remineralisation_rates`: a `NamedTuple` `(rDOC = …, rDON = …, rDOP = …)` of the remineralisation
  rates of the refractory pools without photodegradation (1/s; MARBL's `DOxr_reminR0`)
- `photodegradation_rate`: the photodegradation rate of the refractory pools (1/s; MARBL's `DOMr_reminR_photo`)
- `photodegradation_light_coefficient`: the photodegradation per natural logarithm of the surface `PAR` in W/m²
  (dimensionless; MARBL's literal in `compute_dissolved_organic_matter`)
- `photodegradation_reference_depth`: the depth the photodegradation is spread over in the surface cell (m;
  MARBL's literal in `compute_dissolved_organic_matter`)
- `refractory_production_fractions`: a `NamedTuple` `(rDOC = …, rDON = …, rDOP = …)` of the fraction of the
  dissolved waste of each element which goes to each refractory pool (MARBL's `DOxprod_refract`)
- `refractory_particulate_remineralisation_fractions`: a `NamedTuple` `(POC = …, PON = …, POP = …)` of the
  fraction of the remineralisation of each particulate class which goes to the refractory pool (MARBL's
  `POxremin_refract`)
- `sinking_speed`: the sinking speed of the particulate classes (m/s); not used with `implicit_sinking`
- `particulate_remineralisation_rate`: the remineralisation rate of the particulate classes (1/s); not used with
  `implicit_sinking`
- `opal_hard_organic_carbon_ratio`: the organic carbon carried per biogenic silica (mol C / mol Si; MARBL's
  `parm_hPOC_SiO2_ratio` of 0.01 g C / g SiO₂); only used with `implicit_sinking`
- `dust_deposition`: the dust deposited at the surface (kg/m²/s), a number, a `Field`, a `FieldTimeSeries` or
  anything `getbc` accepts, or `nothing` for no dust; an `ArgumentError` unless `implicit_sinking`
- `hard_dust_fraction`: the fraction of the dust deposited in the `hard_dust` class (MARBL's `dust%gamma`)
- `dust_hard_organic_carbon_ratio`: the organic carbon the dust can protect (mmol C / kg; MARBL's
  `parm_hPOC_dust_ratio` of 0.01 g C / g)
- `dissolution_length`: a `NamedTuple` of the dissolution lengths (m) of the classes which differ from the
  defaults, numbers, functions of `(i, j, k, grid, clock, fields)` or the rules of an [`ImplicitSinking`](@ref).
  The defaults are MARBL's: `POP` follows the `POC`, `hard_dust` dissolves over 1.2 × 10⁶ m, and `POC`, `PSi` and
  `soft_dust` over 100 m, 650 m and 400 m (`parm_POC_diss`, `parm_SiO2_diss` and `dust%diss`) scaled by MARBL's
  factors of the depth of the cell's lower face and of the `O₂` tracer, if the model has one. Only used with
  `implicit_sinking`
- `implicit_sinking`: whether the particulate classes sink implicitly
- `open_bottom`: whether the particulate classes can sink out of the bottom of the domain

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 100));

julia> MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true)
MultiElementRefractoryDissolvedParticulate (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP; implicit sinking)
└── Sinking classes: PSi, POC, POP
```
"""
struct MultiElementRefractoryDissolvedParticulate{FT, SK, DD} <: AbstractSinkingDetritus{SK}
             semi_labile_light_remineralisation_rates :: NamedTuple{(:DOC, :DON, :DOP), NTuple{3, FT}}    # 1/s
              semi_labile_dark_remineralisation_rates :: NamedTuple{(:DOC, :DON, :DOP), NTuple{3, FT}}    # 1/s
                          semi_labile_light_threshold :: FT                                               # W/m²
                    refractory_remineralisation_rates :: NamedTuple{(:rDOC, :rDON, :rDOP), NTuple{3, FT}} # 1/s
                                photodegradation_rate :: FT                                               # 1/s
                   photodegradation_light_coefficient :: FT
                     photodegradation_reference_depth :: FT                                               # m
                      refractory_production_fractions :: NamedTuple{(:rDOC, :rDON, :rDOP), NTuple{3, FT}}
    refractory_particulate_remineralisation_fractions :: NamedTuple{(:POC, :PON, :POP), NTuple{3, FT}}
                    particulate_remineralisation_rate :: FT                                               # 1/s
                       opal_hard_organic_carbon_ratio :: FT                                               # mol C / mol Si
                       dust_hard_organic_carbon_ratio :: FT                                               # mmol C / kg
                                   hard_dust_fraction :: FT
                                      dust_deposition :: DD                                               # kg/m²/s
                                              sinking :: SK
end

# the particulate organic carbon which dissolves over `dissolution_length` and that which the minerals carry
struct MineralBallasted{L}
    dissolution_length :: L
end

Adapt.@adapt_structure MineralBallasted

model_dissolution_length(rule::MineralBallasted, model) = MineralBallasted(model_dissolution_length(rule.dissolution_length, model))

# the organic carbon which sinks and is lost with the dust
struct DustProtected end

class_parameters(FT, names, parameters) = NamedTuple{names}(map(name -> convert(FT, getproperty(parameters, name)), names))

function MultiElementRefractoryDissolvedParticulate(grid::AbstractGrid{FT};
        semi_labile_light_remineralisation_rates = (DOC = 1 / (15 * 365day), DON = 1 / (15 * 365day), DOP = 1 / (60 * 365day)),     # 1/s
        semi_labile_dark_remineralisation_rates = (DOC = 1 / (6 * 365day), DON = 1 / (5.5 * 365day), DOP = 1 / (4.5 * 365day)),     # 1/s
        semi_labile_light_threshold = 1,                                                                                             # W/m²
        refractory_remineralisation_rates = (rDOC = 1 / (16000 * 365day), rDON = 1 / (9500 * 365day), rDOP = 1 / (5500 * 365day)), # 1/s
        photodegradation_rate = 1 / (18 * 365day),                                                                                   # 1/s
        photodegradation_light_coefficient = 0.4373,
        photodegradation_reference_depth = 10,                                                                                       # m
        refractory_production_fractions = (rDOC = 0.01, rDON = 0.0115, rDOP = 0.003),
        refractory_particulate_remineralisation_fractions = (POC = 0.01 * 0.06, PON = 0.0115 * 0.03, POP = 0.003 * 0.06),
        sinking_speed = 10 / day,                                                                                               # m/s
        particulate_remineralisation_rate = 5.88e-7,                                                                            # 1/s
        opal_hard_organic_carbon_ratio = 0.01 * 60.08 / 12.01,                                                                  # mol C / mol Si
        dust_deposition = nothing,                                                                                              # kg/m²/s
        hard_dust_fraction = 0.98,
        dust_hard_organic_carbon_ratio = 0.01 * 1e6 / 12.01,                                                                    # mmol C / kg
        dissolution_length = NamedTuple(),                                                                                      # m
        implicit_sinking = false,
        open_bottom = true) where FT

    isnothing(dust_deposition) || implicit_sinking ||
        throw(ArgumentError("`MultiElementRefractoryDissolvedParticulate` with a `dust_deposition` needs `implicit_sinking = true`"))

    if implicit_sinking
        # MARBL's `parm_POC_diss`, `parm_SiO2_diss` and `dust%diss`, and the length of its `DECAY_HardDust`
        lengths = merge((POC = DepthOxygenDependentDissolutionLength(FT; base_length = 100),       # m
                         POP = ProportionalRemineralisation(:POC),
                         PSi = DepthOxygenDependentDissolutionLength(FT; base_length = 650),       # m
                         soft_dust = DepthOxygenDependentDissolutionLength(FT; base_length = 400), # m
                         hard_dust = 1.2e6),                                                       # m
                        dissolution_length)

        dust_classes = isnothing(dust_deposition) ? NamedTuple() :
                       (soft_dust = lengths.soft_dust, hard_dust = lengths.hard_dust, dust_POC = DustProtected())

        # each class reads the fluxes of those before it
        classes = merge(dust_classes, (PSi = lengths.PSi,
                                       POC = MineralBallasted(convert_dissolution_length(FT, lengths.POC)),
                                       POP = lengths.POP))

        dust_deposition = dust_deposition isa Number ? convert(FT, dust_deposition) : dust_deposition
        sinking = ImplicitSinking(grid, classes; open_bottom, store_flux = true)
    else
        sinking_velocity = setup_velocity_fields((; POC = sinking_speed), grid, open_bottom; three_D = true).POC
        sinking = ExplicitSinking(sinking_velocity)
    end

    return MultiElementRefractoryDissolvedParticulate{FT, typeof(sinking), typeof(dust_deposition)}(
        class_parameters(FT, (:DOC, :DON, :DOP), semi_labile_light_remineralisation_rates),
        class_parameters(FT, (:DOC, :DON, :DOP), semi_labile_dark_remineralisation_rates),
        convert(FT, semi_labile_light_threshold),
        class_parameters(FT, (:rDOC, :rDON, :rDOP), refractory_remineralisation_rates),
        convert(FT, photodegradation_rate),
        convert(FT, photodegradation_light_coefficient),
        convert(FT, photodegradation_reference_depth),
        class_parameters(FT, (:rDOC, :rDON, :rDOP), refractory_production_fractions),
        class_parameters(FT, (:POC, :PON, :POP), refractory_particulate_remineralisation_fractions),
        convert(FT, particulate_remineralisation_rate),
        convert(FT, opal_hard_organic_carbon_ratio),
        convert(FT, dust_hard_organic_carbon_ratio),
        convert(FT, hard_dust_fraction),
        dust_deposition,
        sinking)
end

const NPD_MERDP = NutrientsPlanktonDetritus{<:Any, <:Any, <:Any, <:MultiElementRefractoryDissolvedParticulate}

required_biogeochemical_tracers(::MultiElementRefractoryDissolvedParticulate) =
    (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP, :POC, :POP, :PSi)

required_biogeochemical_tracers(::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}) =
    (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP)

required_biogeochemical_auxiliary_fields(::MultiElementRefractoryDissolvedParticulate) = (:PAR, )

# MARBL's `compute_dissolved_organic_matter` (marbl_interior_tendency_mod.F90)
@inline function semi_labile_remineralisation(i, j, k, detritus, name, fields, auxiliary_fields)
    PAR = subcolumn_light(auxiliary_fields.PAR, i, j, k)

    light = getproperty(detritus.semi_labile_light_remineralisation_rates, name)
    dark  = getproperty(detritus.semi_labile_dark_remineralisation_rates, name)
    PARₜ  = detritus.semi_labile_light_threshold

    rate = subcolumn_average(PAR -> ifelse(PAR > PARₜ, light, dark), PAR)

    return @inbounds rate * getproperty(fields, name)[i, j, k]
end

@inline function refractory_remineralisation(i, j, k, grid, detritus, name, fields, auxiliary_fields)
    PAR⁰ = subcolumn_light(auxiliary_fields.PAR_interface, i, j, k + 1)
    Δz = Δzᶜᶜᶜ(i, j, k, grid)

    r = detritus.photodegradation_rate
    c = detritus.photodegradation_light_coefficient
    h = detritus.photodegradation_reference_depth

    photodegradation = subcolumn_average(PAR⁰ -> r * c * log(max(PAR⁰, 1)) * h / Δz, PAR⁰)

    rate = getproperty(detritus.refractory_remineralisation_rates, name) +
           ifelse(k == grid.Nz, photodegradation, zero(photodegradation))

    return @inbounds rate * getproperty(fields, name)[i, j, k]
end

@inline particle_remineralisation(i, j, k, detritus::MultiElementRefractoryDissolvedParticulate, fields, ::Val{name}) where name =
    @inbounds detritus.particulate_remineralisation_rate * getproperty(fields, name)[i, j, k]

@inline particle_remineralisation(i, j, k, detritus::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}, fields, ::Val{name}) where name =
    @inbounds getproperty(detritus.sinking.remineralisation, name)[i, j, k]

# the remineralisation of an element which the particulate organic carbon carries at the plankton's ratio to carbon
@inline carried_remineralisation(i, j, k, grid, element_ratio, detritus, bgc, fields) =
    element_ratio(i, j, k, grid, bgc.plankton, bgc, fields) / carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) *
    particle_remineralisation(i, j, k, detritus, fields, Val(:POC))

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:DOC}, clock, fields, auxiliary_fields) =
    (1 - bgc.detritus.refractory_production_fractions.rDOC) * dissolved_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    semi_labile_remineralisation(i, j, k, bgc.detritus, :DOC, fields, auxiliary_fields)

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:DON}, clock, fields, auxiliary_fields) =
    (1 - bgc.detritus.refractory_production_fractions.rDON) * dissolved_nitrogen_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    semi_labile_remineralisation(i, j, k, bgc.detritus, :DON, fields, auxiliary_fields)

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:DOP}, clock, fields, auxiliary_fields) =
    (1 - bgc.detritus.refractory_production_fractions.rDOP) * dissolved_phosphate_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    semi_labile_remineralisation(i, j, k, bgc.detritus, :DOP, fields, auxiliary_fields) -
    nutrient_uptake(i, j, k, grid, Val(:DOP), bgc.plankton, bgc, fields, auxiliary_fields)

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:rDOC}, clock, fields, auxiliary_fields) =
    bgc.detritus.refractory_production_fractions.rDOC * dissolved_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
    bgc.detritus.refractory_particulate_remineralisation_fractions.POC * particle_remineralisation(i, j, k, bgc.detritus, fields, Val(:POC)) -
    refractory_remineralisation(i, j, k, grid, bgc.detritus, :rDOC, fields, auxiliary_fields)

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:rDON}, clock, fields, auxiliary_fields) =
    bgc.detritus.refractory_production_fractions.rDON * dissolved_nitrogen_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
    bgc.detritus.refractory_particulate_remineralisation_fractions.PON * carried_remineralisation(i, j, k, grid, nitrogen_ratio, bgc.detritus, bgc, fields) -
    refractory_remineralisation(i, j, k, grid, bgc.detritus, :rDON, fields, auxiliary_fields)

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:rDOP}, clock, fields, auxiliary_fields) =
    bgc.detritus.refractory_production_fractions.rDOP * dissolved_phosphate_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
    bgc.detritus.refractory_particulate_remineralisation_fractions.POP * particle_remineralisation(i, j, k, bgc.detritus, fields, Val(:POP)) -
    refractory_remineralisation(i, j, k, grid, bgc.detritus, :rDOP, fields, auxiliary_fields)

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:POC}, clock, fields, auxiliary_fields) =
    solid_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    particle_remineralisation(i, j, k, bgc.detritus, fields, Val(:POC))

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:POP}, clock, fields, auxiliary_fields) =
    solid_phosphate_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    particle_remineralisation(i, j, k, bgc.detritus, fields, Val(:POP))

@inline implicit_sinking_production(i, j, k, grid, ::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields, ::Val{:POC}) =
    solid_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

@inline (bgc::NPD_MERDP)(i, j, k, grid, ::Val{:PSi}, clock, fields, auxiliary_fields) =
    solid_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    particle_remineralisation(i, j, k, bgc.detritus, fields, Val(:PSi))

@inline implicit_sinking_production(i, j, k, grid, ::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields, ::Val{:POP}) =
    solid_phosphate_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

@inline implicit_sinking_production(i, j, k, grid, ::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields, ::Val{:PSi}) =
    solid_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

@inline implicit_sinking_production(i, j, k, grid, ::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields,
                                    ::Union{Val{:soft_dust}, Val{:hard_dust}}) = zero(grid)

@inline function implicit_sinking_production(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields, ::Val{:dust_POC})
    Π = solid_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
    available = Π - mineral_carried_carbon_production(i, j, k, grid, detritus, bgc, fields, auxiliary_fields)

    return last(dust_protected_carbon(i, j, k, grid, detritus, Π, available))
end

@inline implicit_sinking_surface_flux(i, j, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, clock, fields, ::Val{:soft_dust}) =
    (1 - detritus.hard_dust_fraction) * getbc(detritus.dust_deposition, i, j, grid, clock, fields)

@inline implicit_sinking_surface_flux(i, j, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, clock, fields, ::Val{:hard_dust}) =
    detritus.hard_dust_fraction * getbc(detritus.dust_deposition, i, j, grid, clock, fields)

# mmol C m⁻² s⁻¹ into the top of cell `k`
@inline mineral_carried_carbon_flux_into(i, j, k, grid, detritus, bgc) =
    hard_organic_carbon_flux_into(i, j, k, grid, bgc.inorganic_carbon, bgc) +
    detritus.opal_hard_organic_carbon_ratio * @inbounds(detritus.sinking.flux.PSi[i, j, k + 1])

# mmol C m⁻³ s⁻¹
@inline mineral_carried_carbon_production(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) =
    carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) *
    hard_organic_production(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields) +
    detritus.opal_hard_organic_carbon_ratio * solid_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

# the fraction of the dust entering cell `k` which leaves it; zero in the surface cell, where the flux entering is not stored
@inline function dust_transmission(i, j, k, flux)
    incoming = @inbounds flux.soft_dust[i, j, k + 1] + flux.hard_dust[i, j, k + 1]
    outgoing = @inbounds flux.soft_dust[i, j, k] + flux.hard_dust[i, j, k]

    return ifelse(incoming > 0, outgoing / incoming, zero(incoming))
end

# the flux of the organic carbon protected by dust into and out of cell `k`, and its production from the production
# `Π` of particulate organic carbon, of which `available` is not carried by the other minerals
@inline dust_protected_carbon(i, j, k, grid, ::MultiElementRefractoryDissolvedParticulate{<:Any, <:Any, Nothing}, Π, available) = (0, 0, 0)

# MARBL's `QA_dust_def` in `compute_particulate_terms` is the `capacity` less the protected carbon flux
@inline function dust_protected_carbon(i, j, k, grid, detritus, Π, available)
    flux = detritus.sinking.flux

    incoming = @inbounds flux.dust_POC[i, j, k + 1]
    outgoing = @inbounds flux.dust_POC[i, j, k]

    capacity = detritus.dust_hard_organic_carbon_ratio * @inbounds(flux.soft_dust[i, j, k] + flux.hard_dust[i, j, k])
    deficit = capacity - incoming * dust_transmission(i, j, k, flux)

    production = ifelse((deficit > 0) & (Π > 0), min(deficit / Δzᶜᶜᶜ(i, j, k, grid), available), zero(Π))

    return incoming, outgoing, production
end

@inline outgoing_sinking_flux(::DustProtected, i, j, k, grid, detritus, bgc, Fᵢₙ, Π, Δz, clock, fields, auxiliary_fields) =
    Fᵢₙ * dust_transmission(i, j, k, detritus.sinking.flux) + Π * Δz

# MARBL's particulate organic carbon in `compute_particulate_terms`: its soft class is what the minerals and dust do not carry
@inline function outgoing_sinking_flux(rule::MineralBallasted, i, j, k, grid, detritus, bgc, Fᵢₙ, Π, Δz, clock, fields, auxiliary_fields)
    available = Π - mineral_carried_carbon_production(i, j, k, grid, detritus, bgc, fields, auxiliary_fields)

    dust_protected_in, dust_protected_out, dust_protected_production = dust_protected_carbon(i, j, k, grid, detritus, Π, available)

    hard_in  = mineral_carried_carbon_flux_into(i, j, k, grid, detritus, bgc) + dust_protected_in
    hard_out = mineral_carried_carbon_flux_into(i, j, k - 1, grid, detritus, bgc) + dust_protected_out

    soft_out = outgoing_sinking_flux(rule.dissolution_length, i, j, k, grid, detritus, bgc,
                                     Fᵢₙ - hard_in, available - dust_protected_production, Δz, clock, fields, auxiliary_fields)

    return soft_out + hard_out
end

stores_sinking_flux(::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}) = true

@inline particulate_remineralisation(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}, bgc, fields, auxiliary_fields) =
    particle_remineralisation(i, j, k, detritus, fields, Val(:POC)) / carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields)

# of `compute_scavenging` in MARBL's `marbl_interior_tendency_mod.F90` (cesm2.2)
const opal_molar_mass = 60.08 # g / mol

const ng_per_cm²_per_kg_per_m² = 1e8 # (ng cm⁻²) / (kg m⁻²)

# kg m⁻² s⁻¹ into the top of cell `k`: what dissolves in the cell and what leaves it
@inline dust_flux_into(i, j, k, grid, ::MultiElementRefractoryDissolvedParticulate{<:Any, <:Any, Nothing}) = 0

@inline function dust_flux_into(i, j, k, grid, detritus)
    sinking = detritus.sinking

    dissolution = @inbounds sinking.remineralisation.soft_dust[i, j, k] + sinking.remineralisation.hard_dust[i, j, k]
    outgoing = @inbounds sinking.flux.soft_dust[i, j, k] + sinking.flux.hard_dust[i, j, k]

    return dissolution * Δzᶜᶜᶜ(i, j, k, grid) + outgoing
end

# ng cm⁻² s⁻¹: all of the organic matter, the opal and the dust
@inline function sinking_particle_mass_flux(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}, bgc::NPD{FT}) where FT
    flux = detritus.sinking.flux

    organic_matter = @inbounds flux.POC[i, j, k + 1] * convert(FT, organic_matter_mass_per_carbon)
    opal = @inbounds flux.PSi[i, j, k + 1] * convert(FT, opal_molar_mass)

    return (organic_matter + opal) * nmol_per_cm²_per_mmol_per_m² +
           dust_flux_into(i, j, k, grid, detritus) * convert(FT, ng_per_cm²_per_kg_per_m²)
end

biogeochemical_drift_velocity(bgc::NutrientsPlanktonDetritus{<:Any, <:Any, <:Any, <:MultiElementRefractoryDissolvedParticulate{<:Any, <:ExplicitSinking}},
                              ::Union{Val{:POC}, Val{:POP}, Val{:PSi}}) =
    bgc.detritus.sinking.sinking_speeds

@inline inorganic_carbon_waste(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields) =
    semi_labile_remineralisation(i, j, k, detritus, :DOC, fields, auxiliary_fields) +
    refractory_remineralisation(i, j, k, grid, detritus, :rDOC, fields, auxiliary_fields) +
    (1 - detritus.refractory_particulate_remineralisation_fractions.POC) * particle_remineralisation(i, j, k, detritus, fields, Val(:POC))

@inline inorganic_nitrogen_waste(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields) =
    semi_labile_remineralisation(i, j, k, detritus, :DON, fields, auxiliary_fields) +
    refractory_remineralisation(i, j, k, grid, detritus, :rDON, fields, auxiliary_fields) +
    (1 - detritus.refractory_particulate_remineralisation_fractions.PON) * carried_remineralisation(i, j, k, grid, nitrogen_ratio, detritus, bgc, fields)

@inline inorganic_phosphate_waste(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields) =
    semi_labile_remineralisation(i, j, k, detritus, :DOP, fields, auxiliary_fields) +
    refractory_remineralisation(i, j, k, grid, detritus, :rDOP, fields, auxiliary_fields) +
    (1 - detritus.refractory_particulate_remineralisation_fractions.POP) * particle_remineralisation(i, j, k, detritus, fields, Val(:POP))

# MARBL has no dissolved organic iron or silicon
@inline inorganic_iron_waste(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields) =
    dissolved_iron_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
    carried_remineralisation(i, j, k, grid, iron_ratio, detritus, bgc, fields)

@inline inorganic_silicon_waste(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields) =
    dissolved_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
    particle_remineralisation(i, j, k, detritus, fields, Val(:PSi))

@inline calcium_carbonate_dissolution(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields) =
    calcium_carbonate_rain_ratio(i, j, k, grid, bgc.plankton, bgc, fields) * (
        dissolved_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
      + particle_remineralisation(i, j, k, detritus, fields, Val(:POC))
    )

# admin

function Adapt.adapt_structure(to, detritus::MultiElementRefractoryDissolvedParticulate{FT}) where FT
    sinking = adapt(to, detritus.sinking)
    dust_deposition = adapt(to, detritus.dust_deposition)

    return MultiElementRefractoryDissolvedParticulate{FT, typeof(sinking), typeof(dust_deposition)}(
        detritus.semi_labile_light_remineralisation_rates,
        detritus.semi_labile_dark_remineralisation_rates,
        detritus.semi_labile_light_threshold,
        detritus.refractory_remineralisation_rates,
        detritus.photodegradation_rate,
        detritus.photodegradation_light_coefficient,
        detritus.photodegradation_reference_depth,
        detritus.refractory_production_fractions,
        detritus.refractory_particulate_remineralisation_fractions,
        detritus.particulate_remineralisation_rate,
        detritus.opal_hard_organic_carbon_ratio,
        detritus.dust_hard_organic_carbon_ratio,
        detritus.hard_dust_fraction,
        dust_deposition,
        sinking)
end

Base.summary(d::MultiElementRefractoryDissolvedParticulate) =
    "MultiElementRefractoryDissolvedParticulate $(required_biogeochemical_tracers(d))"

Base.summary(::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}) =
    "MultiElementRefractoryDissolvedParticulate (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP; implicit sinking)"

Base.show(io::IO, d::MultiElementRefractoryDissolvedParticulate) =
    print(io, summary(d) * "\n└── " * sinking_description(d.sinking))

Base.show(io::IO, d::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}) =
    print(io, summary(d) * "\n└── Sinking classes: " * join(keys(d.sinking.remineralisation), ", "))
