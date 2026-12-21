using Oceananigans.Operators: Δzᶜᶜᶜ
using OceanBioME.Light: subcolumn_light, subcolumn_average

using ..NutrientsPlanktonDetritusModels:
    dissolved_phosphate_waste,
    dissolved_iron_waste,
    dissolved_silicon_waste,
    solid_phosphate_waste

"""
    MultiElementRefractoryDissolvedParticulate(grid; kwargs...)

A detritus component for the `detritus` slot of a [`NutrientsPlanktonDetritus`](@ref) model after MARBL ([Long2021](@citet), cesm2.2):
dissolved organic carbon, nitrogen and phosphorus, each in a semi-labile (`DOC`, `DON`, `DOP`) and a refractory
(`rDOC`, `rDON`, `rDOP`) pool, and sinking particulate organic carbon and phosphorus (`POC`, `POP`). The
particulate nitrogen, iron and silicon are carried by the `POC` at the plankton's ratios to carbon.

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
remineralised down each column by an [`ImplicitSinking`](@ref).

The defaults are MARBL's (`marbl_settings_mod.F90`, with years of 365 days), except `sinking_speed` and
`particulate_remineralisation_rate`, which are those of a single-class [`DissolvedParticulate`](@ref).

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
- `sinking_speed`: the sinking speed of the particulate classes (m/s); with `implicit_sinking` it only sets
  the default `dissolution_length`
- `particulate_remineralisation_rate`: the remineralisation rate of the particulate classes (1/s); with
  `implicit_sinking` it only sets the default `dissolution_length`
- `dissolution_length`: the dissolution length scale of the particulate classes (m), a number or a function of
  `(i, j, k, grid, clock, fields)`; only used with `implicit_sinking`
- `implicit_sinking`: whether the particulate classes sink implicitly
- `store_flux`: with `implicit_sinking`, whether the sinking flux through the bottom face of every cell is stored
- `open_bottom`: whether the particulate classes can sink out of the bottom of the domain

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 100));

julia> MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true)
MultiElementRefractoryDissolvedParticulate (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP; implicit POC/POP sinking)
└── Sinking: ImplicitSinking(ℓ=196.83799445704207 m)
```
"""
struct MultiElementRefractoryDissolvedParticulate{FT, SK} <: AbstractSinkingDetritus{SK}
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
                                              sinking :: SK
end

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
        dissolution_length = sinking_speed / particulate_remineralisation_rate,                                                 # m
        implicit_sinking = false,
        store_flux = false,
        open_bottom = true) where FT

    if implicit_sinking
        sinking = ImplicitSinking(grid, dissolution_length; tracer_names = (:POC, :POP), open_bottom, store_flux)
    else
        sinking_velocity = setup_velocity_fields((; POC = sinking_speed), grid, open_bottom; three_D = true).POC
        sinking = ExplicitSinking(sinking_velocity)
    end

    return MultiElementRefractoryDissolvedParticulate{FT, typeof(sinking)}(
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
        sinking)
end

const NPD_MERDP = NutrientsPlanktonDetritus{<:Any, <:Any, <:Any, <:MultiElementRefractoryDissolvedParticulate}

required_biogeochemical_tracers(::MultiElementRefractoryDissolvedParticulate) =
    (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP, :POC, :POP)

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
    semi_labile_remineralisation(i, j, k, bgc.detritus, :DOP, fields, auxiliary_fields)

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

@inline implicit_sinking_production(i, j, k, grid, ::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields, ::Val{:POP}) =
    solid_phosphate_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

biogeochemical_drift_velocity(bgc::NutrientsPlanktonDetritus{<:Any, <:Any, <:Any, <:MultiElementRefractoryDissolvedParticulate{<:Any, <:ExplicitSinking}},
                              ::Union{Val{:POC}, Val{:POP}}) =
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
    carried_remineralisation(i, j, k, grid, silicon_ratio, detritus, bgc, fields)

@inline calcium_carbonate_dissolution(i, j, k, grid, detritus::MultiElementRefractoryDissolvedParticulate, bgc, fields, auxiliary_fields) =
    calcium_carbonate_rain_ratio(i, j, k, grid, bgc.plankton, bgc, fields) * (
        dissolved_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
      + particle_remineralisation(i, j, k, detritus, fields, Val(:POC))
    )

# admin

function Adapt.adapt_structure(to, detritus::MultiElementRefractoryDissolvedParticulate{FT}) where FT
    sinking = adapt(to, detritus.sinking)

    return MultiElementRefractoryDissolvedParticulate{FT, typeof(sinking)}(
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
        sinking)
end

Base.summary(d::MultiElementRefractoryDissolvedParticulate) =
    "MultiElementRefractoryDissolvedParticulate $(required_biogeochemical_tracers(d))"

Base.summary(::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}) =
    "MultiElementRefractoryDissolvedParticulate (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP; implicit POC/POP sinking)"

Base.show(io::IO, d::MultiElementRefractoryDissolvedParticulate) =
    print(io, summary(d) * "\n└── " * sinking_description(d.sinking))
