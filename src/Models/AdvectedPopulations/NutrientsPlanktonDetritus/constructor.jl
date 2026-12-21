using Oceananigans.Units

using OceanBioME: ImplicitSinking, followed_class, dissolution_length
using OceanBioME.Light:
    TwoBandPhotosyntheticallyActiveRadiation,
    PrescribedAttenuationPAR

using Oceananigans.Fields: ConstantField

using .PlanktonModels: limiting_nutrients, GrowthLimitedCalcification

"""
    NutrientsPlanktonDetritus(grid;
                              nutrients = Nutrients(nothing, nothing, nothing, nothing),
                              plankton = Abiotic(),
                              detritus = InstantRemineralisationDetritus(),
                              inorganic_carbon = nothing,
                              oxygen = nothing,
                              light_attenuation = nothing,
                              sediment = nothing,
                              scale_negatives = false,
                              invalid_fill_value = NaN,
                              particles = nothing,
                              modifiers = nothing)

Construct a biogeochemical model in the modular Nutrients-Plankton-Detritus (NPD) framework by
assembling it from pluggable components. Each slot may be swapped independently, and the preset
[`LOBSTER`](@ref), [`NPZD`](@ref), and [`ImplicitBiology`](@ref)
constructors are just particular choices of these components.

The set of tracers the model evolves is determined by the components you choose.

Keyword Arguments
=================

- `grid`: (required) the geometry to build the model on, required to configure sinking speeds
- `nutrients`: the inorganic nutrient pool(s) that limit growth; a [`Nutrients`](@ref) grouping of
  nitrogen, phosphate, iron, and silicate components. Defaults to no explicit nutrients (all slots
  `nothing`), in which case nutrients are implicitly conserved and not tracked
- `plankton`: the planktonic (living) component, defaults to [`Abiotic`](@ref) (no biology). Options
  include [`PhytoZoo`](@ref) and [`ImplicitProductivity`](@ref)
- `detritus`: the non-living organic component, defaults to [`InstantRemineralisationDetritus`](@ref)
  which returns waste straight to the nutrient pool. Options include [`Detritus`](@ref),
  [`DissolvedParticulate`](@ref), [`CarbonNitrogenDissolvedParticulate`](@ref), and
  [`MultiElementRefractoryDissolvedParticulate`](@ref)
- `inorganic_carbon`: optional inorganic carbon component, defaults to `nothing`; can be a
  [`CarbonateSystem`](@ref) which adds dissolved inorganic carbon (`DIC`) and alkalinity (`Alk`)
- `oxygen`: optional oxygen component, defaults to `nothing`; can be an [`Oxygen`](@ref) which adds
  oxygen (`O₂`)
- `light_attenuation`: light attenuation model which integrates the attenuation of available light
- `sediment`: slot for a sediment model (`AbstractSediment`)
- `scale_negatives`: whether to add a [`ScaleNegativeTracers`](@ref) modifier to keep tracers non-negative while
  conserving each element (oxygen is not scaled)
- `invalid_fill_value`: the value used to fill invalid tracer values when `scale_negatives` is `true`
- `particles`: slot for `BiogeochemicalParticles`
- `modifiers`: slot for components which modify the biogeochemistry after the tendencies have been
  calculated or when the state is updated
"""
function NutrientsPlanktonDetritus(grid::AbstractGrid{FT};
                                   nutrients = Nutrients(nothing, nothing, nothing, nothing),
                                   plankton = Abiotic(),
                                   detritus = InstantRemineralisationDetritus(),
                                   inorganic_carbon = nothing,
                                   oxygen = nothing,
                                   light_attenuation = nothing,
                                   sediment = nothing,
                                   scale_negatives = false,
                                   invalid_fill_value = convert(FT, NaN),
                                   particles = nothing,
                                   modifiers = nothing) where FT

    NutrientsModels.validate_iron_scavenging(nutrients.iron, detritus, inorganic_carbon)
    validate_particulate_iron_sinking(nutrients.iron, plankton)
    validate_scavenged_iron_sinking(nutrients.iron, detritus)
    validate_followed_classes(component_sinking(nutrients.iron), component_sinking(detritus))
    validate_followed_classes(component_sinking(detritus), component_sinking(detritus))
    validate_followed_classes(component_sinking(inorganic_carbon), component_sinking(inorganic_carbon))
    validate_rain_ratio(plankton, inorganic_carbon)
    validate_many_phyto_zoo(plankton, nutrients, detritus)
    validate_interface_light(detritus, light_attenuation)
    validate_multi_element_detritus(detritus, nutrients, inorganic_carbon, oxygen, sediment)
    validate_interface_light(nutrients.iron, light_attenuation)
    validate_hard_organic_carbon(detritus, inorganic_carbon)
    validate_interface_light(nutrients.nitrogen, light_attenuation)

    oxygen isa OxygenModels.DenitrifyingOxygen && !(nutrients.nitrogen isa NitrateAmmonia) &&
        throw(ArgumentError("The denitrification of `Oxygen` needs nitrate and ammonium nutrients (`NitrateAmmonia`)"))

    oxygen isa Oxygen && detritus isa MultiElementRefractoryDissolvedParticulate && isnothing(nutrients.nitrogen) &&
        throw(ArgumentError("`Oxygen` with a `MultiElementRefractoryDissolvedParticulate` needs a nitrogen nutrient"))

    underlying_biogeochemistry =
        NutrientsPlanktonDetritus{eltype(grid)}(nutrients,
                                                plankton,
                                                detritus,
                                                inorganic_carbon,
                                                oxygen)

    if scale_negatives
        scaler = ScaleNegativeTracers(underlying_biogeochemistry; invalid_fill_value)
        if isnothing(modifiers)
            modifiers = scaler
        elseif modifiers isa Tuple
            modifiers = (modifiers..., scaler)
        else
            modifiers = (modifiers, scaler)
        end
    end

    return Biogeochemistry(underlying_biogeochemistry;
                           light_attenuation,
                           sediment,
                           particles,
                           modifiers)
end

# without a sinking class the iron an `IronQuota` puts in the solid waste would be lost
validate_particulate_iron_sinking(iron, plankton) = nothing

function validate_particulate_iron_sinking(iron::SimpleIron, ::ImplicitProductivity{<:Any, <:Any, <:Any, <:IronQuota})
    isnothing(iron.sinking) &&
        throw(ArgumentError("An `IronQuota` needs `SimpleIron` to have a `sinking` for the particulate iron (class `PFe`)"))

    return nothing
end

# and the iron `ManyPhytoZoo` puts in the particulate iron
function validate_particulate_iron_sinking(iron::SimpleIron, ::ManyPhytoZoo)
    isnothing(iron.sinking) &&
        throw(ArgumentError("`ManyPhytoZoo` needs `SimpleIron` to have a `sinking` for the particulate iron (class `PFe`)"))

    return nothing
end

validate_scavenged_iron_sinking(iron, detritus) = nothing

validate_scavenged_iron_sinking(::SimpleIron{<:Any, <:ParticleScavenging, Nothing}, ::MultiElementRefractoryDissolvedParticulate) =
    throw(ArgumentError("`ParticleScavenging` with a `MultiElementRefractoryDissolvedParticulate` needs `SimpleIron` to have a `sinking` for the particulate iron (class `PFe`)"))

# a `ProportionalRemineralisation` class follows a class of the sinking it reads (`followed_sinking`), which stores its flux
component_sinking(component) = hasproperty(component, :sinking) ? component.sinking : nothing

validate_followed_classes(sinking, followed_sinking) = nothing

function validate_followed_classes(sinking::ImplicitSinking{<:NamedTuple}, followed_sinking)
    for (name, rule) in pairs(sinking.dissolution_length)
        followed = followed_class(rule)

        isnothing(followed) || (followed_sinking isa ImplicitSinking && !isnothing(followed_sinking.flux) && followed in keys(followed_sinking.flux)) ||
            throw(ArgumentError("The class `$name` remineralises with `$followed`, which must be a class of an `ImplicitSinking` which stores its flux"))
    end

    return nothing
end

# a `CarbonateSystem`'s calcium carbonate is carried by the detritus at a fixed ratio
validate_rain_ratio(plankton, inorganic_carbon) = nothing

function validate_rain_ratio(plankton::ImplicitProductivity, ::CarbonateSystem)
    plankton.rain_ratio isa GrowthDependentRainRatio &&
        throw(ArgumentError("A `GrowthDependentRainRatio` needs calcium carbonate which sinks on its own " *
                            "(`ImplicitCalciumCarbonate` or `ExplicitCalciumCarbonate`), not a `CarbonateSystem`"))

    return nothing
end

# the photodegradation of these reads the `PAR` at the top face of the surface cell
validate_interface_light(component, light_attenuation) = nothing

function validate_interface_light(component::Union{MultiElementRefractoryDissolvedParticulate,
                                                   SimpleIron{<:Any, <:Any, <:Any, <:PrognosticLigand{<:Any, <:Any, true}}},
                                  light_attenuation)

    :PAR_interface in keys(biogeochemical_auxiliary_fields(light_attenuation)) ||
        throw(ArgumentError("`$(nameof(typeof(component)))` needs a light attenuation model which records `PAR` at the cell faces (an `interface_field`)"))

    return nothing
end

validate_multi_element_detritus(detritus, nutrients, inorganic_carbon, oxygen, sediment) = nothing

function validate_multi_element_detritus(::MultiElementRefractoryDissolvedParticulate, nutrients, inorganic_carbon, oxygen, sediment)
    isnothing(nutrients.nitrogen) && !isnothing(inorganic_carbon) &&
        throw(ArgumentError("`MultiElementRefractoryDissolvedParticulate` with inorganic carbon needs a nitrogen nutrient"))

    sediment isa BurialSediment &&
        throw(ArgumentError("`MultiElementRefractoryDissolvedParticulate` does not work with `BurialSediment`, which takes up the particulate phosphorus only"))

    return nothing
end

function validate_interface_light(::NitrateAmmonia{<:Any, <:Number}, light_attenuation)
    :PAR_interface in keys(biogeochemical_auxiliary_fields(light_attenuation)) ||
        throw(ArgumentError("A `NitrateAmmonia` with a `nitrification_light_limit` needs a light attenuation model which records `PAR` at the cell faces (an `interface_field`)"))

    return nothing
end

# the `POC` of an implicitly sinking `MultiElementRefractoryDissolvedParticulate` includes that carried by the calcium carbonate flux
validate_hard_organic_carbon(detritus, inorganic_carbon) = nothing

function validate_hard_organic_carbon(::MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}, inorganic_carbon::ImplicitCalciumCarbonate)
    stores_sinking_flux(inorganic_carbon) ||
        throw(ArgumentError("An implicitly sinking `MultiElementRefractoryDissolvedParticulate` needs the $(summary(inorganic_carbon)) to store its flux (`store_flux = true`)"))

    return nothing
end

function validate_rain_ratio(plankton::ManyPhytoZoo, ::CarbonateSystem)
    any(a -> !isnothing(a.calcification), plankton.autotrophs) &&
        throw(ArgumentError("A `ManyPhytoZoo` with a calcifying autotroph needs an `inorganic_carbon` with calcium carbonate, not a `CarbonateSystem`"))

    return nothing
end

# the calcifiers split the calcium carbonate they release between what sinks and what dissolves themselves
function validate_rain_ratio(plankton::ManyPhytoZoo, ::ImplicitCalciumCarbonate{<:Any, <:Any, <:Any, <:Any, <:Number})
    any(a -> !isnothing(a.calcification), plankton.autotrophs) &&
        throw(ArgumentError("A `ManyPhytoZoo` with a calcifying autotroph needs `ImplicitCalciumCarbonate` to have `particulate_fraction = nothing`"))

    return nothing
end

const default_light = TwoBandPhotosyntheticallyActiveRadiation
const default_surface_PAR = 100

"""
    ImplicitBiology(grid; limiting_nutrients = (:nitrate, :iron, :phosphate), open_bottom = true, kwargs...)

Construct the `ImplicitBiology` preset of the [`NutrientsPlanktonDetritus`](@ref) framework: a model
which computes community productivity limited by available nutrients and light without explicitly
tracking planktonic biomass (see [`ImplicitProductivity`](@ref)). It is suited to large-scale or
long-timescale simulations where resolving full plankton dynamics is too expensive.

By default it couples the [`Nutrients`](@ref) selected by `limiting_nutrients`, an
[`ImplicitProductivity`](@ref) plankton, a two-class [`DissolvedParticulate`](@ref) detritus
(`DOP`/`POP`), a [`CarbonateSystem`](@ref), and a [`PrescribedAttenuationPAR`](@ref) light model.

Keyword Arguments
=================

- `grid`: (required) the geometry to build the model on
- `limiting_nutrients`: a tuple of the nutrients that limit productivity, drawn from `:nitrate` (or
  `:ammonia` to split nitrogen into `NO₃`/`NH₄`), `:phosphate`, and `:iron`
- `open_bottom`: whether detritus can sink out of the bottom of the domain
- `surface_PAR`: the surface photosynthetically active radiation passed to the default light model
- any other keyword argument is forwarded to [`NutrientsPlanktonDetritus`](@ref) (e.g. `oxygen`,
  `nutrients`, `plankton`, `detritus`, `light_attenuation`)
"""
ImplicitBiology(grid::AbstractGrid{FT};
                limiting_nutrients = (:nitrate, :iron, :phosphate),
                open_bottom = true,
                nutrients = Nutrients(:ammonia in limiting_nutrients ? NitrateAmmonia{FT}() : N,
                                      :phosphate in limiting_nutrients ? PO₄ : nothing,
                                      :iron in limiting_nutrients ? Fe : nothing,
                                      nothing),
                plankton = ImplicitProductivity(FT;
                                                nutrient_half_saturations =
                                                    (nitrate = 7.17,                     # mmol N/m³
                                                     phosphate = 0.5,                    # mmol N/m³
                                                     iron = 1e-4)[limiting_nutrients]),  # mmol Fe / m³),
                detritus = DissolvedParticulate(grid, :DOP, :POP;
                                                dissolved_remineralisation_rate = 2/365/day,
                                                particulate_remineralisation_rate = 0.03/day,
                                                dissolved_fraction_of_remineralisation = 0.0,
                                                sinking_speeds = 10/day,
                                                open_bottom),
                inorganic_carbon = CarbonateSystem(),
                surface_PAR = default_surface_PAR,
                light_attenuation = PrescribedAttenuationPAR(grid, surface_PAR),
                kwargs...) where FT =
    NutrientsPlanktonDetritus(grid; nutrients, plankton, detritus, inorganic_carbon, light_attenuation, kwargs...)

"""
    NPZD(grid; limiting_nutrients = (:nitrate,), open_bottom = true,
               implicit_sinking = false, store_flux = false, kwargs...)

Construct the `NPZD` (Nutrient-Phytoplankton-Zooplankton-Detritus) preset of the
[`NutrientsPlanktonDetritus`](@ref) framework. It couples the [`Nutrients`](@ref) selected by
`limiting_nutrients` with a [`PhytoZoo`](@ref) plankton (phytoplankton `P` and zooplankton `Z`)
parameterised after Kuhn et al. (2015), a single-class [`Detritus`](@ref) pool (`D`), and the default
two-band light model.

Keyword Arguments
=================

- `grid`: (required) the geometry to build the model on
- `limiting_nutrients`: a tuple of the nutrients that limit growth, drawn from `:nitrate` (or
  `:ammonia` to split nitrogen into `NO₃`/`NH₄`), `:phosphate`, and `:iron`
- `open_bottom`: whether detritus and phytoplankton can sink out of the bottom of the domain
- `implicit_sinking`, `store_flux`: passed to the default `detritus` (see [`Detritus`](@ref))
- `surface_PAR`: the surface photosynthetically active radiation passed to the default light model
- any other keyword argument is forwarded to [`NutrientsPlanktonDetritus`](@ref)
"""
NPZD(grid::AbstractGrid{FT};
     limiting_nutrients = (:nitrate, ),
     open_bottom = true,
     implicit_sinking = false,
     store_flux = false,
     nutrients = Nutrients(:ammonia in limiting_nutrients ? NitrateAmmonia{FT}() : N,
                           :phosphate in limiting_nutrients ? PO₄ : nothing,
                           :iron in limiting_nutrients ? Fe : nothing,
                           nothing),
     plankton = PhytoZoo(grid;
                         open_bottom,
                         nutrient_half_saturations = (nitrate = 2.3868,                     # mmol N/m³
                                                      ammonia = 0.001,                   # mmol N/m³
                                                      iron = 2e-4)[limiting_nutrients], # mmol Fe / m³
                         phytoplankton_maximum_growth_rate = 0.6989 / day,
                         phytoplankton_exudation_fraction = zero(FT),
                         temperature_coefficient = 1.88,
                         phytoplankton_mortality_rate = (0.066 + 0.0101)/day,
                         preference_for_phytoplankton = one(FT),
                         grazing_half_saturation = 0.5573,
                         zooplankton_mortality_rate = 0.3395 / day,
                         zooplankton_excretion_rate = 0.0102 / day,
                         zooplankton_assimilation_fraction = 0.9116,
                         phytoplankton_sinking_speed = 0.2551/day,
                         excretion_inorganic_fraction = one(FT),
                         phytoplankton_solid_waste_fraction = 0.0101 / (0.066 + 0.0101),
                         maximum_grazing_rate = 2.1522 / day,
                         light_limitation = PlanktonModels.AnalyticalLightLimitation(),
                         light_half_saturation = (0.6989/day)/(0.1953/day)),
     detritus = Detritus(grid; open_bottom, implicit_sinking, store_flux),
     surface_PAR = default_surface_PAR,
     light_attenuation = default_light(grid, surface_PAR),
     kwargs...) where FT =
    NutrientsPlanktonDetritus(grid; nutrients, plankton, detritus, light_attenuation, kwargs...)

"""
    LOBSTER(grid; limiting_nutrients = (:nitrate, :ammonia), open_bottom = true,
                  implicit_sinking = false, store_flux = false, kwargs...)

Construct the [LOBSTER](@ref) preset of the [`NutrientsPlanktonDetritus`](@ref) framework. By
default it splits nitrogen into nitrate (`NO₃`) and ammonia (`NH₄`) via [`NitrateAmmonia`](@ref),
couples a [`PhytoZoo`](@ref) plankton (phytoplankton `P` and zooplankton `Z`), a dissolved-and-two-
particulate [`DissolvedParticulate`](@ref) detritus (`DOM`, `sPOM`, `bPOM`), and the default two-band
light model. Pass `inorganic_carbon = CarbonateSystem()` and/or `oxygen = Oxygen()` to add carbonate
chemistry and oxygen.

Keyword Arguments
=================

- `grid`: (required) the geometry to build the model on
- `limiting_nutrients`: a tuple of the nutrients that limit growth, drawn from `:nitrate`, `:ammonia`,
  `:phosphate`, and `:iron`
- `open_bottom`: whether detritus can sink out of the bottom of the domain
- `implicit_sinking`, `store_flux`: passed to the default `detritus` (see [`DissolvedParticulate`](@ref))
- `surface_PAR`: the surface photosynthetically active radiation passed to the default light model
- any other keyword argument is forwarded to [`NutrientsPlanktonDetritus`](@ref) (e.g.
  `inorganic_carbon`, `oxygen`)
"""
LOBSTER(grid::AbstractGrid{FT};
        limiting_nutrients = (:nitrate, :ammonia),
        open_bottom = true,
        implicit_sinking = false,
        store_flux = false,
        nutrients = Nutrients(:ammonia in limiting_nutrients ? NitrateAmmonia{FT}() : N,
                              :phosphate in limiting_nutrients ? PO₄ : nothing,
                              :iron in limiting_nutrients ? Fe : nothing,
                              nothing),
        plankton = PhytoZoo(FT;
                            nutrient_half_saturations = (nitrate = 0.7,                     # mmol N/m³
                                                         ammonia = 0.001,                   # mmol N/m³
                                                         iron = 2e-4)[limiting_nutrients]), # mmol Fe / m³
        detritus = DissolvedParticulate(grid; open_bottom, implicit_sinking, store_flux),
        surface_PAR = default_surface_PAR,
        light_attenuation = default_light(grid, surface_PAR),
        kwargs...) where FT =
    NutrientsPlanktonDetritus(grid; nutrients, plankton, detritus, light_attenuation, kwargs...)

"""
    MITgcmDIC(grid; open_bottom = true, implicit_sinking = false, store_flux = false, kwargs...)

Construct a [`NutrientsPlanktonDetritus`](@ref) preset matching the MITgcm DIC package
(Dutkiewicz et al., 2005). It tracks phosphate (`PO₄`), dissolved organic phosphorus (`DOP`),
particulate organic phosphorus (`POP`), iron (`Fe`) with ligand equilibrium and scavenging
([`SimpleIron`](@ref)), dissolved inorganic carbon (`DIC`), alkalinity (`Alk`), and oxygen (`O₂`).

Community productivity is computed by [`ImplicitProductivity`](@ref) (equivalent to MITgcm's
`bio_export.F`), limited by phosphate, iron, and light.

External iron sources (aeolian dust deposition, sediment flux) should be applied as Oceananigans
`Forcing` on the `Fe` tracer.

Keyword Arguments
=================

- `grid`: (required) the geometry to build the model on
- `open_bottom`: whether detritus can sink out of the bottom of the domain
- `implicit_sinking`, `store_flux`: passed to the default `detritus` (see [`DissolvedParticulate`](@ref))
- `surface_PAR`: the surface photosynthetically active radiation passed to the default light model
- any other keyword argument is forwarded to [`NutrientsPlanktonDetritus`](@ref) (e.g. `nutrients`,
  `plankton`, `detritus`, `oxygen`, `light_attenuation`)
"""
MITgcmDIC(grid::AbstractGrid{FT};
          open_bottom = true,
          implicit_sinking = false,
          store_flux = false,
          nutrients = Nutrients(nothing, PO₄, SimpleIron{FT}(), nothing),
          plankton = ImplicitProductivity(FT;
                                          maximum_community_productivity = 2 / (360 * day),  # mmol P / m³ / s
                                          light_half_saturation = 30.0,                      # W / m²
                                          dissolved_fraction_of_waste = 0.67,
                                          carbon_ratio = 117.0,                              # mol C / mol P
                                          nitrogen_ratio = 16.0,                             # mol N / mol P
                                          iron_ratio = 4.68e-4,                              # mol Fe / mol P
                                          rain_ratio = 0.07,                                 # mol CaCO₃ / mol C
                                          nutrient_half_saturations =
                                              (phosphate = 0.5,                              # mmol P / m³
                                               iron = 1.2e-4)),                              # mmol Fe / m³
          detritus = DissolvedParticulate(grid, :DOP, :POP;
                                          dissolved_remineralisation_rate = 1 / (6 * 30 * day), # 1/s
                                          particulate_remineralisation_rate = 0.03 / day,
                                          dissolved_fraction_of_remineralisation = 0.0,
                                          sinking_speeds = 10 / day,
                                          open_bottom, implicit_sinking, store_flux),
          inorganic_carbon = CarbonateSystem(),
          oxygen = Oxygen(FT;
                          production_oxygen_carbon_ratio = 170 / 117,     # |R_OP / R_CP|
                          nitrification_oxygen_carbon_ratio = 16 / 117),  # R_NP / R_CP
          surface_PAR = default_surface_PAR,
          light_attenuation = PrescribedAttenuationPAR(grid, surface_PAR),
          kwargs...) where FT =
    NutrientsPlanktonDetritus(grid; nutrients, plankton, detritus, inorganic_carbon, oxygen, light_attenuation, kwargs...)

validate_many_phyto_zoo(plankton, nutrients, detritus) = nothing

# its uptake is split between nitrate and ammonia, its silicifiers take up silicate, and it takes up the dissolved
# organic phosphorus of the multi-element detritus
function validate_many_phyto_zoo(plankton::ManyPhytoZoo, nutrients, detritus)
    nutrients.nitrogen isa NitrateAmmonia ||
        throw(ArgumentError("`ManyPhytoZoo` needs `NitrateAmmonia` as the nitrogen nutrient"))

    any(a -> haskey(a.nutrient_half_saturations, :Si), plankton.autotrophs) && isnothing(nutrients.silicate) &&
        throw(ArgumentError("A `ManyPhytoZoo` with a silicifying autotroph needs a silicate nutrient"))

    detritus isa MultiElementRefractoryDissolvedParticulate ||
        throw(ArgumentError("`ManyPhytoZoo` needs `MultiElementRefractoryDissolvedParticulate` as the detritus"))

    return nothing
end

#####
##### MARBL's plankton
#####

"""
    MARBL_small_phytoplankton([FT = Float64;] kwargs...)

MARBL's small phytoplankton in CESM2.1: an [`Autotroph`](@ref) with a [`GrowthLimitedCalcification`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.GrowthLimitedCalcification).
"""
MARBL_small_phytoplankton(FT = Float64; calcification = GrowthLimitedCalcification(FT), kwargs...) = Autotroph(FT; calcification, kwargs...)

"""
    MARBL_diatoms([FT = Float64;] kwargs...)

MARBL's diatoms in CESM2.1: an [`Autotroph`](@ref) which takes up silicon.
"""
MARBL_diatoms(FT = Float64;
              nutrient_half_saturations = (NO₃ = 0.5, NH₄ = 0.05, PO₄ = 0.05, DOP = 0.5, Fe = 7e-5, Si = 0.7), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe, kSiO3)
              initial_light_slope = 0.28 / day,       # mmol C m² / (mg Chl W s) (alphaPI)
              maximum_chlorophyll_nitrogen_ratio = 4, # mg Chl / mmol N (thetaN_max)
              minimum_aggregation_rate = 0.02 / day,  # 1/s (agg_rate_min)
              loss_threshold = 0.02,                  # mmol C/m³ (loss_thres)
              kwargs...) =
    Autotroph(FT; nutrient_half_saturations, initial_light_slope, maximum_chlorophyll_nitrogen_ratio,
                  minimum_aggregation_rate, loss_threshold, kwargs...)

"""
    MARBL_diazotrophs([FT = Float64;] kwargs...)

MARBL's diazotrophs in CESM2.1: an [`Autotroph`](@ref) which fixes nitrogen.
"""
MARBL_diazotrophs(FT = Float64;
                  nutrient_half_saturations = (NO₃ = 2, NH₄ = 0.2, PO₄ = 0.015, DOP = 0.075, Fe = 4.5e-5), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe)
                  nitrogen_fixer = true,             # (Nfixer)
                  maximum_growth_rate = 2.5 / day,   # 1/s (PCref)
                  temperature_threshold = 15,        # °C (temp_thres)
                  loss_threshold = 0.02,             # mmol C/m³ (loss_thres)
                  cold_loss_threshold = 0.001,       # mmol C/m³ (loss_thres2)
                  maximum_iron_quota = 60e-6,        # mol Fe / mol C (gQfe_0)
                  kwargs...) =
    Autotroph(FT; nutrient_half_saturations, nitrogen_fixer, maximum_growth_rate, temperature_threshold,
                  loss_threshold, cold_loss_threshold, maximum_iron_quota, kwargs...)

"""
    MARBL_zooplankton([FT = Float64;] kwargs...)

MARBL's zooplankton in CESM2.1: a [`Heterotroph`](@ref) grazing the autotrophs `sp`, `diat` and `diaz`.
"""
MARBL_zooplankton(FT = Float64;
                  grazing = (Grazing(FT; prey = :sp),
                             Grazing(FT; prey = :diat,
                                         maximum_grazing_rate = 3.15 / day, # 1/s (z_umax_0)
                                         zooplankton_fraction = 0.25,       # (graze_zoo)
                                         particulate_fraction = 0.39,       # (graze_poc)
                                         detritus_fraction = 0.24),         # (f_zoo_detr)
                             Grazing(FT; prey = :diaz,
                                         particulate_fraction = 0.1)),      # (graze_poc)
                  kwargs...) =
    Heterotroph(FT; grazing, kwargs...)

"""
    MARBL_plankton([FT = Float64;] kwargs...)

MARBL's plankton in CESM2.1: a [`ManyPhytoZoo`](@ref) of small phytoplankton `sp`
([`MARBL_small_phytoplankton`](@ref)), diatoms `diat` ([`MARBL_diatoms`](@ref)), diazotrophs `diaz`
([`MARBL_diazotrophs`](@ref)) and one zooplankton `zoo` ([`MARBL_zooplankton`](@ref)). The keyword arguments are
passed to [`ManyPhytoZoo`](@ref).

Example
=======

```jldoctest
julia> using OceanBioME

julia> MARBL_plankton()
ManyPhytoZoo (:spC, :spChl, :spP, :spFe, :spCaCO₃, :diatC, :diatChl, :diatP, :diatFe, :diatSi, :diazC, :diazChl, :diazP, :diazFe, :zooC)
├── Autotrophs: sp, diat, diaz
└── Zooplankton: zoo grazing (:sp,), (:diat,), (:diaz,)
```
"""
MARBL_plankton(FT = Float64; kwargs...) =
    ManyPhytoZoo(FT; autotrophs = (sp = MARBL_small_phytoplankton(FT), diat = MARBL_diatoms(FT), diaz = MARBL_diazotrophs(FT)),
                     zooplankton = (; zoo = MARBL_zooplankton(FT)), kwargs...)
