using Oceananigans.Units

using OceanBioME: ImplicitSinking, followed_class, dissolution_length, ProportionalRemineralisation, UndecayedProduction,
                  DepthOxygenDependentDissolutionLength
using OceanBioME.Light:
    TwoBandPhotosyntheticallyActiveRadiation,
    SingleBandPhotosyntheticallyActiveRadiation,
    PrescribedAttenuationPAR

using OceanBioME.Models.CarbonChemistryModel: CarbonChemistry

using Oceananigans.Fields: ConstantField, ZFaceField

using .PlanktonModels: limiting_nutrients, GrowthLimitedCalcification, CarbonDioxideDependentCalcification, PowerLawTemperatureDependence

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
    validate_carbon_dioxide(plankton, inorganic_carbon)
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

function validate_multi_element_detritus(detritus::MultiElementRefractoryDissolvedParticulate, nutrients, inorganic_carbon, oxygen, sediment)
    isnothing(nutrients.nitrogen) && !isnothing(inorganic_carbon) &&
        throw(ArgumentError("`MultiElementRefractoryDissolvedParticulate` with inorganic carbon needs a nitrogen nutrient"))

    sediment isa BurialSediment && !(detritus.sinking isa ImplicitSinking) &&
        throw(ArgumentError("`BurialSediment` needs a `MultiElementRefractoryDissolvedParticulate` to sink implicitly (`implicit_sinking = true`)"))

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

# the carbon dioxide is solved for from the `DIC` and `Alk`
validate_carbon_dioxide(plankton, inorganic_carbon) = nothing

function validate_carbon_dioxide(plankton::ManyPhytoZoo, inorganic_carbon)
    isnothing(plankton.carbon_dioxide) || inorganic_carbon isa InorganicCarbonModels.AbstractInorganicCarbon{1} ||
        throw(ArgumentError("A `ManyPhytoZoo` with autotrophs which depend on the carbon dioxide needs an `inorganic_carbon` with `DIC` and `Alk` tracers"))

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
    MARBL_small_phytoplankton([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's small phytoplankton in CESM2.1, an [`Autotroph`](@ref) with a [`GrowthLimitedCalcification`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.GrowthLimitedCalcification), or with
`coccolithophores = true` in CESM2.1 with coccolithophores, where they do not calcify.
"""
MARBL_small_phytoplankton(FT = Float64;
                          coccolithophores = false,
                          calcification = coccolithophores ? nothing : GrowthLimitedCalcification(FT),
                          nutrient_half_saturations = (NO₃ = coccolithophores ? 0.2 : 0.25, NH₄ = 0.01,
                                                       PO₄ = coccolithophores ? 0.005 : 0.01, DOP = 0.3, Fe = 3e-5), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe)
                          maximum_growth_rate = (coccolithophores ? 4.4 : 5) / day,   # 1/s (PCref)
                          initial_light_slope = (coccolithophores ? 0.35 : 0.39) / day, # mmol C m² / (mg Chl W s) (alphaPI)
                          maximum_iron_quota = coccolithophores ? 35e-6 : 30e-6,    # mol Fe / mol C (gQfe_0)
                          minimum_iron_quota = coccolithophores ? 3e-6 : 2.5e-6,    # mol Fe / mol C (gQfe_min)
                          kwargs...) =
    Autotroph(FT; calcification, nutrient_half_saturations, maximum_growth_rate, initial_light_slope, maximum_iron_quota,
                  minimum_iron_quota, kwargs...)

"""
    MARBL_diatoms([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's diatoms in CESM2.1, or with `coccolithophores = true` in CESM2.1 with coccolithophores: an
[`Autotroph`](@ref) which takes up silicon.
"""
MARBL_diatoms(FT = Float64;
              coccolithophores = false,
              nutrient_half_saturations = (NO₃ = 0.5, NH₄ = 0.05, PO₄ = 0.05, DOP = 0.5,
                                           Fe = coccolithophores ? 8e-5 : 7e-5, Si = coccolithophores ? 1.8 : 0.7), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe, kSiO3)
              initial_light_slope = (coccolithophores ? 0.39 : 0.28) / day, # mmol C m² / (mg Chl W s) (alphaPI)
              maximum_chlorophyll_nitrogen_ratio = 4,                       # mg Chl / mmol N (thetaN_max)
              minimum_aggregation_rate = 0.02 / day,                        # 1/s (agg_rate_min)
              loss_threshold = 0.02,                                        # mmol C/m³ (loss_thres)
              maximum_iron_quota = coccolithophores ? 35e-6 : 30e-6,        # mol Fe / mol C (gQfe_0)
              minimum_iron_quota = coccolithophores ? 3e-6 : 2.5e-6,        # mol Fe / mol C (gQfe_min)
              kwargs...) =
    Autotroph(FT; nutrient_half_saturations, initial_light_slope, maximum_chlorophyll_nitrogen_ratio,
                  minimum_aggregation_rate, loss_threshold, maximum_iron_quota, minimum_iron_quota, kwargs...)

"""
    MARBL_diazotrophs([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's diazotrophs in CESM2.1, or with `coccolithophores = true` in CESM2.1 with coccolithophores: an
[`Autotroph`](@ref) which fixes nitrogen.
"""
MARBL_diazotrophs(FT = Float64;
                  coccolithophores = false,
                  nutrient_half_saturations = (NO₃ = 2, NH₄ = 0.2, PO₄ = 0.015, DOP = coccolithophores ? 0.1 : 0.075, Fe = 4.5e-5), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe)
                  nitrogen_fixer = true,                                 # (Nfixer)
                  maximum_growth_rate = (coccolithophores ? 2.2 : 2.5) / day, # 1/s (PCref)
                  temperature_threshold = 15,                            # °C (temp_thres)
                  loss_threshold = 0.02,                                 # mmol C/m³ (loss_thres)
                  cold_loss_threshold = 0.001,                           # mmol C/m³ (loss_thres2)
                  maximum_iron_quota = coccolithophores ? 70e-6 : 60e-6, # mol Fe / mol C (gQfe_0)
                  minimum_iron_quota = coccolithophores ? 6e-6 : 2.5e-6, # mol Fe / mol C (gQfe_min)
                  kwargs...) =
    Autotroph(FT; nutrient_half_saturations, nitrogen_fixer, maximum_growth_rate, temperature_threshold,
                  loss_threshold, cold_loss_threshold, maximum_iron_quota, minimum_iron_quota, kwargs...)

"""
    MARBL_coccolithophores([FT = Float64;] kwargs...)

MARBL's coccolithophores in CESM2.1 with coccolithophores: an [`Autotroph`](@ref) with a
[`CarbonDioxideDependentCalcification`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.CarbonDioxideDependentCalcification), a [`PowerLawTemperatureDependence`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.PowerLawTemperatureDependence) and growth limited by the
dissolved carbon dioxide.
"""
MARBL_coccolithophores(FT = Float64;
                       nutrient_half_saturations = (NO₃ = 0.2, NH₄ = 0.01, PO₄ = 0.006, DOP = 0.25, Fe = 3.15e-5), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe)
                       calcification = CarbonDioxideDependentCalcification(FT), # (exp_calcifier)
                       temperature_dependence = PowerLawTemperatureDependence(FT), # (temp_func_form_opt = "power")
                       carbon_dioxide_half_saturation = 1,       # mmol/m³ (kCO2)
                       maximum_growth_rate = 4.7 / day,          # 1/s (PCref)
                       initial_light_slope = 0.28 / day,         # mmol C m² / (mg Chl W s) (alphaPI)
                       maximum_chlorophyll_nitrogen_ratio = 3.5, # mg Chl / mmol N (thetaN_max)
                       temperature_threshold = 0,                # °C (temp_thres)
                       maximum_iron_quota = 35e-6,               # mol Fe / mol C (gQfe_0)
                       minimum_iron_quota = 3e-6,                # mol Fe / mol C (gQfe_min)
                       kwargs...) =
    Autotroph(FT; nutrient_half_saturations, calcification, temperature_dependence, carbon_dioxide_half_saturation,
                  maximum_growth_rate, initial_light_slope, maximum_chlorophyll_nitrogen_ratio, temperature_threshold,
                  maximum_iron_quota, minimum_iron_quota, kwargs...)

"""
    MARBL_zooplankton([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's zooplankton in CESM2.1, a [`Heterotroph`](@ref) grazing the autotrophs `sp`, `diat` and `diaz`, or with
`coccolithophores = true` in CESM2.1 with coccolithophores, grazing `cocco` too.
"""
MARBL_zooplankton(FT = Float64;
                  coccolithophores = false,
                  grazing = coccolithophores ?
                      (Grazing(FT; prey = :sp,
                                   maximum_grazing_rate = 3.6 / day,   # 1/s (z_umax_0)
                                   grazing_half_saturation = 0.54,     # mmol C/m³ (z_grz)
                                   sigmoidal = true),                  # (grazing_function)
                       Grazing(FT; prey = :diat,
                                   maximum_grazing_rate = 3.41 / day,  # 1/s (z_umax_0)
                                   grazing_half_saturation = 0.72,     # mmol C/m³ (z_grz)
                                   zooplankton_fraction = 0.25,        # (graze_zoo)
                                   particulate_fraction = 0.38,        # (graze_poc)
                                   detritus_fraction = 0.24),          # (f_zoo_detr)
                       Grazing(FT; prey = :diaz,
                                   maximum_grazing_rate = 3.35 / day,  # 1/s (z_umax_0)
                                   grazing_half_saturation = 0.6,      # mmol C/m³ (z_grz)
                                   particulate_fraction = 0.1),        # (graze_poc)
                       Grazing(FT; prey = :cocco,
                                   maximum_grazing_rate = 2.95 / day,  # 1/s (z_umax_0)
                                   grazing_half_saturation = 0.854,    # mmol C/m³ (z_grz)
                                   zooplankton_fraction = 0.25,        # (graze_zoo)
                                   particulate_fraction = 0.3,         # (graze_poc)
                                   detritus_fraction = 0.18)) :        # (f_zoo_detr)
                      (Grazing(FT; prey = :sp),
                       Grazing(FT; prey = :diat,
                                   maximum_grazing_rate = 3.15 / day,  # 1/s (z_umax_0)
                                   zooplankton_fraction = 0.25,        # (graze_zoo)
                                   particulate_fraction = 0.39,        # (graze_poc)
                                   detritus_fraction = 0.24),          # (f_zoo_detr)
                       Grazing(FT; prey = :diaz,
                                   particulate_fraction = 0.1)),       # (graze_poc)
                  kwargs...) =
    Heterotroph(FT; grazing, kwargs...)

"""
    MARBL_plankton([FT = Float64;] coccolithophores = false, kwargs...)
    MARBL_plankton(grid; coccolithophores = false, carbon_chemistry = CarbonChemistry(eltype(grid)), kwargs...)

MARBL's plankton in CESM2.1: a [`ManyPhytoZoo`](@ref) of small phytoplankton `sp`
([`MARBL_small_phytoplankton`](@ref)), diatoms `diat` ([`MARBL_diatoms`](@ref)), diazotrophs `diaz`
([`MARBL_diazotrophs`](@ref)) and one zooplankton `zoo` ([`MARBL_zooplankton`](@ref)). With
`coccolithophores = true` it is that of CESM2.1 with coccolithophores, which adds coccolithophores `cocco`
([`MARBL_coccolithophores`](@ref)) and needs the `grid`, for the carbon dioxide they depend on. The other keyword
arguments are passed to [`ManyPhytoZoo`](@ref).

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
MARBL_plankton(FT::DataType = Float64; coccolithophores = false, kwargs...) =
    ManyPhytoZoo(FT; marbl_plankton_keywords(FT, coccolithophores)..., kwargs...)

MARBL_plankton(grid::AbstractGrid{FT}; coccolithophores = false, kwargs...) where FT =
    ManyPhytoZoo(grid; marbl_plankton_keywords(FT, coccolithophores)..., kwargs...)

# the members, and the parameters of the `ManyPhytoZoo` which differ with coccolithophores
function marbl_plankton_keywords(FT, coccolithophores)
    autotrophs = (sp = MARBL_small_phytoplankton(FT; coccolithophores), diat = MARBL_diatoms(FT; coccolithophores),
                  diaz = MARBL_diazotrophs(FT; coccolithophores))

    zooplankton = (; zoo = MARBL_zooplankton(FT; coccolithophores))

    coccolithophores || return (; autotrophs, zooplankton)

    return (autotrophs = merge(autotrophs, (; cocco = MARBL_coccolithophores(FT))), zooplankton,
            maximum_calcium_carbonate_quota = 2,          # mol CaCO₃ / mol C (QCaCO3_max)
            grazed_calcium_carbonate_dissolution = 0.7)   # (f_graze_CaCO3_remin)
end

#####
##### MARBL
#####

"""
    MARBL(grid; coccolithophores = false, dust_deposition = nothing, carbon_chemistry = CarbonChemistry(eltype(grid)),
                sediment = BurialSediment(grid; ...), open_bottom = !isnothing(sediment), surface_PAR = 100, kwargs...)

Construct a [`NutrientsPlanktonDetritus`](@ref) preset after the Marine Biogeochemistry Library, MARBL
([Long2021](@citet); tag `cesm2.2-n00`), in its CESM2.1 configuration: small phytoplankton, diatoms, diazotrophs and
one zooplankton ([`ManyPhytoZoo`](@ref)); nitrate, ammonia, phosphate, silicate, and iron with scavenging and a
prognostic ligand; semi-labile and refractory dissolved organic matter and particulates which sink implicitly with
mineral ballast ([`MultiElementRefractoryDissolvedParticulate`](@ref)); `DIC`, `Alk` and implicitly sinking calcium
carbonate ([`ImplicitCalciumCarbonate`](@ref)); oxygen with denitrification ([`Oxygen`](@ref)); one band of light
([`SingleBandPhotosyntheticallyActiveRadiation`](@ref)); and burial and sedimentary denitrification at the sea floor
([`BurialSediment`](@ref)). The parameters are MARBL's.

The carbon chemistry is OceanBioME's default [`CarbonChemistry`](@ref), not MARBL's, which has a seawater density
of 1026 kg/m³, the fluoride constant of Dickson and Riley (`KF_dickson_riley`) and a bracketed pH solver
(`DRTSafeSolver`), and a calcium concentration of 0.01028 S / 35 mol/kg where OceanBioME's is 0.0103 S / 35 mol/kg.
The two differ by about one part in a million. It only acts on the coccolithophores and on the burial of calcium
carbonate.

The biogeochemistry reads the temperature tracer `T` and, for the sediment and the coccolithophores, the salinity
tracer `S`. The model must have them, as an ocean model does, and the biogeochemistry does not require them.

The iron MARBL releases from dissolving dust and adds from the sediments is not included, and should be applied as
Oceananigans `Forcing` on the `Fe` tracer.

Keyword Arguments
=================

- `grid`: (required) the geometry to build the model on
- `coccolithophores`: whether to add MARBL's coccolithophores (its `+cocco` configuration, in which the small
  phytoplankton do not calcify)
- `dust_deposition`: the dust deposited at the surface (kg/m²/s), passed to the default `detritus`, or `nothing`
- `carbon_chemistry`: the carbon chemistry of the default `plankton` and `sediment`
- `sediment`: the sediment; with `nothing` the bottom is closed, and what reaches the sea floor remineralises there.
- `open_bottom`: whether the particulates sink out of the bottom of the domain, by default only with a `sediment`
- `surface_PAR`: the surface photosynthetically active radiation passed to the default light model
- any other keyword argument is forwarded to [`NutrientsPlanktonDetritus`](@ref) (e.g. `nutrients`, `plankton`,
  `detritus`, `inorganic_carbon`, `oxygen`, `light_attenuation`)

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> biogeochemistry = MARBL(grid);

julia> Oceananigans.Biogeochemistry.required_biogeochemical_tracers(biogeochemistry)
(:NO₃, :NH₄, :PO₄, :Fe, :Lig, :Si, :spC, :spChl, :spP, :spFe, :spCaCO₃, :diatC, :diatChl, :diatP, :diatFe, :diatSi, :diazC, :diazChl, :diazP, :diazFe, :zooC, :DOC, :DON, :DOP, :rDOC, :rDON, :rDOP, :DIC, :Alk, :O₂)
```
"""
function MARBL(grid::AbstractGrid{FT};
               coccolithophores = false,
               dust_deposition = nothing, # kg/m²/s
               carbon_chemistry = CarbonChemistry(FT),
               sediment = BurialSediment(grid; organic_carbon_burial_coefficient = 2.54,      # (POC_bury_coeff)
                                               organic_nitrogen_burial_coefficient = 0.5,     # (PON_bury_coeff)
                                               organic_phosphorus_burial_coefficient = 0.36,  # (POP_bury_coeff)
                                               silica_burial_coefficient = 1.53,              # (bSi_bury_coeff)
                                               sedimentary_denitrification_coefficient = 1,   # mol N / mol C (parm_sed_denitrif_coeff)
                                               carbon_chemistry),
               open_bottom = !isnothing(sediment),
               nutrients = Nutrients(NitrateAmmonia{FT}(nitrification_rate = 0.06 / day,      # 1/s (parm_kappa_nitrif)
                                                        nitrification_light_limit = 1),       # W/m² (parm_nitrif_par_lim)
                                     PO₄,
                                     SimpleIron{FT}(; scavenging = ParticleScavenging(),
                                                      ligand_stability = 1e8,                 # m³/mmol (parm_Lig_stability)
                                                      total_ligand = PrognosticLigand(FT; uptake_ratio = 0.2,                         # (remin_to_Lig)
                                                                                          photodegradation_rate = 0.4373 * 4 / (365day), # 1/s
                                                                                          low_ligand_threshold = nothing,
                                                                                          interface_light = true),
                                                      sinking = ImplicitSinking(grid, (; PFe = ProportionalRemineralisation(:POC;
                                                                                           desorption_rate = 1e-4,       # 1/m (parm_Fe_desorption_rate0)
                                                                                           reference_ratio = 3e-6));     # mol Fe / mol C (parm_Red_Fe_C)
                                                                                open_bottom)),
                                     Si),
               plankton = MARBL_plankton(grid; coccolithophores, carbon_chemistry),
               detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dust_deposition, open_bottom),
               inorganic_carbon = ImplicitCalciumCarbonate(grid; particulate_fraction = nothing, store_flux = true, open_bottom,
                                                                 dissolution_lengths = (soft_CaCO₃ = DepthOxygenDependentDissolutionLength(base_length = 500), # m
                                                                                        hard_CaCO₃ = UndecayedProduction(40000)),                              # m
                                                                 nitrogen_only_alkalinity = true),
               oxygen = Oxygen(FT; production_oxygen_carbon_ratio = 138 / 117,        # mol O₂ / mol C
                                   nitrogen_fixation_oxygen_carbon_ratio = 150 / 117, # mol O₂ / mol C
                                   nitrification_oxygen_nitrogen_ratio = 2,           # mol O₂ / mol N
                                   low_oxygen_limit = 5,                              # mmol O₂/m³ (parm_o2_min)
                                   low_oxygen_width = 5,                              # mmol O₂/m³ (parm_o2_min_delta)
                                   limit_nitrification_oxygen = true,
                                   denitrification_carbon_nitrogen_ratio = 117 / 136), # mol C / mol N (denitrif_C_N)
               surface_PAR = default_surface_PAR,
               light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; interface_field = ZFaceField(grid)),
               kwargs...) where FT

    return NutrientsPlanktonDetritus(grid; nutrients, plankton, detritus, inorganic_carbon, oxygen, light_attenuation, sediment, kwargs...)
end
