using Oceananigans.Grids: znode, Center
using OceanBioME.Light: subcolumn_light, subcolumn_average

"""
    GrowthLimitedCalcification([FT = Float64;] kwargs...)

The calcification of an [`Autotroph`](@ref) after MARBL's implicit calcifiers: calcium carbonate is formed at
`production_fraction` of the photosynthesis times the square of the nutrient limitation, tapered to nothing from
`full_temperature` down to `minimum_temperature`, and raised in proportion to the carbon above `bloom_threshold` up
to `maximum_production_fraction` of the photosynthesis. The fraction of its grazed carbon which goes to sinking
particles is

    max(minimum_grazed_particulate_ratio × Q, min(grazed_particulate_factor × (P′ + 0.6)^1.6, maximum_grazed_particulate_fraction)),

where `Q` is its calcium carbonate quota and `P′` (mmol C/m³) its carbon above its loss threshold.

Keyword Arguments
=================

- `production_fraction`: mol CaCO₃ / mol C (MARBL's `parm_f_prod_sp_CaCO3`)
- `maximum_production_fraction`: mol CaCO₃ / mol C (`f_photosp_CaCO3`)
- `bloom_threshold`: mmol C/m³ (`CaCO3_sp_thres`)
- `full_temperature`, `minimum_temperature`: °C (`CaCO3_temp_thres1`, `CaCO3_temp_thres2`)
- `minimum_grazed_particulate_ratio`: mol C / mol CaCO₃ (`caco3_poc_min`)
- `grazed_particulate_factor`: (mmol C/m³)^-1.6 (`spc_poc_fac`)
- `maximum_grazed_particulate_fraction`: dimensionless (`f_graze_sp_poc_lim`)
"""
struct GrowthLimitedCalcification{FT}
                    production_fraction :: FT # mol CaCO₃ / mol C
            maximum_production_fraction :: FT # mol CaCO₃ / mol C
                        bloom_threshold :: FT # mmol C/m³
                       full_temperature :: FT # °C
                    minimum_temperature :: FT # °C
       minimum_grazed_particulate_ratio :: FT # mol C / mol CaCO₃
              grazed_particulate_factor :: FT # (mmol C/m³)^-1.6
    maximum_grazed_particulate_fraction :: FT
end

GrowthLimitedCalcification(FT = Float64;
                      production_fraction = 0.07,                 # mol CaCO₃ / mol C (parm_f_prod_sp_CaCO3)
                      maximum_production_fraction = 0.4,          # mol CaCO₃ / mol C (f_photosp_CaCO3)
                      bloom_threshold = 2.5,                      # mmol C/m³ (CaCO3_sp_thres)
                      full_temperature = 4,                       # °C (CaCO3_temp_thres1)
                      minimum_temperature = -2,                   # °C (CaCO3_temp_thres2)
                      minimum_grazed_particulate_ratio = 0.4,     # mol C / mol CaCO₃ (caco3_poc_min)
                      grazed_particulate_factor = 0.13,           # (mmol C/m³)^-1.6 (spc_poc_fac)
                      maximum_grazed_particulate_fraction = 0.36) = # (f_graze_sp_poc_lim)
    GrowthLimitedCalcification{FT}(production_fraction, maximum_production_fraction, bloom_threshold, full_temperature,
                              minimum_temperature, minimum_grazed_particulate_ratio, grazed_particulate_factor,
                              maximum_grazed_particulate_fraction)

"""
    CarbonDioxideDependentCalcification([FT = Float64;] kwargs...)

The calcification of an [`Autotroph`](@ref) after MARBL's explicit calcifiers (its coccolithophores): calcium
carbonate is formed at the ratio

    max(0, phosphate_limitation_coefficient × (1 - VPO₄) + max(0, base_ratio - carbon_dioxide_coefficient × CO₂ + min(1, max(0, temperature_coefficient × T³))))

to the photosynthesis, where `T` (°C) is the temperature, `CO₂` (mmol/m³) the dissolved carbon dioxide and `VPO₄`
the phosphate's share of the phosphorus limitation. Its grazed carbon goes to sinking particles at the
[`Grazing`](@ref)'s `particulate_fraction`. The defaults are MARBL's literals in `compute_autotroph_calcification`.

Keyword Arguments
=================

- `temperature_coefficient`: mol CaCO₃ / mol C / °C³
- `carbon_dioxide_coefficient`: mol CaCO₃ / mol C / (mmol CO₂/m³)
- `base_ratio`: mol CaCO₃ / mol C
- `phosphate_limitation_coefficient`: mol CaCO₃ / mol C
"""
struct CarbonDioxideDependentCalcification{FT}
             temperature_coefficient :: FT # mol CaCO₃ / mol C / °C³
          carbon_dioxide_coefficient :: FT # mol CaCO₃ / mol C / (mmol/m³)
                          base_ratio :: FT # mol CaCO₃ / mol C
    phosphate_limitation_coefficient :: FT # mol CaCO₃ / mol C
end

CarbonDioxideDependentCalcification(FT = Float64;
                                    temperature_coefficient = 1e-4,           # mol CaCO₃ / mol C / °C³
                                    carbon_dioxide_coefficient = 0.0136,      # mol CaCO₃ / mol C / (mmol/m³)
                                    base_ratio = 0.21,                        # mol CaCO₃ / mol C
                                    phosphate_limitation_coefficient = 0.48) = # mol CaCO₃ / mol C
    CarbonDioxideDependentCalcification{FT}(temperature_coefficient, carbon_dioxide_coefficient, base_ratio,
                                            phosphate_limitation_coefficient)

"""
    PowerLawTemperatureDependence([FT = Float64;] coefficient = 0.12, maximum_temperature = 27, exponent = 0.4)

The temperature dependence of the rates of a member of a [`ManyPhytoZoo`](@ref) after MARBL's `power` form,
`coefficient × max(0, min(T, maximum_temperature))^exponent` with `T` in °C, in place of the `ManyPhytoZoo`'s Q₁₀.
The defaults are MARBL's literals in `compute_temperature_functional_form`.
"""
struct PowerLawTemperatureDependence{FT}
            coefficient :: FT # °C^-exponent
    maximum_temperature :: FT # °C
               exponent :: FT
end

PowerLawTemperatureDependence(FT = Float64; coefficient = 0.12, maximum_temperature = 27, exponent = 0.4) = # °C^-exponent, °C, -
    PowerLawTemperatureDependence{FT}(coefficient, maximum_temperature, exponent)

"""
    Autotroph([FT = Float64;] kwargs...)

A phytoplankton of a [`ManyPhytoZoo`](@ref), after MARBL's autotrophs: carbon, chlorophyll, phosphorus and iron
tracers, with nitrogen at a fixed ratio to the carbon, a silicon tracer when its `nutrient_half_saturations` have an
`Si` (a silicifier), and a calcium carbonate tracer when it has a `calcification`. The tracers are named after the
autotroph's key in the `ManyPhytoZoo`: `sp` has `spC`, `spChl`, `spP`, `spFe`, `spSi` and `spCaCO₃`. The defaults
are those of MARBL's small phytoplankton in CESM2.1, without its calcification.

Keyword Arguments
=================

- `nutrient_half_saturations`: a `NamedTuple` `(NO₃ = …, NH₄ = …, PO₄ = …, DOP = …, Fe = …)`, with `Si` for a
  silicifier (mmol/m³; MARBL's `kNO3`, `kNH4`, `kPO4`, `kDOP`, `kFe`, `kSiO3`)
- `calcification`: `nothing`, a [`GrowthLimitedCalcification`](@ref) or a [`CarbonDioxideDependentCalcification`](@ref)
- `temperature_dependence`: `nothing` for the `ManyPhytoZoo`'s Q₁₀, or a [`PowerLawTemperatureDependence`](@ref)
  (MARBL's `temp_func_form_opt`)
- `carbon_dioxide_half_saturation`: `nothing` for growth which is not limited by the dissolved carbon dioxide, or its
  half saturation (mmol CO₂/m³; `kCO2` of MARBL's `is_carbon_limited` autotrophs)
- `nitrogen_fixer`: whether it fixes the nitrogen it needs, so that nitrogen does not limit its growth (`Nfixer`)
- `maximum_growth_rate`: at the reference temperature (1/s; `PCref`)
- `initial_light_slope`: of the photosynthesis to light curve (mmol C m² / (mg Chl W s); `alphaPI`)
- `maximum_chlorophyll_nitrogen_ratio`: mg Chl / mmol N (`thetaN_max`)
- `temperature_threshold`: below which it does not grow and keeps `cold_loss_threshold` (°C; `temp_thres`)
- `mortality_rate`: at the reference temperature (1/s; `mort`)
- `quadratic_mortality_rate`: of its aggregation (1/s / (mmol C/m³)^0.75; `mort2`)
- `maximum_aggregation_rate`, `minimum_aggregation_rate`: 1/s (`agg_rate_max`, `agg_rate_min`)
- `particulate_loss_fraction`: of the mortality which goes to sinking particles (`loss_poc`); a calcifier's is its
  calcium carbonate quota
- `loss_threshold`, `cold_loss_threshold`: the carbon which is not lost (mmol C/m³; `loss_thres`, `loss_thres2`)
- `maximum_iron_quota`, `minimum_iron_quota`: of its growth (mol Fe / mol C; `gQfe_0`, `gQfe_min`)

Example
=======

```jldoctest
julia> using OceanBioME

julia> Autotroph(nutrient_half_saturations = (NO₃ = 0.5, NH₄ = 0.05, PO₄ = 0.05, DOP = 0.5, Fe = 7e-5, Si = 0.7))
Autotroph limited by (:nitrate, :ammonia, :phosphate, :iron, :silicate)
```
"""
struct Autotroph{LN, FT, TR, K, CA, TD, KC} <: AbstractPlankton{LN}
                               tracers :: TR
             nutrient_half_saturations :: K  # mmol/m³
                         calcification :: CA
                temperature_dependence :: TD
        carbon_dioxide_half_saturation :: KC # mmol/m³
                        nitrogen_fixer :: Bool
                   maximum_growth_rate :: FT # 1/s
                   initial_light_slope :: FT # mmol C m² / (mg Chl W s)
    maximum_chlorophyll_nitrogen_ratio :: FT # mg Chl / mmol N
                 temperature_threshold :: FT # °C
                        mortality_rate :: FT # 1/s
              quadratic_mortality_rate :: FT # 1/s / (mmol C/m³)^0.75
              maximum_aggregation_rate :: FT # 1/s
              minimum_aggregation_rate :: FT # 1/s
             particulate_loss_fraction :: FT
                        loss_threshold :: FT # mmol C/m³
                   cold_loss_threshold :: FT # mmol C/m³
                    maximum_iron_quota :: FT # mol Fe / mol C
                    minimum_iron_quota :: FT # mol Fe / mol C

    Autotroph{LN}(tracers::TR, nutrient_half_saturations::K, calcification::CA, temperature_dependence::TD,
                  carbon_dioxide_half_saturation::KC, nitrogen_fixer, parameters::Vararg{FT}) where {LN, FT, TR, K, CA, TD, KC} =
        new{LN, FT, TR, K, CA, TD, KC}(tracers, nutrient_half_saturations, calcification, temperature_dependence,
                                       carbon_dioxide_half_saturation, nitrogen_fixer, parameters...)
end

function Autotroph(FT = Float64;
                   nutrient_half_saturations = (NO₃ = 0.25, NH₄ = 0.01, PO₄ = 0.01, DOP = 0.3, Fe = 3e-5), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe)
                   calcification = nothing,
                   temperature_dependence = nothing,         # (temp_func_form_opt)
                   carbon_dioxide_half_saturation = nothing, # mmol/m³ (kCO2)
                   nitrogen_fixer = false,                   # (Nfixer)
                   maximum_growth_rate = 5 / day,            # 1/s (PCref)
                   initial_light_slope = 0.39 / day,         # mmol C m² / (mg Chl W s) (alphaPI)
                   maximum_chlorophyll_nitrogen_ratio = 2.5, # mg Chl / mmol N (thetaN_max)
                   temperature_threshold = -10,              # °C (temp_thres)
                   mortality_rate = 0.1 / day,               # 1/s (mort)
                   quadratic_mortality_rate = 0.01 / day,    # 1/s / (mmol C/m³)^0.75 (mort2)
                   maximum_aggregation_rate = 0.5 / day,     # 1/s (agg_rate_max)
                   minimum_aggregation_rate = 0.01 / day,    # 1/s (agg_rate_min)
                   particulate_loss_fraction = 0,            # (loss_poc)
                   loss_threshold = 0.01,                    # mmol C/m³ (loss_thres)
                   cold_loss_threshold = 0,                  # mmol C/m³ (loss_thres2)
                   maximum_iron_quota = 30e-6,               # mol Fe / mol C (gQfe_0)
                   minimum_iron_quota = 2.5e-6)              # mol Fe / mol C (gQfe_min)

    limiting_nutrients = (:nitrate, :ammonia, :phosphate, :iron, (haskey(nutrient_half_saturations, :Si) ? (:silicate, ) : ())...)

    parameters = (maximum_growth_rate, initial_light_slope, maximum_chlorophyll_nitrogen_ratio, temperature_threshold,
                  mortality_rate, quadratic_mortality_rate, maximum_aggregation_rate, minimum_aggregation_rate,
                  particulate_loss_fraction, loss_threshold, cold_loss_threshold, maximum_iron_quota, minimum_iron_quota)

    return Autotroph{limiting_nutrients}(nothing, map(k -> convert(FT, k), nutrient_half_saturations), calcification,
                                         temperature_dependence, convert(Union{Nothing, FT}, carbon_dioxide_half_saturation),
                                         nitrogen_fixer, map(parameter -> convert(FT, parameter), parameters)...)
end

"""
    Grazing([FT = Float64;] prey, kwargs...)

The grazing of a [`Heterotroph`](@ref) on one class of prey, after MARBL's grazing relationships. The class is
grazed as one pool, at `maximum_grazing_rate × Z × P′ / (P′ + grazing_half_saturation)` at the reference temperature
(or with `P′²` and the half saturation squared when `sigmoidal`), where `Z` (mmol C/m³) is the grazer's carbon and
`P′` the total carbon of the prey above their loss thresholds, and each prey loses its share of `P′`.

Keyword Arguments
=================

- `prey`: the key of an autotroph or zooplankton of the [`ManyPhytoZoo`](@ref), or a tuple of them
- `maximum_grazing_rate`: at the reference temperature (1/s; MARBL's `z_umax_0`)
- `grazing_half_saturation`: mmol C/m³ (`z_grz`)
- `zooplankton_fraction`: of the grazed carbon which the grazer keeps (`graze_zoo`)
- `particulate_fraction`: which goes to sinking particles (`graze_poc`), except from a prey with a
  [`GrowthLimitedCalcification`](@ref)
- `dissolved_fraction`: which goes to dissolved organic carbon (`graze_doc`); the rest is respired
- `detritus_fraction`: of the grazer's losses which goes to sinking particles, weighted by what it grazes (`f_zoo_detr`)
- `sigmoidal`: whether the grazing is sigmoidal in `P′` (`grazing_function`)

Example
=======

```jldoctest
julia> using OceanBioME

julia> Grazing(prey = (:sp, :diaz))
Grazing of (:sp, :diaz)
```
"""
struct Grazing{P, FT}
                       prey :: P
       maximum_grazing_rate :: FT # 1/s
    grazing_half_saturation :: FT # mmol C/m³
       zooplankton_fraction :: FT
       particulate_fraction :: FT
         dissolved_fraction :: FT
          detritus_fraction :: FT
                  sigmoidal :: Bool
end

Grazing(FT = Float64;
        prey,
        maximum_grazing_rate = 3.3 / day, # 1/s (z_umax_0)
        grazing_half_saturation = 1.2,    # mmol C/m³ (z_grz)
        zooplankton_fraction = 0.3,       # (graze_zoo)
        particulate_fraction = 0,         # (graze_poc)
        dissolved_fraction = 0.06,        # (graze_doc)
        detritus_fraction = 0.12,         # (f_zoo_detr)
        sigmoidal = false) =              # (grazing_function)
    Grazing(prey isa Symbol ? (prey, ) : prey,
            map(parameter -> convert(FT, parameter),
                (maximum_grazing_rate, grazing_half_saturation, zooplankton_fraction, particulate_fraction,
                 dissolved_fraction, detritus_fraction))...,
            sigmoidal)

"""
    Heterotroph([FT = Float64;] grazing, kwargs...)

A zooplankton of a [`ManyPhytoZoo`](@ref), after MARBL's zooplankton: one carbon tracer, named after its key in the
`ManyPhytoZoo` (`zoo` has `zooC`), with nitrogen, phosphorus and iron at fixed ratios to the carbon. The defaults are
MARBL's.

Keyword Arguments
=================

- `grazing`: a tuple of the [`Grazing`](@ref) of each class of its prey
- `mortality_rate`: at the reference temperature (1/s; MARBL's `z_mort_0`)
- `quadratic_mortality_rate`: at the reference temperature (1/s / (mmol C/m³)^0.5; `z_mort2_0`)
- `loss_threshold`: the carbon which is not lost (mmol C/m³; `loss_thres`)
- `temperature_dependence`: `nothing` for the `ManyPhytoZoo`'s Q₁₀, or a [`PowerLawTemperatureDependence`](@ref)
  (`temp_func_form_opt`)

Example
=======

```jldoctest
julia> using OceanBioME

julia> Heterotroph(grazing = (Grazing(prey = :sp), Grazing(prey = :diat, particulate_fraction = 0.39)))
Heterotroph grazing (:sp,), (:diat,)
```
"""
struct Heterotroph{TR, G, TD, FT}
                     tracers :: TR
                     grazing :: G
      temperature_dependence :: TD
              mortality_rate :: FT # 1/s
    quadratic_mortality_rate :: FT # 1/s / (mmol C/m³)^0.5
              loss_threshold :: FT # mmol C/m³
end

Heterotroph(FT = Float64;
            grazing,
            mortality_rate = 0.1 / day,           # 1/s (z_mort_0)
            quadratic_mortality_rate = 0.4 / day, # 1/s / (mmol C/m³)^0.5 (z_mort2_0)
            loss_threshold = 0.075,               # mmol C/m³ (loss_thres)
            temperature_dependence = nothing) =   # (temp_func_form_opt)
    Heterotroph(nothing, grazing, temperature_dependence, convert(FT, mortality_rate), convert(FT, quadratic_mortality_rate),
                convert(FT, loss_threshold))

"""
    small_phytoplankton([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's small phytoplankton in CESM2.1, an [`Autotroph`](@ref) with a [`GrowthLimitedCalcification`](@ref), or with
`coccolithophores = true` in CESM2.1 with coccolithophores, where they do not calcify.
"""
small_phytoplankton(FT = Float64;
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
    diatoms([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's diatoms in CESM2.1, or with `coccolithophores = true` in CESM2.1 with coccolithophores: an
[`Autotroph`](@ref) which takes up silicon.
"""
diatoms(FT = Float64;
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
    diazotrophs([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's diazotrophs in CESM2.1, or with `coccolithophores = true` in CESM2.1 with coccolithophores: an
[`Autotroph`](@ref) which fixes nitrogen.
"""
diazotrophs(FT = Float64;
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
    coccolithophores([FT = Float64;] kwargs...)

MARBL's coccolithophores in CESM2.1 with coccolithophores: an [`Autotroph`](@ref) with a
[`CarbonDioxideDependentCalcification`](@ref), a [`PowerLawTemperatureDependence`](@ref) and growth limited by the
dissolved carbon dioxide.
"""
coccolithophores(FT = Float64;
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
    zooplankton([FT = Float64;] coccolithophores = false, kwargs...)

MARBL's zooplankton in CESM2.1, a [`Heterotroph`](@ref) grazing the autotrophs `sp`, `diat` and `diaz`, or with
`coccolithophores = true` in CESM2.1 with coccolithophores, grazing `cocco` too.
"""
zooplankton(FT = Float64;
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

struct ZeroConsistency end

"""
    ManyPhytoZoo([FT = Float64;] coccolithophores = false, autotrophs, zooplankton, zero_consistency = true, kwargs...)
    ManyPhytoZoo(grid; carbon_chemistry = CarbonChemistry(eltype(grid)), kwargs...)

A plankton component for the `plankton` slot of a [`NutrientsPlanktonDetritus`](@ref) model with any number of
phytoplankton and zooplankton, after MARBL (`marbl_interior_tendency_mod.F90`, tag `cesm2.2-n00`). Its unit is
carbon. Each [`Autotroph`](@ref) has carbon, chlorophyll, phosphorus and iron tracers (and silicon and calcium
carbonate for silicifiers and calcifiers) and each [`Heterotroph`](@ref) a carbon tracer, named after their keys in
`autotrophs` and `zooplankton`. It needs nitrate and ammonium ([`NitrateAmmonia`](@ref)), `PO₄`, `Fe`, `Si` for
silicifiers, and the dissolved organic phosphorus `DOP` of a [`MultiElementRefractoryDissolvedParticulate`](@ref);
calcifiers need an [`ImplicitCalciumCarbonate`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels.ImplicitCalciumCarbonate) with
`particulate_fraction = nothing`.

It reads the temperature tracer `T` (°C), which the model must have and the biogeochemistry does not require.

Autotrophs whose calcification or growth depends on the dissolved carbon dioxide need the `grid`: the component then
holds a field of the carbon dioxide (mmol/m³), which it computes from `DIC`, `Alk`, `T`, the salinity tracer `S`
(which the model must then have too), the nutrients and the pressure (the model's `pressure` field if it has one, in
bar, and otherwise hydrostatic) with its `carbon_chemistry` (a [`CarbonChemistry`](@ref)) each time the model's state
is updated.

The defaults are MARBL's in CESM2.1: small phytoplankton `sp`, diatoms `diat`, diazotrophs `diaz` and one
zooplankton `zoo`, or with `coccolithophores = true` those of CESM2.1 with coccolithophores, which adds
coccolithophores `cocco`.

Keyword Arguments
=================

- `coccolithophores`: whether the defaults are those of MARBL's CESM2.1 with coccolithophores
- `autotrophs`: a `NamedTuple` of [`Autotroph`](@ref)s
- `zooplankton`: a `NamedTuple` of [`Heterotroph`](@ref)s
- `zero_consistency`: whether negative tracers are read as zero and an autotroph is absent from a cell where any
  of its carbon, chlorophyll, phosphorus, iron or silicon is zero, as in MARBL
- `nitrogen_ratio`: of all the plankton (mol N / mol C; MARBL's `Q`)
- `zooplankton_phosphorus_ratio`, `zooplankton_iron_ratio`: mol P / mol C and mol Fe / mol C (`Qp_zoo`, `Qfe_zoo`)
- `temperature_coefficient`: the factor by which the rates rise over 10 °C (`Q_10`)
- `reference_temperature`: °C (`Tref`)
- `carbon_regularisation`: added to the carbon in the quotas (mmol C/m³; `epsC`)
- `rate_regularisation`: added to the growth rate in the light limitation (1/s; `epsTinv`)
- `labile_fraction`: of the mortality not lost to sinking particles which is respired (`parm_labile_ratio`)
- `dissolved_organic_nitrogen_fraction`: of the nitrogen of the dissolved organic carbon production which is
  dissolved organic nitrogen (`f_toDON`)
- `dissolved_organic_phosphorus_fraction`: of the phosphorus the autotrophs lose to neither the zooplankton nor
  sinking particles which is dissolved organic phosphorus (`f_toDOP`)
- `autotroph_mortality_exponent`, `zooplankton_mortality_exponent`: of the quadratic mortalities (`auto_mort2_exp`, `zoo_mort2_exp`)
- `phosphorus_quota_slope`: of the growth phosphorus quota with `PO₄` ((mol P / mol C) / (mmol P/m³); 0.001 `PquotaSlope`)
- `phosphorus_quota_intercept`, `maximum_phosphorus_quota`: mol P / mol C (0.001 `PquotaIntercept`, `PquotaMinNP`)
- `iron_quota_threshold`: the growth iron quota falls below this many iron half saturations (`gQ_Fe_kFe_thres`)
- `silicon_quota_threshold`: the growth silicon quota falls below this many silicate half saturations (`gQ_Si_kSi_thres`)
- `silicon_quota`, `maximum_silicon_quota`, `minimum_silicon_quota`: mol Si / mol C (`gQsi_0`, `gQsi_max`, `gQsi_min`)
- `maximum_calcium_carbonate_quota`: mol CaCO₃ / mol C (`QCaCO3_max`)
- `nitrogen_fixation_ratio`: the nitrogen a nitrogen fixer fixes per nitrogen it needs (`r_Nfix_photo`)
- `autotroph_loss_threshold_depths`, `zooplankton_loss_threshold_depths`: above the first the loss thresholds are
  whole and below the second there are none (m; `thres_z1_auto`, `thres_z2_auto`, `thres_z1_zoo`, `thres_z2_zoo`)
- `grazed_calcium_carbonate_dissolution`, `grazed_silicon_dissolution`: the fractions of the grazed calcium
  carbonate and silicon which dissolve (`f_graze_CaCO3_remin`, `f_graze_si_remin`)

Example
=======

```jldoctest
julia> using OceanBioME

julia> ManyPhytoZoo()
ManyPhytoZoo (:spC, :spChl, :spP, :spFe, :spCaCO₃, :diatC, :diatChl, :diatP, :diatFe, :diatSi, :diazC, :diazChl, :diazP, :diazFe, :zooC)
├── Autotrophs: sp, diat, diaz
└── Zooplankton: zoo grazing (:sp,), (:diat,), (:diaz,)
```
"""
struct ManyPhytoZoo{FT, A, Z, ZC, CD}
                               autotrophs :: A
                              zooplankton :: Z
                         zero_consistency :: ZC
                           carbon_dioxide :: CD
                           nitrogen_ratio :: FT               # mol N / mol C
             zooplankton_phosphorus_ratio :: FT               # mol P / mol C
                   zooplankton_iron_ratio :: FT               # mol Fe / mol C
                  temperature_coefficient :: FT
                    reference_temperature :: FT               # °C
                    carbon_regularisation :: FT               # mmol C/m³
                      rate_regularisation :: FT               # 1/s
                          labile_fraction :: FT
      dissolved_organic_nitrogen_fraction :: FT
    dissolved_organic_phosphorus_fraction :: FT
             autotroph_mortality_exponent :: FT
           zooplankton_mortality_exponent :: FT
                   phosphorus_quota_slope :: FT               # (mol P / mol C) / (mmol P/m³)
               phosphorus_quota_intercept :: FT               # mol P / mol C
                 maximum_phosphorus_quota :: FT               # mol P / mol C
                     iron_quota_threshold :: FT
                  silicon_quota_threshold :: FT
                            silicon_quota :: FT               # mol Si / mol C
                    maximum_silicon_quota :: FT               # mol Si / mol C
                    minimum_silicon_quota :: FT               # mol Si / mol C
          maximum_calcium_carbonate_quota :: FT               # mol CaCO₃ / mol C
                  nitrogen_fixation_ratio :: FT
     grazed_calcium_carbonate_dissolution :: FT
               grazed_silicon_dissolution :: FT
          autotroph_loss_threshold_depths :: NTuple{2, FT}    # m
        zooplankton_loss_threshold_depths :: NTuple{2, FT}    # m
end

function ManyPhytoZoo(FT = Float64;
                      coccolithophores = false,
                      autotrophs = coccolithophores ?
                          (sp = small_phytoplankton(FT; coccolithophores), diat = diatoms(FT; coccolithophores),
                           diaz = diazotrophs(FT; coccolithophores), cocco = PlanktonModels.coccolithophores(FT)) :
                          (sp = small_phytoplankton(FT), diat = diatoms(FT), diaz = diazotrophs(FT)),
                      zooplankton = (; zoo = PlanktonModels.zooplankton(FT; coccolithophores)),
                      zero_consistency = true,
                      carbon_dioxide = nothing,
                      nitrogen_ratio = 16 / 117,                    # mol N / mol C (Q)
                      zooplankton_phosphorus_ratio = 1 / 117,       # mol P / mol C (Qp_zoo)
                      zooplankton_iron_ratio = 3e-6,                # mol Fe / mol C (Qfe_zoo)
                      temperature_coefficient = 1.7,                # (Q_10)
                      reference_temperature = 30,                   # °C (Tref)
                      carbon_regularisation = 1e-8,                 # mmol C/m³ (epsC)
                      rate_regularisation = 3.17e-8,                # 1/s (epsTinv)
                      labile_fraction = 0.94,                       # (parm_labile_ratio)
                      dissolved_organic_nitrogen_fraction = 0.7,    # (f_toDON)
                      dissolved_organic_phosphorus_fraction = 0.15, # (f_toDOP)
                      autotroph_mortality_exponent = 1.75,          # (auto_mort2_exp)
                      zooplankton_mortality_exponent = 1.5,         # (zoo_mort2_exp)
                      phosphorus_quota_slope = 7e-3,                # (mol P / mol C) / (mmol P/m³) (0.001 PquotaSlope)
                      phosphorus_quota_intercept = 5.571e-3,        # mol P / mol C (0.001 PquotaIntercept)
                      maximum_phosphorus_quota = 0.00854701,        # mol P / mol C (PquotaMinNP)
                      iron_quota_threshold = 10,                    # (gQ_Fe_kFe_thres)
                      silicon_quota_threshold = 6,                  # (gQ_Si_kSi_thres)
                      silicon_quota = 0.137,                        # mol Si / mol C (gQsi_0)
                      maximum_silicon_quota = 0.822,                # mol Si / mol C (gQsi_max)
                      minimum_silicon_quota = 0.0457,               # mol Si / mol C (gQsi_min)
                      maximum_calcium_carbonate_quota = coccolithophores ? 2 : 0.4, # mol CaCO₃ / mol C (QCaCO3_max)
                      nitrogen_fixation_ratio = 1.25,               # (r_Nfix_photo)
                      grazed_calcium_carbonate_dissolution = coccolithophores ? 0.7 : 0.33, # (f_graze_CaCO3_remin)
                      grazed_silicon_dissolution = 0.5,             # (f_graze_si_remin)
                      autotroph_loss_threshold_depths = (80, 120),  # m (thres_z1_auto, thres_z2_auto)
                      zooplankton_loss_threshold_depths = (110, 150)) # m (thres_z1_zoo, thres_z2_zoo)

    for z in zooplankton, relationship in z.grazing, prey in relationship.prey
        prey in keys(autotrophs) || prey in keys(zooplankton) ||
            throw(ArgumentError("The prey `$prey` is not an autotroph or zooplankton of the `ManyPhytoZoo`"))
    end

    any(depends_on_carbon_dioxide, autotrophs) && isnothing(carbon_dioxide) &&
        throw(ArgumentError("A `ManyPhytoZoo` with autotrophs which depend on the carbon dioxide needs the grid, `ManyPhytoZoo(grid; ...)`"))

    autotrophs = NamedTuple{keys(autotrophs)}(map(named, values(autotrophs), keys(autotrophs)))
    zooplankton = NamedTuple{keys(zooplankton)}(map(named, values(zooplankton), keys(zooplankton)))

    parameters = (nitrogen_ratio, zooplankton_phosphorus_ratio, zooplankton_iron_ratio, temperature_coefficient,
                  reference_temperature, carbon_regularisation, rate_regularisation, labile_fraction,
                  dissolved_organic_nitrogen_fraction, dissolved_organic_phosphorus_fraction, autotroph_mortality_exponent,
                  zooplankton_mortality_exponent, phosphorus_quota_slope, phosphorus_quota_intercept, maximum_phosphorus_quota,
                  iron_quota_threshold, silicon_quota_threshold, silicon_quota, maximum_silicon_quota, minimum_silicon_quota,
                  maximum_calcium_carbonate_quota, nitrogen_fixation_ratio, grazed_calcium_carbonate_dissolution,
                  grazed_silicon_dissolution)

    carbon_dioxide = any(depends_on_carbon_dioxide, autotrophs) ? carbon_dioxide : nothing

    return ManyPhytoZoo(autotrophs, zooplankton, zero_consistency ? ZeroConsistency() : nothing, carbon_dioxide,
                        map(parameter -> convert(FT, parameter), parameters)...,
                        convert.(FT, autotroph_loss_threshold_depths), convert.(FT, zooplankton_loss_threshold_depths))
end

ManyPhytoZoo(grid::AbstractGrid{FT}; carbon_chemistry = CarbonChemistry(FT), kwargs...) where FT =
    ManyPhytoZoo(FT; carbon_dioxide = (; carbon_chemistry, CO₂ = CenterField(grid)), kwargs...)

depends_on_carbon_dioxide(a::Autotroph) =
    a.calcification isa CarbonDioxideDependentCalcification || !isnothing(a.carbon_dioxide_half_saturation)

# the member with its tracers, and those of its prey, named after it
function named(a::Autotroph{LN}, name) where LN
    tracers = (C = Val(Symbol(name, :C)), Chl = Val(Symbol(name, :Chl)), P = Val(Symbol(name, :P)), Fe = Val(Symbol(name, :Fe)),
               Si = :silicate in LN ? Val(Symbol(name, :Si)) : nothing,
               CaCO₃ = isnothing(a.calcification) ? nothing : Val(Symbol(name, :CaCO₃)))

    return Autotroph{LN}(tracers, ntuple(n -> getfield(a, n + 1), fieldcount(Autotroph) - 1)...)
end

named(z::Heterotroph, name) =
    Heterotroph((; C = Val(Symbol(name, :C))),
                map(r -> Grazing(map(prey -> Val(Symbol(prey, :C)), r.prey), ntuple(n -> getfield(r, n + 1), fieldcount(Grazing) - 1)...), z.grazing),
                z.temperature_dependence, z.mortality_rate, z.quadratic_mortality_rate, z.loss_threshold)

tracer_name(::Val{name}) where name = name

members(p::ManyPhytoZoo) = (values(p.autotrophs)..., values(p.zooplankton)...)

required_biogeochemical_tracers(p::ManyPhytoZoo) =
    map(tracer_name, filter(!isnothing, mapreduce(member -> values(member.tracers), (a, b) -> (a..., b...), members(p))))

carbon_dioxide_fields(::Nothing) = NamedTuple()
carbon_dioxide_fields(carbon_dioxide) = (; carbon_dioxide.CO₂)

biogeochemical_auxiliary_fields(p::ManyPhytoZoo) = carbon_dioxide_fields(p.carbon_dioxide)
required_biogeochemical_auxiliary_fields(p::ManyPhytoZoo) = (:PAR, keys(carbon_dioxide_fields(p.carbon_dioxide))...)

update_biogeochemical_state!(model, p::ManyPhytoZoo, npd::NPD) = compute_carbon_dioxide!(p.carbon_dioxide, model)

compute_carbon_dioxide!(::Nothing, model) = nothing

compute_carbon_dioxide!(carbon_dioxide, model) =
    compute_carbonate_system!(aqueous_carbon_dioxide, carbon_dioxide.carbon_chemistry, carbon_dioxide.CO₂, model, (:DIC, :Alk))

@inline aqueous_carbon_dioxide(carbon_chemistry; kwargs...) = carbon_chemistry(; kwargs..., output = Val(:CO₂))

Adapt.@adapt_structure ManyPhytoZoo

@inline carbon_ratio(::ManyPhytoZoo, ::NPD{FT}) where FT = one(FT)
@inline nitrogen_ratio(p::ManyPhytoZoo, ::NPD) = p.nitrogen_ratio

# the phosphorus and iron quotas vary, so nothing is released at a ratio to the carbon
@inline phosphate_ratio(::ManyPhytoZoo, ::NPD{FT}) where FT = zero(FT)
@inline iron_ratio(::ManyPhytoZoo, ::NPD{FT}) where FT = zero(FT)

# MARBL sums the chlorophyll after `setup_local_tracers` and `autotroph_zero_consistency_enforce`
@inline total_chlorophyll(i, j, k, grid, p, fields) = sum(map(a -> biomass(i, j, k, a, p, fields).Chl, values(p.autotrophs)))

chlorophyll(p::ManyPhytoZoo, model) = KernelFunctionOperation{Center, Center, Center}(total_chlorophyll, model.grid, p, model.tracers)

@inline nutrient_half_saturations(a::Autotroph, ::Val{name}) where name = getproperty(a.nutrient_half_saturations, name)

# The tracers of the members are named when the component is constructed, so the tendency of `name` is generated
# from the names held in the types of the members.
@inline @generated function component_tendency(i, j, k, grid, p::ManyPhytoZoo{FT, A, Z}, ::Val{name}, bgc::NPD, clock, fields, auxiliary_fields) where {FT, A, Z, name}
    for (n, autotroph) in enumerate(fieldtypes(A)), (element, tracer) in zip(fieldnames(fieldtype(autotroph, :tracers)), fieldtypes(fieldtype(autotroph, :tracers)))
        tracer === Val{name} && return quote
            $(Expr(:meta, :inline))
            a = p.autotrophs[$n]
            return growth(i, j, k, grid, a, bgc, fields, auxiliary_fields).$element -
                   quotas(i, j, k, a, p, fields).$element * losses(i, j, k, grid, a, p, fields).total
        end
    end

    for (n, zooplankton) in enumerate(fieldtypes(Z))
        fieldtype(zooplankton, :tracers) === typeof((; C = Val(name))) && return quote
            $(Expr(:meta, :inline))
            z = p.zooplankton[$n]
            return first(ingestion(i, j, k, grid, z, p, fields)) - losses(i, j, k, grid, z, p, fields).total
        end
    end

    return :(zero($FT))
end

#####
##### MARBL's `setup_local_tracers` and `autotroph_zero_consistency_enforce`
#####

struct NonNegativeField{F}
    field :: F
end

@inline Base.getindex(tracer::NonNegativeField, i, j, k) = max(0, @inbounds tracer.field[i, j, k])

# the nutrient tracers the autotrophs read, no less than zero with zero consistency
@inline nutrient_fields(::Nothing, fields, silicate) = fields

@inline nutrient_fields(::ZeroConsistency, fields, ::Nothing) =
    (NO₃ = NonNegativeField(fields.NO₃), NH₄ = NonNegativeField(fields.NH₄), PO₄ = NonNegativeField(fields.PO₄),
     DOP = NonNegativeField(fields.DOP), Fe = NonNegativeField(fields.Fe))

@inline nutrient_fields(zero_consistency::ZeroConsistency, fields, silicate) =
    merge(nutrient_fields(zero_consistency, fields, nothing), (; Si = NonNegativeField(fields.Si)))

@inline concentration(i, j, k, fields, ::Val{name}, ::Nothing) where name = @inbounds getproperty(fields, name)[i, j, k]
@inline concentration(i, j, k, fields, ::Val{name}, ::ZeroConsistency) where name = max(0, @inbounds getproperty(fields, name)[i, j, k])
@inline concentration(i, j, k, fields, ::Nothing, zero_consistency) = 0

@inline is_zero(::Val, concentration) = concentration == 0
@inline is_zero(::Nothing, concentration) = false

@inline absent_as_zero(::Nothing, B, a) = B

@inline function absent_as_zero(::ZeroConsistency, B, a)
    absent = (B.C == 0) | (B.Chl == 0) | (B.P == 0) | (B.Fe == 0) | is_zero(a.tracers.Si, B.Si)

    return NamedTuple{keys(B)}(map(c -> ifelse(absent, zero(c), c), values(B)))
end

# (C, Chl, P, Fe, Si, CaCO₃), zero for the tracers the autotroph does not have
@inline function biomass(i, j, k, a::Autotroph, p, fields)
    B = map(name -> concentration(i, j, k, fields, name, p.zero_consistency), values(a.tracers))

    return absent_as_zero(p.zero_consistency, NamedTuple{keys(a.tracers)}(B), a)
end

#####
##### Growth
#####

# MARBL's `VPtot`
@inline function phosphate_limitation(i, j, k, grid, ::SingleTracerNutrient, a::Autotroph, ::NutrientsPlanktonDetritus, fields, auxiliary_fields)
    PO₄ = @inbounds fields.PO₄[i, j, k] / a.nutrient_half_saturations.PO₄
    DOP = @inbounds fields.DOP[i, j, k] / a.nutrient_half_saturations.DOP

    return (PO₄ + DOP) / (1 + PO₄ + DOP)
end

# MARBL's `compute_autotroph_elemental_ratios`
@inline function quotas(i, j, k, a::Autotroph, p, fields)
    B = biomass(i, j, k, a, p, fields)
    C = B.C + p.carbon_regularisation

    return (C = 1, Chl = B.Chl / C, P = B.P / C, Fe = B.Fe / C,
            Si = min(B.Si / C, p.maximum_silicon_quota),
            CaCO₃ = min(B.CaCO₃ / C, p.maximum_calcium_carbonate_quota))
end

@inline silicon_growth_quota(::Nothing, i, j, k, a, p, tracers) = 0

@inline function silicon_growth_quota(::Val, i, j, k, a, p, tracers)
    Fe = @inbounds tracers.Fe[i, j, k]
    Si = @inbounds tracers.Si[i, j, k]

    Feₜ = p.iron_quota_threshold * a.nutrient_half_saturations.Fe
    Siₜ = p.silicon_quota_threshold * a.nutrient_half_saturations.Si

    Q₀ = p.silicon_quota
    Q = ifelse(Fe == 0, p.maximum_silicon_quota,
               ifelse((Fe < Feₜ) & (Si > Siₜ), min(Q₀ * Feₜ / Fe, p.maximum_silicon_quota), Q₀))

    return ifelse(Si < Siₜ, max(Q * Si / Siₜ, p.minimum_silicon_quota), Q)
end

@inline calcification(::Nothing, photosynthesis, L, T, C, CO₂, VPO₄) = zero(photosynthesis)

@inline function calcification(c::GrowthLimitedCalcification, photosynthesis, L, T, C, CO₂, VPO₄)
    T₁, T₂ = c.full_temperature, c.minimum_temperature

    production = c.production_fraction * photosynthesis * L * L
    cold = ifelse(T < T₁, production * max(T - T₂, 0) / (T₁ - T₂), production)

    return ifelse(C > c.bloom_threshold, min(cold * C / c.bloom_threshold, c.maximum_production_fraction * photosynthesis), cold)
end

@inline function calcification(c::CarbonDioxideDependentCalcification, photosynthesis, L, T, C, CO₂, VPO₄)
    thermal = min(1, max(0, c.temperature_coefficient * T^3))
    carbonate = max(0, c.base_ratio - c.carbon_dioxide_coefficient * CO₂ + thermal)
    ratio = max(0, c.phosphate_limitation_coefficient * (1 - VPO₄) + carbonate)

    return ratio * photosynthesis
end

@inline carbon_dioxide(i, j, k, ::Nothing, auxiliary_fields) = 0
@inline carbon_dioxide(i, j, k, carbon_dioxide, auxiliary_fields) = @inbounds auxiliary_fields.CO₂[i, j, k]

@inline carbon_dioxide_limitation(::Nothing, CO₂) = 1
@inline carbon_dioxide_limitation(half_saturation, CO₂) = CO₂ / (CO₂ + half_saturation)

# MARBL's `compute_temperature_functional_form`: the `ManyPhytoZoo`'s Q₁₀ unless the member has its own form
@inline member_temperature_limitation(::Nothing, i, j, k, p, fields) =
    temperature_limitation(p.temperature_coefficient, i, j, k, fields, p.reference_temperature)

@inline function member_temperature_limitation(dependence::PowerLawTemperatureDependence, i, j, k, p, fields)
    T = @inbounds fields.T[i, j, k]

    return dependence.coefficient * max(0, min(T, dependence.maximum_temperature))^dependence.exponent
end

# MARBL's `compute_autotroph_uptake`, `compute_autotroph_photosynthesis`, `compute_autotroph_calcification`,
# `compute_autotroph_nfixation` and `compute_autotroph_nutrient_uptake`: the production of each of the autotroph's
# tracers, its uptake of each nutrient and the fixed nitrogen it excretes
@inline function growth(i, j, k, grid, a::Autotroph, bgc, fields, auxiliary_fields)
    p = bgc.plankton
    tracers = nutrient_fields(p.zero_consistency, fields, bgc.nutrients.silicate)
    kₙ = a.nutrient_half_saturations

    B = biomass(i, j, k, a, p, fields)
    θ = quotas(i, j, k, a, p, fields).Chl
    T = @inbounds fields.T[i, j, k]

    Lₙ = nitrogen_limitation(i, j, k, grid, bgc.nutrients.nitrogen, a, bgc, tracers, auxiliary_fields)
    VN = ifelse(a.nitrogen_fixer, one(Lₙ), Lₙ)
    VP = phosphate_limitation(i, j, k, grid, bgc.nutrients.phosphate, a, bgc, tracers, auxiliary_fields)

    CO₂ = carbon_dioxide(i, j, k, p.carbon_dioxide, auxiliary_fields)

    L = min(VN, VP,
            iron_limitation(i, j, k, grid, bgc.nutrients.iron, a, bgc, tracers, auxiliary_fields),
            silicate_limitation(i, j, k, grid, bgc.nutrients.silicate, a, bgc, tracers, auxiliary_fields),
            carbon_dioxide_limitation(a.carbon_dioxide_half_saturation, CO₂))

    Tf = member_temperature_limitation(a.temperature_dependence, i, j, k, p, fields)
    PCmax = ifelse(T < a.temperature_threshold, zero(L), a.maximum_growth_rate * L * Tf)

    α = a.initial_light_slope
    PAR = subcolumn_light(auxiliary_fields.PAR, i, j, k)

    @inline specific_photosynthesis(PAR) = ifelse(α * θ * PAR > 0, PCmax * (1 - exp(-α * θ * PAR / (PCmax + p.rate_regularisation))), zero(PCmax))

    @inline function specific_photoacclimation(PAR)
        PC = specific_photosynthesis(PAR)
        ρ = a.maximum_chlorophyll_nitrogen_ratio * PC / (α * θ * PAR)

        return ifelse(α * θ * PAR > 0, ρ * PC * p.nitrogen_ratio / θ, zero(PC))
    end

    photosynthesis = subcolumn_average(specific_photosynthesis, PAR) * B.C
    photoacclimation = subcolumn_average(PAR -> specific_photoacclimation(PAR) * B.Chl, PAR)

    @inbounds begin
        NO₃ = tracers.NO₃[i, j, k] / kₙ.NO₃
        NH₄ = tracers.NH₄[i, j, k] / kₙ.NH₄
        PO₄ = tracers.PO₄[i, j, k]
        DOP = tracers.DOP[i, j, k] / kₙ.DOP
        Fe  = tracers.Fe[i, j, k]
    end

    nitrogen = photosynthesis * p.nitrogen_ratio
    nitrate  = ifelse(VN > 0, NO₃ / (1 + NO₃ + NH₄) / VN * nitrogen, zero(nitrogen))
    ammonium = ifelse(VN > 0, NH₄ / (1 + NO₃ + NH₄) / VN * nitrogen, zero(nitrogen))

    # a nitrogen fixer takes `r` times the nitrogen it needs, fixing what it does not take up and excreting the excess
    r = ifelse(a.nitrogen_fixer, p.nitrogen_fixation_ratio, one(nitrogen))
    excreted_nitrogen = (r - 1) * nitrogen
    dinitrogen_carbon = ifelse(a.nitrogen_fixer, photosynthesis - (nitrate + ammonium) / (r * p.nitrogen_ratio), zero(nitrogen))

    phosphorus = photosynthesis * min(p.phosphorus_quota_slope * PO₄ + p.phosphorus_quota_intercept, p.maximum_phosphorus_quota)
    VPO₄ = PO₄ / kₙ.PO₄ / (1 + PO₄ / kₙ.PO₄ + DOP)
    phosphate = ifelse(VP > 0, VPO₄ / VP * phosphorus, zero(phosphorus))
    dissolved_organic_phosphorus = ifelse(VP > 0, DOP / (1 + PO₄ / kₙ.PO₄ + DOP) / VP * phosphorus, zero(phosphorus))

    Feₜ = p.iron_quota_threshold * kₙ.Fe
    iron_quota = ifelse(Fe < Feₜ, max(a.maximum_iron_quota * Fe / Feₜ, a.minimum_iron_quota), a.maximum_iron_quota)

    return (C = photosynthesis,
            Chl = photoacclimation,
            P = phosphate + dissolved_organic_phosphorus,
            Fe = photosynthesis * iron_quota,
            Si = photosynthesis * silicon_growth_quota(a.tracers.Si, i, j, k, a, p, tracers),
            CaCO₃ = calcification(a.calcification, photosynthesis, L, T, B.C, CO₂, VPO₄),
            NO₃ = nitrate, NH₄ = ammonium, PO₄ = phosphate, DOP = dissolved_organic_phosphorus, excreted_nitrogen,
            nitrate_photosynthesis = nitrate / r, dinitrogen_carbon)
end

#####
##### Losses
#####

@inline function loss_threshold_fraction(i, j, k, grid, depths)
    depth = -znode(i, j, k, grid, Center(), Center(), Center())

    return clamp((depths[2] - depth) / (depths[2] - depths[1]), 0, 1)
end

# MARBL's `Pprime` and `Zprime`: the carbon above the loss threshold
@inline function active_biomass(i, j, k, grid, a::Autotroph, p, fields)
    T = @inbounds fields.T[i, j, k]
    threshold = ifelse(T < a.temperature_threshold, a.cold_loss_threshold, a.loss_threshold)
    C = biomass(i, j, k, a, p, fields).C

    return max(C - loss_threshold_fraction(i, j, k, grid, p.autotroph_loss_threshold_depths) * threshold, 0)
end

@inline active_biomass(i, j, k, grid, z::Heterotroph, p, fields) =
    max(concentration(i, j, k, fields, z.tracers.C, p.zero_consistency) -
        loss_threshold_fraction(i, j, k, grid, p.zooplankton_loss_threshold_depths) * z.loss_threshold, 0)

@inline is_prey(member, relationship) = any(prey -> prey === member.tracers.C, relationship.prey)

# MARBL's `compute_grazing`: the carbon of the prey of `relationship` above their loss thresholds, and the carbon
# `predator` grazes from them
@inline function class_grazing(i, j, k, grid, relationship, predator, p, fields)
    P′ = sum(map(members(p)) do member
        B = active_biomass(i, j, k, grid, member, p, fields)
        ifelse(is_prey(member, relationship), B, zero(B))
    end)

    Z = concentration(i, j, k, fields, predator.tracers.C, p.zero_consistency)
    K = relationship.grazing_half_saturation
    Tf = member_temperature_limitation(predator.temperature_dependence, i, j, k, p, fields)

    limitation = ifelse(relationship.sigmoidal, P′^2 / (P′^2 + K^2), P′ / (P′ + K))

    return P′, relationship.maximum_grazing_rate * Tf * Z * limitation
end

@inline add(a::NamedTuple, b::NamedTuple) = NamedTuple{keys(a)}(map(+, values(a), values(b)))

# the sum of a tuple of `NamedTuple`s
@inline summed(terms::Tuple{Any}) = first(terms)
@inline summed(terms::Tuple) = add(first(terms), summed(Base.tail(terms)))

# the carbon of `prey` grazed by all the zooplankton, and how much of it goes to them, sinking particles and dissolved
# organic carbon
@inline function grazing_loss(i, j, k, grid, prey, p, fields)
    B′ = active_biomass(i, j, k, grid, prey, p, fields)
    none = (total = zero(B′), zooplankton = zero(B′), particulate = zero(B′), dissolved = zero(B′))

    by_predator = map(values(p.zooplankton)) do predator
        by_relationship = map(predator.grazing) do relationship
            P′, G = class_grazing(i, j, k, grid, relationship, predator, p, fields)
            grazed = ifelse(is_prey(prey, relationship) & (P′ > 0), B′ / P′ * G, zero(G))

            (total = grazed,
             zooplankton = relationship.zooplankton_fraction * grazed,
             particulate = relationship.particulate_fraction * grazed,
             dissolved = relationship.dissolved_fraction * grazed)
        end

        summed((none, by_relationship...))
    end

    return summed((none, by_predator...))
end

# the carbon of the mortality and of the grazing which goes to sinking particles
@inline particulate_losses(::Nothing, a, mortality, grazed, P′, Q) = (a.particulate_loss_fraction * mortality, grazed.particulate)

@inline function particulate_losses(c::GrowthLimitedCalcification, a, mortality, grazed, P′, Q)
    fraction = max(c.minimum_grazed_particulate_ratio * Q,
                   min(c.grazed_particulate_factor * (P′ + convert(typeof(P′), 0.6))^convert(typeof(P′), 1.6),
                       c.maximum_grazed_particulate_fraction))

    return Q * mortality, fraction * grazed.total
end

@inline particulate_losses(::CarbonDioxideDependentCalcification, a, mortality, grazed, P′, Q) = (Q * mortality, grazed.particulate)

# MARBL's `compute_autotroph_loss`, `compute_routing` and `compute_large_detritus_prod`: all the carbon the
# autotroph loses, and where it and its other elements go
@inline function losses(i, j, k, grid, a::Autotroph, p, fields)
    Q = quotas(i, j, k, a, p, fields)
    P′ = active_biomass(i, j, k, grid, a, p, fields)
    grazed = grazing_loss(i, j, k, grid, a, p, fields)
    Tf = member_temperature_limitation(a.temperature_dependence, i, j, k, p, fields)

    mortality = a.mortality_rate * P′ * Tf
    aggregation = max(a.minimum_aggregation_rate * P′,
                      min(a.maximum_aggregation_rate * P′, a.quadratic_mortality_rate * P′^p.autotroph_mortality_exponent))

    particulate_mortality, particulate_grazing = particulate_losses(a.calcification, a, mortality, grazed, P′, Q.CaCO₃)

    total = grazed.total + mortality + aggregation
    POC = particulate_grazing + particulate_mortality + aggregation
    DOC = (1 - p.labile_fraction) * (mortality - particulate_mortality) + grazed.dissolved
    DIC = p.labile_fraction * (mortality - particulate_mortality) +
          grazed.total - (grazed.zooplankton + particulate_grazing + grazed.dissolved)

    # the zooplankton take their phosphorus first, then the particles, and the dissolved pools share the rest
    remaining_phosphorus = total * Q.P - grazed.zooplankton * p.zooplankton_phosphorus_ratio - POC * Q.P
    dissolved_phosphorus = max(remaining_phosphorus, 0)

    silicon_dissolution = p.grazed_silicon_dissolution
    calcium_carbonate_dissolution = p.grazed_calcium_carbonate_dissolution

    return (; total, POC, DOC, DIC,
            POP = POC * Q.P + min(remaining_phosphorus, 0),
            DOP = p.dissolved_organic_phosphorus_fraction * dissolved_phosphorus,
            PO₄ = (1 - p.dissolved_organic_phosphorus_fraction) * dissolved_phosphorus,
            PFe = Q.Fe * POC,
            Fe = Q.Fe * (DIC + DOC) + grazed.zooplankton * (Q.Fe - p.zooplankton_iron_ratio),
            PSi = Q.Si * ((1 - silicon_dissolution) * grazed.total + aggregation + a.particulate_loss_fraction * mortality),
            Si = Q.Si * (silicon_dissolution * grazed.total + (1 - a.particulate_loss_fraction) * mortality),
            sinking_CaCO₃ = Q.CaCO₃ * ((1 - calcium_carbonate_dissolution) * grazed.total + mortality + aggregation),
            dissolved_CaCO₃ = Q.CaCO₃ * calcium_carbonate_dissolution * grazed.total)
end

# the carbon `predator` keeps of what it grazes, and the fraction of its losses which goes to sinking particles
@inline function ingestion(i, j, k, grid, predator::Heterotroph, p, fields)
    ε = p.carbon_regularisation * p.rate_regularisation

    eaten = summed(map(predator.grazing) do relationship
        G = last(class_grazing(i, j, k, grid, relationship, predator, p, fields))
        weight = G + length(relationship.prey) * ε

        (kept = relationship.zooplankton_fraction * G, detritus = relationship.detritus_fraction * weight, weight = weight)
    end)

    return eaten.kept, eaten.detritus / eaten.weight
end

# MARBL's `compute_Zprime` and `compute_routing`
@inline function losses(i, j, k, grid, z::Heterotroph, p, fields)
    Z′ = active_biomass(i, j, k, grid, z, p, fields)
    grazed = grazing_loss(i, j, k, grid, z, p, fields)
    detritus_fraction = last(ingestion(i, j, k, grid, z, p, fields))
    Tf = member_temperature_limitation(z.temperature_dependence, i, j, k, p, fields)

    mortality = (z.quadratic_mortality_rate * Z′^p.zooplankton_mortality_exponent + z.mortality_rate * Z′) * Tf

    POC = detritus_fraction * mortality + grazed.particulate
    DOC = (1 - p.labile_fraction) * (1 - detritus_fraction) * mortality + grazed.dissolved
    DIC = p.labile_fraction * (1 - detritus_fraction) * mortality +
          grazed.total - (grazed.zooplankton + grazed.particulate + grazed.dissolved)

    Qᴾ, Qᶠᵉ = p.zooplankton_phosphorus_ratio, p.zooplankton_iron_ratio

    return (; total = grazed.total + mortality, POC, DOC, DIC,
            POP = Qᴾ * POC, DOP = Qᴾ * DOC, PO₄ = Qᴾ * DIC, PFe = Qᶠᵉ * POC, Fe = Qᶠᵉ * (DIC + DOC),
            PSi = zero(POC), Si = zero(POC), sinking_CaCO₃ = zero(POC), dissolved_CaCO₃ = zero(POC))
end

#####
##### What the plankton give to and take from the rest of the model
#####

@inline total_losses(i, j, k, grid, p::ManyPhytoZoo, fields) =
    summed(map(member -> losses(i, j, k, grid, member, p, fields), members(p)))

@inline total_growth(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    summed(map(a -> growth(i, j, k, grid, a, bgc, fields, auxiliary_fields), values(p.autotrophs)))

@inline primary_production(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).C

@inline nutrient_uptake(i, j, k, grid, ::Val{:NO₃}, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).NO₃
@inline nutrient_uptake(i, j, k, grid, ::Val{:NH₄}, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).NH₄
@inline nutrient_uptake(i, j, k, grid, ::Val{:PO₄}, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).PO₄
@inline nutrient_uptake(i, j, k, grid, ::Val{:Fe},  p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).Fe
@inline nutrient_uptake(i, j, k, grid, ::Val{:Si},  p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).Si

@inline nitrate_photosynthesis(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).nitrate_photosynthesis

@inline dinitrogen_fixation_carbon(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).dinitrogen_carbon

# with MARBL's `DOP_loss_P_bal`, the phosphorus taken where the particulate phosphorus production would be negative
@inline nutrient_uptake(i, j, k, grid, ::Val{:DOP}, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).DOP + max(-total_losses(i, j, k, grid, p, fields).POP, 0)

@inline solid_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).POC
@inline dissolved_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).DOC
@inline inorganic_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).DIC

@inline dissolved_nitrogen_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    p.nitrogen_ratio * p.dissolved_organic_nitrogen_fraction * total_losses(i, j, k, grid, p, fields).DOC

@inline function inorganic_nitrogen_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields)
    lost = total_losses(i, j, k, grid, p, fields)

    return p.nitrogen_ratio * (lost.DIC + (1 - p.dissolved_organic_nitrogen_fraction) * lost.DOC) +
           total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).excreted_nitrogen
end

@inline solid_phosphate_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = max(total_losses(i, j, k, grid, p, fields).POP, 0)
@inline dissolved_phosphate_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).DOP
@inline inorganic_phosphate_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).PO₄

@inline particulate_iron_production(i, j, k, grid, p::ManyPhytoZoo, bgc::NPD, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).PFe

# all the iron lost, dissolved and particulate
@inline function inorganic_iron_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields)
    lost = total_losses(i, j, k, grid, p, fields)

    return lost.Fe + lost.PFe
end

@inline solid_silicon_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).PSi
@inline inorganic_silicon_waste(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) = total_losses(i, j, k, grid, p, fields).Si

@inline biological_calcium_carbonate_precipitation(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).CaCO₃

@inline particulate_calcium_carbonate_production(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    total_losses(i, j, k, grid, p, fields).sinking_CaCO₃

@inline biological_calcium_carbonate_dissolution(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    total_losses(i, j, k, grid, p, fields).dissolved_CaCO₃

#####
##### Show
#####

Base.summary(a::Autotroph{LN}) where LN = string("Autotroph limited by ", LN)
Base.summary(r::Grazing) = string("Grazing of ", r.prey)
Base.summary(z::Heterotroph) = string("Heterotroph grazing ", join(map(r -> map(prey_name, r.prey), z.grazing), ", "))
Base.summary(p::ManyPhytoZoo) = string("ManyPhytoZoo ", required_biogeochemical_tracers(p))

prey_name(name::Symbol) = name
prey_name(::Val{name}) where name = Symbol(chop(string(name)))

Base.show(io::IO, member::Union{Autotroph, Grazing, Heterotroph, GrowthLimitedCalcification}) = print(io, summary(member))

function Base.show(io::IO, p::ManyPhytoZoo)
    zooplankton = map((name, z) -> string(name, chopprefix(summary(z), "Heterotroph")), keys(p.zooplankton), values(p.zooplankton))

    print(io, summary(p), "\n",
          "├── Autotrophs: ", join(keys(p.autotrophs), ", "), "\n",
          "└── Zooplankton: ", join(zooplankton, ", "))
end
