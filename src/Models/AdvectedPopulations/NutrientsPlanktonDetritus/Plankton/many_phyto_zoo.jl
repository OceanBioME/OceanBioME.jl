using Oceananigans.Grids: znode, Center
using OceanBioME.Light: subcolumn_light, subcolumn_average

"""
    ImplicitCalcification([FT = Float64;] kwargs...)

The calcification of an [`Autotroph`](@ref) after MARBL's implicit calcifiers (`compute_autotroph_calcification`
in `marbl_interior_tendency_mod.F90`, cesm2.2): calcium carbonate is formed at `production_fraction` of the
photosynthesis times the square of the nutrient limitation, tapered to nothing between `full_temperature` and
`minimum_temperature`, and raised in proportion to the carbon biomass above `bloom_threshold` up to
`maximum_production_fraction` of the photosynthesis. The fraction of its grazed carbon which goes to sinking
particles is

    max(minimum_grazed_particulate_ratio × Q, min(grazed_particulate_factor × (P′ + 0.6)^1.6, maximum_grazed_particulate_fraction)),

where `Q` is its calcium carbonate quota and `P′` (mmol C/m³) its biomass above the loss threshold.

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
struct ImplicitCalcification{FT}
                    production_fraction :: FT
            maximum_production_fraction :: FT
                        bloom_threshold :: FT
                       full_temperature :: FT
                    minimum_temperature :: FT
       minimum_grazed_particulate_ratio :: FT
              grazed_particulate_factor :: FT
    maximum_grazed_particulate_fraction :: FT
end

ImplicitCalcification(FT = Float64;
                      production_fraction = 0.07,                 # mol CaCO₃ / mol C (parm_f_prod_sp_CaCO3)
                      maximum_production_fraction = 0.4,          # mol CaCO₃ / mol C (f_photosp_CaCO3)
                      bloom_threshold = 2.5,                      # mmol C/m³ (CaCO3_sp_thres)
                      full_temperature = 4,                       # °C (CaCO3_temp_thres1)
                      minimum_temperature = -2,                   # °C (CaCO3_temp_thres2)
                      minimum_grazed_particulate_ratio = 0.4,     # mol C / mol CaCO₃ (caco3_poc_min)
                      grazed_particulate_factor = 0.13,           # (mmol C/m³)^-1.6 (spc_poc_fac)
                      maximum_grazed_particulate_fraction = 0.36) = # (f_graze_sp_poc_lim)
    ImplicitCalcification{FT}(production_fraction, maximum_production_fraction, bloom_threshold, full_temperature,
                              minimum_temperature, minimum_grazed_particulate_ratio, grazed_particulate_factor,
                              maximum_grazed_particulate_fraction)

"""
    Autotroph([FT = Float64;] kwargs...)

A phytoplankton of a [`ManyPhytoZoo`](@ref), after MARBL's autotrophs (cesm2.2): carbon, chlorophyll, phosphorus
and iron tracers with variable quotas (nitrogen follows the carbon), a silicon tracer when its
`nutrient_half_saturations` have an `Si` (a silicifier), and a calcium carbonate tracer when it has a
`calcification`. `ManyPhytoZoo` names the tracers after the autotroph: `sp` has `spC`, `spChl`, `spP`, `spFe`,
`spSi` and `spCaCO₃`. The defaults are those of MARBL's small phytoplankton in CESM2.1, without their calcification.

Keyword Arguments
=================

- `nutrient_half_saturations`: a `NamedTuple` `(NO₃ = …, NH₄ = …, PO₄ = …, DOP = …, Fe = …)`, and `Si` for a
  silicifier (mmol/m³; MARBL's `kNO3`, `kNH4`, `kPO4`, `kDOP`, `kFe`, `kSiO3`)
- `calcification`: `nothing` or an [`ImplicitCalcification`](@ref)
- `nitrogen_fixer`: whether nitrogen does not limit growth, the nitrogen not taken up being fixed (`Nfixer`)
- `maximum_growth_rate`: at the reference temperature (1/s; `PCref`)
- `initial_light_slope`: of the photosynthesis-light curve (mmol C m² / (mg Chl W s); `alphaPI`)
- `maximum_chlorophyll_nitrogen_ratio`: mg Chl / mmol N (`thetaN_max`)
- `temperature_threshold`: the temperature below which it does not grow and has its `cold_loss_threshold` (°C; `temp_thres`)
- `mortality_rate`: at the reference temperature (1/s; `mort`)
- `quadratic_mortality_rate`: of the aggregation (1/s per (mmol C/m³)^0.75; `mort2`)
- `maximum_aggregation_rate`, `minimum_aggregation_rate`: the bounds of the aggregation (1/s; `agg_rate_max`, `agg_rate_min`)
- `particulate_loss_fraction`: the fraction of the mortality which goes to sinking particles (`loss_poc`); a
  calcifier's is its calcium carbonate quota
- `loss_threshold`, `cold_loss_threshold`: the biomass which is not lost (mmol C/m³; `loss_thres`, `loss_thres2`)
- `maximum_iron_quota`, `minimum_iron_quota`: of the growth (mol Fe / mol C; `gQfe_0`, `gQfe_min`)

Example
=======

```jldoctest
julia> using OceanBioME

julia> Autotroph(nutrient_half_saturations = (NO₃ = 0.5, NH₄ = 0.05, PO₄ = 0.05, DOP = 0.5, Fe = 7e-5, Si = 0.7))
Autotroph limited by (:nitrate, :ammonia, :phosphate, :iron, :silicate)
```
"""
struct Autotroph{LN, FT, TR, K, CA} <: AbstractPlankton{LN}
                               tracers :: TR
             nutrient_half_saturations :: K  # mmol/m³
                         calcification :: CA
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

    Autotroph{LN}(tracers::TR, nutrient_half_saturations::K, calcification::CA, nitrogen_fixer,
                  parameters::Vararg{FT}) where {LN, FT, TR, K, CA} =
        new{LN, FT, TR, K, CA}(tracers, nutrient_half_saturations, calcification, nitrogen_fixer, parameters...)
end

function Autotroph(FT = Float64;
                   nutrient_half_saturations = (NO₃ = 0.25, NH₄ = 0.01, PO₄ = 0.01, DOP = 0.3, Fe = 3e-5), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe)
                   calcification = nothing,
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

    return Autotroph{limiting_nutrients}(nothing, map(k -> convert(FT, k), nutrient_half_saturations), calcification, nitrogen_fixer,
                                         map(parameter -> convert(FT, parameter), parameters)...)
end

"""
    Grazing([FT = Float64;] prey, kwargs...)

The grazing of a [`Heterotroph`](@ref) on one class of prey, after MARBL's grazing relationships (cesm2.2). The
prey are grazed as one pool, `maximum_grazing_rate × Z × P′ / (P′ + grazing_half_saturation)` at the reference
temperature (or with `P′²` and the half saturation squared when `sigmoidal`), where `Z` is the grazer's carbon and
`P′` the prey's total biomass above their loss thresholds, and each loses in proportion to its share of `P′`.

Keyword Arguments
=================

- `prey`: the name of an autotroph or zooplankton of the [`ManyPhytoZoo`](@ref), or a tuple of them
- `maximum_grazing_rate`: at the reference temperature (1/s; MARBL's `z_umax_0`)
- `grazing_half_saturation`: mmol C/m³ (`z_grz`)
- `zooplankton_fraction`: the fraction of the grazed carbon which the grazer keeps (`graze_zoo`)
- `particulate_fraction`: the fraction which goes to sinking particles (`graze_poc`); not used for prey with an
  [`ImplicitCalcification`](@ref)
- `dissolved_fraction`: the fraction which goes to dissolved organic carbon (`graze_doc`); the rest is respired
- `detritus_fraction`: the fraction of the grazer's losses which goes to sinking particles when this is all it
  grazes (`f_zoo_detr`)
- `sigmoidal`: whether the grazing is sigmoidal in the prey (`grazing_function`)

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

A zooplankton of a [`ManyPhytoZoo`](@ref), after MARBL's zooplankton (cesm2.2): one carbon tracer, named after it
(`zoo` has `zooC`), with nitrogen, phosphorus and iron at fixed ratios to the carbon. The defaults are MARBL's.

Keyword Arguments
=================

- `grazing`: a tuple of the [`Grazing`](@ref) of each class of its prey
- `mortality_rate`: at the reference temperature (1/s; MARBL's `z_mort_0`)
- `quadratic_mortality_rate`: at the reference temperature (1/s / (mmol C/m³)^0.5; `z_mort2_0`)
- `loss_threshold`: the biomass which is not lost (mmol C/m³; `loss_thres`)

Example
=======

```jldoctest
julia> using OceanBioME

julia> Heterotroph(grazing = (Grazing(prey = :sp), Grazing(prey = :diat, particulate_fraction = 0.39)))
Heterotroph grazing (:sp,), (:diat,)
```
"""
struct Heterotroph{TR, G, FT}
                     tracers :: TR
                     grazing :: G
              mortality_rate :: FT # 1/s
    quadratic_mortality_rate :: FT # 1/s / (mmol C/m³)^0.5
              loss_threshold :: FT # mmol C/m³
end

Heterotroph(FT = Float64;
            grazing,
            mortality_rate = 0.1 / day,           # 1/s (z_mort_0)
            quadratic_mortality_rate = 0.4 / day, # 1/s / (mmol C/m³)^0.5 (z_mort2_0)
            loss_threshold = 0.075) =             # mmol C/m³ (loss_thres)
    Heterotroph(nothing, grazing, convert(FT, mortality_rate), convert(FT, quadratic_mortality_rate), convert(FT, loss_threshold))

"""
    small_phytoplankton([FT = Float64;] kwargs...)

MARBL's small phytoplankton in CESM2.1: an [`Autotroph`](@ref) with an [`ImplicitCalcification`](@ref).
"""
small_phytoplankton(FT = Float64; calcification = ImplicitCalcification(FT), kwargs...) = Autotroph(FT; calcification, kwargs...)

"""
    diatoms([FT = Float64;] kwargs...)

MARBL's diatoms in CESM2.1: an [`Autotroph`](@ref) which takes up silicon.
"""
diatoms(FT = Float64;
        nutrient_half_saturations = (NO₃ = 0.5, NH₄ = 0.05, PO₄ = 0.05, DOP = 0.5, Fe = 7e-5, Si = 0.7), # mmol/m³ (kNO3, kNH4, kPO4, kDOP, kFe, kSiO3)
        initial_light_slope = 0.28 / day,       # mmol C m² / (mg Chl W s) (alphaPI)
        maximum_chlorophyll_nitrogen_ratio = 4, # mg Chl / mmol N (thetaN_max)
        minimum_aggregation_rate = 0.02 / day,  # 1/s (agg_rate_min)
        loss_threshold = 0.02,                  # mmol C/m³ (loss_thres)
        kwargs...) =
    Autotroph(FT; nutrient_half_saturations, initial_light_slope, maximum_chlorophyll_nitrogen_ratio,
                  minimum_aggregation_rate, loss_threshold, kwargs...)

"""
    diazotrophs([FT = Float64;] kwargs...)

MARBL's diazotrophs in CESM2.1: an [`Autotroph`](@ref) which fixes nitrogen.
"""
diazotrophs(FT = Float64;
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
    zooplankton([FT = Float64;] kwargs...)

MARBL's zooplankton in CESM2.1: a [`Heterotroph`](@ref) grazing the autotrophs `sp`, `diat` and `diaz`.
"""
zooplankton(FT = Float64;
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

struct ZeroConsistency end

"""
    ManyPhytoZoo([FT = Float64;] autotrophs, zooplankton, zero_consistency = true, kwargs...)

A plankton component for the `plankton` slot of a [`NutrientsPlanktonDetritus`](@ref) model with any number of
phytoplankton and zooplankton, after MARBL (cesm2.2, `marbl_interior_tendency_mod.F90`). Its units are carbon:
each [`Autotroph`](@ref) has carbon, chlorophyll, phosphorus and iron tracers (and silicon or calcium carbonate for
silicifiers and calcifiers) and each [`Heterotroph`](@ref) a carbon tracer, named after the keys of `autotrophs` and
`zooplankton`. It also needs the temperature tracer `T` (°C), nitrate and ammonium ([`NitrateAmmonia`](@ref)),
`PO₄` and `Fe`, `Si` for silicifiers, and detritus with dissolved organic phosphorus `DOP`
([`MultiElementRefractoryDissolvedParticulate`](@ref)).

The autotrophs photosynthesise at `PCmax × (1 - exp(-α θ PAR / PCmax))`, where `PCmax` is their maximum growth
rate limited by the scarcest nutrient and by temperature, `α` their initial light slope and `θ` their chlorophyll
to carbon ratio, averaged over the sub-columns of the light when it has them, and take up nutrients at quotas which
depend on the nutrients. They are lost to mortality, aggregation and the [`Grazing`](@ref) of the zooplankton, which
goes to the zooplankton, sinking particles, dissolved organic matter and the nutrients.

The defaults are MARBL's in CESM2.1: small phytoplankton `sp`, diatoms `diat`, diazotrophs `diaz` and one
zooplankton `zoo`.

Keyword Arguments
=================

- `autotrophs`: a `NamedTuple` of [`Autotroph`](@ref)s
- `zooplankton`: a `NamedTuple` of [`Heterotroph`](@ref)s
- `zero_consistency`: whether negative tracers are read as zero and an autotroph is absent from a cell where any
  of its carbon, chlorophyll, phosphorus, iron or silicon is zero, as in MARBL
- `nitrogen_ratio`: of all the plankton (mol N / mol C; MARBL's `Q`)
- `zooplankton_phosphorus_ratio`, `zooplankton_iron_ratio`: mol P / mol C and mol Fe / mol C (`Qp_zoo`, `Qfe_zoo`)
- `temperature_coefficient`: the factor by which the rates rise over 10 °C (`Q_10`)
- `reference_temperature`: °C (`Tref`)
- `minimum_carbon`: added to the carbon in the quotas (mmol C/m³; `epsC`)
- `minimum_rate`: added to the growth rate in the light limitation (1/s; `epsTinv`)
- `labile_fraction`: the fraction of the non-particulate losses which is respired (`parm_labile_ratio`)
- `dissolved_organic_nitrogen_fraction`: the fraction of the nitrogen of the dissolved organic carbon production
  which goes to dissolved organic nitrogen (`f_toDON`)
- `dissolved_organic_phosphorus_fraction`: the fraction of the autotrophs' phosphorus which neither sinks nor is
  kept by the zooplankton that goes to dissolved organic phosphorus (`f_toDOP`)
- `autotroph_mortality_exponent`, `zooplankton_mortality_exponent`: of the quadratic mortalities (`auto_mort2_exp`, `zoo_mort2_exp`)
- `phosphorus_quota_slope`: of the growth phosphorus quota with phosphate ((mol P / mol C) / (mmol P/m³); 0.001 `PquotaSlope`)
- `phosphorus_quota_intercept`, `maximum_phosphorus_quota`: mol P / mol C (0.001 `PquotaIntercept`, `PquotaMinNP`)
- `iron_quota_threshold`: the growth iron quota falls below this many iron half saturations (`gQ_Fe_kFe_thres`)
- `silicon_quota_threshold`: the growth silicon quota falls below this many silicate half saturations (`gQ_Si_kSi_thres`)
- `silicon_quota`, `maximum_silicon_quota`, `minimum_silicon_quota`: mol Si / mol C (`gQsi_0`, `gQsi_max`, `gQsi_min`)
- `maximum_calcium_carbonate_quota`: mol CaCO₃ / mol C (`QCaCO3_max`)
- `nitrogen_fixation_ratio`: the nitrogen a nitrogen fixer takes up and fixes per nitrogen it needs (`r_Nfix_photo`)
- `autotroph_loss_threshold_depths`, `zooplankton_loss_threshold_depths`: the depths above which the loss
  thresholds are whole and below which there are none (m; `thres_z1_auto`, `thres_z2_auto`, `thres_z1_zoo`, `thres_z2_zoo`)
- `grazed_calcium_carbonate_dissolution`, `grazed_silicon_dissolution`: the fractions of the grazed calcium
  carbonate and silicon which dissolve (`f_graze_CaCO3_remin`, `f_graze_si_remin`)

Example
=======

```jldoctest
julia> using OceanBioME

julia> ManyPhytoZoo()
ManyPhytoZoo (:spC, :spChl, :spP, :spFe, :spCaCO₃, :diatC, :diatChl, :diatP, :diatFe, :diatSi, :diazC, :diazChl, :diazP, :diazFe, :zooC, :T)
├── Autotrophs: sp, diat, diaz
└── Zooplankton: zoo grazing (:sp,), (:diat,), (:diaz,)
```
"""
struct ManyPhytoZoo{FT, A, Z, ZC}
                               autotrophs :: A
                              zooplankton :: Z
                         zero_consistency :: ZC
                           nitrogen_ratio :: FT               # mol N / mol C
             zooplankton_phosphorus_ratio :: FT               # mol P / mol C
                   zooplankton_iron_ratio :: FT               # mol Fe / mol C
                  temperature_coefficient :: FT
                    reference_temperature :: FT               # °C
                           minimum_carbon :: FT               # mmol C/m³
                             minimum_rate :: FT               # 1/s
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
                      autotrophs = (sp = small_phytoplankton(FT), diat = diatoms(FT), diaz = diazotrophs(FT)),
                      zooplankton = (; zoo = PlanktonModels.zooplankton(FT)),
                      zero_consistency = true,
                      nitrogen_ratio = 16 / 117,                    # mol N / mol C (Q)
                      zooplankton_phosphorus_ratio = 1 / 117,       # mol P / mol C (Qp_zoo)
                      zooplankton_iron_ratio = 3e-6,                # mol Fe / mol C (Qfe_zoo)
                      temperature_coefficient = 1.7,                # (Q_10)
                      reference_temperature = 30,                   # °C (Tref)
                      minimum_carbon = 1e-8,                        # mmol C/m³ (epsC)
                      minimum_rate = 3.17e-8,                       # 1/s (epsTinv)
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
                      maximum_calcium_carbonate_quota = 0.4,        # mol CaCO₃ / mol C (QCaCO3_max)
                      nitrogen_fixation_ratio = 1.25,               # (r_Nfix_photo)
                      grazed_calcium_carbonate_dissolution = 0.33,  # (f_graze_CaCO3_remin)
                      grazed_silicon_dissolution = 0.5,             # (f_graze_si_remin)
                      autotroph_loss_threshold_depths = (80, 120),  # m (thres_z1_auto, thres_z2_auto)
                      zooplankton_loss_threshold_depths = (110, 150)) # m (thres_z1_zoo, thres_z2_zoo)

    autotrophs = NamedTuple{keys(autotrophs)}(map(named, values(autotrophs), keys(autotrophs)))
    zooplankton = NamedTuple{keys(zooplankton)}(map(named, values(zooplankton), keys(zooplankton)))

    parameters = (nitrogen_ratio, zooplankton_phosphorus_ratio, zooplankton_iron_ratio, temperature_coefficient,
                  reference_temperature, minimum_carbon, minimum_rate, labile_fraction, dissolved_organic_nitrogen_fraction,
                  dissolved_organic_phosphorus_fraction, autotroph_mortality_exponent, zooplankton_mortality_exponent,
                  phosphorus_quota_slope, phosphorus_quota_intercept, maximum_phosphorus_quota, iron_quota_threshold,
                  silicon_quota_threshold, silicon_quota, maximum_silicon_quota, minimum_silicon_quota,
                  maximum_calcium_carbonate_quota, nitrogen_fixation_ratio, grazed_calcium_carbonate_dissolution,
                  grazed_silicon_dissolution)

    return ManyPhytoZoo(autotrophs, zooplankton, zero_consistency ? ZeroConsistency() : nothing,
                        map(parameter -> convert(FT, parameter), parameters)...,
                        convert.(FT, autotroph_loss_threshold_depths), convert.(FT, zooplankton_loss_threshold_depths))
end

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
                z.mortality_rate, z.quadratic_mortality_rate, z.loss_threshold)

tracer_names(member) = Tuple(name for name in map(tracer_name, values(member.tracers)) if !isnothing(name))

tracer_name(::Val{name}) where name = name
tracer_name(::Nothing) = nothing

members(p::ManyPhytoZoo) = (values(p.autotrophs)..., values(p.zooplankton)...)

required_biogeochemical_tracers(p::ManyPhytoZoo) = (mapreduce(tracer_names, (a, b) -> (a..., b...), members(p); init = ())..., :T)
required_biogeochemical_auxiliary_fields(::ManyPhytoZoo) = (:PAR, )

@inline carbon_ratio(::ManyPhytoZoo, ::NPD{FT}) where FT = one(FT)
@inline nitrogen_ratio(p::ManyPhytoZoo, ::NPD) = p.nitrogen_ratio

# the phosphorus and iron quotas vary, so nothing is released at a ratio to the carbon
@inline phosphate_ratio(::ManyPhytoZoo, ::NPD{FT}) where FT = zero(FT)
@inline iron_ratio(::ManyPhytoZoo, ::NPD{FT}) where FT = zero(FT)

chlorophyll(p::ManyPhytoZoo, model) = sum(map(a -> model.tracers[tracer_name(a.tracers.Chl)], values(p.autotrophs)))

@inline nutrient_half_saturations(a::Autotroph, ::Val{name}) where name = getproperty(a.nutrient_half_saturations, name)

# The tracers of the autotrophs and zooplankton are named when the component is constructed, so the tendency of
# `name` is generated from the tracers held in the types of the members.
@inline @generated function component_tendency(i, j, k, grid, p::ManyPhytoZoo{FT, A, Z}, ::Val{name}, bgc::NPD, clock, fields, auxiliary_fields) where {FT, A, Z, name}
    for (n, autotroph) in enumerate(fieldtypes(A)), (element, tracer) in zip(fieldnames(fieldtype(autotroph, :tracers)), fieldtypes(fieldtype(autotroph, :tracers)))
        tracer === Val{name} && return :($(Expr(:meta, :inline)); autotroph_tendency(i, j, k, grid, p.autotrophs[$n], Val($(QuoteNode(element))), bgc, fields, auxiliary_fields))
    end

    for (n, zooplankton) in enumerate(fieldtypes(Z))
        fieldtype(zooplankton, :tracers) === typeof((; C = Val(name))) && return :($(Expr(:meta, :inline)); zooplankton_tendency(i, j, k, grid, p.zooplankton[$n], p, fields))
    end

    return :(zero($FT))
end

#####
##### MARBL's `setup_local_tracers` and `autotroph_zero_consistency_enforce`
#####

struct NonNegativeFields{F}
    fields :: F
end

struct NonNegativeField{F}
    field :: F
end

@inline Base.getproperty(nonnegative::NonNegativeFields, name::Symbol) = NonNegativeField(getproperty(getfield(nonnegative, :fields), name))
Base.@propagate_inbounds Base.getindex(nonnegative::NonNegativeField, i, j, k) = max(0, nonnegative.field[i, j, k])

@inline local_tracers(::Nothing, fields) = fields
@inline local_tracers(::ZeroConsistency, fields) = NonNegativeFields(fields)

@inline concentration(i, j, k, tracers, ::Val{name}) where name = @inbounds getproperty(tracers, name)[i, j, k]
@inline concentration(i, j, k, tracers, ::Nothing) = 0

@inline is_zero(::Val, concentration) = concentration == 0
@inline is_zero(::Nothing, concentration) = false

# (C, Chl, P, Fe, Si, CaCO₃), with zeros for the tracers the autotroph does not have
@inline biomass(i, j, k, a::Autotroph, tracers) = map(name -> concentration(i, j, k, tracers, name), a.tracers)

@inline function biomass(i, j, k, a::Autotroph, tracers::NonNegativeFields)
    B = map(name -> concentration(i, j, k, tracers, name), a.tracers)
    absent = (B.C == 0) | (B.Chl == 0) | (B.P == 0) | (B.Fe == 0) | is_zero(a.tracers.Si, B.Si)

    return map(c -> ifelse(absent, zero(c), c), B)
end

@inline biomass(i, j, k, a::Autotroph, p::ManyPhytoZoo, fields) = biomass(i, j, k, a, local_tracers(p.zero_consistency, fields))

#####
##### Growth
#####

# MARBL's `VPtot`
@inline function phosphate_limitation(i, j, k, grid, ::SingleTracerNutrient, a::Autotroph, ::NutrientsPlanktonDetritus, fields, auxiliary_fields)
    PO₄ = @inbounds fields.PO₄[i, j, k] / a.nutrient_half_saturations.PO₄
    DOP = @inbounds fields.DOP[i, j, k] / a.nutrient_half_saturations.DOP

    return (PO₄ + DOP) / (1 + PO₄ + DOP)
end

@inline plankton_temperature_limitation(i, j, k, p, fields) =
    temperature_limitation(p.temperature_coefficient, i, j, k, fields, p.reference_temperature)

# MARBL's `compute_autotroph_elemental_ratios`: the quotas of the biomass
@inline function quotas(i, j, k, a::Autotroph, p, fields)
    B = biomass(i, j, k, a, p, fields)
    C = B.C + p.minimum_carbon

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

    Q₀   = p.silicon_quota
    Qmax = p.maximum_silicon_quota

    Q = ifelse(Fe == 0, Qmax, ifelse((Fe < Feₜ) & (Si > Siₜ), min(Q₀ * Feₜ / Fe, Qmax), Q₀))

    return ifelse(Si < Siₜ, max(Q * Si / Siₜ, p.minimum_silicon_quota), Q)
end

@inline calcification(::Nothing, photosynthesis, L, T, C) = zero(photosynthesis)

@inline function calcification(c::ImplicitCalcification, photosynthesis, L, T, C)
    T₁, T₂ = c.full_temperature, c.minimum_temperature

    production = c.production_fraction * photosynthesis * L * L
    cold = ifelse(T < T₁, production * max(T - T₂, 0) / (T₁ - T₂), production)

    return ifelse(C > c.bloom_threshold, min(cold * C / c.bloom_threshold, c.maximum_production_fraction * photosynthesis), cold)
end

# MARBL's `compute_autotroph_uptake`, `compute_autotroph_photosynthesis`, `compute_autotroph_calcification`,
# `compute_autotroph_nfixation` and `compute_autotroph_nutrient_uptake`: the production of each of the autotroph's
# tracers, its uptake of each nutrient and the nitrogen a nitrogen fixer excretes
@inline function growth(i, j, k, grid, a::Autotroph, bgc, fields, auxiliary_fields)
    p = bgc.plankton
    tracers = local_tracers(p.zero_consistency, fields)
    kₙ = a.nutrient_half_saturations

    B = biomass(i, j, k, a, tracers)
    θ = quotas(i, j, k, a, p, fields).Chl
    T = @inbounds fields.T[i, j, k]

    Lₙ = nitrogen_limitation(i, j, k, grid, bgc.nutrients.nitrogen, a, bgc, tracers, auxiliary_fields)
    VN = ifelse(a.nitrogen_fixer, one(Lₙ), Lₙ)
    VP = phosphate_limitation(i, j, k, grid, bgc.nutrients.phosphate, a, bgc, tracers, auxiliary_fields)

    L = min(VN, VP,
            iron_limitation(i, j, k, grid, bgc.nutrients.iron, a, bgc, tracers, auxiliary_fields),
            silicate_limitation(i, j, k, grid, bgc.nutrients.silicate, a, bgc, tracers, auxiliary_fields))

    PCmax = ifelse(T < a.temperature_threshold, zero(L), a.maximum_growth_rate * L * plankton_temperature_limitation(i, j, k, p, fields))

    α = a.initial_light_slope
    PAR = subcolumn_light(auxiliary_fields.PAR, i, j, k)

    @inline specific_photosynthesis(PAR) = ifelse(α * θ * PAR > 0, PCmax * (1 - exp(-α * θ * PAR / (PCmax + p.minimum_rate))), zero(PCmax))

    # Geider et al. (1998) chlorophyll synthesis, as in MARBL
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
    excreted_nitrogen = ifelse(a.nitrogen_fixer, (p.nitrogen_fixation_ratio - 1) * nitrogen, zero(nitrogen))

    phosphorus = photosynthesis * min(p.phosphorus_quota_slope * PO₄ + p.phosphorus_quota_intercept, p.maximum_phosphorus_quota)
    phosphate  = ifelse(VP > 0, PO₄ / kₙ.PO₄ / (1 + PO₄ / kₙ.PO₄ + DOP) / VP * phosphorus, zero(phosphorus))
    dissolved_organic_phosphorus = ifelse(VP > 0, DOP / (1 + PO₄ / kₙ.PO₄ + DOP) / VP * phosphorus, zero(phosphorus))

    Feₜ = p.iron_quota_threshold * kₙ.Fe
    iron_quota = ifelse(Fe < Feₜ, max(a.maximum_iron_quota * Fe / Feₜ, a.minimum_iron_quota), a.maximum_iron_quota)

    return (C = photosynthesis,
            Chl = photoacclimation,
            P = phosphate + dissolved_organic_phosphorus,
            Fe = photosynthesis * iron_quota,
            Si = photosynthesis * silicon_growth_quota(a.tracers.Si, i, j, k, a, p, tracers),
            CaCO₃ = calcification(a.calcification, photosynthesis, L, T, B.C),
            NO₃ = nitrate, NH₄ = ammonium, PO₄ = phosphate, DOP = dissolved_organic_phosphorus, excreted_nitrogen)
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

    return max(biomass(i, j, k, a, p, fields).C - loss_threshold_fraction(i, j, k, grid, p.autotroph_loss_threshold_depths) * threshold, 0)
end

@inline active_biomass(i, j, k, grid, z::Heterotroph, p, fields) =
    max(concentration(i, j, k, local_tracers(p.zero_consistency, fields), z.tracers.C) -
        loss_threshold_fraction(i, j, k, grid, p.zooplankton_loss_threshold_depths) * z.loss_threshold, 0)

@inline is_prey(member, relationship::Grazing) = mapreduce(prey -> prey === member.tracers.C, |, relationship.prey)

# MARBL's `compute_grazing`: the carbon of `prey` which `predator` grazes through `relationship`
@inline function grazing(i, j, k, grid, prey, relationship::Grazing, predator, p, fields)
    P′ = sum(map(members(p)) do member
        B = active_biomass(i, j, k, grid, member, p, fields)
        ifelse(is_prey(member, relationship), B, zero(B))
    end)

    Z = concentration(i, j, k, local_tracers(p.zero_consistency, fields), predator.tracers.C)
    K = relationship.grazing_half_saturation

    limitation = ifelse(relationship.sigmoidal, P′^2 / (P′^2 + K^2), P′ / (P′ + K))
    class_grazing = relationship.maximum_grazing_rate * plankton_temperature_limitation(i, j, k, p, fields) * Z * limitation

    return ifelse(is_prey(prey, relationship) & (P′ > 0), active_biomass(i, j, k, grid, prey, p, fields) / P′ * class_grazing, zero(class_grazing))
end

@inline grazed_particulate_fraction(i, j, k, grid, prey, relationship, p, fields) = relationship.particulate_fraction

@inline function grazed_particulate_fraction(i, j, k, grid, prey::Autotroph{<:Any, <:Any, <:Any, <:Any, <:ImplicitCalcification}, relationship, p, fields)
    c = prey.calcification
    P′ = active_biomass(i, j, k, grid, prey, p, fields)
    Q = quotas(i, j, k, prey, p, fields).CaCO₃

    return max(c.minimum_grazed_particulate_ratio * Q,
               min(c.grazed_particulate_factor * (P′ + convert(typeof(P′), 0.6))^convert(typeof(P′), 1.6), c.maximum_grazed_particulate_fraction))
end

@inline add(a::NamedTuple, b::NamedTuple) = map(+, a, b)

# the carbon of `prey` grazed by all the zooplankton, and how much of it goes to them, sinking particles and dissolved organic carbon
@inline function grazing_loss(i, j, k, grid, prey, p, fields)
    none = (total = 0, zooplankton = 0, particulate = 0, dissolved = 0)

    return mapreduce(add, values(p.zooplankton); init = none) do predator
        mapreduce(add, predator.grazing; init = none) do relationship
            G = grazing(i, j, k, grid, prey, relationship, predator, p, fields)

            (total = G,
             zooplankton = relationship.zooplankton_fraction * G,
             particulate = grazed_particulate_fraction(i, j, k, grid, prey, relationship, p, fields) * G,
             dissolved = relationship.dissolved_fraction * G)
        end
    end
end

@inline particulate_loss_fraction(::Nothing, a, QCaCO₃) = a.particulate_loss_fraction
@inline particulate_loss_fraction(calcification, a, QCaCO₃) = QCaCO₃

# MARBL's `compute_autotroph_loss`, `compute_routing` and `compute_large_detritus_prod`: all the carbon the
# autotroph loses, and where it and the other elements go
@inline function losses(i, j, k, grid, a::Autotroph, p, fields)
    Q = quotas(i, j, k, a, p, fields)
    P′ = active_biomass(i, j, k, grid, a, p, fields)
    grazed = grazing_loss(i, j, k, grid, a, p, fields)

    mortality = a.mortality_rate * P′ * plankton_temperature_limitation(i, j, k, p, fields)
    aggregation = max(a.minimum_aggregation_rate * P′,
                      min(a.maximum_aggregation_rate * P′, a.quadratic_mortality_rate * P′^p.autotroph_mortality_exponent))
    particulate_mortality = particulate_loss_fraction(a.calcification, a, Q.CaCO₃) * mortality

    total = grazed.total + mortality + aggregation
    POC = grazed.particulate + particulate_mortality + aggregation
    DOC = (1 - p.labile_fraction) * (mortality - particulate_mortality) + grazed.dissolved
    DIC = p.labile_fraction * (mortality - particulate_mortality) +
          grazed.total - (grazed.zooplankton + grazed.particulate + grazed.dissolved)

    # the zooplankton take their phosphorus first, then the particles, and the dissolved pools share the rest
    remaining_phosphorus = total * Q.P - grazed.zooplankton * p.zooplankton_phosphorus_ratio - POC * Q.P
    dissolved_phosphorus = max(remaining_phosphorus, 0)

    fˢⁱ = p.grazed_silicon_dissolution
    fᶜᵃ = p.grazed_calcium_carbonate_dissolution

    return (; total, POC, DOC, DIC,
            POP = POC * Q.P + min(remaining_phosphorus, 0),
            DOP = p.dissolved_organic_phosphorus_fraction * dissolved_phosphorus,
            PO₄ = (1 - p.dissolved_organic_phosphorus_fraction) * dissolved_phosphorus,
            PFe = Q.Fe * POC,
            Fe = Q.Fe * (DIC + DOC) + grazed.zooplankton * (Q.Fe - p.zooplankton_iron_ratio),
            PSi = Q.Si * ((1 - fˢⁱ) * grazed.total + aggregation + a.particulate_loss_fraction * mortality),
            Si = Q.Si * (fˢⁱ * grazed.total + (1 - a.particulate_loss_fraction) * mortality),
            sinking_CaCO₃ = Q.CaCO₃ * ((1 - fᶜᵃ) * grazed.total + mortality + aggregation),
            dissolved_CaCO₃ = Q.CaCO₃ * fᶜᵃ * grazed.total)
end

# the carbon `predator` keeps of what it grazes, and the fraction of its mortality which goes to sinking particles
@inline function ingestion(i, j, k, grid, predator::Heterotroph, p, fields)
    ε = p.minimum_carbon * p.minimum_rate

    eaten = mapreduce(add, predator.grazing; init = (kept = 0, detritus = 0, weight = 0)) do relationship
        mapreduce(add, members(p)) do prey
            G = grazing(i, j, k, grid, prey, relationship, predator, p, fields)
            weight = ifelse(is_prey(prey, relationship), G + ε, zero(G))

            (kept = relationship.zooplankton_fraction * G, detritus = relationship.detritus_fraction * weight, weight = weight)
        end
    end

    return eaten.kept, eaten.detritus / eaten.weight
end

# MARBL's `compute_Zprime` and `compute_routing`
@inline function losses(i, j, k, grid, z::Heterotroph, p, fields)
    Z′ = active_biomass(i, j, k, grid, z, p, fields)
    grazed = grazing_loss(i, j, k, grid, z, p, fields)
    _, detritus_fraction = ingestion(i, j, k, grid, z, p, fields)

    mortality = (z.quadratic_mortality_rate * Z′^p.zooplankton_mortality_exponent + z.mortality_rate * Z′) *
                plankton_temperature_limitation(i, j, k, p, fields)

    POC = detritus_fraction * mortality + grazed.particulate
    DOC = (1 - p.labile_fraction) * (1 - detritus_fraction) * mortality + grazed.dissolved
    DIC = p.labile_fraction * (1 - detritus_fraction) * mortality +
          grazed.total - (grazed.zooplankton + grazed.particulate + grazed.dissolved)

    Qᴾ, Qᶠᵉ = p.zooplankton_phosphorus_ratio, p.zooplankton_iron_ratio

    return (; total = grazed.total + mortality, POC, DOC, DIC,
            POP = Qᴾ * POC, DOP = Qᴾ * DOC, PO₄ = Qᴾ * DIC, PFe = Qᶠᵉ * POC, Fe = Qᶠᵉ * (DIC + DOC),
            PSi = zero(POC), Si = zero(POC), sinking_CaCO₃ = zero(POC), dissolved_CaCO₃ = zero(POC))
end

@inline autotroph_tendency(i, j, k, grid, a, ::Val{element}, bgc, fields, auxiliary_fields) where element =
    getproperty(growth(i, j, k, grid, a, bgc, fields, auxiliary_fields), element) -
    getproperty(quotas(i, j, k, a, bgc.plankton, fields), element) * losses(i, j, k, grid, a, bgc.plankton, fields).total

@inline zooplankton_tendency(i, j, k, grid, z, p, fields) =
    first(ingestion(i, j, k, grid, z, p, fields)) - losses(i, j, k, grid, z, p, fields).total

#####
##### What the plankton give to and take from the rest of the model
#####

@inline total_losses(i, j, k, grid, p::ManyPhytoZoo, fields) =
    mapreduce(member -> losses(i, j, k, grid, member, p, fields), add, members(p))

@inline total_growth(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    mapreduce(a -> growth(i, j, k, grid, a, bgc, fields, auxiliary_fields), add, values(p.autotrophs))

@inline primary_production(i, j, k, grid, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).C

for name in (:NO₃, :NH₄, :PO₄, :Fe, :Si)
    @eval @inline nutrient_uptake(i, j, k, grid, ::Val{$(QuoteNode(name))}, p::ManyPhytoZoo, bgc, fields, auxiliary_fields) =
        total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).$name
end

# with what MARBL takes from the dissolved organic phosphorus where the particulate phosphorus production would be negative (`DOP_loss_P_bal`)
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

# all the iron the plankton lose, of which the iron takes `particulate_iron_production` for its particles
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
##### Admin
#####

Base.summary(a::Autotroph{LN}) where LN = string("Autotroph limited by ", LN)
Base.summary(r::Grazing) = string("Grazing of ", r.prey)
Base.summary(z::Heterotroph) = string("Heterotroph grazing ", join(map(r -> map(prey_name, r.prey), z.grazing), ", "))
Base.summary(p::ManyPhytoZoo) = string("ManyPhytoZoo ", required_biogeochemical_tracers(p))

prey_name(name::Symbol) = name
prey_name(::Val{name}) where name = Symbol(chop(string(name)))

Base.show(io::IO, member::Union{Autotroph, Grazing, Heterotroph, ImplicitCalcification}) = print(io, summary(member))

function Base.show(io::IO, p::ManyPhytoZoo)
    zooplankton = map((name, z) -> string(name, chopprefix(summary(z), "Heterotroph")), keys(p.zooplankton), values(p.zooplankton))

    print(io, summary(p), "\n",
          "├── Autotrophs: ", join(keys(p.autotrophs), ", "), "\n",
          "└── Zooplankton: ", join(zooplankton, ", "))
end
