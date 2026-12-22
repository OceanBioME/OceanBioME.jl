using OceanBioME: OceanBioME, MixedLayerProperties, mixed_layer_mean, update_column_properties!


#####
##### Separate nitrogen and ammonia
#####
# this can model how you might make e.g. a complicated iron cycle
"""
    NitrateAmmonia{FT}(; nitrification_rate = 5.8e-7,
                         nitrification_light_limit = nothing,
                         oxygen_limited_nitrification = false,
                         anammox_nitrate_ratio = nothing,
                         nitrogen_fixation = nothing)
    NitrateAmmonia(; kwargs...)

A nitrogen component for the `nitrogen` slot of [`Nutrients`](@ref) that resolves nitrate (`NO₃`) and
ammonia (`NH₄`) as separate tracers, with ammonia converted to nitrate by nitrification. Plankton may
then take up nitrate and ammonia independently and preferentially.

With a number for the `nitrification_light_limit` there is no nitrification where the `PAR` at the bottom face of the
cell is at or above the limit, all of it where the `PAR` at the top face is at or below the limit, and between the two
the fraction `log(PAR_bottom / limit) / log(PAR_bottom / PAR_top)` of it, as in MARBL's `compute_nitrif`. The model's
light attenuation must then record `PAR` at the cell faces (an `interface_field`), and when the light is split
between sub-columns (a [`SubcolumnPAR`](@ref OceanBioME.Light.SubcolumnPAR)) the fraction is averaged over them.
With a [`HyperbolicLightInhibition`](@ref) the light reduces the nitrification as that describes.

With `oxygen_limited_nitrification = true` the nitrification is multiplied by `1 - a`, where `a` is the oxygen
component's anoxic fraction, and with an `anammox_nitrate_ratio` the ammonium is also oxidised with nitrate at the
`nitrification_rate` times `a`, which the light does not reduce, taking `anammox_nitrate_ratio` nitrate per ammonium,
the nitrogen of both being lost, but no more than the nitrate above the oxygen component's `residual_nitrate` over its
`nitrate_depletion_timescale`, as in PISCES's `p4z_rem` (`p4zrem.F90:157-166`, NEMO 4.2), which has both. Without an
oxygen component `a` is zero.

With a `nitrogen_fixation` (an [`ImplicitNitrogenFixation`](@ref)) the nitrogen fixed from N₂ is released as
ammonium, less any which the detritus takes into organic matter with the carbon, phosphate and iron that goes with it
(its `fixed_organic_matter`, none by default; PISCES takes two thirds, `p4zsed.F90:248-257`).

Keyword Arguments
=================

- `nitrification_rate`: the rate at which ammonia is nitrified to nitrate (1/s; MARBL's `parm_kappa_nitrif` is 0.06/day)
- `nitrification_light_limit`: the `PAR` above which there is no nitrification (W/m²; MARBL's `parm_nitrif_par_lim`
  is 1), a [`HyperbolicLightInhibition`](@ref), or `nothing` (the default) for nitrification in any light
- `oxygen_limited_nitrification`: whether the nitrification is reduced by the anoxic fraction
- `anammox_nitrate_ratio`: the nitrate taken per ammonium oxidised where there is no oxygen (mol N / mol N; PISCES's
  `rdenita` is 3/5), or `nothing` (the default) for no anammox
- `nitrogen_fixation`: an [`ImplicitNitrogenFixation`](@ref), or `nothing` (the default)
"""
struct NitrateAmmonia{FT, L, O, A, F}
              nitrification_rate :: FT # 1/s
       nitrification_light_limit :: L  # W/m²
    oxygen_limited_nitrification :: O
           anammox_nitrate_ratio :: A  # mol N / mol N
               nitrogen_fixation :: F
end

function NitrateAmmonia{FT}(; nitrification_rate = 5.8e-7,         # 1/s
                              nitrification_light_limit = nothing, # W/m²
                              oxygen_limited_nitrification = false,
                              anammox_nitrate_ratio = nothing,     # mol N / mol N
                              nitrogen_fixation = nothing) where FT

    light_limit = nitrification_light_limit isa Number ? convert(FT, nitrification_light_limit) : nitrification_light_limit

    return NitrateAmmonia(convert(FT, nitrification_rate), light_limit, Val(oxygen_limited_nitrification),
                          convert(Union{Nothing, FT}, anammox_nitrate_ratio), nitrogen_fixation)
end

NitrateAmmonia(; kwargs...) = NitrateAmmonia{Float64}(; kwargs...)

Base.summary(::NitrateAmmonia) = string("NitrateAmmonia (:NO₃, :NH₄)")
function Base.show(io::IO, na::NitrateAmmonia)
    msg = summary(na) * "\n"

    msg *= "└── nitrification rate: $(na.nitrification_rate)/s"
    print(io, msg)

    return nothing
end

"""
    HyperbolicLightInhibition(FT = Float64; half_inhibition_light = 1, light = :PAR, sea_ice_concentration = nothing)

A `nitrification_light_limit` for [`NitrateAmmonia`](@ref) which multiplies the nitrification by
`(1 + c × PAR / half_inhibition_light) / (1 + PAR / half_inhibition_light)`, where `PAR` is the `light` and `c` the
`sea_ice_concentration`, as PISCES's `p4z_rem` (`p4zrem.F90`, NEMO 4.2) does with the PAR averaged over the mixed
layer, `emoy`.

Keyword Arguments
=================

- `half_inhibition_light`: the light which halves the nitrification without sea ice (W/m²; PISCES's is 1)
- `light`: the name of the auxiliary field of the light (W/m²), or a [`MixedLayerProperties`](@ref) for its mean of
  `PAR`
- `sea_ice_concentration`: the fraction of the cell area covered by sea ice, a number or a two dimensional `Field`, or
  `nothing` (the default) for none
"""
struct HyperbolicLightInhibition{FT, L, I}
    half_inhibition_light :: FT # W/m²
                    light :: L
    sea_ice_concentration :: I
end

HyperbolicLightInhibition(FT = Float64; half_inhibition_light = 1, light = :PAR, sea_ice_concentration = nothing) = # W/m²
    HyperbolicLightInhibition(convert(FT, half_inhibition_light), light isa Symbol ? Val(light) : light, sea_ice_concentration)

Adapt.adapt_structure(to, inhibition::HyperbolicLightInhibition) =
    HyperbolicLightInhibition(inhibition.half_inhibition_light, adapt(to, inhibition.light), adapt(to, inhibition.sea_ice_concentration))

OceanBioME.update_column_properties!(model, nitrogen::NitrateAmmonia) = update_column_properties!(model, nitrogen.nitrification_light_limit)
OceanBioME.update_column_properties!(model, inhibition::HyperbolicLightInhibition) = update_column_properties!(model, inhibition.light)

@inline inhibiting_light(i, j, k, ::Val{name}, auxiliary_fields) where name = @inbounds getproperty(auxiliary_fields, name)[i, j, k]
@inline inhibiting_light(i, j, k, mixed_layer::MixedLayerProperties, auxiliary_fields) = mixed_layer_mean(i, j, k, mixed_layer, Val(:PAR))

"""
    ImplicitNitrogenFixation(FT = Float64;
                             fixation_rate = 0.2 / day,
                             temperature_coefficients = (-0.637, 0.057, -0.001096),
                             ammonium_half_saturation = 16 / 117,
                             nitrate_half_saturation = 16 / 117,
                             iron_half_saturation = 1.5e-4,
                             phosphate_half_saturation = 1 / 117,
                             light_saturation = 30,
                             light = :PAR,
                             sea_ice_concentration = nothing)

The nitrogen fixation of implicit diazotrophs for the `nitrogen_fixation` of [`NitrateAmmonia`](@ref), PISCES's
`nitrpot × nitrfix` (`p4z_sed`, `p4zsed.F90`, NEMO 4.2), in mmol N m⁻³ s⁻¹:

    fixation_rate × max(0, a₀ + a₁ T + a₂ T²) × (1 - Lₙ) × min(L_Fe, L_PO₄) × (1 - exp(-PAR / light_saturation)) × (1 - c)

where `(a₀, a₁, a₂)` are the `temperature_coefficients`, `T` the temperature (°C),
`Lₙ = NH₄ / (Kₙₕ₄ + NH₄) + NO₃ / (Kₙₒ₃ + NO₃) × (1 - NH₄ / (Kₙₕ₄ + NH₄))` with the ammonium and nitrate half
saturations, `L_Fe = Fe / (K_Fe + Fe)` and `L_PO₄ = PO₄ / (K_PO₄ + PO₄)` with the iron and phosphate half
saturations, `PAR` the auxiliary field named `light`, and `c` the `sea_ice_concentration`. It reads
the tracers `T`, `Fe` and `PO₄`.

The defaults are PISCES's (`namelist_pisces_ref`, NEMO 4.2), whose nitrate and ammonium are in carbon units (mol C / L
at 16 / 117 mol N / mol C) and phosphate in carbon units (at 1 / 117 mol P / mol C).

Keyword Arguments
=================

- `fixation_rate`: the nitrogen fixed per unit of the temperature dependence (mmol N / m³ / s; PISCES's `nitrfix`
  per day)
- `temperature_coefficients`: the coefficients of the temperature dependence (1, 1/°C and 1/°C²; PISCES's are written in
  its code)
- `ammonium_half_saturation`: (mmol N / m³; PISCES's `concnnh4`)
- `nitrate_half_saturation`: (mmol N / m³; PISCES's `concnno3`)
- `iron_half_saturation`: (mmol Fe / m³; PISCES's `concfediaz`)
- `phosphate_half_saturation`: (mmol P / m³; PISCES's is written in its code)
- `light_saturation`: (W/m²; PISCES's `diazolight`)
- `light`: the name of the auxiliary field of the light (W/m²; PISCES uses the daily mean PAR, `etot_ndcy`)
- `sea_ice_concentration`: the fraction of the cell area covered by sea ice, a number or a two dimensional `Field`, or
  `nothing` (the default) for none
"""
struct ImplicitNitrogenFixation{FT, L, I}
                fixation_rate :: FT            # mmol N / m³ / s
     temperature_coefficients :: NTuple{3, FT} # 1, 1/°C, 1/°C²
     ammonium_half_saturation :: FT            # mmol N / m³
      nitrate_half_saturation :: FT            # mmol N / m³
         iron_half_saturation :: FT            # mmol Fe / m³
    phosphate_half_saturation :: FT            # mmol P / m³
             light_saturation :: FT            # W/m²
                   light_name :: Val{L}
        sea_ice_concentration :: I
end

ImplicitNitrogenFixation(FT = Float64;
                         fixation_rate = 0.2 / day,                              # mmol N / m³ / s
                         temperature_coefficients = (-0.637, 0.057, -0.001096),  # 1, 1/°C, 1/°C²
                         ammonium_half_saturation = 16 / 117,                          # mmol N / m³
                         nitrate_half_saturation = 16 / 117,                           # mmol N / m³
                         iron_half_saturation = 1.5e-4,                                # mmol Fe / m³
                         phosphate_half_saturation = 1 / 117,                          # mmol P / m³
                         light_saturation = 30,                                        # W/m²
                         light = :PAR,
                         sea_ice_concentration = nothing) =
    ImplicitNitrogenFixation(convert(FT, fixation_rate), convert.(FT, temperature_coefficients),
                             convert(FT, ammonium_half_saturation), convert(FT, nitrate_half_saturation),
                             convert(FT, iron_half_saturation), convert(FT, phosphate_half_saturation),
                             convert(FT, light_saturation), Val(light), sea_ice_concentration)

Adapt.adapt_structure(to, fixation::ImplicitNitrogenFixation) =
    ImplicitNitrogenFixation(fixation.fixation_rate, fixation.temperature_coefficients,
                             fixation.ammonium_half_saturation, fixation.nitrate_half_saturation,
                             fixation.iron_half_saturation, fixation.phosphate_half_saturation,
                             fixation.light_saturation, fixation.light_name, adapt(to, fixation.sea_ice_concentration))

Adapt.adapt_structure(to, nitrogen::NitrateAmmonia) =
    NitrateAmmonia(nitrogen.nitrification_rate, adapt(to, nitrogen.nitrification_light_limit),
                   nitrogen.oxygen_limited_nitrification, nitrogen.anammox_nitrate_ratio, adapt(to, nitrogen.nitrogen_fixation))

required_biogeochemical_tracers(::NitrateAmmonia) = (:NO₃, :NH₄)

const NitrateAmmoniaNPD{FT} = NutrientsPlanktonDetritus{FT, <:Nutrients{<:NitrateAmmonia}}

@inline (bgc::NitrateAmmoniaNPD)(i, j, k, grid, val_name::Val{:NH₄}, clock, fields, auxiliary_fields) = (
    inorganic_nitrogen_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
  + inorganic_nitrogen_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)
  - (nutrient_uptake(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields) +
     fixed_organic_matter(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields, Val(:N)))
  - nitrification(i, j, k, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields)
  - first(anammox(i, j, k, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields))
  + nitrogen_fixation(i, j, k, grid, bgc.nutrients.nitrogen.nitrogen_fixation, fields, auxiliary_fields)
)

@inline (bgc::NitrateAmmoniaNPD)(i, j, k, grid, val_name::Val{:NO₃}, clock, fields, auxiliary_fields) = (
    nitrification(i, j, k, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields)
  - nutrient_uptake(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
  - denitrification(i, j, k, grid, bgc.oxygen, bgc, fields, auxiliary_fields)
  - last(anammox(i, j, k, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields))
)

@inline nitrification(i, j, k, grid, nutrients::NitrateAmmonia, bgc, fields, auxiliary_fields) =
    @inbounds fields.NH₄[i, j, k] * nutrients.nitrification_rate *
              nitrification_light_fraction(i, j, k, grid, nutrients.nitrification_light_limit, auxiliary_fields) *
              oxic_fraction(i, j, k, grid, nutrients.oxygen_limited_nitrification, bgc, fields, auxiliary_fields)

@inline nitrification_light_fraction(i, j, k, grid, ::Nothing, auxiliary_fields) = 1

@inline nitrification_light_fraction(i, j, k, grid, inhibition::HyperbolicLightInhibition{<:Any, <:Any, Nothing}, auxiliary_fields) =
    1 / (1 + inhibiting_light(i, j, k, inhibition.light, auxiliary_fields) / inhibition.half_inhibition_light)

@inline function nitrification_light_fraction(i, j, k, grid, inhibition::HyperbolicLightInhibition, auxiliary_fields)
    I = inhibiting_light(i, j, k, inhibition.light, auxiliary_fields) / inhibition.half_inhibition_light
    c = getbc(inhibition.sea_ice_concentration, i, j, grid)

    return (1 + c * I) / (1 + I)
end

# MARBL's `compute_nitrif` (marbl_interior_tendency_mod.F90, cesm2.2), whose `-KPARdz` is `log(PAR_bottom / PAR_top)`
@inline function nitrification_light_fraction(i, j, k, grid, limit, auxiliary_fields)
    top_light    = subcolumn_light(auxiliary_fields.PAR_interface, i, j, k + 1)
    bottom_light = subcolumn_light(auxiliary_fields.PAR_interface, i, j, k)

    fraction(top, bottom) = ifelse(bottom < limit,
                                   ifelse(top > limit, log(bottom / limit) / log(bottom / top), one(bottom)),
                                   zero(bottom))

    return subcolumn_average(fraction, top_light, bottom_light)
end

@inline oxic_fraction(i, j, k, grid, ::Val{false}, bgc, fields, auxiliary_fields) = 1
@inline oxic_fraction(i, j, k, grid, ::Val{true}, bgc, fields, auxiliary_fields) =
    1 - anoxic_fraction(i, j, k, grid, bgc.oxygen, bgc, fields, auxiliary_fields)

# the ammonium and the nitrate taken by anammox (mmol N m⁻³ s⁻¹), PISCES's `zdenitnh4` and `rdenita × zdenitnh4`
@inline anammox(i, j, k, grid, ::NitrateAmmonia{<:Any, <:Any, <:Any, Nothing}, bgc, fields, auxiliary_fields) = (0, 0)

@inline function anammox(i, j, k, grid, nutrients::NitrateAmmonia, bgc, fields, auxiliary_fields)
    NH₄ = @inbounds fields.NH₄[i, j, k]
    NO₃ = @inbounds fields.NO₃[i, j, k]

    r = nutrients.anammox_nitrate_ratio
    a = anoxic_fraction(i, j, k, grid, bgc.oxygen, bgc, fields, auxiliary_fields)

    nitrate = available_nitrate(NO₃, bgc.oxygen.residual_nitrate)
    ammonium = max(0, min(nutrients.nitrification_rate * NH₄ * a, nitrate / (r * bgc.oxygen.nitrate_depletion_timescale)))

    return ammonium, r * ammonium
end

# the nitrogen fixed from N₂ (mmol N m⁻³ s⁻¹), without fixation a negative zero, whose sum with any number is exact
@inline nitrogen_fixation(i, j, k, grid, ::Nothing, fields, auxiliary_fields) = -zero(grid)

@inline function nitrogen_fixation(i, j, k, grid, fixation::ImplicitNitrogenFixation{<:Any, L}, fields, auxiliary_fields) where L
    T   = @inbounds fields.T[i, j, k]
    NH₄ = @inbounds fields.NH₄[i, j, k]
    NO₃ = @inbounds fields.NO₃[i, j, k]
    Fe  = @inbounds fields.Fe[i, j, k]
    PO₄ = @inbounds fields.PO₄[i, j, k]
    PAR = @inbounds getproperty(auxiliary_fields, L)[i, j, k]

    a₀, a₁, a₂ = fixation.temperature_coefficients
    μ = max(0, a₂ * T^2 + a₁ * T + a₀)

    Lₙₕ₄ = NH₄ / (fixation.ammonium_half_saturation + NH₄)
    Lₙₒ₃ = NO₃ / (fixation.nitrate_half_saturation + NO₃) * (1 - Lₙₕ₄)
    Lᶠᵉ  = Fe / (fixation.iron_half_saturation + Fe)
    Lᵖ   = PO₄ / (fixation.phosphate_half_saturation + PO₄)
    Lᴵ   = 1 - exp(-PAR / fixation.light_saturation)

    return fixation.fixation_rate * μ * (1 - Lₙₒ₃ - Lₙₕ₄) * min(Lᶠᵉ, Lᵖ) * Lᴵ *
           (1 - getbc(fixation.sea_ice_concentration, i, j, grid))
end
