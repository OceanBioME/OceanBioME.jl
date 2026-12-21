module OxygenModels

export Oxygen

using Adapt: Adapt, adapt
using Oceananigans.Fields: ConstantField, OneField
using Oceananigans.Units: days

using ..NutrientsPlanktonDetritusModels:
    NutrientsPlanktonDetritusModels,
    NutrientsPlanktonDetritus,
    inorganic_nitrogen_waste,
    dinitrogen_fixation_carbon,
    anoxic_fraction,
    available_nitrate,
    fixed_organic_matter,
    nitrate_photosynthesis

using ..NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients,
    NitrateAmmonia,
    nutrient_uptake,
    nitrification,
    nitrogen_fixation

using ..NutrientsPlanktonDetritusModels.InorganicCarbonModels:
    primary_production,
    inorganic_carbon_waste

import Base: summary, show

import Oceananigans.Biogeochemistry: 
    required_biogeochemical_tracers,
    required_biogeochemical_auxiliary_fields

import ..NutrientsPlanktonDetritusModels: 
    carbon_ratio,
    nitrogen_ratio

"""
    Oxygen([FT = Float64;]
           production_oxygen_carbon_ratio = 131/122,
           nitrogen_fixation_oxygen_carbon_ratio = production_oxygen_carbon_ratio,
           nitrification_oxygen_carbon_ratio = 31/122,
           nitrification_oxygen_nitrogen_ratio = nothing,
           low_oxygen_limit = nothing,
           low_oxygen_width = low_oxygen_limit,
           low_oxygen_half_saturation = nothing,
           limit_nitrification_oxygen = false,
           limit_plankton_oxygen = true,
           oxygen_consumption_scale_factor = OneField(),
           denitrification_carbon_nitrogen_ratio = nothing,
           denitrification_nitrate_threshold = nothing,
           nitrate_depletion_timescale = 10days,
           residual_nitrate = nothing)

An optional oxygen component for the `oxygen` slot of any [`NutrientsPlanktonDetritus`](@ref) model
(including the [`LOBSTER`](@ref), [`NPZD`](@ref), and [`ImplicitBiology`](@ref)
presets). It adds one tracer, oxygen (`O₂`), which is produced by photosynthesis and consumed by
remineralisation of organic waste and by nitrification.

With nitrate and ammonium nutrients ([`NitrateAmmonia`](@ref)) the production is
`production_oxygen_carbon_ratio` times the primary production plus the O₂ of nitrification for the nitrate taken
up (counted at the plankton's nitrogen to carbon ratio) plus `nitrogen_fixation_oxygen_carbon_ratio -
production_oxygen_carbon_ratio` times the carbon fixed with nitrogen from N₂, and the consumption is
`production_oxygen_carbon_ratio` times the carbon remineralised by the plankton and the
detritus plus the O₂ of nitrification. The nitrogen which [`NitrateAmmonia`](@ref)'s `nitrogen_fixation` fixes from
N₂ produces the O₂ its nitrification takes, and the carbon which the detritus takes into organic matter with it is
counted as primary production, as in PISCES's `p4z_sed` (`p4zsed.F90:254`, NEMO 4.2). With any other
nutrients the nitrogen taken up is counted as nitrate and the nitrogen remineralised is nitrified at once.

Oxygen concentration is only one-way coupled to the rest of the biogeochemistry and *does not* affect
any other groups (e.g. low oxygen does *not* reduce zooplankton growth), except through denitrification. To
capture such an effect a different `plankton` component would be needed.

Keyword Arguments
=================

- `production_oxygen_carbon_ratio`: moles of O₂ produced per mole of carbon fixed (mol O₂ / mol C; MARBL's
  `1 / parm_Remin_D_C_O2` is 138/117)
- `nitrogen_fixation_oxygen_carbon_ratio`: moles of O₂ produced per mole of carbon fixed with nitrogen from N₂, with
  [`NitrateAmmonia`](@ref) (mol O₂ / mol C; MARBL's `1 / parm_Red_D_C_O2_diaz` is 150/117)
- `nitrification_oxygen_carbon_ratio`: moles of O₂ consumed by nitrification per mole of carbon at the plankton's
  carbon to nitrogen ratio (mol O₂ / mol C)
- `nitrification_oxygen_nitrogen_ratio`: moles of O₂ consumed per mole of nitrogen nitrified (mol O₂ / mol N),
  which replaces `nitrification_oxygen_carbon_ratio` when given (MARBL's is 2)
- `low_oxygen_limit`: a positive O₂ concentration (mmol O₂ / m³) at and below which the remineralisation of
  organic waste takes no O₂, the fraction of its demand taken rising linearly to all of it at
  `low_oxygen_limit + low_oxygen_width` (see [`oxygen_consumption_fraction`](@ref)), or `nothing` (the default)
  for no limit, which is a limit of zero when there is a `low_oxygen_width` or denitrification. The
  remineralisation itself is not changed (MARBL's `parm_o2_min` is 5)
- `low_oxygen_width`: the range of O₂ concentration (mmol O₂ / m³) above `low_oxygen_limit` over which the
  fraction rises (MARBL's `parm_o2_min_delta` is 5)
- `low_oxygen_half_saturation`: an O₂ concentration `K` (mmol O₂ / m³) which makes the rise hyperbolic: the
  fraction which takes no O₂ is `clamp((low_oxygen_limit + low_oxygen_width - O₂) / low_oxygen_width ×
  (K + low_oxygen_limit) / (K + O₂), 0, 1)`, PISCES's `nitrfac` (`p4zint.F90`, NEMO 4.2) with a limit of
  `(2.4 - oxymin) / 1.4`, a width of `6 - limit` and `K = oxymin` (in μmol O₂ / L), or `nothing` (the default) for
  the linear rise
- `limit_nitrification_oxygen`: whether the O₂ taken by the nitrification of [`NitrateAmmonia`](@ref) is reduced
  by the same fraction, as in MARBL. Otherwise the O₂ can fall below the limit there
- `limit_plankton_oxygen`: whether the O₂ taken by the plankton's remineralisation is reduced by the fraction (the
  default, as in MARBL), or only the detritus' (as in PISCES)
- `oxygen_consumption_scale_factor`: a number or a field which multiplies the consumption (MARBL's
  `o2_consumption_scalef`)
- `denitrification_carbon_nitrogen_ratio`: moles of carbon remineralised by the detritus per mole of nitrate
  denitrified (mol C / mol N; MARBL's `denitrif_C_N` is 117/136), or `nothing` (the default) for no
  denitrification. The fraction of the detritus' carbon remineralisation which takes no O₂ takes nitrate
  instead, which is lost, so it needs [`NitrateAmmonia`](@ref) nutrients. Without a `low_oxygen_limit` it takes
  place where the O₂ is at or below zero
- `denitrification_nitrate_threshold`: a nitrate concentration `N` (mmol N / m³) below which the denitrification
  is multiplied by `1 - clamp((N - NO₃) / (N + NO₃), 0, 1)` and the rest of the remineralisation which takes no O₂
  takes no nitrate either, PISCES's `1 - nitrfac2` (`p4zint.F90`, NEMO 4.2), or `nothing` (the default)
- `nitrate_depletion_timescale`: the denitrification, and the anammox of [`NitrateAmmonia`](@ref), take no more than
  the nitrate over this time (s; MARBL's is 10 days, PISCES's is its time step)
- `residual_nitrate`: the nitrate (mmol N / m³) which the denitrification and anammox leave, so only the nitrate above
  it is taken over the `nitrate_depletion_timescale`, or `nothing` (the default) for none (PISCES's is its `rtrn`,
  1.1e-16 mol C / L of nitrate)
"""
struct Oxygen{FT, C, N, L, W, S, D, K, T, P, R}
           production_oxygen_carbon_ratio :: FT
    nitrogen_fixation_oxygen_carbon_ratio :: FT
        nitrification_oxygen_carbon_ratio :: C
      nitrification_oxygen_nitrogen_ratio :: N
                         low_oxygen_limit :: L
                         low_oxygen_width :: W
               low_oxygen_half_saturation :: K
               limit_nitrification_oxygen :: Bool
                    limit_plankton_oxygen :: P
          oxygen_consumption_scale_factor :: S
    denitrification_carbon_nitrogen_ratio :: D
        denitrification_nitrate_threshold :: T
              nitrate_depletion_timescale :: FT
                         residual_nitrate :: R
end

function Oxygen(FT::DataType = Float64;
                production_oxygen_carbon_ratio = 131/122,        # mol O₂ / mol C
                nitrogen_fixation_oxygen_carbon_ratio = production_oxygen_carbon_ratio, # mol O₂ / mol C
                nitrification_oxygen_nitrogen_ratio = nothing,   # mol O₂ / mol N
                nitrification_oxygen_carbon_ratio = isnothing(nitrification_oxygen_nitrogen_ratio) ? 31/122 : nothing, # mol O₂ / mol C
                low_oxygen_limit = nothing,                      # mmol O₂ / m³
                low_oxygen_width = low_oxygen_limit,             # mmol O₂ / m³
                low_oxygen_half_saturation = nothing,            # mmol O₂ / m³
                limit_nitrification_oxygen = false,
                limit_plankton_oxygen = true,
                oxygen_consumption_scale_factor = OneField(),
                denitrification_carbon_nitrogen_ratio = nothing, # mol C / mol N
                denitrification_nitrate_threshold = nothing,     # mmol N / m³
                nitrate_depletion_timescale = 10days,            # s
                residual_nitrate = nothing)                      # mmol N / m³

    isnothing(nitrification_oxygen_carbon_ratio) == isnothing(nitrification_oxygen_nitrogen_ratio) &&
        throw(ArgumentError("`Oxygen` needs one of `nitrification_oxygen_carbon_ratio` and `nitrification_oxygen_nitrogen_ratio`, not both or neither"))

    isnothing(low_oxygen_limit) || low_oxygen_limit > 0 ||
        throw(ArgumentError("`low_oxygen_limit` must be positive or `nothing`, but it is $low_oxygen_limit"))

    # a width or denitrification without a limit has a limit of zero
    needs_limit = !isnothing(low_oxygen_width) || !isnothing(denitrification_carbon_nitrogen_ratio)
    limit = isnothing(low_oxygen_limit) && needs_limit ? 0 : low_oxygen_limit

    scale_factor = oxygen_consumption_scale_factor isa Number ? ConstantField(convert(FT, oxygen_consumption_scale_factor)) :
                                                                 oxygen_consumption_scale_factor

    return Oxygen(convert(FT, production_oxygen_carbon_ratio),
                  convert(FT, nitrogen_fixation_oxygen_carbon_ratio),
                  convert(Union{Nothing, FT}, nitrification_oxygen_carbon_ratio),
                  convert(Union{Nothing, FT}, nitrification_oxygen_nitrogen_ratio),
                  convert(Union{Nothing, FT}, limit),
                  convert(Union{Nothing, FT}, low_oxygen_width),
                  convert(Union{Nothing, FT}, low_oxygen_half_saturation),
                  limit_nitrification_oxygen,
                  Val(limit_plankton_oxygen),
                  scale_factor,
                  convert(Union{Nothing, FT}, denitrification_carbon_nitrogen_ratio),
                  convert(Union{Nothing, FT}, denitrification_nitrate_threshold),
                  convert(FT, nitrate_depletion_timescale),
                  convert(Union{Nothing, FT}, residual_nitrate))
end

Adapt.adapt_structure(to, oxygen::Oxygen) =
    Oxygen(oxygen.production_oxygen_carbon_ratio,
           oxygen.nitrogen_fixation_oxygen_carbon_ratio,
           oxygen.nitrification_oxygen_carbon_ratio,
           oxygen.nitrification_oxygen_nitrogen_ratio,
           oxygen.low_oxygen_limit,
           oxygen.low_oxygen_width,
           oxygen.low_oxygen_half_saturation,
           oxygen.limit_nitrification_oxygen,
           oxygen.limit_plankton_oxygen,
           adapt(to, oxygen.oxygen_consumption_scale_factor),
           oxygen.denitrification_carbon_nitrogen_ratio,
           oxygen.denitrification_nitrate_threshold,
           oxygen.nitrate_depletion_timescale,
           oxygen.residual_nitrate)

Base.summary(::Oxygen{FT}) where FT = "Oxygen{$FT} (:O₂,)"

"""
    oxygen_consumption_fraction(limit, O₂, width = limit, half_saturation = nothing)

The fraction of the remineralisation's oxygen demand which is taken from the O₂: none at and below `limit`,
all of it at and above `limit + width`, linear between, or all of it above `limit` when `width` is `nothing`;
all of it everywhere when `limit` and `width` are `nothing`. With a `half_saturation` `K` the fraction which is not
taken, linear between, is multiplied by `(K + limit) / (K + O₂)`.
"""
@inline oxygen_consumption_fraction(::Nothing, O₂, width::Nothing = nothing, half_saturation::Nothing = nothing) = 1
@inline oxygen_consumption_fraction(limit, O₂, width = limit, half_saturation::Nothing = nothing) = clamp((O₂ - limit) / width, 0, 1)
@inline oxygen_consumption_fraction(limit, O₂, ::Nothing, half_saturation::Nothing = nothing) = ifelse(O₂ > limit, 1, 0)
@inline oxygen_consumption_fraction(limit, O₂, width, K) = 1 - clamp((limit + width - O₂) / width * (K + limit) / (K + O₂), 0, 1)

@inline oxygen_consumption_fraction(oxygen::Oxygen, O₂) =
    oxygen_consumption_fraction(oxygen.low_oxygen_limit, O₂, oxygen.low_oxygen_width, oxygen.low_oxygen_half_saturation)

@inline NutrientsPlanktonDetritusModels.anoxic_fraction(i, j, k, grid, oxygen::Oxygen, bgc, fields, auxiliary_fields) =
    @inbounds 1 - oxygen_consumption_fraction(oxygen, fields.O₂[i, j, k])

# the O₂ taken by the remineralisation of the plankton and the detritus, reduced to the fraction `f` for both or for
# the detritus alone
@inline remineralisation_oxygen(limit_plankton::Val{true}, f, rP, plankton_carbon, detritus_carbon) = f * rP * (plankton_carbon + detritus_carbon)
@inline remineralisation_oxygen(limit_plankton::Val{false}, f, rP, plankton_carbon, detritus_carbon) = rP * (plankton_carbon + f * detritus_carbon)

@inline denitrification_nitrate_limitation(::Nothing, NO₃) = 1
@inline denitrification_nitrate_limitation(threshold, NO₃) = 1 - clamp((threshold - NO₃) / (threshold + NO₃), 0, 1)

# mol O₂ per mol N nitrified, from the carbon per nitrogen (mol C / mol N) when it is given per carbon
@inline nitrification_oxygen_nitrogen_ratio(oxygen, carbon_nitrogen_ratio) = oxygen.nitrification_oxygen_nitrogen_ratio
@inline nitrification_oxygen_nitrogen_ratio(oxygen::Oxygen{<:Any, <:Any, Nothing}, carbon_nitrogen_ratio) =
    oxygen.nitrification_oxygen_carbon_ratio * carbon_nitrogen_ratio

required_biogeochemical_tracers(::Oxygen) = (:O₂, )
required_biogeochemical_auxiliary_fields(::Oxygen) = tuple()

const DenitrifyingOxygen = Oxygen{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Number}

const OxygenNPD{FT, NUT} = NutrientsPlanktonDetritus{FT, <:Any, <:Any, <:Any, <:Any, <:Oxygen}

@inline function (bgc::OxygenNPD)(i, j, k, grid, ::Val{:O₂}, clock, fields, auxiliary_fields)
    oxygen = bgc.oxygen

    carbon_nitrogen_ratio = carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) / nitrogen_ratio(i, j, k, grid, bgc.plankton, bgc, fields)

    rP = oxygen.production_oxygen_carbon_ratio
    rN = nitrification_oxygen_nitrogen_ratio(oxygen, carbon_nitrogen_ratio)

    O₂ = @inbounds fields.O₂[i, j, k]
    consumed_fraction = oxygen_consumption_fraction(oxygen, O₂)
    scale_factor = @inbounds oxygen.oxygen_consumption_scale_factor[i, j, k]

    production = rP * primary_production(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                 rN * nutrient_uptake(i, j, k, grid, Val(:N), bgc.plankton, bgc, fields, auxiliary_fields)

    remineralised_carbon = inorganic_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                           inorganic_carbon_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)

    remineralised_nitrogen = inorganic_nitrogen_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                             inorganic_nitrogen_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)

    return production - scale_factor * consumed_fraction * (rP * remineralised_carbon + rN * remineralised_nitrogen)
end

# MARBL's oxygen in `compute_local_tendencies` (marbl_interior_tendency_mod.F90, cesm2.2)
@inline function (bgc::OxygenNPD{<:Any, <:Nutrients{<:NitrateAmmonia}})(i, j, k, grid, ::Val{:O₂}, clock, fields, auxiliary_fields)
    oxygen = bgc.oxygen

    rP = oxygen.production_oxygen_carbon_ratio
    rN = nitrification_oxygen_nitrogen_ratio(oxygen, carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) / nitrogen_ratio(i, j, k, grid, bgc.plankton, bgc, fields))

    O₂ = @inbounds fields.O₂[i, j, k]
    consumed_fraction = oxygen_consumption_fraction(oxygen, O₂)
    nitrification_fraction = ifelse(oxygen.limit_nitrification_oxygen, consumed_fraction, one(consumed_fraction))
    scale_factor = @inbounds oxygen.oxygen_consumption_scale_factor[i, j, k]

    production = rP * (primary_production(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                       fixed_organic_matter(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields, Val(:C))) +
                 rN * (nitrate_photosynthesis(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                       nitrogen_fixation(i, j, k, grid, bgc.nutrients.nitrogen.nitrogen_fixation, fields, auxiliary_fields)) +
                 (oxygen.nitrogen_fixation_oxygen_carbon_ratio - rP) *
                 dinitrogen_fixation_carbon(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

    plankton_carbon = inorganic_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
    detritus_carbon = inorganic_carbon_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)

    consumption = remineralisation_oxygen(oxygen.limit_plankton_oxygen, consumed_fraction, rP, plankton_carbon, detritus_carbon) +
                  nitrification_fraction * rN * nitrification(i, j, k, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields)

    return production - scale_factor * consumption
end

# MARBL's `compute_denitrif` (marbl_interior_tendency_mod.F90, cesm2.2) without its sediment
@inline NutrientsPlanktonDetritusModels.denitrification(i, j, k, grid, oxygen::DenitrifyingOxygen, bgc, fields, auxiliary_fields) =
    min(NutrientsPlanktonDetritusModels.denitrification_demand(i, j, k, grid, oxygen, bgc, fields, auxiliary_fields),
        @inbounds max(0, available_nitrate(fields.NO₃[i, j, k], oxygen.residual_nitrate)) / oxygen.nitrate_depletion_timescale)

@inline function NutrientsPlanktonDetritusModels.denitrification_demand(i, j, k, grid, oxygen::DenitrifyingOxygen, bgc, fields, auxiliary_fields)
    NO₃ = @inbounds fields.NO₃[i, j, k]

    denitrifying_fraction = anoxic_fraction(i, j, k, grid, oxygen, bgc, fields, auxiliary_fields) *
                            denitrification_nitrate_limitation(oxygen.denitrification_nitrate_threshold, NO₃)
    remineralised_carbon = inorganic_carbon_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)

    return denitrifying_fraction * remineralised_carbon / oxygen.denitrification_carbon_nitrogen_ratio
end
end
