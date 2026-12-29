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
    nitrate_photosynthesis

using ..NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients,
    NitrateAmmonia,
    nutrient_uptake,
    nitrification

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
           limit_nitrification_oxygen = false,
           oxygen_consumption_scale_factor = OneField(),
           denitrification_carbon_nitrogen_ratio = nothing,
           nitrate_depletion_timescale = 10days)

An optional oxygen component for the `oxygen` slot of any [`NutrientsPlanktonDetritus`](@ref) model
(including the [`LOBSTER`](@ref), [`NPZD`](@ref), and [`ImplicitBiology`](@ref)
presets). It adds one tracer, oxygen (`O₂`), which is produced by photosynthesis and consumed by
remineralisation of organic waste and by nitrification.

With nitrate and ammonium nutrients ([`NitrateAmmonia`](@ref)) the production is
`production_oxygen_carbon_ratio` times the primary production plus the O₂ of nitrification for the nitrate taken
up (counted at the plankton's nitrogen to carbon ratio) plus `nitrogen_fixation_oxygen_carbon_ratio -
production_oxygen_carbon_ratio` times the carbon fixed with nitrogen from N₂, and the consumption is
`production_oxygen_carbon_ratio` times the carbon remineralised by the plankton and the
detritus plus the O₂ of nitrification. With any other nutrients the nitrogen taken up is counted as nitrate and
the nitrogen remineralised is nitrified at once.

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
- `limit_nitrification_oxygen`: whether the O₂ taken by the nitrification of [`NitrateAmmonia`](@ref) is reduced
  by the same fraction, as in MARBL. Otherwise the O₂ can fall below the limit there
- `oxygen_consumption_scale_factor`: a number or a field which multiplies the consumption (MARBL's
  `o2_consumption_scalef`)
- `denitrification_carbon_nitrogen_ratio`: moles of carbon remineralised by the detritus per mole of nitrate
  denitrified (mol C / mol N; MARBL's `denitrif_C_N` is 117/136), or `nothing` (the default) for no
  denitrification. The fraction of the detritus' carbon remineralisation which takes no O₂ takes nitrate
  instead, which is lost, so it needs [`NitrateAmmonia`](@ref) nutrients. Without a `low_oxygen_limit` it takes
  place where the O₂ is at or below zero
- `nitrate_depletion_timescale`: the denitrification is no more than the nitrate over this time (s; MARBL's is 10 days)
"""
struct Oxygen{FT, C, N, L, W, S, D}
           production_oxygen_carbon_ratio :: FT
    nitrogen_fixation_oxygen_carbon_ratio :: FT
        nitrification_oxygen_carbon_ratio :: C
      nitrification_oxygen_nitrogen_ratio :: N
                         low_oxygen_limit :: L
                         low_oxygen_width :: W
               limit_nitrification_oxygen :: Bool
          oxygen_consumption_scale_factor :: S
    denitrification_carbon_nitrogen_ratio :: D
              nitrate_depletion_timescale :: FT
end

function Oxygen(FT::DataType = Float64;
                production_oxygen_carbon_ratio = 131/122,        # mol O₂ / mol C
                nitrogen_fixation_oxygen_carbon_ratio = production_oxygen_carbon_ratio, # mol O₂ / mol C
                nitrification_oxygen_nitrogen_ratio = nothing,   # mol O₂ / mol N
                nitrification_oxygen_carbon_ratio = isnothing(nitrification_oxygen_nitrogen_ratio) ? 31/122 : nothing, # mol O₂ / mol C
                low_oxygen_limit = nothing,                      # mmol O₂ / m³
                low_oxygen_width = low_oxygen_limit,             # mmol O₂ / m³
                limit_nitrification_oxygen = false,
                oxygen_consumption_scale_factor = OneField(),
                denitrification_carbon_nitrogen_ratio = nothing, # mol C / mol N
                nitrate_depletion_timescale = 10days)            # s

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
                  limit_nitrification_oxygen,
                  scale_factor,
                  convert(Union{Nothing, FT}, denitrification_carbon_nitrogen_ratio),
                  convert(FT, nitrate_depletion_timescale))
end

Adapt.adapt_structure(to, oxygen::Oxygen) =
    Oxygen(oxygen.production_oxygen_carbon_ratio,
           oxygen.nitrogen_fixation_oxygen_carbon_ratio,
           oxygen.nitrification_oxygen_carbon_ratio,
           oxygen.nitrification_oxygen_nitrogen_ratio,
           oxygen.low_oxygen_limit,
           oxygen.low_oxygen_width,
           oxygen.limit_nitrification_oxygen,
           adapt(to, oxygen.oxygen_consumption_scale_factor),
           oxygen.denitrification_carbon_nitrogen_ratio,
           oxygen.nitrate_depletion_timescale)

Base.summary(::Oxygen{FT}) where FT = "Oxygen{$FT} (:O₂,)"

"""
    oxygen_consumption_fraction(limit, O₂, width = limit)

The fraction of the remineralisation's oxygen demand which is taken from the O₂: none at and below `limit`,
all of it at and above `limit + width`, linear between, or all of it above `limit` when `width` is `nothing`;
all of it everywhere when `limit` and `width` are `nothing`.
"""
@inline oxygen_consumption_fraction(::Nothing, O₂, width::Nothing = nothing) = 1
@inline oxygen_consumption_fraction(limit, O₂, width = limit) = clamp((O₂ - limit) / width, 0, 1)
@inline oxygen_consumption_fraction(limit, O₂, ::Nothing) = ifelse(O₂ > limit, 1, 0)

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
    consumed_fraction = oxygen_consumption_fraction(oxygen.low_oxygen_limit, O₂, oxygen.low_oxygen_width)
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
    consumed_fraction = oxygen_consumption_fraction(oxygen.low_oxygen_limit, O₂, oxygen.low_oxygen_width)
    nitrification_fraction = ifelse(oxygen.limit_nitrification_oxygen, consumed_fraction, one(consumed_fraction))
    scale_factor = @inbounds oxygen.oxygen_consumption_scale_factor[i, j, k]

    production = rP * primary_production(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                 rN * nitrate_photosynthesis(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                 (oxygen.nitrogen_fixation_oxygen_carbon_ratio - rP) *
                 dinitrogen_fixation_carbon(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

    remineralised_carbon = inorganic_carbon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
                           inorganic_carbon_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)

    consumption = consumed_fraction * rP * remineralised_carbon +
                  nitrification_fraction * rN * nitrification(i, j, k, grid, bgc.nutrients.nitrogen, fields, auxiliary_fields)

    return production - scale_factor * consumption
end

# MARBL's `compute_denitrif` (marbl_interior_tendency_mod.F90, cesm2.2) without its sediment
@inline NutrientsPlanktonDetritusModels.denitrification(i, j, k, grid, oxygen::DenitrifyingOxygen, bgc, fields, auxiliary_fields) =
    min(NutrientsPlanktonDetritusModels.denitrification_demand(i, j, k, grid, oxygen, bgc, fields, auxiliary_fields),
        @inbounds max(0, fields.NO₃[i, j, k]) / oxygen.nitrate_depletion_timescale)

@inline function NutrientsPlanktonDetritusModels.denitrification_demand(i, j, k, grid, oxygen::DenitrifyingOxygen, bgc, fields, auxiliary_fields)
    O₂ = @inbounds fields.O₂[i, j, k]

    anoxic_fraction = 1 - oxygen_consumption_fraction(oxygen.low_oxygen_limit, O₂, oxygen.low_oxygen_width)
    remineralised_carbon = inorganic_carbon_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)

    return anoxic_fraction * remineralised_carbon / oxygen.denitrification_carbon_nitrogen_ratio
end
end
