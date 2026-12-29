using Adapt
using Oceananigans: defaults
using Oceananigans.Architectures: architecture
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Fields: CenterField
using Oceananigans.Grids: AbstractGrid, znode, Center
using Oceananigans.Models: fields
using Oceananigans.Units: day
using Oceananigans.Utils: launch!

using KernelAbstractions: @kernel, @index

using OceanBioME: setup_velocity_fields
using OceanBioME.Models.CarbonChemistryModel: 
    CarbonChemistry, 
    calcium_carbonate_saturation,
    silicate_concentration,
    phosphate_concentration

import Adapt: adapt_structure, adapt
import Oceananigans.Biogeochemistry:
    biogeochemical_drift_velocity,
    biogeochemical_auxiliary_fields,
    update_biogeochemical_state!

"""
    ExplicitCalciumCarbonate(grid;
                    replicates = 1,
                    calcium_carbonate_dissolution_rate = 0.197 / day,
                    calcium_carbonate_dissolution_exponent = 1,
                    calcium_carbonate_dissolution_threshold = nothing,
                    calcium_carbonate_near_saturation_dissolution_exponent = calcium_carbonate_dissolution_exponent,
                    calcium_carbonate_precipitation_rate = 0,
                    calcium_carbonate_precipitation_exponent = 1,
                    calcium_carbonate_sinking_speed = 10 / day,
                    open_bottom = true,
                    carbon_chemistry = CarbonChemistry(),
                    prescribed_saturation = nothing,
                    nitrogen_only_alkalinity = false,
                    pH = nothing)

The inorganic carbon component for the `inorganic_carbon` slot of a
[`NutrientsPlanktonDetritus`](@ref) model that tracks calcium carbonate (`CaCO₃`) **explicitly** as its own
sinking tracer, alongside dissolved inorganic carbon (`DIC`) and alkalinity (`Alk`).

Calcifiers form calcium carbonate as they grow (at the plankton's `calcium_carbonate_rain_ratio` per fixed carbon),
removing `DIC` and `2×` that from `Alk`. Each plankton routes its calcium carbonate to three fates through the
`biological_calcium_carbonate_precipitation`/`particulate_calcium_carbonate_production`/`biological_calcium_carbonate_dissolution`
hooks: the calcium carbonate associated with the plankton's **solid** waste enters the explicit, sinking
`CaCO₃` pool; the calcium carbonate associated with its **dissolved and inorganic** waste (e.g. zooplankton gut
dissolution) is returned straight to `DIC`/`Alk`. The `CaCO₃` pool sinks at `calcium_carbonate_sinking_speed`
and dissolves at a saturation-dependent rate

    dissolution = calcium_carbonate_dissolution_rate * max(0, 1 - Ω)^calcium_carbonate_dissolution_exponent * CaCO₃

where `Ω` is the calcium carbonate saturation state, computed each step from `DIC`, `Alk`, `T`, `S` via
`carbon_chemistry` unless a `prescribed_saturation` is given. The default rate (0.197/day) and exponent (1) are those
of the `Calcite` parameters of OceanBioME's `PISCES` model.

With a `calcium_carbonate_dissolution_threshold` `Ω₀` the law above holds only below `Ω₀`, and between `Ω₀` and
saturation the dissolution follows a second power of the undersaturation, with the
`calcium_carbonate_near_saturation_dissolution_exponent` `n`, scaled so that the two meet at `Ω₀`:

    dissolution = calcium_carbonate_dissolution_rate * (1 - Ω₀)^(m - n) * max(0, 1 - Ω)^n * CaCO₃

where `m` is the `calcium_carbonate_dissolution_exponent`. The PISCES of NEMO 4.2.3 (`p4zlys.F90`) dissolves calcite
in this way with a rate of 100 per month of 365/12 days, `m = 4.7`, `Ω₀ = 0.8` and `n = 0.11`.

An optional abiotic precipitation, **off by default** (`calcium_carbonate_precipitation_rate = 0`), follows a mirror
law when the water is supersaturated

    precipitation = calcium_carbonate_precipitation_rate * max(0, Ω - 1)^calcium_carbonate_precipitation_exponent * CaCO₃

Dissolution returns `DIC`/`Alk`; precipitation removes them, so carbon and alkalinity are conserved.
Unlike [`CarbonateSystem`](@ref) (which routes calcium carbonate implicitly through detrital remineralisation),
this component makes `CaCO₃` an explicit pool and so overrides that implicit routing.

Provenance and limits of the precipitation law
=============================================

The `k (Ω - 1)ⁿ` form is the empirical description of calcite precipitation from seawater of
[Zuddas1994](@citet) and [Zuddas1998](@citet). Two features of the implementation follow the
experimental evidence:

- laboratory rates fall to zero at `Ω = 1`, which is where `max(0, Ω - 1)` puts the cut-off, and
- precipitation is **heterogeneous**, proceeding on existing particle surfaces. [Moras2022](@citet)
  found that filtering the particles out suppressed precipitation entirely, so making the rate
  proportional to `CaCO₃` is a stand-in for reactive surface area.

Two things it does **not** capture, which matter for ocean alkalinity enhancement:

1. **No nucleation.** Because the rate is proportional to `CaCO₃`, a cell holding none can never
   begin to precipitate however supersaturated it is; the pool must be seeded. This mirrors the
   filtration result, but in the real ocean any particle will serve as a substrate, not just
   carbonate.
2. **No initiation threshold, and no hysteresis.** [Moras2022](@citet) observed precipitation
   starting above `Ωₐ ≈ 7` (against a theoretical pseudo-homogeneous threshold of ~12.3) and then
   running away *through* `Ωₐ = 5` to equilibrate near `Ωₐ ≈ 1.8-2`. This law has no such barrier,
   so it precipitates slowly at any `Ω > 1` — including in ambient seawater. Reproducing the
   observed behaviour needs a triggered state rather than a different exponent or threshold.

`calcium_carbonate_precipitation_exponent` is left at `1` by default. [Zuddas1998](@citet) found the
reaction order with respect to carbonate ion rising from 1 to 3 as ionic strength goes from 0.1 to
0.9 m; seawater sits near 0.7 m, so a value of 2-3 is more defensible if you switch precipitation on.

Calcite or aragonite saturation
===============================

`Ω` is whatever [`CarbonChemistry`](@ref) is configured to compute, which is **calcite** by default.
It is formed as

    Ω = [Ca²⁺] [CO₃²⁻] / KSP

with `[Ca²⁺]` and `[CO₃²⁻]` in mol/kg and `KSP` in (mol/kg)², so `Ω` is dimensionless. The mineral
phase enters only through `KSP`, so aragonite saturation is obtained by swapping the solubility:

```julia
using OceanBioME.Models.CarbonChemistryModel: KSP_aragonite

ExplicitCalciumCarbonate(grid;
                         carbon_chemistry = CarbonChemistry(; calcium_carbonate_solubility = KSP_aragonite()))
```

Aragonite is the more soluble phase, so `Ω_calcite ≈ 1.5 Ω_aragonite`. This matters when comparing
against the OAE literature, whose thresholds are quoted in `Ω_aragonite`, and because aragonite is
the phase [Moras2022](@citet) observed precipitating.

`T` and `S` must be present in the model (as for any carbon-chemistry calculation).

Passing `replicates > 1` adds `replicates` copies of the carbonate system
(`DIC1`, `Alk1`, `CaCO₃1`, `DIC2`, …); each copy evolves from its own `DIC`/`Alk`/`CaCO₃` and its own
saturation state, which is useful for ensemble or perturbation experiments.

Each of the four rate parameters may be given either as a single value shared by every replicate,
or as a tuple of one value per replicate, so a parameter ensemble can be run under one flow:

```julia
ExplicitCalciumCarbonate(grid; replicates = 3,
                         calcium_carbonate_precipitation_rate = (0, 0.05/day, 0.1/day))
```

Because the plankton, nutrients, and detritus are shared, and no biological term reads a carbonate
tracer, the biological calcium carbonate source is identical in every replicate — so a parameter
ensemble isolates the abiotic precipitation and dissolution response exactly. Note that
`calcium_carbonate_sinking_speed` and `carbon_chemistry` are **not** per-replicate: every replicate
exports at the same speed and uses the same solubility, so a dissolution ensemble varies the
redissolution of the pool but not its export.

Keyword Arguments
=================
- `grid`: (required) the geometry, needed to build the saturation and sinking-speed fields
- `replicates`: number of independent DIC/Alk/CaCO₃ realisations
- `calcium_carbonate_dissolution_rate`: base dissolution rate `k` (1/s), scalar or one per replicate
- `calcium_carbonate_dissolution_exponent`: exponent `m` of the undersaturation `max(0, 1 - Ω)`, scalar or one per replicate
- `calcium_carbonate_dissolution_threshold`: saturation `Ω₀` above which the dissolution follows the near-saturation
  exponent, `nothing` (the default) for a single law, scalar or one per replicate
- `calcium_carbonate_near_saturation_dissolution_exponent`: exponent `n` of the undersaturation between `Ω₀` and
  saturation, scalar or one per replicate
- `calcium_carbonate_precipitation_rate`: abiotic precipitation rate `k_prec` (1/s), `0` disables it, scalar or one per replicate
- `calcium_carbonate_precipitation_exponent`: exponent `n` of the supersaturation `max(0, Ω - 1)`, scalar or one per replicate
- `calcium_carbonate_sinking_speed`: downward sinking speed of `CaCO₃` (m/s), shared by all replicates
- `open_bottom`: whether `CaCO₃` can sink out of the bottom of the domain
- `carbon_chemistry`: the [`CarbonChemistry`](@ref) used to compute the calcium carbonate saturation `Ω`
- `prescribed_saturation`: a field holding `Ω`, shared by every replicate, which is then used as it is instead of
  being computed with `carbon_chemistry`
- `nitrogen_only_alkalinity`: whether the alkalinity changes by exactly one for each nitrate or ammonium transformed,
  as in MARBL, rather than also with the phosphate which the plankton take up and release with nitrogen
- `pH`: `nothing`, or a field into which the total scale pH of the `DIC` and `Alk` (of the first replicate) is computed
  with `carbon_chemistry` each time the state is updated, for other components to read (e.g. an
  [`IronPrecipitation`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels.IronPrecipitation))
"""
struct ExplicitCalciumCarbonate{N, R, CC, SV, SS, D, PH} <: AbstractInorganicCarbon{N}
                        calcium_carbonate_dissolution_rate :: R
                    calcium_carbonate_dissolution_exponent :: R
                   calcium_carbonate_dissolution_threshold :: D
    calcium_carbonate_near_saturation_dissolution_exponent :: R
                      calcium_carbonate_precipitation_rate :: R
                  calcium_carbonate_precipitation_exponent :: R
                                          carbon_chemistry :: CC
                                          sinking_velocity :: SV
                              calcium_carbonate_saturation :: SS
                                  nitrogen_only_alkalinity :: Bool
                                                        pH :: PH

    ExplicitCalciumCarbonate{N}(calcium_carbonate_dissolution_rate::R,
                       calcium_carbonate_dissolution_exponent::R,
                       calcium_carbonate_dissolution_threshold::D,
                       calcium_carbonate_near_saturation_dissolution_exponent::R,
                       calcium_carbonate_precipitation_rate::R,
                       calcium_carbonate_precipitation_exponent::R,
                       carbon_chemistry::CC,
                       sinking_velocity::SV,
                       calcium_carbonate_saturation::SS,
                       nitrogen_only_alkalinity,
                       pH::PH = nothing) where {N, R, CC, SV, SS, D, PH} =
        new{N, R, CC, SV, SS, D, PH}(calcium_carbonate_dissolution_rate,
                              calcium_carbonate_dissolution_exponent,
                              calcium_carbonate_dissolution_threshold,
                              calcium_carbonate_near_saturation_dissolution_exponent,
                              calcium_carbonate_precipitation_rate,
                              calcium_carbonate_precipitation_exponent,
                              carbon_chemistry,
                              sinking_velocity,
                              calcium_carbonate_saturation,
                              nitrogen_only_alkalinity,
                              pH)
end

"""
    replicate_parameter(value, replicates, FT, name)

Expand a rate parameter into an `NTuple{replicates, FT}`: a scalar is shared by every
replicate, while an iterable of length `replicates` gives each its own value.
"""
@inline replicate_parameter(value::Number, replicates, FT, name) =
    ntuple(_ -> convert(FT, value), replicates)

function replicate_parameter(value, replicates, FT, name)
    length(value) == replicates ||
        throw(ArgumentError("`$name` was given $(length(value)) values but `replicates = $replicates`, " *
                            "please pass either a single value or one per replicate"))

    return ntuple(n -> convert(FT, value[n]), replicates)
end

function ExplicitCalciumCarbonate(grid::AbstractGrid{FT};
                         replicates = 1,
                         calcium_carbonate_dissolution_rate = convert(FT, 0.197 / day),
                         calcium_carbonate_dissolution_exponent = one(FT),
                         calcium_carbonate_dissolution_threshold = nothing,
                         calcium_carbonate_near_saturation_dissolution_exponent = calcium_carbonate_dissolution_exponent,
                         calcium_carbonate_precipitation_rate = zero(FT),
                         calcium_carbonate_precipitation_exponent = one(FT),
                         calcium_carbonate_sinking_speed = convert(FT, 10 / day),
                         open_bottom = true,
                         carbon_chemistry = CarbonChemistry(FT),
                         prescribed_saturation = nothing,
                         nitrogen_only_alkalinity = false,
                         pH = nothing) where FT

    isnothing(carbon_chemistry) && isnothing(prescribed_saturation) &&
        throw(ArgumentError("ExplicitCalciumCarbonate needs a carbon_chemistry unless it is given a prescribed_saturation"))

    sinking_velocity = setup_velocity_fields((; CaCO₃ = calcium_carbonate_sinking_speed), grid, open_bottom; three_D = true).CaCO₃

    field_names = saturation_field_names(Val(replicates))
    calcium_carbonate_saturation = NamedTuple{field_names}(ntuple(_ -> isnothing(prescribed_saturation) ? CenterField(grid) : prescribed_saturation, replicates))

    dissolution_rate = replicate_parameter(calcium_carbonate_dissolution_rate, replicates, FT,
                                          :calcium_carbonate_dissolution_rate)
    dissolution_exponent = replicate_parameter(calcium_carbonate_dissolution_exponent, replicates, FT,
                                               :calcium_carbonate_dissolution_exponent)
    dissolution_threshold = isnothing(calcium_carbonate_dissolution_threshold) ? nothing :
        replicate_parameter(calcium_carbonate_dissolution_threshold, replicates, FT, :calcium_carbonate_dissolution_threshold)
    near_saturation_dissolution_exponent = replicate_parameter(calcium_carbonate_near_saturation_dissolution_exponent, replicates, FT,
                                                               :calcium_carbonate_near_saturation_dissolution_exponent)
    precipitation_rate = replicate_parameter(calcium_carbonate_precipitation_rate, replicates, FT,
                                             :calcium_carbonate_precipitation_rate)
    precipitation_exponent = replicate_parameter(calcium_carbonate_precipitation_exponent, replicates, FT,
                                                 :calcium_carbonate_precipitation_exponent)

    return ExplicitCalciumCarbonate{replicates}(dissolution_rate,
                                       dissolution_exponent,
                                       dissolution_threshold,
                                       near_saturation_dissolution_exponent,
                                       precipitation_rate,
                                       precipitation_exponent,
                                       isnothing(prescribed_saturation) ? carbon_chemistry : nothing,
                                       sinking_velocity,
                                       calcium_carbonate_saturation,
                                       nitrogen_only_alkalinity,
                                       pH)
end

const NPD_EC{FT} = NPD{FT, <:Any, <:Any, <:Any, <:ExplicitCalciumCarbonate}

required_biogeochemical_tracers(::ExplicitCalciumCarbonate{1}) = (:DIC, :Alk, :CaCO₃)
required_biogeochemical_tracers(::ExplicitCalciumCarbonate{N}) where N =
    (map(n->Symbol(:DIC, n), 1:N)..., map(n->Symbol(:Alk, n), 1:N)..., map(n->Symbol(:CaCO₃, n), 1:N)...)

saturation_field_names(::ExplicitCalciumCarbonate{N}) where N = 
    saturation_field_names(Val(N))
saturation_field_names(::Val{1}) = (:Ω, )
saturation_field_names(::Val{N}) where N = ntuple(n -> Symbol(:Ω, n), N)

carbonate_field_names(::ExplicitCalciumCarbonate{1}) = ((:DIC, :Alk), )
carbonate_field_names(::ExplicitCalciumCarbonate{N}) where N = ntuple(n -> (Symbol(:DIC, n), Symbol(:Alk, n)), N)

required_biogeochemical_auxiliary_fields(ic::ExplicitCalciumCarbonate) = saturation_field_names(ic)

@inline function calcium_carbonate_dissolution_flux(i, j, k, grid, bgc::NPD_EC, fields, auxiliary_fields,
                                          ::Val{calcium_carbonate_name}, ::Val{Ω_name},
                                          ::Val{n}) where {calcium_carbonate_name, Ω_name, n}
    Ω     = @inbounds getproperty(auxiliary_fields, Ω_name)[i, j, k]
    CaCO₃ = @inbounds getproperty(fields, calcium_carbonate_name)[i, j, k]

    ic = bgc.inorganic_carbon

    rate     = @inbounds ic.calcium_carbonate_dissolution_rate[n]
    exponent = @inbounds ic.calcium_carbonate_dissolution_exponent[n]

    return rate * undersaturation_factor(Ω, exponent, ic, n) * CaCO₃
end

@inline undersaturation_factor(Ω, exponent, ::ExplicitCalciumCarbonate{<:Any, <:Any, <:Any, <:Any, <:Any, Nothing}, n) =
    max(zero(Ω), one(Ω) - Ω)^exponent

@inline function undersaturation_factor(Ω, exponent, ic, n)
    Ω₀ = @inbounds ic.calcium_carbonate_dissolution_threshold[n]
    near_saturation_exponent = @inbounds ic.calcium_carbonate_near_saturation_dissolution_exponent[n]

    undersaturation = max(zero(Ω), one(Ω) - Ω)
    near_saturation = (one(Ω) - Ω₀)^(exponent - near_saturation_exponent) * undersaturation^near_saturation_exponent

    return ifelse(Ω < Ω₀, undersaturation^exponent, near_saturation)
end

@inline function abiotic_calcium_carbonate_production(i, j, k, grid, bgc::NPD_EC, fields, auxiliary_fields,
                                                      ::Val{calcium_carbonate_name}, ::Val{Ω_name},
                                                      ::Val{n}) where {calcium_carbonate_name, Ω_name, n}
    Ω     = @inbounds getproperty(auxiliary_fields, Ω_name)[i, j, k]
    CaCO₃ = @inbounds getproperty(fields, calcium_carbonate_name)[i, j, k]

    ic = bgc.inorganic_carbon

    rate     = @inbounds ic.calcium_carbonate_precipitation_rate[n]
    exponent = @inbounds ic.calcium_carbonate_precipitation_exponent[n]

    return rate * max(zero(Ω), Ω - one(Ω))^exponent * CaCO₃
end

@inline calcium_carbonate_production(i, j, k, grid, bgc::NPD_EC, fields, auxiliary_fields,
                                     calcium_carbonate_name, saturation_name, replicate) =
    biological_calcium_carbonate_precipitation(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
    abiotic_calcium_carbonate_production(i, j, k, grid, bgc, fields, auxiliary_fields,
                                         calcium_carbonate_name, saturation_name, replicate)

@inline explicit_calcium_carbonate_tendency(i, j, k, grid, bgc::NPD_EC, fields, auxiliary_fields,
                                            calcium_carbonate_name, saturation_name, replicate) =
    particulate_calcium_carbonate_production(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) +
    abiotic_calcium_carbonate_production(i, j, k, grid, bgc, fields, auxiliary_fields,
                                         calcium_carbonate_name, saturation_name, replicate) -
    calcium_carbonate_dissolution_flux(i, j, k, grid, bgc, fields, auxiliary_fields,
                                       calcium_carbonate_name, saturation_name, replicate)

@inline net_calcium_carbonate_production(i, j, k, grid, bgc::NPD_EC, fields, auxiliary_fields,
                                         calcium_carbonate_name, saturation_name, replicate) =
    calcium_carbonate_production(i, j, k, grid, bgc, fields, auxiliary_fields,
                                 calcium_carbonate_name, saturation_name, replicate) -
    calcium_carbonate_dissolution_flux(i, j, k, grid, bgc, fields, auxiliary_fields,
                                       calcium_carbonate_name, saturation_name, replicate) -
    biological_calcium_carbonate_dissolution(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

@inline net_calcium_carbonate_production(i, j, k, grid, bgc::NPD_EC, fields, auxiliary_fields) =
    net_calcium_carbonate_production(i, j, k, grid, bgc, fields, auxiliary_fields, Val(:CaCO₃), Val(:Ω), Val(1))

@inline (bgc::NPD_EC)(i, j, k, grid, ::Val{:CaCO₃}, clock, fields, auxiliary_fields) =
    explicit_calcium_carbonate_tendency(i, j, k, grid, bgc, fields, auxiliary_fields, Val(:CaCO₃), Val(:Ω), Val(1))

@inline biogeochemical_drift_velocity(bgc::NPD_EC, ::Val{:CaCO₃}) = bgc.inorganic_carbon.sinking_velocity

biogeochemical_auxiliary_fields(ic::ExplicitCalciumCarbonate) = ic.calcium_carbonate_saturation

function update_biogeochemical_state!(model, ic::ExplicitCalciumCarbonate, npd::NPD)
    for (saturation, carbonate_names) in zip(values(ic.calcium_carbonate_saturation), carbonate_field_names(ic))
        compute_carbonate_system!(calcium_carbonate_saturation, ic.carbon_chemistry, saturation, model, carbonate_names)
    end

    isnothing(ic.pH) || compute_carbonate_system!(total_pH, ic.carbon_chemistry, ic.pH, model, first(carbonate_field_names(ic)))

    return nothing
end

@inline total_pH(carbon_chemistry; kwargs...) = carbon_chemistry(; output = Val(:pHᵗ), kwargs...)

# a prescribed saturation is kept as it is
update_biogeochemical_state!(model, ::ExplicitCalciumCarbonate{<:Any, <:Any, Nothing}, npd::NPD) = nothing

# `quantity(carbon_chemistry; DIC, T, S, Alk, water_pressure, phosphate, silicate)` in every cell of `field`
function compute_carbonate_system!(quantity, carbon_chemistry, field, model, (dic_name, alk_name))
    grid = model.grid
    arch = architecture(grid)

    launch!(arch, grid, :xyz, _compute_carbonate_system!,
            quantity, carbon_chemistry, field, grid, fields(model),
            Val(dic_name), Val(alk_name), defaults.gravitational_acceleration)

    fill_halo_regions!(field, model.grid, model.clock, fields(model))

    return nothing
end

@kernel function _compute_carbonate_system!(quantity, carbon_chemistry, field, grid, model_fields,
                                            ::Val{dic_name}, ::Val{alk_name}, g) where {dic_name, alk_name}
    i, j, k = @index(Global, NTuple)

    T   = @inbounds model_fields.T[i, j, k]
    S   = @inbounds model_fields.S[i, j, k]
    DIC = @inbounds getproperty(model_fields, dic_name)[i, j, k]
    Alk = @inbounds getproperty(model_fields, alk_name)[i, j, k]

    silicate  = silicate_concentration(grid, i, j, k, model_fields)
    phosphate = phosphate_concentration(grid, i, j, k, model_fields)

    water_pressure = hydrostatic_pressure(model_fields, i, j, k, grid, g) # bar, gauge (surface = 0)

    @inbounds field[i, j, k] = quantity(carbon_chemistry; DIC, T, S, Alk, water_pressure, phosphate, silicate)
end

# bar, the model's `pressure` field where it has one, otherwise hydrostatic at the height `z` (m)
@inline hydrostatic_pressure(model_fields::NamedTuple{N}, i, j, k, grid, g, z = znode(i, j, k, grid, Center(), Center(), Center())) where N =
    @inbounds :pressure in N ? model_fields.pressure[i, j, k] : abs(z) * convert(eltype(grid), g * 1026 / 100000)

# With `replicates > 1` the tracers are `DIC1`, `Alk1`, `CaCO₃1`, `DIC2`, … (with the saturation
# fields `Ω1`, `Ω2`, …) rather than `DIC`, `Alk` and `CaCO₃`, and each replicate evolves independently
# with its own parameters. Which replicate names exist is only fixed when the component is
# constructed, so they are matched against `N` here at compile time rather than having one method
# per name (see `component_tendency` in nutrients_plankton_detritus.jl).
@inline @generated function component_tendency(i, j, k, grid, ::ExplicitCalciumCarbonate{N}, ::Val{name},
                                               bgc::NPD_EC{FT}, clock, fields, auxiliary_fields) where {N, name, FT}
    N > 1 || return :(zero($FT))

    for n in 1:N
        replicate = (:(Val($(QuoteNode(Symbol(:CaCO₃, n))))), :(Val($(QuoteNode(Symbol(:Ω, n))))), :(Val($n)))

        name == Symbol(:CaCO₃, n) && return quote
            $(Expr(:meta, :inline))
            explicit_calcium_carbonate_tendency(i, j, k, grid, bgc, fields, auxiliary_fields, $(replicate...))
        end

        name == Symbol(:DIC, n) && return quote
            $(Expr(:meta, :inline))
            net_biological_dic_uptake(i, j, k, grid, bgc, fields, auxiliary_fields) -
            net_calcium_carbonate_production(i, j, k, grid, bgc, fields, auxiliary_fields, $(replicate...))
        end

        name == Symbol(:Alk, n) && return quote
            $(Expr(:meta, :inline))
            net_biological_alkalinity_uptake(i, j, k, grid, bgc, clock, fields, auxiliary_fields) -
            2 * net_calcium_carbonate_production(i, j, k, grid, bgc, fields, auxiliary_fields, $(replicate...))
        end
    end

    return :(zero($FT))
end

# every replicate's calcium carbonate sinks with the shared sinking velocity
@inline @generated function component_drift_velocity(inorganic_carbon::ExplicitCalciumCarbonate{N}, ::Val{name}, fallback) where {N, name}
    sinks = N > 1 && any(n -> name == Symbol(:CaCO₃, n), 1:N)

    return sinks ? :(inorganic_carbon.sinking_velocity) : :fallback
end

Adapt.adapt_structure(to, ic::ExplicitCalciumCarbonate{N}) where N =
    ExplicitCalciumCarbonate{N}(ic.calcium_carbonate_dissolution_rate,
                       ic.calcium_carbonate_dissolution_exponent,
                       ic.calcium_carbonate_dissolution_threshold,
                       ic.calcium_carbonate_near_saturation_dissolution_exponent,
                       ic.calcium_carbonate_precipitation_rate,
                       ic.calcium_carbonate_precipitation_exponent,
                       adapt(to, ic.carbon_chemistry),
                       adapt(to, ic.sinking_velocity),
                       adapt(to, ic.calcium_carbonate_saturation),
                       ic.nitrogen_only_alkalinity,
                       adapt(to, ic.pH))

Base.summary(ic::ExplicitCalciumCarbonate{1}) =
    string("ExplicitCalciumCarbonate $(required_biogeochemical_tracers(ic))")

Base.summary(ic::ExplicitCalciumCarbonate{N}) where N =
    string("ExplicitCalciumCarbonate{realisations = $N} $(required_biogeochemical_tracers(ic))")

function Base.show(io::IO, ic::ExplicitCalciumCarbonate{N}) where N
    msg = "ExplicitCalciumCarbonate $(required_biogeochemical_tracers(ic))"

    if N > 1
        msg *= "\n└── Realisations: $N"

        for (name, values) in (("dissolution rate", ic.calcium_carbonate_dissolution_rate),
                               ("dissolution exponent", ic.calcium_carbonate_dissolution_exponent),
                               ("precipitation rate", ic.calcium_carbonate_precipitation_rate),
                               ("precipitation exponent", ic.calcium_carbonate_precipitation_exponent))
            allequal(values) || (msg *= "\n    ├── $name: $values")
        end
    end

    print(io, msg)

    return nothing
end
