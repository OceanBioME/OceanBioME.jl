using Oceananigans.Grids: znode, φnode, Face
using Oceananigans.Fields: Field, set!
using Oceananigans.Architectures: architecture
using Oceananigans.Utils: launch!
using KernelAbstractions: @kernel, @index

"""
    Silicification([FT = Float64;] kwargs...)

The silicon uptake of a [`MixedQuotaAutotroph`](@ref), after the diatoms of NEMO 4.2's PISCES (`p4zprod.F90`,
`p4zint.F90`). It takes up silicate at its maximum growth rate times an optimal silicon to carbon ratio, which is
`mean_ratio` raised by the silicate (by `enhancement_factor` times more south of `southern_ocean_latitude`), lowered by
the light and nutrient limitation of its growth unless the silicate limits it most, and falling to nothing as its silicon
quota nears three times the raised `mean_ratio`.

Its growth is limited by the silicate with a half saturation which is fixed for a year. Each time the model's state is
updated, the surface silicate `Si` gives `minimum_half_saturation × (1 + half_saturation_range × Si² / (memory_half_saturation² + Si²))`
and the half saturation's running maximum is the larger of this and itself. On each update during the last day of a
year (of `year_length`, counted from the model's time zero) the half saturation is set to the running maximum and the
running maximum to zero, so the half saturation of the next year is that of the surface silicate at the last update of
the year, or the largest of the year if the year has one update on its last day.

Keyword Arguments
=================

- `uptake_half_saturation`: of the silicate in the optimal ratio (mmol Si/m³; NEMO's `xksi1`)
- `ratio_half_saturation`: of the silicate in the raise of the ratio (mmol Si/m³; `xksi2`)
- `mean_ratio`: mol Si / mol C (`grosip`)
- `southern_ocean_latitude`: °N, and `enhancement_factor`
- `minimum_half_saturation`: of the growth limitation (mmol Si/m³), `half_saturation_range` and
  `memory_half_saturation` (mmol Si/m³; `xksilim`)
- `initial_half_saturation`: mmol Si/m³
- `year_length`: s
"""
struct Silicification{FT, H}
           uptake_half_saturation :: FT # mmol Si/m³
            ratio_half_saturation :: FT # mmol Si/m³
                       mean_ratio :: FT # mol Si / mol C
          southern_ocean_latitude :: FT # °N
               enhancement_factor :: FT
          minimum_half_saturation :: FT # mmol Si/m³
            half_saturation_range :: FT
           memory_half_saturation :: FT # mmol Si/m³
          initial_half_saturation :: FT # mmol Si/m³
                      year_length :: FT # s
                    half_saturation :: H
    running_maximum_half_saturation :: H
end

Silicification(FT = Float64;
               uptake_half_saturation = 8,    # mmol Si/m³ (xksi1)
               ratio_half_saturation = 20,    # mmol Si/m³ (xksi2)
               mean_ratio = 0.13,             # mol Si / mol C (grosip)
               southern_ocean_latitude = -30, # °N (p4zprod.F90:214)
               enhancement_factor = 2,        # (p4zprod.F90:215)
               minimum_half_saturation = 1,   # mmol Si/m³ (p4zint.F90:58)
               half_saturation_range = 7,     # (p4zint.F90:58)
               memory_half_saturation = 16.5, # mmol Si/m³ (xksilim)
               initial_half_saturation = 2,   # mmol Si/m³ (trcini_pisces.F90:249)
               year_length = 365days) =       # s
    Silicification(map(x -> convert(FT, x), (uptake_half_saturation, ratio_half_saturation, mean_ratio, southern_ocean_latitude,
                                            enhancement_factor, minimum_half_saturation, half_saturation_range,
                                            memory_half_saturation, initial_half_saturation, year_length))..., nothing, nothing)

function with_fields(s::Silicification, grid)
    half_saturation = Field{Center, Center, Nothing}(grid)
    running_maximum = Field{Center, Center, Nothing}(grid)

    set!(half_saturation, s.initial_half_saturation)
    set!(running_maximum, s.initial_half_saturation)

    return Silicification(ntuple(n -> getfield(s, n), fieldcount(Silicification) - 2)..., half_saturation, running_maximum)
end

Adapt.@adapt_structure Silicification

"""
    MixedQuotaAutotroph([FT = Float64;] kwargs...)

A phytoplankton of a [`PISCESPlankton`](@ref), after the nanophytoplankton and diatoms of NEMO 4.2's standard PISCES
(`p4zlim.F90`, `p4zprod.F90`): carbon, chlorophyll and iron tracers, and a silicon tracer when it has a `silicification`,
named after the key it is given (`nano` has `nanoC`, `nanoChl`, `nanoFe`), with nitrogen and phosphorus at the
`PISCESPlankton`'s fixed ratios to the carbon. Its growth is limited by nitrogen and phosphate (Monod), by its iron
quota above a minimum quota which rises with its chlorophyll and its nitrogen limitation, and by silicate if it
silicifies; its half saturations rise with its mean cell size, which grows with its biomass and its light and nutrient
limited growth and lags the state by one update. It takes up iron independently of its carbon, up to a maximum quota,
and makes chlorophyll from the light averaged over the mixed layer. The defaults are NEMO 4.2's nanophytoplankton.

Keyword Arguments
=================

- `light_absorption`: the weights of the light in the three bands `PAR₁`, `PAR₂`, `PAR₃` in the light it absorbs
- `maximum_growth_rate`: at 0 °C (1/s; NEMO's 0.65/day)
- `initial_light_slope`: of the carbon fixation and chlorophyll synthesis (1/s / (W/m²) per mg Chl / mg C; `pislopen` per day)
- `reference_photosynthesis_rate`: which the slope of the carbon fixation is relative to, independent of temperature
  (1/s; one per day plus the basal respiration `bresp`)
- `nitrogen_half_saturation`: of nitrate and of ammonium for the smallest cells (mmol N/m³; `concnno3`)
- `phosphate_half_saturation`: for the smallest cells (mmol P/m³; `concnnh4` in carbon units)
- `iron_half_saturation`: of the iron uptake for the smallest cells (mmol Fe/m³; `concnfer`)
- `size_threshold`: the carbon above which the cells grow larger (mmol C/m³; `xsizephy`), and `maximum_size` (`xsizern`)
- `optimal_iron_quota`: the iron quota above the minimum quota at which iron does not limit growth (mol Fe / mol C; `qnfelim`)
- `maximum_iron_quota`: mol Fe / mol C (`fecnm`)
- `minimum_chlorophyll_ratio`, `maximum_chlorophyll_ratio`: mg Chl / mg C (`chlcmin`, `chlcnm`)
- `excreted_fraction`: of the carbon and iron it fixes which it excretes, the carbon as dissolved organic carbon (`excretn`)
- `silicification`: `nothing` or a [`Silicification`](@ref)
"""
struct MixedQuotaAutotroph{FT, TR, S, SI}
                          tracers :: TR
                             size :: S
                   silicification :: SI
                 light_absorption :: NTuple{3, FT}
              maximum_growth_rate :: FT # 1/s
              initial_light_slope :: FT # 1/s / (W/m²) per mg Chl / mg C
    reference_photosynthesis_rate :: FT # 1/s
         nitrogen_half_saturation :: FT # mmol N/m³
        phosphate_half_saturation :: FT # mmol P/m³
             iron_half_saturation :: FT # mmol Fe/m³
                   size_threshold :: FT # mmol C/m³
                     maximum_size :: FT
               optimal_iron_quota :: FT # mol Fe / mol C
               maximum_iron_quota :: FT # mol Fe / mol C
        minimum_chlorophyll_ratio :: FT # mg Chl / mg C
        maximum_chlorophyll_ratio :: FT # mg Chl / mg C
                excreted_fraction :: FT
end

function MixedQuotaAutotroph(FT = Float64;
                             light_absorption = (1.85, 0.69, 0.46),     # (p4zopt.F90:210)
                             maximum_growth_rate = 0.65 / day,          # 1/s (p4zprod.F90:101)
                             initial_light_slope = 2 / day,             # 1/s / (W/m²) per mg Chl / mg C (pislopen)
                             reference_photosynthesis_rate = 1.033 / day, # 1/s (1 + bresp per day)
                             nitrogen_half_saturation = 1 * 16 / 117,   # mmol N/m³ (concnno3)
                             phosphate_half_saturation = 1 / 117,       # mmol P/m³ (concnnh4)
                             iron_half_saturation = 1.7e-3,             # mmol Fe/m³ (concnfer)
                             size_threshold = 1,                        # mmol C/m³ (xsizephy)
                             maximum_size = 3,                          # (xsizern)
                             optimal_iron_quota = 10e-6,                # mol Fe / mol C (qnfelim)
                             maximum_iron_quota = 60e-6,                # mol Fe / mol C (fecnm)
                             minimum_chlorophyll_ratio = 0.003,         # mg Chl / mg C (chlcmin)
                             maximum_chlorophyll_ratio = 0.033,         # mg Chl / mg C (chlcnm)
                             excreted_fraction = 0.05,                  # (excretn)
                             silicification = nothing)

    parameters = (maximum_growth_rate, initial_light_slope, reference_photosynthesis_rate, nitrogen_half_saturation,
                  phosphate_half_saturation, iron_half_saturation, size_threshold, maximum_size, optimal_iron_quota,
                  maximum_iron_quota, minimum_chlorophyll_ratio, maximum_chlorophyll_ratio, excreted_fraction)

    return MixedQuotaAutotroph(nothing, nothing, silicification, map(x -> convert(FT, x), light_absorption),
                               map(x -> convert(FT, x), parameters)...)
end

"""
    pisces_nanophytoplankton([FT = Float64;] kwargs...)

NEMO 4.2's nanophytoplankton, a [`MixedQuotaAutotroph`](@ref).
"""
pisces_nanophytoplankton(FT = Float64; kwargs...) = MixedQuotaAutotroph(FT; kwargs...)

"""
    pisces_diatoms([FT = Float64;] kwargs...)

NEMO 4.2's diatoms, a [`MixedQuotaAutotroph`](@ref) with a [`Silicification`](@ref).
"""
pisces_diatoms(FT = Float64;
               light_absorption = (1.62, 0.74, 0.63),   # (p4zopt.F90:211)
               nitrogen_half_saturation = 3 * 16 / 117, # mmol N/m³ (concdno3)
               phosphate_half_saturation = 3 / 117,     # mmol P/m³ (concdnh4)
               iron_half_saturation = 5e-3,             # mmol Fe/m³ (concdfer)
               maximum_size = 4,                        # (xsizerd)
               maximum_chlorophyll_ratio = 0.05,        # mg Chl / mg C (chlcdm)
               silicification = Silicification(FT),
               kwargs...) =
    MixedQuotaAutotroph(FT; light_absorption, nitrogen_half_saturation, phosphate_half_saturation, iron_half_saturation,
                            maximum_size, maximum_chlorophyll_ratio, silicification, kwargs...)

Adapt.@adapt_structure MixedQuotaAutotroph

"""
    PISCESPlankton(grid; phytoplankton, kwargs...)

A plankton component for the `plankton` slot of a [`NutrientsPlanktonDetritus`](@ref) model after NEMO 4.2's
standard PISCES, with any number of [`MixedQuotaAutotroph`](@ref)s given as the `NamedTuple` `phytoplankton`, whose
tracers are named after their keys. Its unit is carbon. It needs nitrate and ammonium ([`NitrateAmmonia`](@ref)),
`PO₄`, `Fe` and, for silicifiers, `Si`, and reads the temperature tracer `T` (°C), which the model must have.

It reads these auxiliary fields: the light in three bands `PAR₁`, `PAR₂`, `PAR₃` (W/m²) and their means over the mixed
layer `mixed_layer_mean_PAR₁`, `mixed_layer_mean_PAR₂`, `mixed_layer_mean_PAR₃`; the `mixed_layer_depth` and
`euphotic_depth` (m) and the `day_length` (s); and the `complexed_iron_fraction` of the dissolved iron, which is taken
up `free_iron_preference` times less readily than the free iron.

Each time the model's state is updated the mean cell size of each phytoplankton is set to the size computed from the
previous state, and the size for the next update is computed from the current state; the silicate half saturation of
each silicifier is updated (see [`Silicification`](@ref)).

The defaults are NEMO 4.2's nanophytoplankton `nano` and diatoms `diat`.

Keyword Arguments
=================

- `phytoplankton`: a `NamedTuple` of [`MixedQuotaAutotroph`](@ref)s
- `nitrogen_ratio`, `phosphorus_ratio`: of all the plankton (mol N / mol C, mol P / mol C)
- `temperature_sensitivity`: the growth rates rise as `exp(temperature_sensitivity × T)` (1/°C)
- `light_threshold`: the total light below which there is no photosynthesis (W/m²)
- `free_iron_preference`: how many times more readily the free iron is taken up than the complexed iron
- `sea_ice_concentration`: `nothing`, or the fraction of the area covered by sea ice, a number or a field (on
  `Center, Center, Nothing`); the carbon fixation and iron uptake are multiplied by one less it
- `latitude`: `nothing` for the grid's latitude, or a latitude (°N)
- `concentration_regularisation`: added to concentrations which divide (mmol/m³)
- `regularisation`: added to rates (1/s), depths (m), day fractions and limitations which divide
"""
struct PISCESPlankton{FT, P, IF, L}
                   phytoplankton :: P
           sea_ice_concentration :: IF
                        latitude :: L
                  nitrogen_ratio :: FT # mol N / mol C
                phosphorus_ratio :: FT # mol P / mol C
         temperature_sensitivity :: FT # 1/°C
                 light_threshold :: FT # W/m²
            free_iron_preference :: FT
    concentration_regularisation :: FT # mmol/m³
                  regularisation :: FT
end

function PISCESPlankton(grid::AbstractGrid{FT};
                        phytoplankton = (nano = pisces_nanophytoplankton(FT), diat = pisces_diatoms(FT)),
                        sea_ice_concentration = nothing,
                        latitude = nothing,                             # °N
                        nitrogen_ratio = 16 / 117,                      # mol N / mol C (rno3)
                        phosphorus_ratio = 1 / 117,                     # mol P / mol C (po4r)
                        temperature_sensitivity = 0.0631,               # 1/°C (p4zint.F90:48)
                        light_threshold = 1e-3,                         # W/m² (p4zprod.F90:113)
                        free_iron_preference = 75,                      # (p4zlim.F90:134)
                        concentration_regularisation = 1e6 * eps() / 2, # mmol/m³ (rtrn mol/L)
                        regularisation = eps() / 2) where FT            # (rtrn)

    phytoplankton = NamedTuple{keys(phytoplankton)}(map((a, name) -> named(a, name, grid), values(phytoplankton), keys(phytoplankton)))

    parameters = (nitrogen_ratio, phosphorus_ratio, temperature_sensitivity, light_threshold, free_iron_preference,
                  concentration_regularisation, regularisation)

    return PISCESPlankton(phytoplankton, sea_ice_concentration, convert(Union{Nothing, FT}, latitude),
                          map(x -> convert(FT, x), parameters)...)
end

function named(a::MixedQuotaAutotroph, name, grid)
    tracers = (C = Val(Symbol(name, :C)), Chl = Val(Symbol(name, :Chl)), Fe = Val(Symbol(name, :Fe)),
               Si = isnothing(a.silicification) ? nothing : Val(Symbol(name, :Si)))

    size = (current = CenterField(grid), next = CenterField(grid))
    set!(size.current, 1)
    set!(size.next, 1)

    silicification = isnothing(a.silicification) ? nothing : with_fields(a.silicification, grid)

    return MixedQuotaAutotroph(tracers, size, silicification, ntuple(n -> getfield(a, n + 3), fieldcount(MixedQuotaAutotroph) - 3)...)
end

Adapt.@adapt_structure PISCESPlankton

members(p::PISCESPlankton) = values(p.phytoplankton)

required_biogeochemical_tracers(p::PISCESPlankton) = member_tracer_names(members(p))

required_biogeochemical_auxiliary_fields(::PISCESPlankton) =
    (:PAR₁, :PAR₂, :PAR₃, :mixed_layer_mean_PAR₁, :mixed_layer_mean_PAR₂, :mixed_layer_mean_PAR₃,
     :mixed_layer_depth, :euphotic_depth, :day_length, :complexed_iron_fraction)

@inline component_tendency(i, j, k, grid, p::PISCESPlankton, val_name::Val, bgc::NPD{FT}, clock, fields, auxiliary_fields) where FT =
    community_tendency(i, j, k, grid, members(p), val_name, p, bgc, fields, auxiliary_fields, zero(FT))

# the production less the excretion; the mortality and grazing are not yet resolved
@inline member_tendency(i, j, k, grid, a::MixedQuotaAutotroph, ::Val{element}, p, bgc, fields, auxiliary_fields) where element =
    getproperty(growth(i, j, k, grid, a, bgc, fields, auxiliary_fields), element)

#####
##### What the other components provide
#####

@inline band_light(i, j, k, fields) = @inbounds (fields.PAR₁[i, j, k], fields.PAR₂[i, j, k], fields.PAR₃[i, j, k])

@inline mixed_layer_band_light(i, j, k, fields) =
    @inbounds (fields.mixed_layer_mean_PAR₁[i, j, k], fields.mixed_layer_mean_PAR₂[i, j, k], fields.mixed_layer_mean_PAR₃[i, j, k])

@inline mixed_layer_depth(i, j, fields) = @inbounds fields.mixed_layer_depth[i, j, 1]
@inline euphotic_depth(i, j, fields) = @inbounds fields.euphotic_depth[i, j, 1]
@inline day_length(i, j, fields) = @inbounds fields.day_length[i, j, 1]
@inline complexed_iron_fraction(i, j, k, fields) = @inbounds fields.complexed_iron_fraction[i, j, k]

@inline ice_free(rate, i, j, ::Nothing) = rate
@inline ice_free(rate, i, j, sea_ice_concentration::Number) = rate * (1 - sea_ice_concentration)
@inline ice_free(rate, i, j, sea_ice_concentration) = @inbounds rate * (1 - sea_ice_concentration[i, j, 1])

@inline latitude(i, j, k, grid, ::Nothing) = φnode(i, j, k, grid, Center(), Center(), Center())
@inline latitude(i, j, k, grid, φ) = φ

@inline absorbed(weights, light) = weights[1] * light[1] + weights[2] * light[2] + weights[3] * light[3]

@inline function depth_of_bottom(i, j, k, grid)
    surface = znode(i, j, size(grid, 3) + 1, grid, Center(), Center(), Face())

    return surface - znode(i, j, k, grid, Center(), Center(), Face())
end

#####
##### Growth
#####

@inline biomass(i, j, k, a::MixedQuotaAutotroph, fields) =
    @inbounds (C = getproperty(fields, tracer_name(a.tracers.C))[i, j, k],
               Chl = getproperty(fields, tracer_name(a.tracers.Chl))[i, j, k],
               Fe = getproperty(fields, tracer_name(a.tracers.Fe))[i, j, k],
               Si = silicon(i, j, k, a.tracers.Si, fields))

@inline silicon(i, j, k, ::Nothing, fields) = 0
@inline silicon(i, j, k, name, fields) = @inbounds getproperty(fields, tracer_name(name))[i, j, k]

@inline silicate_limitation(i, j, k, ::Nothing, fields, ε) = 1
@inline silicate_limitation(i, j, k, s::Silicification, fields, ε) =
    @inbounds fields.Si[i, j, k] / (fields.Si[i, j, k] + s.half_saturation[i, j, 1] + ε)

# p4zlim.F90:109-219
@inline function limitation(i, j, k, grid, a::MixedQuotaAutotroph, bgc, fields, auxiliary_fields)
    p = bgc.plankton
    ε, ε₀ = p.concentration_regularisation, p.regularisation
    B = biomass(i, j, k, a, fields)
    size = @inbounds a.size.current[i, j, k]

    @inbounds begin
        NO₃ = fields.NO₃[i, j, k]
        NH₄ = fields.NH₄[i, j, k]
        PO₄ = fields.PO₄[i, j, k]
        Fe  = fields.Fe[i, j, k]
    end

    N = preferential_nitrogen_limitation(NO₃, NH₄, size_scaled_half_saturation(a.nitrogen_half_saturation, size), ε₀)
    Lₙ = N.nitrate + N.ammonium
    Lₚ = PO₄ / (PO₄ + size_scaled_half_saturation(a.phosphate_half_saturation, size))
    quota = iron_quota_limitation(B.Fe, B.C, B.Chl, Lₙ, N.nitrate, a.optimal_iron_quota, ε)
    Lₛᵢ = silicate_limitation(i, j, k, a.silicification, fields, ε)

    plig = complexed_iron_fraction(i, j, k, fields)
    bioavailable_iron = (p.free_iron_preference * (1 - plig) + plig) * Fe

    others = min(Lₙ, Lₚ, quota.limitation)

    return (nitrate = N.nitrate, ammonium = N.ammonium, phosphate = Lₚ, iron_quota = quota.limitation, silicate = Lₛᵢ,
            total = min(others, Lₛᵢ), silicate_limited = Lₛᵢ < others,
            limiting_iron_quota = quota.minimum_quota + a.optimal_iron_quota,
            iron_uptake = iron_uptake_limitation(bioavailable_iron, size_scaled_half_saturation(a.iron_half_saturation, size)))
end

# p4zprod.F90:101,110-184: the maximum growth rate and the light limited growth rates, nothing where it is dark
@inline function light_limited_rates(i, j, k, grid, a::MixedQuotaAutotroph, bgc, fields, auxiliary_fields)
    p = bgc.plankton
    ε₀ = p.regularisation
    B = biomass(i, j, k, a, fields)
    T = @inbounds fields.T[i, j, k]

    μᵐᵃˣ = a.maximum_growth_rate * exp(p.temperature_sensitivity * T)

    light = band_light(i, j, k, fields)
    lit = light[1] + light[2] + light[3] > p.light_threshold

    hours = day_length(i, j, fields) / 3600
    f = day_length_factors(hours, euphotic_depth(i, j, fields), mixed_layer_depth(i, j, fields),
                           depth_of_bottom(i, j, k, grid), ε₀)

    PAR = absorbed(a.light_absorption, light)
    PARₘ = absorbed(a.light_absorption, mixed_layer_band_light(i, j, k, fields))

    μ = light_limited_growth(μᵐᵃˣ, a.initial_light_slope, a.reference_photosynthesis_rate, B.C, B.Chl, PAR, PARₘ, f,
                             p.concentration_regularisation)

    return (maximum = μᵐᵃˣ,
            production = ifelse(lit, μ.production, zero(μᵐᵃˣ)),
            chlorophyll = ifelse(lit, μ.chlorophyll, zero(μᵐᵃˣ)),
            αθ = μ.αθ, PARₘ, f, lit)
end

@inline silicon_uptake(i, j, k, grid, ::Nothing, args...) = 0

# p4zprod.F90:211-226,330
@inline function silicon_uptake(i, j, k, grid, s::Silicification, p, fields, B, L, μ)
    φ = latitude(i, j, k, grid, p.latitude)
    enhancement = ifelse(φ < s.southern_ocean_latitude, s.enhancement_factor, one(s.enhancement_factor))
    Si = @inbounds fields.Si[i, j, k]

    ratio = optimal_silicon_ratio(Si, B.Si, B.C, μ.production, μ.maximum, L.total, L.silicate_limited, enhancement,
                                  s.uptake_half_saturation, s.ratio_half_saturation, s.mean_ratio,
                                  p.concentration_regularisation, p.regularisation)

    return ifelse(μ.lit, μ.maximum * ratio * B.C, zero(ratio))
end

# p4zprod.F90:234-351: the growth of each of the autotroph's tracers (net of its excretion), its gross and new
# production and what it excretes
@inline function growth(i, j, k, grid, a::MixedQuotaAutotroph, bgc, fields, auxiliary_fields)
    p = bgc.plankton
    ε, ε₀ = p.concentration_regularisation, p.regularisation
    B = biomass(i, j, k, a, fields)
    L = limitation(i, j, k, grid, a, bgc, fields, auxiliary_fields)
    μ = light_limited_rates(i, j, k, grid, a, bgc, fields, auxiliary_fields)

    P = ice_free(μ.production, i, j, p.sea_ice_concentration) * L.total * B.C
    new = P * L.nitrate / (L.nitrate + L.ammonium + ε₀)

    chlorophyll = ifelse(μ.lit, chlorophyll_production(P, μ.chlorophyll, L.total, μ.αθ, μ.PARₘ, μ.f.chlorophyll,
                                                       a.minimum_chlorophyll_ratio, a.maximum_chlorophyll_ratio, ε₀ / 86400),
                         zero(P))

    iron = ifelse(μ.lit, iron_uptake(B.Fe, B.C, ice_free(μ.maximum, i, j, p.sea_ice_concentration), L.nitrate, L.ammonium,
                                     L.iron_uptake, L.limiting_iron_quota, a.maximum_iron_quota, ε, ε₀),
                  zero(P))

    e = a.excreted_fraction

    return (C = (1 - e) * P, Chl = (1 - e) * chlorophyll, Fe = (1 - e) * iron,
            Si = silicon_uptake(i, j, k, grid, a.silicification, p, fields, B, L, μ),
            gross = P, new = new, excreted = e * P)
end

#####
##### The cell size and silicate half saturation
#####

update_biogeochemical_state!(model, p::PISCESPlankton, npd::NPD) =
    update_pisces_plankton_state!(model, members(p), npd)

update_pisces_plankton_state!(model, ::Tuple{}, npd) = nothing

function update_pisces_plankton_state!(model, members::Tuple, npd)
    a = first(members)
    grid = model.grid
    arch = architecture(grid)

    update_silicate_half_saturation!(a.silicification, model)

    fields = Oceananigans.fields(model)

    launch!(arch, grid, :xyz, _update_size!, a, npd, grid, fields, fields)

    return update_pisces_plankton_state!(model, Base.tail(members), npd)
end

# p4zlim.F90:226-231, p4zprod.F90:254-256, p4zbio.F90:113-114
@kernel function _update_size!(a, bgc, grid, fields, auxiliary_fields)
    i, j, k = @index(Global, NTuple)

    @inbounds a.size.current[i, j, k] = a.size.next[i, j, k]

    B = biomass(i, j, k, a, fields)
    L = limitation(i, j, k, grid, a, bgc, fields, auxiliary_fields)
    μ = light_limited_rates(i, j, k, grid, a, bgc, fields, auxiliary_fields)

    s = size_from_biomass(B.C, a.size_threshold, a.maximum_size)
    grown = size_from_growth(s, L.total * μ.chlorophyll, μ.maximum, a.maximum_size, bgc.plankton.regularisation)

    @inbounds a.size.next[i, j, k] = max(1, ifelse(μ.lit, grown, s))
end

update_silicate_half_saturation!(::Nothing, model) = nothing

function update_silicate_half_saturation!(s::Silicification, model)
    grid = model.grid
    day_of_year = floor(Int, mod(model.clock.time, s.year_length) / day) + 1
    last_day = day_of_year == round(Int, s.year_length / day)

    launch!(architecture(grid), grid, :xy, _update_silicate_half_saturation!, s, grid, model.tracers, last_day)

    return nothing
end

# p4zint.F90:56-68
@kernel function _update_silicate_half_saturation!(s, grid, fields, last_day)
    i, j = @index(Global, NTuple)

    Si = @inbounds fields.Si[i, j, size(grid, 3)]
    Si² = Si * Si
    K = s.minimum_half_saturation * (1 + s.half_saturation_range * Si² / (s.memory_half_saturation^2 + Si²))

    @inbounds begin
        maximum = max(s.running_maximum_half_saturation[i, j, 1], K)
        s.half_saturation[i, j, 1] = ifelse(last_day, maximum, s.half_saturation[i, j, 1])
        s.running_maximum_half_saturation[i, j, 1] = ifelse(last_day, zero(maximum), maximum)
    end
end

#####
##### What the plankton give to and take from the rest of the model
#####

@inline total_growth(i, j, k, grid, p::PISCESPlankton, bgc, fields, auxiliary_fields) =
    summed(map(a -> growth(i, j, k, grid, a, bgc, fields, auxiliary_fields), members(p)))

@inline carbon_ratio(::PISCESPlankton, ::NPD{FT}) where FT = one(FT)
@inline nitrogen_ratio(p::PISCESPlankton, ::NPD) = p.nitrogen_ratio
@inline phosphate_ratio(p::PISCESPlankton, ::NPD) = p.phosphorus_ratio
@inline iron_ratio(::PISCESPlankton, ::NPD{FT}) where FT = zero(FT)

# the gross carbon fixation, from which the phosphate uptake and the primary production follow
@inline nutrient_uptake(i, j, k, grid, p::PISCESPlankton, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).gross

@inline nutrient_uptake(i, j, k, grid, ::Val{:NO₃}, p::PISCESPlankton, bgc, fields, auxiliary_fields) =
    p.nitrogen_ratio * total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).new

@inline function nutrient_uptake(i, j, k, grid, ::Val{:NH₄}, p::PISCESPlankton, bgc, fields, auxiliary_fields)
    production = total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields)

    return p.nitrogen_ratio * (production.gross - production.new)
end

@inline nutrient_uptake(i, j, k, grid, ::Val{:Fe}, p::PISCESPlankton, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).Fe

@inline nutrient_uptake(i, j, k, grid, ::Val{:Si}, p::PISCESPlankton, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).Si

@inline dissolved_waste(i, j, k, grid, p::PISCESPlankton, bgc, fields, auxiliary_fields) =
    total_growth(i, j, k, grid, p, bgc, fields, auxiliary_fields).excreted

@inline solid_waste(i, j, k, grid, ::PISCESPlankton, ::NPD{FT}, fields, auxiliary_fields) where FT = zero(FT)
@inline inorganic_waste(i, j, k, grid, ::PISCESPlankton, ::NPD{FT}, fields, auxiliary_fields) where FT = zero(FT)

@inline total_chlorophyll(i, j, k, grid, p::PISCESPlankton, fields) = sum(map(a -> biomass(i, j, k, a, fields).Chl, members(p)))

chlorophyll(p::PISCESPlankton, model) = KernelFunctionOperation{Center, Center, Center}(total_chlorophyll, model.grid, p, model.tracers)

#####
##### Show
#####

Base.summary(a::MixedQuotaAutotroph) = string("MixedQuotaAutotroph", isnothing(a.silicification) ? "" : " silicifying")
Base.summary(::Silicification) = "Silicification"
Base.summary(p::PISCESPlankton) = string("PISCESPlankton ", required_biogeochemical_tracers(p))

Base.show(io::IO, member::Union{MixedQuotaAutotroph, Silicification}) = print(io, summary(member))

Base.show(io::IO, p::PISCESPlankton) =
    print(io, summary(p), "\n", "└── Phytoplankton: ", join(map((name, a) -> string(name, " (", summary(a), ")"), keys(p.phytoplankton), values(p.phytoplankton)), ", "))
