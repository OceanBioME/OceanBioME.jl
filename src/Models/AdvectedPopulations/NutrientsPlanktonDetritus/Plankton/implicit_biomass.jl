"""
    MixedLayerAveragedLight(grid; buoyancy_difference = 2.87e-4)

PAR averaged over the mixed layer, which an [`ImplicitBiomassProductivity`](@ref) holding it as its
`mixed_layer_light` is limited by in place of each cell's own PAR, as in BLING [Galbraith2010](@cite).

The mixed layer is every cell from the surface down to the first whose buoyancy is `buoyancy_difference`
(m / s²) below the surface cell's. The default is a density 0.03 kg / m³ above the surface cell's.
Below the mixed layer the light is the cell's own PAR.
"""
struct MixedLayerAveragedLight{F, FT}
                  light :: F
    buoyancy_difference :: FT
end

MixedLayerAveragedLight(grid; buoyancy_difference = 2.87e-4) =
    MixedLayerAveragedLight(CenterField(grid), convert(eltype(grid), buoyancy_difference))

Adapt.adapt_structure(to, mixed_layer_light::MixedLayerAveragedLight) =
    MixedLayerAveragedLight(adapt(to, mixed_layer_light.light), mixed_layer_light.buoyancy_difference)

"""
    ImplicitBiomassProductivity([FT = Float64;] kwargs...)

An implicit plankton whose production is its growth rate times a biomass diagnosed from that growth rate, after
BLING [Galbraith2010](@cite). No planktonic biomass is tracked.

The growth rate is `μ = maximum_growth_rate × exp(temperature_coefficient × T) × L`, where `L` is the nutrient
and light limitation of [`ImplicitProductivity`](@ref), and the mortality rate is
`λ = mortality_rate × exp(temperature_coefficient × T)`. The biomass at which growth balances mortality is
`B = ((μ / λ)³ + μ / λ) × pivotal_biomass`, the sum of a large and a small size class, and `μ × B` is taken up.

Of the uptake, `φ = (small_particulate_fraction + large_particulate_fraction × (μ / λ)²) / (1 + (μ / λ)²) ×
exp(particulate_temperature_coefficient × T)` becomes solid waste, `dissolved_fraction_of_remainder` of the rest
becomes dissolved waste, and what is left returns straight to the inorganic nutrients.

It reads the temperature tracer `T` (°C), which the model must have and the biogeochemistry does not require.

Units: mmol P / m³
Tracers: none
Default limiting nutrients: N or NO₃, P, Fe

Keyword Arguments
=================

- `maximum_growth_rate`: growth rate at 0 °C when nutrients and light are saturating (1/s)
- `mortality_rate`: mortality rate at 0 °C (1/s)
- `temperature_coefficient`: exponential temperature dependence of growth and mortality (1/°C)
- `pivotal_biomass`: biomass at which the large and small size classes are equal (mmol P / m³)
- `light_half_saturation`: PAR at which the light limitation is one half (W / m²)
- `mixed_layer_light`: a [`MixedLayerAveragedLight`](@ref), or `nothing` for each cell's own PAR
- `small_particulate_fraction`: fraction of the small size class's uptake which becomes solid waste at 0 °C
- `large_particulate_fraction`: fraction of the large size class's uptake which becomes solid waste at 0 °C
- `particulate_temperature_coefficient`: exponential temperature dependence of the solid waste fraction (1/°C)
- `dissolved_fraction_of_remainder`: fraction of the uptake which is not solid waste that becomes dissolved waste
- `carbon_ratio`: mol C / mol P
- `nitrogen_ratio`: mol N / mol P
- `iron_ratio`: mol Fe / mol P, a number or an [`IronQuota`](@ref)
- `rain_ratio`: mol CaCO₃ / mol C, a number or a [`GrowthDependentRainRatio`](@ref)
- `nutrient_half_saturations`: named tuple of half saturations for the limiting nutrients (mmol / m³)
"""
struct ImplicitBiomassProductivity{FT, LN, TT, IR, RR, ML} <: AbstractImplicitProductivity{LN, IR, RR}
                    maximum_growth_rate :: FT
                         mortality_rate :: FT
                temperature_coefficient :: FT
                        pivotal_biomass :: FT
                  light_half_saturation :: FT
                      mixed_layer_light :: ML
             small_particulate_fraction :: FT
             large_particulate_fraction :: FT
    particulate_temperature_coefficient :: FT
        dissolved_fraction_of_remainder :: FT
                           carbon_ratio :: FT
                         nitrogen_ratio :: FT
                             iron_ratio :: IR
                             rain_ratio :: RR

              nutrient_half_saturations :: NamedTuple{LN, TT}
end

# the growth, mortality, biomass, particulate and dissolved parameters are the final values of Table 1 of Galbraith et al. (2010)
function ImplicitBiomassProductivity(FT = Float64;
                                     maximum_growth_rate = 1e-5,                   # 1/s
                                     mortality_rate = 0.19 / day,                  # 1/s
                                     temperature_coefficient = 0.063,              # 1/°C
                                     pivotal_biomass = 0.018,                      # mmol P / m³ (μmol P / kg in BLING)
                                     light_half_saturation = 25.0,                 # W / m²
                                     mixed_layer_light = nothing,
                                     small_particulate_fraction = 0.18,
                                     large_particulate_fraction = 1.0,
                                     particulate_temperature_coefficient = -0.032, # 1/°C
                                     dissolved_fraction_of_remainder = 0.1,
                                     carbon_ratio = 106.0,                         # mol C / mol P
                                     nitrogen_ratio = 16.0,                        # mol N / mol P
                                     iron_ratio = 4.68e-4,                         # mol Fe / mol P
                                     rain_ratio = 0.07,                            # mol CaCO₃ / mol C

                                     nutrient_half_saturations =
                                         (phosphate = 0.5,                         # mmol P / m³
                                          nitrate = 7.17,                          # mmol N / m³
                                          iron = 1e-4))                            # mmol Fe / m³

    limiting_nutrients = keys(nutrient_half_saturations)

    nutrient_half_saturations = NamedTuple{limiting_nutrients}(map(val->convert(FT, val), values(nutrient_half_saturations)))

    return ImplicitBiomassProductivity(convert(FT, maximum_growth_rate),
                                       convert(FT, mortality_rate),
                                       convert(FT, temperature_coefficient),
                                       convert(FT, pivotal_biomass),
                                       convert(FT, light_half_saturation),
                                       mixed_layer_light,
                                       convert(FT, small_particulate_fraction),
                                       convert(FT, large_particulate_fraction),
                                       convert(FT, particulate_temperature_coefficient),
                                       convert(FT, dissolved_fraction_of_remainder),
                                       convert(FT, carbon_ratio),
                                       convert(FT, nitrogen_ratio),
                                       convert_iron_ratio(FT, iron_ratio),
                                       convert_rain_ratio(FT, rain_ratio),
                                       nutrient_half_saturations)
end

Adapt.adapt_structure(to, ip::ImplicitBiomassProductivity) =
    ImplicitBiomassProductivity(ip.maximum_growth_rate,
                                ip.mortality_rate,
                                ip.temperature_coefficient,
                                ip.pivotal_biomass,
                                ip.light_half_saturation,
                                adapt(to, ip.mixed_layer_light),
                                ip.small_particulate_fraction,
                                ip.large_particulate_fraction,
                                ip.particulate_temperature_coefficient,
                                ip.dissolved_fraction_of_remainder,
                                ip.carbon_ratio,
                                ip.nitrogen_ratio,
                                adapt(to, ip.iron_ratio),
                                adapt(to, ip.rain_ratio),
                                ip.nutrient_half_saturations)

const MixedLayerLightProductivity = ImplicitBiomassProductivity{<:Any, <:Any, <:Any, <:Any, <:Any, <:MixedLayerAveragedLight}

@inline available_light(i, j, k, plankton::MixedLayerLightProductivity, auxiliary_fields) =
    @inbounds plankton.mixed_layer_light.light[i, j, k]

function update_biogeochemical_state!(model, plankton::MixedLayerLightProductivity, npd::NPD)
    grid = model.grid
    mixed_layer_light = plankton.mixed_layer_light
    PAR = biogeochemical_auxiliary_fields(model.biogeochemistry).PAR

    launch!(architecture(grid), grid, :xy, average_mixed_layer_light!, mixed_layer_light.light, grid, PAR,
            model.buoyancy.formulation, model.tracers, mixed_layer_light.buoyancy_difference)

    return nothing
end

@kernel function average_mixed_layer_light!(light, grid, PAR, buoyancy, tracers, Δb)
    i, j = @index(Global, NTuple)

    Nz = size(grid, 3)
    b₀ = buoyancy_perturbationᶜᶜᶜ(i, j, Nz, grid, buoyancy, tracers)

    mixed = true
    kₘ = Nz + 1 # the lowest cell of the mixed layer
    h = zero(grid)
    ∫PAR = zero(grid)

    # every cell, so the kernel is branch-free on GPU
    @inbounds for k in Nz:-1:1
        b = buoyancy_perturbationᶜᶜᶜ(i, j, k, grid, buoyancy, tracers)
        mixed = mixed & !inactive_cell(i, j, k, grid) & (b₀ - b < Δb)

        Δz = Δzᶜᶜᶜ(i, j, k, grid)

        kₘ = ifelse(mixed, k, kₘ)
        h += mixed * Δz
        ∫PAR += mixed * PAR[i, j, k] * Δz
    end

    @inbounds for k in 1:Nz
        light[i, j, k] = ifelse(k < kₘ, PAR[i, j, k], ∫PAR / h)
    end
end

# μ / λ, in which the temperature dependence cancels; zero where a nutrient is negative, as the uptake is even in it
@inline growth_mortality_ratio(i, j, k, grid, plankton::ImplicitBiomassProductivity, bgc, fields, auxiliary_fields) =
    plankton.maximum_growth_rate / plankton.mortality_rate *
    clamp(growth_limitation(i, j, k, grid, plankton, bgc, fields, auxiliary_fields), 0, 1)

# Eq. 11 of Galbraith et al. (2010)
@inline function community_productivity(i, j, k, grid, plankton::ImplicitBiomassProductivity, bgc, fields, auxiliary_fields)
    λ₀ = plankton.mortality_rate
    P★ = plankton.pivotal_biomass

    T = @inbounds fields.T[i, j, k]

    μλ⁻¹ = growth_mortality_ratio(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)
    μ = μλ⁻¹ * λ₀ * exp(plankton.temperature_coefficient * T)

    return (μλ⁻¹^3 + μλ⁻¹) * μ * P★
end

# the large size class's share of the biomass is Eq. 13 of Galbraith et al. (2010), the temperature dependence `frac_pop` of GFDL's generic_BLING.F90
@inline function particulate_fraction(i, j, k, grid, plankton::ImplicitBiomassProductivity, bgc, fields, auxiliary_fields)
    φˢ = plankton.small_particulate_fraction
    φᴸ = plankton.large_particulate_fraction
    κ  = plankton.particulate_temperature_coefficient

    T = @inbounds fields.T[i, j, k]

    μλ⁻¹ = growth_mortality_ratio(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

    return (φˢ + φᴸ * μλ⁻¹^2) / (1 + μλ⁻¹^2) * exp(κ * T)
end

@inline solid_waste(i, j, k, grid, plankton::ImplicitBiomassProductivity, bgc, fields, auxiliary_fields) =
    particulate_fraction(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) *
    community_productivity(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

@inline dissolved_waste(i, j, k, grid, plankton::ImplicitBiomassProductivity, bgc, fields, auxiliary_fields) =
    plankton.dissolved_fraction_of_remainder *
    (1 - particulate_fraction(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)) *
    community_productivity(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

@inline inorganic_waste(i, j, k, grid, plankton::ImplicitBiomassProductivity, bgc, fields, auxiliary_fields) =
    (1 - plankton.dissolved_fraction_of_remainder) *
    (1 - particulate_fraction(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)) *
    community_productivity(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

Base.summary(::ImplicitBiomassProductivity) = string("ImplicitBiomassProductivity")

function Base.show(io::IO, ip::ImplicitBiomassProductivity)
    msg = summary(ip) * "\n"
    msg *= "├── Growth (≤ $(round(ip.maximum_growth_rate * day, digits = 2)) / day at 0 °C) of a diagnosed biomass, straight to waste\n"
    msg *= "├── C:N:P:Fe = $(ip.carbon_ratio):$(ip.nitrogen_ratio):1:$(iron_ratio_summary(ip.iron_ratio))\n"
    msg *= "└── Limiting nutrients: $(limiting_nutrients(ip))"

    print(io, msg)

    return nothing
end
