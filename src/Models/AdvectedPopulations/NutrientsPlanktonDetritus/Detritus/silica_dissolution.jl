# NEMO 4.2's silicate at saturation (mmol Si/m³) at the temperature `T` (°C, p4zche.F90:416)
@inline function equilibrium_silicate_concentration(i, j, k, grid, bgc, fields, auxiliary_fields)
    T = @inbounds fields.T[i, j, k]
    FT = typeof(T)

    return 10^(convert(FT, 6.44) - 968 / (T + convert(FT, 273.15)))
end

"""
    SilicaDissolution(grid; labile_rate = 0.03 / day,
                            refractory_rate = 0.003 / day,
                            labile_fraction = 0.5,
                            equilibrium_silicate = equilibrium_silicate_concentration,
                            mixed_layer = 0,
                            euphotic_depth = 0,
                            minimum_undersaturation = eps() / 2,
                            concentration_regularisation = 1e6 * eps() / 2)

The dissolution into the nutrients' silicate `Si` of the biogenic silica a [`DissolvedParticulate`](@ref) carries (its
`biogenic_silica`), given as its `silica_dissolution`, as PISCES's (`p4zrem.F90:201-230`, NEMO 4.2, after Ridgwell et
al. 2002). The biogenic silica dissolves at

    (labile_rate × f + refractory_rate × (1 - f)) × ν,

where `f` is the fraction of the biogenic silica which is labile and

    ν = 0.225 (1 + T / 15) s + 0.775 (1 + T / 400)³⁷ s⁹·²⁵

with the temperature `T` (°C) and the undersaturation `s = max(minimum_undersaturation, (Siₑ - Si) / (Siₑ + ε))` of the
silicate, where `Siₑ` is the `equilibrium_silicate` (mmol Si/m³: a number, a field, or a function called as
`Siₑ(i, j, k, grid, bgc, fields, auxiliary_fields)`; by default PISCES's of the temperature) and `ε` the
`concentration_regularisation`.

Above the deepest of the depths of the `mixed_layer` and the `euphotic_depth`, `D`, the labile fraction is
`labile_fraction`. Below, the labile silica dissolves faster than the refractory as the particles sink at the speed of
the class which carries them, so in a steady state the ratio of labile to refractory silica falls by
`exp(-(labile_rate - refractory_rate) × ν × Δz / w)` through each cell of thickness `Δz`, where `w` is the sinking
speed at its bottom face, and `f` is that of the ratio at the middle of the cell. The dissolution rate is computed
down each column each time the detritus' state is updated, after its sinking speeds.

Keyword Arguments
=================

- `labile_rate`, `refractory_rate`: 1/s (PISCES's `xsiremlab` and `xsirem` per day)
- `labile_fraction`: above `D` (`xsilab`)
- `equilibrium_silicate`: mmol Si/m³
- `mixed_layer`: a [`MixedLayerProperties`](@ref OceanBioME.MixedLayerProperties), or the mixed layer depth (m)
- `euphotic_depth`: an [`EuphoticDepth`](@ref OceanBioME.Light.EuphoticDepth), or the euphotic depth (m)
- `minimum_undersaturation`: the least undersaturation (PISCES's `rtrn`)
- `concentration_regularisation`: added to the silicate at saturation which divides (mmol Si/m³; PISCES's `rtrn` mol/L)
"""
struct SilicaDissolution{FT, E, M, D, R}
                 labile_rate :: FT # 1/s
             refractory_rate :: FT # 1/s
             labile_fraction :: FT
        equilibrium_silicate :: E  # mmol Si/m³
                 mixed_layer :: M
              euphotic_depth :: D
     minimum_undersaturation :: FT
concentration_regularisation :: FT # mmol Si/m³
                        rate :: R  # 1/s
end

function SilicaDissolution(grid::AbstractGrid{FT}; labile_rate = 0.03 / day,                    # 1/s (xsiremlab)
                                                   refractory_rate = 0.003 / day,               # 1/s (xsirem)
                                                   labile_fraction = 0.5,                       # (xsilab)
                                                   equilibrium_silicate = equilibrium_silicate_concentration, # mmol Si/m³
                                                   mixed_layer = 0,                             # m
                                                   euphotic_depth = 0,                          # m
                                                   minimum_undersaturation = eps() / 2,         # (rtrn)
                                                   concentration_regularisation = 1e6 * eps() / 2) where FT # mmol Si/m³ (rtrn)

    return SilicaDissolution(convert(FT, labile_rate), convert(FT, refractory_rate), convert(FT, labile_fraction),
                             convert_parameter(FT, equilibrium_silicate), convert_parameter(FT, mixed_layer),
                             convert_parameter(FT, euphotic_depth), convert(FT, minimum_undersaturation),
                             convert(FT, concentration_regularisation), CenterField(grid))
end

Adapt.@adapt_structure SilicaDissolution

OceanBioME.update_column_properties!(model, d::SilicaDissolution) = update_column_properties!(model, (d.mixed_layer, d.euphotic_depth))

# ν, the dependence of the dissolution on the temperature and the undersaturation (p4zrem.F90:207-209)
@inline function silica_dissolution_factor(i, j, k, grid, d::SilicaDissolution, bgc, fields, auxiliary_fields)
    T  = @inbounds fields.T[i, j, k]
    Si = @inbounds fields.Si[i, j, k]
    Siₑ = local_value(d.equilibrium_silicate, i, j, k, grid, bgc, fields, auxiliary_fields)
    FT = typeof(T)

    s = max(d.minimum_undersaturation, (Siₑ - Si) / (Siₑ + d.concentration_regularisation))

    return convert(FT, 0.225) * (1 + T / 15) * s + convert(FT, 0.775) * (1 + T / 400)^37 * s^convert(FT, 9.25)
end

# p4zrem.F90:203-226, down each column from the surface
@kernel function _compute_silica_dissolution!(d, w, grid, bgc, fields, Nz)
    i, j = @index(Global, NTuple)

    D = max(mixed_layer_depth(i, j, d.mixed_layer), euphotic_depth(i, j, d.euphotic_depth))
    f₀ = d.labile_fraction
    ratio = f₀ / (1 - f₀) # of the labile to the refractory silica

    for k in Nz:-1:1
        depth = - znode(i, j, k, grid, Center(), Center(), Center())
        ν = silica_dissolution_factor(i, j, k, grid, d, bgc, fields, fields)

        half_cell = exp(-(d.labile_rate - d.refractory_rate) * ν * Δzᶜᶜᶜ(i, j, k, grid) / (2 * @inbounds(-w[i, j, k])))
        below = depth >= D

        middle = ifelse(below, ratio * half_cell, ratio)
        ratio = ifelse(below, middle * half_cell, ratio)
        f = ifelse(below, middle / (1 + middle), f₀)

        @inbounds d.rate[i, j, k] = (d.labile_rate * f + d.refractory_rate * (1 - f)) * ν
    end
end

compute_silica_dissolution!(model, ::Nothing, detritus, npd) = nothing

function compute_silica_dissolution!(model, d::SilicaDissolution, detritus, npd)
    grid = model.grid
    w = component_drift_velocity(detritus, first(only(detritus.biogenic_silica)), nothing).w

    launch!(architecture(grid), grid, :xy, _compute_silica_dissolution!, d, w, grid, npd, fields(model), size(grid, 3))

    return nothing
end

# the biogenic silica dissolved (mmol Si m⁻³ s⁻¹)
@inline silica_dissolution(i, j, k, grid, detritus::DissolvedParticulate, bgc, fields, auxiliary_fields) =
    silica_dissolution(i, j, k, grid, detritus.silica_dissolution, detritus, bgc, fields, auxiliary_fields)

@inline silica_dissolution(i, j, k, grid, ::Nothing, detritus, bgc, fields, auxiliary_fields) = zero(grid)

@inline silica_dissolution(i, j, k, grid, d::SilicaDissolution, detritus, bgc, fields, auxiliary_fields) =
    @inbounds d.rate[i, j, k] * biogenic_silica_concentration(i, j, k, grid, detritus, bgc, fields, auxiliary_fields)

const SilicaDissolvingDissolvedParticulate = DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any,
                                                                  <:Any, <:Any, <:Any, <:Any, <:SilicaDissolution}

# the silicon remineralised with the organic matter at the plankton's ratio and the biogenic silica dissolved
@inline inorganic_silicon_waste(i, j, k, grid, detritus::SilicaDissolvingDissolvedParticulate, bgc, fields, auxiliary_fields) =
    silicon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) * inorganic_waste(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) +
    silica_dissolution(i, j, k, grid, detritus, bgc, fields, auxiliary_fields)

Base.summary(::SilicaDissolution) = "SilicaDissolution"
