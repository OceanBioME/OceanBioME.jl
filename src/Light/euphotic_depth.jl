using Oceananigans.Grids: inactive_cell
using OceanBioME: AbstractColumnProperty, column_property_sources

"""
    EuphoticDepth(grid; light_fraction = nothing, light_level = nothing, maximum_depth = 300)

The euphotic depth (m, positive downwards) of each water column (an [`AbstractColumnProperty`](@ref)).

It is the depth of the bottom face of the deepest cell whose `PAR` is at least the threshold, and at
least the depth of the bottom face of the top cell, capped at `maximum_depth`, as PISCES's `p4zopt.F90`
(NEMO 4.2) defines `heup` and `heup_01`. Give one of `light_fraction`, for a threshold relative to the
surface light (which needs the `PAR_interface` auxiliary field of the light attenuation), or
`light_level`, for a fixed threshold.

Keyword Arguments
=================

- `light_fraction`: the threshold as a fraction of the light at the surface (dimensionless)
- `light_level`: the threshold light (W/m²)
- `maximum_depth`: the deepest the euphotic depth can be (m)

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = 10, z = (-100, 0), topology = (Flat, Flat, Bounded));

julia> EuphoticDepth(grid; light_level = 0.1)
EuphoticDepth where PAR ≥ 0.1 W/m²
```
"""
struct EuphoticDepth{D, LF, LL, FT, C} <: AbstractColumnProperty
             depth :: D
    light_fraction :: LF
       light_level :: LL
     maximum_depth :: FT # m
       computed_at :: C
end

function EuphoticDepth(grid; light_fraction = nothing, light_level = nothing, maximum_depth = 300)
    FT = eltype(grid)

    depth = Field{Center, Center, Nothing}(grid)
    fraction = isnothing(light_fraction) ? nothing : convert(FT, light_fraction)
    level = isnothing(light_level) ? nothing : convert(FT, light_level)

    return EuphoticDepth(depth, fraction, level, convert(FT, maximum_depth), Ref(-1))
end

Adapt.adapt_structure(to, euphotic_depth::EuphoticDepth) =
    EuphoticDepth(adapt(to, euphotic_depth.depth),
                  euphotic_depth.light_fraction,
                  euphotic_depth.light_level,
                  euphotic_depth.maximum_depth,
                  nothing)

@inline euphotic_depth(i, j, euphotic_depth::EuphoticDepth) = @inbounds euphotic_depth.depth[i, j, 1]
@inline euphotic_depth(i, j, depth::Number) = depth

function update_biogeochemical_state!(model, euphotic_depth::EuphoticDepth)
    grid = model.grid
    light = column_property_sources(model)

    launch!(architecture(grid), grid, :xy, find_euphotic_depth!, euphotic_depth.depth, grid, light.PAR,
            get(light, :PAR_interface, nothing), euphotic_depth.light_fraction, euphotic_depth.light_level,
            euphotic_depth.maximum_depth)

    return nothing
end

@inline euphotic_light_threshold(i, j, grid, PAR_interface, light_fraction, ::Nothing) =
    @inbounds light_fraction * PAR_interface[i, j, size(grid, 3) + 1]

@inline euphotic_light_threshold(i, j, grid, PAR_interface, ::Nothing, light_level) = light_level

# p4zopt.F90:233-255; the last (deepest) lit cell sets the depth
@kernel function find_euphotic_depth!(euphotic_depth, grid, PAR, PAR_interface, light_fraction, light_level, maximum_depth)
    i, j = @index(Global, NTuple)

    Nz = size(grid, 3)

    threshold = euphotic_light_threshold(i, j, grid, PAR_interface, light_fraction, light_level)
    surface = znode(i, j, Nz + 1, grid, Center(), Center(), Face())

    depth = surface - znode(i, j, Nz, grid, Center(), Center(), Face())

    @inbounds for k in Nz-1:-1:1
        lit = !inactive_cell(i, j, k, grid) & (PAR[i, j, k] >= threshold)
        depth = ifelse(lit, surface - znode(i, j, k, grid, Center(), Center(), Face()), depth)
    end

    @inbounds euphotic_depth[i, j, 1] = min(maximum_depth, depth)
end

Base.summary(::EuphoticDepth) = "EuphoticDepth"

function Base.show(io::IO, euphotic_depth::EuphoticDepth)
    fraction = euphotic_depth.light_fraction
    threshold = isnothing(fraction) ? "$(euphotic_depth.light_level) W/m²" : "$fraction × surface PAR"

    return print(io, summary(euphotic_depth), " where PAR ≥ ", threshold)
end
