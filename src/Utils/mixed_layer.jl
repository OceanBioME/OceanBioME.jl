using Adapt
using KernelAbstractions: @kernel, @index
using Oceananigans.Architectures: architecture
using Oceananigans.BoundaryConditions: getbc
using Oceananigans.BuoyancyFormulations: buoyancy_perturbationᶜᶜᶜ
using Oceananigans.Fields: CenterField, Field
using Oceananigans.Grids: Center, Face, znode, inactive_cell
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans.Utils: launch!

"""
    MixedLayerProperties(grid; depth = nothing, buoyancy_difference = 2.87e-4, averaged_fields = (:PAR,),
                         maximum_averaging_depth = Inf, mixed_layer_shear_rate = 1, deep_shear_rate = 0.01)

The mixed layer of each water column (an [`AbstractColumnProperty`](@ref)): its depth (m, positive downwards), the
means over it of the tracers or auxiliary fields named in `averaged_fields`, and a shear rate which is lower below it.

A cell is in the mixed layer when its bottom face is at or above the mixed layer depth, so cells are never split. The
depth is the bottom of the cells from the surface down whose buoyancy is less than `buoyancy_difference` (m/s²) below
the surface cell's (by default a density 0.03 kg/m³ above it), or is prescribed by `depth`.

In cells in the mixed layer and above `maximum_averaging_depth` the mean of a field is its thickness weighted mean over
those cells, and elsewhere the cell's own value. The shear rate is `mixed_layer_shear_rate` in the mixed layer and in
the top cell, and `deep_shear_rate` below. These are the definitions of PISCES (NEMO 4.2) for its mixed layer depth
`hmld`, its light averaged over the mixed layer (`p4zopt.F90:259-292`) and its shear rate `xdiss` (`p4zbio.F90:74-76`).

Keyword Arguments
=================

- `depth`: `nothing` to diagnose the depth from the buoyancy, or the depth (m), a number, a two dimensional `Field`, a
  `FieldTimeSeries`, or anything `getbc` accepts, evaluated at each update
- `buoyancy_difference`: the buoyancy below the surface cell's at which the mixed layer ends (m/s²)
- `averaged_fields`: the names of the tracers or auxiliary fields to average over the mixed layer
- `maximum_averaging_depth`: the depth (m) below which the averaged fields are taken to vanish, such as the depth where
  light becomes negligible; cells whose top face is at or below it keep their own value. PISCES averages its light
  down to its last lit level (`nksr`), the level holding the depth where 33 W/m² of its faintest band would fall to
  10⁻¹⁵ W/m², about 2350 m
- `mixed_layer_shear_rate`, `deep_shear_rate`: the shear rate in and below the mixed layer, relative to a reference
  rate (dimensionless)

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = 10, z = (-100, 0), topology = (Flat, Flat, Bounded));

julia> MixedLayerProperties(grid)
MixedLayerProperties where the buoyancy is within 0.000287 m/s² of the surface, averaging (:PAR,)

julia> MixedLayerProperties(grid; depth = 20, averaged_fields = (:PAR₁, :PAR₂, :PAR₃))
MixedLayerProperties with a prescribed depth, averaging (:PAR₁, :PAR₂, :PAR₃)
```
"""
struct MixedLayerProperties{D, H, M, FT, C} <: AbstractColumnProperty
                      depth :: D
          mixed_layer_depth :: H
          mixed_layer_means :: M
        buoyancy_difference :: FT # m/s²
    maximum_averaging_depth :: FT # m
     mixed_layer_shear_rate :: FT
            deep_shear_rate :: FT
                computed_at :: C
end

function MixedLayerProperties(grid; depth = nothing,
                                    buoyancy_difference = 2.87e-4, # m/s²
                                    averaged_fields = (:PAR,),
                                    maximum_averaging_depth = Inf, # m
                                    mixed_layer_shear_rate = 1,
                                    deep_shear_rate = 0.01)
    FT = eltype(grid)

    mixed_layer_depth = Field{Center, Center, Nothing}(grid)
    mixed_layer_means = NamedTuple{averaged_fields}(map(_ -> CenterField(grid), averaged_fields))

    parameters = map(x -> convert(FT, x), (buoyancy_difference, maximum_averaging_depth, mixed_layer_shear_rate, deep_shear_rate))

    return MixedLayerProperties(depth, mixed_layer_depth, mixed_layer_means, parameters..., Ref(-1))
end

Adapt.adapt_structure(to, mixed_layer::MixedLayerProperties) =
    MixedLayerProperties(nothing,
                         adapt(to, mixed_layer.mixed_layer_depth),
                         adapt(to, mixed_layer.mixed_layer_means),
                         mixed_layer.buoyancy_difference,
                         mixed_layer.maximum_averaging_depth,
                         mixed_layer.mixed_layer_shear_rate,
                         mixed_layer.deep_shear_rate,
                         nothing)

#####
##### What the components read
#####

@inline mixed_layer_depth(i, j, mixed_layer::MixedLayerProperties) = @inbounds mixed_layer.mixed_layer_depth[i, j, 1]
@inline mixed_layer_depth(i, j, depth::Number) = depth

@inline mixed_layer_mean(i, j, k, mixed_layer::MixedLayerProperties, ::Val{name}) where name =
    @inbounds getproperty(mixed_layer.mixed_layer_means, name)[i, j, k]

# p4zbio.F90:74-76 starts the loop at the second level, so the top cell is always mixed
@inline shear_rate(i, j, k, grid, mixed_layer::MixedLayerProperties) =
    ifelse(in_mixed_layer(i, j, k, grid, mixed_layer.mixed_layer_depth) | (k == size(grid, 3)),
           mixed_layer.mixed_layer_shear_rate, mixed_layer.deep_shear_rate)

@inline function in_mixed_layer(i, j, k, grid, mixed_layer_depth)
    surface = znode(i, j, size(grid, 3) + 1, grid, Center(), Center(), Face())
    bottom_face = znode(i, j, k, grid, Center(), Center(), Face())

    return @inbounds surface - bottom_face <= mixed_layer_depth[i, j, 1]
end

@inline function averaged_over_mixed_layer(i, j, k, grid, mixed_layer_depth, maximum_averaging_depth)
    surface = znode(i, j, size(grid, 3) + 1, grid, Center(), Center(), Face())
    top_face = znode(i, j, k + 1, grid, Center(), Center(), Face())

    return in_mixed_layer(i, j, k, grid, mixed_layer_depth) & (surface - top_face < maximum_averaging_depth)
end

#####
##### The update
#####

function update_biogeochemical_state!(model, mixed_layer::MixedLayerProperties)
    grid = model.grid
    arch = architecture(grid)
    depth = mixed_layer.mixed_layer_depth

    compute_mixed_layer_depth!(depth, mixed_layer.depth, mixed_layer.buoyancy_difference, model)

    fields = column_property_sources(model)

    for (name, mean) in pairs(mixed_layer.mixed_layer_means)
        launch!(arch, grid, :xy, average_over_mixed_layer!, mean, grid, fields[name], depth, mixed_layer.maximum_averaging_depth)
    end

    return nothing
end

compute_mixed_layer_depth!(depth, ::Nothing, buoyancy_difference, model) =
    launch!(architecture(model.grid), model.grid, :xy, diagnose_mixed_layer_depth!, depth, model.grid,
            model.buoyancy.formulation, model.tracers, buoyancy_difference)

compute_mixed_layer_depth!(depth, prescribed, buoyancy_difference, model) =
    launch!(architecture(model.grid), model.grid, :xy, evaluate_mixed_layer_depth!, depth, model.grid,
            prescribed, model.clock, model.tracers)

@kernel function diagnose_mixed_layer_depth!(depth, grid, buoyancy, tracers, Δb)
    i, j = @index(Global, NTuple)

    Nz = size(grid, 3)
    surface = znode(i, j, Nz + 1, grid, Center(), Center(), Face())
    b₀ = buoyancy_perturbationᶜᶜᶜ(i, j, Nz, grid, buoyancy, tracers)

    mixed = true
    h = zero(grid)

    # every cell, so the kernel is branch-free on GPU
    for k in Nz:-1:1
        b = buoyancy_perturbationᶜᶜᶜ(i, j, k, grid, buoyancy, tracers)
        mixed = mixed & !inactive_cell(i, j, k, grid) & (b₀ - b < Δb)
        h = ifelse(mixed, surface - znode(i, j, k, grid, Center(), Center(), Face()), h)
    end

    @inbounds depth[i, j, 1] = h
end

@kernel function evaluate_mixed_layer_depth!(depth, grid, prescribed, clock, fields)
    i, j = @index(Global, NTuple)

    @inbounds depth[i, j, 1] = getbc(prescribed, i, j, grid, clock, fields)
end

# p4zopt.F90:259-292
@kernel function average_over_mixed_layer!(mean, grid, C, mixed_layer_depth, maximum_averaging_depth)
    i, j = @index(Global, NTuple)

    Nz = size(grid, 3)

    ∫C = zero(grid)
    h = zero(grid)

    @inbounds for k in 1:Nz
        averaged = averaged_over_mixed_layer(i, j, k, grid, mixed_layer_depth, maximum_averaging_depth)
        Δz = Δzᶜᶜᶜ(i, j, k, grid)

        ∫C += averaged * C[i, j, k] * Δz
        h += averaged * Δz
    end

    @inbounds for k in 1:Nz
        averaged = averaged_over_mixed_layer(i, j, k, grid, mixed_layer_depth, maximum_averaging_depth)
        mean[i, j, k] = ifelse(averaged, ∫C / h, C[i, j, k])
    end
end

function Base.summary(mixed_layer::MixedLayerProperties)
    depth = isnothing(mixed_layer.depth) ? "where the buoyancy is within $(mixed_layer.buoyancy_difference) m/s² of the surface" :
                                           "with a prescribed depth"

    return string("MixedLayerProperties ", depth, ", averaging ", keys(mixed_layer.mixed_layer_means))
end

Base.show(io::IO, mixed_layer::MixedLayerProperties) = print(io, summary(mixed_layer))
