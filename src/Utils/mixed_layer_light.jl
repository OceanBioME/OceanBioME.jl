using Adapt
using KernelAbstractions: @kernel, @index
using Oceananigans.Architectures: architecture
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.BuoyancyFormulations: buoyancy_perturbationᶜᶜᶜ
using Oceananigans.Fields: CenterField
using Oceananigans.Grids: inactive_cell
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans.Utils: launch!

import Oceananigans.Biogeochemistry: update_biogeochemical_state!

"""
    MixedLayerAveragedLight(grid; buoyancy_difference = 2.87e-4)

PAR averaged over the mixed layer, as BLING's [Galbraith2010](@cite), for a plankton to be limited by
in place of each cell's own PAR.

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

function update_biogeochemical_state!(model, mixed_layer_light::MixedLayerAveragedLight)
    grid = model.grid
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
