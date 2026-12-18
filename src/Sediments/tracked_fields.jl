using Oceananigans.Advection: _advective_tracer_flux_z, FluxFormAdvection, BoundsPreservingWENO,
                              bounds_preserving_limiter, _biased_interpolate_zᵃᵃᶠ, LeftBias, RightBias,
                              upwind_biased_product
using Oceananigans.Architectures: architecture
using Oceananigans.Biogeochemistry: biogeochemical_drift_velocity
using Oceananigans.Models: total_velocities, AbstractModel
using Oceananigans.Operators: Azᶜᶜᶠ
using Oceananigans.Utils: launch!

"""
    implicit_floor_fluxes(biogeochemistry)

Return a `NamedTuple` of the fluxes of the implicitly sinking classes of `biogeochemistry` out of the bottom of each
column (positive downward, per m² per s). A sediment adds a flux named for a tracer to that tracer's sinking flux.
"""
implicit_floor_fluxes(biogeochemistry) = NamedTuple()

function update_tracked_fields!(sediment, model)
    grid = model.grid
    arch = architecture(grid)
    model_fields = fields(model)

    bottom_indices = sediment.bottom_indices

    # tracked tracers
    field_names = required_tracers(sediment)

    for field_name in field_names
        source = model_fields[field_name]
        destination = sediment.tracked_fields[field_name]

        launch!(arch, grid, :xy, copy_to_sediment!, source, destination, bottom_indices)
    end

    # tracked fluxes
    field_names = sinking_fluxes(sediment)
    floor_fluxes = implicit_floor_fluxes(model.biogeochemistry.underlying_biogeochemistry)

    for field_name in field_names
        destination = sediment.tracked_fields[field_name]

        if haskey(model_fields, field_name)
            source = model_fields[field_name]
            advection = vertical_advection_scheme(model, field_name)
            w = biogeochemical_drift_velocity(model.biogeochemistry, Val(field_name)).w
            launch!(arch, grid, :xy, compute_sinking_flux!, destination, source, advection, w, bottom_indices, grid)
        else
            fill!(destination, 0)
        end

        floor_flux = get(floor_fluxes, field_name, nothing)

        if !isnothing(floor_flux)
            destination .= destination .+ floor_flux
        end
    end

    return nothing
end

# tracer fields

@kernel function copy_to_sediment!(source, destination, bottom_indices)
    i, j = @index(Global, NTuple)

    @inbounds begin
        k = bottom_indices[i, j, 1]

        destination[i, j, 1] = source[i, j, k]
    end
end

# fluxes

@inline vertical_advection_scheme(advection, name) = advection
@inline vertical_advection_scheme(advection::FluxFormAdvection, name) = advection.z
@inline vertical_advection_scheme(advection::NamedTuple, name) = advection[name]
@inline vertical_advection_scheme(model::AbstractModel, name) = vertical_advection_scheme(model.advection, name)

@inline sinking_flux(i, j, k, grid, advection, w, C) =
    - _advective_tracer_flux_z(i, j, k, grid, advection, w, C) / Azᶜᶜᶠ(i, j, k, grid)

# the reconstructions either side of the face are rescaled by the limiter of the cell they belong to
@inline function sinking_flux(i, j, k, grid, advection::BoundsPreservingWENO, w, C)
    θᴸ = bounds_preserving_limiter(i, j, k-1, grid, advection, C)
    θᴿ = bounds_preserving_limiter(i, j, k,   grid, advection, C)

    Cᴸ = @inbounds θᴸ * (_biased_interpolate_zᵃᵃᶠ(i, j, k, grid, advection, LeftBias,  C) - C[i, j, k-1]) + C[i, j, k-1]
    Cᴿ = @inbounds θᴿ * (_biased_interpolate_zᵃᵃᶠ(i, j, k, grid, advection, RightBias, C) - C[i, j, k])   + C[i, j, k]

    return @inbounds - upwind_biased_product(w[i, j, k], Cᴸ, Cᴿ)
end

@kernel function compute_sinking_flux!(destination, source, advection, w, bottom_indices, grid)
    i, j = @index(Global, NTuple)

    @inbounds begin
        k = bottom_indices[i, j, 1]

        destination[i, j, 1] = sinking_flux(i, j, k, grid, advection, w, source)
    end
end
