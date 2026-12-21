using Oceananigans: fields
using Oceananigans.Fields: Field, CenterField
using Oceananigans.Grids: Center, Face, znode, AbstractGrid
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans.Architectures: architecture
using Oceananigans.Utils: launch!
using KernelAbstractions: @kernel, @index

using Adapt

"""
    ExplicitSinking(sinking_speeds)

Sinking handled by the tracer advection scheme via `biogeochemical_drift_velocity`.
`sinking_speeds` holds the drift velocities (m/s): a `NamedTuple` `(u, v, w)` of velocity fields for a
single sinking tracer, or a `NamedTuple` of these by tracer name for several.
"""
struct ExplicitSinking{SS}
    sinking_speeds :: SS
end

Adapt.adapt_structure(to, s::ExplicitSinking) =
    ExplicitSinking(Adapt.adapt(to, s.sinking_speeds))

"""
    ImplicitSinking(grid, dissolution_length;
                    tracer_names = keys(dissolution_length),
                    open_bottom = true,
                    store_flux = false)

Sinking of particle classes which are not tracers: the production `Π` of each class is carried down its
column and remineralised over the dissolution length `ℓ`. The flux leaving the bottom of a cell of
thickness `Δz` is

    F = Fᵢₙ exp(-Δz / ℓ) + Π ℓ (1 - exp(-Δz / ℓ)),

where `Fᵢₙ` is the flux entering through its top: the solution of `dF/dz = Π - F / ℓ` down a cell in which
`Π` and `ℓ` are uniform. The cell's remineralisation, `Π + (Fᵢₙ - F) / Δz`, is stored in the
`remineralisation` field of the class.

`dissolution_length` (m) is a number or a function called as `ℓ(i, j, k, grid, clock, fields)`, such as a
[`DepthDependentDissolutionLength`](@ref), for all of the classes, or a `NamedTuple` of these by class name.

Keyword Arguments
=================

- `tracer_names`: the names of the classes
- `open_bottom`: if `true` the flux leaving the floor cell leaves the domain and is stored in the
  `floor_flux` field of the class; otherwise all that reaches the floor cell is remineralised there and
  the floor flux is zero
- `store_flux`: whether the flux through the bottom face of every cell is also stored, in the `flux`
  field of the class
"""
struct ImplicitSinking{DL, RM, FL, FI, FX}
    dissolution_length :: DL
      remineralisation :: RM
            floor_flux :: FL
         floor_indices :: FI
                  flux :: FX
           open_bottom :: Bool
end

convert_dissolution_length(FT, ℓ::Number) = convert(FT, ℓ)
convert_dissolution_length(FT, ℓ::NamedTuple) = map(ℓ -> convert_dissolution_length(FT, ℓ), ℓ)
convert_dissolution_length(FT, ℓ) = ℓ

function ImplicitSinking(grid::AbstractGrid{FT}, dissolution_length; tracer_names = keys(dissolution_length), open_bottom = true, store_flux = false) where FT
    remineralisation = NamedTuple{tracer_names}(map(_ -> CenterField(grid), tracer_names))
    floor_flux = NamedTuple{tracer_names}(map(_ -> Field{Center, Center, Nothing}(grid), tracer_names))

    flux = store_flux ? NamedTuple{tracer_names}(map(_ -> Field{Center, Center, Face}(grid), tracer_names)) : nothing

    return ImplicitSinking(convert_dissolution_length(eltype(grid), dissolution_length),
                           remineralisation,
                           floor_flux,
                           Sediments.calculate_bottom_indices(grid),
                           flux,
                           open_bottom)
end

Adapt.adapt_structure(to, s::ImplicitSinking) =
    ImplicitSinking(Adapt.adapt(to, s.dissolution_length),
                    Adapt.adapt(to, s.remineralisation),
                    Adapt.adapt(to, s.floor_flux),
                    Adapt.adapt(to, s.floor_indices),
                    Adapt.adapt(to, s.flux),
                    s.open_bottom)

Base.summary(::ExplicitSinking) = "ExplicitSinking"
Base.summary(s::ImplicitSinking) = "ImplicitSinking(ℓ=$(s.dissolution_length) m)"

"""
    DepthDependentDissolutionLength(f)

Wrap a function of depth `z -> ℓ(z)` so that it can be used as a spatially varying dissolution
length in [`ImplicitSinking`](@ref). The wrapped function receives the cell-centre depth (negative
below the surface) and must return the dissolution length in metres.

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> dissolution_length = DepthDependentDissolutionLength(z -> 100 + 2 * abs(z));

julia> detritus = Detritus(grid; implicit_sinking = true, dissolution_length);

julia> summary(detritus)
"Detritus (implicit sinking)"
```
"""
struct DepthDependentDissolutionLength{F}
    f :: F
end

@inline (d::DepthDependentDissolutionLength)(i, j, k, grid, clock, fields) =
    d.f(znode(i, j, k, grid, Center(), Center(), Center()))

Adapt.adapt_structure(to, d::DepthDependentDissolutionLength) =
    DepthDependentDissolutionLength(Adapt.adapt(to, d.f))

@inline dissolution_length(ℓ::Number, i, j, k, grid, clock, fields) = ℓ
@inline dissolution_length(ℓ, i, j, k, grid, clock, fields) = ℓ(i, j, k, grid, clock, fields)

"""
    implicit_sinking_production(i, j, k, grid, component, bgc, fields, auxiliary_fields, val_name)

Return the production of the implicitly sinking class `val_name` (a `Val{:name}`) of `component` in
cell `(i, j, k)`. A component with an [`ImplicitSinking`](@ref) adds a method for each of its classes.
"""
function implicit_sinking_production end

dissolution_length(s::ImplicitSinking{<:NamedTuple}, name) = s.dissolution_length[name]
dissolution_length(s::ImplicitSinking, name) = s.dissolution_length

@kernel function implicit_sinking_column!(grid, detritus, bgc, model_fields, aux,
                                           remineralisation, floor_flux, flux_field, floor_indices,
                                           ℓ, open_bottom, Nz, val_name, clock)
    i, j = @index(Global, NTuple)

    FT = eltype(grid)
    floor_index = @inbounds floor_indices[i, j, 1]
    F = zero(FT)

    for k in Nz:-1:floor_index
        Δz = Δzᶜᶜᶜ(i, j, k, grid)

        Π = implicit_sinking_production(i, j, k, grid, detritus, bgc, model_fields, aux, val_name)

        ℓₖ = dissolution_length(ℓ, i, j, k, grid, clock, model_fields)

        Fᵢₙ = F
        x = Δz / ℓₖ
        transmitted = exp(-x)
        retained = ifelse(x == 0, one(x), -expm1(-x) / x)
        F = Fᵢₙ * transmitted + Π * Δz * retained

        at_closed_floor = (k == floor_index) & !open_bottom
        R = ifelse(at_closed_floor, Π + Fᵢₙ / Δz, Π + (Fᵢₙ - F) / Δz)
        F = ifelse(at_closed_floor, zero(FT), F)

        @inbounds remineralisation[i, j, k] = R

        store_flux!(i, j, k, flux_field, F)
    end

    @inbounds floor_flux[i, j, 1] = ifelse(open_bottom, F, zero(FT))
end

@inline store_flux!(i, j, k, ::Nothing, F) = nothing
@inline store_flux!(i, j, k, flux_field, F) = @inbounds flux_field[i, j, k] = F

"""
    compute_implicit_sinking!(model, sinking::ImplicitSinking, component, bgc)

Sink each class of `sinking` down every column of `model`, from the production of `component` given by
[`implicit_sinking_production`](@ref), filling its `remineralisation`, `floor_flux` and (if stored) `flux`.
"""
function compute_implicit_sinking!(model, sinking::ImplicitSinking, component, bgc)
    grid = model.grid
    Nz = size(grid, 3)

    for name in keys(sinking.remineralisation)
        ℓ = dissolution_length(sinking, name)
        flux_field = isnothing(sinking.flux) ? nothing : sinking.flux[name]
        launch!(architecture(grid), grid, :xy, implicit_sinking_column!,
                grid, component, bgc, fields(model), biogeochemical_auxiliary_fields(model.biogeochemistry),
                sinking.remineralisation[name], sinking.floor_flux[name], flux_field,
                sinking.floor_indices, ℓ,
                sinking.open_bottom, Nz, Val(name), model.clock)
    end

    return nothing
end
