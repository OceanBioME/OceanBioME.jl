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
    ExplicitSinking(grid, speeds, open_bottom)

Sinking handled by the tracer advection scheme via `biogeochemical_drift_velocity`.
`sinking_speeds` holds the drift velocities (m/s): a `NamedTuple` `(u, v, w)` of velocity fields for a
single sinking tracer, or a `NamedTuple` of these by tracer name for several.

From a `NamedTuple` of downward `speeds` (m/s) by tracer name, each a number, a field, or a function called as
`w(i, j, k, grid, bgc, fields, auxiliary_fields)`, the drift velocities are made on `grid`; those of numbers are
tapered to zero at the bottom unless `open_bottom`. The velocity at the bottom face of each cell `k` of a tracer with
a function speed is recomputed from it in `update_biogeochemical_state!` of the component which sinks it.
"""
struct ExplicitSinking{SS, SF}
           sinking_speeds :: SS
    varying_sinking_speeds :: SF
end

ExplicitSinking(sinking_speeds) = ExplicitSinking(sinking_speeds, nothing)

function ExplicitSinking(grid::AbstractGrid, speeds::NamedTuple, open_bottom)
    is_varying(speed) = !(speed isa Union{Number, AbstractField})

    sinking_speeds = setup_velocity_fields(map(speed -> is_varying(speed) ? 0 : speed, speeds), grid, open_bottom; three_D = true)

    varying_names = Tuple(name for (name, speed) in pairs(speeds) if is_varying(speed))
    varying_sinking_speeds = isempty(varying_names) ? nothing : NamedTuple{varying_names}(map(name -> speeds[name], varying_names))

    return ExplicitSinking(sinking_speeds, varying_sinking_speeds)
end

Adapt.adapt_structure(to, s::ExplicitSinking) =
    ExplicitSinking(Adapt.adapt(to, s.sinking_speeds), Adapt.adapt(to, s.varying_sinking_speeds))

"""
    compute_sinking_speeds!(model, sinking::ExplicitSinking, bgc)

Recompute the vertical drift velocity of each tracer of `sinking` with a function sinking speed, as minus the speed
at the bottom face of every cell.
"""
compute_sinking_speeds!(model, ::ExplicitSinking{<:Any, Nothing}, bgc) = nothing

function compute_sinking_speeds!(model, sinking::ExplicitSinking, bgc)
    grid = model.grid
    auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

    for (name, speed) in pairs(sinking.varying_sinking_speeds)
        w = sinking.sinking_speeds[name].w
        launch!(architecture(grid), grid, :xyz, _compute_sinking_speed!, w, speed, grid, bgc, fields(model), auxiliary_fields)
        fill_halo_regions!(w)
    end

    return nothing
end

@kernel function _compute_sinking_speed!(w, speed, grid, bgc, model_fields, auxiliary_fields)
    i, j, k = @index(Global, NTuple)

    @inbounds w[i, j, k] = - speed(i, j, k, grid, bgc, model_fields, auxiliary_fields)
end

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
[`DepthDependentDissolutionLength`](@ref), for all of the classes, or a `NamedTuple` of these by class name. A
class given an [`UndecayedProduction`](@ref) or a [`ProportionalRemineralisation`](@ref) leaves its cells by that
rule.

Keyword Arguments
=================

- `tracer_names`: the names of the classes
- `open_bottom`: if `true` the flux leaving the floor cell leaves the domain and is stored in the
  `floor_flux` field of the class; otherwise all that reaches the floor cell is remineralised there and
  the floor flux is zero
- `store_flux`: whether the flux through the bottom face of every cell, and into the top of the column, is also stored, in the `flux`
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

requires_stored_flux(ℓ, tracer_names) = false
requires_stored_flux(ℓ::NamedTuple, tracer_names) = any(map(rule -> requires_stored_flux(rule, tracer_names), values(ℓ)))

function ImplicitSinking(grid::AbstractGrid{FT}, dissolution_length; tracer_names = keys(dissolution_length), open_bottom = true, store_flux = false) where FT
    store_flux || !requires_stored_flux(dissolution_length, tracer_names) ||
        throw(ArgumentError("An `ImplicitSinking` with a class following one of its own classes needs to store its flux (`store_flux = true`)"))

    validate_followed_classes(dissolution_length)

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

"""
    DepthOxygenDependentDissolutionLength([FT = Float64;] base_length, kwargs...)

The dissolution length of MARBL's soft particle classes (`compute_particulate_terms` in
`marbl_interior_tendency_mod.F90`, cesm2.2): `base_length` stretched where the oxygen is below
`oxygen_range[2]`, by a factor which grows linearly to `low_oxygen_factor` at `oxygen_range[1]`, and scaled by a
factor interpolated linearly between `depth_factors` at `depths`, at the depth of the cell's lower face. The
oxygen is the `O₂` tracer, and there is no stretch in a model without one.

Keyword Arguments
=================

- `base_length`: (required) the dissolution length above the first of the `depths` where there is oxygen (m)
- `depths`: the depths the `depth_factors` are given at (m; MARBL's `parm_scalelen_z`)
- `depth_factors`: the factor at each of the `depths`, held above the first and below the last (MARBL's
  `parm_scalelen_vals`)
- `oxygen_range`: the oxygen concentrations at and below which the stretch is `low_oxygen_factor`, and above which
  there is none (mmol O₂/m³; MARBL's `o2_sf_o2_range_lo` and `o2_sf_o2_range_hi`)
- `low_oxygen_factor`: the stretch at low oxygen (MARBL's `o2_sf_val_lo_o2`)
"""
struct DepthOxygenDependentDissolutionLength{FT, N, O}
          base_length :: FT             # m
               depths :: NTuple{N, FT}  # m
        depth_factors :: NTuple{N, FT}
         oxygen_range :: NTuple{2, FT}  # mmol O₂/m³
    low_oxygen_factor :: FT
               oxygen :: O
end

function DepthOxygenDependentDissolutionLength(FT = Float64;
                                               base_length,
                                               depths = (100, 250, 500, 1000),  # m
                                               depth_factors = (1, 3.6, 4.7, 4.8),
                                               oxygen_range = (5, 45),          # mmol O₂/m³
                                               low_oxygen_factor = 2.6)

    return DepthOxygenDependentDissolutionLength(convert(FT, base_length), convert.(FT, depths), convert.(FT, depth_factors),
                                                 convert.(FT, oxygen_range), convert(FT, low_oxygen_factor), nothing)
end

Adapt.@adapt_structure DepthOxygenDependentDissolutionLength

@inline low_oxygen_stretch(ℓ, i, j, k, ::Nothing) = 1

@inline function low_oxygen_stretch(ℓ, i, j, k, oxygen)
    low, high = ℓ.oxygen_range
    O₂ = @inbounds oxygen[i, j, k]

    return 1 + (ℓ.low_oxygen_factor - 1) * clamp((high - O₂) / (high - low), 0, 1)
end

@inline function depth_factor(depths::NTuple{N}, factors, z) where N
    factor = first(factors)

    @inbounds for n in 2:N
        interpolated = factors[n-1] + (factors[n] - factors[n-1]) * (z - depths[n-1]) / (depths[n] - depths[n-1])
        factor = ifelse(z >= depths[n-1], interpolated, factor)
    end

    return @inbounds ifelse(z >= depths[N], factors[N], factor)
end

@inline function (ℓ::DepthOxygenDependentDissolutionLength)(i, j, k, grid, clock, fields)
    lower_face_depth = -znode(i, j, k, grid, Center(), Center(), Face())

    return depth_factor(ℓ.depths, ℓ.depth_factors, lower_face_depth) *
           (ℓ.base_length * low_oxygen_stretch(ℓ, i, j, k, ℓ.oxygen))
end

"""
    UndecayedProduction(dissolution_length)

A rule for a class of an [`ImplicitSinking`](@ref) by which what is produced in a cell leaves it without
dissolving: the flux leaving the bottom of a cell of thickness `Δz` is

    F = Fᵢₙ exp(-Δz / ℓ) + Π Δz,

where `Fᵢₙ` is the flux entering through its top, `Π` the production and `ℓ` the `dissolution_length` (m), a
number or a function called as `ℓ(i, j, k, grid, clock, fields)`. MARBL (`compute_particulate_terms` in
`marbl_interior_tendency_mod.F90`, cesm2.2) sinks its hard classes like this.

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> sinking = ImplicitSinking(grid, (soft = 500, hard = UndecayedProduction(40000)));

julia> summary(sinking)
"ImplicitSinking(ℓ=(soft = 500.0, hard = UndecayedProduction{Float64}(40000.0)) m)"
```
"""
struct UndecayedProduction{L}
    dissolution_length :: L
end

Adapt.@adapt_structure UndecayedProduction

convert_dissolution_length(FT, rule::UndecayedProduction) =
    UndecayedProduction(convert_dissolution_length(FT, rule.dissolution_length))

"""
    ProportionalRemineralisation(name; desorption_rate = nothing, reference_ratio = nothing)

A rule for a class of an [`ImplicitSinking`](@ref) which remineralises with another class, `name`: in each cell its
remineralisation is that of `name` times the ratio of their fluxes entering the cell or, where no flux of `name`
enters, of their productions, and the flux leaving follows from what is left. Where that would be negative nothing
leaves the cell. MARBL (`compute_particulate_terms` in `marbl_interior_tendency_mod.F90`, cesm2.2) sinks its
particulate organic phosphorus like this with its particulate organic carbon, and its particulate iron with a
`desorption_rate` of 10⁻⁴ m⁻¹ (`parm_Fe_desorption_rate0`) and a `reference_ratio` of 3 × 10⁻⁶ mol Fe / mol C
(`parm_Red_Fe_C`).

`name` is a class of the same `ImplicitSinking` and must come before the class in its `tracer_names`, except for the
particulate iron of a [`SimpleIron`](@ref), which follows a class of the detritus. Constructing an `ImplicitSinking`
with this rule for a `name` among its own classes and `store_flux = false`, or with `name` after the class, throws an
`ArgumentError`.

Keyword Arguments
=================

- `desorption_rate`: the fraction of the flux of the class entering a cell which is also remineralised per metre
  (1/m), or `nothing` for none
- `reference_ratio`: the ratio of the class to `name` (mol/mol) used where no flux of `name` enters, in place of the
  ratio of their productions, or `nothing`

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> sinking = ImplicitSinking(grid, (POC = 100, POP = ProportionalRemineralisation(:POC)); store_flux = true);

julia> summary(sinking)
"ImplicitSinking(ℓ=(POC = 100.0, POP = ProportionalRemineralisation(:POC)) m)"
```
"""
struct ProportionalRemineralisation{name, D, R}
    desorption_rate :: D # 1/m
    reference_ratio :: R # mol/mol
end

ProportionalRemineralisation(name::Symbol; desorption_rate = nothing, reference_ratio = nothing) =
    ProportionalRemineralisation{name, typeof(desorption_rate), typeof(reference_ratio)}(desorption_rate, reference_ratio)

convert_dissolution_length(FT, rule::ProportionalRemineralisation{name}) where name =
    ProportionalRemineralisation(name; desorption_rate = convert_dissolution_length(FT, rule.desorption_rate),
                                       reference_ratio = convert_dissolution_length(FT, rule.reference_ratio))

requires_stored_flux(::ProportionalRemineralisation{name}, tracer_names) where name = name in tracer_names

function Base.show(io::IO, rule::ProportionalRemineralisation{name}) where name
    keywords = filter(!isnothing, (; rule.desorption_rate, rule.reference_ratio))
    settings = join(("$key = $value" for (key, value) in pairs(keywords)), ", ")

    return print(io, "ProportionalRemineralisation(", repr(name), isempty(settings) ? "" : "; " * settings, ")")
end

followed_class(rule) = nothing
followed_class(::ProportionalRemineralisation{name}) where name = name

# the classes are sunk in order, so a class is sunk after the one of them it follows
validate_followed_classes(dissolution_length) = nothing

function validate_followed_classes(dissolution_length::NamedTuple)
    names = keys(dissolution_length)

    for (n, rule) in enumerate(values(dissolution_length))
        followed = followed_class(rule)

        followed in names[n:end] &&
            throw(ArgumentError("The class `$followed` which `$(names[n])` remineralises with must come before it in the `ImplicitSinking`"))
    end

    return nothing
end

@inline dissolution_length(ℓ::Number, i, j, k, grid, clock, fields) = ℓ
@inline dissolution_length(ℓ, i, j, k, grid, clock, fields) = ℓ(i, j, k, grid, clock, fields)

"""
    implicit_sinking_production(i, j, k, grid, component, bgc, fields, auxiliary_fields, val_name)

Return the production of the implicitly sinking class `val_name` (a `Val{:name}`) of `component` in
cell `(i, j, k)`. A component with an [`ImplicitSinking`](@ref) adds a method for each of its classes.
"""
function implicit_sinking_production end

"""
    implicit_sinking_surface_flux(i, j, grid, component, bgc, clock, fields, val_name)

Return the flux of the implicitly sinking class `val_name` (a `Val{:name}`) of `component` into the top of
column `(i, j)`, which is zero unless the component adds a method for the class.
"""
@inline implicit_sinking_surface_flux(i, j, grid, component, bgc, clock, fields, val_name) = zero(grid)

dissolution_length(s::ImplicitSinking{<:NamedTuple}, name) = s.dissolution_length[name]
dissolution_length(s::ImplicitSinking, name) = s.dissolution_length

# the dissolution length reading the oxygen of `model`
model_dissolution_length(ℓ, model) = ℓ

model_dissolution_length(ℓ::DepthOxygenDependentDissolutionLength, model) =
    DepthOxygenDependentDissolutionLength(ℓ.base_length, ℓ.depths, ℓ.depth_factors, ℓ.oxygen_range, ℓ.low_oxygen_factor,
                                          get(model.tracers, :O₂, nothing))

model_dissolution_length(rule::UndecayedProduction, model) =
    UndecayedProduction(model_dissolution_length(rule.dissolution_length, model))

# the flux leaving the bottom of cell `k` of thickness `Δz`, which `Fᵢₙ` enters and which produces `Π`
@inline function outgoing_sinking_flux(ℓ, i, j, k, grid, component, bgc, Fᵢₙ, Π, Δz, clock, fields, auxiliary_fields)
    ℓₖ = dissolution_length(ℓ, i, j, k, grid, clock, fields)

    x = Δz / ℓₖ
    transmitted = exp(-x)
    retained = ifelse(x == 0, one(x), -expm1(-x) / x)

    return Fᵢₙ * transmitted + Π * Δz * retained
end

@inline function outgoing_sinking_flux(rule::UndecayedProduction, i, j, k, grid, component, bgc, Fᵢₙ, Π, Δz, clock, fields, auxiliary_fields)
    ℓₖ = dissolution_length(rule.dissolution_length, i, j, k, grid, clock, fields)

    return Fᵢₙ * exp(-Δz / ℓₖ) + Π * Δz
end

# the `ImplicitSinking` with the class which a `ProportionalRemineralisation` class of `component` follows
@inline followed_sinking(component, bgc) = component.sinking

@inline desorption(::Nothing, Fᵢₙ) = 0
@inline desorption(rate, Fᵢₙ) = rate * Fᵢₙ

@inline production_ratio(::Nothing, Π, followed_production) = ifelse(followed_production > 0, Π / followed_production, zero(Π))
@inline production_ratio(reference_ratio, Π, followed_production) = reference_ratio

# MARBL's particulate organic phosphorus and iron in `compute_particulate_terms`
@inline function outgoing_sinking_flux(rule::ProportionalRemineralisation{name}, i, j, k, grid, component, bgc, Fᵢₙ, Π, Δz, clock, fields, auxiliary_fields) where name
    sinking = followed_sinking(component, bgc)
    followed_flux = sinking.flux[name]

    followed_remineralisation = @inbounds sinking.remineralisation[name][i, j, k]
    followed_incoming_flux = @inbounds followed_flux[i, j, k + 1]
    followed_production = followed_remineralisation + @inbounds(followed_flux[i, j, k] - followed_incoming_flux) / Δz

    ratio = ifelse(followed_incoming_flux > 0, Fᵢₙ / followed_incoming_flux,
                   production_ratio(rule.reference_ratio, Π, followed_production))

    return max(0, Fᵢₙ + (Π - ratio * followed_remineralisation - desorption(rule.desorption_rate, Fᵢₙ)) * Δz)
end

@kernel function implicit_sinking_column!(grid, detritus, bgc, model_fields, aux,
                                           remineralisation, floor_flux, flux_field, floor_indices,
                                           ℓ, open_bottom, Nz, val_name, clock)
    i, j = @index(Global, NTuple)

    FT = eltype(grid)
    floor_index = @inbounds floor_indices[i, j, 1]
    F = implicit_sinking_surface_flux(i, j, grid, detritus, bgc, clock, model_fields, val_name)

    store_flux!(i, j, Nz + 1, flux_field, F)

    for k in Nz:-1:floor_index
        Δz = Δzᶜᶜᶜ(i, j, k, grid)

        Π = implicit_sinking_production(i, j, k, grid, detritus, bgc, model_fields, aux, val_name)

        Fᵢₙ = F
        F = outgoing_sinking_flux(ℓ, i, j, k, grid, detritus, bgc, Fᵢₙ, Π, Δz, clock, model_fields, aux)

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
        ℓ = model_dissolution_length(dissolution_length(sinking, name), model)
        flux_field = isnothing(sinking.flux) ? nothing : sinking.flux[name]
        launch!(architecture(grid), grid, :xy, implicit_sinking_column!,
                grid, component, bgc, fields(model), biogeochemical_auxiliary_fields(model.biogeochemistry),
                sinking.remineralisation[name], sinking.floor_flux[name], flux_field,
                sinking.floor_indices, ℓ,
                sinking.open_bottom, Nz, Val(name), model.clock)
    end

    return nothing
end
