using Oceananigans.Grids: φnode

"""
    PISCESDayLength(FT = Float64; obliquity = 23.5, equinox_day = 80, year_length = 365days)

The day length used by PISCES (NEMO 4.2, `p4zint.F90:76-88`, which takes it from HAMOCC3): the solar
declination is `asin(sin(2π (J - equinox_day) / days in year) sin(obliquity))` on day of the year `J`
(1 on the first day), and the day is when the sun is above the horizon.

`(day_length::PISCESDayLength)(t, φ)` returns the length of day in seconds at the latitude `φ`
(degrees), `t` seconds after the start of the year.

Keyword Arguments
=================

- `obliquity`: the tilt of the Earth's axis (degrees)
- `equinox_day`: the day of the year of the spring equinox
- `year_length`: the length of the year (s)
"""
struct PISCESDayLength{FT}
      obliquity :: FT
    equinox_day :: FT
    year_length :: FT
end

PISCESDayLength(FT = Float64; obliquity = 23.5, equinox_day = 80, year_length = 365days) =
    PISCESDayLength(convert(FT, obliquity), convert(FT, equinox_day), convert(FT, year_length))

@inline function (day_length::PISCESDayLength)(t, φ)
    year_length = day_length.year_length

    J = floor(mod(t, year_length) / day) + 1

    declination = asin(sin(2π * (J - day_length.equinox_day) / (year_length / day)) * sind(day_length.obliquity))

    L = clamp(tan(declination) * tand(φ), -1, 1)

    return max(0, 24 - 2 * acosd(L) / 15) * hour
end

"""
    DayLength(grid; formula = PISCESDayLength(eltype(grid)), latitude = nothing)

The length of the day (s) in each water column (an [`AbstractColumnProperty`](@ref)), computed from the model time at
each update by `formula(t, φ)`.

Keyword Arguments
=================

- `formula`: the day length at time `t` (s) and latitude `φ` (degrees), e.g. [`PISCESDayLength`](@ref)
- `latitude`: the latitude (degrees), or `nothing` for the latitude of the grid

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = 10, z = (-100, 0), topology = (Flat, Flat, Bounded));

julia> DayLength(grid; latitude = 31.5)
DayLength from PISCESDayLength{Float64} at 31.5°
```
"""
struct DayLength{D, F, L, C} <: AbstractColumnProperty
     day_length :: D
        formula :: F
       latitude :: L
    computed_at :: C
end

DayLength(grid; formula = PISCESDayLength(eltype(grid)), latitude = nothing) =
    DayLength(Field{Center, Center, Nothing}(grid), formula, latitude, Ref(-1))

Adapt.adapt_structure(to, day_length::DayLength) =
    DayLength(adapt(to, day_length.day_length), day_length.formula, day_length.latitude, nothing)

@inline day_length(i, j, day_length::DayLength) = @inbounds day_length.day_length[i, j, 1]
@inline day_length(i, j, seconds::Number) = seconds

function update_biogeochemical_state!(model, day_length::DayLength)
    grid = model.grid

    launch!(architecture(grid), grid, :xy, compute_day_length!, day_length.day_length, grid,
            day_length.formula, day_length.latitude, model.clock.time)

    return nothing
end

@inline column_latitude(i, j, grid, ::Nothing) = φnode(i, j, 1, grid, Center(), Center(), Center())
@inline column_latitude(i, j, grid, latitude) = latitude

@kernel function compute_day_length!(day_length, grid, formula, latitude, t)
    i, j = @index(Global, NTuple)

    @inbounds day_length[i, j, 1] = formula(t, column_latitude(i, j, grid, latitude))
end

Base.summary(day_length::DayLength) = string("DayLength from $(summary(day_length.formula))")

function Base.show(io::IO, day_length::DayLength)
    latitude = day_length.latitude
    location = isnothing(latitude) ? "the grid latitude" : "$(latitude)°"

    return print(io, summary(day_length), " at ", location)
end
