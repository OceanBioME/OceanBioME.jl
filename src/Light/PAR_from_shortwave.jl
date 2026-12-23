import Oceananigans.BoundaryConditions: getbc

"""
    PARFromShortwave(surface_shortwave;
                     photosynthetic_fraction_of_shortwave = 0.43,
                     sea_ice_concentration = nothing)

A surface photosynthetically active radiation (`PAR`) which is diagnosed as a fraction of the
surface downwelling shortwave radiation, i.e.

```math
PAR_0 = f_{PAR} Q_{sw},
```

where ``f_{PAR}`` is `photosynthetic_fraction_of_shortwave`.

When a `sea_ice_concentration`, ``c``, the fraction of the cell area covered by sea ice, is given, the
cell mean shortwave is taken to reach the water only through the open water, so the light entering
the open water is

```math
PAR_0 = f_{PAR} \\frac{Q_{sw}}{1 - c + ϵ},
```

where ``ϵ`` is half the machine epsilon.

`surface_shortwave`, `photosynthetic_fraction_of_shortwave` and `sea_ice_concentration` may each be
anything the boundary condition `getbc` interface accepts (a number, a two dimensional `Field`, a
`FieldTimeSeries`, a function of the form `f(i, j, grid, clock, fields)`, ...), and the result is
passed as the `surface_PAR` of any light attenuation model, e.g.
`TwoBandPhotosyntheticallyActiveRadiation(grid, PARFromShortwave(Qsw))`.

When coupled to NumericalEarth, `PARFromShortwave(grid)` builds the surface field for you and the
coupled model writes the ocean's penetrating shortwave into it each step.

Example
=======

```jldoctest
julia> using OceanBioME

julia> PARFromShortwave(200; sea_ice_concentration = 0.25)
PARFromShortwave
├── photosynthetic_fraction_of_shortwave: 0.43
└── sea_ice_concentration: 0.25
```
"""
struct PARFromShortwave{SS, F, IC}
                       surface_shortwave :: SS
    photosynthetic_fraction_of_shortwave :: F
                   sea_ice_concentration :: IC
end

Adapt.adapt_structure(to, ad::PARFromShortwave) =
    PARFromShortwave(adapt(to, ad.surface_shortwave),
                     adapt(to, ad.photosynthetic_fraction_of_shortwave),
                     adapt(to, ad.sea_ice_concentration))

PARFromShortwave(surface_shortwave;
                 photosynthetic_fraction_of_shortwave = 0.43,
                 sea_ice_concentration = nothing) =
    PARFromShortwave(surface_shortwave, photosynthetic_fraction_of_shortwave, sea_ice_concentration)

@inline Oceananigans.BoundaryConditions.getbc(light::PARFromShortwave, i, j, args...) =
    getbc(light.photosynthetic_fraction_of_shortwave, i, j, args...) *
    open_water_shortwave(getbc(light.surface_shortwave, i, j, args...), light.sea_ice_concentration, i, j, args...)

@inline open_water_shortwave(shortwave, ::Nothing, i, j, args...) = shortwave

@inline function open_water_shortwave(shortwave, sea_ice_concentration, i, j, args...)
    open_water_fraction = 1 - getbc(sea_ice_concentration, i, j, args...)
    ϵ = eps(float(typeof(open_water_fraction))) / 2

    return shortwave / (open_water_fraction + ϵ)
end

summary(::PARFromShortwave) = "PARFromShortwave"

function show(io::IO, light::PARFromShortwave)
    shown(x) = x isa Number ? x : summary(x)

    msg = "PARFromShortwave\n"
    msg *= "├── photosynthetic_fraction_of_shortwave: $(shown(light.photosynthetic_fraction_of_shortwave))\n"
    msg *= "└── sea_ice_concentration: $(shown(light.sea_ice_concentration))\n"

    print(io, msg)

    return nothing
end
