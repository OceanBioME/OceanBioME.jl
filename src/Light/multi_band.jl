using Oceananigans.Fields: Field
using Oceananigans.Utils: SumOfArrays

include("morel_coefficients.jl")
include("tabulated_chlorophyll_attenuation.jl")

struct ScaledSurfaceFunction{SF, SC} <: Function
    surface_function :: SF
        scale_factor :: SC
end

@inline (ssf::ScaledSurfaceFunction)(X...) = ssf.surface_function(X...) * ssf.scale_factor

"""
    MultiBandPhotosyntheticallyActiveRadiation{T, F, FN, A, SPAR, SPARD}

Light attenuation model with multiple wave length bands where each band (i) is attenuated like:

    ∂PARᵢ(z)/∂z = Kᵢ(Chl) PARᵢ

where the attenuation coefficient `Kᵢ` of band `i` depends on the chlorophyll concentration `Chl`.

When the fields are called with `biogeochemical_auxiliary_fields` an additional field named `PAR`
is also returned which is a sum of the bands.
"""
struct MultiBandPhotosyntheticallyActiveRadiation{T, F, FN, A, SPAR, SPARD} <: AbstractPhotosyntheticallyActiveRadiation{SPAR}
                   total :: T
                  fields :: F
             field_names :: FN

             attenuation :: A

             surface_PAR :: SPAR
    surface_PAR_division :: SPARD
end

# Kᵢ = kʷ(i) + χ(i) Chl^e(i), with one coefficient of each per band
struct PowerLawChlorophyllAttenuation{K, E, C}
          water_attenuation_coefficient :: K
                   chlorophyll_exponent :: E
    chlorophyll_attenuation_coefficient :: C
end

@inline attenuation_coefficient(attenuation::PowerLawChlorophyllAttenuation, band, Chl) =
    @inbounds attenuation.water_attenuation_coefficient[band] +
              attenuation.chlorophyll_attenuation_coefficient[band] * Chl ^ attenuation.chlorophyll_exponent[band]

number_of_bands(attenuation::PowerLawChlorophyllAttenuation) = length(attenuation.water_attenuation_coefficient)

function band_averaged_power_law(FT, bands, base_bands, base_water_attenuation_coefficient,
                                 base_chlorophyll_exponent, base_chlorophyll_attenuation_coefficient)

    function band_mean(base_coefficient, band)
        idx1 = findlast(base_bands .<= band[1])
        idx2 = findlast(base_bands .<= band[2])

        return convert(FT, numerical_mean(base_bands, base_coefficient, idx1, idx2))
    end

    kʷ = map(band -> band_mean(base_water_attenuation_coefficient, band), Tuple(bands))
    e  = map(band -> band_mean(base_chlorophyll_exponent, band), Tuple(bands))
    χ  = map(band -> band_mean(base_chlorophyll_attenuation_coefficient, band), Tuple(bands))

    return PowerLawChlorophyllAttenuation(kʷ, e, χ)
end

"""
    MultiBandPhotosyntheticallyActiveRadiation(grid, surface_PAR;
                                               bands = ((400, 500), (500, 600), (600, 700)), # nm
                                               base_bands = MOREL_λ,
                                               base_water_attenuation_coefficient = MOREL_kʷ,
                                               base_chlorophyll_exponent = MOREL_e,
                                               base_chlorophyll_attenuation_coefficient = MOREL_χ,
                                               attenuation = (power law averaged over each of the `bands`),
                                               field_names = (:PAR₁, :PAR₂, ...),
                                               discrete_form = false,
                                               parameters = nothing,
                                               surface_PAR_division = (equal fractions))

Returns a `MultiBandPhotosyntheticallyActiveRadiation` attenuation model of `surface_PAR` divided
between bands by `surface_PAR_division`.

By default the attenuation coefficient of band `i` is `kʷ(i) + χ(i) Chl^e(i)`, where `kʷ(i)`, `χ(i)`,
and `e(i)` are the means over the wavelengths of `bands[i]` of `base_water_attenuation_coefficient`,
`base_chlorophyll_attenuation_coefficient`, and `base_chlorophyll_exponent`, which should be arrays of
the coefficients at `base_bands` wavelengths. Alternatively the coefficients may be looked up from a
table by giving a [`TabulatedChlorophyllAttenuation`](@ref) as the `attenuation`.

The `PAR` of each band is its value at the cell centre, found by integrating the attenuation from the
surface with the attenuation coefficient constant within each cell.

The returned `field_names` default to `PAR₁`, `PAR₂`, etc., but may be specified by the user instead.

Keyword Arguments
==================

- `bands`, `base_bands`, `base_water_attenuation_coefficient`, `base_chlorophyll_exponent`,
  `base_chlorophyll_attenuation_coefficient`: wavelength bands (nm) and attenuation coefficients
  from which the default `attenuation` is built
- `attenuation`: the attenuation coefficient of each band as a function of chlorophyll
- `field_names`: names of the auxiliary PAR band fields
- `surface_PAR_division`: fraction of surface PAR assigned to each band
- `surface_PAR`: the photosynthetically available radiation at the surface, by default,
   assumed to have the 'continuous form' `condition(x, y t)`

If `parameters` is not `nothing`, then `surface_PAR` has the form
`func(x, y, t, parameters)`.

If `discrete_form = true`, surface_PAR is assumed to have the "discrete form",
```
condition(i, j, grid, clock, fields)
```
where `i`, and `j` are indices that vary along the boundary. If `discrete_form = true` and
`parameters` is not `nothing`, the function `condition` is called with
```
condition(i, j, grid, clock, fields, parameters)
```

Example
=======

PISCES's blue, green and red bands, as in NEMO 4.2:

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 100));

julia> MultiBandPhotosyntheticallyActiveRadiation(grid, 100; attenuation = TabulatedChlorophyllAttenuation())
Multi band light attenuation model with 3 bands (:PAR₁, :PAR₂, :PAR₃)
```
"""
function MultiBandPhotosyntheticallyActiveRadiation(grid::AbstractGrid{FT}, surface_PAR;
                                                    bands = ((400, 500), (500, 600), (600, 700)), #nm
                                                    base_bands = MOREL_λ,
                                                    base_water_attenuation_coefficient = MOREL_kʷ,
                                                    base_chlorophyll_exponent = MOREL_e,
                                                    base_chlorophyll_attenuation_coefficient = MOREL_χ,
                                                    attenuation = band_averaged_power_law(FT, bands, base_bands,
                                                                                          base_water_attenuation_coefficient,
                                                                                          base_chlorophyll_exponent,
                                                                                          base_chlorophyll_attenuation_coefficient),
                                                    field_names = ntuple(n->par_symbol(n), Val(number_of_bands(attenuation))),
                                                    discrete_form = false,
                                                    parameters = nothing,
                                                    surface_PAR_division = fill(1 / number_of_bands(attenuation), number_of_bands(attenuation)),) where FT

    sum(surface_PAR_division) == 1 || throw(ArgumentError("surface_PAR_division does not sum to 1"))
    
    n_fields = length(field_names)

    boundary_condition_kwargs = surface_PAR isa Function ? (; parameters, discrete_form) : NamedTuple()

    surface_boundary_conditions = 
        ntuple(n-> ValueBoundaryCondition(ScaledSurfaceFunction(surface_PAR, surface_PAR_division[n]); boundary_condition_kwargs...), Val(n_fields))

    field_boundary_conditions =
        ntuple(n -> regularize_field_boundary_conditions(FieldBoundaryConditions(top = surface_boundary_conditions[n]),
                                                         grid, field_names[n]),
               Val(n_fields))

    fields = NamedTuple{field_names}(ntuple(n -> CenterField(grid; boundary_conditions = field_boundary_conditions[n]), Val(n_fields)))

    total_PAR = sum(fields)

    # wrap surface_PAR to make it work with the `getbc` interface
    surface_PAR = materialize_condition(surface_PAR, parameters, discrete_form, ()) 
    surface_PAR = regularize_boundary_condition(surface_PAR, grid, (Center(), Center(), Center()), 3, RightBoundary, nothing)

    return MultiBandPhotosyntheticallyActiveRadiation(total_PAR,
                                                      fields, 
                                                      tuple(field_names...),
                                                      attenuation,
                                                      surface_PAR, 
                                                      surface_PAR_division)
end

function numerical_mean(λ, C, idx1, idx2)
    ∫Cdλ = sum([(C[n] + C[n-1]) * (λ[n] - λ[n-1]) / 2 for n = idx1+1:idx2])
    ∫dλ = λ[idx2] - λ[idx1]
    return ∫Cdλ / ∫dλ
end

@inline par_symbol(n) = Symbol(:PAR, Char('\xe2\x82\x80'+n)) 

@inline number_subscript(digits::NTuple{N}) where N =
    ntuple(n->Symbol(Char('\xe2\x82\x80'+digits[n])), Val(N))

@kernel function update_MultiBandPhotosyntheticallyActiveRadiation!(grid, clock, field, attenuation, band,
                                                                    _surface_PAR, surface_PAR_division, Chl)
    i, j = @index(Global, NTuple)

    PAR = getbc(_surface_PAR, i, j, grid, clock, field) * surface_PAR_division

    # optical depth of the cell above, zero at the surface
    τ⁺ = zero(PAR)

    # stopping at the seafloor
    for k in grid.Nz:-1:1
        immersed_cell(i, j, k, grid) && break

        τ = attenuation_coefficient(attenuation, band, @inbounds Chl[i, j, k]) * Δzᵃᵃᶜ(i, j, k, grid)

        # from the centre of the cell above (or the surface) through half of each cell
        PAR *= exp(-(τ⁺ + τ) / 2)

        @inbounds field[i, j, k] = PAR

        τ⁺ = τ
    end
end

function update_biogeochemical_state!(model, PAR::MultiBandPhotosyntheticallyActiveRadiation)
    grid = model.grid

    arch = architecture(grid)

    for (band, field) in enumerate(PAR.fields)
        launch!(arch, grid, :xy,
                update_MultiBandPhotosyntheticallyActiveRadiation!, grid, model.clock,
                field,
                PAR.attenuation,
                band,
                PAR.surface_PAR,
                PAR.surface_PAR_division[band],
                chlorophyll(model.biogeochemistry, model))
    end
end

summary(par::MultiBandPhotosyntheticallyActiveRadiation) = 
    string("Multi band light attenuation model with $(length(par.fields)) bands $(par.field_names)")

show(io::IO, model::MultiBandPhotosyntheticallyActiveRadiation) = print(io, summary(model))

biogeochemical_auxiliary_fields(par::MultiBandPhotosyntheticallyActiveRadiation) = 
    merge((PAR = par.total, ), par.fields)

@inline field_names(field_names, fields) = field_names
@inline field_names(::Nothing, fields::NTuple{N}) where N = ntuple(n -> par_symbol(n), Val(N))

# avoid passing this into kernels
Adapt.adapt_structure(to, par::MultiBandPhotosyntheticallyActiveRadiation) = 
    MultiBandPhotosyntheticallyActiveRadiation(adapt(to, par.total),
                                               adapt(to, par.fields),
                                               nothing,
                                               nothing,
                                               nothing,
                                               nothing)

