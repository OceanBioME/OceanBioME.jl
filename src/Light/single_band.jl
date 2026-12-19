struct SingleBandPhotosyntheticallyActiveRadiation{FT, FF, F, SPAR, S} <: AbstractSingleBandExponentialLightAttenuation{1, FF, F, SPAR}
     low_chlorophyll_attenuation :: FT
        low_chlorophyll_exponent :: FT
    high_chlorophyll_attenuation :: FT
       high_chlorophyll_exponent :: FT
     chlorophyll_branch_position :: FT
             minimum_chlorophyll :: FT

                           field :: F
                 interface_field :: FF

                     surface_PAR :: SPAR

                      subcolumns :: S
end

@inline function attenuation(i, j, k, grid, la::SingleBandPhotosyntheticallyActiveRadiation, clock, Chl)
    χ = max(@inbounds(Chl[i, j, k]), la.minimum_chlorophyll)

    kˡ = la.low_chlorophyll_attenuation * χ ^ la.low_chlorophyll_exponent
    kʰ = la.high_chlorophyll_attenuation * χ ^ la.high_chlorophyll_exponent

    return ifelse(χ < la.chlorophyll_branch_position, kˡ, kʰ)
end

"""
    SingleBandPhotosyntheticallyActiveRadiation(grid::AbstractGrid{FT}, surface_PAR;
                                                low_chlorophyll_attenuation = 0.0919, # 1/(m * (mgChl/m³) ^ eˡ)
                                                low_chlorophyll_exponent = 0.3536,
                                                high_chlorophyll_attenuation = 0.1131, # 1/(m * (mgChl/m³) ^ eʰ)
                                                high_chlorophyll_exponent = 0.4562,
                                                chlorophyll_branch_position = 0.13224, # mgChl/m³
                                                minimum_chlorophyll = 0.02, # mgChl/m³
                                                discrete_form = false,
                                                parameters = nothing,
                                                interface_field = nothing,
                                                subcolumns = nothing)

A single band light attenuation model whose attenuation coefficient is a two branch power law in
the total chlorophyll, `χ = max(Chl, minimum_chlorophyll)`:

    k = kˡ χ^eˡ  for χ < χ★,
    k = kʰ χ^eʰ  for χ ≥ χ★,

where `χ★` is `chlorophyll_branch_position`. The `PAR` stored in each cell is the mean of the
exponential profile over the cell. The defaults are those of MARBL's `compute_PAR` (after
Morel and Maritorena, 2001, J. Geophys. Res., 106(C4), 7163–7180), converted from 1/cm to 1/m.

Arguments
=========

- `grid`: the geometry to build the `PAR` field on
- `surface_PAR`: the photosynthetically active radiation at the surface (W/m²); a number, or a
  function of the form `f(x, y, t)` (or the "discrete form" `f(i, j, grid, clock, fields)` when
  `discrete_form = true`)

Keyword Arguments
=================

- `low_chlorophyll_attenuation`, `high_chlorophyll_attenuation`: attenuation coefficients `kˡ` and
  `kʰ` (1/(m (mgChl/m³)^e))
- `low_chlorophyll_exponent`, `high_chlorophyll_exponent`: chlorophyll exponents `eˡ` and `eʰ`
- `chlorophyll_branch_position`: the chlorophyll `χ★` at which the two branches meet (mgChl/m³)
- `minimum_chlorophyll`: the chlorophyll below which the attenuation is that of clear water (mgChl/m³)
- `parameters`, `discrete_form`: parameters and form for `surface_PAR` when it is a function
- `interface_field`: optional field (e.g. `ZFaceField(grid)`) on which to record `PAR` at cell
  faces, exposed as the `PAR_interface` auxiliary field
- `subcolumns`: optional [`SubcolumnPAR`](@ref) splitting the light between sub-columns, which
  makes the `PAR` and `PAR_interface` auxiliary fields `SubcolumnPAR`s holding the mean light

Example
=========

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 100));

julia> light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100)
SingleBandPhotosyntheticallyActiveRadiation{Float64}
```
"""
function SingleBandPhotosyntheticallyActiveRadiation(grid::AbstractGrid{FT}, surface_PAR;
                                                     low_chlorophyll_attenuation = 0.0919, # 1/(m * (mgChl/m³) ^ eˡ)
                                                     low_chlorophyll_exponent = 0.3536,
                                                     high_chlorophyll_attenuation = 0.1131, # 1/(m * (mgChl/m³) ^ eʰ)
                                                     high_chlorophyll_exponent = 0.4562,
                                                     chlorophyll_branch_position = 0.13224, # mgChl/m³
                                                     minimum_chlorophyll = 0.02, # mgChl/m³
                                                     discrete_form = false,
                                                     parameters = nothing,
                                                     interface_field = nothing,
                                                     subcolumns = nothing) where FT

    field, surface_PAR = PAR_field(grid, surface_PAR, parameters, discrete_form)
    subcolumns = convert_weights(FT, subcolumns)

    return SingleBandPhotosyntheticallyActiveRadiation(convert(FT, low_chlorophyll_attenuation),
                                                       convert(FT, low_chlorophyll_exponent),
                                                       convert(FT, high_chlorophyll_attenuation),
                                                       convert(FT, high_chlorophyll_exponent),
                                                       convert(FT, chlorophyll_branch_position),
                                                       convert(FT, minimum_chlorophyll),
                                                       field,
                                                       interface_field,
                                                       surface_PAR,
                                                       subcolumns)
end

summary(::SingleBandPhotosyntheticallyActiveRadiation{FT}) where FT = string("SingleBandPhotosyntheticallyActiveRadiation{$FT}")
show(io::IO, model::SingleBandPhotosyntheticallyActiveRadiation) = print(io, summary(model))

biogeochemical_auxiliary_fields(par::SingleBandPhotosyntheticallyActiveRadiation) =
    (PAR = with_subcolumns(par.field, par.subcolumns), PAR_interface = with_subcolumns(par.interface_field, par.subcolumns))

biogeochemical_auxiliary_fields(par::SingleBandPhotosyntheticallyActiveRadiation{<:Any, Nothing}) =
    (PAR = with_subcolumns(par.field, par.subcolumns), )

adapt_structure(to, par::SingleBandPhotosyntheticallyActiveRadiation) =
    SingleBandPhotosyntheticallyActiveRadiation(par.low_chlorophyll_attenuation,
                                                par.low_chlorophyll_exponent,
                                                par.high_chlorophyll_attenuation,
                                                par.high_chlorophyll_exponent,
                                                par.chlorophyll_branch_position,
                                                par.minimum_chlorophyll,
                                                adapt(to, par.field),
                                                adapt(to, par.interface_field),
                                                adapt(to, par.surface_PAR),
                                                adapt(to, par.subcolumns))
