"""
    SubcolumnPAR(; area_fractions, shortwave_ratios)

Photosynthetically active radiation split between sub-columns of each water column, for example
open water and water under sea ice. Sub-column `n` covers the fraction `area_fractions[n]` of the
cell and receives `shortwave_ratios[n]` times the cell mean surface shortwave. The attenuation is
shared, so the light in sub-column `n` is `shortwave_ratios[n] * PAR`.

Given as `subcolumns` to [`SingleBandPhotosyntheticallyActiveRadiation`](@ref), whose `PAR` and
`PAR_interface` auxiliary fields are then each a `SubcolumnPAR` holding the mean light. Indexing one
returns the mean light. A rate which is not linear in light is averaged over the sub-columns with
`subcolumn_average(rate, subcolumn_values(PAR, i, j, k))`.

Keyword Arguments
=================

- `area_fractions`: the fraction of the cell area each sub-column covers (dimensionless)
- `shortwave_ratios`: the ratio of each sub-column's surface shortwave to the cell mean (dimensionless)

Each is a tuple with one entry per sub-column, and each entry a number or a two dimensional field.

Example
=======

```jldoctest
julia> using OceanBioME

julia> subcolumns = SubcolumnPAR(area_fractions = (0.25, 0.75), shortwave_ratios = (3.4, 0.2))
SubcolumnPAR with 2 sub-columns
```
"""
struct SubcolumnPAR{P, A, R}
                 PAR :: P
      area_fractions :: A
    shortwave_ratios :: R
end

function SubcolumnPAR(; area_fractions, shortwave_ratios)
    indexable(weight) = weight isa Number ? ConstantField(weight) : weight

    return SubcolumnPAR(nothing, map(indexable, area_fractions), map(indexable, shortwave_ratios))
end

@inline Base.getindex(light::SubcolumnPAR, i, j, k) = @inbounds light.PAR[i, j, k]

"""
    subcolumn_values(PAR, i, j, k)

`PAR[i, j, k]` (W/m²), keeping its sub-columns when `PAR` is a [`SubcolumnPAR`](@ref), to pass to
`subcolumn_average`.
"""
@inline subcolumn_values(PAR, i, j, k) = @inbounds PAR[i, j, k]

@inline subcolumn_values(light::SubcolumnPAR, i, j, k) =
    SubcolumnPAR(@inbounds(light.PAR[i, j, k]),
                 map(φ -> @inbounds(φ[i, j, k]), light.area_fractions),
                 map(r -> @inbounds(r[i, j, k]), light.shortwave_ratios))

"""
    subcolumn_average(rate, light...)

`rate(light...)` or, when the `light` (W/m²) is split between sub-columns, the area weighted mean of
`rate` with every argument taken in the same sub-column, `Σₙ φₙ rate(rₙ light...)`, where `φₙ` and
`rₙ` are the area fraction and shortwave ratio of sub-column `n`.
"""
@inline subcolumn_average(rate, light...) = rate(light...)

@inline function subcolumn_average(rate, light::SubcolumnPAR, other_light::SubcolumnPAR...)
    subcolumn_rate(φ, r) = φ * rate(light.PAR * r, map(I -> I.PAR * r, other_light)...)

    return sum(map(subcolumn_rate, light.area_fractions, light.shortwave_ratios))
end

with_subcolumns(field, ::Nothing) = field
with_subcolumns(field, subcolumns::SubcolumnPAR) = SubcolumnPAR(field, subcolumns.area_fractions, subcolumns.shortwave_ratios)

adapt_structure(to, light::SubcolumnPAR) =
    SubcolumnPAR(adapt(to, light.PAR), adapt(to, light.area_fractions), adapt(to, light.shortwave_ratios))

summary(light::SubcolumnPAR) = string("SubcolumnPAR with ", length(light.area_fractions), " sub-columns")
show(io::IO, light::SubcolumnPAR) = print(io, summary(light))
