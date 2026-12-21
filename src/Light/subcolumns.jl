"""
    SubcolumnPAR(; area_fractions, shortwave_ratios)

Photosynthetically active radiation split between sub-columns of each water column, for example
open water and water under sea ice. Sub-column `n` covers the fraction `area_fractions[n]` of the
cell and receives `shortwave_ratios[n]` times the cell mean surface shortwave. The attenuation is
shared, so the light in sub-column `n` is `shortwave_ratios[n] * PAR`.

Given as `subcolumns` to [`SingleBandPhotosyntheticallyActiveRadiation`](@ref), whose `PAR` and
`PAR_interface` auxiliary fields are then each a `SubcolumnPAR` field holding the mean light. Indexing
one returns the mean light. A rate which is not linear in light is averaged over the sub-columns with
`subcolumn_average(rate, subcolumn_light(PAR, i, j, k))`.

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
struct SubcolumnPAR{LX, LY, LZ, G, T, P, A, R} <: AbstractField{LX, LY, LZ, G, T, 3}
                 PAR :: P
      area_fractions :: A
    shortwave_ratios :: R
                grid :: G

    SubcolumnPAR{LX, LY, LZ}(PAR::P, area_fractions::A, shortwave_ratios::R, grid::G) where {LX, LY, LZ, P, A, R, G} =
        new{LX, LY, LZ, G, eltype(PAR), P, A, R}(PAR, area_fractions, shortwave_ratios, grid)
end

SubcolumnPAR(; area_fractions, shortwave_ratios) =
    SubcolumnPAR{Nothing, Nothing, Nothing}(nothing, area_fractions, shortwave_ratios, nothing)

@inline Base.getindex(light::SubcolumnPAR, i, j, k) = @inbounds light.PAR[i, j, k]

"""
    subcolumn_light(PAR, i, j, k)

`PAR[i, j, k]` (W/m²), keeping its sub-columns when `PAR` is a [`SubcolumnPAR`](@ref), to pass to
`subcolumn_average`.
"""
@inline subcolumn_light(PAR, i, j, k) = @inbounds PAR[i, j, k]

@inline subcolumn_light(light::SubcolumnPAR, i, j, k) =
    SubcolumnPAR{Nothing, Nothing, Nothing}(@inbounds(light.PAR[i, j, k]),
                                            map(φ -> @inbounds(φ[i, j, k]), light.area_fractions),
                                            map(r -> @inbounds(r[i, j, k]), light.shortwave_ratios),
                                            nothing)

"""
    subcolumn_average(rate, light...)

`rate(light...)` or, when the `light` (W/m²) is split between sub-columns, the area weighted mean of
`rate` with every argument taken in the same sub-column, `Σₙ φₙ rate(rₙ light...)`, where `φₙ` and
`rₙ` are the area fraction and shortwave ratio of sub-column `n`.
"""
@inline subcolumn_average(rate, light...) = rate(light...)

@inline function subcolumn_average(rate, light::SubcolumnPAR, other_light::SubcolumnPAR...)
    # a sub-column with no area is skipped, as its rate need not be finite
    @inline function subcolumn_rate(φ, r)
        weighted_rate = φ * rate(light.PAR * r, map(I -> I.PAR * r, other_light)...)

        return ifelse(φ == 0, zero(weighted_rate), weighted_rate)
    end

    return sum(map(subcolumn_rate, light.area_fractions, light.shortwave_ratios))
end

convert_weights(FT, ::Nothing) = nothing

function convert_weights(FT, subcolumns::SubcolumnPAR)
    convert_weight(weight) = weight isa Number ? ConstantField(convert(FT, weight)) : weight

    return SubcolumnPAR(area_fractions = map(convert_weight, subcolumns.area_fractions),
                        shortwave_ratios = map(convert_weight, subcolumns.shortwave_ratios))
end

with_subcolumns(field, ::Nothing) = field

with_subcolumns(field::Field, subcolumns::SubcolumnPAR) =
    SubcolumnPAR{location(field)...}(field, subcolumns.area_fractions, subcolumns.shortwave_ratios, field.grid)

# the light model adapted for a kernel holds the field's data
with_subcolumns(data, subcolumns::SubcolumnPAR) =
    SubcolumnPAR{Nothing, Nothing, Nothing}(data, subcolumns.area_fractions, subcolumns.shortwave_ratios, nothing)

Oceananigans.Fields.interior(light::SubcolumnPAR, indices...) = interior(light.PAR, indices...)
Oceananigans.Fields.Field(light::SubcolumnPAR; indices = light.PAR.indices, kw...) = Field(light.PAR; indices)

adapt_structure(to, light::SubcolumnPAR) =
    SubcolumnPAR{location(light)...}(adapt(to, light.PAR),
                                     adapt(to, light.area_fractions),
                                     adapt(to, light.shortwave_ratios),
                                     adapt(to, light.grid))

summary(light::SubcolumnPAR) = string("SubcolumnPAR with ", length(light.area_fractions), " sub-columns")
show(io::IO, light::SubcolumnPAR) = print(io, summary(light))
