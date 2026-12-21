
#####
##### Separate nitrogen and ammonia
#####
# this can model how you might make e.g. a complicated iron cycle
"""
    NitrateAmmonia{FT}(; nitrification_rate = 5.8e-7, nitrification_light_limit = nothing)
    NitrateAmmonia(; kwargs...)

A nitrogen component for the `nitrogen` slot of [`Nutrients`](@ref) that resolves nitrate (`NO₃`) and
ammonia (`NH₄`) as separate tracers, with ammonia converted to nitrate by nitrification. Plankton may
then take up nitrate and ammonia independently and preferentially.

With a `nitrification_light_limit` there is no nitrification where the `PAR` at the bottom face of the cell is at or
above the limit, all of it where the `PAR` at the top face is at or below the limit, and between the two the
fraction `log(PAR_bottom / limit) / log(PAR_bottom / PAR_top)` of it, as in MARBL's `compute_nitrif`. The model's
light attenuation must then record `PAR` at the cell faces (an `interface_field`), and when the light is split
between sub-columns (a [`SubcolumnPAR`](@ref OceanBioME.Light.SubcolumnPAR)) the fraction is averaged over them.

Keyword Arguments
=================

- `nitrification_rate`: the rate at which ammonia is nitrified to nitrate (1/s; MARBL's `parm_kappa_nitrif` is 0.06/day)
- `nitrification_light_limit`: the `PAR` above which there is no nitrification (W/m²; MARBL's `parm_nitrif_par_lim`
  is 1), or `nothing` (the default) for nitrification in any light
"""
struct NitrateAmmonia{FT, L}
           nitrification_rate :: FT # 1/s
    nitrification_light_limit :: L  # W/m²
end

function NitrateAmmonia{FT}(; nitrification_rate = 5.8e-7,                 # 1/s
                              nitrification_light_limit = nothing) where FT # W/m²

    return NitrateAmmonia(convert(FT, nitrification_rate), convert(Union{Nothing, FT}, nitrification_light_limit))
end

NitrateAmmonia(; kwargs...) = NitrateAmmonia{Float64}(; kwargs...)

Base.summary(::NitrateAmmonia) = string("NitrateAmmonia (:NO₃, :NH₄)")
function Base.show(io::IO, na::NitrateAmmonia)
    msg = summary(na) * "\n"

    msg *= "└── nitrification rate: $(na.nitrification_rate)/s"
    print(io, msg)

    return nothing
end

required_biogeochemical_tracers(::NitrateAmmonia) = (:NO₃, :NH₄)

const NitrateAmmoniaNPD{FT} = NutrientsPlanktonDetritus{FT, <:Nutrients{<:NitrateAmmonia}}

@inline (bgc::NitrateAmmoniaNPD)(i, j, k, grid, val_name::Val{:NH₄}, clock, fields, auxiliary_fields) = (
    inorganic_nitrogen_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
  + inorganic_nitrogen_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)
  - nutrient_uptake(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
  - nitrification(i, j, k, grid, bgc.nutrients.nitrogen, fields, auxiliary_fields)
)

@inline (bgc::NitrateAmmoniaNPD)(i, j, k, grid, val_name::Val{:NO₃}, clock, fields, auxiliary_fields) = (
    nitrification(i, j, k, grid, bgc.nutrients.nitrogen, fields, auxiliary_fields)
  - nutrient_uptake(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
  - denitrification(i, j, k, grid, bgc.oxygen, bgc, fields, auxiliary_fields)
)

@inline nitrification(i, j, k, grid, nutrients::NitrateAmmonia, fields, auxiliary_fields) =
    @inbounds fields.NH₄[i, j, k] * nutrients.nitrification_rate *
              nitrification_light_fraction(i, j, k, nutrients.nitrification_light_limit, auxiliary_fields)

@inline nitrification_light_fraction(i, j, k, ::Nothing, auxiliary_fields) = 1

# MARBL's `compute_nitrif` (marbl_interior_tendency_mod.F90, cesm2.2), whose `-KPARdz` is `log(PAR_bottom / PAR_top)`
@inline function nitrification_light_fraction(i, j, k, limit, auxiliary_fields)
    top_light    = subcolumn_light(auxiliary_fields.PAR_interface, i, j, k + 1)
    bottom_light = subcolumn_light(auxiliary_fields.PAR_interface, i, j, k)

    fraction(top, bottom) = ifelse(bottom < limit,
                                   ifelse(top > limit, log(bottom / limit) / log(bottom / top), one(bottom)),
                                   zero(bottom))

    return subcolumn_average(fraction, top_light, bottom_light)
end
