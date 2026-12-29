"""
    ImplicitBacterialRemineralisation(grid;
                                      dissolved_organic_carbon = :DOC,
                                      rate_per_bacterial_carbon = 0.4 / day,
                                      minimum_rate = 2.74e-4 / day,
                                      nitrogen_half_saturation = 3e-7 * 1e6 * 16 / 117,
                                      ammonium_preference = 5,
                                      phosphate_half_saturation = 3e-7 * 1e6 / 117,
                                      iron_half_saturation = 3e-11 * 1e6,
                                      dissolved_organic_carbon_half_saturation = 417e-6 * 1e6,
                                      bacterial_carbon_coefficient = 0.6,
                                      bacterial_carbon_exponent = 0.6,
                                      depth_exponent = 0.683,
                                      mixed_layer = 0,
                                      euphotic_depth = 0,
                                      zooplankton = nothing,
                                      iron_uptake = nothing,
                                      regularisation = eps() / 2)

The remineralisation rate of a dissolved class of a [`DissolvedParticulate`](@ref), given as its
`dissolved_remineralisation_rate`, by bacteria which are not a tracer, as PISCES's (`p4zrem.F90:95-114` and
`p4zlim.F90:144-159`, NEMO 4.2):

    max(rate_per_bacterial_carbon × L × B, minimum_rate),

where the bacterial carbon `B` (mmol C/m³) is `bacterial_carbon_coefficient × Z ^ bacterial_carbon_exponent` of the
zooplankton carbon `Z` (mmol C/m³) above the depth `D`, the deepest of the depths of the `mixed_layer` and the
`euphotic_depth` and of the top cell's centre, and below it that of the cell above `D` times
`(D / depth) ^ depth_exponent`. It is recomputed in the detritus's `update_biogeochemical_state!` and held in its
`bacterial_carbon` field. The limitation by the nutrients and the dissolved organic carbon `C` (the tracer named
`dissolved_organic_carbon`) is

    L = min(Lₙ, Lₚ, L_Fe) × C / (K_C + C)

with `Lₙ = (NO₃ + NH₄) / (Kₙ + NO₃ + NH₄) × (p lₙₕ₄ + lₙₒ₃) / (lₙₒ₃ + p lₙₕ₄)`, `lₓ = x / (Kₙ + x)` and the
`ammonium_preference` `p`, `Lₚ = PO₄ / (Kₚ + PO₄)` and `L_Fe = Fe / (K_Fe + Fe)`, reading the tracers `NO₃`, `NH₄`, `PO₄` and
`Fe`. The defaults are PISCES's.

With an `iron_uptake`, a [`ImplicitBacterialIronUptake`](@ref), the bacteria also take up dissolved iron into the iron
carried by the particulate classes of the detritus (its `particulate_iron`).

Keyword Arguments
=================

- `dissolved_organic_carbon`: the name of the class
- `rate_per_bacterial_carbon`: (1/s per mmol C/m³; PISCES's `xremikc` per day per μmol C/L)
- `minimum_rate`: (1/s)
- `nitrogen_half_saturation`: of the nitrate and ammonium (mmol N/m³; PISCES's `concbno3`)
- `ammonium_preference`: how many times more the ammonium counts than the nitrate
- `phosphate_half_saturation`: (mmol P/m³; PISCES's `concbnh4`, which it uses for the phosphate)
- `iron_half_saturation`: (mmol Fe/m³; PISCES's `concbfe`)
- `dissolved_organic_carbon_half_saturation`: (mmol C/m³; PISCES's `xkdoc`)
- `bacterial_carbon_coefficient`: ((mmol C/m³)^(1 - bacterial_carbon_exponent))
- `bacterial_carbon_exponent`, `depth_exponent`
- `mixed_layer`: a [`MixedLayerProperties`](@ref OceanBioME.MixedLayerProperties), or the mixed layer depth (m)
- `euphotic_depth`: an [`EuphoticDepth`](@ref OceanBioME.Light.EuphoticDepth), or the euphotic depth (m)
- `zooplankton`: the zooplankton carbon (mmol C/m³), a number, a field, or a function called as
  `Z(i, j, k, grid, bgc, fields, auxiliary_fields)`, or `nothing` for the plankton's `zooplankton_carbon`
- `iron_uptake`: `nothing`, or a [`ImplicitBacterialIronUptake`](@ref)
- `regularisation`: added to the sum of the nitrogen limitations which divides
"""
struct ImplicitBacterialRemineralisation{FT, B, D, M, E, Z, I}
                   dissolved_organic_carbon :: D
                  rate_per_bacterial_carbon :: FT # 1/s / (mmol C/m³)
                               minimum_rate :: FT # 1/s
                   nitrogen_half_saturation :: FT # mmol N/m³
                        ammonium_preference :: FT
                  phosphate_half_saturation :: FT # mmol P/m³
                       iron_half_saturation :: FT # mmol Fe/m³
    dissolved_organic_carbon_half_saturation :: FT # mmol C/m³
               bacterial_carbon_coefficient :: FT
                  bacterial_carbon_exponent :: FT
                             depth_exponent :: FT
                                mixed_layer :: M
                             euphotic_depth :: E
                                zooplankton :: Z  # mmol C/m³
                                iron_uptake :: I
                             regularisation :: FT
                           bacterial_carbon :: B  # mmol C/m³
end

function ImplicitBacterialRemineralisation(grid::AbstractGrid{FT};
                                           dissolved_organic_carbon = :DOC,
                                           rate_per_bacterial_carbon = 0.4 / day,                    # 1/s / (mmol C/m³) (xremikc)
                                           minimum_rate = 2.74e-4 / day,                             # 1/s (p4zrem.F90:113)
                                           nitrogen_half_saturation = 3e-7 * 1e6 * 16 / 117,         # mmol N/m³ (concbno3)
                                           ammonium_preference = 5,                                  # (p4zlim.F90:148)
                                           phosphate_half_saturation = 3e-7 * 1e6 / 117,             # mmol P/m³ (concbnh4)
                                           iron_half_saturation = 3e-11 * 1e6,                       # mmol Fe/m³ (concbfe)
                                           dissolved_organic_carbon_half_saturation = 417e-6 * 1e6,  # mmol C/m³ (xkdoc)
                                           bacterial_carbon_coefficient = 0.6,                       # (p4zrem.F90:98)
                                           bacterial_carbon_exponent = 0.6,                          # (p4zrem.F90:98)
                                           depth_exponent = 0.683,                                   # (p4zrem.F90:103)
                                           mixed_layer = 0,                                          # m
                                           euphotic_depth = 0,                                       # m
                                           zooplankton = nothing,                                    # mmol C/m³
                                           iron_uptake = nothing,
                                           regularisation = eps() / 2) where FT                      # (rtrn)

    return ImplicitBacterialRemineralisation(Val(dissolved_organic_carbon),
                                             convert(FT, rate_per_bacterial_carbon), convert(FT, minimum_rate),
                                             convert(FT, nitrogen_half_saturation), convert(FT, ammonium_preference),
                                             convert(FT, phosphate_half_saturation), convert(FT, iron_half_saturation),
                                             convert(FT, dissolved_organic_carbon_half_saturation),
                                             convert(FT, bacterial_carbon_coefficient), convert(FT, bacterial_carbon_exponent),
                                             convert(FT, depth_exponent),
                                             convert_parameter(FT, mixed_layer), convert_parameter(FT, euphotic_depth),
                                             convert_parameter(FT, zooplankton), iron_uptake, convert(FT, regularisation), CenterField(grid))
end

Adapt.adapt_structure(to, r::ImplicitBacterialRemineralisation) =
    ImplicitBacterialRemineralisation(r.dissolved_organic_carbon, r.rate_per_bacterial_carbon, r.minimum_rate,
                                      r.nitrogen_half_saturation, r.ammonium_preference, r.phosphate_half_saturation,
                                      r.iron_half_saturation, r.dissolved_organic_carbon_half_saturation,
                                      r.bacterial_carbon_coefficient, r.bacterial_carbon_exponent, r.depth_exponent,
                                      adapt(to, r.mixed_layer), adapt(to, r.euphotic_depth), adapt(to, r.zooplankton),
                                      adapt(to, r.iron_uptake), r.regularisation, adapt(to, r.bacterial_carbon))

# the limitation of the bacteria by the nutrients, PISCES's `xlimbacl`, and by the dissolved organic carbon (p4zlim.F90:144-159)
@inline function bacterial_limitations(r::ImplicitBacterialRemineralisation{<:Any, <:Any, Val{C}}, i, j, k, fields) where C
    NO₃ = @inbounds fields.NO₃[i, j, k]
    NH₄ = @inbounds fields.NH₄[i, j, k]
    PO₄ = @inbounds fields.PO₄[i, j, k]
    Fe  = @inbounds fields.Fe[i, j, k]
    DOC = @inbounds fields[C][i, j, k]

    Kₙ, p = r.nitrogen_half_saturation, r.ammonium_preference

    total = (NO₃ + NH₄) / (Kₙ + NO₃ + NH₄)
    lₙₕ₄ = NH₄ / (Kₙ + NH₄)
    lₙₒ₃ = NO₃ / (Kₙ + NO₃)

    Lₙ = total * (p * lₙₕ₄ + lₙₒ₃) / (lₙₒ₃ + p * lₙₕ₄ + r.regularisation)
    Lₚ = PO₄ / (PO₄ + r.phosphate_half_saturation)
    Lᶠᵉ = Fe / (r.iron_half_saturation + Fe)
    Lᶜ = DOC / (r.dissolved_organic_carbon_half_saturation + DOC)

    return min(Lₙ, Lₚ, Lᶠᵉ), Lᶜ
end

# PISCES's `xlimbac`
@inline bacterial_limitation(r::ImplicitBacterialRemineralisation, i, j, k, fields) = prod(bacterial_limitations(r, i, j, k, fields))

@inline (r::ImplicitBacterialRemineralisation)(i, j, k, grid, bgc, fields, auxiliary_fields) =
    max(r.rate_per_bacterial_carbon * bacterial_limitation(r, i, j, k, fields) * @inbounds(r.bacterial_carbon[i, j, k]),
        r.minimum_rate)

@inline zooplankton(::Nothing, i, j, k, grid, bgc, fields, auxiliary_fields) =
    zooplankton_carbon(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

@inline zooplankton(Z, i, j, k, grid, bgc, fields, auxiliary_fields) = local_value(Z, i, j, k, grid, bgc, fields, auxiliary_fields)

# PISCES's `zdepbac` (p4zrem.F90:95-106)
@kernel function _compute_bacterial_carbon!(r, grid, bgc, fields, auxiliary_fields, Nz)
    i, j = @index(Global, NTuple)

    top_depth = - znode(i, j, Nz, grid, Center(), Center(), Center())
    D = max(mixed_layer_depth(i, j, r.mixed_layer), euphotic_depth(i, j, r.euphotic_depth), top_depth)

    surface_carbon = zero(grid)

    for k in Nz:-1:1
        depth = - znode(i, j, k, grid, Center(), Center(), Center())
        Z = zooplankton(r.zooplankton, i, j, k, grid, bgc, fields, auxiliary_fields)

        above = depth < D
        surface_carbon = ifelse(above, r.bacterial_carbon_coefficient * Z ^ r.bacterial_carbon_exponent, surface_carbon)

        @inbounds r.bacterial_carbon[i, j, k] = surface_carbon * ifelse(above, one(depth), (D / depth) ^ r.depth_exponent)
        update_uptake_efficiency!(r.iron_uptake, i, j, k, above, D / depth)
    end
end

compute_remineralisation_rates!(model, rates::Tuple, detritus, bgc) =
    foreach(rate -> compute_remineralisation_rates!(model, rate, detritus, bgc), rates)

function compute_remineralisation_rates!(model, r::ImplicitBacterialRemineralisation, detritus, bgc)
    grid = model.grid

    launch!(architecture(grid), grid, :xy, _compute_bacterial_carbon!, r, grid, bgc, fields(model),
            biogeochemical_auxiliary_fields(model.biogeochemistry), size(grid, 3))

    fill_halo_regions!(r.bacterial_carbon)

    return nothing
end

"""
    ImplicitBacterialIronUptake(grid; iron_carbon_ratio = 60e-6,
                                      maximum_rate = 0.6 / day,
                                      temperature_sensitivity = 0.0631,
                                      iron_half_saturation = 4e-10 * 1e6,
                                      efficiency = 0.3,
                                      efficiency_depth_exponent = 0.6,
                                      particulate_fractions = (POC = 0.08, GOC = 0.02))

The uptake of dissolved iron by the bacteria of an [`ImplicitBacterialRemineralisation`](@ref), its `iron_uptake`, as
PISCES's (`p4zrem.F90:177-189`, NEMO 4.2). The bacteria's iron demand is

    iron_carbon_ratio × maximum_rate × exp(temperature_sensitivity × T) × Lₙ × Fe / (K + Fe) × E × B,

where `Lₙ` is the bacteria's limitation by the nutrients (without the dissolved organic carbon), `Fe` the dissolved
iron, `K` the `iron_half_saturation`, `B` the bacterial carbon, and `E` the `efficiency` above the depth `D` below
which the bacterial carbon falls, and `efficiency × (D / depth) ^ efficiency_depth_exponent` below it, held in the
`uptake_efficiency` field. Each particulate class named in `particulate_fractions` takes its fraction of the demand
from the dissolved iron, into the iron it carries; PISCES's are 0.08 and 0.02 of the demand, so a
tenth of it is taken.

Keyword Arguments
=================

- `iron_carbon_ratio`: of the bacteria (mol Fe / mol C; PISCES's `feratb`)
- `maximum_rate`: 1/s
- `temperature_sensitivity`: 1/°C
- `iron_half_saturation`: mmol Fe/m³ (PISCES's `xkferb`)
- `efficiency`, `efficiency_depth_exponent`
- `particulate_fractions`: a `NamedTuple` by particulate class of the fraction of the demand it takes
"""
struct ImplicitBacterialIronUptake{FT, P, E}
            iron_carbon_ratio :: FT # mol Fe / mol C
                 maximum_rate :: FT # 1/s
      temperature_sensitivity :: FT # 1/°C
         iron_half_saturation :: FT # mmol Fe/m³
                   efficiency :: FT
    efficiency_depth_exponent :: FT
        particulate_fractions :: P
            uptake_efficiency :: E
end

function ImplicitBacterialIronUptake(grid::AbstractGrid{FT}; iron_carbon_ratio = 60e-6,           # mol Fe / mol C (feratb)
                                                             maximum_rate = 0.6 / day,            # 1/s (p4zrem.F90:181)
                                                             temperature_sensitivity = 0.0631,    # 1/°C (p4zint.F90:48)
                                                             iron_half_saturation = 4e-10 * 1e6,  # mmol Fe/m³ (xkferb)
                                                             efficiency = 0.3,                    # (p4zrem.F90:100)
                                                             efficiency_depth_exponent = 0.6,     # (p4zrem.F90:104)
                                                             particulate_fractions = (POC = 0.08, GOC = 0.02)) where FT # (p4zrem.F90:188-189)

    return ImplicitBacterialIronUptake(convert(FT, iron_carbon_ratio), convert(FT, maximum_rate), convert(FT, temperature_sensitivity),
                                       convert(FT, iron_half_saturation), convert(FT, efficiency), convert(FT, efficiency_depth_exponent),
                                       map(f -> convert(FT, f), particulate_fractions), CenterField(grid))
end

Adapt.@adapt_structure ImplicitBacterialIronUptake

@inline update_uptake_efficiency!(::Nothing, i, j, k, above, depth_ratio) = nothing

@inline update_uptake_efficiency!(u::ImplicitBacterialIronUptake, i, j, k, above, depth_ratio) =
    @inbounds u.uptake_efficiency[i, j, k] = u.efficiency * ifelse(above, one(depth_ratio), depth_ratio ^ u.efficiency_depth_exponent)

@inline bacterial_particulate_iron(i, j, k, grid, r::ImplicitBacterialRemineralisation, class, bgc, fields, auxiliary_fields) =
    bacterial_particulate_iron(i, j, k, grid, r.iron_uptake, r, class, fields)

@inline bacterial_particulate_iron(i, j, k, grid, ::Nothing, r, class, fields) = zero(grid)

# the fraction of the demand the class takes, none for a class not named
@inline @generated class_fraction(fractions::NamedTuple{names}, ::Val{class}) where {names, class} =
    class in names ? :(fractions.$class) : 0

@inline function bacterial_particulate_iron(i, j, k, grid, u::ImplicitBacterialIronUptake, r, class, fields)
    T  = @inbounds fields.T[i, j, k]
    Fe = @inbounds fields.Fe[i, j, k]

    demand = u.iron_carbon_ratio * u.maximum_rate * exp(u.temperature_sensitivity * T) *
             first(bacterial_limitations(r, i, j, k, fields)) * Fe / (u.iron_half_saturation + Fe) *
             @inbounds(u.uptake_efficiency[i, j, k] * r.bacterial_carbon[i, j, k])

    return class_fraction(u.particulate_fractions, class) * demand
end
