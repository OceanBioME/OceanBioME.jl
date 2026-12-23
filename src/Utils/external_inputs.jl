"""
    DustDissolution(dust_deposition;
                    mass_fraction,
                    molar_mass,
                    soluble_fraction = 0.03,
                    dissolution_length = 500,
                    top_cell_dissolution = false,
                    depth = nothing)

The release of an element from dust deposited at the surface which sinks and dissolves through the water column, as
a discrete form forcing function, `Forcing(DustDissolution(...); discrete_form = true)`, for the tracer of that
element (mmol m⁻³ s⁻¹):

    F₀ × mass_fraction / molar_mass × soluble_fraction / dissolution_length × exp(-z / dissolution_length)

where `F₀` is the surface dust deposition (kg m⁻² s⁻¹) and `z` the depth of the cell. Nothing is released in the top
cell unless `top_cell_dissolution`. This is how PISCES releases iron, phosphate and silicate from dust below the surface
level (`p4z_bc`, `p4zbc.F90:85-131`, NEMO 4.2), with a dissolution length of 250 days times the dust sinking speed
`wdust` and the mass fractions and molar masses

| element | `mass_fraction` | `molar_mass` (kg / mmol) |
|---|---|---|
| iron | `mfrac` (0.035) | 55.85e-6 |
| phosphate | 1e-3 / 117 | 31e-6 |
| silicate | 0.269 | 28e-6 |

PISCES adds the phosphorus of the dust (a mass fraction of 1e-3) to its phosphate, which it holds in carbon units at 117
mol C per mol P, so it adds 1/117 of it in phosphorus; that is its fraction above.

`dust_deposition` may be anything the boundary condition `getbc` interface accepts (a number, a two dimensional
`Field`, a `FieldTimeSeries`, ...).

Keyword Arguments
=================

- `mass_fraction`: of the element in the dust
- `molar_mass`: of the element (kg / mmol)
- `soluble_fraction`: of the element which dissolves as the dust sinks
- `dissolution_length`: the e-folding depth of the dissolution (m)
- `top_cell_dissolution`: whether the element is released in the top cell
- `depth`: `nothing` for the depth of the cell centres, or a field of the depth (m) at which each cell's release is
  evaluated (PISCES evaluates it at its T points, which are not the centres of its cells)
"""
struct DustDissolution{DF, FT, D} <: Function
         dust_deposition :: DF
           mass_fraction :: FT # –
              molar_mass :: FT # kg / mmol
        soluble_fraction :: FT # –
      dissolution_length :: FT # m
    top_cell_dissolution :: Bool
                   depth :: D
end

DustDissolution(dust_deposition; mass_fraction, molar_mass, soluble_fraction = 0.03, dissolution_length = 500,
                top_cell_dissolution = false, depth = nothing) =
    DustDissolution(dust_deposition, promote(mass_fraction, molar_mass, soluble_fraction, dissolution_length)...,
                    top_cell_dissolution, depth)

adapt_structure(to, d::DustDissolution) =
    DustDissolution(adapt(to, d.dust_deposition), d.mass_fraction, d.molar_mass, d.soluble_fraction, d.dissolution_length,
                    d.top_cell_dissolution, adapt(to, d.depth))

summary(::DustDissolution) = "DustDissolution"

@inline cell_depth(i, j, k, grid, ::Nothing) = - znode(i, j, k, grid, Center(), Center(), Center())
@inline cell_depth(i, j, k, grid, depth) = @inbounds depth[i, j, k]

@inline function (d::DustDissolution)(i, j, k, grid, clock, model_fields)
    F₀ = getbc(d.dust_deposition, i, j, grid, clock, model_fields)
    λ = d.dissolution_length
    z = cell_depth(i, j, k, grid, d.depth)

    release = F₀ * d.mass_fraction / d.molar_mass * d.soluble_fraction / λ * exp(-z / λ)

    return ifelse((k == size(grid, 3)) & !d.top_cell_dissolution, zero(release), release)
end

"""
    InorganicParticulateIronSource(light;
                                   maximum_rate = 1.2e-6 / day,
                                   iron_half_saturation = 2e-5,
                                   light_saturation = 30,
                                   sea_ice_concentration = nothing)

A source of dissolved iron which saturates with the light and falls as the dissolved iron rises, as a discrete form
forcing function, `Forcing(InorganicParticulateIronSource(...); discrete_form = true)`, for the tracer `Fe`
(mmol Fe m⁻³ s⁻¹):

    maximum_rate × K / (K + Fe) × (1 - exp(-PAR / light_saturation)) × (1 - c)

where `K` is the `iron_half_saturation`, `PAR` the field `light` and `c` the `sea_ice_concentration`. No pool of
particulate iron is tracked: the iron comes from outside the model. PISCES adds this iron with its nitrogen fixation,
describing it as iron from particulate inorganic iron (`p4z_sed`, `p4zsed.F90:224,239-240`, NEMO 4.2), with its daily
mean PAR and `diazolight` as the light saturation.

Keyword Arguments
=================

- `maximum_rate`: (mmol Fe m⁻³ s⁻¹; PISCES's is 0.003 × 4e-10 mol Fe / L per day)
- `iron_half_saturation`: (mmol Fe / m³; PISCES's is 2e-11 mol Fe / L)
- `light_saturation`: (W / m²)
- `sea_ice_concentration`: the fraction of the cell area covered by sea ice, a number or a two dimensional `Field`, or
  `nothing` (the default) for none
"""
struct InorganicParticulateIronSource{FT, L, I} <: Function
              maximum_rate :: FT # mmol Fe m⁻³ s⁻¹
      iron_half_saturation :: FT # mmol Fe / m³
          light_saturation :: FT # W / m²
                     light :: L
     sea_ice_concentration :: I
end

InorganicParticulateIronSource(light; maximum_rate = 1.2e-6 / day, iron_half_saturation = 2e-5, light_saturation = 30,
                               sea_ice_concentration = nothing) =
    InorganicParticulateIronSource(promote(maximum_rate, iron_half_saturation, light_saturation)..., light, sea_ice_concentration)

adapt_structure(to, s::InorganicParticulateIronSource) =
    InorganicParticulateIronSource(s.maximum_rate, s.iron_half_saturation, s.light_saturation, adapt(to, s.light),
                                   adapt(to, s.sea_ice_concentration))

summary(::InorganicParticulateIronSource) = "InorganicParticulateIronSource"

@inline function (s::InorganicParticulateIronSource)(i, j, k, grid, clock, model_fields)
    Fe = @inbounds model_fields.Fe[i, j, k]
    PAR = @inbounds s.light[i, j, k]
    K = s.iron_half_saturation

    return s.maximum_rate * K / (K + Fe) * (1 - exp(-PAR / s.light_saturation)) *
           (1 - getbc(s.sea_ice_concentration, i, j, grid))
end

"""
    DissolvedOrganicPhosphateRelease(; rate = 0.001 / day,
                                       phosphate_half_saturation = 3 / 117,
                                       phosphorus_carbon_ratio = 1 / 117,
                                       organic_carbon = :DOC)

A release of phosphate in proportion to the dissolved organic carbon, as a discrete form forcing function,
`Forcing(DissolvedOrganicPhosphateRelease(...); discrete_form = true)`, for the tracer `PO₄` (mmol P m⁻³ s⁻¹):

    rate × phosphorus_carbon_ratio × DOC × K / (K + PO₄)

where `DOC` is the tracer `organic_carbon` (mmol C / m³) and `K` the `phosphate_half_saturation`. It takes nothing from
the dissolved organic carbon, so it adds phosphorus to the model. PISCES adds this phosphate with its nitrogen fixation
(`p4z_sed`, `p4zsed.F90:264-265`, NEMO 4.2), with its diatoms' ammonium half saturation `concdnh4` as `K` (both in its
carbon units, so the ratio of the two is the same in phosphorus).

Keyword Arguments
=================

- `rate`: (1/s)
- `phosphate_half_saturation`: (mmol P / m³)
- `phosphorus_carbon_ratio`: of the phosphate released per organic carbon (mol P / mol C)
- `organic_carbon`: the name of the tracer of the organic carbon
"""
struct DissolvedOrganicPhosphateRelease{FT, C} <: Function
                         rate :: FT # 1/s
    phosphate_half_saturation :: FT # mmol P / m³
      phosphorus_carbon_ratio :: FT # mol P / mol C
               organic_carbon :: Val{C}
end

DissolvedOrganicPhosphateRelease(; rate = 0.001 / day, phosphate_half_saturation = 3 / 117, phosphorus_carbon_ratio = 1 / 117,
                                   organic_carbon = :DOC) =
    DissolvedOrganicPhosphateRelease(promote(rate, phosphate_half_saturation, phosphorus_carbon_ratio)..., Val(organic_carbon))

summary(::DissolvedOrganicPhosphateRelease) = "DissolvedOrganicPhosphateRelease"

@inline function (r::DissolvedOrganicPhosphateRelease{<:Any, C})(i, j, k, grid, clock, model_fields) where C
    PO₄ = @inbounds model_fields.PO₄[i, j, k]
    DOC = @inbounds getproperty(model_fields, C)[i, j, k]
    K = r.phosphate_half_saturation

    return r.rate * r.phosphorus_carbon_ratio * DOC * K / (K + PO₄)
end
