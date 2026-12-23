using KernelAbstractions: @kernel, @index

using Oceananigans: Oceananigans, defaults
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Architectures: architecture
using Oceananigans.Fields: ZeroField
using Oceananigans.Grids: Center, Face, RectilinearGrid, znode, φnode
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans.Units: day
using Oceananigans.Utils: launch!

using OceanBioME: ImplicitSinking, ExplicitSinking
using OceanBioME.Sediments: sinking_flux, vertical_advection_scheme, calculate_bottom_indices
using ..CarbonChemistryModel: CarbonChemistry, calcium_carbonate_saturation

using .InorganicCarbonModels: AbstractInorganicCarbon, hydrostatic_pressure, alkalinity_phosphate_nitrogen_ratio
using .OxygenModels: oxygen_consumption_fraction, nitrification_oxygen_nitrogen_ratio

"""
    TEOS10Conversion()

The model's `T` and `S` are Conservative Temperature (°C) and Absolute Salinity (g/kg), which
[`BurialSediment`](@ref) converts to the in-situ temperature and practical salinity that the carbon chemistry
takes, with the TEOS-10 sea pressure at the floor.
"""
struct TEOS10Conversion end

struct BurialSediment{P, OC, ON, OP, SB, MS, D, CC, SC, FI}
               particulate_burial_intercept :: P  # –
             particulate_burial_coefficient :: P  # –
         particulate_burial_half_saturation :: P  # mmol C m⁻² s⁻¹
            maximum_organic_burial_fraction :: P  # –
               calcite_saturation_threshold :: P  # –
          saturated_calcite_burial_fraction :: P  # –
                       iron_return_fraction :: P  # –
          organic_carbon_burial_coefficient :: OC # –
        organic_nitrogen_burial_coefficient :: ON # –
      organic_phosphorus_burial_coefficient :: OP # –
                  silica_burial_coefficient :: SB # –
             maximum_silica_burial_fraction :: MS # –
    sedimentary_denitrification_coefficient :: D  # mol N / mol C
                           carbon_chemistry :: CC
                        seawater_conversion :: SC
                              floor_indices :: FI
end

"""
    BurialSediment(grid;
                   particulate_burial_intercept = 0.013,
                   particulate_burial_coefficient = 0.53,
                   particulate_burial_half_saturation = 7 / day,
                   maximum_organic_burial_fraction = 0.8,
                   calcite_saturation_threshold = 0.89,
                   saturated_calcite_burial_fraction = 1,
                   iron_return_fraction = 0,
                   organic_carbon_burial_coefficient = 1,
                   organic_nitrogen_burial_coefficient = 1,
                   organic_phosphorus_burial_coefficient = 1,
                   silica_burial_coefficient = 1,
                   maximum_silica_burial_fraction = 1,
                   sedimentary_denitrification_coefficient = nothing,
                   carbon_chemistry = CarbonChemistry(eltype(grid)),
                   seawater_conversion = TEOS10Conversion())

Return a sediment for a phosphorus based [`NutrientsPlanktonDetritus`](@ref) model, or one with implicitly sinking
[`MultiElementRefractoryDissolvedParticulate`](@ref) detritus, with [`ImplicitCalciumCarbonate`](@ref) which buries
part of the organic matter, calcium carbonate and particulate iron reaching the floor as MARBL does, and returns the
rest to the floor cell. It has no state: what is buried leaves the model.

The organic burial fraction is `min(maximum_organic_burial_fraction, c (a + b F² / (h + F)²))`, where `F` is the
organic carbon reaching the floor and `c` the `organic_phosphorus_burial_coefficient`. With multi-element detritus
the `POC` is buried with `c` the `organic_carbon_burial_coefficient` and the `POP` with the
`organic_phosphorus_burial_coefficient`, `F` being the `POC` floor flux, the fraction
`organic_nitrogen_burial_coefficient` of the nitrogen of the buried carbon is buried, and of the `PSi` the fraction
`min(maximum_silica_burial_fraction, silica_burial_coefficient × f)`, with `f` 0.2 where its floor flux exceeds
2 mmol Si m⁻² d⁻¹ and 0.04 elsewhere. What of them is not buried is added to the floor cell's remineralisation of
its class. With a `sedimentary_denitrification_coefficient` the floor cell also has MARBL's sedimentary
denitrification and remineralisation by other oxidants, in place of the water column's denitrification and oxygen
consumption there. The water column's and the sediment's denitrification are scaled together so that they take no
more than the nitrate over the [`Oxygen`](@ref) component's `nitrate_depletion_timescale`.

The first seven parameters below are stored in `Ref`s and can be changed while a simulation runs. The burial
coefficients, `maximum_silica_burial_fraction` and `sedimentary_denitrification_coefficient` are stored as the numbers
given; give one as a `Ref` to change it while a simulation runs. Whether there is a
`sedimentary_denitrification_coefficient` is fixed when the sediment is built.

Keyword Arguments
=================

- `particulate_burial_intercept`: `a` of the organic burial fraction
- `particulate_burial_coefficient`: `b` of the organic burial fraction
- `particulate_burial_half_saturation`: `h` of the organic burial fraction (mmol C m⁻² s⁻¹)
- `maximum_organic_burial_fraction`: the cap on the organic burial fraction
- `calcite_saturation_threshold`: the bottom water Ω_calcite above which calcium carbonate is buried
- `saturated_calcite_burial_fraction`: the fraction of the calcium carbonate buried above that threshold
- `iron_return_fraction`: the fraction of the particulate iron and of the buried organic matter's iron which
  is released in the floor cell
- `organic_carbon_burial_coefficient`, `organic_phosphorus_burial_coefficient`: `c` of the organic burial fraction
  of the carbon and phosphorus (MARBL's `POC_bury_coeff` and `POP_bury_coeff` are 2.54 and 0.36)
- `organic_nitrogen_burial_coefficient`: the fraction of the nitrogen of the buried carbon which is buried (MARBL's
  `PON_bury_coeff` is 0.5)
- `silica_burial_coefficient`, `maximum_silica_burial_fraction`: the factor on, and the cap of, the opal burial
  fraction (MARBL's `bSi_bury_coeff` and `bSi_bury_frac_max` are 1.53 and 1)
- `sedimentary_denitrification_coefficient`: the factor on the sedimentary denitrification (mol N / mol C), or
  `nothing` for neither it nor the remineralisation by other oxidants (MARBL's `parm_sed_denitrif_coeff` is 1)
- `carbon_chemistry`: the `CarbonChemistry` which diagnoses Ω_calcite at the bottom face of the floor cell
- `seawater_conversion`: [`TEOS10Conversion`](@ref) where the model's `T` and `S` are Conservative Temperature
  and Absolute Salinity, or `nothing` where they are the in-situ temperature and practical salinity, when the
  pressure is hydrostatic or, where the model has a `pressure` field (bar), that at the floor cell's centre

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> BurialSediment(grid)
BurialSediment
├── Organic burial fraction: min(0.8, c (0.013 + 0.53 F² / (7.0 mmol C m⁻² d⁻¹ + F)²)), c = 1.0 (C), 1.0 (P)
├── Organic nitrogen burial: 1.0 of the nitrogen of the buried carbon
├── Opal burial fraction: min(1.0, 1.0 × (0.2 or 0.04))
├── Calcium carbonate burial: 1.0 where Ω_calcite > 0.89
├── Iron return fraction: 0.0
└── Sedimentary denitrification coefficient: nothing
```
"""
function BurialSediment(grid;
                        particulate_burial_intercept = 0.013,
                        particulate_burial_coefficient = 0.53,
                        particulate_burial_half_saturation = 7 / day, # mmol C m⁻² s⁻¹
                        maximum_organic_burial_fraction = 0.8,
                        calcite_saturation_threshold = 0.89,
                        saturated_calcite_burial_fraction = 1,
                        iron_return_fraction = 0,
                        organic_carbon_burial_coefficient = 1,
                        organic_nitrogen_burial_coefficient = 1,
                        organic_phosphorus_burial_coefficient = 1,
                        silica_burial_coefficient = 1,
                        maximum_silica_burial_fraction = 1,
                        sedimentary_denitrification_coefficient = nothing, # mol N / mol C
                        carbon_chemistry = CarbonChemistry(eltype(grid)),
                        seawater_conversion = TEOS10Conversion())

    FT = eltype(grid)

    return BurialSediment(Ref(convert(FT, particulate_burial_intercept)),
                          Ref(convert(FT, particulate_burial_coefficient)),
                          Ref(convert(FT, particulate_burial_half_saturation)),
                          Ref(convert(FT, maximum_organic_burial_fraction)),
                          Ref(convert(FT, calcite_saturation_threshold)),
                          Ref(convert(FT, saturated_calcite_burial_fraction)),
                          Ref(convert(FT, iron_return_fraction)),
                          burial_parameter(FT, organic_carbon_burial_coefficient),
                          burial_parameter(FT, organic_nitrogen_burial_coefficient),
                          burial_parameter(FT, organic_phosphorus_burial_coefficient),
                          burial_parameter(FT, silica_burial_coefficient),
                          burial_parameter(FT, maximum_silica_burial_fraction),
                          burial_parameter(FT, sedimentary_denitrification_coefficient),
                          carbon_chemistry,
                          seawater_conversion,
                          calculate_bottom_indices(grid))
end

burial_parameter(FT, parameter::Number) = convert(FT, parameter)
burial_parameter(FT, parameter::Ref) = parameter
burial_parameter(FT, ::Nothing) = nothing

parameter_value(::Nothing) = nothing
parameter_value(parameter) = parameter[]

# a `Ref` becomes its number, which `[]` also indexes
Adapt.adapt_structure(to, s::BurialSediment) =
    BurialSediment(s.particulate_burial_intercept[],
                   s.particulate_burial_coefficient[],
                   s.particulate_burial_half_saturation[],
                   s.maximum_organic_burial_fraction[],
                   s.calcite_saturation_threshold[],
                   s.saturated_calcite_burial_fraction[],
                   s.iron_return_fraction[],
                   s.organic_carbon_burial_coefficient[],
                   s.organic_nitrogen_burial_coefficient[],
                   s.organic_phosphorus_burial_coefficient[],
                   s.silica_burial_coefficient[],
                   s.maximum_silica_burial_fraction[],
                   parameter_value(s.sedimentary_denitrification_coefficient),
                   adapt(to, s.carbon_chemistry),
                   s.seawater_conversion,
                   adapt(to, s.floor_indices))

Base.summary(::BurialSediment) = "BurialSediment"

function Base.show(io::IO, s::BurialSediment)
    msg = summary(s) * "\n"
    msg *= "├── Organic burial fraction: min($(s.maximum_organic_burial_fraction[]), c ($(s.particulate_burial_intercept[]) + " *
           "$(s.particulate_burial_coefficient[]) F² / ($(s.particulate_burial_half_saturation[] * day) mmol C m⁻² d⁻¹ + F)²)), " *
           "c = $(s.organic_carbon_burial_coefficient[]) (C), $(s.organic_phosphorus_burial_coefficient[]) (P)\n"
    msg *= "├── Organic nitrogen burial: $(s.organic_nitrogen_burial_coefficient[]) of the nitrogen of the buried carbon\n"
    msg *= "├── Opal burial fraction: min($(s.maximum_silica_burial_fraction[]), $(s.silica_burial_coefficient[]) × (0.2 or 0.04))\n"
    msg *= "├── Calcium carbonate burial: $(s.saturated_calcite_burial_fraction[]) where Ω_calcite > $(s.calcite_saturation_threshold[])\n"
    msg *= "├── Iron return fraction: $(s.iron_return_fraction[])\n"
    msg *= "└── Sedimentary denitrification coefficient: $(parameter_value(s.sedimentary_denitrification_coefficient))"

    print(io, msg)

    return nothing
end

const ImplicitMultiElementDetritus = MultiElementRefractoryDissolvedParticulate{<:Any, <:ImplicitSinking}
const MultiElementNPD = NutrientsPlanktonDetritus{<:Any, <:Any, <:Any, <:ImplicitMultiElementDetritus}

Oceananigans.Biogeochemistry.update_biogeochemical_state!(model, sediment::BurialSediment) =
    return_unburied_floor_fluxes!(model.biogeochemistry.underlying_biogeochemistry, sediment, model)

return_unburied_floor_fluxes!(npd, sediment, model) = nothing

function return_unburied_floor_fluxes!(npd::MultiElementNPD, sediment, model)
    launch!(architecture(model.grid), model.grid, :xy, _return_unburied_floor_fluxes!,
            npd.detritus.sinking.remineralisation, model.grid, sediment, npd, floor_water_fields(model),
            burial_floor_fluxes(npd, model, sediment))

    return nothing
end

#####
##### Floor fluxes (mmol m⁻² s⁻¹, positive downward)
#####

@inline function advected_floor_flux(i, j, k, grid, advection, w, POP, floor_indices)
    kf = @inbounds floor_indices[i, j, 1]
    return sinking_flux(i, j, kf, grid, advection, w, POP)
end

organic_phosphorus_floor_flux(::ImplicitSinking, floor_fluxes, model, sediment) = floor_fluxes.POP

organic_phosphorus_floor_flux(sinking::ExplicitSinking, floor_fluxes, model, sediment) =
    floor_fluxes.POP + KernelFunctionOperation{Center, Center, Nothing}(advected_floor_flux, model.grid,
                                                                        vertical_advection_scheme(model, :POP),
                                                                        sinking.sinking_speeds.POP.w,
                                                                        model.tracers.POP, sediment.floor_indices)

function burial_floor_fluxes(npd, model, sediment)
    floor_fluxes = implicit_floor_fluxes(npd)

    return (organic_phosphorus = organic_phosphorus_floor_flux(npd.detritus.sinking, floor_fluxes, model, sediment),
            calcium_carbonate = sum(values(npd.inorganic_carbon.sinking.floor_flux)),
            particulate_iron = get(floor_fluxes, :PFe, ZeroField()))
end

function burial_floor_fluxes(npd::MultiElementNPD, model, sediment)
    floor_fluxes = implicit_floor_fluxes(npd)

    return (organic_carbon = floor_fluxes.POC,
            organic_phosphorus = floor_fluxes.POP,
            silica = floor_fluxes.PSi,
            calcium_carbonate = sum(values(npd.inorganic_carbon.sinking.floor_flux)),
            particulate_iron = get(floor_fluxes, :PFe, ZeroField()))
end

# the temperature, salinity and phosphate, and the pressure, oxygen and nitrate where the model has them
function floor_water_fields(model)
    model_fields = Oceananigans.fields(model)
    return model_fields[filter(name -> name in keys(model_fields), (:T, :S, :PO₄, :pressure, :O₂, :NO₃))]
end

replicate_suffixes(::AbstractInorganicCarbon{1}) = ("", )
replicate_suffixes(::AbstractInorganicCarbon{N}) where N = ntuple(string, N)

#####
##### Burial (mmol m⁻² s⁻¹), following `marbl_interior_tendency_mod.F90` of MARBL at the tag cesm2.2-n00
#####

# lines 3068-3076
@inline function organic_burial_fraction(sediment, carbon_flux, coefficient)
    a = sediment.particulate_burial_intercept[]
    b = sediment.particulate_burial_coefficient[]
    h = sediment.particulate_burial_half_saturation[]

    return min(sediment.maximum_organic_burial_fraction[], coefficient * (a + b * carbon_flux^2 / (h + carbon_flux)^2))
end

@inline function organic_phosphorus_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    flux = @inbounds floor_fluxes.organic_phosphorus[i, j, 1]
    carbon_flux = carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) * flux

    return organic_burial_fraction(sediment, carbon_flux, sediment.organic_phosphorus_burial_coefficient[]) * flux
end

# lines 3074-3081, with multi-element detritus
@inline function organic_carbon_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    flux = @inbounds floor_fluxes.organic_carbon[i, j, 1]
    return organic_burial_fraction(sediment, flux, sediment.organic_carbon_burial_coefficient[]) * flux
end

@inline function organic_phosphorus_burial(i, j, k, grid, sediment, bgc::MultiElementNPD, fields, floor_fluxes)
    carbon_flux = @inbounds floor_fluxes.organic_carbon[i, j, 1]
    flux = @inbounds floor_fluxes.organic_phosphorus[i, j, 1]

    buried_fraction = organic_burial_fraction(sediment, carbon_flux, sediment.organic_phosphorus_burial_coefficient[])

    return ifelse(carbon_flux > 0, buried_fraction * flux, zero(flux))
end

# mol N / mol C, at which the `POC` carries the particulate nitrogen
@inline carried_nitrogen_ratio(i, j, k, grid, bgc, fields) =
    nitrogen_ratio(i, j, k, grid, bgc.plankton, bgc, fields) / carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields)

@inline function organic_nitrogen_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    return sediment.organic_nitrogen_burial_coefficient[] * carried_nitrogen_ratio(i, j, kf, grid, bgc, fields) *
           organic_carbon_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
end

# lines 3132-3145
@inline function silica_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    flux = @inbounds floor_fluxes.silica[i, j, 1]
    buried_fraction = sediment.silica_burial_coefficient[] * ifelse(flux > 2 // 86400, 1 // 5, 1 // 25)

    return min(sediment.maximum_silica_burial_fraction[], buried_fraction) * flux
end

# the iron of the buried carbon, at the plankton's ratio, and the particulate iron reaching the floor
@inline function unremineralised_iron(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    iron_carbon_ratio = iron_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) / carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)

    return iron_carbon_ratio * organic_carbon_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes) +
           @inbounds floor_fluxes.particulate_iron[i, j, 1]
end

@inline iron_burial(i, j, k, grid, sediment, bgc::MultiElementNPD, fields, floor_fluxes) =
    (1 - sediment.iron_return_fraction[]) * unremineralised_iron(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

@inline function organic_nitrogen_floor_flux(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]
    return carried_nitrogen_ratio(i, j, kf, grid, bgc, fields) * @inbounds(floor_fluxes.organic_carbon[i, j, 1])
end

# lines 3101-3104 (mmol N m⁻² s⁻¹), before the nitrate available limits it
@inline function sedimentary_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    carbon_flux = @inbounds floor_fluxes.organic_carbon[i, j, 1]
    FT = typeof(carbon_flux)

    O₂ = @inbounds fields.O₂[i, j, kf]
    NO₃ = @inbounds fields.NO₃[i, j, kf]

    return sediment.sedimentary_denitrification_coefficient[] * carbon_flux *
           (convert(FT, 0.06) + convert(FT, 0.19) * convert(FT, 0.99)^(O₂ - NO₃))
end

# the nitrate (mmol N m⁻² s⁻¹) which the sedimentary denitrification and remineralisation by other oxidants add to the
# floor cell, in place of the water column's denitrification there (lines 3402-3403), before the nitrate available
# limits them
@inline function sedimentary_nitrate_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]
    oxygen = bgc.oxygen

    denitrification = sedimentary_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    remineralisation = other_remineralisation(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    consumed = @inbounds oxygen_consumption_fraction(oxygen, fields.O₂[i, j, kf])

    return (1 - consumed) * (remineralisation / oxygen.denitrification_carbon_nitrogen_ratio + denitrification) - denitrification
end

# the nitrate (mmol N m⁻² s⁻¹) which the water column's and the sediment's denitrification take from the floor cell
# together, before the nitrate available limits them
@inline function floor_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    return denitrification_demand(i, j, kf, grid, bgc.oxygen, bgc, model_fields, auxiliary_fields) * Δzᶜᶜᶜ(i, j, kf, grid) -
           sedimentary_nitrate_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
end

# MARBL scales the water column's and the sediment's denitrification by one factor, so that together they take no
# more than the nitrate over the oxygen component's `nitrate_depletion_timescale` (lines 3405-3409)
@inline function denitrification_scale(i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    demand = floor_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields)
    available_nitrate = @inbounds max(0, fields.NO₃[i, j, kf]) * Δzᶜᶜᶜ(i, j, kf, grid) / bgc.oxygen.nitrate_depletion_timescale

    return ifelse(available_nitrate < demand, available_nitrate / demand, one(demand))
end

@inline sedimentary_denitrification(i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields) =
    denitrification_scale(i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields) *
    sedimentary_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

# lines 3105-3116 (mmol C m⁻² s⁻¹)
@inline function other_remineralisation(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    carbon_flux = @inbounds floor_fluxes.organic_carbon[i, j, 1]
    FT = typeof(carbon_flux)

    returned_carbon = carbon_flux - organic_carbon_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    denitrified_carbon = bgc.oxygen.denitrification_carbon_nitrogen_ratio *
                         sedimentary_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

    yearly_flux = carbon_flux * convert(FT, 365 * 86400 / 10000) # mmol C cm⁻² yr⁻¹
    capped_remineralisation = min(min(convert(FT, 0.1) + yearly_flux, convert(FT, 0.5)) * returned_carbon, returned_carbon - denitrified_carbon)

    return ifelse(@inbounds(fields.O₂[i, j, kf]) < 1, returned_carbon - denitrified_carbon, capped_remineralisation)
end

# lines 3210-3220, less the returned fraction
@inline function iron_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    buried_organic_iron = iron_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) *
                          organic_phosphorus_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

    particulate_iron = @inbounds floor_fluxes.particulate_iron[i, j, 1]

    return (1 - sediment.iron_return_fraction[]) * (buried_organic_iron + particulate_iron)
end

@inline floor_latitude(i, j, k, grid) = φnode(i, j, k, grid, Center(), Center(), Face())
@inline floor_latitude(i, j, k, grid::RectilinearGrid) = zero(grid)
@inline floor_latitude(i, j, k, grid::ImmersedBoundaryGrid) = floor_latitude(i, j, k, grid.underlying_grid)

# the in-situ temperature (°C), practical salinity and gauge pressure (bar) at the bottom face of cell `k`
@inline function floor_water_state(i, j, k, grid, ::TEOS10Conversion, fields, gravitational_acceleration)
    z = znode(i, j, k, grid, Center(), Center(), Face())
    p = sea_pressure(z, floor_latitude(i, j, k, grid)) # dbar

    Sᴬ = @inbounds fields.S[i, j, k]
    θᴾ = θᴾ_from_Θ(max(0, Sᴬ), @inbounds fields.T[i, j, k])

    return in_situ_temperature(Sᴬ, θᴾ, p), Sᴬ * convert(typeof(Sᴬ), 35 / 35.16504), p / 10
end

@inline function floor_water_state(i, j, k, grid, ::Nothing, fields, gravitational_acceleration)
    z = znode(i, j, k, grid, Center(), Center(), Face())
    p = hydrostatic_pressure(fields, i, j, k, grid, gravitational_acceleration, z)

    return @inbounds fields.T[i, j, k], fields.S[i, j, k], p
end

@inline function floor_calcite_saturation(i, j, k, grid, sediment, DIC, Alk, fields, gravitational_acceleration)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    T, S, water_pressure = floor_water_state(i, j, kf, grid, sediment.seawater_conversion, fields, gravitational_acceleration)

    return @inbounds calcium_carbonate_saturation(sediment.carbon_chemistry;
                                                  DIC = DIC[i, j, kf], Alk = Alk[i, j, kf],
                                                  T, S, water_pressure, phosphate = fields.PO₄[i, j, kf])
end

# lines 3160-3171
@inline function calcium_carbonate_burial(i, j, k, grid, sediment, DIC, Alk, fields, floor_fluxes, gravitational_acceleration)
    Ω = floor_calcite_saturation(i, j, k, grid, sediment, DIC, Alk, fields, gravitational_acceleration)

    buried_fraction = ifelse(Ω > sediment.calcite_saturation_threshold[], sediment.saturated_calcite_burial_fraction[], zero(Ω))

    return @inbounds buried_fraction * floor_fluxes.calcium_carbonate[i, j, 1]
end

#####
##### Tendencies of the floor cell
#####

@inline add_oxygen_tendency!(::Nothing, args...) = nothing

# `remineralised` is in the plankton's base unit, which holds `carbon_ratio` of carbon and `nitrogen_ratio` of nitrogen
@inline function add_oxygen_tendency!(O₂_tendency, i, j, k, oxygen, O₂, carbon_ratio, nitrogen_ratio, remineralised)
    oxygen_ratio = oxygen.production_oxygen_carbon_ratio * carbon_ratio +
                   nitrification_oxygen_nitrogen_ratio(oxygen, carbon_ratio / nitrogen_ratio) * nitrogen_ratio

    @inbounds O₂_tendency[i, j, k] -= oxygen_consumption_fraction(oxygen, O₂[i, j, k]) *
                                      oxygen.oxygen_consumption_scale_factor[i, j, k] * oxygen_ratio * remineralised

    return nothing
end

@inline add_iron_tendency!(::Nothing, args...) = nothing

@inline function add_iron_tendency!(Fe_tendency, i, j, k, grid, sediment, bgc, fields, floor_fluxes, Δz)
    organic_iron = @inbounds iron_ratio(i, j, k, grid, bgc.plankton, bgc, fields) * floor_fluxes.organic_phosphorus[i, j, 1]
    particulate_iron = @inbounds floor_fluxes.particulate_iron[i, j, 1]

    buried_iron = iron_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

    @inbounds Fe_tendency[i, j, k] += (organic_iron + particulate_iron - buried_iron) / Δz

    return nothing
end

@inline add_carbonate_tendencies!(::Tuple{}, args...) = nothing

@inline function add_carbonate_tendencies!(carbonates, i, j, k, grid, sediment, fields, floor_fluxes,
                                           remineralised_carbon, remineralised_alkalinity, Δz, gravitational_acceleration)
    carbonate = first(carbonates)

    buried = calcium_carbonate_burial(i, j, k, grid, sediment, carbonate.DIC, carbonate.Alk, fields, floor_fluxes,
                                      gravitational_acceleration)

    dissolved = @inbounds floor_fluxes.calcium_carbonate[i, j, 1] - buried

    @inbounds begin
        carbonate.DIC_tendency[i, j, k] += (remineralised_carbon + dissolved) / Δz
        carbonate.Alk_tendency[i, j, k] += (2 * dissolved - remineralised_alkalinity) / Δz
    end

    return add_carbonate_tendencies!(Base.tail(carbonates), i, j, k, grid, sediment, fields, floor_fluxes,
                                     remineralised_carbon, remineralised_alkalinity, Δz, gravitational_acceleration)
end

@kernel function _add_burial_sediment_tendencies!(tendencies, carbonates, grid, sediment, bgc, fields, O₂, floor_fluxes,
                                                  gravitational_acceleration)
    i, j = @index(Global, NTuple)

    k = @inbounds sediment.floor_indices[i, j, 1]
    Δz = Δzᶜᶜᶜ(i, j, k, grid)

    buried = organic_phosphorus_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    remineralised = @inbounds floor_fluxes.organic_phosphorus[i, j, 1] - buried

    C = carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields)
    N = nitrogen_ratio(i, j, k, grid, bgc.plankton, bgc, fields)

    remineralised_carbon = C * remineralised
    remineralised_alkalinity = (N + !bgc.inorganic_carbon.nitrogen_only_alkalinity) * remineralised

    @inbounds tendencies.PO₄[i, j, k] += remineralised / Δz

    add_oxygen_tendency!(tendencies.O₂, i, j, k, bgc.oxygen, O₂, C, N, remineralised / Δz)
    add_iron_tendency!(tendencies.Fe, i, j, k, grid, sediment, bgc, fields, floor_fluxes, Δz)
    add_carbonate_tendencies!(carbonates, i, j, k, grid, sediment, fields, floor_fluxes,
                              remineralised_carbon, remineralised_alkalinity, Δz, gravitational_acceleration)
end

#####
##### Floor cells of implicitly sinking multi-element detritus
#####

@kernel function _return_unburied_floor_fluxes!(remineralisation, grid, sediment, bgc, fields, floor_fluxes)
    i, j = @index(Global, NTuple)

    k = @inbounds sediment.floor_indices[i, j, 1]
    Δz = Δzᶜᶜᶜ(i, j, k, grid)

    buried_carbon = organic_carbon_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    buried_phosphorus = organic_phosphorus_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    buried_silica = silica_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

    @inbounds begin
        remineralisation.POC[i, j, k] += (floor_fluxes.organic_carbon[i, j, 1] - buried_carbon) / Δz
        remineralisation.POP[i, j, k] += (floor_fluxes.organic_phosphorus[i, j, 1] - buried_phosphorus) / Δz
        remineralisation.PSi[i, j, k] += (floor_fluxes.silica[i, j, 1] - buried_silica) / Δz
    end
end

@inline sedimentary_redox(::Nothing, args...) = (0, 0)

# the nitrate and oxygen (mmol m⁻² s⁻¹) which the sedimentary denitrification and remineralisation by other oxidants
# add to the floor cell, in place of the water column's denitrification and oxygen consumption (lines 3402-3409, 3530,
# 3717-3724). The nitrate is the difference between the water column's denitrification, which is in the tendency of
# the nitrate, and what the two take together.
@inline function sedimentary_redox(coefficient, i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields)
    oxygen = bgc.oxygen

    scale = denitrification_scale(i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields)
    demand = floor_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields)
    water_column_denitrification = denitrification(i, j, k, grid, oxygen, bgc, model_fields, auxiliary_fields) * Δzᶜᶜᶜ(i, j, k, grid)

    sediment_denitrification = scale * sedimentary_denitrification_demand(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    remineralisation = other_remineralisation(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

    consumed = @inbounds oxygen_consumption_fraction(oxygen, fields.O₂[i, j, k])
    scale_factor = @inbounds oxygen.oxygen_consumption_scale_factor[i, j, k]

    nitrate = water_column_denitrification - scale * demand
    released_oxygen = scale_factor * consumed * oxygen.production_oxygen_carbon_ratio *
                      (oxygen.denitrification_carbon_nitrogen_ratio * sediment_denitrification + remineralisation)

    return nitrate, released_oxygen
end

@inline add_floor_tendency!(::Nothing, args...) = nothing
@inline add_floor_tendency!(tendency, i, j, k, value) = @inbounds tendency[i, j, k] += value

@kernel function _add_multi_element_floor_tendencies!(tendencies, carbonates, grid, sediment, bgc, fields, floor_fluxes,
                                                      model_fields, auxiliary_fields, gravitational_acceleration)
    i, j = @index(Global, NTuple)

    k = @inbounds sediment.floor_indices[i, j, 1]
    Δz = Δzᶜᶜᶜ(i, j, k, grid)

    # the nitrogen of the buried carbon which is not buried is remineralised as the particulate nitrogen is (lines 3202-3203)
    buried_carbon = organic_carbon_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    returned_nitrogen = carried_nitrogen_ratio(i, j, k, grid, bgc, fields) * buried_carbon -
                        organic_nitrogen_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)

    refractory_fraction = bgc.detritus.refractory_particulate_remineralisation_fractions.PON

    nitrate, released_oxygen = sedimentary_redox(sediment.sedimentary_denitrification_coefficient,
                                                 i, j, k, grid, sediment, bgc, fields, floor_fluxes, model_fields, auxiliary_fields)

    @inbounds begin
        tendencies.NO₃[i, j, k] += nitrate / Δz
        tendencies.NH₄[i, j, k] += (1 - refractory_fraction) * returned_nitrogen / Δz
        tendencies.rDON[i, j, k] += refractory_fraction * returned_nitrogen / Δz
    end

    add_floor_tendency!(tendencies.O₂, i, j, k, released_oxygen / Δz)
    add_floor_tendency!(tendencies.Fe, i, j, k,
                        sediment.iron_return_fraction[] * unremineralised_iron(i, j, k, grid, sediment, bgc, fields, floor_fluxes) / Δz)

    phosphate_nitrogen_ratio = alkalinity_phosphate_nitrogen_ratio(i, j, k, grid, bgc, fields)
    remineralised_alkalinity = nitrate - (1 - phosphate_nitrogen_ratio) * (1 - refractory_fraction) * returned_nitrogen

    add_carbonate_tendencies!(carbonates, i, j, k, grid, sediment, fields, floor_fluxes,
                              0, remineralised_alkalinity, Δz, gravitational_acceleration)
end

function carbonate_fields(npd, model)
    tracers = model.tracers
    Gⁿ = model.timestepper.Gⁿ

    return map(replicate_suffixes(npd.inorganic_carbon)) do suffix
        DIC, Alk = Symbol(:DIC, suffix), Symbol(:Alk, suffix)

        (DIC = tracers[DIC], Alk = tracers[Alk], DIC_tendency = Gⁿ[DIC], Alk_tendency = Gⁿ[Alk])
    end
end

Oceananigans.Biogeochemistry.update_tendencies!(bgc, sediment::BurialSediment, model) =
    add_floor_tendencies!(bgc.underlying_biogeochemistry, sediment, model)

function add_floor_tendencies!(npd, sediment, model)
    grid = model.grid
    Gⁿ = model.timestepper.Gⁿ

    tendencies = (PO₄ = Gⁿ.PO₄, O₂ = get(Gⁿ, :O₂, nothing), Fe = get(Gⁿ, :Fe, nothing))

    launch!(architecture(grid), grid, :xy, _add_burial_sediment_tendencies!,
            tendencies, carbonate_fields(npd, model), grid, sediment, npd, floor_water_fields(model),
            get(model.tracers, :O₂, nothing), burial_floor_fluxes(npd, model, sediment), defaults.gravitational_acceleration)

    return nothing
end

function add_floor_tendencies!(npd::MultiElementNPD, sediment, model)
    grid = model.grid
    Gⁿ = model.timestepper.Gⁿ

    tendencies = (NO₃ = Gⁿ.NO₃, NH₄ = Gⁿ.NH₄, rDON = Gⁿ.rDON, O₂ = get(Gⁿ, :O₂, nothing), Fe = get(Gⁿ, :Fe, nothing))

    launch!(architecture(grid), grid, :xy, _add_multi_element_floor_tendencies!,
            tendencies, carbonate_fields(npd, model), grid, sediment, npd, floor_water_fields(model),
            burial_floor_fluxes(npd, model, sediment), Oceananigans.fields(model),
            biogeochemical_auxiliary_fields(model.biogeochemistry), defaults.gravitational_acceleration)

    return nothing
end

"""
    burial_diagnostics(model)

Return a `NamedTuple` of the fluxes of `model`'s [`BurialSediment`](@ref) or [`MetamodelBurialSediment`](@ref) on the floor,
positive out of the ocean. With a `BurialSediment`:

- `organic_P_floor_flux` and `organic_P_burial` (mmol P m⁻² s⁻¹)
- `Fe_burial` (mmol Fe m⁻² s⁻¹), where the model has iron
- `CaCO₃_floor_flux` (mmol CaCO₃ m⁻² s⁻¹)
- `CaCO₃_burial` (mmol CaCO₃ m⁻² s⁻¹) and the floor `Ω_calcite` of each replicate of the carbonate system,
  suffixed with the replicate's number where there is more than one

With implicitly sinking [`MultiElementRefractoryDissolvedParticulate`](@ref) detritus the organic ones are instead:

- `POC_floor_flux` and `POC_burial` (mmol C m⁻² s⁻¹), `PON_floor_flux` and `PON_burial` (mmol N m⁻² s⁻¹),
  `POP_floor_flux` and `POP_burial` (mmol P m⁻² s⁻¹), and `PSi_floor_flux` and `PSi_burial` (mmol Si m⁻² s⁻¹)
- `PFe_floor_flux` and `Fe_burial` (mmol Fe m⁻² s⁻¹), where the model has iron
- `sedimentary_denitrification` (mmol N m⁻² s⁻¹) and `other_remineralisation` (mmol C m⁻² s⁻¹), where the sediment
  has a `sedimentary_denitrification_coefficient`

With a `MetamodelBurialSediment`, in mmol per m² per s:

- `POC_floor_flux` and `POC_burial`, the organic carbon reaching the floor and buried
- `sedimentary_denitrification`, `oxic_remineralisation` and `returned_organic_carbon`, the organic carbon (not
  buried) which is denitrified, remineralised with oxygen, and returned as dissolved organic carbon
- `PFe_floor_flux` and `Fe_burial`, the iron of the particles reaching the floor, all of which is buried
- `CaCO₃_floor_flux` and `CaCO₃_burial`, and `silica_floor_flux` and `silica_burial`
"""
burial_diagnostics(model) = burial_diagnostics(model, model.biogeochemistry.sediment)

function burial_diagnostics(model, sediment::BurialSediment)
    npd = model.biogeochemistry.underlying_biogeochemistry
    tracers = model.tracers
    fields = floor_water_fields(model)

    floor_fluxes = burial_floor_fluxes(npd, model, sediment)
    gravitational_acceleration = defaults.gravitational_acceleration

    floor_operation(func, args...) = KernelFunctionOperation{Center, Center, Nothing}(func, model.grid, sediment, args...)

    burial_operation(func) = floor_operation(func, npd, fields, floor_fluxes)

    carbonates = map(replicate_suffixes(npd.inorganic_carbon)) do suffix
        DIC, Alk = tracers[Symbol(:DIC, suffix)], tracers[Symbol(:Alk, suffix)]

        burial = floor_operation(calcium_carbonate_burial, DIC, Alk, fields, floor_fluxes, gravitational_acceleration)
        Ω_calcite = floor_operation(floor_calcite_saturation, DIC, Alk, fields, gravitational_acceleration)

        NamedTuple{(Symbol(:CaCO₃_burial, suffix), Symbol(:Ω_calcite, suffix))}((burial, Ω_calcite))
    end

    # the sedimentary denitrification is scaled with the water column's
    denitrification_operation = floor_operation(sedimentary_denitrification, npd, fields, floor_fluxes, Oceananigans.fields(model),
                                                biogeochemical_auxiliary_fields(model.biogeochemistry))

    return merge(organic_diagnostics(npd, sediment, burial_operation, denitrification_operation, floor_fluxes, tracers),
                 (; CaCO₃_floor_flux = floor_fluxes.calcium_carbonate), carbonates...)
end

function organic_diagnostics(npd, sediment, burial_operation, denitrification_operation, floor_fluxes, tracers)
    organic = (organic_P_burial = burial_operation(organic_phosphorus_burial),
               organic_P_floor_flux = floor_fluxes.organic_phosphorus)

    iron = :Fe in keys(tracers) ? (; Fe_burial = burial_operation(iron_burial)) : NamedTuple()

    return merge(organic, iron)
end

function organic_diagnostics(npd::MultiElementNPD, sediment, burial_operation, denitrification_operation, floor_fluxes, tracers)
    organic = (POC_floor_flux = floor_fluxes.organic_carbon,
               POC_burial = burial_operation(organic_carbon_burial),
               PON_floor_flux = burial_operation(organic_nitrogen_floor_flux),
               PON_burial = burial_operation(organic_nitrogen_burial),
               POP_floor_flux = floor_fluxes.organic_phosphorus,
               POP_burial = burial_operation(organic_phosphorus_burial),
               PSi_floor_flux = floor_fluxes.silica,
               PSi_burial = burial_operation(silica_burial))

    iron = :Fe in keys(tracers) ? (PFe_floor_flux = floor_fluxes.particulate_iron, Fe_burial = burial_operation(iron_burial)) :
                                  NamedTuple()

    redox = isnothing(sediment.sedimentary_denitrification_coefficient) ? NamedTuple() :
            (sedimentary_denitrification = denitrification_operation,
             other_remineralisation = burial_operation(other_remineralisation))

    return merge(organic, iron, redox)
end
