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

using .InorganicCarbonModels: AbstractInorganicCarbon
using .OxygenModels: oxygen_consumption_fraction, nitrification_oxygen_nitrogen_ratio

"""
    TEOS10Conversion()

The model's `T` and `S` are Conservative Temperature (°C) and Absolute Salinity (g/kg), which
[`BurialSediment`](@ref) converts to the in-situ temperature and practical salinity that the carbon chemistry
takes, with the TEOS-10 sea pressure at the floor.
"""
struct TEOS10Conversion end

struct BurialSediment{P, CC, SC, FI}
          particulate_burial_intercept :: P  # –
        particulate_burial_coefficient :: P  # –
    particulate_burial_half_saturation :: P  # mmol C m⁻² s⁻¹
       maximum_organic_burial_fraction :: P  # –
          calcite_saturation_threshold :: P  # –
     saturated_calcite_burial_fraction :: P  # –
                  iron_return_fraction :: P  # –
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
                   carbon_chemistry = CarbonChemistry(eltype(grid)),
                   seawater_conversion = TEOS10Conversion())

Return a sediment for a phosphorus based [`NutrientsPlanktonDetritus`](@ref) model with
[`ImplicitCalciumCarbonate`](@ref) which buries part of the organic phosphorus, calcium carbonate and
particulate iron reaching the floor as MARBL does, and returns the rest to the floor cell. It has no state:
what is buried leaves the model.

The organic burial fraction is `min(maximum_organic_burial_fraction, a + b F² / (h + F)²)`, where `F` is the
organic carbon reaching the floor. The parameters are stored in `Ref`s and can be changed while a simulation runs.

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
- `carbon_chemistry`: the `CarbonChemistry` which diagnoses Ω_calcite at the bottom face of the floor cell
- `seawater_conversion`: [`TEOS10Conversion`](@ref) where the model's `T` and `S` are Conservative Temperature
  and Absolute Salinity, or `nothing` where they are the in-situ temperature and practical salinity, when the
  pressure is hydrostatic

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> BurialSediment(grid)
BurialSediment
├── Organic burial fraction: min(0.8, 0.013 + 0.53 F² / (7.0 mmol C m⁻² d⁻¹ + F)²)
├── Calcium carbonate burial: 1.0 where Ω_calcite > 0.89
└── Iron return fraction: 0.0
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
                          carbon_chemistry,
                          seawater_conversion,
                          calculate_bottom_indices(grid))
end

# the `Ref`s become numbers, which `[]` also indexes
Adapt.adapt_structure(to, s::BurialSediment) =
    BurialSediment(s.particulate_burial_intercept[],
                   s.particulate_burial_coefficient[],
                   s.particulate_burial_half_saturation[],
                   s.maximum_organic_burial_fraction[],
                   s.calcite_saturation_threshold[],
                   s.saturated_calcite_burial_fraction[],
                   s.iron_return_fraction[],
                   adapt(to, s.carbon_chemistry),
                   s.seawater_conversion,
                   adapt(to, s.floor_indices))

Base.summary(::BurialSediment) = "BurialSediment"

function Base.show(io::IO, s::BurialSediment)
    msg = summary(s) * "\n"
    msg *= "├── Organic burial fraction: min($(s.maximum_organic_burial_fraction[]), $(s.particulate_burial_intercept[]) + " *
           "$(s.particulate_burial_coefficient[]) F² / ($(s.particulate_burial_half_saturation[] * day) mmol C m⁻² d⁻¹ + F)²)\n"
    msg *= "├── Calcium carbonate burial: $(s.saturated_calcite_burial_fraction[]) where Ω_calcite > $(s.calcite_saturation_threshold[])\n"
    msg *= "└── Iron return fraction: $(s.iron_return_fraction[])"

    print(io, msg)

    return nothing
end

Oceananigans.Biogeochemistry.update_biogeochemical_state!(model, ::BurialSediment) = nothing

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

replicate_suffixes(::AbstractInorganicCarbon{1}) = ("", )
replicate_suffixes(::AbstractInorganicCarbon{N}) where N = ntuple(string, N)

#####
##### Burial (mmol m⁻² s⁻¹), following `marbl_interior_tendency_mod.F90` of MARBL at the tag cesm2.2-n00
#####

# lines 3068-3076
@inline function organic_burial_fraction(sediment, carbon_flux)
    a = sediment.particulate_burial_intercept[]
    b = sediment.particulate_burial_coefficient[]
    h = sediment.particulate_burial_half_saturation[]

    return min(sediment.maximum_organic_burial_fraction[], a + b * carbon_flux^2 / (h + carbon_flux)^2)
end

@inline function organic_phosphorus_burial(i, j, k, grid, sediment, bgc, fields, floor_fluxes)
    kf = @inbounds sediment.floor_indices[i, j, 1]

    flux = @inbounds floor_fluxes.organic_phosphorus[i, j, 1]
    carbon_flux = carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) * flux

    return organic_burial_fraction(sediment, carbon_flux) * flux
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
    p = abs(z) * convert(eltype(grid), gravitational_acceleration * 1026 / 100000)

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

    @inbounds O₂_tendency[i, j, k] -= oxygen_consumption_fraction(oxygen.low_oxygen_limit, O₂[i, j, k], oxygen.low_oxygen_width) *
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

function Oceananigans.Biogeochemistry.update_tendencies!(bgc, sediment::BurialSediment, model)
    npd = bgc.underlying_biogeochemistry
    grid = model.grid
    tracers = model.tracers
    Gⁿ = model.timestepper.Gⁿ

    tendencies = (PO₄ = Gⁿ.PO₄, O₂ = get(Gⁿ, :O₂, nothing), Fe = get(Gⁿ, :Fe, nothing))

    carbonates = map(replicate_suffixes(npd.inorganic_carbon)) do suffix
        DIC, Alk = Symbol(:DIC, suffix), Symbol(:Alk, suffix)

        (DIC = tracers[DIC], Alk = tracers[Alk], DIC_tendency = Gⁿ[DIC], Alk_tendency = Gⁿ[Alk])
    end

    launch!(architecture(grid), grid, :xy, _add_burial_sediment_tendencies!,
            tendencies, carbonates, grid, sediment, npd, tracers[(:T, :S, :PO₄)], get(tracers, :O₂, nothing),
            burial_floor_fluxes(npd, model, sediment), defaults.gravitational_acceleration)

    return nothing
end

"""
    burial_diagnostics(model)

Return a `NamedTuple` of the fluxes of `model`'s [`BurialSediment`](@ref) on the floor, positive out of the ocean:

- `organic_P_floor_flux` and `organic_P_burial` (mmol P m⁻² s⁻¹)
- `Fe_burial` (mmol Fe m⁻² s⁻¹), where the model has iron
- `CaCO₃_floor_flux` (mmol CaCO₃ m⁻² s⁻¹)
- `CaCO₃_burial` (mmol CaCO₃ m⁻² s⁻¹) and the floor `Ω_calcite` of each replicate of the carbonate system,
  suffixed with the replicate's number where there is more than one
"""
function burial_diagnostics(model)
    sediment = model.biogeochemistry.sediment
    npd = model.biogeochemistry.underlying_biogeochemistry
    tracers = model.tracers
    fields = tracers[(:T, :S, :PO₄)]

    floor_fluxes = burial_floor_fluxes(npd, model, sediment)
    gravitational_acceleration = defaults.gravitational_acceleration

    floor_operation(func, args...) = KernelFunctionOperation{Center, Center, Nothing}(func, model.grid, sediment, args...)

    organic = (organic_P_burial = floor_operation(organic_phosphorus_burial, npd, fields, floor_fluxes),
               organic_P_floor_flux = floor_fluxes.organic_phosphorus)

    iron = :Fe in keys(tracers) ? (; Fe_burial = floor_operation(iron_burial, npd, fields, floor_fluxes)) : NamedTuple()

    carbonates = map(replicate_suffixes(npd.inorganic_carbon)) do suffix
        DIC, Alk = tracers[Symbol(:DIC, suffix)], tracers[Symbol(:Alk, suffix)]

        burial = floor_operation(calcium_carbonate_burial, DIC, Alk, fields, floor_fluxes, gravitational_acceleration)
        Ω_calcite = floor_operation(floor_calcite_saturation, DIC, Alk, fields, gravitational_acceleration)

        NamedTuple{(Symbol(:CaCO₃_burial, suffix), Symbol(:Ω_calcite, suffix))}((burial, Ω_calcite))
    end

    return merge(organic, iron, (; CaCO₃_floor_flux = floor_fluxes.calcium_carbonate), carbonates...)
end
