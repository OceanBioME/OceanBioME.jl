using KernelAbstractions: @kernel, @index

using Oceananigans: defaults
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Architectures: architecture
using Oceananigans.Grids: Center, Face, RectilinearGrid, znode, φnode
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans.Units: day
using Oceananigans.Utils: launch!

using OceanBioME: ImplicitSinking, ExplicitSinking
using OceanBioME.Sediments: sinking_flux, vertical_advection_scheme, calculate_bottom_indices
using ..CarbonChemistryModel: CarbonChemistry, calcium_carbonate_saturation,
                               silicate_concentration, phosphate_concentration

using .InorganicCarbonModels: AbstractInorganicCarbon, hard_organic_ratio
using .OxygenModels: oxygen_consumption_fraction
using .TEOS10Conversions: sea_pressure, in_situ_temperature, θᴾ_from_Θ

import Oceananigans.Biogeochemistry: update_tendencies!

#####
##### Burial at the sea floor, following MARBL (src/marbl_interior_tendency_mod.F90 of MARBL at the tag
##### cesm2.2-n00, 6b2a5e4):
#####
#####   organic matter: the Dunne et al. fraction 0.013 + 0.53 F² / (7 + F)² of the POC floor flux F
#####                   (mmol C m⁻² d⁻¹), the soft and hard (CaCO₃-ballasted) POC (interior:3068), times
#####                   POC_bury_coeff and capped at POM_bury_frac_max = 0.8, is buried (interior:3074-3076);
#####                   the rest is remineralised in the floor cell
#####   CaCO₃:          all of the floor flux is buried where the floor cell's CO₃²⁻ exceeds
#####                   caco3_bury_thres_omega_calc = 0.89 × its calcite saturation, i.e. Ω_calcite > 0.89
#####                   (interior:3160-3171; settings:421-423, where the alternative is a fixed 3000 m depth), and
#####                   none of it elsewhere, where it dissolves in the floor cell (interior:3183-3186)
#####
##### The CaCO₃ floor flux is that of `ImplicitCalciumCarbonate` (the sum of its classes), shared by the carbonate
##### replicates, each of which buries it according to its own floor Ω_calcite.
#####
##### Iron: the iron of the organic matter remineralised in the floor cell is released with it (at the plankton's
##### Fe:P, zero with an `IronQuota`). The rest of the iron reaching the floor, that of the buried organic matter and,
##### where `SimpleIron` carries its particulate iron down through an open bottom, the particulate iron, would be
##### buried; the fraction `iron_return_fraction` of it (0 by default, when all of it is buried as MARBL buries its
##### particulate iron, interior:3210-3220) is instead released in the floor cell. MARBL's separate sedimentary iron
##### source (`fesedflux`) is not included.
#####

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
          calcite_saturation_threshold :: P  # Ω_calcite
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

A sediment for the `sediment` slot of a phosphorus based [`NutrientsPlanktonDetritus`](@ref) biogeochemistry
(e.g. [`MITgcmDIC`](@ref)) which takes up everything such a model sends through an open bottom, burying part of
it as MARBL does and returning the rest to the floor cell. It has no state of its own: what is buried leaves
the model, and is to be balanced by an external source such as rivers.

It needs:
- [`DissolvedParticulate`](@ref) detritus with a particulate class `POP`, sinking implicitly out of an open bottom
  (its floor flux is then `sinking.floor_flux.POP`) or explicitly;
- [`ImplicitCalciumCarbonate`](@ref) inorganic carbon with an open bottom, whose floor flux is the sum of the
  `sinking.floor_flux` of its classes and which carries the hard organic matter (`hard_organic_carbon_ratio`
  times that flux);
- the temperature `T` and salinity `S` among the model's tracers, for the calcite saturation at the floor.

Where the model has them it also acts on the `O₂` of an [`Oxygen`](@ref) component, and on the `Fe` of the
nutrients, taking the particulate iron floor flux of a [`SimpleIron`](@ref) with sinking particulate iron
(`sinking.floor_flux.PFe`).

The organic phosphorus reaching the floor, the `POP` and the hard organic matter, is remineralised in the
floor cell, less the fraction buried,

    min(maximum_organic_burial_fraction, a + b F² / (h + F)²),

of Dunne et al. (2007), where `F` is the organic carbon reaching the floor. The remineralisation releases
`PO₄`, `DIC` and (negative) alkalinity at the plankton's ratios and takes `O₂` as the remineralisation in the
water does, including the oxygen component's `low_oxygen_limit`. The calcium carbonate reaching the floor is
buried where the bottom water's Ω_calcite exceeds `calcite_saturation_threshold` (the fraction
`saturated_calcite_burial_fraction` of it) and dissolves in the floor cell elsewhere, releasing `DIC` and twice
that of alkalinity. Each replicate of the carbonate system is buried according to its own Ω_calcite.

The parameters are stored as `Ref`s, so they can be changed while a simulation runs (for example to tune the
burial to balance a river source); see [`burial_diagnostics`](@ref) for the fluxes.

Keyword Arguments
=================
- `particulate_burial_intercept`, `particulate_burial_coefficient`, `particulate_burial_half_saturation`:
  `a`, `b` and `h` of the organic burial fraction; `h` in mmol C m⁻² s⁻¹ (default 7 mmol C m⁻² d⁻¹)
- `maximum_organic_burial_fraction`: the cap on the organic burial fraction (default MARBL's 0.8)
- `calcite_saturation_threshold`: calcium carbonate is buried where the bottom water Ω_calcite exceeds this
  (default MARBL's 0.89)
- `saturated_calcite_burial_fraction`: the fraction of the calcium carbonate reaching saturated floors which is
  buried (default 1, as MARBL)
- `iron_return_fraction`: the fraction of the iron reaching the floor which is not released with the remineralised
  organic matter (the iron of the buried organic matter and the particulate iron) that is released in the floor
  cell rather than buried (default 0)
- `carbon_chemistry`: the `CarbonChemistry` the saturation is diagnosed with, at the bottom face of the floor cell
- `seawater_conversion`: [`TEOS10Conversion`](@ref) (default) where the model's `T` and `S` are Conservative
  Temperature and Absolute Salinity, or `nothing` where they are the in-situ temperature and practical salinity,
  when the pressure is hydrostatic
"""
function BurialSediment(grid;
                        particulate_burial_intercept = 0.013,
                        particulate_burial_coefficient = 0.53,
                        particulate_burial_half_saturation = 7 / day,
                        maximum_organic_burial_fraction = 0.8,
                        calcite_saturation_threshold = 0.89,
                        saturated_calcite_burial_fraction = 1,
                        iron_return_fraction = 0,
                        carbon_chemistry = CarbonChemistry(eltype(grid)),
                        seawater_conversion = TEOS10Conversion())

    FT = eltype(grid)

    0 ≤ maximum_organic_burial_fraction ≤ 1 ||
        throw(ArgumentError("the `maximum_organic_burial_fraction` is $maximum_organic_burial_fraction, which is not between 0 and 1"))

    0 ≤ saturated_calcite_burial_fraction ≤ 1 ||
        throw(ArgumentError("the `saturated_calcite_burial_fraction` is $saturated_calcite_burial_fraction, which is not between 0 and 1"))

    0 ≤ iron_return_fraction ≤ 1 ||
        throw(ArgumentError("the `iron_return_fraction` is $iron_return_fraction, which is not between 0 and 1"))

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

# in a kernel the parameters are numbers, whose `[]` is themselves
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

# it has no state: the floor fluxes are those the components stored when the biogeochemical state was updated
update_biogeochemical_state!(model, ::BurialSediment) = nothing

#####
##### The floor fluxes it takes up
#####

sinking_floor_flux(sinking::ImplicitSinking, model, sediment) =
    !sinking.open_bottom ?
        throw(ArgumentError("BurialSediment needs implicitly sinking detritus to have an `open_bottom`: with a closed bottom the POP is all remineralised in the floor cell and none reaches the sediment")) :
    !hasproperty(sinking.floor_flux, :POP) ?
        throw(ArgumentError("BurialSediment needs detritus with a particulate class `POP`, not $(keys(sinking.floor_flux))")) :
        sinking.floor_flux.POP

# the advective flux the model sends through the floor face, which tracer advection does not close at immersed floors
sinking_floor_flux(sinking::ExplicitSinking, model, sediment) =
    KernelFunctionOperation{Center, Center, Nothing}(explicit_floor_flux, model.grid,
                                                     vertical_advection_scheme(model, :POP),
                                                     sinking.sinking_speeds.POP.w,
                                                     model.tracers.POP, sediment.floor_indices)

sinking_floor_flux(sinking, args...) =
    throw(ArgumentError("BurialSediment needs `ImplicitSinking` or `ExplicitSinking` detritus, not $(summary(sinking))"))

detritus_floor_flux(detritus, model, sediment) =
    hasproperty(detritus, :sinking) ? sinking_floor_flux(detritus.sinking, model, sediment) :
        throw(ArgumentError("BurialSediment needs sinking `DissolvedParticulate` detritus, not $(summary(detritus))"))

# the floor fluxes of the calcium carbonate classes (e.g. soft and hard)
calcium_carbonate_floor_flux(inorganic_carbon::ImplicitCalciumCarbonate) =
    inorganic_carbon.sinking.open_bottom ? inorganic_carbon.sinking.floor_flux :
    throw(ArgumentError("BurialSediment needs `ImplicitCalciumCarbonate` to have an `open_bottom`: with a closed bottom the calcium carbonate all dissolves in the floor cell and none reaches the sediment"))

calcium_carbonate_floor_flux(inorganic_carbon) =
    throw(ArgumentError("BurialSediment needs `ImplicitCalciumCarbonate` inorganic carbon, not $(summary(inorganic_carbon))"))

# the particulate iron reaching the floor, where `SimpleIron` carries it down through an open bottom (otherwise it is
# lost where it is made, or with a closed bottom released in the floor cell)
particulate_iron_floor_flux(iron::SimpleIron{<:Any, <:Any, <:ImplicitSinking}) =
    iron.sinking.open_bottom ? iron.sinking.floor_flux.PFe : nothing

particulate_iron_floor_flux(iron) = nothing

particulate_iron_floor_flux(nutrients::Nutrients) =
    hasproperty(nutrients, :iron) ? particulate_iron_floor_flux(nutrients.iron) : nothing

# the (DIC, Alk) tracer names of each replicate of the carbonate system, and the suffix its diagnostics are named with
carbonate_replicates(::AbstractInorganicCarbon{1}) = ((DIC = :DIC, Alk = :Alk, suffix = ""), )
carbonate_replicates(::AbstractInorganicCarbon{N}) where N =
    ntuple(n -> (DIC = Symbol(:DIC, n), Alk = Symbol(:Alk, n), suffix = string(n)), N)

# the tracers the kernels read: the temperature and salinity, and the phosphate and silicate the carbon chemistry
# takes where the model has them
function floor_water_fields(tracers)
    (:T in keys(tracers) && :S in keys(tracers)) ||
        throw(ArgumentError("BurialSediment needs the temperature `T` and salinity `S` among the model's tracers, to diagnose the calcite saturation at the floor"))

    return tracers[filter(name -> name in keys(tracers), (:T, :S, :PO₄, :Si))]
end

#####
##### Kernel functions
#####

@inline function explicit_floor_flux(i, j, k, grid, advection, w, POP, floor_indices)
    kf = @inbounds floor_indices[i, j, 1]
    return sinking_flux(i, j, kf, grid, advection, w, POP)
end

@inline function organic_burial_fraction(s, F_C)
    a = s.particulate_burial_intercept[]
    b = s.particulate_burial_coefficient[]
    h = s.particulate_burial_half_saturation[]

    return min(s.maximum_organic_burial_fraction[], a + b * F_C^2 / (h + F_C)^2)
end

@inline buried_POP_flux(s, F, R_CP) = organic_burial_fraction(s, R_CP * F) * F

# the calcium carbonate floor flux summed over its classes, which are passed as a `NamedTuple` since a lone `Tuple`
# argument would be taken as all the arguments of a `KernelFunctionOperation`
@inline summed_floor_flux(i, j, floor_fluxes::NamedTuple) = summed_floor_flux(i, j, values(floor_fluxes))

@inline summed_floor_flux(i, j, floor_fluxes::Tuple{Any}) = @inbounds first(floor_fluxes)[i, j, 1]

@inline summed_floor_flux(i, j, floor_fluxes::Tuple) =
    @inbounds first(floor_fluxes)[i, j, 1] + summed_floor_flux(i, j, Base.tail(floor_fluxes))

# the organic phosphorus reaching the floor: the POP and the hard POP carried by the calcium carbonate. It is
# evaluated where it is used: as a `KernelFunctionOperation` nested in another, Oceananigans couldn't infer
# `indices`/`adapt` of the outer one, which allocated megabytes every step
@inline function organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    F_CaCO₃ = summed_floor_flux(i, j, CaCO₃_floor_flux)

    return @inbounds POP_floor_flux[i, j, 1] + hard_organic_ratio(i, j, kf, grid, bgc.inorganic_carbon, bgc, fields) * F_CaCO₃
end

@inline floor_latitude(i, j, kf, grid) = φnode(i, j, kf, grid, Center(), Center(), Face())
@inline floor_latitude(i, j, kf, grid::RectilinearGrid) = zero(grid)
@inline floor_latitude(i, j, kf, grid::ImmersedBoundaryGrid) = floor_latitude(i, j, kf, grid.underlying_grid)

# the in-situ temperature (°C), practical salinity and gauge pressure (bar) at the bottom face of the floor cell
@inline function floor_water_state(i, j, kf, grid, ::TEOS10Conversion, fields, gravitational_acceleration)
    z = znode(i, j, kf, grid, Center(), Center(), Face())
    p = sea_pressure(z, floor_latitude(i, j, kf, grid)) # dbar

    Sᴬ = @inbounds fields.S[i, j, kf]
    θᴾ = θᴾ_from_Θ(max(0, Sᴬ), @inbounds fields.T[i, j, kf])

    return in_situ_temperature(Sᴬ, θᴾ, p), Sᴬ * convert(typeof(Sᴬ), 35 / 35.16504), p / 10
end

@inline function floor_water_state(i, j, kf, grid, ::Nothing, fields, gravitational_acceleration)
    z = znode(i, j, kf, grid, Center(), Center(), Face())
    p = abs(z) * convert(eltype(grid), gravitational_acceleration * 1026 / 100000)

    return @inbounds fields.T[i, j, kf], fields.S[i, j, kf], p
end

@inline function floor_calcite_saturation(i, j, kf, grid, s, DIC, Alk, fields, gravitational_acceleration)
    T, S, water_pressure = floor_water_state(i, j, kf, grid, s.seawater_conversion, fields, gravitational_acceleration)

    silicate  = silicate_concentration(grid, i, j, kf, fields)
    phosphate = phosphate_concentration(grid, i, j, kf, fields)

    return @inbounds calcium_carbonate_saturation(s.carbon_chemistry;
                                                  DIC = DIC[i, j, kf], Alk = Alk[i, j, kf],
                                                  T, S, water_pressure, phosphate, silicate)
end

@inline buried_calcite_fraction(s, Ω) =
    ifelse(Ω > s.calcite_saturation_threshold[], s.saturated_calcite_burial_fraction[], zero(Ω))

@inline floor_particulate_iron(i, j, grid, ::Nothing) = zero(grid)
@inline floor_particulate_iron(i, j, grid, particulate_iron_floor_flux) = @inbounds particulate_iron_floor_flux[i, j, 1]

# the iron reaching the floor that is not released with the remineralised organic matter: that of the buried organic
# matter (organic floor flux `F`, mmol P m⁻² s⁻¹) and the particulate iron (mmol Fe m⁻² s⁻¹)
@inline function unremineralised_iron_floor_flux(i, j, kf, grid, s, bgc, fields, F, particulate_iron_floor_flux)
    R_FeP = iron_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)
    R_CP = carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)

    return R_FeP * buried_POP_flux(s, F, R_CP) + floor_particulate_iron(i, j, grid, particulate_iron_floor_flux)
end

#####
##### Tendencies
#####

@inline add_carbonate_tendencies!(::Tuple{}, args...) = nothing

@inline function add_carbonate_tendencies!(carbonates, i, j, kf, grid, s, fields, organic_DIC, organic_Alk, F_CaCO₃, Δz, gravitational_acceleration)
    c = first(carbonates)

    Ω = floor_calcite_saturation(i, j, kf, grid, s, c.DIC, c.Alk, fields, gravitational_acceleration)
    C = (1 - buried_calcite_fraction(s, Ω)) * F_CaCO₃

    @inbounds begin
        c.G_DIC[i, j, kf] += (organic_DIC + C) / Δz
        c.G_Alk[i, j, kf] += (2C - organic_Alk) / Δz
    end

    return add_carbonate_tendencies!(Base.tail(carbonates), i, j, kf, grid, s, fields, organic_DIC, organic_Alk, F_CaCO₃, Δz, gravitational_acceleration)
end

@inline add_oxygen_tendency!(::Nothing, args...) = nothing

# the remineralisation at the floor takes O₂ as that in the water does: with the oxygen model's low oxygen limit it
# takes none where the bottom water has none to spare (the PO₄, DIC and alkalinity are released all the same)
@inline function add_oxygen_tendency!(G_O₂, i, j, kf, grid, oxygen, O₂, R_CP, Fr, Δz)
    R_OP = (oxygen.production_oxygen_carbon_ratio + oxygen.nitrification_oxygen_carbon_ratio) * R_CP

    @inbounds G_O₂[i, j, kf] -= oxygen_consumption_fraction(oxygen.low_oxygen_limit, O₂[i, j, kf]) * R_OP * Fr / Δz

    return nothing
end

@inline add_iron_tendency!(::Nothing, args...) = nothing

# the iron of the organic matter remineralised in the floor cell (`Fr`), and the returned fraction of the rest
@inline function add_iron_tendency!(G_Fe, i, j, kf, grid, s, bgc, fields, F, Fr, particulate_iron_floor_flux, Δz)
    R_FeP = iron_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)
    unremineralised = unremineralised_iron_floor_flux(i, j, kf, grid, s, bgc, fields, F, particulate_iron_floor_flux)

    @inbounds G_Fe[i, j, kf] += (R_FeP * Fr + s.iron_return_fraction[] * unremineralised) / Δz

    return nothing
end

@kernel function _add_burial_sediment_tendencies!(G_PO₄, G_O₂, G_Fe, carbonates, grid, s, bgc, fields, O₂,
                                                  POP_floor_flux, CaCO₃_floor_flux, particulate_iron_floor_flux,
                                                  gravitational_acceleration)
    i, j = @index(Global, NTuple)

    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    F_CaCO₃ = summed_floor_flux(i, j, CaCO₃_floor_flux)

    R_CP = carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)
    R_AlkP = nitrogen_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) + 1

    Fr = F - buried_POP_flux(s, F, R_CP)

    Δz = Δzᶜᶜᶜ(i, j, kf, grid)

    @inbounds G_PO₄[i, j, kf] += Fr / Δz

    add_oxygen_tendency!(G_O₂, i, j, kf, grid, bgc.oxygen, O₂, R_CP, Fr, Δz)
    add_iron_tendency!(G_Fe, i, j, kf, grid, s, bgc, fields, F, Fr, particulate_iron_floor_flux, Δz)
    add_carbonate_tendencies!(carbonates, i, j, kf, grid, s, fields, R_CP * Fr, R_AlkP * Fr, F_CaCO₃, Δz, gravitational_acceleration)
end

function update_tendencies!(bgc, sediment::BurialSediment, model)
    underlying = bgc.underlying_biogeochemistry

    grid = model.grid
    tracers = model.tracers
    Gⁿ = model.timestepper.Gⁿ

    :PO₄ in keys(tracers) ||
        throw(ArgumentError("BurialSediment needs a phosphorus based biogeochemistry with the tracer `PO₄`"))

    POP_floor_flux = detritus_floor_flux(underlying.detritus, model, sediment)
    CaCO₃_floor_flux = calcium_carbonate_floor_flux(underlying.inorganic_carbon)
    particulate_floor_flux = particulate_iron_floor_flux(underlying.nutrients)

    carbonates = map(r -> (G_DIC = Gⁿ[r.DIC], G_Alk = Gⁿ[r.Alk], DIC = tracers[r.DIC], Alk = tracers[r.Alk]),
                     carbonate_replicates(underlying.inorganic_carbon))

    has_oxygen = :O₂ in keys(Gⁿ) && !isnothing(underlying.oxygen)

    G_O₂ = has_oxygen ? Gⁿ.O₂ : nothing
    O₂   = has_oxygen ? tracers.O₂ : nothing
    G_Fe = :Fe in keys(Gⁿ) ? Gⁿ.Fe : nothing

    launch!(architecture(grid), grid, :xy, _add_burial_sediment_tendencies!,
            Gⁿ.PO₄, G_O₂, G_Fe, carbonates, grid, sediment, underlying, floor_water_fields(tracers), O₂,
            POP_floor_flux, CaCO₃_floor_flux, particulate_floor_flux, defaults.gravitational_acceleration)

    return nothing
end

#####
##### Diagnostics (mmol m⁻² s⁻¹, positive out of the ocean), computed only when output
#####

@inline function organic_burial_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    return buried_POP_flux(s, F, carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields))
end

# the organic phosphorus reaching the floor (the POP and the hard POP carried by the calcium carbonate), of which
# `organic_burial_diagnostic` is the buried part
@inline function organic_floor_flux_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    return organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
end

@inline function calcite_saturation_diagnostic(i, j, k, grid, s, DIC, Alk, fields, gravitational_acceleration)
    kf = @inbounds s.floor_indices[i, j, 1]
    return floor_calcite_saturation(i, j, kf, grid, s, DIC, Alk, fields, gravitational_acceleration)
end

@inline function iron_burial_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux, particulate_iron_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    return (1 - s.iron_return_fraction[]) * unremineralised_iron_floor_flux(i, j, kf, grid, s, bgc, fields, F, particulate_iron_floor_flux)
end

@inline calcite_floor_flux_diagnostic(i, j, k, grid, CaCO₃_floor_flux) = summed_floor_flux(i, j, CaCO₃_floor_flux)

@inline function calcite_burial_diagnostic(i, j, k, grid, s, DIC, Alk, fields, CaCO₃_floor_flux, gravitational_acceleration)
    kf = @inbounds s.floor_indices[i, j, 1]
    F_CaCO₃ = summed_floor_flux(i, j, CaCO₃_floor_flux)

    Ω = floor_calcite_saturation(i, j, kf, grid, s, DIC, Alk, fields, gravitational_acceleration)

    return buried_calcite_fraction(s, Ω) * F_CaCO₃
end

"""
    burial_diagnostics(model)

The fluxes of `model`'s [`BurialSediment`](@ref) as a `NamedTuple` of 2D `KernelFunctionOperation`s, positive out
of the ocean:

- `organic_P_floor_flux` and `organic_P_burial` (mmol P m⁻² s⁻¹): the organic phosphorus reaching the floor (the
  `POP` and the hard organic matter carried by the calcium carbonate) and the part of it which is buried;
- `Fe_burial` (mmol Fe m⁻² s⁻¹), where the model has iron;
- `CaCO₃_floor_flux` (mmol CaCO₃ m⁻² s⁻¹), which is shared by the replicates of the carbonate system;
- `CaCO₃_burial` (mmol CaCO₃ m⁻² s⁻¹) and the floor `Ω_calcite` of each replicate, with the replicate's number
  as a suffix where there is more than one (`CaCO₃_burial1`, `Ω_calcite1`, …).
"""
function burial_diagnostics(model)
    bgc = model.biogeochemistry
    s = bgc.sediment

    s isa BurialSediment || throw(ArgumentError("the model's sediment is $(summary(s)), not a `BurialSediment`"))

    underlying = bgc.underlying_biogeochemistry
    grid = model.grid
    tracers = model.tracers
    fields = floor_water_fields(tracers)
    POP_floor_flux = detritus_floor_flux(underlying.detritus, model, s)
    CaCO₃_floor_flux = calcium_carbonate_floor_flux(underlying.inorganic_carbon)

    organic_P_burial = KernelFunctionOperation{Center, Center, Nothing}(organic_burial_diagnostic, grid,
                                                                        s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    organic_P_floor_flux = KernelFunctionOperation{Center, Center, Nothing}(organic_floor_flux_diagnostic, grid,
                                                                            s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    iron = :Fe in keys(tracers) ?
        (; Fe_burial = KernelFunctionOperation{Center, Center, Nothing}(iron_burial_diagnostic, grid,
                                                                        s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux,
                                                                        particulate_iron_floor_flux(underlying.nutrients))) :
        NamedTuple()

    CaCO₃_floor_flux_map = KernelFunctionOperation{Center, Center, Nothing}(calcite_floor_flux_diagnostic, grid,
                                                                            CaCO₃_floor_flux)

    replicate_diagnostics = map(carbonate_replicates(underlying.inorganic_carbon)) do r
        DIC, Alk = tracers[r.DIC], tracers[r.Alk]

        calcite_burial = KernelFunctionOperation{Center, Center, Nothing}(calcite_burial_diagnostic, grid,
                                                                          s, DIC, Alk, fields, CaCO₃_floor_flux,
                                                                          defaults.gravitational_acceleration)

        Ω_calcite = KernelFunctionOperation{Center, Center, Nothing}(calcite_saturation_diagnostic, grid,
                                                                     s, DIC, Alk, fields, defaults.gravitational_acceleration)

        NamedTuple{(Symbol(:CaCO₃_burial, r.suffix), Symbol(:Ω_calcite, r.suffix))}((calcite_burial, Ω_calcite))
    end

    return merge((; organic_P_burial, organic_P_floor_flux), iron, (; CaCO₃_floor_flux = CaCO₃_floor_flux_map), replicate_diagnostics...)
end
