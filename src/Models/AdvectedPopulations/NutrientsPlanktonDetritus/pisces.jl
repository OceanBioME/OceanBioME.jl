using Oceananigans.Fields: CenterField
using OceanBioME: MixedLayerProperties, DayLength
using OceanBioME.Light: EuphoticDepth, MultiBandPhotosyntheticallyActiveRadiation, TabulatedChlorophyllAttenuation

using .PlanktonModels: pisces_light_extinction_depth
using .DetritusModels: class_remineralisation_rate

# NEMO's stoichiometry (trcini_pisces.F90:189-194)
const pisces_rno3 = 16 / 117
const pisces_o2ut = 138 / 117
const pisces_o2nit = 32 / 117
const pisces_rdenit = ((pisces_o2ut + pisces_o2nit) * 0.80 - pisces_rno3 - pisces_rno3 * 0.60) / pisces_rno3

# NEMO 4.2's reference time step (rn_Dt × nn_dttrc of namelist_ref), the timescale over which PISCES's denitrification
# and anammox may use the nitrate
const pisces_reference_time_step = 5400 # s

# the bilinear terms of PISCES's aggregation (p4zagg.F90:79-105), with 0.3 of the DOC able to aggregate and NEMO's
# coefficients in (mol C/L)⁻¹ day⁻¹ converted to (mmol C/m³)⁻¹ s⁻¹: (source, partner, destination, shear coefficient,
# constant coefficient)
const pisces_aggregation_terms =
    ((:DOC, :DOC, :POC, 0.3^2 * 12.0, 0.3^2 * 127.8), (:DOC, :POC, :POC, 0.3 * 9.05, 0.3 * (2.49 + 725.7)),
     (:DOC, :GOC, :GOC, 0.3 * 1.94, 0.3 * 1.37), (:POC, :POC, :GOC, 12.5, 8.63), (:POC, :GOC, :GOC, 169.7, 132.8))

pisces_aggregation(FT) = map(((source, partner, destination, shear, constant),) ->
                                 AggregationTerm(FT; source, partner, destination,
                                                     shear_coefficient = shear * 1e-6 / day,
                                                     constant_coefficient = constant * 1e-6 / day),
                             pisces_aggregation_terms)

# the large particles shrink into small ones at `fraction` (NEMO's `solgoc`) of their remineralisation rate
# (p4zpoc.F90:128,535)
struct PISCESShrinkingRate{FT}
    fraction :: FT
end

@inline (s::PISCESShrinkingRate)(i, j, k, grid, bgc, fields, auxiliary_fields) =
    s.fraction * class_remineralisation_rate(i, j, k, grid, bgc.detritus, Val(:GOC), bgc, fields, auxiliary_fields)

# the dust concentration (kg/m³) which scavenges iron at every depth, the deposition (kg/m²/s) divided by the dust's
# sinking speed (m/s, NEMO's `wdust`, p4zfechem.F90:169)
struct DepositedDust{D, FT}
       deposition :: D
    sinking_speed :: FT
end

Adapt.adapt_structure(to, dust::DepositedDust) = DepositedDust(adapt(to, dust.deposition), dust.sinking_speed)

@inline (dust::DepositedDust)(i, j, k, grid, bgc, fields, auxiliary_fields) =
    surface_deposition(dust.deposition, i, j, k, grid, bgc, fields, auxiliary_fields) / dust.sinking_speed

# a field of the deposition is two dimensional, and read at the surface whatever the depth
@inline surface_deposition(deposition::AbstractArray, i, j, k, grid, args...) = @inbounds deposition[i, j, 1]
@inline surface_deposition(deposition, i, j, k, grid, args...) = local_value(deposition, i, j, k, grid, args...)

pisces_dust(FT, ::Nothing) = nothing
pisces_dust(FT, deposition) = DepositedDust(convert_parameter(FT, deposition), convert(FT, 2 / day)) # m/s (wdust)

"""
    PISCES(grid; mixed_layer = MixedLayerProperties(grid; averaged_fields = (:PAR, :PAR₁, :PAR₂, :PAR₃), maximum_averaging_depth),
                 latitude = nothing,
                 sea_ice_concentration = nothing,
                 dust_deposition = nothing,
                 carbon_chemistry = CarbonChemistry(eltype(grid)),
                 surface_PAR = 100,
                 sediment = MetamodelBurialSediment(grid),
                 open_bottom = !isnothing(sediment),
                 kwargs...)

Construct a [`NutrientsPlanktonDetritus`](@ref) preset after the standard PISCES of NEMO 4.2.3 (Aumont et al.,
2015): nanophytoplankton, diatoms, micro- and mesozooplankton ([`PISCESPlankton`](@ref)); nitrate and ammonium with
nitrification, anammox and implicit nitrogen fixation ([`NitrateAmmonia`](@ref)), phosphate, dissolved iron with
its speciation, scavenging, coagulation and precipitation ([`SpeciatedIron`](@ref)) and silicate; dissolved and small
and large particulate organic carbon ([`DissolvedParticulate`](@ref)) whose particles aggregate and shrink
([`ClassTransfers`](@ref)), remineralise from their lability ([`ReactivityContinuum`](@ref)), sink (the large
ones with a [`DepthDependantSinkingSpeed`](@ref)) and carry iron (`sPFe`, `bPFe`) and biogenic silica (`PSi`, which
dissolves by a [`SilicaDissolution`](@ref)), with the dissolved organic carbon remineralised by implicit bacteria
([`ImplicitBacterialRemineralisation`](@ref)); dissolved inorganic carbon, alkalinity and calcite
([`ExplicitCalciumCarbonate`](@ref)); oxygen with PISCES's anoxic remineralisation and denitrification
([`Oxygen`](@ref)); three band light with chlorophyll dependent attenuation
([`TabulatedChlorophyllAttenuation`](@ref)); and PISCES's sea floor ([`MetamodelBurialSediment`](@ref)). The parameters
are those of NEMO 4.2.3's reference namelist. All concentrations are in mmol/m³ of their element (iron in mmol Fe/m³).

The mixed layer, the euphotic depth (where the light falls to 0.1 W/m²) and the day length ([`DayLength`](@ref) with
[`PISCESDayLength`](@ref OceanBioME.PISCESDayLength)) are each one object, shared by every component which reads them. The calcite sinks with
the large particles, and the iron precipitation reads the pH the inorganic carbon computes.

The biogeochemistry reads the temperature tracer `T` and the salinity tracer `S`, which the model must have.

External inputs (the dissolution of dust into iron, phosphate and silicate, river and sediment iron, atmospheric
deposition) and the air-sea fluxes are not included, and should be applied as Oceananigans `Forcing`s and boundary
conditions; see [the PISCES page](@ref pisces_preset).

Keyword Arguments
=================

- `grid`: (required) the geometry to build the model on
- `mixed_layer`: the [`MixedLayerProperties`](@ref) the components share, which by default diagnoses the mixed layer
  depth from the buoyancy and averages the light down to PISCES's light extinction depth
- `latitude`: the latitude (°N) for the day length, or `nothing` for the grid's
- `sea_ice_concentration`: the sea ice concentration which shades the plankton, the nitrification and the nitrogen
  fixation (a number, a field, or a function of `(i, j, k, grid, bgc, fields, auxiliary_fields)`), or `nothing`
- `dust_deposition`: the dust deposited at the surface (kg/m²/s, a number, a field, or a function), which scavenges
  iron at every depth as the dust concentration it gives sinking at 2 m/day, or `nothing`
- `carbon_chemistry`: the carbon chemistry of the calcite saturation and the pH
- `surface_PAR`: the surface photosynthetically active radiation passed to the default light model
- `sediment`: the sediment; with `nothing` the bottom is closed
- `open_bottom`: whether the particles sink out of the bottom of the domain, by default only with a `sediment`
- any other keyword argument is forwarded to [`NutrientsPlanktonDetritus`](@ref) (e.g. `nutrients`, `plankton`,
  `detritus`, `inorganic_carbon`, `oxygen`, `light_attenuation`)

Example
=======

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> biogeochemistry = PISCES(grid; latitude = 30);

julia> Oceananigans.Biogeochemistry.required_biogeochemical_tracers(biogeochemistry)
(:NO₃, :NH₄, :PO₄, :Fe, :Si, :nanoC, :nanoChl, :nanoFe, :diatC, :diatChl, :diatFe, :diatSi, :microzooC, :mesozooC, :DOC, :POC, :GOC, :sPFe, :bPFe, :PSi, :DIC, :Alk, :CaCO₃, :O₂)
```
"""
PISCES(grid::AbstractGrid; latitude = nothing, kwargs...) =
    pisces(grid, EuphoticDepth(grid; light_level = 0.1), DayLength(grid; latitude), CenterField(grid); latitude, kwargs...)

function pisces(grid::AbstractGrid{FT}, euphotic_depth, day_length, pH;
                mixed_layer = MixedLayerProperties(grid; averaged_fields = (:PAR, :PAR₁, :PAR₂, :PAR₃),
                                                         maximum_averaging_depth = pisces_light_extinction_depth),
                latitude = nothing,
                sea_ice_concentration = nothing,
                dust_deposition = nothing, # kg/m²/s
                carbon_chemistry = CarbonChemistry(FT),
                surface_PAR = default_surface_PAR,
                sediment = MetamodelBurialSediment(grid),
                open_bottom = !isnothing(sediment),
                nutrients = Nutrients(NitrateAmmonia{FT}(; nitrification_rate = 0.05 / day, # 1/s (nitrif)
                                                           nitrification_light_limit = HyperbolicLightInhibition(FT; light = mixed_layer,
                                                                                                                     sea_ice_concentration),
                                                           oxygen_limited_nitrification = true,
                                                           anammox_nitrate_ratio = 3 / 5, # mol N / mol N (rdenita)
                                                           nitrogen_fixation = ImplicitNitrogenFixation(FT; sea_ice_concentration)),
                                      PO₄,
                                      SpeciatedIron(grid; scavenging = ConcentrationScavenging(FT; dust = pisces_dust(FT, dust_deposition),
                                                                                                  particles = (:POC, :GOC, :CaCO₃, :PSi)),
                                                          precipitation = IronPrecipitation(FT; pH)),
                                      Si),
                plankton = PISCESPlankton(grid; latitude, sea_ice_concentration, mixed_layer, euphotic_depth, day_length),
                detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                                dissolved_remineralisation_rate = ImplicitBacterialRemineralisation(grid; mixed_layer, euphotic_depth,
                                                                                                                          iron_uptake = ImplicitBacterialIronUptake(grid)),
                                                particulate_remineralisation_rate = ReactivityContinuum(grid, (:POC, :GOC); mixed_layer,
                                                                                                            temperature_sensitivity = 0.0631, # 1/°C (p4zint.F90:48)
                                                                                                            steady_mixed_layer = (:POC,),
                                                                                                            inflows = (; POC = :GOC),
                                                                                                            update_interval = 1day),
                                                dissolved_fraction_of_remineralisation = (1, 1),
                                                sinking_speeds = (2 / day, # m/s (wsbio)
                                                                  DepthDependantSinkingSpeed(FT; mixed_layer, euphotic_depth)),
                                                class_transfers = ClassTransfers(pisces_aggregation(FT)...,
                                                                                 Fragmentation(FT; source = :GOC, destination = :POC,
                                                                                                   rate = PISCESShrinkingRate(convert(FT, 0.04 / 2.56 / (1 - 50^(-0.04))))); # (solgoc)
                                                                                 shear = mixed_layer),
                                                fixed_nitrogen_partitioning = (DOC = 1/3, POC = 2/9, GOC = 1/9), # (p4zsed.F90:248-257)
                                                fixed_iron_ratio = 30e-6,                                        # mol Fe / mol C (p4zsed.F90:255)
                                                particulate_iron = (POC = :sPFe, GOC = :bPFe),
                                                biogenic_silica = (GOC = :PSi,),
                                                silica_dissolution = SilicaDissolution(grid; mixed_layer, euphotic_depth),
                                                open_bottom),
                inorganic_carbon = ExplicitCalciumCarbonate(grid; calcium_carbonate_dissolution_rate = 100 / (365day / 12), # 1/s (kdca per month)
                                                                  calcium_carbonate_dissolution_exponent = 4.7,             # (nca)
                                                                  calcium_carbonate_dissolution_threshold = 0.8,            # (p4zlys.F90:104)
                                                                  calcium_carbonate_near_saturation_dissolution_exponent = 0.11, # (p4zlys.F90:91,109)
                                                                  calcium_carbonate_sinking_speed = detritus.sinking.sinking_speeds.GOC.w,
                                                                  carbon_chemistry,
                                                                  nitrogen_only_alkalinity = true,
                                                                  pH),
                oxygen = Oxygen(FT; production_oxygen_carbon_ratio = pisces_o2ut,                      # mol O₂ / mol C (o2ut)
                                    nitrification_oxygen_nitrogen_ratio = pisces_o2nit / pisces_rno3,  # mol O₂ / mol N (o2nit)
                                    low_oxygen_limit = (0.4 * 6 - 1) / 1.4,                            # mmol O₂/m³ (p4zint.F90:87-96, oxymin = 1)
                                    low_oxygen_width = 6 - (0.4 * 6 - 1) / 1.4,                        # mmol O₂/m³
                                    low_oxygen_half_saturation = 1,                                    # mmol O₂/m³ (oxymin)
                                    limit_plankton_oxygen = false,
                                    denitrification_carbon_nitrogen_ratio = 1 / (pisces_rno3 * pisces_rdenit), # mol C / mol N (rdenit)
                                    denitrification_nitrate_threshold = pisces_rno3,                   # mmol N/m³ (p4zrem.F90:123)
                                    nitrate_depletion_timescale = pisces_reference_time_step,          # s
                                    residual_nitrate = pisces_rno3 * 1e6 * eps() / 2),                 # mmol N/m³ (rtrn)
                light_attenuation = MultiBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; attenuation = TabulatedChlorophyllAttenuation(FT)),
                kwargs...) where FT

    return NutrientsPlanktonDetritus(grid; nutrients, plankton, detritus, inorganic_carbon, oxygen, light_attenuation, sediment, kwargs...)
end
