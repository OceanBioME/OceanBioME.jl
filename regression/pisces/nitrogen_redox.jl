using OceanBioME: NutrientsPlanktonDetritus, Nutrients, NitrateAmmonia, HyperbolicLightInhibition, ImplicitNitrogenFixation,
                  Detritus, Oxygen, PrescribedPhotosyntheticallyActiveRadiation, MixedLayerProperties
using OceanBioME.Models.NutrientsPlanktonDetritusModels: Abiotic, InstantRemineralisationDetritus, anoxic_fraction, denitrification
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: NutrientsModels, nitrification, anammox
using OceanBioME.Models.NutrientsPlanktonDetritusModels.OxygenModels: denitrification_nitrate_limitation
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.Units: day
using Oceananigans.TimeSteppers: update_state!

# NEMO's stoichiometry (trcini_pisces.F90:189-194)
const pisces_rno3 = 16 / 117
const pisces_o2ut = 138 / 117
const pisces_o2nit = 32 / 117
const pisces_rdenit = ((pisces_o2ut + pisces_o2nit) * 0.80 - pisces_rno3 - pisces_rno3 * 0.60) / pisces_rno3

"""
    pisces_oxygen(case)

`Oxygen` with NEMO's anoxic fraction `nitrfac` and `nitrfac2` (p4zint.F90:87-96), oxic remineralisation and
denitrification (p4zrem.F90:117-136), zooplankton respiration unlimited by the oxygen, and the time step of `case` as
the time over which denitrification and anammox may take the nitrate above NEMO's `rtrn` (p4zrem.F90:125,160).
"""
function pisces_oxygen(case)
    oxymin = 1e6 * pisces_namelist_parameter(case, "oxymin") # mmol O₂ / m³
    limit = (0.4 * 6 - oxymin) / 1.4

    return Oxygen(; production_oxygen_carbon_ratio = pisces_o2ut,
                    nitrification_oxygen_nitrogen_ratio = pisces_o2nit / pisces_rno3,
                    low_oxygen_limit = limit,
                    low_oxygen_width = 6 - limit,
                    low_oxygen_half_saturation = oxymin,
                    limit_plankton_oxygen = false,
                    denitrification_carbon_nitrogen_ratio = 1 / (pisces_rno3 * pisces_rdenit),
                    denitrification_nitrate_threshold = 1e-6 * 1e6 * pisces_rno3,
                    nitrate_depletion_timescale = pisces_attribute(case, "rfact2"),
                    residual_nitrate = 1e6 * pisces_rno3 * pisces_attribute(case, "rtrn"))
end

"""
    pisces_dissolved_organic_carbon_remineralisation(case)

NEMO's remineralisation of dissolved organic carbon before it is split by the oxygen, `zremikc × DOC`
(p4zrem.F90:112-114), in mmol C / m³ / s.
"""
function pisces_dissolved_organic_carbon_remineralisation(case)
    rfact2 = pisces_attribute(case, "rfact2")
    xstep = rfact2 / 86400
    xremikc = pisces_namelist_parameter(case, "xremikc")

    zremik = max.(xstep / 1e-6 .* pisces_variable(case, "M_xlimbac") .* pisces_variable(case, "F_rem_zdepbac"), 2.74e-4 * xstep / xremikc)

    return xremikc .* zremik .* pisces_tracer(case, "DOC") ./ rfact2
end

"""
    pisces_nitrogen_fixation(case, column)

`ImplicitNitrogenFixation` with the parameters NEMO ran `case` with (p4zsed.F90:222-237) and the sea ice concentration
`fr_i` of `column`.
"""
pisces_nitrogen_fixation(case, column) =
    ImplicitNitrogenFixation(; fixation_rate = 1e6 * pisces_namelist_parameter(case, "nitrfix") / day,
                               ammonium_half_saturation = 1e6 * pisces_rno3 * pisces_namelist_parameter(case, "concnnh4"),
                               nitrate_half_saturation = 1e6 * pisces_rno3 * pisces_namelist_parameter(case, "concnno3"),
                               iron_half_saturation = 1e6 * pisces_namelist_parameter(case, "concfediaz"),
                               phosphate_half_saturation = 1e6 / 117 * 1e-6, # p4zsed.F90:232
                               light_saturation = pisces_namelist_parameter(case, "diazolight"),
                               sea_ice_concentration = pisces_variable(case, "fr_i")[column])

field_of(f, grid, args...) = Field(KernelFunctionOperation{Center, Center, Center}(f, grid, args...))

"""
    pisces_nitrogen_redox_regression(arch, case; tolerance = 1e-9, threshold = 1e-9)

Compare NEMO's anoxic factors, nitrification, anammox (`zdenitnh4`), denitrification, oxic remineralisation and
nitrogen fixation in every column of `case` with those of `NitrateAmmonia` and `Oxygen` configured as PISCES, given
NEMO's state after sinking, its remineralisation of dissolved organic carbon as that of a `Detritus`, its PAR `etot`
averaged over its mixed layer `hmld` by a `MixedLayerProperties` for the nitrification, its daily mean PAR `etot_ndcy` for the fixation, its temperature
and its sea ice concentration `fr_i`. The fixation is compared with the nitrogen NEMO fixes, three times the part it
puts into ammonium (p4zsed.F90:248), and its oxygen with the part of NEMO's which would be the nitrification of that
nitrogen (p4zsed.F90:254). The relative difference is only measured where NEMO's value exceeds `threshold` of its
largest magnitude in the column, and elsewhere the absolute difference is held to that.
"""
function pisces_nitrogen_redox_regression(arch, case; tolerance = 1e-9, threshold = 1e-9)
    remineralisation = pisces_dissolved_organic_carbon_remineralisation(case)
    light = pisces_variable(case, "etot")
    mixed_layer_depth = pisces_variable(case, "hmld")
    daily_light = pisces_variable(case, "etot_ndcy")
    sea_ice_concentration = pisces_variable(case, "fr_i")

    fixed_nitrogen = 3 .* pisces_tendency(case, "NH4"; term = "T_sed_zfact")
    fixation_oxygen = 3 * pisces_o2nit / (2 * pisces_o2ut + 3 * pisces_o2nit) .* pisces_tendency(case, "O2"; term = "T_sed_zfact")

    rem(term, tracer) = pisces_tendency(case, tracer; term = "T_rem_" * term)

    references = (nitrfac = pisces_variable(case, "M_nitrfac"),
                  nitrfac2 = pisces_variable(case, "M_nitrfac2"),
                  nitrification = rem("zonitr", "NO3"),
                  anammox_ammonium = rem("zdenitnh4", "NH4"),
                  anammox_nitrate = rem("zdenitnh4", "NO3"),
                  denitrification = rem("denitr", "NO3"),
                  nitrate = rem("zonitr", "NO3") .+ rem("denitr", "NO3") .+ rem("zdenitnh4", "NO3"),
                  oxygen = rem("zolimic", "O2") .+ rem("zonitr", "O2"),
                  fixation = fixed_nitrogen,
                  fixation_oxygen = fixation_oxygen)

    quantities = (nitrfac = "M_nitrfac",
                  nitrfac2 = "M_nitrfac2",
                  nitrification = "T_rem_zonitr__NO3",
                  anammox_ammonium = "T_rem_zdenitnh4__NH4",
                  anammox_nitrate = "T_rem_zdenitnh4__NO3",
                  denitrification = "T_rem_denitr__NO3",
                  nitrate = "T_rem_zonitr+denitr+zdenitnh4__NO3",
                  oxygen = "T_rem_zolimic+zonitr__O2",
                  fixation = "3 T_sed_zfact__NH4",
                  fixation_oxygen = "o2nit share of T_sed_zfact__O2")

    differences = Dict(name => (0.0, 0.0) for name in keys(references))

    for column in axes(remineralisation, 2)
        grid = pisces_column_grid(arch, case, column)
        oxygen = pisces_oxygen(case)

        # nitrification, anammox, denitrification and oxic remineralisation
        PAR = CenterField(grid)
        set_from_reference!(PAR, light, column)

        mixed_layer = MixedLayerProperties(grid; depth = mixed_layer_depth[column], maximum_averaging_depth = pisces_light_extinction_depth)

        nitrogen = NitrateAmmonia(; nitrification_rate = pisces_namelist_parameter(case, "nitrif") / day,
                                    nitrification_light_limit = HyperbolicLightInhibition(; light = mixed_layer,
                                                                                               sea_ice_concentration = sea_ice_concentration[column]),
                                    oxygen_limited_nitrification = true,
                                    anammox_nitrate_ratio = 3 / 5) # rdenita

        # a detritus remineralised at 1/s whose carbon is NEMO's remineralisation, at `Abiotic`'s C:N of 106:16
        biogeochemistry = NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; nitrogen),
                                                          plankton = Abiotic(),
                                                          detritus = Detritus(grid; remineralisation_rate = 1, sinking_speed = 0),
                                                          oxygen,
                                                          light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR))

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, advection = nothing, closure = nothing)

        set_from_pisces!(model.tracers, case, column, (NO₃ = "NO3", NH₄ = "NH4", O₂ = "O2"))
        set_from_reference!(model.tracers.D, remineralisation .* 16 / 106, column)
        update_state!(model)

        bgc = biogeochemistry.underlying_biogeochemistry
        fields = Oceananigans.fields(model)
        auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

        computed = (nitrfac = field_of(anoxic_fraction, grid, oxygen, bgc, fields, auxiliary_fields),
                    nitrfac2 = field_of((i, j, k, grid) -> 1 - denitrification_nitrate_limitation(oxygen.denitrification_nitrate_threshold, @inbounds fields.NO₃[i, j, k]), grid),
                    nitrification = field_of(nitrification, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields),
                    anammox_ammonium = field_of((i, j, k, grid) -> -first(anammox(i, j, k, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields)), grid),
                    anammox_nitrate = field_of((i, j, k, grid) -> -last(anammox(i, j, k, grid, bgc.nutrients.nitrogen, bgc, fields, auxiliary_fields)), grid),
                    denitrification = field_of((i, j, k, grid) -> -denitrification(i, j, k, grid, oxygen, bgc, fields, auxiliary_fields), grid),
                    nitrate = model.timestepper.Gⁿ.NO₃,
                    oxygen = model.timestepper.Gⁿ.O₂)

        # nitrogen fixation
        daily_PAR = CenterField(grid)
        set_from_reference!(daily_PAR, daily_light, column)

        nitrogen_fixation = pisces_nitrogen_fixation(case, column)

        biogeochemistry = NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_rate = 0, nitrogen_fixation),
                                                                                  phosphate = NutrientsModels.PO₄,
                                                                                  iron = NutrientsModels.Fe),
                                                          plankton = Abiotic(),
                                                          detritus = InstantRemineralisationDetritus(),
                                                          oxygen,
                                                          light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(daily_PAR))

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, advection = nothing, closure = nothing, tracers = :T)

        set_from_pisces!(model.tracers, case, column, (NO₃ = "NO3", NH₄ = "NH4", O₂ = "O2", PO₄ = "PO4", Fe = "Fer"))
        set_from_reference!(model.tracers.T, pisces_variable(case, "T"), column)
        update_state!(model)

        computed = merge(computed, (fixation = model.timestepper.Gⁿ.NH₄, fixation_oxygen = model.timestepper.Gⁿ.O₂))

        for name in keys(references)
            column_threshold = threshold * maximum(abs, references[name][:, column])
            differences[name] = max.(differences[name], reference_difference(computed[name], references[name], column; threshold = column_threshold))
        end
    end

    return [(; case, quantity = quantities[name], absolute = differences[name][1], relative = differences[name][2], tolerance)
            for name in keys(references)]
end
