using OceanBioME: NutrientsPlanktonDetritus, Nutrients, ExplicitCalciumCarbonate, PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: Abiotic, InstantRemineralisationDetritus
using Oceananigans.Fields: ConstantField
using Oceananigans.TimeSteppers: update_state!

"""
    calcite_dissolution_regression(arch, case; tolerance = 1e-9)

Compare the `CaCO₃`, `DIC` and `Alk` tendencies of an `ExplicitCalciumCarbonate`, given NEMO's calcite saturation
`F_lys_zomegaca`, its dissolution rate `kdca` (per month of 365/12 days, p4zlys.F90:113,185) and order `nca`, and
its exponent of 0.11 from a saturation of 0.8, with NEMO's calcite dissolution `Jlys_` in every column of `case`. Returns one row per tracer with the largest absolute
and relative differences.
"""
function calcite_dissolution_regression(arch, case; tolerance = 1e-9)
    month = 365 * 86400 / 12 # s
    saturation = pisces_variable(case, "F_lys_zomegaca")
    nemo_names = (CaCO₃ = "CaCO3", DIC = "DIC", Alk = "Alkalini")

    differences = Dict(name => (0.0, 0.0) for name in keys(nemo_names))

    for column in axes(saturation, 2)
        grid = pisces_column_grid(arch, case, column)

        prescribed_saturation = CenterField(grid)
        set_from_reference!(prescribed_saturation, saturation, column)

        inorganic_carbon = ExplicitCalciumCarbonate(grid; prescribed_saturation,
                                                          calcium_carbonate_dissolution_rate = pisces_namelist_parameter(case, "kdca") / month,
                                                          calcium_carbonate_dissolution_exponent = pisces_namelist_parameter(case, "nca"),
                                                          calcium_carbonate_dissolution_threshold = 0.8, # p4zlys.F90:104
                                                          calcium_carbonate_near_saturation_dissolution_exponent = 0.11) # p4zlys.F90:91,109

        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(),
                                                          nutrients = Nutrients(nothing, nothing, nothing, nothing),
                                                          detritus = InstantRemineralisationDetritus(),
                                                          inorganic_carbon,
                                                          light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(0)))

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, advection = nothing, closure = nothing)

        set_from_pisces!(model.tracers, case, column, nemo_names)
        update_state!(model)

        for (name, nemo_name) in pairs(nemo_names)
            column_differences = reference_difference(model.timestepper.Gⁿ[name], pisces_tendency(case, nemo_name; term = "Jlys_"), column)
            differences[name] = max.(differences[name], column_differences)
        end
    end

    return [(; case, quantity = "Jlys_" * nemo_name, absolute = differences[name][1], relative = differences[name][2], tolerance)
            for (name, nemo_name) in pairs(nemo_names)]
end
