using OceanBioME.Models.NutrientsPlanktonDetritusModels: particulate_iron_production, solid_silicon_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: particulate_class_production
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: biological_calcium_carbonate_precipitation,
                                                                             particulate_calcium_carbonate_production
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: losses

@inline member_losses(i, j, k, grid, member, ::Val{process}, bgc, fields) where process =
    getproperty(losses(i, j, k, grid, member, bgc, fields, fields), process)

@inline class_production(i, j, k, grid, class, bgc, fields) =
    particulate_class_production(i, j, k, grid, bgc.plankton, class, 0, bgc, fields, fields)

@inline class_iron(i, j, k, grid, class, bgc, fields) = particulate_iron_production(i, j, k, grid, bgc.plankton, class, bgc, fields, fields)
@inline biogenic_silica(i, j, k, grid, bgc, fields) = solid_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, fields)
@inline calcite(i, j, k, grid, bgc, fields) = particulate_calcium_carbonate_production(i, j, k, grid, bgc.plankton, bgc, fields, fields)
@inline calcite_carbon(i, j, k, grid, bgc, fields) = -biological_calcium_carbonate_precipitation(i, j, k, grid, bgc.plankton, bgc, fields, fields)
@inline calcite_alkalinity(i, j, k, grid, bgc, fields) = -2 * biological_calcium_carbonate_precipitation(i, j, k, grid, bgc.plankton, bgc, fields, fields)

"""
    phytoplankton_losses_regression(arch, case; tolerance = 1e-11)

Compare the losses of a `PISCESPlankton` with NEMO's nanophytoplankton and diatoms, built and given NEMO's state and
shear `xdiss` as for `phytoplankton_growth_regression`, with NEMO's `p4zmort.F90` in every column of `case`: the
aggregation and linear mortality of each (`R_mort_zrespp`, `R_mort_ztortp`, `R_mort_zrespp2`, `R_mort_ztortp2`), the
tendency of each phytoplankton tracer (against the sum of NEMO's `T_prod` and `T_mort` terms), the carbon of the losses
to the particulate classes `POC` and `GOC`, their iron (against `SFe` and `BFe`), their silicon (against `GSi`) and the
calcium carbonate formed with them, with the dissolved inorganic carbon and alkalinity it takes. The relative
difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the column, and elsewhere the
absolute difference is held to that. Returns one row per quantity with the largest absolute and relative differences.
"""
function phytoplankton_losses_regression(arch, case; tolerance = 1e-11)
    rates = (R_mort_zrespp = (:nano, :aggregation), R_mort_ztortp = (:nano, :linear),
             R_mort_zrespp2 = (:diat, :aggregation), R_mort_ztortp2 = (:diat, :linear))

    routed = ("T_mort__POC" => (class_production, (Val(:POC),), "POC"),
              "T_mort__GOC" => (class_production, (Val(:GOC),), "GOC"),
              "T_mort__SFe" => (class_iron, (Val(:POC),), "SFe"),
              "T_mort__BFe" => (class_iron, (Val(:GOC),), "BFe"),
              "T_mort__GSi" => (biogenic_silica, (), "GSi"),
              "T_mort__CaCO3" => (calcite, (), "CaCO3"),
              "T_mort__DIC" => (calcite_carbon, (), "DIC"),
              "T_mort__Alkalini" => (calcite_alkalinity, (), "Alkalini"))

    quantities = (map(String, keys(rates))...,
                  map(nemo_name -> "T_prod+T_mort__$nemo_name", values(pisces_phytoplankton_tracers))...,
                  first.(routed)...)

    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)
    record!(quantity, field, values, column) =
        differences[quantity] = max.(differences[quantity],
                                     reference_difference(field, values, column; threshold = 1e-9 * maximum(abs, values[:, column])))

    for column in eachindex(pisces_variable(case, "gphit"))
        model = pisces_phytoplankton_model(arch, case, column)
        grid = model.grid
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = merge(model.tracers, model.auxiliary_fields)

        for (rate, (member, process)) in pairs(rates)
            computed = Field(KernelFunctionOperation{Center, Center, Center}(member_losses, grid, bgc.plankton.phytoplankton[member],
                                                                             Val(process), bgc, fields))
            compute!(computed)
            record!(String(rate), computed, 1e6 .* pisces_variable(case, String(rate)), column)
        end

        for (name, nemo_name) in pairs(pisces_phytoplankton_tracers)
            nemo = pisces_tendency(case, nemo_name; term = "T_prod") .+ pisces_tendency(case, nemo_name; term = "T_mort")
            record!("T_prod+T_mort__$nemo_name", model.timestepper.Gⁿ[name], nemo, column)
        end

        for (quantity, (f, arguments, nemo_name)) in routed
            computed = Field(KernelFunctionOperation{Center, Center, Center}(f, grid, arguments..., bgc, fields))
            compute!(computed)
            record!(quantity, computed, pisces_tendency(case, nemo_name; term = "T_mort"), column)
        end
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2], tolerance) for quantity in quantities]
end
