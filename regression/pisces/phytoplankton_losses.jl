using OceanBioME.Models.NutrientsPlanktonDetritusModels: particulate_iron_production, particulate_iron_grazing, solid_silicon_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: particulate_class_production, grazing
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: biological_calcium_carbonate_precipitation,
                                                                             biological_calcium_carbonate_dissolution,
                                                                             particulate_calcium_carbonate_production
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: losses

@inline member_losses(i, j, k, grid, member, ::Val{process}, bgc, fields) where process =
    getproperty(losses(i, j, k, grid, member, bgc, fields, fields), process)

# what the plankton make of a particulate class less what they graze of it
@inline class_production(i, j, k, grid, class, bgc, fields) =
    particulate_class_production(i, j, k, grid, bgc.plankton, class, 0, bgc, fields, fields) -
    grazing(i, j, k, grid, class, bgc.plankton, bgc, fields, fields)

@inline class_iron(i, j, k, grid, class, bgc, fields) =
    particulate_iron_production(i, j, k, grid, bgc.plankton, class, bgc, fields, fields) -
    particulate_iron_grazing(i, j, k, grid, bgc.plankton, class, bgc, fields, fields)

@inline biogenic_silica(i, j, k, grid, bgc, fields) = solid_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, fields)
@inline calcite(i, j, k, grid, bgc, fields) = particulate_calcium_carbonate_production(i, j, k, grid, bgc.plankton, bgc, fields, fields)

@inline net_calcite_dissolution(i, j, k, grid, bgc, fields) =
    biological_calcium_carbonate_dissolution(i, j, k, grid, bgc.plankton, bgc, fields, fields) -
    biological_calcium_carbonate_precipitation(i, j, k, grid, bgc.plankton, bgc, fields, fields)

@inline calcite_carbon(i, j, k, grid, bgc, fields) = net_calcite_dissolution(i, j, k, grid, bgc, fields)
@inline calcite_alkalinity(i, j, k, grid, bgc, fields) = 2 * net_calcite_dissolution(i, j, k, grid, bgc, fields)

# whether NEMO's dump of `case` has a process term `term` (one term or a routine's) of its tracer `nemo_name`
function has_pisces_terms(case, nemo_name, term)
    variables = NCDataset(dataset -> collect(keys(dataset)), pisces_file(case))

    return any(variable -> variable == term * "__" * nemo_name ||
                           (count('_', term) == 1 && startswith(variable, term * "_") && endswith(variable, "__" * nemo_name)), variables)
end

"""
    phytoplankton_losses_regression(arch, case; tolerance = 1e-11)

Compare the losses of the phytoplankton of a `PISCESPlankton` with NEMO's nanophytoplankton and diatoms, in the model
of `pisces_phytoplankton_model`, with NEMO's `p4zmort.F90` in every column of `case` (the aggregation and linear
mortality of each: `R_mort_zrespp`, `R_mort_ztortp`, `R_mort_zrespp2`, `R_mort_ztortp2`), and what all the plankton
put into and graze from the detritus and calcium carbonate with the sum of NEMO's terms of `p4zmort.F90`,
`p4zmicro.F90` and `p4zmeso.F90`: the carbon of the particulate classes `POC` and `GOC`, their iron (against `SFe` and
`BFe`), the biogenic silica (against `GSi`) and the calcium carbonate, with the dissolved inorganic carbon and
alkalinity it takes and gives. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest
magnitude in the column, and elsewhere the absolute difference is held to that. Returns one row per quantity with the
largest absolute and relative differences.
"""
function phytoplankton_losses_regression(arch, case; tolerance = 1e-11)
    rates = (R_mort_zrespp = (:nano, :aggregation), R_mort_ztortp = (:nano, :linear),
             R_mort_zrespp2 = (:diat, :aggregation), R_mort_ztortp2 = (:diat, :linear))

    # the plankton's quantity and NEMO's terms of p4zmort.F90, p4zmicro.F90 and p4zmeso.F90 it is the sum of
    all_terms(nemo_name) = ("T_mort", "T_micro", "T_meso") .=> nemo_name
    calcite_terms(nemo_name, meso_term) = ("T_mort_zprcaca", "T_micro_zprcaca", "T_meso_zprcaca", meso_term) .=> nemo_name

    routed = ("POC" => (class_production, (Val(:POC),), all_terms("POC")),
              "GOC" => (class_production, (Val(:GOC),), all_terms("GOC")),
              "SFe" => (class_iron, (Val(:POC),), all_terms("SFe")),
              "BFe" => (class_iron, (Val(:GOC),), all_terms("BFe")),
              "GSi" => (biogenic_silica, (), all_terms("GSi")),
              "CaCO3" => (calcite, (), all_terms("CaCO3")),
              "DIC (calcite)" => (calcite_carbon, (), calcite_terms("DIC", "T_meso_zgrazcal")),
              "Alkalini (calcite)" => (calcite_alkalinity, (), ("T_mort_zprcaca", "T_micro_zprcaca", "T_meso_zgrazcal") .=> "Alkalini"))

    quantities = (map(String, keys(rates))..., map(name -> "plankton $name", first.(routed))...)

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

        for (name, (f, arguments, terms)) in routed
            computed = Field(KernelFunctionOperation{Center, Center, Center}(f, grid, arguments..., bgc, fields))
            compute!(computed)
            nemo = sum(pisces_tendency(case, nemo_name; term) for (term, nemo_name) in terms if has_pisces_terms(case, nemo_name, term))
            record!("plankton $name", computed, nemo, column)
        end
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2], tolerance) for quantity in quantities]
end
