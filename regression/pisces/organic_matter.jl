using OceanBioME: ImplicitBacterialRemineralisation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: inorganic_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: bacterial_limitation
using Oceananigans.TimeSteppers: compute_tendencies!

"""
    pisces_bacterial_remineralisation(grid, case, column)

`ImplicitBacterialRemineralisation` with the parameters NEMO ran `case` with, its `hmld` and `heup_01` of `column`, and its
micro- and mesozooplankton carbon `ZOO + ZOO2` prescribed as the zooplankton.
"""
function pisces_bacterial_remineralisation(grid, case, column; kwargs...)
    parameter(name) = pisces_namelist_parameter(case, name)

    surface(name) = (field = Field{Center, Center, Nothing}(grid); set!(field, pisces_variable(case, name)[column]); field)

    zooplankton = CenterField(grid)
    set_from_reference!(zooplankton, pisces_tracer(case, "ZOO") .+ pisces_tracer(case, "ZOO2"), column)

    return ImplicitBacterialRemineralisation(grid; rate_per_bacterial_carbon = parameter("xremikc") / day,
                                           nitrogen_half_saturation = 1e6 * pisces_rno3 * parameter("concbno3"),
                                           phosphate_half_saturation = 1e6 / 117 * parameter("concbnh4"),
                                           iron_half_saturation = 1e6 * parameter("concbfe"),
                                           dissolved_organic_carbon_half_saturation = 1e6 * parameter("xkdoc"),
                                           mixed_layer_depth = surface("hmld"),
                                           euphotic_depth = surface("heup_01"),
                                           zooplankton,
                                           regularisation = pisces_attribute(case, "rtrn"),
                                           kwargs...)
end

"""
    bacterial_remineralisation_regression(arch, case; tolerance = 1e-12)

Compare the remineralisation of the `DOC` of a `DissolvedParticulate` by a [`pisces_bacterial_remineralisation`](@ref)
with NEMO's in every column of `case`: its bacterial carbon with `F_rem_zdepbac` above and below the deepest of the
mixed layer and euphotic depths, its limitation with `M_xlimbac`, and, with NEMO's bacterial carbon, its tendency of
the `DOC` with NEMO's `T_rem_ztemp__DOC`, the oxic and anoxic remineralisation, and its remineralised carbon
(`inorganic_waste`) with `T_rem_ztemp__DIC`. Below the depth NEMO scales the bacterial carbon by the depths of its T
points, `gdept`, which are up to 1 m from the cell centres, so the difference there is held to `depth_scaling_tolerance`. Returns one row per quantity with the largest absolute and relative differences.
"""
function bacterial_remineralisation_regression(arch, case; tolerance = 1e-12, depth_scaling_tolerance = 1e-2)
    mbkt = pisces_variable(case, "mbkt")
    gdept = pisces_variable(case, "gdept")
    hmld, heup = pisces_variable(case, "hmld"), pisces_variable(case, "heup_01")

    bacteria = 1e6 .* pisces_variable(case, "F_rem_zdepbac")

    quantities = ("F_rem_zdepbac above", "F_rem_zdepbac below", "M_xlimbac", "T_rem_ztemp__DOC", "T_rem_ztemp__DIC")
    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)
    record!(quantity, field, values, column; cells = :) =
        differences[quantity] = max.(differences[quantity], reference_difference(field, values, column; cells))

    for column in eachindex(mbkt)
        grid = pisces_column_grid(arch, case, column)
        Nz = size(grid, 3)
        remineralisation = pisces_bacterial_remineralisation(grid, case, column)

        detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); dissolved_remineralisation_rate = remineralisation,
                                        particulate_remineralisation_rate = (0, 0))

        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(),
                                                          nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_rate = 0),
                                                                                  phosphate = NutrientsModels.PO₄, iron = NutrientsModels.Fe),
                                                          detritus,
                                                          light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(0)))

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, advection = nothing, closure = nothing)

        set_from_pisces!(model.tracers, case, column, (DOC = "DOC", NO₃ = "NO3", NH₄ = "NH4", PO₄ = "PO4", Fe = "Fer"))
        update_state!(model)

        depth = max(hmld[column], heup[column], gdept[1, column])
        above = findall(k -> gdept[Nz + 1 - k, column] < depth, 1:Nz) # counted up from the bottom
        below = setdiff(1:Nz, above)

        record!("F_rem_zdepbac above", remineralisation.bacterial_carbon, bacteria, column; cells = above)
        isempty(below) || record!("F_rem_zdepbac below", remineralisation.bacterial_carbon, bacteria, column; cells = below)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = Oceananigans.fields(model)
        auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

        record!("M_xlimbac", field_of((i, j, k, grid) -> bacterial_limitation(remineralisation, i, j, k, fields), grid),
                pisces_variable(case, "M_xlimbac"), column)

        # the rest with NEMO's bacterial carbon, which below the depth differs by NEMO's depths of its T points
        set_from_reference!(remineralisation.bacterial_carbon, bacteria, column)
        compute_tendencies!(model, [])

        record!("T_rem_ztemp__DOC", model.timestepper.Gⁿ.DOC, pisces_tendency(case, "DOC"; term = "T_rem_ztemp"), column)
        record!("T_rem_ztemp__DIC", field_of(inorganic_waste, grid, bgc.detritus, bgc, fields, auxiliary_fields),
                pisces_tendency(case, "DIC"; term = "T_rem_ztemp"), column)
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2],
               tolerance = quantity == "F_rem_zdepbac below" ? depth_scaling_tolerance : tolerance) for quantity in quantities]
end

"""
    fixed_organic_matter_regression(arch, case; tolerance = 1e-9, threshold = 1e-9)

Compare the organic matter which a `DissolvedParticulate` takes from the nitrogen fixed by NEMO's implicit diazotrophs,
with NEMO's partition of a third to `DOC`, two ninths to `POC` and a ninth to `GOC` (p4zsed.F90:248-257, `xtemp13` and
`xtemp23`), with NEMO's process terms `T_sed_zfact__DOC`, `__POC` and `__GOC` in every column of `case` (in nitrogen,
the currency of `Abiotic` plankton, at NEMO's 16/117 mol N / mol C), and the ammonium and phosphate which remain with
`T_sed_zfact__NH4` and `T_sed_zfact__PO4`, given NEMO's daily mean PAR `etot_ndcy` and temperature. The relative
difference is only measured where NEMO's value exceeds `threshold` of its largest magnitude in the column, and elsewhere
the absolute difference is held to that.
"""
function fixed_organic_matter_regression(arch, case; tolerance = 1e-9, threshold = 1e-9)
    mbkt = pisces_variable(case, "mbkt")
    nitrogen_per_carbon = pisces_rno3

    references = (DOC = nitrogen_per_carbon .* pisces_tendency(case, "DOC"; term = "T_sed_zfact"),
                  POC = nitrogen_per_carbon .* pisces_tendency(case, "POC"; term = "T_sed_zfact"),
                  GOC = nitrogen_per_carbon .* pisces_tendency(case, "GOC"; term = "T_sed_zfact"),
                  NH₄ = pisces_tendency(case, "NH4"; term = "T_sed_zfact"),
                  PO₄ = pisces_tendency(case, "PO4"; term = "T_sed_zfact"))

    quantities = (DOC = "T_sed_zfact__DOC", POC = "T_sed_zfact__POC", GOC = "T_sed_zfact__GOC",
                  NH₄ = "T_sed_zfact__NH4", PO₄ = "T_sed_zfact__PO4")

    differences = Dict(name => (0.0, 0.0) for name in keys(references))

    for column in eachindex(mbkt)
        grid = pisces_column_grid(arch, case, column)

        daily_PAR = CenterField(grid)
        set_from_reference!(daily_PAR, pisces_variable(case, "etot_ndcy"), column)

        nitrogen = NitrateAmmonia(; nitrification_rate = 0, nitrogen_fixation = pisces_nitrogen_fixation(case, column))

        detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); dissolved_remineralisation_rate = 0,
                                        particulate_remineralisation_rate = (0, 0),
                                        fixed_nitrogen_partitioning = (DOC = 1/3, POC = 2/9, GOC = 1/9))

        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(),
                                                          nutrients = Nutrients(; nitrogen, phosphate = NutrientsModels.PO₄, iron = NutrientsModels.Fe),
                                                          detritus,
                                                          light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(daily_PAR))

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, advection = nothing, closure = nothing, tracers = :T)

        set_from_pisces!(model.tracers, case, column, (NO₃ = "NO3", NH₄ = "NH4", PO₄ = "PO4", Fe = "Fer"))
        set_from_reference!(model.tracers.T, pisces_variable(case, "T"), column)
        update_state!(model)

        for name in keys(references)
            column_threshold = threshold * maximum(abs, references[name][:, column])
            differences[name] = max.(differences[name],
                                     reference_difference(model.timestepper.Gⁿ[name], references[name], column; threshold = column_threshold))
        end
    end

    return [(; case, quantity = quantities[name], absolute = differences[name][1], relative = differences[name][2], tolerance)
            for name in keys(references)]
end
