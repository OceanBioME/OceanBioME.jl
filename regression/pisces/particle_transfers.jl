using OceanBioME: OceanBioME, NutrientsPlanktonDetritus, Nutrients, DissolvedParticulate, ClassTransfers, AggregationTerm,
                  Fragmentation, PrescribedPhotosyntheticallyActiveRadiation, mixed_layer_depth
using OceanBioME.Light: euphotic_depth
using OceanBioME.Models.NutrientsPlanktonDetritusModels: Abiotic
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: class_transfer_rate, class_remineralisation_rate
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Fields: ConstantField
using Oceananigans.Grids: znode
using Oceananigans.TimeSteppers: update_state!
using Oceananigans.Units: day

const pisces_detritus_tracers = (DOC = "DOC", POC = "POC", GOC = "GOC")

# NEMO's coefficients (mol C/L)⁻¹ day⁻¹ in (mmol C/m³)⁻¹ s⁻¹
const pisces_aggregation_unit = 1e-6 / day

pisces_aggregation_term(source, partner, destination, shear_coefficient, constant_coefficient) =
    AggregationTerm(; source, partner, destination,
                      shear_coefficient = shear_coefficient * pisces_aggregation_unit,
                      constant_coefficient = constant_coefficient * pisces_aggregation_unit)

# the bilinear terms of each statement of p4zagg.F90 (lines 79-105), with 0.3 of the DOC able to aggregate
const pisces_aggregation_statements =
    (zagg     = ((:POC, :POC, :GOC, 12.5, 8.63), (:POC, :GOC, :GOC, 169.7, 132.8)),
     zaggdoc  = ((:DOC, :DOC, :POC, 0.3^2 * 12.0, 0), (:DOC, :POC, :POC, 0.3 * 9.05, 0.3 * 2.49)),
     zaggdoc2 = ((:DOC, :GOC, :GOC, 0.3 * 1.94, 0.3 * 1.37),),
     zaggdoc3 = ((:DOC, :DOC, :POC, 0, 0.3^2 * 127.8), (:DOC, :POC, :POC, 0, 0.3 * 725.7)))

# the classes each statement changes
const pisces_aggregation_classes = (zagg = (:POC, :GOC), zaggdoc = (:DOC, :POC), zaggdoc2 = (:DOC, :GOC), zaggdoc3 = (:DOC, :POC))

# the same terms with those of the same pair merged, as a model would have them
const pisces_aggregation_terms =
    ((:DOC, :DOC, :POC, 0.3^2 * 12.0, 0.3^2 * 127.8), (:DOC, :POC, :POC, 0.3 * 9.05, 0.3 * (2.49 + 725.7)),
     (:DOC, :GOC, :GOC, 0.3 * 1.94, 0.3 * 1.37), (:POC, :POC, :GOC, 12.5, 8.63), (:POC, :GOC, :GOC, 169.7, 132.8))

const solgoc = 0.04 / 2.56 / (1 - 50^(-0.04)) # p4zpoc.F90:535

# NEMO's sinking speed of the large particles at the bottom face of cell `k` below the deeper of the mixed layer and
# the euphotic depth (p4zsink.F90:89-93)
struct PISCESLargeParticleSinkingSpeed{FT, M, E}
             speed :: FT # m/s
     maximum_speed :: FT # m/s
      length_scale :: FT # m
       mixed_layer :: M
    euphotic_depth :: E
end

OceanBioME.Adapt.@adapt_structure PISCESLargeParticleSinkingSpeed

OceanBioME.update_column_properties!(model, w::PISCESLargeParticleSinkingSpeed) =
    update_column_properties!(model, (w.mixed_layer, w.euphotic_depth))

pisces_large_particle_sinking_speed(case, environment) =
    PISCESLargeParticleSinkingSpeed(pisces_namelist_parameter(case, "wsbio2") / day, pisces_namelist_parameter(case, "wsbio2max") / day,
                                    pisces_namelist_parameter(case, "wsbio2scale"), environment.mixed_layer, environment.euphotic_depth)

@inline function (w::PISCESLargeParticleSinkingSpeed)(i, j, k, grid, bgc, fields, auxiliary_fields)
    depth = -znode(i, j, k, grid, Center(), Center(), Face())
    top = max(euphotic_depth(i, j, w.euphotic_depth), mixed_layer_depth(i, j, w.mixed_layer))

    return w.speed + max(0, w.maximum_speed - w.speed) * max(0, depth - top) / w.length_scale
end

function pisces_detritus_model(grid, case, column; terms, environment, auxiliary_fields = NamedTuple())
    parameter(name) = pisces_namelist_parameter(case, name)

    large_particle_sinking_speed = pisces_large_particle_sinking_speed(case, environment)

    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                    dissolved_remineralisation_rate = 0,
                                    particulate_remineralisation_rate = (0, 0),
                                    dissolved_fraction_of_remineralisation = (1, 1),
                                    sinking_speeds = (parameter("wsbio") / day, large_particle_sinking_speed),
                                    class_transfers = isempty(terms) ? nothing : ClassTransfers(terms...; shear = environment.mixed_layer))

    biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(),
                                                      nutrients = Nutrients(nothing, nothing, nothing, nothing),
                                                      detritus,
                                                      light_attenuation = pisces_light(grid, case, column))

    model = NonhydrostaticModel(grid; biogeochemistry, auxiliary_fields, buoyancy = nothing, advection = nothing, closure = nothing)

    set_from_pisces!(model.tracers, case, column, pisces_detritus_tracers)
    update_state!(model)

    return model
end

# the remineralisation, and the transfer from `source` to `destination`, of `tracer` at the rates of the class `class`
# (or `source`)
@inline remineralisation(i, j, k, grid, bgc, fields, class, tracer) =
    class_remineralisation_rate(i, j, k, grid, bgc.detritus, class, bgc, fields, fields) * @inbounds(fields[tracer][i, j, k])

@inline transfer(i, j, k, grid, bgc, fields, source, destination, tracer) =
    class_transfer_rate(i, j, k, grid, bgc.detritus, source, destination, bgc, fields, fields) * @inbounds(fields[tracer][i, j, k])

# NEMO's aggregation iron flux `zagg * SFe / (POC + rtrn)` (p4zagg.F90:89) from that of `tracer`
@inline regularised_transfer(i, j, k, grid, bgc, fields, source, destination, tracer, rtrn) =
    transfer(i, j, k, grid, bgc, fields, source, destination, tracer) *
    @inbounds(fields.POC[i, j, k] / (fields.POC[i, j, k] + rtrn))

"""
    particle_transfers_regression(arch, case; tolerance = 1e-12)

Compare a `DissolvedParticulate` with `DOC`, `POC` and `GOC`, the class transfers of PISCES's aggregation
(`p4zagg.F90`, coefficients converted to mmol C/m³) and shrinking of `GOC` into `POC` (`p4zpoc.F90`), with NEMO's
shear, mixed layer and euphotic depth of [`pisces_environment`](@ref) and the remineralisation rates of a [`pisces_reactivity_continuum`](@ref), against NEMO's
process terms in every column of `case`: each statement of `p4z_agg` and the remineralisation and
shrinking of `p4z_poc` for the three classes, the detritus's tendency of each class against the sum of those terms,
the particulate iron moved at the detritus's rates (`class_transfer_rate`, `class_remineralisation_rate`) against
NEMO's iron terms of the two routines, and the sinking speeds against `wsbio3` and `wsbio4`. NEMO's aggregation iron
flux divides by `POC + rtrn`, which the comparison applies. The relative difference is only measured where NEMO's
value exceeds 1e-9 of its largest magnitude in the column, and elsewhere the absolute difference is held to that.
Returns one row per quantity with the largest absolute and relative differences.
"""
function particle_transfers_regression(arch, case; tolerance = 1e-12)
    mbkt = pisces_variable(case, "mbkt")
    rtrn = 1e6 * NCDataset(dataset -> dataset.attrib["rtrn"], pisces_file(case)) # mmol/m³

    aggregation_quantities = [(statement, class) for statement in keys(pisces_aggregation_statements)
                                                 for class in pisces_aggregation_classes[statement]]

    # (quantity, function of (i, j, k, grid, bgc, fields), NEMO tracer, NEMO term)
    rate_terms = (("T_poc_zorem__POC",  (args...) -> -remineralisation(args..., Val(:POC), :POC), "POC", "T_poc_zorem"),
                      ("T_poc_zorem__DOC",  (args...) ->  remineralisation(args..., Val(:POC), :POC), "DOC", "T_poc_zorem"),
                      ("T_poc_zorem2__GOC", (args...) -> -remineralisation(args..., Val(:GOC), :GOC), "GOC", "T_poc_zorem2"),
                      ("T_poc_zorem2__DOC", (args...) ->  remineralisation(args..., Val(:GOC), :GOC), "DOC", "T_poc_zorem2"),
                      ("T_poc_orem3__POC",  (args...) ->  transfer(args..., Val(:GOC), Val(:POC), :GOC), "POC", "T_poc_orem3"),
                      ("T_poc_orem3__GOC",  (args...) -> -transfer(args..., Val(:GOC), Val(:POC), :GOC), "GOC", "T_poc_orem3"),
                      ("T_agg_zaggfe__SFe", (args...) -> -regularised_transfer(args..., Val(:POC), Val(:GOC), :SFe, rtrn), "SFe", "T_agg_zaggfe"),
                      ("T_agg_zaggfe__BFe", (args...) ->  regularised_transfer(args..., Val(:POC), Val(:GOC), :SFe, rtrn), "BFe", "T_agg_zaggfe"),
                      ("T_poc_zofer__SFe",  (args...) -> -remineralisation(args..., Val(:POC), :SFe), "SFe", "T_poc_zofer"),
                      ("T_poc_zofer__Fer",  (args...) ->  remineralisation(args..., Val(:POC), :SFe), "Fer", "T_poc_zofer"),
                      ("T_poc_zofer2__Fer", (args...) ->  remineralisation(args..., Val(:GOC), :BFe), "Fer", "T_poc_zofer2"),
                      ("T_poc_zofer2__SFe", (args...) ->  transfer(args..., Val(:GOC), Val(:POC), :BFe), "SFe", "T_poc_zofer2"),
                      ("T_poc_zofer2__BFe", (args...) -> -remineralisation(args..., Val(:GOC), :BFe) - transfer(args..., Val(:GOC), Val(:POC), :BFe),
                       "BFe", "T_poc_zofer2"))

    quantities = ([string("T_agg_", statement, "__", class) for (statement, class) in aggregation_quantities]...,
                  first.(rate_terms)...,
                  ["T_agg+T_poc__$class" for class in keys(pisces_detritus_tracers)]...,
                  "wsbio3", "wsbio4")

    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)
    record!(quantity, field, values, column) =
        differences[quantity] = max.(differences[quantity],
                                     reference_difference(field, values, column; threshold = 1e-9 * maximum(abs, values[:, column])))

    for column in eachindex(mbkt)
        grid = pisces_column_grid(arch, case, column)

        centre(values) = (field = CenterField(grid); set_from_reference!(field, values, column); field)
        surface(values) = (field = Field{Center, Center, Nothing}(grid); set!(field, values[column]); field)

        environment = pisces_environment(grid, case, column)

        auxiliary_fields = (SFe = centre(pisces_tracer(case, "SFe")),
                            BFe = centre(pisces_tracer(case, "BFe")))

        for statement in keys(pisces_aggregation_statements)
            terms = map(term -> pisces_aggregation_term(term...), pisces_aggregation_statements[statement])
            model = pisces_detritus_model(grid, case, column; terms, environment, auxiliary_fields)

            for class in pisces_aggregation_classes[statement]
                nemo_term = string("T_agg_", statement)
                record!(string(nemo_term, "__", class), model.timestepper.Gⁿ[class],
                        pisces_tendency(case, pisces_detritus_tracers[class]; term = nemo_term), column)
            end
        end

        terms = (map(term -> pisces_aggregation_term(term...), pisces_aggregation_terms)...,
                 Fragmentation(source = :GOC, destination = :POC, rate = PISCESShrinkingRate(solgoc)))

        class_transfers = ClassTransfers(terms...; shear = environment.mixed_layer)
        model = pisces_lability_model(grid, case, column; class_transfers, environment, auxiliary_fields)

        for (class, nemo_name) in pairs(pisces_detritus_tracers)
            expected = pisces_tendency(case, nemo_name; term = "T_agg") .+ pisces_tendency(case, nemo_name; term = "T_poc")
            record!("T_agg+T_poc__$class", model.timestepper.Gⁿ[class], expected, column)
        end

        fields = merge(model.tracers, model.auxiliary_fields)
        bgc = model.biogeochemistry.underlying_biogeochemistry

        for (quantity, f, nemo_name, term) in rate_terms
            computed = Field(KernelFunctionOperation{Center, Center, Center}(f, grid, bgc, fields))
            compute!(computed)
            record!(quantity, computed, pisces_tendency(case, nemo_name; term), column)
        end

        for (name, class) in (("wsbio3", :POC), ("wsbio4", :GOC))
            speed = CenterField(grid) # m/day, at the bottom face of each cell as NEMO's
            w = bgc.detritus.sinking.sinking_speeds[class].w
            set!(speed, reshape(-day .* on_architecture(CPU(), interior(w))[1, 1, 1:size(grid, 3)], 1, 1, :))
            record!(name, speed, pisces_variable(case, name), column)
        end
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2], tolerance) for quantity in quantities]
end
