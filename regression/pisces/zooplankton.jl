using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: feeding, biomass, quota
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: tracer_name

# a quantity of the feeding of the zooplankton `z`, `q(f, i, j, k, bgc, fields)` of its feeding `f`
@inline zooplankton_quantity(i, j, k, grid, z, q, bgc, fields) = q(feeding(i, j, k, grid, z, bgc, fields, fields), i, j, k, bgc, fields)

# the ratio of the element `element` to the carbon of the phytoplankton `key`
@inline member_quota(bgc, key, element, i, j, k, fields) =
    quota(biomass(i, j, k, getproperty(bgc.plankton.phytoplankton, key), fields), Val(element), bgc.plankton.concentration_regularisation)

const rN, rP, o2ut = 16 / 117, 1 / 117, 138 / 117

# NEMO's process term of a zooplankton routine and what it is of the zooplankton's feeding `f` (p4zmicro.F90, p4zmeso.F90)
function zooplankton_terms(routine)
    terms = Pair{String, Any}[
        "zepsherv__$(routine == "micro" ? "ZOO" : "ZOO2")" => (f, i, j, k, bgc, fields) -> f.assimilated,
        "zmortz__$(routine == "micro" ? "ZOO" : "ZOO2")"   => (f, i, j, k, bgc, fields) -> -f.mortality,
        "zgraznc__PHY"   => (f, i, j, k, bgc, fields) -> -f.grazed.nano,
        "zgrazdc__PHY2"  => (f, i, j, k, bgc, fields) -> -f.grazed.diat,
        "zgraznc__NCHL"  => (f, i, j, k, bgc, fields) -> -f.grazed.nano * member_quota(bgc, :nano, :Chl, i, j, k, fields),
        "zgrazdc__DCHL"  => (f, i, j, k, bgc, fields) -> -f.grazed.diat * member_quota(bgc, :diat, :Chl, i, j, k, fields),
        "zgrazdc__DSi"   => (f, i, j, k, bgc, fields) -> -f.grazed.diat * member_quota(bgc, :diat, :Si, i, j, k, fields),
        "zgraznf__NFe"   => (f, i, j, k, bgc, fields) -> -f.grazed_iron.nano,
        "zgrazdf__DFe"   => (f, i, j, k, bgc, fields) -> -f.grazed_iron.diat,
        "zgrazpoc__POC"  => (f, i, j, k, bgc, fields) -> -f.grazed.POC,
        "zgrazpof__SFe"  => (f, i, j, k, bgc, fields) -> -f.grazed_iron.POC,
        "zprcaca__CaCO3" => (f, i, j, k, bgc, fields) -> f.calcite,
        "zprcaca__DIC"   => (f, i, j, k, bgc, fields) -> -f.calcite]

    if routine == "micro"
        append!(terms, [
            "zgrazdc__GSi"      => (f, i, j, k, bgc, fields) -> f.grazed.diat * member_quota(bgc, :diat, :Si, i, j, k, fields),
            "zmortz__POC"       => (f, i, j, k, bgc, fields) -> f.dead,
            "zgrapoc__POC"      => (f, i, j, k, bgc, fields) -> f.egested,
            "zgraztotf__SFe"    => (f, i, j, k, bgc, fields) -> f.egested_iron,
            "feratz__SFe"       => (f, i, j, k, bgc, fields) -> f.dead_iron,
            "zgrarsig__PO4"     => (f, i, j, k, bgc, fields) -> rP * f.inorganic,
            "zgrarsig__NH4"     => (f, i, j, k, bgc, fields) -> rN * f.inorganic,
            "zgrarsig__DIC"     => (f, i, j, k, bgc, fields) -> f.inorganic,
            "zgrarsig__Alkalini" => (f, i, j, k, bgc, fields) -> rN * f.inorganic,
            "zgrarsig__O2"      => (f, i, j, k, bgc, fields) -> -o2ut * f.inorganic,
            "zgrarsig__DOC"     => (f, i, j, k, bgc, fields) -> -f.inorganic,
            "zgrarem__DOC"      => (f, i, j, k, bgc, fields) -> f.respired,
            "zgrafer__Fer"      => (f, i, j, k, bgc, fields) -> f.dissolved_iron,
            "zprcaca__Alkalini" => (f, i, j, k, bgc, fields) -> -2 * f.calcite])
    else
        append!(terms, [
            "zgrazz__ZOO"       => (f, i, j, k, bgc, fields) -> -f.grazed.microzoo,
            "zgrazffep__POC"    => (f, i, j, k, bgc, fields) -> -f.ff.small,
            "zfrac__POC"        => (f, i, j, k, bgc, fields) -> f.ff.fragmentation,
            "zgrazffeg__GOC"    => (f, i, j, k, bgc, fields) -> -f.ff.large,
            "zfrac__GOC"        => (f, i, j, k, bgc, fields) -> -f.ff.fragmentation,
            "zgrazfffp__SFe"    => (f, i, j, k, bgc, fields) -> -f.ff.small_iron,
            "zfracfe__SFe"      => (f, i, j, k, bgc, fields) -> f.ff.fragmentation_iron,
            "zgrazfffg__BFe"    => (f, i, j, k, bgc, fields) -> -f.ff.large_iron,
            "zfracfe__BFe"      => (f, i, j, k, bgc, fields) -> -f.ff.fragmentation_iron,
            "zgrazcal__CaCO3"   => (f, i, j, k, bgc, fields) -> -f.ff.dissolved_calcite,
            "zgrazcal__DIC"     => (f, i, j, k, bgc, fields) -> f.ff.dissolved_calcite,
            "zgrazcal__Alkalini" => (f, i, j, k, bgc, fields) -> 2 * (f.ff.dissolved_calcite - f.calcite),
            "zgrarem__PO4"      => (f, i, j, k, bgc, fields) -> rP * f.inorganic,
            "zgrarem__NH4"      => (f, i, j, k, bgc, fields) -> rN * f.inorganic,
            "zgrarem__DIC"      => (f, i, j, k, bgc, fields) -> f.inorganic,
            "zgrarem__Alkalini" => (f, i, j, k, bgc, fields) -> rN * f.inorganic,
            "zgrarem__O2"       => (f, i, j, k, bgc, fields) -> -o2ut * f.inorganic,
            "zgrarem__DOC"      => (f, i, j, k, bgc, fields) -> f.dissolved,
            "zgraref__Fer"      => (f, i, j, k, bgc, fields) -> f.dissolved_iron,
            "zgrapoc__GOC"      => (f, i, j, k, bgc, fields) -> f.particles,
            "zgrapof__BFe"      => (f, i, j, k, bgc, fields) -> f.particle_iron,
            "zgrabsi__GSi"      => (f, i, j, k, bgc, fields) -> f.silica])
    end

    return terms
end

# the terms proportional to the zooplankton's carbon above the mortality threshold, `max(Z - threshold, 0)`
const thresholded_terms = ("zmortz__ZOO", "zmortz__ZOO2", "zmortz__POC", "feratz__SFe")

"""
    conditioned_difference(field, values, column, conditioning; threshold = 0)

As `reference_difference`, with the relative difference in each cell divided by the `conditioning` there (counted up
from the bottom): the factor by which the subtraction in a term amplifies the rounding of its operands.
"""
function conditioned_difference(field, values, column, conditioning; threshold = 0)
    computed = on_architecture(CPU(), interior(field))[1, 1, :]
    expected = bottom_up(values, column, size(field, 3))
    difference = abs.(computed .- expected)

    relative = @. ifelse(abs(expected) > threshold, difference / abs(expected) / conditioning, ifelse(difference > threshold, Inf, 0.0))

    return maximum(difference), maximum(relative)
end

# the tracer of NEMO behind the name of a process term, e.g. `PHY2` for `zgrazdc__PHY2`
term_tracer(term) = last(split(term, "__"))

"""
    zooplankton_regression(arch, case; tolerance = 1e-11, total_tolerance = 1e-9)

Compare the microzooplankton `microzoo` and mesozooplankton `mesozoo` of a `PISCESPlankton` with NEMO's, built and given
NEMO's state as for `phytoplankton_growth_regression` (with NEMO's oxygen and the sinking speeds of its particles),
with every process term of NEMO's `p4zmicro.F90` and `p4zmeso.F90` in every column of `case`, at `tolerance`, and
the tendency of each plankton tracer with NEMO's `Jbio_` at `total_tolerance`, as the other checks hold their total
tendencies, since growth, mortality and grazing nearly balance in places. NEMO's alkalinity term of the mesozooplankton's
calcium carbonate is the difference of the alkalinity of the calcium carbonate it dissolves and of that it forms; each
part is compared at `tolerance`, with the parts of NEMO's dissolved inorganic carbon terms, and the difference at
`total_tolerance`. NEMO's mortality is proportional to `max(Z - 1e-9 mol C/L, 0)`, in which, where the zooplankton
carbon `Z` is barely above the threshold (to 1e-19 mol C/L in the low oxygen water of `HOT_O2…`), the rounding of
`Z`'s conversion to mmol C/m³ is amplified by `Z / (Z - 1e-9)`, so the relative differences of the mortality terms are
divided by that before comparison. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in
the column, and elsewhere the absolute difference is held to that. Returns one row per quantity with the largest
absolute and relative differences.
"""
function zooplankton_regression(arch, case; tolerance = 1e-11, total_tolerance = 1e-9)
    routines = (microzoo = "micro", mesozoo = "meso")
    terms = map(zooplankton_terms, routines)
    plankton_tracers = merge(pisces_phytoplankton_tracers, pisces_zooplankton_tracers)

    # the parts of the mesozooplankton's calcium carbonate alkalinity, against twice NEMO's dissolved inorganic carbon terms
    calcite_parts = ("T_meso_zgrazcal__Alkalini (dissolved)" => ((f, i, j, k, bgc, fields) -> 2 * f.ff.dissolved_calcite, "T_meso_zgrazcal__DIC", 2),
                     "T_meso_zgrazcal__Alkalini (formed)" => ((f, i, j, k, bgc, fields) -> -2 * f.calcite, "T_meso_zprcaca__DIC", 2))

    totals = ("T_meso_zgrazcal__Alkalini", map(nemo_name -> "Jbio_$nemo_name", values(plankton_tracers))...)

    quantities = (["T_$(routine)_$(first(term))" for (routine, routine_terms) in zip(routines, terms) for term in routine_terms]...,
                  first.(calcite_parts)...,
                  map(nemo_name -> "Jbio_$nemo_name", values(plankton_tracers))...)
    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)
    record!(quantity, field, values, column) =
        differences[quantity] = max.(differences[quantity],
                                     reference_difference(field, values, column; threshold = 1e-9 * maximum(abs, values[:, column])))

    for column in eachindex(pisces_variable(case, "gphit"))
        model = pisces_phytoplankton_model(arch, case, column)
        grid = model.grid
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = merge(model.tracers, model.auxiliary_fields)

        for (key, routine) in pairs(routines)
            z = getproperty(bgc.plankton.zooplankton, key)
            Z = on_architecture(CPU(), interior(model.tracers[tracer_name(z.tracers.C)]))[1, 1, :]
            threshold = bgc.plankton.mortality_threshold
            conditioning = @. ifelse(Z > threshold, Z / (Z - threshold), 1.0)

            for (term, q) in terms[key]
                computed = Field(KernelFunctionOperation{Center, Center, Center}(zooplankton_quantity, grid, z, q, bgc, fields))
                compute!(computed)
                nemo_name = "T_$(routine)_$term"
                values = nemo_unit_factor(term_tracer(term)) .* pisces_variable(case, nemo_name)

                if term in thresholded_terms
                    differences[nemo_name] = max.(differences[nemo_name],
                                                  conditioned_difference(computed, values, column, conditioning; threshold = 1e-9 * maximum(abs, values[:, column])))
                else
                    record!(nemo_name, computed, values, column)
                end
            end
        end

        for (quantity, (q, nemo_name, factor)) in calcite_parts
            computed = Field(KernelFunctionOperation{Center, Center, Center}(zooplankton_quantity, grid, bgc.plankton.zooplankton.mesozoo, q, bgc, fields))
            compute!(computed)
            record!(quantity, computed, factor * nemo_unit_factor("DIC") .* pisces_variable(case, nemo_name), column)
        end

        for (name, nemo_name) in pairs(plankton_tracers)
            record!("Jbio_$nemo_name", model.timestepper.Gⁿ[name], pisces_tendency(case, nemo_name; term = "Jbio_"), column)
        end
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2],
               tolerance = quantity in totals ? total_tolerance : tolerance) for quantity in quantities]
end
