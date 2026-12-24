using OceanBioME: ReactivityContinuum
using NCDatasets: NCDataset

# NEMO's shrinking of the large particles into small ones, `solgoc` times their remineralisation (p4zpoc.F90:128)
struct PISCESShrinkingRate{FT}
    fraction :: FT
end

@inline (s::PISCESShrinkingRate)(i, j, k, grid, bgc, fields, auxiliary_fields) =
    s.fraction * class_remineralisation_rate(i, j, k, grid, bgc.detritus, Val(:GOC), bgc, fields, auxiliary_fields)

"""
    pisces_reactivity_continuum(grid, case, column)

A `ReactivityContinuum` for `POC` and `GOC` as NEMO's `p4z_poc_lab` and `p4z_goc_lab` (p4zpoc.F90:247-442) with the
parameters NEMO ran `case` with and its lability classes (the dump's `alphan` and `reminp`), the mixed layer `hmld` of
`column`, and NEMO's production and consumption of the two classes by the other processes, `M_prodpoc`, `M_conspoc`,
`M_prodgoc` and `M_consgoc`, prescribed.
"""
function pisces_reactivity_continuum(grid, case, column)
    rfact2 = pisces_attribute(case, "rfact2")
    mean_rate = pisces_namelist_parameter(case, "xremip") # 1/day

    rate(name, sign = 1) = (field = CenterField(grid); set_from_reference!(field, sign * 1e6 / rfact2 .* pisces_variable(case, name), column); field)

    mixed_layer_depth = Field{Center, Center, Nothing}(grid)
    set!(mixed_layer_depth, pisces_variable(case, "hmld")[column])

    lability_classes = (Tuple(pisces_attribute(case, "alphan")), Tuple(pisces_attribute(case, "reminp") ./ mean_rate))

    return ReactivityContinuum(grid, (:POC, :GOC); mean_rate = mean_rate / day, lability_classes, mixed_layer_depth,
                                                   temperature_sensitivity = 0.0631, # p4zint.F90:48
                                                   steady_mixed_layer = (:POC,),
                                                   inflows = (; POC = :GOC),
                                                   production = (POC = rate("M_prodpoc"), GOC = rate("M_prodgoc")),
                                                   consumption = (POC = rate("M_conspoc", -1), GOC = rate("M_consgoc", -1)))
end

"""
    particle_lability_regression(arch, case; tolerance = 1e-12)

Compare the remineralisation rates of a `DissolvedParticulate`'s `POC` and `GOC` from a
[`pisces_reactivity_continuum`](@ref), with NEMO's shrinking of `GOC` into `POC` as a `Fragmentation`, NEMO's sinking
speeds and its temperature, with NEMO's `remintpoc_used` and `remintgoc_used` in every column of `case`, which NEMO
recomputes at the dump step; and the lability classes of the gamma distribution with NEMO's `alphan` and `reminp`.
Returns one row per quantity with the largest absolute and relative differences.
"""
function particle_lability_regression(arch, case; tolerance = 1e-12)
    mbkt = pisces_variable(case, "mbkt")
    quantities = ("remintpoc_used", "remintgoc_used")
    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)

    for column in eachindex(mbkt)
        grid = pisces_column_grid(arch, case, column)
        model = pisces_lability_model(grid, case, column)
        rates = model.biogeochemistry.underlying_biogeochemistry.detritus.particulate_remineralisation_rate.rates

        for (quantity, rate) in zip(quantities, rates)
            per_day = CenterField(grid)
            set!(per_day, day * rate)
            differences[quantity] = max.(differences[quantity], reference_difference(per_day, pisces_variable(case, quantity), column))
        end
    end

    # the lability classes of the gamma distribution with NEMO's (p4zpoc.F90:495-522), with NEMO's `rshape` and `jcpoc`
    mean_rate = pisces_namelist_parameter(case, "xremip")
    jcpoc = Int(pisces_attribute(case, "jcpoc"))
    gamma_grid = pisces_column_grid(arch, case, 1)
    computed = ReactivityContinuum(gamma_grid; shape = pisces_namelist_parameter(case, "rshape"), number_of_lability_classes = jcpoc)

    table_difference(computed, expected) = (maximum(abs.(computed .- expected)), maximum(abs.(computed .- expected) ./ abs.(expected)))

    alphan = table_difference(collect(computed.fresh_fractions), pisces_attribute(case, "alphan"))
    reminp = table_difference(collect(computed.class_rates) .* day, pisces_attribute(case, "reminp"))

    return [[(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2], tolerance) for quantity in quantities];
            (; case, quantity = "alphan (gamma distribution)", absolute = alphan[1], relative = alphan[2], tolerance = 1e-9);
            (; case, quantity = "reminp (gamma distribution)", absolute = reminp[1], relative = reminp[2], tolerance = 1e-9)]
end

function pisces_lability_model(grid, case, column; class_transfers = ClassTransfers(Fragmentation(source = :GOC, destination = :POC, rate = PISCESShrinkingRate(solgoc))),
                               auxiliary_fields = NamedTuple())
    parameter(name) = pisces_namelist_parameter(case, name)

    hmld = Field{Center, Center, Nothing}(grid)
    heup = Field{Center, Center, Nothing}(grid)
    set!(hmld, pisces_variable(case, "hmld")[column])
    set!(heup, pisces_variable(case, "heup_01")[column])
    auxiliary_fields = merge((mixed_layer_depth = hmld, euphotic_depth = heup), auxiliary_fields)

    large_particle_sinking_speed = PISCESLargeParticleSinkingSpeed(parameter("wsbio2") / day, parameter("wsbio2max") / day, parameter("wsbio2scale"))

    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                    dissolved_remineralisation_rate = 0,
                                    particulate_remineralisation_rate = pisces_reactivity_continuum(grid, case, column),
                                    dissolved_fraction_of_remineralisation = (1, 1),
                                    sinking_speeds = (parameter("wsbio") / day, large_particle_sinking_speed),
                                    class_transfers)

    biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(),
                                                      nutrients = Nutrients(nothing, nothing, nothing, nothing),
                                                      detritus,
                                                      light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(0)))

    model = NonhydrostaticModel(grid; biogeochemistry, auxiliary_fields, tracers = :T, buoyancy = nothing, advection = nothing, closure = nothing)

    set_from_pisces!(model.tracers, case, column, pisces_detritus_tracers)
    set_from_reference!(model.tracers.T, pisces_variable(case, "T"), column)
    update_state!(model)

    return model
end
