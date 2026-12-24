import OceanBioME
using OceanBioME: NutrientsPlanktonDetritus, Nutrients, NitrateAmmonia, DissolvedParticulate, PISCESPlankton, ExplicitCalciumCarbonate
using OceanBioME.Models.NutrientsPlanktonDetritusModels: nutrient_uptake, dissolved_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: primary_production
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: pisces_nanophytoplankton, pisces_diatoms, Silicification,
                                                                       CalcifyingFraction, growth, total_growth
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Units: day
using NCDatasets: NCDataset

# the iron of the small and large particles and the biogenic silica of the large particles which PISCES's detritus carries
const pisces_particle_contents = (particulate_iron = (POC = :sPFe, GOC = :bPFe), biogenic_silica = (GOC = :PSi,))

const pisces_phytoplankton_tracers = (nanoC = "PHY", nanoChl = "NCHL", nanoFe = "NFe", diatC = "PHY2", diatChl = "DCHL", diatFe = "DFe", diatSi = "DSi")
const pisces_zooplankton_tracers = (microzooC = "ZOO", mesozooC = "ZOO2")

# the process term of NEMO's p4zprod.F90 which is the production of each phytoplankton tracer
const pisces_production_terms = (nanoC = "T_prod_zprorcan", nanoChl = "T_prod_zprochln", nanoFe = "T_prod_zprofen",
                                 diatC = "T_prod_zprorcad", diatChl = "T_prod_zprochld", diatFe = "T_prod_zprofed", diatSi = "T_prod_zprodsil")

"""
    pisces_plankton(grid, case, column)

NEMO's nanophytoplankton `nano` and diatoms `diat` with the parameters NEMO ran `case` with, in a `PISCESPlankton` at
the latitude of `column`, holding the mixed layer, euphotic depth and day length of [`pisces_environment`](@ref) there,
and with the shear of that mixed layer.
"""
function pisces_plankton(grid, case, column)
    parameter(name) = pisces_namelist_parameter(case, name)
    concentration(name) = 1e6 * parameter(name) # mmol/m³ per mol/L

    shared = (reference_photosynthesis_rate = (1 + parameter("bresp")) / day, minimum_chlorophyll_ratio = parameter("chlcmin"))

    # NEMO's aggregation rates are per µmol C/L, that is per mmol C/m³, per day (p4zmort.F90:85,165)
    calcification = CalcifyingFraction(; mean_ratio = parameter("caco3r"), phosphate_half_saturation = concentration("concnnh4") / 117)

    nano = pisces_nanophytoplankton(; shared...,
                                      initial_light_slope = parameter("pislopen") / day,
                                      nitrogen_half_saturation = concentration("concnno3") * 16 / 117,
                                      phosphate_half_saturation = concentration("concnnh4") / 117,
                                      iron_half_saturation = concentration("concnfer"),
                                      size_threshold = concentration("xsizephy"),
                                      maximum_size = parameter("xsizern"),
                                      optimal_iron_quota = parameter("qnfelim"),
                                      maximum_iron_quota = parameter("fecnm"),
                                      maximum_chlorophyll_ratio = parameter("chlcnm"),
                                      excreted_fraction = parameter("excretn"),
                                      linear_mortality_rate = parameter("mpratn") / day,
                                      aggregation_rate = parameter("wchln") / day,
                                      calcification)

    silicification = Silicification(; uptake_half_saturation = concentration("xksi1"),
                                      ratio_half_saturation = concentration("xksi2"),
                                      mean_ratio = parameter("grosip"))

    diat = pisces_diatoms(; shared..., silicification,
                            initial_light_slope = parameter("pisloped") / day,
                            nitrogen_half_saturation = concentration("concdno3") * 16 / 117,
                            phosphate_half_saturation = concentration("concdnh4") / 117,
                            iron_half_saturation = concentration("concdfer"),
                            size_threshold = concentration("xsizedia"),
                            maximum_size = parameter("xsizerd"),
                            optimal_iron_quota = parameter("qdfelim"),
                            maximum_iron_quota = parameter("fecdm"),
                            maximum_chlorophyll_ratio = parameter("chlcdm"),
                            excreted_fraction = parameter("excretd"),
                            linear_mortality_rate = parameter("mpratd") / day,
                            aggregation_rate = parameter("wchld") / day)

    environment = pisces_environment(grid, case, column)

    return PISCESPlankton(grid; phytoplankton = (; nano, diat), latitude = pisces_variable(case, "gphit")[column],
                                environment.mixed_layer, environment.euphotic_depth, environment.day_length,
                                mortality_half_saturation = concentration("xkmort"))
end

# the member and element of a phytoplankton tracer, e.g. `diat` and `:Si` for `diatSi`
pisces_member_element(plankton, name) =
    only((member, Val(element)) for member in values(plankton.phytoplankton) for (element, tracer) in pairs(member.tracers) if tracer == Val(name))

@inline member_growth(i, j, k, grid, member, ::Val{element}, bgc, fields) where element =
    getproperty(growth(i, j, k, grid, member, bgc, fields, fields), element)

@inline uptake(i, j, k, grid, name, bgc, fields) = nutrient_uptake(i, j, k, grid, name, bgc.plankton, bgc, fields, fields)
@inline gross_production(i, j, k, grid, bgc, fields) = primary_production(i, j, k, grid, bgc.plankton, bgc, fields, fields)
@inline excretion(i, j, k, grid, bgc, fields) = total_growth(i, j, k, grid, bgc.plankton, bgc, fields, fields).excreted

# NEMO's oxygen production by photosynthesis (o2ut = 138/117 per carbon, and o2nit = 32/117 per carbon, 2 per
# nitrogen, of new production, p4zprod.F90:344) and alkalinity change (rno3 per carbon of new less regenerated
# production, p4zprod.F90:351), from the gross production and the nitrate and ammonium uptake
@inline oxygen_production(i, j, k, grid, bgc, fields) =
    138 / 117 * gross_production(i, j, k, grid, bgc, fields) + 2 * uptake(i, j, k, grid, Val(:NO₃), bgc, fields)

@inline alkalinity_change(i, j, k, grid, bgc, fields) =
    uptake(i, j, k, grid, Val(:NO₃), bgc, fields) - uptake(i, j, k, grid, Val(:NH₄), bgc, fields)

# NEMO's sinking speeds of the small and large particles (m/s; p4zsink.F90:85-97), the large particles' with the mixed
# layer and euphotic depth of `pisces_environment`, which the detritus holds and updates
pisces_sinking_speeds(grid, case, column) =
    (pisces_namelist_parameter(case, "wsbio") / day, pisces_large_particle_sinking_speed(case, pisces_environment(grid, case, column)))

"""
    pisces_phytoplankton_model(arch, case, column; nitrogen, detritus, light_attenuation, inorganic_carbon, sediment, advection)

A model of `column` of `case` with a `PISCESPlankton` with NEMO's nanophytoplankton and diatoms, the detritus classes
`DOC`, `POC` and `GOC` and an `ExplicitCalciumCarbonate` given NEMO's calcite saturation, NEMO's state and light
([`pisces_light`](@ref)) at the time of its step, and prescribed from the dump the complexed iron fraction and the sizes
and silicate half saturation NEMO carried into the step. Its detritus carries NEMO's particulate iron and biogenic
silica, which dissolves by a [`pisces_silica_dissolution`](@ref) with the plankton's mixed layer and euphotic depth. The
`nitrogen` nutrient, the `detritus` as a function of the grid and the plankton, and the `light_attenuation` as a
function of the grid, the `inorganic_carbon` as a function of the grid and NEMO's calcite saturation, the `sediment` as
a function of the grid, and the `advection`, may be given.
"""
function pisces_phytoplankton_model(arch, case, column; nitrogen = NitrateAmmonia(),
                                    detritus = (grid, plankton) -> DissolvedParticulate(grid, :DOC, (:POC, :GOC); sinking_speeds = pisces_sinking_speeds(grid, case, column),
                                                                                        pisces_particle_contents...,
                                                                                        silica_dissolution = pisces_silica_dissolution(grid, case, column; plankton.mixed_layer,
                                                                                                                                                         plankton.euphotic_depth)),
                                    light_attenuation = grid -> pisces_light(grid, case, column),
                                    inorganic_carbon = (grid, saturation) -> ExplicitCalciumCarbonate(grid; prescribed_saturation = saturation),
                                    sediment = grid -> nothing,
                                    advection = nothing)
    grid = pisces_column_grid(arch, case, column)

    centre(values) = (field = CenterField(grid); set_from_reference!(field, values, column); field)

    auxiliary_fields = (; complexed_iron_fraction = centre(pisces_variable(case, "M_plig")))


    plankton = pisces_plankton(grid, case, column)

    biogeochemistry = NutrientsPlanktonDetritus(grid; plankton,
                                                      nutrients = Nutrients(nitrogen, OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                      detritus = detritus(grid, plankton),
                                                      light_attenuation = light_attenuation(grid),
                                                      inorganic_carbon = inorganic_carbon(grid, centre(pisces_variable(case, "F_lys_zomegaca"))),
                                                      sediment = sediment(grid),
                                                      oxygen = pisces_oxygen(case))

    model = NonhydrostaticModel(grid; biogeochemistry, auxiliary_fields, tracers = :T,
                                      buoyancy = nothing, advection, closure = nothing)

    nemo_names = merge((NO₃ = "NO3", NH₄ = "NH4", PO₄ = "PO4", Fe = "Fer", Si = "Si", DOC = "DOC", POC = "POC", GOC = "GOC",
                        DIC = "DIC", Alk = "Alkalini", CaCO₃ = "CaCO3", O₂ = "O2", sPFe = "SFe", bPFe = "BFe", PSi = "GSi"),
                       pisces_phytoplankton_tracers, pisces_zooplankton_tracers)

    set_pisces_time!(model, case)
    set_from_pisces!(model.tracers, case, column, nemo_names)
    set_from_reference!(model.tracers.T, pisces_variable(case, "T"), column)

    plankton = model.biogeochemistry.underlying_biogeochemistry.plankton

    for (member, size) in ((plankton.phytoplankton.nano, "sizen_in"), (plankton.phytoplankton.diat, "sized_in"))
        set_from_reference!(member.size.current, pisces_variable(case, size), column)
        set_from_reference!(member.size.next, pisces_variable(case, size), column)
    end

    set!(plankton.phytoplankton.diat.silicification.half_saturation, 1e6 * pisces_variable(case, "xksi_in")[column])

    update_state!(model)

    return model
end

"""
    phytoplankton_growth_regression(arch, case; tolerance = 1e-11)

Compare the production of each tracer of a `PISCESPlankton` with NEMO's nanophytoplankton and diatoms, and what it
takes up and releases, with NEMO's process terms of `p4zprod.F90` in every column of `case`, and the cell sizes it
computes for the next update with NEMO's `sizen_out` and `sized_out`. NEMO's light bands, mixed layer and euphotic
depths, day length, complexed iron fraction, and the sizes and silicate half saturation it carried into the step are
prescribed. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the
column, and elsewhere the absolute difference is held to that. Returns one row per quantity with the largest absolute
and relative differences.
"""
function phytoplankton_growth_regression(arch, case; tolerance = 1e-11)
    gphit = pisces_variable(case, "gphit")
    interface = (NO₃ = ((i, j, k, grid, bgc, fields) -> -uptake(i, j, k, grid, Val(:NO₃), bgc, fields), "NO3", "T_prod"),
                 NH₄ = ((i, j, k, grid, bgc, fields) -> -uptake(i, j, k, grid, Val(:NH₄), bgc, fields), "NH4", "T_prod"),
                 PO₄ = ((i, j, k, grid, bgc, fields) -> -uptake(i, j, k, grid, Val(:PO₄), bgc, fields), "PO4", "T_prod"),
                 Fe  = ((i, j, k, grid, bgc, fields) -> -uptake(i, j, k, grid, Val(:Fe), bgc, fields), "Fer", "T_prod"),
                 Si  = ((i, j, k, grid, bgc, fields) -> -uptake(i, j, k, grid, Val(:Si), bgc, fields), "Si", "T_prod"),
                 DIC = ((i, j, k, grid, bgc, fields) -> -gross_production(i, j, k, grid, bgc, fields), "DIC", "T_prod"),
                 DOC = (excretion, "DOC", "T_prod"),
                 O₂  = (oxygen_production, "O2", "T_prod"),
                 Alk = (alkalinity_change, "Alkalini", "T_prod"))

    quantities = (map(name -> "$(pisces_production_terms[name])__$(pisces_phytoplankton_tracers[name])", keys(pisces_production_terms))...,
                  map(((f, nemo_name, term),) -> "$(term)__$(nemo_name)", values(interface))...,
                  "sizen_out", "sized_out")

    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)
    record!(quantity, field, values, column) =
        differences[quantity] = max.(differences[quantity],
                                     reference_difference(field, values, column; threshold = 1e-9 * maximum(abs, values[:, column])))

    for column in eachindex(gphit)
        model = pisces_phytoplankton_model(arch, case, column)
        grid = model.grid
        plankton = model.biogeochemistry.underlying_biogeochemistry.plankton

        fields = merge(model.tracers, model.auxiliary_fields)
        bgc = model.biogeochemistry.underlying_biogeochemistry

        for (name, term) in pairs(pisces_production_terms)
            nemo_name = pisces_phytoplankton_tracers[name]
            member, element = pisces_member_element(plankton, name)
            computed = Field(KernelFunctionOperation{Center, Center, Center}(member_growth, grid, member, element, bgc, fields))
            compute!(computed)
            record!("$(term)__$(nemo_name)", computed, pisces_tendency(case, nemo_name; term), column)
        end

        for (f, nemo_name, term) in values(interface)
            computed = Field(KernelFunctionOperation{Center, Center, Center}(f, grid, bgc, fields))
            compute!(computed)
            record!("$(term)__$(nemo_name)", computed, pisces_tendency(case, nemo_name; term), column)
        end

        record!("sizen_out", plankton.phytoplankton.nano.size.next, pisces_variable(case, "sizen_out"), column)
        record!("sized_out", plankton.phytoplankton.diat.size.next, pisces_variable(case, "sized_out"), column)
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2], tolerance) for quantity in quantities]
end
