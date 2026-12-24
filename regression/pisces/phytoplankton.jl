import OceanBioME
using OceanBioME: NutrientsPlanktonDetritus, Nutrients, NitrateAmmonia, DissolvedParticulate, PISCESPlankton, ExplicitCalciumCarbonate
using OceanBioME.Models.NutrientsPlanktonDetritusModels: nutrient_uptake, dissolved_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: primary_production
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: pisces_nanophytoplankton, pisces_diatoms, Silicification,
                                                                       CalcifyingFraction, growth
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Units: day
using NCDatasets: NCDataset

# the iron of the small and large particles and the biogenic silica of the large particles which PISCES's detritus carries
const pisces_particle_contents = (particulate_iron = (POC = :sPFe, GOC = :bPFe), biogenic_silica = (GOC = :PSi,))

const pisces_phytoplankton_tracers = (nanoC = "PHY", nanoChl = "NCHL", nanoFe = "NFe", diatC = "PHY2", diatChl = "DCHL", diatFe = "DFe", diatSi = "DSi")

# the process term of NEMO's p4zprod.F90 which is the production of each phytoplankton tracer
const pisces_production_terms = (nanoC = "T_prod_zprorcan", nanoChl = "T_prod_zprochln", nanoFe = "T_prod_zprofen",
                                 diatC = "T_prod_zprorcad", diatChl = "T_prod_zprochld", diatFe = "T_prod_zprofed", diatSi = "T_prod_zprodsil")

"""
    pisces_plankton(grid, case, column)

NEMO's nanophytoplankton `nano` and diatoms `diat` with the parameters NEMO ran `case` with, in a `PISCESPlankton` at
the latitude of `column` with NEMO's shear `xdiss` there.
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

    shear = CenterField(grid)
    set_from_reference!(shear, pisces_variable(case, "xdiss"), column)

    return PISCESPlankton(grid; phytoplankton = (; nano, diat), latitude = pisces_variable(case, "gphit")[column], shear,
                                mortality_half_saturation = concentration("xkmort"))
end

"""
    pisces_mixed_layer_light(case, column)

The mean of each of NEMO's three light bands `F_opt_ze1..3` over the levels of `column` whose bottom is in the mixed
layer `hmld` and above the deepest level the light reaches, where NEMO averages the light of each phytoplankton
(p4zopt.F90:260-293; traqsr.F90:401, trc_oce.F90:150,174-189), and the band itself elsewhere.
"""
function pisces_mixed_layer_light(case, column)
    level_tops = pisces_variable(case, "gdepw")[:, column] # m
    thicknesses = pisces_variable(case, "e3t")[:, column]   # m
    mixed_layer_depth = pisces_variable(case, "hmld")[column]

    light_depth = 1 / 0.01618 * (log(10) * 15 + log(33)) # m
    Nz = length(thicknesses)
    lit = something(findfirst(k -> level_tops[k + 1] >= light_depth, 1:Nz), Nz)

    averaged = [(level_tops[k + 1] <= mixed_layer_depth) & (k <= lit) for k in 1:Nz]
    depth = sum(thicknesses[averaged])
    rtrn = NCDataset(dataset -> dataset.attrib["rtrn"], pisces_file(case))

    return map(1:3) do band
        light = pisces_variable(case, "F_opt_ze$band")[:, column]
        mean = sum(light[averaged] .* thicknesses[averaged]) / (depth + rtrn)
        reshape(ifelse.(averaged, mean, light), :, 1)
    end
end

# the member and element of a phytoplankton tracer, e.g. `diat` and `:Si` for `diatSi`
pisces_member_element(plankton, name) =
    only((member, Val(element)) for member in values(plankton.phytoplankton) for (element, tracer) in pairs(member.tracers) if tracer == Val(name))

@inline member_growth(i, j, k, grid, member, ::Val{element}, bgc, fields) where element =
    getproperty(growth(i, j, k, grid, member, bgc, fields, fields), element)

@inline uptake(i, j, k, grid, name, bgc, fields) = nutrient_uptake(i, j, k, grid, name, bgc.plankton, bgc, fields, fields)
@inline gross_production(i, j, k, grid, bgc, fields) = primary_production(i, j, k, grid, bgc.plankton, bgc, fields, fields)
@inline excretion(i, j, k, grid, bgc, fields) = dissolved_waste(i, j, k, grid, bgc.plankton, bgc, fields, fields)

# NEMO's oxygen production by photosynthesis (o2ut = 138/117 per carbon, and o2nit = 32/117 per carbon, 2 per
# nitrogen, of new production, p4zprod.F90:344) and alkalinity change (rno3 per carbon of new less regenerated
# production, p4zprod.F90:351), from the gross production and the nitrate and ammonium uptake
@inline oxygen_production(i, j, k, grid, bgc, fields) =
    138 / 117 * gross_production(i, j, k, grid, bgc, fields) + 2 * uptake(i, j, k, grid, Val(:NO₃), bgc, fields)

@inline alkalinity_change(i, j, k, grid, bgc, fields) =
    uptake(i, j, k, grid, Val(:NO₃), bgc, fields) - uptake(i, j, k, grid, Val(:NH₄), bgc, fields)

"""
    pisces_phytoplankton_model(arch, case, column; nitrogen, detritus, light_attenuation)

A model of `column` of `case` with a `PISCESPlankton` with NEMO's nanophytoplankton and diatoms, the detritus classes
`DOC`, `POC` and `GOC` and an `ExplicitCalciumCarbonate` given NEMO's calcite saturation, NEMO's state, and what other
components will provide prescribed from the dump: the light bands and their means over the mixed layer, the mixed layer
and euphotic depths, the day length, the complexed iron fraction, the shear, and the sizes and silicate half
saturation NEMO carried into the step. The `nitrogen` nutrient, and the `detritus` and `light_attenuation` as
functions of the grid, may be given.
"""
function pisces_phytoplankton_model(arch, case, column; nitrogen = NitrateAmmonia(),
                                    detritus = grid -> DissolvedParticulate(grid, :DOC, (:POC, :GOC); pisces_particle_contents...),
                                    light_attenuation = grid -> nothing)
    grid = pisces_column_grid(arch, case, column)

    centre(values, column = column) = (field = CenterField(grid); set_from_reference!(field, values, column); field)
    surface(values) = (field = Field{Center, Center, Nothing}(grid); set!(field, values[column]); field)

    mixed_layer_light = pisces_mixed_layer_light(case, column)

    auxiliary_fields = (PAR₁ = centre(pisces_variable(case, "F_opt_ze1")),
                        PAR₂ = centre(pisces_variable(case, "F_opt_ze2")),
                        PAR₃ = centre(pisces_variable(case, "F_opt_ze3")),
                        mixed_layer_mean_PAR₁ = centre(mixed_layer_light[1], 1),
                        mixed_layer_mean_PAR₂ = centre(mixed_layer_light[2], 1),
                        mixed_layer_mean_PAR₃ = centre(mixed_layer_light[3], 1),
                        mixed_layer_depth = surface(pisces_variable(case, "hmld")),
                        euphotic_depth = surface(pisces_variable(case, "heup_01")),
                        day_length = surface(3600 .* pisces_variable(case, "M_strn")),
                        complexed_iron_fraction = centre(pisces_variable(case, "M_plig")))

    inorganic_carbon = ExplicitCalciumCarbonate(grid; prescribed_saturation = centre(pisces_variable(case, "F_lys_zomegaca")))

    biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = pisces_plankton(grid, case, column),
                                                      nutrients = Nutrients(nitrogen, OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                      detritus = detritus(grid),
                                                      light_attenuation = light_attenuation(grid),
                                                      inorganic_carbon)

    model = NonhydrostaticModel(grid; biogeochemistry, auxiliary_fields, tracers = :T,
                                      buoyancy = nothing, advection = nothing, closure = nothing)

    nemo_names = merge((NO₃ = "NO3", NH₄ = "NH4", PO₄ = "PO4", Fe = "Fer", Si = "Si", DOC = "DOC", POC = "POC", GOC = "GOC",
                        DIC = "DIC", Alk = "Alkalini", CaCO₃ = "CaCO3", sPFe = "SFe", bPFe = "BFe", PSi = "GSi"), pisces_phytoplankton_tracers)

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
