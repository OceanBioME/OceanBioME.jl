using OceanBioME: NutrientsPlanktonDetritus, Nutrients, NitrateAmmonia, DissolvedParticulate, ClassTransfers, Fragmentation,
                  SpeciatedIron, OneLigandEquilibrium, ConcentrationScavenging, IronPrecipitation, ImplicitBacterialIronUptake,
                  PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: Abiotic, NPD, specific_free_iron_uptake, nutrient_uptake
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: dissolved_iron_losses, coagulation_rate, iron_solubility
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: bacterial_particulate_iron, fixed_particulate_iron, class_remineralisation_rate
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Biogeochemistry: biogeochemical_drift_velocity
using Oceananigans.TimeSteppers: update_state!
using Oceananigans.Units: day

import OceanBioME.Models.NutrientsPlanktonDetritusModels: particulate_iron_production, inorganic_iron_waste

const PISCESIronNPD = NPD{<:Any, <:Nutrients{<:Any, <:Any, <:SpeciatedIron}, <:Abiotic} # the iron model of this check

# The iron the plankton and the detritus exchange, given to the iron model's `Abiotic` plankton and detritus: the uptake
# and mortality iron of a `PISCESPlankton` and the iron of the bacteria and of fixed nitrogen of a `DissolvedParticulate`,
# evaluated in `pisces_iron_provider_model` (whose temperature is NEMO's, where the iron model's is that of NEMO's
# chemistry), with NEMO's grazing iron (p4zmicro.F90, p4zmeso.F90), whose component is not written yet; the dissolved
# iron the detritus takes into the particles is taken with the plankton's
@inline inorganic_iron_waste(i, j, k, grid, ::Abiotic, ::PISCESIronNPD, fields, auxiliary_fields) = @inbounds fields.plankton_Fe[i, j, k]
@inline particulate_iron_production(i, j, k, grid, ::Abiotic, ::Val{:POC}, ::PISCESIronNPD, fields, auxiliary_fields) = @inbounds fields.plankton_sPFe[i, j, k]
@inline particulate_iron_production(i, j, k, grid, ::Abiotic, ::Val{:GOC}, ::PISCESIronNPD, fields, auxiliary_fields) = @inbounds fields.plankton_bPFe[i, j, k]
@inline particulate_iron_production(i, j, k, grid, ::DissolvedParticulate, ::Val{:POC}, ::PISCESIronNPD, fields, auxiliary_fields) = @inbounds fields.detritus_sPFe[i, j, k]
@inline particulate_iron_production(i, j, k, grid, ::DissolvedParticulate, ::Val{:GOC}, ::PISCESIronNPD, fields, auxiliary_fields) = @inbounds fields.detritus_bPFe[i, j, k]

"""
    pisces_iron_provider_model(arch, case, column)

`phytoplankton_growth`'s model of `column` of `case` with the `DOC` remineralised by `bacterial_remineralisation`'s
`ImplicitBacterialRemineralisation` with a `ImplicitBacterialIronUptake` with the parameters NEMO ran `case` with, and the
`ImplicitNitrogenFixation` of `nitrogen_redox`, given NEMO's daily mean PAR, with NEMO's partition of the fixed
nitrogen and its iron to carbon ratio of 30e-6 for the iron of the particles (p4zsed.F90:248-257). Its bacterial carbon
and uptake efficiency are those it computes.
"""
function pisces_iron_provider_model(arch, case, column)
    parameter(name) = pisces_namelist_parameter(case, name)

    nitrogen = NitrateAmmonia(; nitrogen_fixation = pisces_nitrogen_fixation(case, column))

    function detritus(grid)
        iron_uptake = ImplicitBacterialIronUptake(grid; iron_carbon_ratio = parameter("feratb"), iron_half_saturation = 1e6 * parameter("xkferb"))

        return DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                    dissolved_remineralisation_rate = pisces_bacterial_remineralisation(grid, case, column; iron_uptake),
                                    particulate_remineralisation_rate = (0, 0),
                                    fixed_nitrogen_partitioning = (DOC = 1/3, POC = 2/9, GOC = 1/9),
                                    fixed_iron_ratio = 30e-6,
                                    pisces_particle_contents...)
    end

    function daily_light(grid)
        daily_PAR = CenterField(grid)
        set_from_reference!(daily_PAR, pisces_variable(case, "etot_ndcy"), column)

        return PrescribedPhotosyntheticallyActiveRadiation(daily_PAR)
    end

    return pisces_phytoplankton_model(arch, case, column; nitrogen, detritus, light_attenuation = daily_light)
end

@inline bacterial_iron(i, j, k, grid, class, bgc, fields) =
    bacterial_particulate_iron(i, j, k, grid, bgc.detritus.dissolved_remineralisation_rate, class, bgc, fields, fields)

@inline fixed_iron(i, j, k, grid, class, bgc, fields) = fixed_particulate_iron(i, j, k, grid, bgc.detritus, class, bgc, fields, fields)

@inline detritus_particulate_iron(i, j, k, grid, class, bgc, fields) = particulate_iron_production(i, j, k, grid, bgc.detritus, class, bgc, fields, fields)

# the iron `tracer` of the particles of `class` remineralised at the class's rate
@inline class_iron_release(i, j, k, grid, tracer, class, bgc, fields) =
    class_remineralisation_rate(i, j, k, grid, bgc.detritus, class, bgc, fields, fields) * @inbounds(fields[tracer][i, j, k])

# the values of a function of `(i, j, k, grid, bgc, fields)` in `model`, from the bottom up
function model_values(f, model, arguments...)
    fields = merge(model.tracers, model.auxiliary_fields)
    computed = Field(KernelFunctionOperation{Center, Center, Center}(f, model.grid, arguments..., model.biogeochemistry.underlying_biogeochemistry, fields))
    compute!(computed)

    return on_architecture(CPU(), interior(computed))[1, 1, :]
end

@inline plankton_iron_uptake(i, j, k, grid, bgc, fields) = nutrient_uptake(i, j, k, grid, Val(:Fe), bgc.plankton, bgc, fields, fields)
@inline plankton_particulate_iron(i, j, k, grid, class, bgc, fields) = particulate_iron_production(i, j, k, grid, bgc.plankton, class, bgc, fields, fields)

@inline free_iron_uptake_rate(i, j, k, grid, previous, bgc, fields) =
    specific_free_iron_uptake(i, j, k, grid, bgc.plankton, bgc, fields, fields, @inbounds previous[i, j, k])

const pisces_iron_tracers = (Fe = "Fer", sPFe = "SFe", bPFe = "BFe", DOC = "DOC", POC = "POC", GOC = "GOC", NO₃ = "NO3", NH₄ = "NH4", O₂ = "O2")

"""
    pisces_dust_concentration(case)

NEMO's dust concentration `dust / (wdust / rday)` (kg/m³) which scavenges iron at every depth (`p4zfechem.F90:169`),
from its dissolution of the iron of the dust in the second level (`p4zbc.F90:98-105`).
"""
function pisces_dust_concentration(case)
    wdust = pisces_namelist_parameter(case, "wdust") # m/day
    mfrac = pisces_namelist_parameter(case, "mfrac")
    depth = pisces_variable(case, "gdept")[2, :]     # m

    return pisces_variable(case, "T_bc_zdustdep__Fer")[2, :] .* 250 .* 86400 .* 55.85 ./ (0.03 .* exp.(-depth ./ (250 * wdust)) .* mfrac)
end

"""
    pisces_iron_model(grid, case, column, auxiliary_fields)

A model with a `SpeciatedIron` with the parameters NEMO ran `case` with, and a `DissolvedParticulate` whose `POC` and
`GOC` carry the iron `sPFe` and `bPFe`, with PISCES's aggregation, remineralisation and sinking (as in `particle_transfers`), with
NEMO's state of `column` and the rate the plankton took up free iron in the previous step `consfe3_in`, with its state
updated.
"""
function pisces_iron_model(grid, case, column, auxiliary_fields)
    parameter(name) = pisces_namelist_parameter(case, name)

    speciation = OneLigandEquilibrium(grid; total_ligand = 1e6 * parameter("ligand"))

    scavenging = ConcentrationScavenging(; particle_rate = parameter("xlam1") / day,
                                           dust_rate = parameter("xlamdust") / day,
                                           dust = pisces_dust_concentration(case)[column],
                                           particles = (:POC, :GOC, :CaCO₃, :GSi),
                                           retained_fraction = 1e-6 * parameter("scaveff"))

    precipitation = IronPrecipitation(; pH = auxiliary_fields.pH, rate = parameter("kfep") / day)

    iron = SpeciatedIron(grid; speciation, scavenging, precipitation,
                               concentration_regularisation = 1e6 * pisces_attribute(case, "rtrn"))

    large_particle_sinking_speed = PISCESLargeParticleSinkingSpeed(parameter("wsbio2") / day, parameter("wsbio2max") / day, parameter("wsbio2scale"))

    terms = (map(term -> pisces_aggregation_term(term...), pisces_aggregation_terms)...,
             Fragmentation(source = :GOC, destination = :POC, rate = auxiliary_fields.shrinking_rate))

    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                    dissolved_remineralisation_rate = 0,
                                    particulate_remineralisation_rate = (auxiliary_fields.poc_rate, auxiliary_fields.goc_rate),
                                    dissolved_fraction_of_remineralisation = (1, 1),
                                    sinking_speeds = (parameter("wsbio") / day, large_particle_sinking_speed),
                                    class_transfers = ClassTransfers(terms...; shear = auxiliary_fields.xdiss),
                                    particulate_iron = (POC = :sPFe, GOC = :bPFe))

    biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(),
                                                      nutrients = Nutrients(; nitrogen = NitrateAmmonia(), iron),
                                                      detritus,
                                                      oxygen = pisces_oxygen(case),
                                                      light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(auxiliary_fields.etot))

    model = NonhydrostaticModel(grid; biogeochemistry, auxiliary_fields, tracers = (:T, :S),
                                      buoyancy = nothing, advection = nothing, closure = nothing)

    set_from_pisces!(model.tracers, case, column, pisces_iron_tracers)
    set_from_reference!(model.tracers.T, pisces_variable(case, "M_tempis"), column)
    set_from_reference!(model.tracers.S, pisces_variable(case, "M_salinprac"), column)
    set_from_reference!(speciation.free_iron_uptake_rate, pisces_variable(case, "consfe3_in"), column)

    update_state!(model)

    return model
end

@inline iron_losses(i, j, k, grid, bgc, fields) = dissolved_iron_losses(i, j, k, grid, bgc.nutrients.iron, bgc, fields, fields)

@inline coagulation(i, j, k, grid, bgc, fields, class) =
    coagulation_rate(i, j, k, grid, bgc.nutrients.iron.coagulation, class, bgc, fields, fields) * iron_losses(i, j, k, grid, bgc, fields).colloidal

@inline solubility(i, j, k, grid, bgc, fields) =
    @inbounds iron_solubility(fields.T[i, j, k], fields.S[i, j, k], 10^(-fields.pH[i, j, k]))

"""
    iron_chemistry_regression(arch, case; tolerance = 1e-12, depth_scaling_tolerance = 1e-2, fixation_tolerance = 1e-9)

Compare a `SpeciatedIron` with the parameters NEMO ran `case` with, its particulate iron carried by the `POC` and
`GOC` of a `DissolvedParticulate` with PISCES's aggregation, remineralisation and sinking, against NEMO's
iron chemistry (`p4zfechem.F90`) in every column of `case`: the free and bound iron `F_fechem_zFe3` and
`F_fechem_zFeL1`, the complexed fraction `M_plig`, the colloidal iron `F_fechem_zfecoll`, the solubility
`F_fechem_fe3sol` and each process term `T_fechem_<term>__<tracer>`; the tendencies of the dissolved and particulate
iron against NEMO's `Jbio_` with its nitrogen fixation's iron (`T_sed_zfact`); and the sinking speeds of the
particulate iron against `wsbio3` and `wsbio4`.

The iron of the plankton and the detritus is that of the `pisces_iron_provider_model`, with NEMO's temperature, and is
compared there: the uptake rate of free iron against `consfe3_out`; the uptake efficiency of the bacteria against
`F_rem_zdepeff`; and, with NEMO's bacterial carbon and efficiency, the bacterial iron (`T_rem_zbactfer`) and the iron of
fixed nitrogen (`T_sed_zfact`) of each particulate class and the dissolved iron. The release of the particulate iron at
the rates of `particle_lability`'s `ReactivityContinuum` is compared with `T_poc_zofer__Fer` and `T_poc_zofer2__Fer`.

NEMO's temperature and salinity in its chemistry (`M_tempis`, `M_salinprac`), its light `etot`, its pH from the
previous step `-log10(hi_in)`, its uptake rate of free iron of the previous step `consfe3_in`, its shear `xdiss`, its
remineralisation rates times `M_tgfunc`, its calcite and biogenic silica, its dust concentration and its grazing iron
(the `T_` terms of `p4zmicro` and `p4zmeso`) are prescribed. NEMO's aggregation iron flux is `zagg × SFe / (POC + rtrn)`
(`p4zagg.F90:89`), so its share in NEMO's particulate iron tendencies is divided by `POC / (POC + rtrn)` before
comparison. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the
column, and elsewhere the absolute difference is held to that. Returns one row per quantity with the largest absolute
and relative differences.
"""
function iron_chemistry_regression(arch, case; tolerance = 1e-12, depth_scaling_tolerance = 1e-2, fixation_tolerance = 1e-9)
    mbkt = pisces_variable(case, "mbkt")
    rtrn = 1e6 * pisces_attribute(case, "rtrn") # mmol/m³

    # the sum of those of NEMO's terms for `tracer` which it has (micro-zooplankton have no large particulate iron)
    variables = NCDataset(dataset -> collect(keys(dataset)), pisces_file(case))
    has_term(tracer, term) = any(name -> startswith(name, term) && endswith(name, "__" * tracer), variables) || term * tracer in variables
    tendency(tracer, terms...) = sum(term -> pisces_tendency(case, tracer; term), filter(term -> has_term(tracer, term), terms))
    variable(name) = 1e6 .* pisces_variable(case, name) # mmol/m³

    # the aggregation iron flux NEMO would have without dividing by POC + rtrn
    POC = pisces_tracer(case, "POC")
    unregularised_aggregation(tracer) = pisces_tendency(case, tracer; term = "T_agg_zaggfe") .* ifelse.(POC .> 0, (POC .+ rtrn) ./ POC, 1)

    nemo_SFe = tendency("SFe", "Jbio_", "T_sed_zfact") .- pisces_tendency(case, "SFe"; term = "T_agg_zaggfe") .+ unregularised_aggregation("SFe")
    nemo_BFe = tendency("BFe", "Jbio_", "T_sed_zfact") .- pisces_tendency(case, "BFe"; term = "T_agg_zaggfe") .+ unregularised_aggregation("BFe")

    # (quantity, function of (i, j, k, grid, bgc, fields), NEMO's value)
    diagnostics = (("F_fechem_zFe3",    (i, j, k, grid, bgc, fields) -> @inbounds(bgc.nutrients.iron.speciation.free_iron[i, j, k]), variable("F_fechem_zFe3")),
                   ("F_fechem_zFeL1",   (i, j, k, grid, bgc, fields) -> @inbounds(fields.Fe[i, j, k] - bgc.nutrients.iron.speciation.free_iron[i, j, k]), variable("F_fechem_zFeL1")),
                   ("M_plig",           (i, j, k, grid, bgc, fields) -> @inbounds(fields.complexed_iron_fraction[i, j, k]), pisces_variable(case, "M_plig")),
                   ("F_fechem_zfecoll", (args...) -> iron_losses(args...).colloidal, variable("F_fechem_zfecoll")),
                   ("F_fechem_fe3sol",  solubility, variable("F_fechem_fe3sol")),
                   ("T_fechem_zscave__Fer",    (args...) -> -iron_losses(args...).scavenged, tendency("Fer", "T_fechem_zscave")),
                   ("T_fechem_zscave__SFe",    (args...) ->  iron_losses(args...).retained, tendency("SFe", "T_fechem_zscave")),
                   ("T_fechem_zscave__BFe",    (args...) ->  iron_losses(args...).retained, tendency("BFe", "T_fechem_zscave")),
                   ("T_fechem_zaggdfea__Fer",  (args...) -> -coagulation(args..., Val(:POC)), tendency("Fer", "T_fechem_zaggdfea")),
                   ("T_fechem_zaggdfea__SFe",  (args...) ->  coagulation(args..., Val(:POC)), tendency("SFe", "T_fechem_zaggdfea")),
                   ("T_fechem_zaggdfeb__Fer",  (args...) -> -coagulation(args..., Val(:GOC)), tendency("Fer", "T_fechem_zaggdfeb")),
                   ("T_fechem_zaggdfeb__BFe",  (args...) ->  coagulation(args..., Val(:GOC)), tendency("BFe", "T_fechem_zaggdfeb")),
                   ("T_fechem_zfeprecip__Fer", (args...) -> -iron_losses(args...).precipitated, tendency("Fer", "T_fechem_zfeprecip")))

    tendencies = (("Jbio_Fer+T_sed_zfact__Fer", :Fe, tendency("Fer", "Jbio_", "T_sed_zfact")),
                  ("Jbio_SFe+T_sed_zfact__SFe", :sPFe, nemo_SFe),
                  ("Jbio_BFe+T_sed_zfact__BFe", :bPFe, nemo_BFe))

    providers = ("F_rem_zdepeff above", "F_rem_zdepeff below", "T_rem_zbactfer__SFe", "T_rem_zbactfer__BFe", "T_rem_zbactfer__Fer",
                 "T_sed_zfact__SFe", "T_sed_zfact__BFe", "T_sed_zfact__Fer", "T_poc_zofer__Fer (ReactivityContinuum)",
                 "T_poc_zofer2__Fer (ReactivityContinuum)")

    quantities = (first.(diagnostics)..., first.(tendencies)..., "wsbio3", "wsbio4", "consfe3_out", providers...)

    # below the mixed layer and euphotic depths NEMO scales the efficiency by the depths of its T points, `gdept`, which
    # are up to 1 m from the cell centres; the fixation differs by up to 1.6e-10 where the light is nearly zero (`nitrogen_redox`)
    tolerances = Dict("F_rem_zdepeff below" => depth_scaling_tolerance, "T_sed_zfact__SFe" => fixation_tolerance,
                      "T_sed_zfact__BFe" => fixation_tolerance, "T_sed_zfact__Fer" => fixation_tolerance)

    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)
    record!(quantity, field, values, column; cells = :) =
        differences[quantity] = max.(differences[quantity],
                                     reference_difference(field, values, column; cells, threshold = 1e-9 * maximum(abs, values[:, column])))

    gdept = pisces_variable(case, "gdept")
    hmld, heup = pisces_variable(case, "hmld"), pisces_variable(case, "heup_01")

    grazing_Fe  = tendency("Fer", "T_micro", "T_meso")
    grazing_SFe = tendency("SFe", "T_micro", "T_meso")
    grazing_BFe = tendency("BFe", "T_micro", "T_meso")

    for column in eachindex(mbkt)
        grid = pisces_column_grid(arch, case, column)

        centre(values) = (field = CenterField(grid); set_from_reference!(field, values, column); field)
        bottom_up_field(values) = (field = CenterField(grid); set!(field, reshape(values, 1, 1, :)); field)

        Nz = size(grid, 3)

        # the plankton's and the detritus's iron are compared, and evaluated for the iron model, in a model with NEMO's temperature
        provider_model = pisces_iron_provider_model(arch, case, column)
        consfe3_in = bottom_up_field(bottom_up(pisces_variable(case, "consfe3_in"), column, Nz))
        record!("consfe3_out", bottom_up_field(model_values(free_iron_uptake_rate, provider_model, consfe3_in)),
                pisces_variable(case, "consfe3_out"), column)

        uptake = model_values(plankton_iron_uptake, provider_model)
        mortality_sPFe = model_values(plankton_particulate_iron, provider_model, Val(:POC))
        mortality_bPFe = model_values(plankton_particulate_iron, provider_model, Val(:GOC))

        bacteria = provider_model.biogeochemistry.underlying_biogeochemistry.detritus.dissolved_remineralisation_rate

        depth = max(hmld[column], heup[column], gdept[1, column])
        above = findall(k -> gdept[Nz + 1 - k, column] < depth, 1:Nz) # counted up from the bottom
        below = setdiff(1:Nz, above)

        record!("F_rem_zdepeff above", bacteria.iron_uptake.uptake_efficiency, pisces_variable(case, "F_rem_zdepeff"), column; cells = above)
        isempty(below) || record!("F_rem_zdepeff below", bacteria.iron_uptake.uptake_efficiency, pisces_variable(case, "F_rem_zdepeff"), column; cells = below)

        # the rest with NEMO's bacterial carbon and efficiency, which below the depth differ by NEMO's depths of its T points
        set_from_reference!(bacteria.bacterial_carbon, 1e6 .* pisces_variable(case, "F_rem_zdepbac"), column)
        set_from_reference!(bacteria.iron_uptake.uptake_efficiency, pisces_variable(case, "F_rem_zdepeff"), column)

        detritus_iron = map(class -> model_values(detritus_particulate_iron, provider_model, Val(class)), (sPFe = :POC, bPFe = :GOC))

        for (term, f) in (("T_rem_zbactfer", bacterial_iron), ("T_sed_zfact", fixed_iron))
            small = model_values(f, provider_model, Val(:POC))
            large = model_values(f, provider_model, Val(:GOC))

            record!(term * "__SFe", bottom_up_field(small), tendency("SFe", term), column)
            record!(term * "__BFe", bottom_up_field(large), tendency("BFe", term), column)
            record!(term * "__Fer", bottom_up_field(.-(small .+ large)), tendency("Fer", term), column)
        end

        # the release of the particulate iron at the rates of a `ReactivityContinuum` (`particle_lability`)
        lability_model = pisces_lability_model(grid, case, column; auxiliary_fields = (SFe = centre(pisces_tracer(case, "SFe")),
                                                                                       BFe = centre(pisces_tracer(case, "BFe"))))

        record!("T_poc_zofer__Fer (ReactivityContinuum)", bottom_up_field(model_values(class_iron_release, lability_model, :SFe, Val(:POC))),
                tendency("Fer", "T_poc_zofer"), column)
        record!("T_poc_zofer2__Fer (ReactivityContinuum)", bottom_up_field(model_values(class_iron_release, lability_model, :BFe, Val(:GOC))),
                tendency("Fer", "T_poc_zofer2"), column)
        surface(values) = (field = Field{Center, Center, Nothing}(grid); set!(field, values[column]); field)

        rate(name) = pisces_variable(case, name) ./ day .* pisces_variable(case, "M_tgfunc") # 1/s

        auxiliary_fields = (xdiss = centre(pisces_variable(case, "xdiss")),
                            mixed_layer_depth = surface(pisces_variable(case, "hmld")),
                            euphotic_depth = surface(pisces_variable(case, "heup_01")),
                            poc_rate = centre(rate("remintpoc_used")),
                            goc_rate = centre(rate("remintgoc_used")),
                            shrinking_rate = centre(solgoc .* rate("remintgoc_used")),
                            etot = centre(pisces_variable(case, "etot")),
                            pH = centre(-log10.(pisces_variable(case, "hi_in"))),
                            CaCO₃ = centre(pisces_tracer(case, "CaCO3")),
                            GSi = centre(pisces_tracer(case, "GSi")),
                            plankton_Fe = bottom_up_field(bottom_up(grazing_Fe, column, Nz) .- uptake .- detritus_iron.sPFe .- detritus_iron.bPFe),
                            plankton_sPFe = bottom_up_field(bottom_up(grazing_SFe, column, Nz) .+ mortality_sPFe),
                            plankton_bPFe = bottom_up_field(bottom_up(grazing_BFe, column, Nz) .+ mortality_bPFe),
                            detritus_sPFe = bottom_up_field(detritus_iron.sPFe),
                            detritus_bPFe = bottom_up_field(detritus_iron.bPFe))

        model = pisces_iron_model(grid, case, column, auxiliary_fields)

        fields = merge(model.tracers, model.auxiliary_fields)
        bgc = model.biogeochemistry.underlying_biogeochemistry

        for (quantity, f, expected) in diagnostics
            computed = Field(KernelFunctionOperation{Center, Center, Center}(f, grid, bgc, fields))
            compute!(computed)
            record!(quantity, computed, expected, column)
        end

        for (quantity, name, expected) in tendencies
            record!(quantity, model.timestepper.Gⁿ[name], expected, column)
        end

        for (name, tracer) in (("wsbio3", :sPFe), ("wsbio4", :bPFe))
            speed = CenterField(grid) # m/day, at the bottom face of each cell as NEMO's
            w = biogeochemical_drift_velocity(model.biogeochemistry, Val(tracer)).w
            set!(speed, reshape(-day .* on_architecture(CPU(), interior(w))[1, 1, 1:size(grid, 3)], 1, 1, :))
            record!(name, speed, pisces_variable(case, name), column)
        end
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2],
               tolerance = get(tolerances, quantity, tolerance)) for quantity in quantities]
end
