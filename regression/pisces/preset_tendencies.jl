using OceanBioME: PISCES, ExplicitCalciumCarbonate, MetamodelBurialSediment, MixedLayerProperties, InorganicParticulateIronSource, DissolvedOrganicPhosphateRelease
using Oceananigans.Forcings: Forcing
using Oceananigans.Advection: UpwindBiased
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.TimeSteppers: compute_tendencies!, update_state!
using NCDatasets: NCDataset

const pisces_preset_tracers = (NO₃ = "NO3", NH₄ = "NH4", PO₄ = "PO4", Fe = "Fer", Si = "Si",
                               nanoC = "PHY", nanoChl = "NCHL", nanoFe = "NFe", diatC = "PHY2", diatChl = "DCHL", diatFe = "DFe",
                               diatSi = "DSi", microzooC = "ZOO", mesozooC = "ZOO2",
                               DOC = "DOC", POC = "POC", GOC = "GOC", sPFe = "SFe", bPFe = "BFe", PSi = "GSi",
                               DIC = "DIC", Alk = "Alkalini", CaCO₃ = "CaCO3", O₂ = "O2")

# NEMO's loss of each sinking tracer from the floor cell, which OceanBioME leaves to the sinking (p4zsed.F90:151-206)
const pisces_floor_losses = (POC = "T_sed_zws3", GOC = "T_sed_zws4", SFe = "T_sed_zws3", BFe = "T_sed_zws4",
                             CaCO3 = "T_sed_zcaloss", GSi = "T_sed_zsiloss")

# the tracers which sink, whose tendencies are compared without the sinking
const pisces_sinking_tracers = (:POC, :GOC, :sPFe, :bPFe, :PSi, :CaCO₃)

"""
    pisces_preset_model(arch, case, column; sediment = MetamodelBurialSediment, open_bottom = true)

The `PISCES` preset in `column` of `case` with NEMO's state after sinking, given what a single NEMO step cannot supply:
NEMO's light ([`pisces_light`](@ref)), mixed layer depth `hmld`, sea ice concentration `fr_i`, latitude and time, the dust
deposition its iron scavenging read, its calcite saturation `F_lys_zomegaca` and pH from the previous step `hi_in`, its
time step as the timescale of the nitrate the denitrification and anammox may use ([`pisces_oxygen`](@ref)), its
calcite sinking at the large particles' speed `wsbio2`,
and the state NEMO carried from earlier steps (the plankton's uptake of free iron `consfe3_in`, the phytoplankton's sizes
and the diatoms' silicate half saturation), with `InorganicParticulateIronSource` and `DissolvedOrganicPhosphateRelease`
as forcings. The sea floor is `sediment(grid)` (by default the preset's), the tracers are advected only by their
sinking, and the particles leave the domain through its bottom unless `open_bottom = false`.
"""
function pisces_preset_model(arch, case, column; sediment = MetamodelBurialSediment, open_bottom = true)
    grid = pisces_column_grid(arch, case, column)

    centre(values) = (field = CenterField(grid); set_from_reference!(field, values, column); field)

    mixed_layer = MixedLayerProperties(grid; depth = pisces_variable(case, "hmld")[column],
                                             averaged_fields = (:PAR, :PAR₁, :PAR₂, :PAR₃),
                                             maximum_averaging_depth = pisces_light_extinction_depth)

    sea_ice_concentration = pisces_variable(case, "fr_i")[column]
    dust_deposition = pisces_dust_concentration(case)[column] * pisces_namelist_parameter(case, "wdust") / day # kg/m²/s

    month = 365 * 86400 / 12 # s
    inorganic_carbon = ExplicitCalciumCarbonate(grid; prescribed_saturation = centre(pisces_variable(case, "F_lys_zomegaca")),
                                                      calcium_carbonate_dissolution_rate = pisces_namelist_parameter(case, "kdca") / month,
                                                      calcium_carbonate_dissolution_exponent = pisces_namelist_parameter(case, "nca"),
                                                      calcium_carbonate_dissolution_threshold = 0.8,
                                                      calcium_carbonate_near_saturation_dissolution_exponent = 0.11,
                                                      calcium_carbonate_sinking_speed = pisces_namelist_parameter(case, "wsbio2") / day,
                                                      nitrogen_only_alkalinity = true)

    light_attenuation = pisces_light(grid, case, column)

    oxygen = pisces_oxygen(case)

    biogeochemistry = PISCES(grid; mixed_layer, sea_ice_concentration, dust_deposition, inorganic_carbon, light_attenuation, oxygen,
                                   sediment = sediment(grid), open_bottom, latitude = pisces_variable(case, "gphit")[column])

    iron_source = InorganicParticulateIronSource(centre(pisces_variable(case, "etot_ndcy")); light_saturation = pisces_namelist_parameter(case, "diazolight"),
                                                                                sea_ice_concentration)

    forcing = (Fe = Forcing(iron_source; discrete_form = true),
               PO₄ = Forcing(DissolvedOrganicPhosphateRelease(); discrete_form = true))

    model = NonhydrostaticModel(grid; biogeochemistry, forcing, tracers = (:T, :S),
                                      buoyancy = nothing, advection = UpwindBiased(order = 1), closure = nothing)

    bgc = biogeochemistry.underlying_biogeochemistry

    set_pisces_time!(model, case)
    set_from_pisces!(model.tracers, case, column, pisces_preset_tracers)
    set_from_reference!(model.tracers.T, pisces_variable(case, "T"), column)
    set_from_reference!(model.tracers.S, pisces_variable(case, "M_salinprac"), column)

    set_from_reference!(bgc.nutrients.iron.precipitation.pH, -log10.(pisces_variable(case, "hi_in")), column)
    set_from_reference!(bgc.nutrients.iron.speciation.free_iron_uptake_rate, pisces_variable(case, "consfe3_in"), column)

    for (member, size) in ((bgc.plankton.phytoplankton.nano, "sizen_in"), (bgc.plankton.phytoplankton.diat, "sized_in"))
        set_from_reference!(member.size.current, pisces_variable(case, size), column)
        set_from_reference!(member.size.next, pisces_variable(case, size), column)
    end

    set!(bgc.plankton.phytoplankton.diat.silicification.half_saturation, 1e6 * pisces_variable(case, "xksi_in")[column])

    update_state!(model)

    return model
end

"""
    preset_tendencies_regression(arch, case; tolerance = 1e-9)

Compare the tendency of every tracer of a [`pisces_preset_model`](@ref) with NEMO's total of its biology, calcite
dissolution and sediment stages, `Jbio_ + Jlys_ + Jsed_`, in every column of `case`: the model's whole tendency, with the
sediment's returns to the floor cell, and for the sinking tracers the biogeochemistry's without the sinking, against
NEMO's less their losses from the floor cell (which OceanBioME leaves to the sinking). Also prescribed, after the state
update: NEMO's remineralisation rates of the particles at the step (`remintpoc_used`, `remintgoc_used`, which NEMO
recomputes from its lability once a day); its bacterial carbon and iron uptake efficiency (`F_rem_zdepbac`,
`F_rem_zdepeff`, which below the mixed layer and euphotic depths NEMO scales by the depths of its T points rather than
the cell centres); and the parts of its chemistry which it computes with an in-situ temperature where the model has
NEMO's model temperature, its free iron and complexed fraction (`F_fechem_zFe3`, `M_plig`) and the dissolution rate of
the biogenic silica (`T_rem_zosil__Si / GSi`, whose silicate at saturation depends on the temperature). The relative
difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the column, and elsewhere the
absolute difference is held to that. Returns one row per tracer with the largest absolute and relative differences.
"""
function preset_tendencies_regression(arch, case; tolerance = 1e-9)
    differences = Dict(name => (0.0, 0.0) for name in keys(pisces_preset_tracers))

    # NEMO's tendency of `nemo_name` in the stage or process `term`, zero if it has none
    variables = NCDataset(dataset -> collect(keys(dataset)), pisces_file(case))
    has_term(nemo_name, term) = any(name -> name == term * nemo_name || name == term * "__" * nemo_name ||
                                            (startswith(name, term * "_") && endswith(name, "__" * nemo_name)), variables)
    tendency(nemo_name, term) = has_term(nemo_name, term) ? pisces_tendency(case, nemo_name; term) : 0

    for column in eachindex(pisces_variable(case, "gphit"))
        model = pisces_preset_model(arch, case, column)
        bgc = model.biogeochemistry.underlying_biogeochemistry

        detritus = bgc.detritus
        lability = detritus.particulate_remineralisation_rate
        set_from_reference!(lability.rates[1], pisces_variable(case, "remintpoc_used") ./ day, column)
        set_from_reference!(lability.rates[2], pisces_variable(case, "remintgoc_used") ./ day, column)

        bacteria = detritus.dissolved_remineralisation_rate
        set_from_reference!(bacteria.bacterial_carbon, 1e6 .* pisces_variable(case, "F_rem_zdepbac"), column)
        set_from_reference!(bacteria.iron_uptake.uptake_efficiency, pisces_variable(case, "F_rem_zdepeff"), column)

        speciation = bgc.nutrients.iron.speciation
        set_from_reference!(speciation.free_iron, 1e6 .* pisces_variable(case, "F_fechem_zFe3"), column)
        set_from_reference!(speciation.complexed_iron_fraction, pisces_variable(case, "M_plig"), column)

        silica = pisces_tracer(case, "GSi")
        set_from_reference!(detritus.silica_dissolution.rate, ifelse.(silica .> 0, tendency("Si", "T_rem_zosil") ./ silica, 0), column)

        compute_tendencies!(model, [])

        fields = Oceananigans.fields(model)
        biogeochemical_tendency(i, j, k, grid, val_name, bgc, clock, fields) = bgc(i, j, k, grid, val_name, clock, fields)
        function tendency_without_sinking(name)
            computed = Field(KernelFunctionOperation{Center, Center, Center}(biogeochemical_tendency, model.grid, Val(name),
                                                                             model.biogeochemistry, model.clock, fields))
            compute!(computed)
            return computed
        end

        for (name, nemo_name) in pairs(pisces_preset_tracers)
            expected = tendency(nemo_name, "Jbio_") .+ tendency(nemo_name, "Jlys_") .+ tendency(nemo_name, "Jsed_")
            haskey(pisces_floor_losses, Symbol(nemo_name)) &&
                (expected = expected .- tendency(nemo_name, pisces_floor_losses[Symbol(nemo_name)]))

            differences[name] = max.(differences[name],
                                     reference_difference(name in pisces_sinking_tracers ? tendency_without_sinking(name) : model.timestepper.Gⁿ[name],
                                                          expected, column;
                                                          threshold = 1e-9 * maximum(abs, expected[:, column])))
        end
    end

    return [(; case, quantity = "Jbio_+Jlys_+Jsed_ $nemo_name", absolute = differences[name][1], relative = differences[name][2],
               tolerance)
            for (name, nemo_name) in pairs(pisces_preset_tracers)]
end
