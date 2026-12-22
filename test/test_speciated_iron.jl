include("dependencies_for_runtests.jl")

using Oceananigans.Architectures: on_architecture
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields, biogeochemical_drift_velocity
using Oceananigans.TimeSteppers: update_state!
using OceanBioME.Models.NutrientsPlanktonDetritusModels: NPD, tracer_name
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: pisces_nanophytoplankton, pisces_microzooplankton, pisces_mesozooplankton
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: dissolved_iron_losses, nitrogen_fixation
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: bacterial_limitations
using OceanBioME.Models.NutrientsPlanktonDetritusModels: particulate_iron_production, particulate_iron_grazing, fixed_organic_matter, inorganic_iron_waste

const iron_test_unit = 1e-6 / day # (mol C/L)⁻¹ day⁻¹ in (mmol C/m³)⁻¹ s⁻¹

iron_test_transfers(FT) =
    ClassTransfers(AggregationTerm(FT; source = :DOC, partner = :DOC, destination = :POC,
                                   shear_coefficient = 0.3^2 * 12.0 * iron_test_unit, constant_coefficient = 0.3^2 * 127.8 * iron_test_unit),
                   AggregationTerm(FT; source = :DOC, partner = :POC, destination = :POC,
                                   shear_coefficient = 0.3 * 9.05 * iron_test_unit, constant_coefficient = 0.3 * (2.49 + 725.7) * iron_test_unit),
                   AggregationTerm(FT; source = :DOC, partner = :GOC, destination = :GOC,
                                   shear_coefficient = 0.3 * 1.94 * iron_test_unit, constant_coefficient = 0.3 * 1.37 * iron_test_unit),
                   AggregationTerm(FT; source = :POC, partner = :POC, destination = :GOC,
                                   shear_coefficient = 12.5 * iron_test_unit, constant_coefficient = 8.63 * iron_test_unit),
                   Fragmentation(FT; source = :GOC, destination = :POC, rate = 1e-7))

# NEMO's micro- and mesozooplankton without the diatoms, so grazing and flux feeding move particulate iron
iron_test_zooplankton(FT) =
    (microzoo = pisces_microzooplankton(FT; preferences = (nano = 1, POC = 0.15), thresholds = (nano = 0.01, POC = 0.01),
                                         interference = nothing, refuge = nothing),
     mesozoo = pisces_mesozooplankton(FT; preferences = (microzoo = 1, nano = 0.3, POC = 0.3), thresholds = (microzoo = 0.01, nano = 0.01, POC = 0.01),
                                       interference = nothing))

function iron_test_model(grid; precipitation = IronPrecipitation(eltype(grid); pH = 7.9), oxygen = Oxygen(eltype(grid); low_oxygen_limit = 1, low_oxygen_width = 5),
                         hydrostatic = false)
    FT = eltype(grid)
    light = CenterField(grid)
    set!(light, 20)

    iron = SpeciatedIron(grid; precipitation, scavenging = ConcentrationScavenging(FT; dust = 1e-8))

    bacteria = ImplicitBacterialRemineralisation(grid; zooplankton = 1, mixed_layer = 50, euphotic_depth = 100,
                                                       iron_uptake = ImplicitBacterialIronUptake(grid))

    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); dissolved_remineralisation_rate = bacteria,
                                    particulate_remineralisation_rate = (1e-7, 2e-8),
                                    class_transfers = iron_test_transfers(FT),
                                    fixed_nitrogen_partitioning = (DOC = 1/3, POC = 2/9, GOC = 1/9),
                                    particulate_iron = (POC = :sPFe, GOC = :bPFe),
                                    fixed_iron_ratio = 30e-6)

    nitrogen = NitrateAmmonia{FT}(; nitrogen_fixation = ImplicitNitrogenFixation(FT))

    auxiliary_fields = NamedTuple{(:PAR₁, :PAR₂, :PAR₃)}(ntuple(n -> CenterField(grid), 3))
    map(name -> set!(auxiliary_fields[name], 20 / 3), (:PAR₁, :PAR₂, :PAR₃))

    # a `HydrostaticFreeSurfaceModel` only has the biogeochemistry's auxiliary fields, so they are given with the light
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(hydrostatic ? merge((; PAR = light), auxiliary_fields) : light)

    biogeochemistry = NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; nitrogen, phosphate = OceanBioME.PO₄, iron,
                                                                              silicate = OceanBioME.Si),
                                                      plankton = PISCESPlankton(grid; phytoplankton = (; nano = pisces_nanophytoplankton(FT)),
                                                                                zooplankton = iron_test_zooplankton(FT), latitude = 30,
                                                                                euphotic_depth = 100, day_length = 12 * 3600,
                                                                                mixed_layer = MixedLayerProperties(grid; depth = 50,
                                                                                                                         averaged_fields = (:PAR₁, :PAR₂, :PAR₃))),
                                                      detritus, oxygen, light_attenuation)

    model = hydrostatic ? HydrostaticFreeSurfaceModel(grid; biogeochemistry, tracers = (:T, :S), buoyancy = nothing,
                                                            velocities = PrescribedVelocityFields(), tracer_advection = nothing) :
                          NonhydrostaticModel(grid; biogeochemistry, auxiliary_fields, tracers = (:T, :S), advection = nothing)

    set!(model, T = 20, S = 35, Fe = 0.6e-3, sPFe = 2e-5, bPFe = 4e-6, DOC = 50, POC = 2, GOC = 0.4, NO₃ = 4, NH₄ = 0.1, PO₄ = 0.4,
                Si = 5, nanoC = 1, nanoChl = 0.02, nanoFe = 2e-5, microzooC = 0.5, mesozooC = 0.3)

    isnothing(oxygen) || set!(model, O₂ = 3)

    update_state!(model)

    return model
end

iron_tendency(model, name, k) =
    model.biogeochemistry.underlying_biogeochemistry(1, 1, k, model.grid, Val(name), model.clock, Oceananigans.fields(model),
                                                    biogeochemical_auxiliary_fields(model.biogeochemistry))

@testset "SpeciatedIron" begin
    grid = RectilinearGrid(architecture; size = (1, 1, 3), extent = (1, 1, 300))

    @testset "Iron conservation" begin
        model = iron_test_model(grid)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = Oceananigans.fields(model)

        CUDA.@allowscalar for k in 1:size(grid, 3)
            # the zooplankton hold iron at their fixed ratios
            total = sum(name -> iron_tendency(model, name, k), (:Fe, :sPFe, :bPFe, :nanoFe)) +
                    sum(z -> z.iron_ratio * iron_tendency(model, tracer_name(z.tracers.C), k), bgc.plankton.zooplankton)
            losses = dissolved_iron_losses(1, 1, k, grid, bgc.nutrients.iron, bgc, fields, fields)

            # only the scavenged iron the particles do not keep and the precipitated iron leave
            @test losses.precipitated > 0
            # and the regularisation of the ratio of the iron to the carbon the zooplankton eat releases up to itself of iron
            regularisation = sum(z -> z.ingestion_regularisation, bgc.plankton.zooplankton)
            @test abs(total - (-(losses.scavenged - 2 * losses.retained) - losses.precipitated)) < regularisation + 1e-10 * abs(total)
        end
    end

    @testset "Processes against NEMO 4.2's p4zfechem.F90" begin
        model = iron_test_model(grid)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = Oceananigans.fields(model)
        iron = bgc.nutrients.iron

        CUDA.@allowscalar begin
            k = size(grid, 3)

            # NEMO's units: mol/L and per day
            Fe, DOC, POC, GOC, NO₃, O₂ = 0.6e-9, 50e-6, 2e-6, 0.4e-6, 4e-6 * 117 / 16, 3e-6
            T, S, etot, xdiss, xstep = 20, 35, 20, 1, 1
            # p4zfechem.F90:84-113, without uptake by the plankton in the previous update
            zkeq = 10^(17.27 - 1565.7 / (T + 273.15))
            zklight = 4.77e-7 * etot * 0.5 / 10^(-6.3)
            zconsfe = 0
            ztfe = (1 + zklight) * Fe
            za1 = 1 + 1e-9 * zkeq + zklight + zconsfe - zkeq * Fe
            zFe3 = (-za1 + sqrt(za1^2 + 4 * ztfe * zkeq)) / (2 * zkeq)
            zFeL1 = max(0, Fe - zFe3)

            # the free iron is computed with the plankton's uptake of the previous update, and then their uptake
            @test on_architecture(CPU(), interior(iron.speciation.free_iron_uptake_rate))[1, 1, k] > 0
            set!(iron.speciation.free_iron_uptake_rate, 0)
            update_state!(model)

            @test on_architecture(CPU(), interior(iron.speciation.free_iron))[1, 1, k] ≈ 1e6 * zFe3 rtol = 1e-12
            @test on_architecture(CPU(), interior(fields.complexed_iron_fraction))[1, 1, k] ≈ zFeL1 / (Fe + eps() / 2) rtol = 1e-12

            losses = dissolved_iron_losses(1, 1, k, grid, iron, bgc, fields, fields)

            # p4zfechem.F90:143,154-172,178-191
            zfecoll = 0.5 * zFeL1 * 0.09 * 0.667 * DOC * 1e6 / 1
            ztrc = (POC + GOC) * 1e6
            zxlam = max(1e-3, 1 - exp(-2 * O₂ / 100e-6))
            zscave = zFe3 * (3e-5 + (150 * 1e-8 + 0.02 * ztrc) * zxlam) * xstep

            zlam1a = (12 * 0.3 * DOC + 9.05 * POC) * xdiss + 2.49 * POC + (127.8 * 0.3 * DOC + 725.7 * POC)
            zlam1b = (1.94 * xdiss + 1.37) * GOC

            zis = 19.924 * S / (1000 - 1.005 * S)
            fesol = (10^(-13.486 - 0.1856 * zis^0.5 + 0.3073 * zis + 5254 / (T + 273.16)),
                     10^(2.517 - 0.8885 * zis^0.5 + 0.2139 * zis - 1320 / (T + 273.16)),
                     10^(0.4511 - 0.3305 * zis^0.5 - 1996 / (T + 273.16)),
                     10^(-0.2965 - 0.7881 * zis^0.5 - 4086 / (T + 273.16)),
                     10^(4.4466 - 0.8505 * zis^0.5 - 7980 / (T + 273.16)))
            h = 10^(-7.9)
            fe3sol = fesol[1] * (h^3 + fesol[2] * h^2 + fesol[3] * h + fesol[4] + fesol[5] / h)
            a = OceanBioME.Models.NutrientsPlanktonDetritusModels.anoxic_fraction(1, 1, k, grid, bgc.oxygen, bgc, fields, fields)
            zprecip = max(0, zFe3 - fe3sol) * 0.01 * (1 - a) + 2 * 130 * NO₃ * a * zFe3

            nemo = 1e6 / day # mol/L per day in mmol/m³/s

            @test a > 0
            @test losses.colloidal ≈ 1e6 * zfecoll rtol = 1e-12
            @test losses.scavenged ≈ nemo * zscave rtol = 1e-12
            @test losses.retained ≈ nemo * zscave * POC / ztrc rtol = 1e-12
            @test losses.precipitated ≈ nemo * zprecip rtol = 1e-12

            # the coagulation into the iron of each particulate class, with the detritus' remineralisation and transfers
            r_POC, r_GOC, fragmentation = 1e-7, 2e-8, 1e-7
            sPFe, bPFe = 2e-5, 4e-6
            aggregation = (12.5 * xdiss + 8.63) * 2 * iron_test_unit # POC + POC → GOC, per unit POC (1/s)
            mortality(class) = particulate_iron_production(1, 1, k, grid, bgc.plankton, Val(class), bgc, fields, fields)
            grazing(class) = particulate_iron_grazing(1, 1, k, grid, bgc.plankton, Val(class), bgc, fields, fields)
            detritus_iron(class) = particulate_iron_production(1, 1, k, grid, bgc.detritus, Val(class), bgc, fields, fields)

            # p4zrem.F90:181-189: the bacterial iron demand, of which the particles take 0.08 and 0.02, and p4zsed.F90:255-257:
            # the iron of the particles' share of the fixed nitrogen, 2/9 and 1/9, at 30e-6 mol Fe / mol C
            bacteria = bgc.detritus.dissolved_remineralisation_rate
            efficiency = on_architecture(CPU(), interior(bacteria.iron_uptake.uptake_efficiency))[1, 1, k]
            B = on_architecture(CPU(), interior(bacteria.bacterial_carbon))[1, 1, k]
            demand = 60e-6 * 0.6 / day * exp(0.0631 * T) * first(bacterial_limitations(bacteria, 1, 1, k, fields)) *
                     0.6e-3 / (4e-4 + 0.6e-3) * efficiency * B
            fixed_carbon = nitrogen_fixation(1, 1, k, grid, bgc.nutrients.nitrogen.nitrogen_fixation, fields, fields) * 117 / 16

            @test mortality(:POC) > 0
            @test grazing(:POC) > 0 && grazing(:GOC) > 0
            # the top cell's centre, at 50 m, is above the mixed layer and euphotic depths (100 m), the bottom cell's at 250 m below
            @test efficiency == 0.3
            @test on_architecture(CPU(), interior(bacteria.iron_uptake.uptake_efficiency))[1, 1, 1] ≈ 0.3 * (100 / 250)^0.6
            @test detritus_iron(:POC) ≈ 0.08 * demand + 30e-6 * 2 / 9 * fixed_carbon rtol = 1e-12
            @test detritus_iron(:GOC) ≈ 0.02 * demand + 30e-6 / 9 * fixed_carbon rtol = 1e-12
            @test fixed_carbon > 0

            # what the iron gives the particles of each class, and what the dissolved iron loses to the classes' iron
            # through the detritus
            @test particulate_iron_production(1, 1, k, grid, iron, Val(:POC), bgc, fields, fields) ≈ nemo * zlam1a * zfecoll + losses.retained rtol = 1e-12
            @test particulate_iron_production(1, 1, k, grid, iron, Val(:GOC), bgc, fields, fields) ≈ nemo * zlam1b * zfecoll + losses.retained rtol = 1e-12
            @test fixed_organic_matter(1, 1, k, grid, bgc.detritus, bgc, fields, fields, Val(:Fe)) ≈ 30e-6 / 3 * fixed_carbon rtol = 1e-12
            @test inorganic_iron_waste(1, 1, k, grid, bgc.detritus, bgc, fields, fields) ≈
                  r_POC * sPFe + r_GOC * bPFe - 0.1 * demand rtol = 1e-10

            expected_sPFe = nemo * zlam1a * zfecoll + losses.retained + mortality(:POC) - grazing(:POC) + detritus_iron(:POC) - r_POC * sPFe + fragmentation * bPFe - aggregation * sPFe
            expected_bPFe = nemo * zlam1b * zfecoll + losses.retained + mortality(:GOC) - grazing(:GOC) + detritus_iron(:GOC) - r_GOC * bPFe - fragmentation * bPFe + aggregation * sPFe

            @test iron_tendency(model, :sPFe, k) ≈ expected_sPFe rtol = 1e-10
            @test iron_tendency(model, :bPFe, k) ≈ expected_bPFe rtol = 1e-10
        end
    end

    @testset "Sinking with the carrying classes" begin
        bgc = iron_test_model(grid).biogeochemistry

        @test biogeochemical_drift_velocity(bgc, Val(:sPFe)) === biogeochemical_drift_velocity(bgc, Val(:POC))
        @test biogeochemical_drift_velocity(bgc, Val(:bPFe)) === biogeochemical_drift_velocity(bgc, Val(:GOC))
        @test isnothing(biogeochemical_drift_velocity(bgc, Val(:Fe)))
    end

    @testset "State update in a HydrostaticFreeSurfaceModel" begin
        free_iron(model) = on_architecture(CPU(), interior(model.biogeochemistry.underlying_biogeochemistry.nutrients.iron.speciation.free_iron))

        # the free iron, which is computed with the plankton's uptake of the update before, is part of the dissolved iron
        @test all(0 .< free_iron(iron_test_model(grid; hydrostatic = true)) .< 0.6e-3)
    end

    @testset "Time stepping" begin
        for FT in (Float32, Float64)
            grid = RectilinearGrid(architecture, FT; size = (1, 1, 3), extent = (1, 1, 300))
            model = iron_test_model(grid; precipitation = nothing, oxygen = nothing)
            time_step!(model, 600)

            @test all(isfinite, on_architecture(CPU(), interior(model.tracers.Fe)))
        end
    end

    @testset "Construction" begin
        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; iron = SpeciatedIron(grid)),
                                                                 detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC)))

        @test sprint(show, SpeciatedIron(grid)) ==
            """SpeciatedIron (:Fe)
               ├── Speciation: OneLigandEquilibrium with 0.001 mmol/m³ of ligand
               ├── Scavenging: ConcentrationScavenging by POC, GOC
               ├── Coagulation: ColloidalCoagulation with DOC
               └── Precipitation: none"""
    end
end
