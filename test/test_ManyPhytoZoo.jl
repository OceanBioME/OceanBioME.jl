include("dependencies_for_runtests.jl")

using OceanBioME: conserved_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels: dinitrogen_fixation_carbon
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: small_phytoplankton, diatoms, diazotrophs, zooplankton,
                                                                       coccolithophores, calcification, member_temperature_limitation
using Oceananigans: fields
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers, biogeochemical_auxiliary_fields

# two autotrophs (one a silicifier grazed together with a calcifier), and a zooplankton which eats the other
two_by_two(FT = Float64) =
    ManyPhytoZoo(FT; autotrophs = (flagellate = small_phytoplankton(FT), diatom = diatoms(FT)),
                     zooplankton = (micro = Heterotroph(FT; grazing = (Grazing(FT; prey = (:flagellate, :diatom)), )),
                                    meso = Heterotroph(FT; grazing = (Grazing(FT; prey = :diatom),
                                                                      Grazing(FT; prey = :micro, sigmoidal = true)))))

# MARBL's oxygen, without its low oxygen limit
marbl_oxygen(FT; nitrogen_fixation_oxygen_carbon_ratio = 150 / 117) =
    Oxygen(FT; production_oxygen_carbon_ratio = 138 / 117, nitrogen_fixation_oxygen_carbon_ratio, nitrification_oxygen_nitrogen_ratio = 2)

# CESM2.1 with coccolithophores, and a second diatom grazed by a second zooplankton which also eats the first
five_by_two(grid) =
    ManyPhytoZoo(grid; coccolithophores = true,
                       autotrophs = (sp = small_phytoplankton(; coccolithophores = true), diat = diatoms(; coccolithophores = true),
                                     diaz = diazotrophs(; coccolithophores = true), cocco = coccolithophores(), diat2 = diatoms()),
                       zooplankton = (zoo = zooplankton(; coccolithophores = true),
                                      zoo2 = Heterotroph(grazing = (Grazing(prey = :diat2), Grazing(prey = :zoo)))))

function many_phyto_zoo_column(grid; plankton = ManyPhytoZoo(grid), inorganic_carbon = nothing, oxygen = marbl_oxygen(eltype(grid)))
    FT = eltype(grid)

    inorganic_carbon = something(inorganic_carbon, ImplicitCalciumCarbonate(grid; particulate_fraction = nothing, store_flux = true, open_bottom = false))

    biogeochemistry =
        NutrientsPlanktonDetritus(grid;
                                  nutrients = Nutrients(NitrateAmmonia{FT}(), OceanBioME.PO₄,
                                                        SimpleIron{FT}(scavenging = 0, sinking = ImplicitSinking(grid, (; PFe = 100); open_bottom = false)),
                                                        OceanBioME.Si),
                                  plankton,
                                  detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, open_bottom = false),
                                  inorganic_carbon,
                                  oxygen,
                                  light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid)))

    model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S))

    set_state!(model, plankton)

    return model
end

function set_state!(model, plankton)
    plankton_state = map(required_biogeochemical_tracers(plankton)) do name
        endswith(string(name), "Chl") ? 0.2 :
        endswith(string(name), "Fe") ? 2e-5 :
        endswith(string(name), "P") ? 0.008 :
        endswith(string(name), "Si") || endswith(string(name), "CaCO₃") ? 0.1 : 1
    end

    set!(model; NamedTuple{required_biogeochemical_tracers(plankton)}(plankton_state)...,
         T = 20, S = 35, NO₃ = 5, NH₄ = 0.5, PO₄ = 0.5, Fe = 5e-4, Si = 5, DOC = 10, DON = 1, DOP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200)

    return nothing
end

total(model, group) = sum(coefficient * sum(Array(interior(model.tracers[name]))) for (name, coefficient) in pairs(group))

tendency(model, name, k = 1) =
    CUDA.@allowscalar model.biogeochemistry(1, 1, k, model.grid, Val(name), model.clock, fields(model))

@testset "ManyPhytoZoo" begin
    @testset "Tracers" begin
        @test required_biogeochemical_tracers(ManyPhytoZoo()) ==
            (:spC, :spChl, :spP, :spFe, :spCaCO₃, :diatC, :diatChl, :diatP, :diatFe, :diatSi,
             :diazC, :diazChl, :diazP, :diazFe, :zooC)

        plankton = two_by_two()

        @test required_biogeochemical_tracers(plankton) ==
            (:flagellateC, :flagellateChl, :flagellateP, :flagellateFe, :flagellateCaCO₃,
             :diatomC, :diatomChl, :diatomP, :diatomFe, :diatomSi, :microC, :mesoC)

        @test sprint(show, plankton) == """
            ManyPhytoZoo $(required_biogeochemical_tracers(plankton))
            ├── Autotrophs: flagellate, diatom
            └── Zooplankton: micro grazing (:flagellate, :diatom), meso grazing (:diatom,), (:micro,)"""

        @test isbits(plankton)
    end

    # the model is built and stepped inside a function, which sees every tendency method
    function steps(build_plankton)
        grid = RectilinearGrid(architecture; size = (1, 1, 4), extent = (1, 1, 200))
        plankton = build_plankton(grid)
        model = many_phyto_zoo_column(grid; plankton)
        time_step!(model, 600)

        return all(name -> any(!iszero, Array(interior(model.timestepper.Gⁿ[name]))), required_biogeochemical_tracers(plankton))
    end

    @testset "Built and stepped inside a function ($name)" for (name, build_plankton) in
        (("CESM2.1", ManyPhytoZoo), ("two by two", grid -> two_by_two(eltype(grid))),
         ("CESM2.1 with coccolithophores", grid -> ManyPhytoZoo(grid; coccolithophores = true)))

        @test steps(build_plankton)
    end

    # nitrogen and oxygen too where no autotroph fixes nitrogen
    @testset "Elements are conserved in a closed column ($name, $FT)" for FT in (Float64, Float32),
        (name, build_plankton, elements) in (("CESM2.1", ManyPhytoZoo, (:carbon, :phosphate, :iron, :silicate)),
                                             ("two by two", grid -> two_by_two(eltype(grid)), (:carbon, :nitrogen, :phosphate, :iron, :silicate, :oxygen)),
                                             ("CESM2.1 with coccolithophores", grid -> ManyPhytoZoo(grid; coccolithophores = true),
                                              (:carbon, :phosphate, :iron, :silicate)))

        grid = RectilinearGrid(architecture, FT; size = (1, 1, 8), extent = (1, 1, 400))
        model = many_phyto_zoo_column(grid; plankton = build_plankton(grid))
        groups = conserved_tracers(model.biogeochemistry.underlying_biogeochemistry)

        initial = map(group -> total(model, group), groups)

        for _ in 1:10
            time_step!(model, 3600)
        end

        for element in elements
            @test total(model, groups[element]) ≈ initial[element] rtol = (FT == Float64 ? 1e-12 : 1e-5)
        end
    end

    @testset "Zero consistency ($zero_consistency)" for zero_consistency in (true, false)
        grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))
        model = many_phyto_zoo_column(grid; plankton = ManyPhytoZoo(; zero_consistency))

        chlorophyll() = first(Array(interior(compute!(Field(OceanBioME.chlorophyll(model.biogeochemistry, model))))))

        @test chlorophyll() ≈ 0.6

        # without silicon the diatoms are absent, from the light as well
        set!(model, diatSi = 0)
        @test (tendency(model, :diatC) == 0) == zero_consistency
        @test chlorophyll() ≈ (zero_consistency ? 0.4 : 0.6)

        # and negative zooplankton are read as none
        set!(model, zooC = 0)
        ungrazed = tendency(model, :spC)
        set!(model, zooC = -0.1)
        @test (tendency(model, :spC) == ungrazed) == zero_consistency
    end

    @testset "Oxygen from the carbon fixed with nitrogen from N₂" begin
        grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))

        oxygen_production(ratio) =
            tendency(many_phyto_zoo_column(grid; oxygen = marbl_oxygen(Float64; nitrogen_fixation_oxygen_carbon_ratio = ratio)), :O₂)

        model = many_phyto_zoo_column(grid)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fixed_carbon = CUDA.@allowscalar dinitrogen_fixation_carbon(1, 1, 1, grid, bgc.plankton, bgc, fields(model),
                                                                     biogeochemical_auxiliary_fields(model.biogeochemistry))

        @test fixed_carbon > 0
        @test oxygen_production(150 / 117) - oxygen_production(138 / 117) ≈ 12 / 117 * fixed_carbon rtol = 1e-8
    end

    @testset "Tendencies are inferred and do not allocate ($name)" for (name, build_plankton, tracers) in
        (("two by two", grid -> two_by_two(), (:diatomSi, :mesoC, :DOP, :Fe)),
         ("CESM2.1 with coccolithophores", grid -> ManyPhytoZoo(grid; coccolithophores = true), (:coccoCaCO₃, :spC, :zooC, :DIC)),
         ("five by two", five_by_two, (:coccoC, :diat2Si, :zoo2C, :Alk)))

        # the tendency function is called directly, which is scalar indexing on a GPU
        grid = RectilinearGrid(CPU(); size = (1, 1, 1), extent = (1, 1, 10))
        model = many_phyto_zoo_column(grid; plankton = build_plankton(grid))
        bgc = model.biogeochemistry.underlying_biogeochemistry
        model_fields = fields(model)
        auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

        allocations(tracer) = @allocated bgc(1, 1, 1, grid, tracer, model.clock, model_fields, auxiliary_fields)

        for name in tracers
            @test @inferred(bgc(1, 1, 1, grid, Val(name), model.clock, model_fields, auxiliary_fields)) isa Float64
            @test allocations(Val(name)) == 0
        end
    end

    @testset "A calcifier needs calcium carbonate" begin
        grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))

        @test_throws ArgumentError many_phyto_zoo_column(grid; inorganic_carbon = CarbonateSystem())

        # and one which leaves the split of what sinks to the plankton
        @test_throws ArgumentError many_phyto_zoo_column(grid; inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true))

        without_calcifier = ManyPhytoZoo(; autotrophs = (; diat = diatoms()), zooplankton = (; zoo = Heterotroph(grazing = (Grazing(prey = :diat), ))))
        @test many_phyto_zoo_column(grid; plankton = without_calcifier, inorganic_carbon = CarbonateSystem()) isa NonhydrostaticModel
    end

    @testset "Prey are members, and the particulate iron sinks" begin
        grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))

        @test_throws ArgumentError ManyPhytoZoo(; zooplankton = (; zoo = Heterotroph(grazing = (Grazing(prey = :spp), ))))

        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients = Nutrients(NitrateAmmonia(), OceanBioME.PO₄, OceanBioME.SimpleIron(), OceanBioME.Si),
                                                             plankton = ManyPhytoZoo())
    end

    @testset "Unsupported nutrients and detritus" begin
        grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))

        iron = SimpleIron(scavenging = 0, sinking = ImplicitSinking(grid, (; PFe = 100)))
        detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true)
        inorganic_carbon = ImplicitCalciumCarbonate(grid; particulate_fraction = nothing, store_flux = true)
        light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid))

        build(nutrients, detritus) = NutrientsPlanktonDetritus(grid; nutrients, plankton = ManyPhytoZoo(), detritus, inorganic_carbon,
                                                               oxygen = marbl_oxygen(Float64), light_attenuation)

        # a single nitrogen nutrient
        @test_throws ArgumentError build(Nutrients(OceanBioME.N, OceanBioME.PO₄, iron, OceanBioME.Si), detritus)

        # a silicifier without silicate
        @test_throws ArgumentError build(Nutrients(NitrateAmmonia(), OceanBioME.PO₄, iron, nothing), detritus)

        # a detritus without dissolved organic phosphorus
        @test_throws ArgumentError build(Nutrients(NitrateAmmonia(), OceanBioME.PO₄, iron, OceanBioME.Si), Detritus(grid))
    end

    @testset "Coccolithophores" begin
        grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))

        plankton = ManyPhytoZoo(grid; coccolithophores = true)

        @test required_biogeochemical_tracers(plankton) ==
            (:spC, :spChl, :spP, :spFe, :diatC, :diatChl, :diatP, :diatFe, :diatSi, :diazC, :diazChl, :diazP, :diazFe,
             :coccoC, :coccoChl, :coccoP, :coccoFe, :coccoCaCO₃, :zooC)

        @test_throws ArgumentError ManyPhytoZoo(; coccolithophores = true)

        # the carbon dioxide needs the `DIC` and `Alk`
        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; plankton)
        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; plankton, inorganic_carbon = ImplicitCalciumCarbonate(grid; replicates = 2, particulate_fraction = nothing))

        # without a member which depends on the carbon dioxide there is no carbon dioxide
        @test isnothing(ManyPhytoZoo(grid).carbon_dioxide)
        @test isbits(ManyPhytoZoo(grid))

        # MARBL's `compute_autotroph_calcification` and `compute_temperature_functional_form`
        c = coccolithophores().calcification
        photosynthesis, T, CO₂, VPO₄ = 2e-6, 18.0, 12.0, 0.3

        picpoc = min(1, max(0, 0.0001 * T^3))
        picpoc = max(0, -0.0136 * CO₂ + picpoc + 0.21)
        picpoc = max(0, -0.48 * VPO₄ + picpoc + 0.48)

        @test calcification(c, photosynthesis, 0.5, T, 1.0, CO₂, VPO₄) ≈ picpoc * photosynthesis

        model = many_phyto_zoo_column(grid; plankton)
        set!(model, T = T)

        @test CUDA.@allowscalar(member_temperature_limitation(coccolithophores().temperature_dependence, 1, 1, 1, plankton, fields(model))) ≈
            0.12 * max(0, min(T, 27))^0.4

        # the carbon dioxide is solved for from the state
        @test 0 < CUDA.@allowscalar(model.biogeochemistry.underlying_biogeochemistry.plankton.carbon_dioxide.CO₂[1, 1, 1]) < 100
    end
end

@testset "MARBL preset" begin
    grid = RectilinearGrid(architecture; size = (1, 1, 8), extent = (1, 1, 400))

    @testset "Tracers" begin
        @test required_biogeochemical_tracers(MARBL(grid)) ==
            (:NO₃, :NH₄, :PO₄, :Fe, :Lig, :Si, :spC, :spChl, :spP, :spFe, :spCaCO₃, :diatC, :diatChl, :diatP, :diatFe, :diatSi,
             :diazC, :diazChl, :diazP, :diazFe, :zooC, :T, :DOC, :DON, :DOP, :rDOC, :rDON, :rDOP, :DIC, :Alk, :O₂)

        with_coccolithophores = required_biogeochemical_tracers(MARBL(grid; coccolithophores = true))

        @test all(name -> name in with_coccolithophores, (:coccoC, :coccoChl, :coccoP, :coccoFe, :coccoCaCO₃, :S))
        @test !(:spCaCO₃ in with_coccolithophores)
    end

    @testset "With burial ($FT)" for FT in (Float64, Float32)
        grid = RectilinearGrid(architecture, FT; size = (1, 1, 8), extent = (1, 1, 400))
        biogeochemistry = MARBL(grid)
        bgc = biogeochemistry.underlying_biogeochemistry

        @test biogeochemistry.sediment isa BurialSediment
        @test bgc.detritus.sinking.open_bottom

        # the sediment takes the salinity from the model
        model = NonhydrostaticModel(grid; biogeochemistry, tracers = :S)
        set_state!(model, bgc.plankton)
        set!(model, Lig = 1e-3, S = 35)

        initial_carbon = total(model, conserved_tracers(bgc).carbon)

        for _ in 1:10
            time_step!(model, 3600)
        end

        @test all(tracer -> all(isfinite, Array(interior(tracer))), model.tracers)
        @test total(model, conserved_tracers(bgc).carbon) < initial_carbon
    end

    @testset "Elements are conserved without a sediment ($name, $FT)" for FT in (Float64, Float32),
        (name, coccolithophores) in (("CESM2.1", false), ("CESM2.1 with coccolithophores", true))

        grid = RectilinearGrid(architecture, FT; size = (1, 1, 8), extent = (1, 1, 400))
        biogeochemistry = MARBL(grid; coccolithophores, sediment = nothing, dust_deposition = 1e-9)
        bgc = biogeochemistry.underlying_biogeochemistry

        model = NonhydrostaticModel(grid; biogeochemistry)
        set_state!(model, bgc.plankton)
        set!(model, Lig = 1e-3)

        groups = conserved_tracers(bgc)
        initial = map(group -> total(model, group), groups)

        for _ in 1:10
            time_step!(model, 3600)
        end

        for element in (:carbon, :phosphate, :iron, :silicate)
            @test total(model, groups[element]) ≈ initial[element] rtol = (FT == Float64 ? 1e-12 : 1e-5)
        end
    end
end
