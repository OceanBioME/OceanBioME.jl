include("dependencies_for_runtests.jl")

using Oceananigans.Architectures: on_architecture
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.TimeSteppers: update_state!
using OceanBioME: ImplicitNitrogenFixation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: fixed_organic_matter
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: nitrogen_fixation

top_down(field) = reverse(vec(on_architecture(CPU(), interior(field))))

function organic_matter_model(grid; nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_rate = 0),
                                                            phosphate = OceanBioME.PO₄, iron = OceanBioME.Fe),
                              light = 0, detritus_kwargs...)
    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); particulate_remineralisation_rate = (0, 0), detritus_kwargs...)

    biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(), nutrients, detritus,
                                                      light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(light)))

    return NonhydrostaticModel(grid; biogeochemistry, tracers = :T, advection = nothing)
end

@testset "Organic matter remineralisation" begin
    Nz = 8
    grid = RectilinearGrid(architecture; size = (1, 1, Nz), extent = (1, 1, 400))
    depths = reverse(-collect(znodes(grid, Center())))

    @testset "ImplicitBacterialRemineralisation" begin
        zooplankton = CenterField(grid)
        set!(zooplankton, (x, y, z) -> 2 * exp(z / 100))

        remineralisation = ImplicitBacterialRemineralisation(grid; mixed_layer_depth = 60, euphotic_depth = 110, zooplankton)
        model = organic_matter_model(grid; dissolved_remineralisation_rate = remineralisation)

        concentrations = (DOC = 40, NO₃ = 2, NH₄ = 0.05, PO₄ = 0.2, Fe = 2e-4)
        set!(model; concentrations...)
        update_state!(model)

        # PISCES's `zdepbac` (p4zrem.F90:95-106) above and below 110 m
        Z = 2 .* exp.(-depths ./ 100)
        above = depths .< 110
        surface_carbon = 0.6 * Z[findlast(above)]^0.6
        expected_bacteria = ifelse.(above, 0.6 .* Z .^ 0.6, surface_carbon .* (110 ./ depths) .^ 0.683)

        @test top_down(remineralisation.bacterial_carbon) ≈ expected_bacteria rtol = 1e-12

        # PISCES's `xlimbac` (p4zlim.F90:144-159) and `zremikc` (p4zrem.F90:112-114)
        Kₙ, Kₚ, K_Fe, K_C = 3e-7 * 1e6 * 16 / 117, 3e-7 * 1e6 / 117, 3e-5, 417
        (; DOC, NO₃, NH₄, PO₄, Fe) = concentrations
        total = (NO₃ + NH₄) / (Kₙ + NO₃ + NH₄)
        Lₙ = total * (5 * NH₄ / (Kₙ + NH₄) + NO₃ / (Kₙ + NO₃)) / (NO₃ / (Kₙ + NO₃) + 5 * NH₄ / (Kₙ + NH₄))
        L = min(Lₙ, PO₄ / (PO₄ + Kₚ), Fe / (Fe + K_Fe)) * DOC / (K_C + DOC)

        expected_rate = max.(0.4 / day .* L .* expected_bacteria, 2.74e-4 / day)

        @test top_down(model.timestepper.Gⁿ.DOC) ≈ - expected_rate .* DOC rtol = 1e-12

        # without zooplankton the bacteria are absent and the remineralisation is at its least
        remineralisation = ImplicitBacterialRemineralisation(grid)
        model = organic_matter_model(grid; dissolved_remineralisation_rate = remineralisation)
        set!(model; concentrations...)
        update_state!(model)

        @test all(iszero, top_down(remineralisation.bacterial_carbon))
        @test top_down(model.timestepper.Gⁿ.DOC) ≈ fill(- 2.74e-4 / day * DOC, Nz)
    end

    @testset "Organic matter of the fixed nitrogen" begin
        nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_rate = 0, nitrogen_fixation = ImplicitNitrogenFixation()),
                                phosphate = OceanBioME.PO₄, iron = OceanBioME.Fe)

        partitioning = (DOC = 1/3, POC = 2/9, GOC = 1/9)
        model = organic_matter_model(grid; nutrients, light = 100, dissolved_remineralisation_rate = 0, fixed_nitrogen_partitioning = partitioning)

        set!(model, NO₃ = 0.01, NH₄ = 0.001, PO₄ = 0.5, Fe = 1e-3, T = 25)
        update_state!(model)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = Oceananigans.fields(model)
        auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

        fixed = Field(KernelFunctionOperation{Center, Center, Center}(nitrogen_fixation, grid, bgc.nutrients.nitrogen.nitrogen_fixation, fields, auxiliary_fields))
        compute!(fixed)
        fixed = top_down(fixed)

        @test all(fixed .> 0)

        G = model.timestepper.Gⁿ

        # `Abiotic`'s currency is nitrogen
        for (name, fraction) in pairs(partitioning)
            @test top_down(G[name]) ≈ fraction .* fixed rtol = 1e-12
        end

        @test top_down(G.NH₄) ≈ fixed ./ 3 rtol = 1e-12
        @test top_down(G.NH₄) .+ top_down(G.DOC) .+ top_down(G.POC) .+ top_down(G.GOC) ≈ fixed rtol = 1e-12
        @test top_down(G.PO₄) ≈ - 2/3 .* fixed ./ 16 rtol = 1e-12

        # with particulate classes which carry iron, with or without a ratio of their own, the iron the dissolved iron
        # loses is the organic matter's
        for fixed_iron_ratio in (nothing, 30e-6)
            model = organic_matter_model(grid; nutrients, light = 100, dissolved_remineralisation_rate = 0, fixed_nitrogen_partitioning = partitioning,
                                         particulate_iron = (POC = :sPFe, GOC = :bPFe), fixed_iron_ratio)

            set!(model, NO₃ = 0.01, NH₄ = 0.001, PO₄ = 0.5, Fe = 1e-3, sPFe = 1e-5, bPFe = 1e-5, T = 25)
            update_state!(model)

            G = model.timestepper.Gⁿ
            iron = sum(coefficient .* top_down(G[name]) for (name, coefficient) in pairs(OceanBioME.conserved_tracers(model.biogeochemistry).iron))

            @test all(top_down(G.Fe) .< 0)
            @test maximum(abs, iron) < 1e-12 * maximum(abs, top_down(G.Fe))
        end

        # without a partitioning the detritus takes none
        model = organic_matter_model(grid; nutrients, light = 100, dissolved_remineralisation_rate = 0)
        @test CUDA.@allowscalar(fixed_organic_matter(1, 1, 1, grid, model.biogeochemistry.underlying_biogeochemistry.detritus,
                                                     model.biogeochemistry.underlying_biogeochemistry, Oceananigans.fields(model),
                                                     NamedTuple(), Val(:N))) == 0
    end
end
