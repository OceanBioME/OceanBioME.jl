include("dependencies_for_runtests.jl")

using Oceananigans.Architectures: on_architecture
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: dissolved_iron_losses

const PISCES_STATE = (nanoC = 1, nanoChl = 0.2, nanoFe = 2e-5, diatC = 0.5, diatChl = 0.1, diatFe = 1e-5, diatSi = 0.08,
                      microzooC = 0.4, mesozooC = 0.3, DOC = 5, POC = 1, GOC = 0.5, sPFe = 5e-6, bPFe = 3e-6, PSi = 0.05,
                      NO₃ = 10, NH₄ = 0.1, PO₄ = 0.6, Fe = 5e-4, Si = 8, DIC = 2100, Alk = 2350, CaCO₃ = 0.1, O₂ = 200,
                      T = 15, S = 35)

function pisces_model(grid; kwargs...)
    biogeochemistry = PISCES(grid; latitude = 30, surface_PAR = 100, kwargs...)

    model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), buoyancy = SeawaterBuoyancy(eltype(grid)))

    set!(model; PISCES_STATE...)

    return model
end

@testset "PISCES" begin
    grid = RectilinearGrid(architecture; size = 10, z = (-500, 0), topology = (Flat, Flat, Bounded))

    @test required_biogeochemical_tracers(PISCES(grid; latitude = 30)) ==
        (:NO₃, :NH₄, :PO₄, :Fe, :Si, :nanoC, :nanoChl, :nanoFe, :diatC, :diatChl, :diatFe, :diatSi, :microzooC, :mesozooC,
         :DOC, :POC, :GOC, :sPFe, :bPFe, :PSi, :DIC, :Alk, :CaCO₃, :O₂)

    @testset "One mixed layer, euphotic depth and day length, shared" begin
        bgc = PISCES(grid; latitude = 30).underlying_biogeochemistry
        plankton, detritus = bgc.plankton, bgc.detritus

        @test detritus.dissolved_remineralisation_rate.mixed_layer === plankton.mixed_layer
        @test detritus.particulate_remineralisation_rate.mixed_layer === plankton.mixed_layer
        @test detritus.silica_dissolution.euphotic_depth === plankton.euphotic_depth
        @test detritus.class_transfers.shear === plankton.mixed_layer
        @test bgc.nutrients.nitrogen.nitrification_light_limit.light === plankton.mixed_layer
        @test bgc.inorganic_carbon.pH === bgc.nutrients.iron.precipitation.pH
        @test bgc.inorganic_carbon.sinking_velocity.w === detritus.sinking.sinking_speeds.GOC.w
        @test PISCES(grid; latitude = 30).sediment isa MetamodelBurialSediment
        @test isnothing(PISCES(grid; latitude = 30, sediment = nothing).sediment)
    end

    @testset "Conservation" begin
        model = pisces_model(grid; sediment = nothing)
        time_step!(model, 1) # the column properties, pH and lability are computed

        fields = merge(model.tracers, model.auxiliary_fields)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        tendency(name, k) = CUDA.@allowscalar model.biogeochemistry(1, 1, k, grid, Val(name), model.clock, fields)
        budget(group, k) = sum(coefficient * tendency(name, k) for (name, coefficient) in pairs(group))
        microzoo, mesozoo = bgc.plankton.zooplankton
        groups = OceanBioME.conserved_tracers(model.biogeochemistry)
        carbon, phosphorus, silicon, iron = groups.carbon, groups.phosphate, groups.silicate, groups.iron

        # the tracers of each group, with their coefficients, where those are not zero
        nonzero(group) = Dict(name => coefficient for (name, coefficient) in pairs(group) if !iszero(coefficient))
        organic(r) = (nanoC = r, diatC = r, microzooC = r, mesozooC = r, DOC = r, POC = r, GOC = r)

        @test nonzero(carbon) == Dict(pairs(merge(organic(1), (DIC = 1, CaCO₃ = 1))))
        @test nonzero(phosphorus) == Dict(pairs(merge(organic(1 / 117), (; PO₄ = 1))))
        @test nonzero(iron) == Dict(pairs((Fe = 1, nanoFe = 1, diatFe = 1, microzooC = microzoo.iron_ratio, mesozooC = mesozoo.iron_ratio,
                                          sPFe = 1, bPFe = 1)))
        @test nonzero(silicon) == Dict(pairs((Si = 1, diatSi = 1, PSi = 1)))

        for k in 1:size(grid, 3)
            scale = sum(name -> abs(tendency(name, k)), (:nanoC, :diatC, :microzooC, :mesozooC, :DOC, :POC, :GOC))

            # carbon, phosphorus and silicon are conserved in every cell
            @test abs(budget(carbon, k)) < 1e-12 * scale
            @test abs(budget(phosphorus, k)) < 1e-12 * scale
            @test abs(budget(silicon, k)) < 1e-12 * scale

            # iron leaves only by the scavenging the particles do not keep and the precipitation, up to the regularisation
            # of the ratio of the iron to the carbon the zooplankton eat
            losses = CUDA.@allowscalar dissolved_iron_losses(1, 1, k, grid, bgc.nutrients.iron, bgc, fields, fields)
            iron_loss = losses.scavenged - 2 * losses.retained + losses.precipitated

            @test abs(budget(iron, k) + iron_loss) < microzoo.ingestion_regularisation + mesozoo.ingestion_regularisation +
                                                            1e-10 * abs(iron_loss)
        end
    end

    @testset "Time stepping" begin
        for FT in (Float32, Float64), sediment in (nothing, :default)
            grid = RectilinearGrid(architecture, FT; size = 10, z = (-500, 0), topology = (Flat, Flat, Bounded))
            model = isnothing(sediment) ? pisces_model(grid; sediment) : pisces_model(grid)

            for _ in 1:3
                time_step!(model, 600)
            end

            @test all(name -> all(isfinite, on_architecture(CPU(), interior(model.tracers[name]))), keys(model.tracers))
        end
    end

    @testset "Dust" begin
        bgc = PISCES(grid; latitude = 30, dust_deposition = 1e-11).underlying_biogeochemistry

        @test bgc.nutrients.iron.scavenging.dust.deposition == 1e-11
        @test bgc.nutrients.iron.scavenging.dust.sinking_speed == 2 / day
        @test isnothing(PISCES(grid; latitude = 30).underlying_biogeochemistry.nutrients.iron.scavenging.dust)

        # a two dimensional field of the deposition gives the same dust at every depth as its value
        deposition = Field{Center, Center, Nothing}(grid)
        set!(deposition, 1e-11)

        dust(deposition) = pisces_model(grid; dust_deposition = deposition).biogeochemistry.underlying_biogeochemistry.nutrients.iron.scavenging.dust

        @test all(CUDA.@allowscalar(dust(deposition)(1, 1, k, grid, nothing, nothing, nothing)) ≈ dust(1e-11)(1, 1, k, grid, nothing, nothing, nothing)
                  for k in 1:size(grid, 3))

        model = pisces_model(grid; dust_deposition = deposition)
        time_step!(model, 600)
        @test all(isfinite, on_architecture(CPU(), interior(model.tracers.Fe)))
    end
end
