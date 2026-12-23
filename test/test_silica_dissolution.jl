include("dependencies_for_runtests.jl")

using Oceananigans.Architectures: on_architecture
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields, biogeochemical_drift_velocity
using Oceananigans.Grids: znode, Center
using Oceananigans.TimeSteppers: update_state!
using OceanBioME.Models.NutrientsPlanktonDetritusModels: biogenic_silica_concentration, solid_silicon_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: silica_dissolution_factor

function silicon_test_model(grid; mixed_layer_depth = 50, euphotic_depth = 120)
    FT = eltype(grid)

    light = (PAR₁ = CenterField(grid), PAR₂ = CenterField(grid), PAR₃ = CenterField(grid), PAR = CenterField(grid))
    set!(light.PAR₁, z -> 30 * exp(z / 20))
    set!(light.PAR₂, z -> 20 * exp(z / 10))
    set!(light.PAR₃, z -> 10 * exp(z / 5))
    set!(light.PAR, z -> 30 * exp(z / 20) + 20 * exp(z / 10) + 10 * exp(z / 5))

    plankton = PISCESPlankton(grid; latitude = 31.5, euphotic_depth = 60, day_length = 12hours,
                                    mixed_layer = MixedLayerProperties(grid; depth = 30, averaged_fields = (:PAR₁, :PAR₂, :PAR₃)))

    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); particulate_iron = (POC = :sPFe, GOC = :bPFe), biogenic_silica = (GOC = :PSi,),
                                    silica_dissolution = SilicaDissolution(grid; mixed_layer = mixed_layer_depth, euphotic_depth))

    biogeochemistry = NutrientsPlanktonDetritus(grid; nutrients = Nutrients(NitrateAmmonia{FT}(), OceanBioME.PO₄, SpeciatedIron(grid), OceanBioME.Si),
                                                      plankton, detritus,
                                                      inorganic_carbon = ExplicitCalciumCarbonate(grid; prescribed_saturation = CenterField(grid),
                                                                                                        open_bottom = false))

    model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), auxiliary_fields = light, advection = nothing)

    set!(model, nanoC = 1, nanoChl = 0.2, nanoFe = 2e-5, diatC = 0.5, diatChl = 0.1, diatFe = 1e-5, diatSi = 0.08,
                NO₃ = 1, NH₄ = 0.1, PO₄ = 0.05, Fe = 5e-4, Si = 2, T = 18, S = 35, DIC = 2100, Alk = 2350, DOC = 5, POC = 1,
                GOC = 0.5, microzooC = 0.4, mesozooC = 0.3, sPFe = 5e-6, bPFe = 3e-6, PSi = 0.05, CaCO₃ = 0.1)

    update_state!(model)

    return model
end

silicon_tendency(model, name, k) =
    model.biogeochemistry.underlying_biogeochemistry(1, 1, k, model.grid, Val(name), model.clock, Oceananigans.fields(model),
                                                    biogeochemical_auxiliary_fields(model.biogeochemistry))

@testset "SilicaDissolution" begin
    grid = RectilinearGrid(architecture; size = 8, z = (-400, 0), topology = (Flat, Flat, Bounded))

    @testset "Silicon conservation" begin
        model = silicon_test_model(grid)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = Oceananigans.fields(model)

        CUDA.@allowscalar for k in 1:size(grid, 3)
            total = sum(name -> silicon_tendency(model, name, k), (:Si, :diatSi, :PSi))
            scale = abs(silicon_tendency(model, :Si, k)) + abs(silicon_tendency(model, :PSi, k))

            @test solid_silicon_waste(1, 1, k, grid, bgc.plankton, bgc, fields, fields) > 0
            @test abs(total) < 1e-12 * scale
        end
    end

    @testset "Dissolution against NEMO 4.2's p4zrem.F90" begin
        model = silicon_test_model(grid)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = Oceananigans.fields(model)
        dissolution = bgc.detritus.silica_dissolution
        Nz = size(grid, 3)

        # p4zche.F90:416 in mol/L and p4zrem.F90:207-209, at 18 °C and 2 μmol Si/L
        sio3eq = exp(log(10) * (6.44 - 968 / (18 + 273.15))) * 1e-6
        zsatur = max(eps() / 2, (sio3eq - 2e-6) / (sio3eq + eps() / 2))
        znusil = 0.225 * (1 + 18 / 15) * zsatur + 0.775 * (1 + 18 / 400)^37 * zsatur^9.25

        CUDA.@allowscalar @test silica_dissolution_factor(1, 1, Nz, grid, dissolution, bgc, fields, fields) ≈ znusil rtol = 1e-12

        # p4zrem.F90:203-226: the labile fraction is 0.5 above the depth 120 m, and below the labile and refractory
        # silica dissolve at their rates as the large particles sink, at 200 m/day by default
        w = 200 / day
        rate(f) = (0.03 * f + 0.003 * (1 - f)) / day * znusil
        zfacsib = 0.5 / (1 - 0.5)
        computed = on_architecture(CPU(), interior(dissolution.rate))[1, 1, :]

        for k in Nz:-1:1
            depth = -znode(1, 1, k, grid, Center(), Center(), Center())

            if depth >= 120
                zfactdep = exp(-0.5 * (0.03 - 0.003) / day * znusil * 50 / w)
                zfacsib *= zfactdep
                zfacsi = zfacsib / (1 + zfacsib)
                zfacsib *= zfactdep
            else
                zfacsi = 0.5
            end

            @test computed[k] ≈ rate(zfacsi) rtol = 1e-12

            CUDA.@allowscalar @test silicon_tendency(model, :PSi, k) - solid_silicon_waste(1, 1, k, grid, bgc.plankton, bgc, fields, fields) ≈
                                    -computed[k] * 0.05 rtol = 1e-12
        end

        CUDA.@allowscalar @test biogenic_silica_concentration(1, 1, Nz, grid, bgc.detritus, bgc, fields, fields) == 0.05
    end

    @testset "Sinking with the carrying class" begin
        bgc = silicon_test_model(grid).biogeochemistry

        @test biogeochemical_drift_velocity(bgc, Val(:PSi)) === biogeochemical_drift_velocity(bgc, Val(:GOC))
        @test isnothing(biogeochemical_drift_velocity(bgc, Val(:Si)))
    end

    @testset "Time stepping" begin
        for FT in (Float32, Float64)
            grid = RectilinearGrid(architecture, FT; size = 4, z = (-200, 0), topology = (Flat, Flat, Bounded))
            model = silicon_test_model(grid)
            time_step!(model, 600)

            @test all(isfinite, on_architecture(CPU(), interior(model.tracers.PSi)))
        end
    end

    @testset "show" begin
        @test occursin("├── Biogenic silica : PSi in GOC\n├── Silica dissolution : SilicaDissolution\n",
                       sprint(show, silicon_test_model(grid).biogeochemistry.underlying_biogeochemistry.detritus))
    end
end
