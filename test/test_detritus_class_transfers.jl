include("dependencies_for_runtests.jl")

using Oceananigans.Architectures: on_architecture
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields, biogeochemical_drift_velocity
using Oceananigans.Grids: znode, Center, Face
using OceanBioME: conserved_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: class_transfer_rate, class_remineralisation_rate,
                                                                      particulate_iron_remineralisation

const nemo_aggregation_unit = 1e-6 / day # (mol C/L)⁻¹ day⁻¹ in (mmol C/m³)⁻¹ s⁻¹

# NEMO 4.2 `p4zagg.F90` (PISCES standard), with 0.3 of the DOC able to aggregate
pisces_aggregation(FT = Float64) =
    (AggregationTerm(FT; source = :DOC, partner = :DOC, destination = :POC,
                                shear_coefficient = 0.3^2 * 12.0 * nemo_aggregation_unit, constant_coefficient = 0.3^2 * 127.8 * nemo_aggregation_unit),
                AggregationTerm(FT; source = :DOC, partner = :POC, destination = :POC,
                                shear_coefficient = 0.3 * 9.05 * nemo_aggregation_unit, constant_coefficient = 0.3 * (2.49 + 725.7) * nemo_aggregation_unit),
                AggregationTerm(FT; source = :DOC, partner = :GOC, destination = :GOC,
                                shear_coefficient = 0.3 * 1.94 * nemo_aggregation_unit, constant_coefficient = 0.3 * 1.37 * nemo_aggregation_unit),
                AggregationTerm(FT; source = :POC, partner = :POC, destination = :GOC,
                                shear_coefficient = 12.5 * nemo_aggregation_unit, constant_coefficient = 8.63 * nemo_aggregation_unit),
                AggregationTerm(FT; source = :POC, partner = :GOC, destination = :GOC,
                                shear_coefficient = 169.7 * nemo_aggregation_unit, constant_coefficient = 132.8 * nemo_aggregation_unit))

# the tendencies of `p4z_agg` (`p4zagg.F90`, lines 75-112) per day for concentrations in mol C/L
function nemo_aggregation(DOC, POC, GOC, xdiss)
    zfact = xdiss

    zagg = 12.5 * zfact * POC * POC + 169.7 * zfact * POC * GOC + 8.63 * POC * POC + 132.8 * POC * GOC

    ztrdoc = 0.3 * DOC
    zaggdoc = ((12.0 * ztrdoc + 9.05 * POC) * zfact + 2.49 * POC) * ztrdoc
    zaggdoc2 = (1.94 * zfact + 1.37) * GOC * ztrdoc
    zaggdoc3 = (127.8 * ztrdoc + 725.7 * POC) * ztrdoc

    return (DOC = - zaggdoc - zaggdoc2 - zaggdoc3, POC = - zagg + zaggdoc + zaggdoc3, GOC = zagg + zaggdoc2)
end

# NEMO's `xdiss` (`p4zbio.F90`, line 76) for a mixed layer 50 m deep
@inline mixed_layer_shear(i, j, k, grid, bgc, fields, auxiliary_fields) =
    ifelse(-znode(i, j, k, grid, Center(), Center(), Face()) > 50, 0.01, 1.0)

@inline goc_remineralisation_rate(i, j, k, grid, bgc, fields, auxiliary_fields) =
    0.035 / day * exp(0.0631 * @inbounds(fields.T[i, j, k]))

const solgoc = 0.04 / 2.56 / (1 - 50^(-0.04))

@inline goc_shrinking_rate(i, j, k, grid, bgc, fields, auxiliary_fields) =
    solgoc * goc_remineralisation_rate(i, j, k, grid, bgc, fields, auxiliary_fields)

@inline temperature_sinking_speed(i, j, k, grid, bgc, fields, auxiliary_fields) = (1 + @inbounds(fields.T[i, j, k])) / day

function carbon_model(grid; tracers = (), detritus_kwargs...)
    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); detritus_kwargs...)

    biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(), nutrients = Nutrients(; nitrogen = OceanBioME.N), detritus)

    return NonhydrostaticModel(grid; biogeochemistry, tracers, advection = nothing)
end

class_tendency(model, name, k) =
    model.biogeochemistry.underlying_biogeochemistry(1, 1, k, model.grid, Val(name), model.clock, model.tracers,
                                                    biogeochemical_auxiliary_fields(model.biogeochemistry))

@testset "Detritus class transfers" begin
    grid = RectilinearGrid(architecture; size = (1, 1, 4), extent = (1, 1, 200))

    @testset "PISCES aggregation" begin
        model = carbon_model(grid; dissolved_remineralisation_rate = 0, particulate_remineralisation_rate = (0, 0),
                             class_transfers = ClassTransfers(pisces_aggregation()...; shear = mixed_layer_shear))

        concentrations = (DOC = 60, POC = 4, GOC = 1) # mmol C/m³
        set!(model; concentrations...)

        CUDA.@allowscalar for k in 1:size(grid, 3)
            xdiss = -znode(1, 1, k, grid, Center(), Center(), Face()) > 50 ? 0.01 : 1
            expected = nemo_aggregation((1e-6 .* values(concentrations))..., xdiss)

            transfers = map(name -> class_tendency(model, name, k), (:DOC, :POC, :GOC))

            # the mass leaving one class arrives in another
            @test abs(sum(transfers)) < 1e-12 * maximum(abs, transfers)

            for (transfer, nemo) in zip(transfers, expected)
                @test transfer ≈ 1e6 / day * nemo rtol = 1e-12
            end
        end
    end

    @testset "Conservation" begin
        model = carbon_model(grid; tracers = (:T,),
                             particulate_remineralisation_rate = (0, goc_remineralisation_rate),
                             class_transfers = ClassTransfers(pisces_aggregation()...,
                                                              Fragmentation(source = :GOC, destination = :POC, rate = goc_shrinking_rate);
                                                              shear = mixed_layer_shear))

        set!(model, DOC = 60, POC = 4, GOC = 1, N = 2, T = 10)

        total_mass(model) = sum(name -> sum(on_architecture(CPU(), interior(model.tracers[name]))), (:N, :DOC, :POC, :GOC))

        initial_total = total_mass(model)

        for _ in 1:10
            time_step!(model, day)
        end

        @test total_mass(model) ≈ initial_total rtol = 1e-12
    end

    @testset "Implicit sinking" begin
        @test_throws ArgumentError DissolvedParticulate(grid, :DOC, (:POC, :GOC); implicit_sinking = true,
                                                        class_transfers = ClassTransfers(pisces_aggregation()...))
    end

    @testset "show" begin
        detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                        class_transfers = ClassTransfers(pisces_aggregation()...,
                                                                         Fragmentation(source = :GOC, destination = :POC, rate = 1e-7)))

        @test occursin("├── ClassTransfers with shear 1\n│   ├── DOC + DOC → POC", sprint(show, detritus))
        @test occursin("│   └── GOC → POC: 1.0e-7 GOC", sprint(show, detritus))
    end

    @testset "Remineralisation rates which are fields or functions" begin
        rate_field = CenterField(grid)
        set!(rate_field, 1e-6)

        @inline constant_rate(i, j, k, grid, bgc, fields, auxiliary_fields) = 1e-6

        models = map(rate -> carbon_model(grid; tracers = (:T,), dissolved_remineralisation_rate = rate, particulate_remineralisation_rate = (rate, rate)),
                     (1e-6, rate_field, constant_rate))

        for model in models
            set!(model, DOC = 60, POC = 4, GOC = 1, N = 2, T = 10)
        end

        CUDA.@allowscalar for name in (:N, :DOC, :POC, :GOC)
            @test class_tendency(models[2], name, 1) == class_tendency(models[1], name, 1)
            @test class_tendency(models[3], name, 1) == class_tendency(models[1], name, 1)
        end

        model = carbon_model(grid; tracers = (:T,), particulate_remineralisation_rate = (0, goc_remineralisation_rate))
        set!(model, DOC = 60, POC = 4, GOC = 1, N = 2, T = 10)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

        CUDA.@allowscalar begin
            @test class_remineralisation_rate(1, 1, 1, grid, bgc.detritus, Val(:GOC), bgc, model.tracers, aux) ≈ 0.035 / day * exp(0.631)
            @test class_tendency(model, :GOC, 1) ≈ - 0.035 / day * exp(0.631) * 1
        end
    end

    @testset "The rates of the classes" begin
        model = carbon_model(grid; tracers = (:T,),
                             particulate_remineralisation_rate = (0, goc_remineralisation_rate),
                             dissolved_remineralisation_rate = 0,
                             dissolved_fraction_of_remineralisation = (1, 1),
                             class_transfers = ClassTransfers(pisces_aggregation()...,
                                                              Fragmentation(source = :GOC, destination = :POC, rate = goc_shrinking_rate);
                                                              shear = mixed_layer_shear))

        set!(model, DOC = 60, POC = 4, GOC = 1, N = 2, T = 10)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)
        detritus = bgc.detritus

        rate(source, destination) = class_transfer_rate(1, 1, 1, grid, detritus, Val(source), Val(destination), bgc, model.tracers, aux)

        CUDA.@allowscalar begin
            r = class_remineralisation_rate(1, 1, 1, grid, detritus, Val(:GOC), bgc, model.tracers, aux)

            @test rate(:GOC, :POC) ≈ solgoc * r
            @test rate(:POC, :DOC) == 0

            # the GOC gains what the DOC and POC lose to it, and loses what it remineralises and shrinks to POC
            @test class_tendency(model, :GOC, 1) ≈ rate(:DOC, :GOC) * 60 + rate(:POC, :GOC) * 4 - (r + rate(:GOC, :POC)) * 1
        end
    end

    @testset "Sinking speeds computed every time step" begin
        model = carbon_model(grid; tracers = (:T,), sinking_speeds = (2 / day, temperature_sinking_speed), open_bottom = false)

        sinking_velocity = model.biogeochemistry.underlying_biogeochemistry.detritus.sinking.sinking_speeds.GOC.w

        for temperature in (10, 20)
            set!(model, T = (x, y, z) -> temperature - z / 100)
            time_step!(model, 1)

            T = vec(on_architecture(CPU(), interior(model.tracers.T)))
            w = vec(on_architecture(CPU(), interior(sinking_velocity)))

            @test w[1:end-1] ≈ - (1 .+ T) ./ day
            @test w[end] == 0
        end
    end

    @testset "Float32" begin
        grid = RectilinearGrid(architecture, Float32; size = (1, 1, 4), extent = (1, 1, 200))

        model = carbon_model(grid; class_transfers = ClassTransfers(pisces_aggregation(Float32)...,
                                                              Fragmentation(Float32; source = :GOC, destination = :POC, rate = 1e-7);
                                                              shear = mixed_layer_shear))

        set!(model, DOC = 60, POC = 4, GOC = 1, N = 2)
        time_step!(model, 1)

        @test eltype(model.tracers.GOC) == Float32
        @test all(isfinite, on_architecture(CPU(), interior(model.tracers.GOC)))
    end

    @testset "Particulate iron and biogenic silica" begin
        grid = RectilinearGrid(architecture; size = (1, 1, 4), extent = (1, 1, 200))
        fragmentation = 1e-7

        detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); particulate_remineralisation_rate = (2e-7, 5e-8),
                                        class_transfers = ClassTransfers(pisces_aggregation()...,
                                                                         Fragmentation(source = :GOC, destination = :POC, rate = fragmentation);
                                                                         shear = mixed_layer_shear),
                                        particulate_iron = (POC = :sPFe, GOC = :bPFe),
                                        biogenic_silica = (GOC = :PSi,))

        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(), detritus,
                                                          nutrients = Nutrients(; nitrogen = OceanBioME.N, iron = OceanBioME.Fe, silicate = OceanBioME.Si))

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)

        @test (:sPFe, :bPFe, :PSi) ⊆ keys(model.tracers)

        set!(model, DOC = 60, POC = 4, GOC = 1, N = 2, Fe = 1e-3, sPFe = 2e-5, bPFe = 4e-6, PSi = 0.05)

        npd = model.biogeochemistry.underlying_biogeochemistry
        transfer(source, destination, k) =
            class_transfer_rate(1, 1, k, grid, npd.detritus, Val(source), Val(destination), npd, model.tracers, model.tracers)

        CUDA.@allowscalar for k in 1:size(grid, 3)
            # the iron sinks with, remineralises at the rate of and moves between the classes at the rates of the organic matter
            @test transfer(:GOC, :POC, k) == fragmentation
            @test class_tendency(model, :sPFe, k) ≈ -2e-7 * 2e-5 + fragmentation * 4e-6 - transfer(:POC, :GOC, k) * 2e-5 rtol = 1e-12
            @test class_tendency(model, :bPFe, k) ≈ -5e-8 * 4e-6 - fragmentation * 4e-6 + transfer(:POC, :GOC, k) * 2e-5 rtol = 1e-12
            @test particulate_iron_remineralisation(1, 1, k, grid, npd.detritus, npd, model.tracers, model.tracers) ≈ 2e-7 * 2e-5 + 5e-8 * 4e-6 rtol = 1e-12
            @test class_tendency(model, :PSi, k) == 0
        end

        @test (:sPFe, :bPFe) ⊆ keys(conserved_tracers(model.biogeochemistry).iron)
        @test :PSi in keys(conserved_tracers(model.biogeochemistry).silicate)

        bgc = model.biogeochemistry
        @test biogeochemical_drift_velocity(bgc, Val(:sPFe)) === biogeochemical_drift_velocity(bgc, Val(:POC))
        @test biogeochemical_drift_velocity(bgc, Val(:bPFe)) === biogeochemical_drift_velocity(bgc, Val(:GOC))
        @test biogeochemical_drift_velocity(bgc, Val(:PSi)) === biogeochemical_drift_velocity(bgc, Val(:GOC))

        @test occursin("├── Particulate iron : sPFe in POC, bPFe in GOC\n├── Biogenic silica : PSi in GOC", sprint(show, detritus))
    end
end
