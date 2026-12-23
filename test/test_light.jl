include("dependencies_for_runtests.jl")

using CUDA: @allowscalar
using NCDatasets: NCDataset

using OceanBioME: TwoBandPhotosyntheticallyActiveRadiation,
                  PrescribedAttenuationPAR,
                  PARFromShortwave,
                  SingleBandPhotosyntheticallyActiveRadiation,
                  SubcolumnPAR,
                  LOBSTER, NPZD, ImplicitBiology

using Oceananigans.Architectures: on_architecture
using Oceananigans.Biogeochemistry: update_biogeochemical_state!,
                                    required_biogeochemical_tracers,
                                    biogeochemical_auxiliary_fields
using Oceananigans.Fields: ZFaceField
using Oceananigans.Grids: znode

using OceanBioME.Light: compute_euphotic_depth!, subcolumn_average, subcolumn_light

Pᵢ(x,y,z) = 2.5 + z

function test_two_band(grid, model_type, surface_PAR, discrete_form, parameters = nothing; test_interface = false)
    interface_field = test_interface ? ZFaceField(grid) : nothing

    biogeochemistry = NPZD(grid;
                           light_attenuation =
                               TwoBandPhotosyntheticallyActiveRadiation(grid, surface_PAR;
                                                                        discrete_form,
                                                                        parameters,
                                                                        interface_field))

    model = model_type(grid;
                       biogeochemistry,
                       tracers = unique((required_biogeochemical_tracers(biogeochemistry)..., :T, :S))) # because hydrostatic free surface will request T and S and some BGC models will too

    set!(model, P = Pᵢ)

    PAR_model = model.biogeochemistry.light_attenuation

    kʳ = PAR_model.water_red_attenuation
    kᵇ = PAR_model.water_blue_attenuation
    χʳ = PAR_model.chlorophyll_red_attenuation
    χᵇ = PAR_model.chlorophyll_blue_attenuation
    eʳ = PAR_model.chlorophyll_red_exponent
    eᵇ = PAR_model.chlorophyll_blue_exponent
    r = PAR_model.pigment_ratio
    Rᶜₚ = biogeochemistry.underlying_biogeochemistry.plankton.chlorophyll_ratio

    results_PAR = Array(interior(biogeochemical_auxiliary_fields(biogeochemistry).PAR))[1, 1, 1:2]

    attenuationʳ(P) = kʳ + χʳ * (Rᶜₚ * P / r) ^ eʳ
    attenuationᵇ(P) = kᵇ + χᵇ * (Rᶜₚ * P / r) ^ eᵇ

    Δz = 1.0
    PAR⁰ = 100.0

    tʳ, tᵇ = 1.0, 1.0

    Aʳ = exp(-Δz * attenuationʳ(2.0))
    Aᵇ = exp(-Δz * attenuationᵇ(2.0))

    PAR2 = PAR⁰ * (0.5 * tʳ * (1 - Aʳ) / (-log(Aʳ)) + 0.5 * tᵇ * (1 - Aᵇ) / (-log(Aᵇ)))
    PARi_face2 = PAR⁰ * (0.5 * tʳ * Aʳ + 0.5 * tᵇ * Aᵇ)

    tʳ, tᵇ = tʳ * Aʳ, tᵇ * Aᵇ

    Aʳ = exp(-Δz * attenuationʳ(1.0))
    Aᵇ = exp(-Δz * attenuationᵇ(1.0))

    PAR1 = PAR⁰ * (0.5 * tʳ * (1 - Aʳ) / (-log(Aʳ)) + 0.5 * tᵇ * (1 - Aᵇ) / (-log(Aᵇ)))
    PARi_face1 = PAR⁰ * (0.5 * tʳ * Aʳ + 0.5 * tᵇ * Aᵇ)

    expected_PAR = [PAR1, PAR2]

    @test all(results_PAR .≈ expected_PAR)

    if test_interface
        expected_PAR_interface = [PARi_face1, PARi_face2, PAR⁰]

        results_PAR_interface = Array(interior(biogeochemical_auxiliary_fields(biogeochemistry).PAR_interface))[1, 1, 1:3]

        @test all(results_PAR_interface .≈ expected_PAR_interface)
    end

    return nothing
end

function test_prescribed_attenuation(grid, model_type,
                                     surface_PAR, surface_discrete_form,
                                     attenuation, attenuation_discrete_form,
                                     surface_parameters = nothing,
                                     attenuation_parameters = nothing;
                                     test_interface = false)

    interface_field = test_interface ? ZFaceField(grid) : nothing

    light_attenuation = PrescribedAttenuationPAR(grid, surface_PAR;
                                                 surface_discrete_form,
                                                 surface_parameters,
                                                 attenuation,
                                                 attenuation_discrete_form,
                                                 attenuation_parameters,
                                                 interface_field)
                                                 
    biogeochemistry = ImplicitBiology(grid; light_attenuation)

    model = model_type(grid;
                       biogeochemistry,
                       tracers = unique((required_biogeochemical_tracers(biogeochemistry)..., :T, :S))) # because hydrostatic free surface will request T and S and some BGC models will too

    results_PAR = Array(interior(biogeochemical_auxiliary_fields(biogeochemistry).PAR))[1, 1, 1:2]

    K = 0.1
    Δz = 1.0
    PAR⁰ = 100.0

    e = exp(-K * Δz)

    PARi_face2 = PAR⁰ * e
    PAR2 = PAR⁰ * (1 - e) / (K * Δz)

    PARi_face1 = PARi_face2 * e
    PAR1 = PARi_face2 * (1 - e) / (K * Δz)

    expected_PAR = [PAR1, PAR2]

    @test all(results_PAR .≈ expected_PAR)

    if test_interface
        expected_PAR_interface = [PARi_face1, PARi_face2, PAR⁰]

        results_PAR_interface = Array(interior(biogeochemical_auxiliary_fields(biogeochemistry).PAR_interface))[1, 1, 1:3]

        @test all(results_PAR_interface .≈ expected_PAR_interface)
    end

    return nothing
end

function test_multi_band(grid, model_type, surface_PAR, discrete_form, parameters = nothing)
    light_attenuation = MultiBandPhotosyntheticallyActiveRadiation(grid,surface_PAR;
                                                                   bands = ((1, 2), ),
                                                                   base_bands = [1, 2],
                                                                   base_water_attenuation_coefficient = [0.01, 0.01],
                                                                   base_chlorophyll_exponent = [2, 2],
                                                                   base_chlorophyll_attenuation_coefficient = [0.1, 0.1],
                                                                   discrete_form, parameters)

    biogeochemistry = NPZD(grid; light_attenuation)

    model = model_type(grid;
                       biogeochemistry,
                       buoyancy = nothing,
                       tracers = nothing)

    set!(model, P = 2/1.31) # this will cause tests to fail for models with different chlorophyll ratios

    expected_PAR = on_architecture(CPU(), 100 .* exp.(znodes(grid, Center()) * (0.01 + 0.1 * 2 ^ 2)))

    @test (@allowscalar all(interior(on_architecture(CPU(), light_attenuation.fields[1]), 1, 1, :) .≈ expected_PAR))

    light_attenuation = MultiBandPhotosyntheticallyActiveRadiation(grid, surface_PAR;
                                                                   bands = ((1, 2), (8, 9)),
                                                                   base_bands = [1, 2, 8, 9],
                                                                   base_water_attenuation_coefficient = [0.01, 0.01, 0.02, 0.02],
                                                                   base_chlorophyll_exponent = [2, 2, 1.5, 1.5],
                                                                   base_chlorophyll_attenuation_coefficient = [0.1, 0.1, 0.2, 0.2],
                                                                   discrete_form, parameters)

    biogeochemistry = NPZD(grid; light_attenuation)

    model = model_type(grid;
                       biogeochemistry,
                       buoyancy = nothing,
                       tracers = nothing)

    set!(model, P = 2/1.31) # this will cause tests to fail for models with different chlorophyll ratios (e.g. PISCES)

    expected_PAR1 = on_architecture(CPU(), 100 .* exp.(znodes(grid, Center()) * (0.01 + 0.1 * 2 ^ 2)) / 2)
    expected_PAR2 = on_architecture(CPU(), 100 .* exp.(znodes(grid, Center()) * (0.02 + 0.2 * 2 ^ 1.5)) / 2)

    PAR, PAR₁, PAR₂ = map(v-> on_architecture(CPU(), v), values(biogeochemical_auxiliary_fields(light_attenuation)))

    # not sure why I've had to reduce the tolerances here
    @test all(isapprox.(interior(PAR₁, 1, 1, :), expected_PAR1, atol=1e-4))
    @test all(isapprox.(interior(PAR₂, 1, 1, :), expected_PAR2, atol=1e-4))
    @test all(isapprox.(PAR[1, 1, 1:grid.Nz], expected_PAR1 .+ expected_PAR2, atol=1e-3)) # binary operation so we can't `interior` it

    # check all the models work as expected
    @test isnothing(time_step!(model, 1))

    return nothing
end

@inline discrete_surface_PAR(i, j, grid, clock, fields) = 100
@inline continuous_surface_PAR(x, y, t, l0) = l0
field_surface_PAR = Oceananigans.Fields.ConstantField(100)

@testset "Light attenuaiton model" begin
    for model in (NonhydrostaticModel, HydrostaticFreeSurfaceModel),
        grid in (RectilinearGrid(architecture; size = (2, 2, 2), extent = (2, 2, 2)),
                 LatitudeLongitudeGrid(architecture; size = (5, 5, 2), longitude = (-180, 180), latitude = (-85, 85), z = (-2, 0)))

        if !((model == NonhydrostaticModel) && ((grid isa LatitudeLongitudeGrid) | (grid isa OrthogonalSphericalShellGrid)))
            @info "Testing light with in $model on $grid..."
            test_two_band(grid, model, field_surface_PAR, false)
            test_two_band(grid, model, field_surface_PAR, false; test_interface = true)
            test_multi_band(grid, model, field_surface_PAR, false)
            test_prescribed_attenuation(grid, model, field_surface_PAR, false, 0.1, false)
            test_prescribed_attenuation(grid, model, field_surface_PAR, false, 0.1, false; test_interface = true)
        end
    end

    grid = RectilinearGrid(architecture; size = (2, 2, 2), extent = (2, 2, 2))

    for surface_PAR in (discrete_surface_PAR, field_surface_PAR)
        discrete_form = surface_PAR == discrete_surface_PAR

        test_two_band(  grid, NonhydrostaticModel, surface_PAR, discrete_form)
        test_multi_band(grid, NonhydrostaticModel, surface_PAR, discrete_form)
        test_prescribed_attenuation(grid, NonhydrostaticModel, surface_PAR, discrete_form, 0.1, false)
    end

    test_two_band(  grid, NonhydrostaticModel, continuous_surface_PAR, false, 100)
    test_multi_band(grid, NonhydrostaticModel, continuous_surface_PAR, false, 100)
    test_prescribed_attenuation(grid, NonhydrostaticModel, continuous_surface_PAR, false, 0.1, false, 100)

    test_prescribed_attenuation(grid, NonhydrostaticModel, continuous_surface_PAR, false, (x, y, z, t, a0) -> a0, false, 100, 0.1) # continuous attenuation with parameters
    test_prescribed_attenuation(grid, NonhydrostaticModel, continuous_surface_PAR, false, (args...) -> 0.1, true, 100) # discrete attenuation
end

@testset "PARFromShortwave" begin
    grid = RectilinearGrid(architecture; size = (2, 2, 2), extent = (2, 2, 2))

    fₚₐᵣ = 0.43
    shortwave = Oceananigans.Fields.ConstantField(100 / fₚₐᵣ)

    surface_PAR = PARFromShortwave(shortwave)

    @test surface_PAR.photosynthetic_fraction_of_shortwave == fₚₐᵣ

    adapted = on_architecture(architecture, surface_PAR)

    @test adapted.photosynthetic_fraction_of_shortwave == fₚₐᵣ

    for model in (NonhydrostaticModel, HydrostaticFreeSurfaceModel)
        test_prescribed_attenuation(grid, model, surface_PAR, false, 0.1, false)
        test_two_band(grid, model, surface_PAR, false)
    end

    # a quarter of the shortwave through half open water gives the same light as half of it with no ice
    quarter_fraction = Field{Center, Center, Nothing}(grid)
    set!(quarter_fraction, fₚₐᵣ / 4)

    for half_PAR in (PARFromShortwave(shortwave; photosynthetic_fraction_of_shortwave = fₚₐᵣ / 2),
                     PARFromShortwave(shortwave; photosynthetic_fraction_of_shortwave = quarter_fraction, sea_ice_concentration = 0.5))

        light_attenuation = PrescribedAttenuationPAR(grid, half_PAR; attenuation = 0.1)

        biogeochemistry = ImplicitBiology(grid; light_attenuation)

        model = HydrostaticFreeSurfaceModel(grid;
                                            biogeochemistry,
                                            tracers = unique((required_biogeochemical_tracers(biogeochemistry)..., :T, :S)))

        K, Δz, PAR⁰ = 0.1, 1.0, 50.0

        e = exp(-K * Δz)

        expected_PAR = [PAR⁰ * e * (1 - e) / (K * Δz), PAR⁰ * (1 - e) / (K * Δz)]

        results_PAR = Array(interior(biogeochemical_auxiliary_fields(biogeochemistry).PAR))[1, 1, 1:2]

        @test all(results_PAR .≈ expected_PAR)
    end
end

@testset "SingleBandPhotosyntheticallyActiveRadiation" begin
    # MARBL's `compute_PAR` attenuation, with its coefficients converted from 1/cm to 1/m
    function marbl_attenuation(Chl)
        χ = max(Chl, 0.02)
        return ifelse(χ < 0.13224, 0.000919 * 100 * χ ^ 0.3536, 0.001131 * 100 * χ ^ 0.4562)
    end

    Δz, PAR⁰ = 10, 100

    # the bottom cell is below the minimum chlorophyll, the middle on the low branch and the top on the high branch
    Chlᵢ(x, y, z) = ifelse(z < -20, 0.01, ifelse(z < -10, 0.05, 1.0))

    for FT in (Float64, Float32), test_interface in (false, true)
        grid = RectilinearGrid(architecture, FT; size = (1, 1, 3), extent = (1, 1, 3Δz))

        interface_field = test_interface ? ZFaceField(grid) : nothing

        light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, PAR⁰; interface_field)

        biogeochemistry = NPZD(grid; light_attenuation)

        model = HydrostaticFreeSurfaceModel(grid; biogeochemistry, buoyancy = nothing,
                                            tracers = unique((required_biogeochemical_tracers(biogeochemistry)..., :T, :S)))

        Rᶜₚ = biogeochemistry.underlying_biogeochemistry.plankton.chlorophyll_ratio

        set!(model, P = (x, y, z) -> Chlᵢ(x, y, z) / Rᶜₚ)

        time_step!(model, 1)

        Chl = Rᶜₚ * Array(interior(model.tracers.P))[1, 1, :]

        expected_PAR_interface = zeros(4)
        expected_PAR_interface[4] = PAR⁰

        for k in 3:-1:1
            expected_PAR_interface[k] = expected_PAR_interface[k+1] * exp(-marbl_attenuation(Chl[k]) * Δz)
        end

        expected_PAR = [expected_PAR_interface[k+1] * (1 - exp(-marbl_attenuation(Chl[k]) * Δz)) / (marbl_attenuation(Chl[k]) * Δz) for k in 1:3]

        auxiliary_fields = biogeochemical_auxiliary_fields(light_attenuation)

        @test eltype(auxiliary_fields.PAR) == FT
        @test Array(interior(auxiliary_fields.PAR))[1, 1, :] ≈ expected_PAR

        if test_interface
            @test Array(interior(auxiliary_fields.PAR_interface))[1, 1, :] ≈ expected_PAR_interface
        end
    end
end

@testset "MultiBandPhotosyntheticallyActiveRadiation with TabulatedChlorophyllAttenuation" begin
    PAR⁰ = 90

    # the bottom cell is above the maximum chlorophyll, the middle in class 41 and the top below the minimum,
    # so their blue, green and red coefficients (1/m) are NEMO's for 10, 1 and 0.05 mg Chl/m³
    K = ((0.47804, 0.27178, 0.56870), (0.11114, 0.11639, 0.41809), (0.02501, 0.07866, 0.38189))

    Chlᵢ(x, y, z) = ifelse(z < -3, 20.0, ifelse(z < -1, 1.0, 0.01))

    for FT in (Float64, Float32)
        grid = RectilinearGrid(architecture, FT; size = (1, 1, 3), x = (0, 1), y = (0, 1), z = [-7, -3, -1, 0])
        Δz = [4, 2, 1]

        attenuation = TabulatedChlorophyllAttenuation(FT)
        light_attenuation = MultiBandPhotosyntheticallyActiveRadiation(grid, PAR⁰; attenuation)

        biogeochemistry = NPZD(grid; light_attenuation)

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, tracers = nothing)

        Rᶜₚ = biogeochemistry.underlying_biogeochemistry.plankton.chlorophyll_ratio

        set!(model, P = (x, y, z) -> Chlᵢ(x, y, z) / Rᶜₚ)

        time_step!(model, 1)

        auxiliary_fields = biogeochemical_auxiliary_fields(light_attenuation)

        # the light at each cell centre has crossed every cell above and half of its own
        expected_PAR = [PAR⁰ / 3 * exp(-(sum(K[m][band] * Δz[m] for m in k+1:3; init = 0) + K[k][band] * Δz[k] / 2))
                        for k in 1:3, band in 1:3]

        for (band, name) in enumerate((:PAR₁, :PAR₂, :PAR₃))
            @test eltype(auxiliary_fields[name]) == FT
            @test on_architecture(CPU(), interior(auxiliary_fields[name]))[1, 1, :] ≈ expected_PAR[:, band]
        end
    end
end

@inline linear_rate(PAR) = 3 * PAR
@inline nonlinear_rate(PAR) = PAR / (PAR + 10)
@inline face_rate(PAR_top, PAR_bottom) = PAR_top * PAR_bottom / (PAR_top + PAR_bottom + 10)

@inline averaged_rate(i, j, k, grid, rate, PAR) = subcolumn_average(rate, subcolumn_light(PAR, i, j, k))

@inline averaged_face_rate(i, j, k, grid, PAR_interface) =
    subcolumn_average(face_rate, subcolumn_light(PAR_interface, i, j, k + 1), subcolumn_light(PAR_interface, i, j, k))

@inline mean_PAR(i, j, k, grid, PAR) = PAR[i, j, k]

@inline has_grid_float_type(i, j, k, grid, PAR) = subcolumn_average(nonlinear_rate, subcolumn_light(PAR, i, j, k)) isa eltype(grid)

@testset "SubcolumnPAR" begin
    for FT in (Float64, Float32), weights in (:numbers, :fields)
        grid = RectilinearGrid(architecture, FT; size = (2, 1, 3), extent = (2, 1, 30))

        # the area weighted shortwave ratios add up to one in each column
        if weights == :numbers
            φ = (FT[1/4, 1/4], FT[3/4, 3/4])
            r = (FT[3.4, 3.4], FT[0.2, 0.2])
            area_fractions, shortwave_ratios = (0.25, 0.75), (3.4, 0.2)
        else
            φ = (FT[1/4, 1/2], FT[3/4, 1/2])
            r = (FT[3.4, 1.5], FT[0.2, 0.5])
            weight_field(values) = set!(Field{Center, Center, Nothing}(grid), reshape(values, 2, 1))
            area_fractions, shortwave_ratios = map(weight_field, φ), map(weight_field, r)
        end

        subcolumns = SubcolumnPAR(; area_fractions, shortwave_ratios)

        split_light = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid), subcolumns)
        light = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid))

        for light_attenuation in (light, split_light)
            biogeochemistry = NPZD(grid; light_attenuation)
            model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, tracers = nothing)
            set!(model, P = (x, y, z) -> 1 + x)
            time_step!(model, 1)
        end

        PAR = biogeochemical_auxiliary_fields(split_light).PAR
        PAR_interface = biogeochemical_auxiliary_fields(split_light).PAR_interface

        mean = Array(interior(light.field))
        mean_interface = Array(interior(light.interface_field))

        @test Array(interior(split_light.field)) == mean

        evaluate(func, args...) = Array(interior(compute!(Field(KernelFunctionOperation{Center, Center, Center}(func, grid, args...)))))

        @test evaluate(mean_PAR, PAR) == mean

        expected_nonlinear = [sum(φ[n][i] * nonlinear_rate(r[n][i] * mean[i, j, k]) for n in 1:2)
                              for i in 1:2, j in 1:1, k in 1:3]

        expected_face = [sum(φ[n][i] * face_rate(r[n][i] * mean_interface[i, j, k + 1], r[n][i] * mean_interface[i, j, k]) for n in 1:2)
                         for i in 1:2, j in 1:1, k in 1:3]

        @test evaluate(averaged_rate, linear_rate, PAR) ≈ linear_rate.(mean)
        @test evaluate(averaged_rate, nonlinear_rate, PAR) ≈ expected_nonlinear
        @test evaluate(averaged_face_rate, PAR_interface) ≈ expected_face

        @test evaluate(averaged_rate, nonlinear_rate, light.field) ≈ nonlinear_rate.(mean)
        @test all(evaluate(has_grid_float_type, PAR) .== 1)
    end
end

@testset "A sub-column with no area is skipped" begin
    light = SubcolumnPAR{Nothing, Nothing, Nothing}(5.0, (1.0, 0.0), (1.0, 0.0), nothing)

    @test subcolumn_average(I -> 1 / I, light) == 1 / 5
    @test subcolumn_average(log, light) == log(5)
end

@testset "SubcolumnPAR auxiliary fields are fields" begin
    grid = RectilinearGrid(architecture; size = (2, 1, 3), extent = (2, 1, 30))
    subcolumns = SubcolumnPAR(area_fractions = (0.25, 0.75), shortwave_ratios = (3.4, 0.2))

    for model_type in (NonhydrostaticModel, HydrostaticFreeSurfaceModel)
        light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid), subcolumns)
        biogeochemistry = NPZD(grid; light_attenuation)

        model = model_type(grid; biogeochemistry, buoyancy = nothing,
                           tracers = unique((required_biogeochemical_tracers(biogeochemistry)..., :T, :S)))

        set!(model, P = 1)

        PAR = Oceananigans.fields(model).PAR
        PAR_interface = Oceananigans.fields(model).PAR_interface

        outputs = (; PAR, PAR_interface)
        schedule = IterationInterval(1)
        array_type = Array{Float64}

        filename = tempname()
        simulation = Simulation(model; Δt = 1, stop_iteration = 2)
        simulation.output_writers[:jld2] = JLD2Writer(model, outputs; filename = filename * ".jld2", schedule, array_type)
        simulation.output_writers[:netcdf] = NetCDFWriter(model, outputs; filename = filename * ".nc", schedule, array_type)
        run!(simulation)

        mean = Array(interior(light_attenuation.field))
        mean_interface = Array(interior(light_attenuation.interface_field))

        @test Array(interior(PAR)) == mean
        @test Array(interior(PAR, 1, 1, :)) == mean[1, 1, :]
        @test Array(interior(Field(PAR))) == mean
        @test FieldTimeSeries(filename * ".jld2", "PAR")[end] == mean
        @test FieldTimeSeries(filename * ".jld2", "PAR_interface")[end] == mean_interface

        NCDataset(filename * ".nc") do dataset
            @test dataset["PAR"][:, :, :, end] == mean
            @test dataset["PAR_interface"][:, :, :, end] == mean_interface
        end
    end
end

@testset "Float32 TwoBandPhotosyntheticallyActiveRadiation" begin
    grid = RectilinearGrid(architecture, Float32; size=(3, 3, 10), extent=(10, 10, 200))
    par = TwoBandPhotosyntheticallyActiveRadiation(grid, 100)

    @test par.water_red_attenuation isa Float32
    @test par.water_blue_attenuation isa Float32
    @test par.chlorophyll_red_attenuation isa Float32
    @test par.chlorophyll_blue_attenuation isa Float32
    @test par.chlorophyll_red_exponent isa Float32
    @test par.chlorophyll_blue_exponent isa Float32
    @test par.pigment_ratio isa Float32
end

@testset "TwoBandPhotosyntheticallyActiveRadiation stays finite in deep water" begin
    # The red band's transmittance from the surface underflows to zero at ≈ 745 / 0.225 ≈ 3300 m
    # in `Float64` and ≈ 103 / 0.225 ≈ 460 m in `Float32`, and the cell average must not divide by it
    for (FT, depth) in ((Float64, 5000), (Float32, 1000)), test_interface in (false, true)
        grid = RectilinearGrid(architecture, FT; size = (1, 1, 50), extent = (1, 1, depth))

        interface_field = test_interface ? ZFaceField(grid) : nothing

        light_attenuation = TwoBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field)

        biogeochemistry = NPZD(grid; light_attenuation)

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, tracers = nothing)

        set!(model, P = 1)

        PAR = Array(interior(biogeochemical_auxiliary_fields(biogeochemistry).PAR))[1, 1, :]

        @test all(isfinite, PAR)
        @test all(PAR .>= 0)
        @test issorted(PAR) # PAR does not increase with depth (k = 1 is the bottom)

        if test_interface
            PAR_interface = Array(interior(biogeochemical_auxiliary_fields(biogeochemistry).PAR_interface))[1, 1, :]

            @test all(isfinite, PAR_interface)
            @test all(PAR_interface .>= 0)
            @test issorted(PAR_interface)
        end
    end
end

@testset "Light is not computed below the seafloor" begin
    # Column 1 has `Nz_wet` wet cells above a flat seafloor and column 2 is land. The light in the
    # wet cells must be the same as on the underlying grid and the cells below the seafloor must stay zero
    Nz, Nz_wet = 20, 8
    k_bottom = Nz - Nz_wet + 1 # the last wet cell of column 1, and its bottom face

    bottom(x, y) = ifelse(x < 1, -Nz_wet, 0)

    build_light = (grid -> TwoBandPhotosyntheticallyActiveRadiation(grid, 100),
                   grid -> TwoBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid)),
                   grid -> PrescribedAttenuationPAR(grid, 100; attenuation = 0.1),
                   grid -> PrescribedAttenuationPAR(grid, 100; attenuation = 0.1, interface_field = ZFaceField(grid)),
                   grid -> MultiBandPhotosyntheticallyActiveRadiation(grid, 100),
                   grid -> SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid)))

    for FT in (Float64, Float32), light in build_light
        underlying_grid = RectilinearGrid(architecture, FT; size = (2, 2, Nz), extent = (2, 2, Nz))

        grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(bottom))

        fields = map((grid, underlying_grid)) do grid
            light_attenuation = light(grid)

            biogeochemistry = NPZD(grid; light_attenuation)

            model = HydrostaticFreeSurfaceModel(grid; biogeochemistry, buoyancy = nothing,
                                                tracers = unique((required_biogeochemical_tracers(biogeochemistry)..., :T, :S)))

            set!(model, P = 1)

            # the multi band model also returns the total PAR as an operation
            return filter(f -> f isa Field, values(biogeochemical_auxiliary_fields(light_attenuation)))
        end

        for (immersed, underlying) in zip(fields...)
            immersed, underlying = Array(interior(immersed)), Array(interior(underlying))

            @test immersed[1, 1, k_bottom:end] == underlying[1, 1, k_bottom:end]
            @test all(immersed[1, 1, 1:k_bottom-1] .== 0)
            @test all(immersed[2, 1, 1:Nz] .== 0) # the top face of an interface field is set to the surface value
        end
    end
end

@testset "Euphotic depth is not searched for below the seafloor" begin
    # The light drops below the cutoff at ≈ 14 m which is below the seafloor in column 1 but not in column 2
    Nz = 20
    bottom(x, y) = ifelse(x < 1, -8, -18)

    grid = ImmersedBoundaryGrid(RectilinearGrid(architecture; size = (2, 2, Nz), extent = (2, 2, Nz)), GridFittedBottom(bottom))

    PAR = CenterField(grid)
    set!(PAR, (x, y, z) -> 100 * exp(z / 2))

    euphotic_depth = Field{Center, Center, Nothing}(grid)
    compute_euphotic_depth!(euphotic_depth, PAR, 1e-3)

    zₑᵤ = Array(interior(euphotic_depth))[:, 1, 1]

    surface_PAR = @allowscalar (PAR[1, 1, Nz] + PAR[1, 1, Nz + 1]) / 2 # as in the kernel

    # not reached in the water column so falls back to (below) the bottom of the grid, not somewhere in the seafloor
    @test zₑᵤ[1] == @allowscalar znode(1, 1, 0, grid, Center(), Center(), Center())

    # the interpolation is exact for an exponential profile
    @test zₑᵤ[2] ≈ 2 * log(1e-3 * surface_PAR / 100)
end
