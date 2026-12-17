include("dependencies_for_runtests.jl")

using Oceananigans.Biogeochemistry: update_tendencies!
using OceanBioME.Models.NutrientsPlanktonDetritusModels: nitrogen_ratio, iron_ratio, organic_burial_fraction
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: hard_organic_ratio
using OceanBioME.Models.CarbonChemistryModel: calcium_carbonate_saturation
using GibbsSeaWater: gsw_p_from_z, gsw_t_from_ct, gsw_sp_from_sr

@testset "BurialSediment" begin
    Nz = 20
    grid = RectilinearGrid(architecture; size = (1, 1, Nz), extent = (1, 1, 2000))
    Δz = 100.0

    # light (and so production) decays over 50 m and is cut off below 300 m
    PAR = CenterField(grid)
    set!(PAR, (x, y, z) -> z > -300 ? 100 * exp(z / 50) : 0)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)

    # two carbonate systems: the bottom water of the first is supersaturated with calcite and that of the second
    # undersaturated
    function burial_model(; sediment = BurialSediment(grid), open_bottom = true, implicit_sinking = true,
                            timestepper = :QuasiAdamsBashforth2, tracers = (:T, :S), biogeochemistry_kwargs = (;))
        inorganic_carbon = ImplicitCalciumCarbonate(grid; replicates = 2, open_bottom)
        biogeochemistry = MITgcmDIC(grid; inorganic_carbon, light_attenuation, open_bottom, implicit_sinking, sediment,
                                    biogeochemistry_kwargs...)

        model = NonhydrostaticModel(grid; biogeochemistry, tracers, advection = nothing, timestepper)
        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC1 = 2000, Alk1 = 2300, DIC2 = 2350, Alk2 = 2300, O₂ = 200)

        :T in tracers && set!(model, T = 4, S = 35)

        return model
    end

    value(diagnostic) = CUDA.@allowscalar diagnostic[1, 1, 1]

    # the tendencies the sediment alone adds to the floor cell
    function sediment_tendencies(model)
        Gⁿ = model.timestepper.Gⁿ

        for G in Gⁿ
            fill!(G, 0)
        end

        update_tendencies!(model.biogeochemistry, model.biogeochemistry.sediment, model)

        return NamedTuple{keys(Gⁿ)}(map(G -> CUDA.@allowscalar(G[1, 1, 1]), values(Gⁿ)))
    end

    @testset "construction" begin
        sediment = BurialSediment(grid)

        @test sediment.particulate_burial_coefficient[] == 0.53
        @test sediment.particulate_burial_half_saturation[] ≈ 7 / day
        @test sediment.calcite_saturation_threshold[] == 0.89
        @test sediment.saturated_calcite_burial_fraction[] == 1
        @test sediment.iron_return_fraction[] == 0

        @test occursin("BurialSediment", summary(sediment))
        @test occursin("Ω_calcite > 0.89", sprint(show, sediment))

        @test eltype(BurialSediment(RectilinearGrid(architecture, Float32; size = (1, 1, 2), extent = (1, 1, 2))).particulate_burial_intercept[]) == Float32

        @test_throws ArgumentError BurialSediment(grid; maximum_organic_burial_fraction = 1.2)
        @test_throws ArgumentError BurialSediment(grid; saturated_calcite_burial_fraction = -0.1)
        @test_throws ArgumentError BurialSediment(grid; iron_return_fraction = 2)

        # the burial fraction of Dunne et al. and its cap
        @test organic_burial_fraction(sediment, 0.0) == 0.013
        @test organic_burial_fraction(sediment, 7 / day) ≈ 0.013 + 0.53 / 4
        @test organic_burial_fraction(BurialSediment(grid; particulate_burial_coefficient = 10), 7 / day) == 0.8
    end

    @testset "what it needs of the biogeochemistry" begin
        # the tendencies are first computed when the model is built, so that is where it throws

        # a closed bottom sends nothing to the sediment
        @test_throws ArgumentError burial_model(; open_bottom = false)

        # the calcite saturation needs the temperature and salinity
        @test_throws ArgumentError burial_model(; tracers = ())

        # the calcium carbonate must sink implicitly
        biogeochemistry = MITgcmDIC(grid; light_attenuation, implicit_sinking = true, sediment = BurialSediment(grid))
        @test_throws ArgumentError NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), advection = nothing)

        # and the diagnostics are those of a `BurialSediment`
        model = NonhydrostaticModel(grid; biogeochemistry = NPZD(grid), advection = nothing)
        @test_throws ArgumentError burial_diagnostics(model)
    end

    @testset "tendencies in the floor cell" begin
        model = burial_model()

        bgc = model.biogeochemistry.underlying_biogeochemistry
        sediment = model.biogeochemistry.sediment
        ic = bgc.inorganic_carbon
        tracers = model.tracers

        R_CP = bgc.plankton.carbon_ratio
        R_AlkP = nitrogen_ratio(bgc.plankton, bgc) + 1
        R_FeP = iron_ratio(bgc.plankton, bgc)
        R_OP = (bgc.oxygen.production_oxygen_carbon_ratio + bgc.oxygen.nitrification_oxygen_carbon_ratio) * R_CP

        F_CaCO₃, F_P = CUDA.@allowscalar begin
            F_CaCO₃ = ic.sinking.floor_flux.soft_CaCO₃[1, 1, 1] + ic.sinking.floor_flux.hard_CaCO₃[1, 1, 1]
            F_CaCO₃, bgc.detritus.sinking.floor_flux.POP[1, 1, 1] + hard_organic_ratio(1, 1, 1, grid, ic, bgc, tracers) * F_CaCO₃
        end

        @test F_P > 0 && F_CaCO₃ > 0

        diagnostics = burial_diagnostics(model)

        @test keys(diagnostics) == (:organic_P_burial, :organic_P_floor_flux, :Fe_burial, :CaCO₃_floor_flux,
                                    :CaCO₃_burial1, :Ω_calcite1, :CaCO₃_burial2, :Ω_calcite2)

        buried_P = organic_burial_fraction(sediment, R_CP * F_P) * F_P
        remineralised_P = F_P - buried_P

        @test 0 < buried_P < F_P
        @test value(diagnostics.organic_P_floor_flux) ≈ F_P
        @test value(diagnostics.organic_P_burial) ≈ buried_P
        @test value(diagnostics.CaCO₃_floor_flux) ≈ F_CaCO₃
        @test value(diagnostics.Fe_burial) ≈ R_FeP * buried_P

        # all of the calcium carbonate is buried under the saturated bottom water and none under the undersaturated
        @test value(diagnostics.Ω_calcite1) > 0.89 > value(diagnostics.Ω_calcite2) > 0
        @test value(diagnostics.CaCO₃_burial1) ≈ F_CaCO₃
        @test value(diagnostics.CaCO₃_burial2) == 0

        G = sediment_tendencies(model)

        @test G.PO₄ ≈ remineralised_P / Δz
        @test G.O₂ ≈ -R_OP * remineralised_P / Δz
        @test G.Fe ≈ R_FeP * remineralised_P / Δz
        @test G.DIC1 ≈ R_CP * remineralised_P / Δz
        @test G.Alk1 ≈ -R_AlkP * remineralised_P / Δz
        @test G.DIC2 ≈ (R_CP * remineralised_P + F_CaCO₃) / Δz
        @test G.Alk2 ≈ (2 * F_CaCO₃ - R_AlkP * remineralised_P) / Δz
        @test G.DOP == 0

        # it acts in the floor cell only
        @test CUDA.@allowscalar all(model.timestepper.Gⁿ.PO₄[1, 1, 2:Nz] .== 0)

        # the parameters can be changed in place: nothing buried, so all of both floor fluxes is returned
        sediment.particulate_burial_intercept[] = 0
        sediment.particulate_burial_coefficient[] = 0
        sediment.saturated_calcite_burial_fraction[] = 0

        G = sediment_tendencies(model)

        @test G.PO₄ ≈ F_P / Δz
        @test G.DIC1 ≈ (R_CP * F_P + F_CaCO₃) / Δz
        @test G.Alk1 ≈ (2 * F_CaCO₃ - R_AlkP * F_P) / Δz
        @test value(diagnostics.organic_P_burial) == 0
        @test value(diagnostics.CaCO₃_burial1) == 0

        # and half of the calcium carbonate reaching the saturated floor buried
        sediment.saturated_calcite_burial_fraction[] = 0.5

        @test value(diagnostics.CaCO₃_burial1) ≈ F_CaCO₃ / 2
        @test sediment_tendencies(model).DIC1 ≈ (R_CP * F_P + F_CaCO₃ / 2) / Δz
    end

    @testset "calcite saturation at the floor" begin
        chemistry = (; DIC = 2000.0, Alk = 2300.0, phosphate = 2.0)

        # the model's T = 4 and S = 35 are Conservative Temperature and Absolute Salinity, converted as the GSW toolbox does
        model = burial_model()
        carbon_chemistry = model.biogeochemistry.sediment.carbon_chemistry
        p = gsw_p_from_z(-2000.0, 0.0)

        @test value(burial_diagnostics(model).Ω_calcite1) ≈
            calcium_carbonate_saturation(carbon_chemistry; chemistry..., T = gsw_t_from_ct(35.0, 4.0, p), S = gsw_sp_from_sr(35.0),
                                         water_pressure = p / 10) rtol = 1e-5

        # or the in-situ temperature and practical salinity, under the hydrostatic pressure
        model = burial_model(; sediment = BurialSediment(grid; seawater_conversion = nothing))

        @test value(burial_diagnostics(model).Ω_calcite1) ≈
            calcium_carbonate_saturation(carbon_chemistry; chemistry..., T = 4.0, S = 35.0,
                                         water_pressure = 2000 * Oceananigans.defaults.gravitational_acceleration * 1026 / 100000)
    end

    @testset "budget over a step" begin
        model = burial_model()

        bgc = model.biogeochemistry.underlying_biogeochemistry
        tracers = model.tracers
        R_CP = bgc.plankton.carbon_ratio
        R_AlkP = nitrogen_ratio(bgc.plankton, bgc) + 1
        Δt = 1day

        inventory(c) = CUDA.@allowscalar sum(interior(c)) * Δz

        phosphorus(tracers) = inventory(tracers.PO₄) + inventory(tracers.DOP)
        carbon(tracers, DIC) = inventory(DIC) + R_CP * inventory(tracers.DOP)
        alkalinity(tracers, Alk) = inventory(Alk) + R_AlkP * inventory(tracers.PO₄)

        # the burial of the state the Euler step's tendencies are computed from
        diagnostics = burial_diagnostics(model)
        buried_P = value(diagnostics.organic_P_burial)
        buried_CaCO₃ = (value(diagnostics.CaCO₃_burial1), value(diagnostics.CaCO₃_burial2))

        P₀ = phosphorus(tracers)
        C₀ = (carbon(tracers, tracers.DIC1), carbon(tracers, tracers.DIC2))
        A₀ = (alkalinity(tracers, tracers.Alk1), alkalinity(tracers, tracers.Alk2))

        time_step!(model, Δt; euler = true)

        P₁ = phosphorus(tracers)
        C₁ = (carbon(tracers, tracers.DIC1), carbon(tracers, tracers.DIC2))
        A₁ = (alkalinity(tracers, tracers.Alk1), alkalinity(tracers, tracers.Alk2))

        @test all(name -> all(isfinite, interior(tracers[name])), keys(tracers))

        # only what is buried leaves
        @test buried_P > 0 && buried_CaCO₃[1] > 0 && buried_CaCO₃[2] == 0
        @test (P₁ - P₀) / Δt ≈ -buried_P rtol = 1e-8 atol = 1e-13 * P₀ / Δt

        for n in 1:2
            @test (C₁[n] - C₀[n]) / Δt ≈ -(buried_CaCO₃[n] + R_CP * buried_P) rtol = 1e-8 atol = 1e-13 * C₀[n] / Δt
            @test (A₁[n] - A₀[n]) / Δt ≈ -2 * buried_CaCO₃[n] rtol = 1e-8 atol = 1e-13 * A₀[n] / Δt
        end
    end

    @testset "low oxygen limit" begin
        oxygen = Oxygen(; production_oxygen_carbon_ratio = 170 / 117, nitrification_oxygen_carbon_ratio = 16 / 117, low_oxygen_limit = 5)
        model = burial_model(; biogeochemistry_kwargs = (; oxygen))

        with_oxygen = sediment_tendencies(model)
        @test with_oxygen.O₂ < 0

        # no O₂ is taken from bottom water at the limit, and half of the demand half way to twice it, while the
        # remineralisation is the same
        CUDA.@allowscalar model.tracers.O₂[1, 1, 1] = 5
        at_the_limit = sediment_tendencies(model)

        @test at_the_limit.O₂ == 0
        @test at_the_limit.PO₄ == with_oxygen.PO₄ > 0

        CUDA.@allowscalar model.tracers.O₂[1, 1, 1] = 7.5
        @test sediment_tendencies(model).O₂ ≈ with_oxygen.O₂ / 2
    end

    @testset "particulate iron" begin
        function particulate_iron_model(; iron_return_fraction)
            # qualified since the test of PISCES, which runs before this, imports its own `SimpleIron`
            iron = OceanBioME.SimpleIron(scavenging = ParticleScavenging(), sinking = ImplicitSinking(grid, (; PFe = 500.0)))

            sediment = BurialSediment(grid; iron_return_fraction)

            inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true)
            biogeochemistry = MITgcmDIC(grid; inorganic_carbon, light_attenuation, implicit_sinking = true, store_flux = true,
                                        nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron), sediment)

            model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), advection = nothing)
            set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200, T = 4, S = 35)

            return model
        end

        model = particulate_iron_model(; iron_return_fraction = 0)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        R_FeP = iron_ratio(bgc.plankton, bgc)
        F_PFe = CUDA.@allowscalar bgc.nutrients.iron.sinking.floor_flux.PFe[1, 1, 1]

        diagnostics = burial_diagnostics(model)
        buried_P = value(diagnostics.organic_P_burial)
        remineralised_P = value(diagnostics.organic_P_floor_flux) - buried_P

        # all of the particulate iron and the iron of the buried organic matter is buried
        @test F_PFe > 0
        @test value(diagnostics.Fe_burial) ≈ F_PFe + R_FeP * buried_P
        @test sediment_tendencies(model).Fe ≈ R_FeP * remineralised_P / Δz

        # or part of it is returned to the floor cell
        returning = particulate_iron_model(; iron_return_fraction = 0.25)

        @test value(burial_diagnostics(returning).Fe_burial) ≈ 0.75 * (F_PFe + R_FeP * buried_P)
        @test sediment_tendencies(returning).Fe ≈ (R_FeP * remineralised_P + 0.25 * (F_PFe + R_FeP * buried_P)) / Δz
    end

    @testset "explicitly sinking detritus" begin
        model = burial_model(; implicit_sinking = false)

        set!(model, POP = 0.01)

        for _ in 1:3
            time_step!(model, 60.0)
        end

        @test all(name -> all(isfinite, interior(model.tracers[name])), keys(model.tracers))
        @test value(burial_diagnostics(model).organic_P_burial) > 0
    end
end
