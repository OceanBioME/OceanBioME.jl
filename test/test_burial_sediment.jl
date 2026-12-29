include("dependencies_for_runtests.jl")

using Oceananigans.Biogeochemistry: update_tendencies!
using OceanBioME.Models.NutrientsPlanktonDetritusModels: nitrogen_ratio, iron_ratio, carbon_ratio
using OceanBioME.Models.CarbonChemistryModel: calcium_carbonate_saturation
using GibbsSeaWater: gsw_p_from_z, gsw_t_from_ct, gsw_sp_from_sr
using OceanBioME: conserved_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: small_phytoplankton, diatoms
using Oceananigans.Architectures: on_architecture
using Oceananigans.TimeSteppers: update_state!

@testset "BurialSediment" begin
    grid = RectilinearGrid(architecture; size = (1, 1, 20), extent = (1, 1, 2000))
    Δz = 100.0

    # light (and so production) decays over 50 m and is cut off below 300 m
    PAR = CenterField(grid)
    set!(PAR, (x, y, z) -> z > -300 ? 100 * exp(z / 50) : 0)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)

    # two carbonate systems: the bottom water of the first is supersaturated with calcite and that of the second
    # undersaturated
    function burial_model(; sediment = BurialSediment(grid), implicit_sinking = true, biogeochemistry_kwargs = (;))
        inorganic_carbon = ImplicitCalciumCarbonate(grid; replicates = 2)
        biogeochemistry = MITgcmDIC(grid; inorganic_carbon, light_attenuation, implicit_sinking, sediment,
                                    biogeochemistry_kwargs...)

        model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), advection = nothing, timestepper = :QuasiAdamsBashforth2)
        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC1 = 2000, Alk1 = 2300, DIC2 = 2350, Alk2 = 2300, O₂ = 200, T = 4, S = 35)

        return model
    end

    # in the floor cell, which is the first of the column
    value(operation) = first(on_architecture(CPU(), interior(compute!(Field(operation)))))

    # the tendencies the sediment alone adds to the floor cell
    function sediment_tendencies(model)
        Gⁿ = model.timestepper.Gⁿ

        for G in Gⁿ
            fill!(G, 0)
        end

        update_tendencies!(model.biogeochemistry, model.biogeochemistry.sediment, model)

        return map(value, Gⁿ)
    end

    @testset "tendencies in the floor cell" begin
        model = burial_model()

        bgc = model.biogeochemistry.underlying_biogeochemistry
        sediment = model.biogeochemistry.sediment
        ic = bgc.inorganic_carbon

        carbon_phosphorus_ratio = bgc.plankton.carbon_ratio
        alkalinity_phosphorus_ratio = nitrogen_ratio(bgc.plankton, bgc) + 1
        iron_phosphorus_ratio = iron_ratio(bgc.plankton, bgc)
        oxygen_phosphorus_ratio = (bgc.oxygen.production_oxygen_carbon_ratio + bgc.oxygen.nitrification_oxygen_carbon_ratio) * carbon_phosphorus_ratio

        CaCO₃_flux = value(ic.sinking.floor_flux.soft_CaCO₃) + value(ic.sinking.floor_flux.hard_CaCO₃)
        organic_flux = value(bgc.detritus.sinking.floor_flux.POP) + ic.hard_organic_carbon_ratio / carbon_phosphorus_ratio * CaCO₃_flux

        @test organic_flux > 0 && CaCO₃_flux > 0

        diagnostics = burial_diagnostics(model)

        @test keys(diagnostics) == (:organic_P_burial, :organic_P_floor_flux, :Fe_burial, :CaCO₃_floor_flux,
                                    :CaCO₃_burial1, :Ω_calcite1, :CaCO₃_burial2, :Ω_calcite2)

        # Dunne et al. (2007), with the organic carbon flux in mmol C m⁻² d⁻¹
        carbon_flux = carbon_phosphorus_ratio * organic_flux * day
        buried_P = (0.013 + 0.53 * carbon_flux^2 / (7 + carbon_flux)^2) * organic_flux
        remineralised_P = organic_flux - buried_P

        @test 0 < buried_P < organic_flux
        @test value(diagnostics.organic_P_floor_flux) ≈ organic_flux
        @test value(diagnostics.organic_P_burial) ≈ buried_P
        @test value(diagnostics.CaCO₃_floor_flux) ≈ CaCO₃_flux
        @test value(diagnostics.Fe_burial) ≈ iron_phosphorus_ratio * buried_P

        # all of the calcium carbonate is buried under the saturated bottom water and none under the undersaturated
        @test value(diagnostics.Ω_calcite1) > 0.89 > value(diagnostics.Ω_calcite2) > 0
        @test value(diagnostics.CaCO₃_burial1) ≈ CaCO₃_flux
        @test value(diagnostics.CaCO₃_burial2) == 0

        G = sediment_tendencies(model)

        @test G.PO₄ ≈ remineralised_P / Δz
        @test G.O₂ ≈ -oxygen_phosphorus_ratio * remineralised_P / Δz
        @test G.Fe ≈ iron_phosphorus_ratio * remineralised_P / Δz
        @test G.DIC1 ≈ carbon_phosphorus_ratio * remineralised_P / Δz
        @test G.Alk1 ≈ -alkalinity_phosphorus_ratio * remineralised_P / Δz
        @test G.DIC2 ≈ (carbon_phosphorus_ratio * remineralised_P + CaCO₃_flux) / Δz
        @test G.Alk2 ≈ (2 * CaCO₃_flux - alkalinity_phosphorus_ratio * remineralised_P) / Δz
        @test G.DOP == 0

        # it acts in the floor cell only
        @test count(!iszero, on_architecture(CPU(), interior(model.timestepper.Gⁿ.PO₄))) == 1

        # the parameters can be changed in place: nothing buried, so all of both floor fluxes is returned
        sediment.particulate_burial_intercept[] = 0
        sediment.particulate_burial_coefficient[] = 0
        sediment.saturated_calcite_burial_fraction[] = 0

        G = sediment_tendencies(model)

        @test G.PO₄ ≈ organic_flux / Δz
        @test G.DIC1 ≈ (carbon_phosphorus_ratio * organic_flux + CaCO₃_flux) / Δz
        @test G.Alk1 ≈ (2 * CaCO₃_flux - alkalinity_phosphorus_ratio * organic_flux) / Δz
        @test value(diagnostics.organic_P_burial) == 0
        @test value(diagnostics.CaCO₃_burial1) == 0

        # and half of the calcium carbonate reaching the saturated floor buried
        sediment.saturated_calcite_burial_fraction[] = 0.5

        @test value(diagnostics.CaCO₃_burial1) ≈ CaCO₃_flux / 2
        @test sediment_tendencies(model).DIC1 ≈ (carbon_phosphorus_ratio * organic_flux + CaCO₃_flux / 2) / Δz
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
        carbon_phosphorus_ratio = bgc.plankton.carbon_ratio
        alkalinity_phosphorus_ratio = nitrogen_ratio(bgc.plankton, bgc) + 1
        Δt = 1day

        inventory(c) = sum(interior(c)) * Δz

        phosphorus(tracers) = inventory(tracers.PO₄) + inventory(tracers.DOP)
        carbon(tracers, DIC) = inventory(DIC) + carbon_phosphorus_ratio * inventory(tracers.DOP)
        alkalinity(tracers, Alk) = inventory(Alk) + alkalinity_phosphorus_ratio * inventory(tracers.PO₄)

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
            @test (C₁[n] - C₀[n]) / Δt ≈ -(buried_CaCO₃[n] + carbon_phosphorus_ratio * buried_P) rtol = 1e-8 atol = 1e-13 * C₀[n] / Δt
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
        set!(model, O₂ = 5)
        at_the_limit = sediment_tendencies(model)

        @test at_the_limit.O₂ == 0
        @test at_the_limit.PO₄ == with_oxygen.PO₄ > 0

        set!(model, O₂ = 7.5)
        @test sediment_tendencies(model).O₂ ≈ with_oxygen.O₂ / 2

        # with a width, half of the demand is taken half way across it
        wide = burial_model(; biogeochemistry_kwargs = (; oxygen = Oxygen(; production_oxygen_carbon_ratio = 170 / 117,
                                                                           nitrification_oxygen_carbon_ratio = 16 / 117,
                                                                           low_oxygen_limit = 5, low_oxygen_width = 10)))
        set!(wide, O₂ = 10)
        @test sediment_tendencies(wide).O₂ ≈ with_oxygen.O₂ / 2

        # and a width without a limit starts at no oxygen
        unlimited = burial_model(; biogeochemistry_kwargs = (; oxygen = Oxygen(; production_oxygen_carbon_ratio = 170 / 117,
                                                                                nitrification_oxygen_carbon_ratio = 16 / 117,
                                                                                low_oxygen_width = 5)))
        set!(unlimited, O₂ = 0)
        @test sediment_tendencies(unlimited).O₂ == 0
    end

    @testset "Oxygen's options" begin
        oxygen_tendency(; kwargs...) =
            sediment_tendencies(burial_model(; biogeochemistry_kwargs = (; oxygen = Oxygen(; production_oxygen_carbon_ratio = 170 / 117, kwargs...)))).O₂

        per_carbon = oxygen_tendency(nitrification_oxygen_carbon_ratio = 2 * 16 / 117)

        @test per_carbon < 0

        # MITgcmDIC's plankton have 117 C and 16 N per P
        @test oxygen_tendency(nitrification_oxygen_nitrogen_ratio = 2) ≈ per_carbon

        @test oxygen_tendency(nitrification_oxygen_carbon_ratio = 2 * 16 / 117, oxygen_consumption_scale_factor = 0.5) ≈ per_carbon / 2
    end

    @testset "nitrogen_only_alkalinity" begin
        with_phosphate = sediment_tendencies(burial_model())

        inorganic_carbon = ImplicitCalciumCarbonate(grid; replicates = 2, nitrogen_only_alkalinity = true)
        nitrogen_only = sediment_tendencies(burial_model(; biogeochemistry_kwargs = (; inorganic_carbon)))

        # the phosphate released lowers the alkalinity by one only without the flag
        @test nitrogen_only.Alk1 - with_phosphate.Alk1 ≈ with_phosphate.PO₄
        @test nitrogen_only.DIC1 == with_phosphate.DIC1
    end

    @testset "particulate iron" begin
        function particulate_iron_model(; iron_return_fraction)
            # qualified since the test of PISCES, which runs before this, imports its own `SimpleIron` and `NitrateAmmonia`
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
        iron_phosphorus_ratio = iron_ratio(bgc.plankton, bgc)
        particulate_iron_flux = value(bgc.nutrients.iron.sinking.floor_flux.PFe)

        diagnostics = burial_diagnostics(model)
        buried_P = value(diagnostics.organic_P_burial)
        remineralised_P = value(diagnostics.organic_P_floor_flux) - buried_P

        # all of the particulate iron and the iron of the buried organic matter is buried
        @test particulate_iron_flux > 0
        @test value(diagnostics.Fe_burial) ≈ particulate_iron_flux + iron_phosphorus_ratio * buried_P
        @test sediment_tendencies(model).Fe ≈ iron_phosphorus_ratio * remineralised_P / Δz

        # or part of it is returned to the floor cell
        returning = particulate_iron_model(; iron_return_fraction = 0.25)

        @test value(burial_diagnostics(returning).Fe_burial) ≈ 0.75 * (particulate_iron_flux + iron_phosphorus_ratio * buried_P)
        @test sediment_tendencies(returning).Fe ≈ (iron_phosphorus_ratio * remineralised_P + 0.25 * (particulate_iron_flux + iron_phosphorus_ratio * buried_P)) / Δz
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

    # MARBL's burial (`marbl_settings_mod.F90`) under a column of implicitly sinking multi-element detritus
    marbl_sediment(grid) = BurialSediment(grid; organic_carbon_burial_coefficient = 2.54, organic_nitrogen_burial_coefficient = 0.5,
                                                organic_phosphorus_burial_coefficient = 0.36, silica_burial_coefficient = 1.53,
                                                sedimentary_denitrification_coefficient = 1, seawater_conversion = nothing)

    marbl_oxygen(FT) = Oxygen(FT; production_oxygen_carbon_ratio = 138 / 117, nitrification_oxygen_nitrogen_ratio = 2,
                                  low_oxygen_limit = 5, low_oxygen_width = 5, limit_nitrification_oxygen = true,
                                  denitrification_carbon_nitrogen_ratio = 117 / 136)

    function many_phyto_zoo(grid)
        FT = eltype(grid)
        return ManyPhytoZoo(FT; autotrophs = (sp = small_phytoplankton(FT), diat = diatoms(FT)),
                                zooplankton = (; zoo = Heterotroph(FT; grazing = (Grazing(FT; prey = (:sp, :diat)), ))))
    end

    function multi_element_model(grid, plankton; DIC)
        FT = eltype(grid)

        if plankton isa ManyPhytoZoo
            iron = OceanBioME.SimpleIron{FT}(scavenging = 0, sinking = ImplicitSinking(grid, (; PFe = 3000)))
            nutrients = Nutrients(OceanBioME.NitrateAmmonia{FT}(), OceanBioME.PO₄, iron, OceanBioME.Si)
            inorganic_carbon = ImplicitCalciumCarbonate(grid; particulate_fraction = nothing, store_flux = true, nitrogen_only_alkalinity = true)
            state = (spC = 1, diatC = 1, zooC = 1, spChl = 0.2, diatChl = 0.2, spP = 0.008, diatP = 0.008, spFe = 2e-5, diatFe = 2e-5,
                     spCaCO₃ = 0.1, diatSi = 0.1, PO₄ = 1.5, Fe = 5e-4, Si = 20)
        else
            nutrients = Nutrients(OceanBioME.NitrateAmmonia{FT}(), OceanBioME.PO₄, nothing, nothing)
            inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true)
            state = (P = 1, Z = 0.5, PO₄ = 1.5)
        end

        biogeochemistry = NutrientsPlanktonDetritus(grid; nutrients, plankton, inorganic_carbon, oxygen = marbl_oxygen(FT),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true),
                                                    light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid)),
                                                    sediment = marbl_sediment(grid))

        model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), advection = nothing)
        set!(model; state..., T = 10, S = 35, NO₃ = 20, NH₄ = 0.5, DOC = 10, DON = 1, DOP = 0.1, DIC, Alk = 2300, O₂ = 200)
        update_state!(model)

        return model
    end

    # MARBL's burial fractions (interior:3074-3081, 3134-3145)
    dunne(F) = 0.013 + 0.53 * (F * day)^2 / (7 + F * day)^2

    @testset "column budget with multi-element detritus ($name, $FT, DIC = $DIC)" for
        (name, plankton, FT) in (("ManyPhytoZoo", many_phyto_zoo, Float64), ("ManyPhytoZoo", many_phyto_zoo, Float32),
                                 ("PhytoZoo", PhytoZoo, Float64)), DIC in (2000, 2350)

        column_grid = RectilinearGrid(architecture, FT; size = (1, 1, 20), extent = (1, 1, 2000))
        model = multi_element_model(column_grid, plankton(column_grid); DIC)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        floor_flux = bgc.detritus.sinking.floor_flux
        Gⁿ = model.timestepper.Gⁿ

        F_C, F_P, F_Si = Float64.(value.((floor_flux.POC, floor_flux.POP, floor_flux.PSi)))
        F_CaCO₃ = Float64(sum(value, bgc.inorganic_carbon.sinking.floor_flux))
        O₂, NO₃ = Float64.(value.((model.tracers.O₂, model.tracers.NO₃)))

        Ω = Float64(value(burial_diagnostics(model).Ω_calcite))

        @test F_C > 0 && F_P > 0 && F_CaCO₃ > 0
        @test (Ω > 0.89) == (DIC == 2000)

        R_NC = nitrogen_ratio(bgc.plankton, bgc) / carbon_ratio(bgc.plankton, bgc)
        buried_carbon = min(0.8, 2.54 * dunne(F_C)) * F_C

        buried = (carbon = buried_carbon + (Ω > 0.89) * F_CaCO₃,
                  nitrogen = 0.5 * R_NC * buried_carbon + F_C * (0.06 + 0.19 * 0.99^(O₂ - NO₃)),
                  phosphate = min(0.8, 0.36 * dunne(F_C)) * F_P,
                  silicate = min(1, 1.53 * (F_Si * day > 2 ? 0.2 : 0.04)) * F_Si,
                  iron = isnothing(bgc.nutrients.iron) ? 0.0 : Float64(value(bgc.nutrients.iron.sinking.floor_flux.PFe)))

        diagnostics = map(value, burial_diagnostics(model))
        has_iron = !isnothing(bgc.nutrients.iron)

        @test keys(diagnostics) == (:POC_floor_flux, :POC_burial, :PON_floor_flux, :PON_burial, :POP_floor_flux, :POP_burial,
                                    :PSi_floor_flux, :PSi_burial, (has_iron ? (:PFe_floor_flux, :Fe_burial) : ())...,
                                    :sedimentary_denitrification, :other_remineralisation, :CaCO₃_floor_flux, :CaCO₃_burial, :Ω_calcite)

        rtol = FT == Float64 ? 1e-10 : 1e-4

        @test diagnostics.POC_floor_flux ≈ F_C rtol = rtol
        @test diagnostics.PON_floor_flux ≈ R_NC * F_C rtol = rtol
        @test diagnostics.POP_floor_flux ≈ F_P rtol = rtol
        @test diagnostics.PSi_floor_flux ≈ F_Si rtol = rtol
        @test diagnostics.CaCO₃_floor_flux ≈ F_CaCO₃ rtol = rtol
        @test diagnostics.POC_burial ≈ buried_carbon rtol = rtol
        @test diagnostics.CaCO₃_burial ≈ (Ω > 0.89) * F_CaCO₃ rtol = rtol
        @test diagnostics.sedimentary_denitrification ≈ F_C * (0.06 + 0.19 * 0.99^(O₂ - NO₃)) rtol = rtol

        # what the diagnostics say is buried is what each element's column loses
        diagnosed = (carbon = diagnostics.POC_burial + diagnostics.CaCO₃_burial,
                     nitrogen = diagnostics.PON_burial + diagnostics.sedimentary_denitrification,
                     phosphate = diagnostics.POP_burial,
                     silicate = diagnostics.PSi_burial,
                     iron = has_iron ? diagnostics.Fe_burial : 0)

        has_iron && @test diagnostics.PFe_floor_flux ≈ buried.iron rtol = rtol

        for (element, group) in pairs(conserved_tracers(bgc))
            element in keys(buried) || continue

            column_tendency = sum(coefficient * sum(Float64, on_architecture(CPU(), interior(Gⁿ[name]))) * Δz for (name, coefficient) in pairs(group))

            @test column_tendency ≈ -buried[element] rtol = rtol
            @test diagnosed[element] ≈ buried[element] rtol = rtol
        end
    end

    @testset "sedimentary denitrification and other remineralisation" begin
        model = multi_element_model(grid, many_phyto_zoo(grid); DIC = 2350)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        refractory = 0.0115 * 0.03
        C_N = 117 / 136

        # MARBL's terms (interior:3101-3116, 3400-3403, 3530, 3717-3724), as mmol m⁻² s⁻¹, at an oxygen within its low
        # oxygen range and at one below 1 mmol/m³, where all of the carbon returned is remineralised without oxygen
        @testset "O₂ = $O₂" for O₂ in (7.5, 0.5)
            set!(model, O₂ = O₂, NO₃ = 30)

            F = value(bgc.detritus.sinking.floor_flux.POC)
            F_CaCO₃ = sum(value, bgc.inorganic_carbon.sinking.floor_flux)

            B = min(0.8, 2.54 * dunne(F)) * F
            nitrogen = 0.5 * 16 / 117 * B

            sed_denitrif = F * (0.06 + 0.19 * 0.99^(O₂ - 30))
            other_remin = min(min(0.1 + F * 1e-4 * day * 365, 0.5) * (F - B), F - B - sed_denitrif * C_N)
            other_remin = O₂ < 1 ? F - B - sed_denitrif * C_N : other_remin

            work = clamp((10 - O₂) / 5, 0, 1)
            denitrif_change = work * (-other_remin / C_N - sed_denitrif)
            o2_consumption_change = -clamp((O₂ - 5) / 5, 0, 1) * (sed_denitrif * C_N + other_remin) * 138 / 117

            G = sediment_tendencies(model)
            diagnostics = burial_diagnostics(model)

            @test value(diagnostics.sedimentary_denitrification) ≈ sed_denitrif
            @test value(diagnostics.other_remineralisation) ≈ other_remin
            @test value(diagnostics.POC_burial) ≈ B
            @test value(diagnostics.PON_burial) ≈ nitrogen
            @test G.NO₃ ≈ (-denitrif_change - sed_denitrif) / Δz
            @test G.O₂ ≈ -o2_consumption_change / Δz
            @test G.NH₄ ≈ (1 - refractory) * nitrogen / Δz
            @test G.rDON ≈ refractory * nitrogen / Δz
            @test G.Alk ≈ -G.NO₃ + G.NH₄ + 2 * F_CaCO₃ / Δz
            @test G.DIC ≈ F_CaCO₃ / Δz
            @test G.PO₄ == G.Si == G.Fe == 0
        end

        # the water column's and the sediment's denitrification are scaled together (interior:3405-3409), so with no
        # nitrate neither takes any and the column loses only the nitrogen buried
        @testset "no nitrate, O₂ = $O₂" for O₂ in (7.5, 0.5)
            set!(model, O₂ = O₂, NO₃ = 0)
            update_state!(model)

            Gⁿ = model.timestepper.Gⁿ
            diagnostics = map(value, burial_diagnostics(model))

            column_nitrogen_tendency = sum(coefficient * sum(Float64, on_architecture(CPU(), interior(Gⁿ[name]))) * Δz
                                           for (name, coefficient) in pairs(conserved_tracers(bgc).nitrogen))

            @test diagnostics.sedimentary_denitrification == 0
            @test diagnostics.PON_burial > 0
            @test column_nitrogen_tendency ≈ -diagnostics.PON_burial rtol = 1e-10
            @test value(Gⁿ.NO₃) >= 0
            @test sediment_tendencies(model).NO₃ == 0
        end
    end
end

@testset "BurialSediment's multi-element parameters are numbers, or `Ref`s when given as `Ref`s" begin
    grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))

    sediment = BurialSediment(grid; organic_carbon_burial_coefficient = Ref(2.54), sedimentary_denitrification_coefficient = 1)

    @test sediment.organic_carbon_burial_coefficient isa Ref
    @test sediment.silica_burial_coefficient === 1.0
    @test sediment.sedimentary_denitrification_coefficient === 1.0
    @test isnothing(BurialSediment(grid).sedimentary_denitrification_coefficient)

    sediment.organic_carbon_burial_coefficient[] = 2

    @test sediment.organic_carbon_burial_coefficient[] == 2
end
