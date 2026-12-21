include("dependencies_for_runtests.jl")

using OceanBioME: conserved_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: inorganic_carbon_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: NutrientsModels
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.Models: fields

using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: nitrogen_fixation

import Oceananigans.Biogeochemistry: required_biogeochemical_tracers, required_biogeochemical_auxiliary_fields
import OceanBioME.Models.NutrientsPlanktonDetritusModels: inorganic_waste, calcium_carbonate_dissolution, fixed_organic_matter

# a detritus with no tracers which takes two thirds of the fixed nitrogen into organic matter, as PISCES does
struct NitrogenFixingTestDetritus end

required_biogeochemical_tracers(::NitrogenFixingTestDetritus) = tuple()
required_biogeochemical_auxiliary_fields(::NitrogenFixingTestDetritus) = tuple()
inorganic_waste(i, j, k, grid, ::NitrogenFixingTestDetritus, bgc, fields, auxiliary_fields) = 0.0
calcium_carbonate_dissolution(i, j, k, grid, ::NitrogenFixingTestDetritus, bgc, fields, auxiliary_fields) = 0.0

fixed_organic_matter(i, j, k, grid, ::NitrogenFixingTestDetritus, bgc, fields, auxiliary_fields, ::Val{element}) where element =
    2 / 3 * nitrogen_fixation(i, j, k, grid, bgc.nutrients.nitrogen.nitrogen_fixation, fields, auxiliary_fields) *
    (N = 1, C = 117 / 16, P = 1 / 16, Fe = 30e-6 / 2 * 117 / 16)[element]

@testset "Nitrogen and oxygen redox" begin
    # PISCES's (NEMO 4.2) stoichiometry, in its carbon units (`trcini_pisces.F90`)
    rno3 = 16 / 117
    o2ut = 138 / 117
    o2nit = 32 / 117
    rdenit = ((o2ut + o2nit) * 0.80 - rno3 - rno3 * 0.60) / rno3
    rdenita = 3 / 5

    # mmol / m³ per mol / L of NEMO's carbon units
    nitrogen_scale = 1e6 * rno3

    # PISCES's `nitrfac` and `nitrfac2` (`p4zint.F90`) from O₂ and NO₃ in mmol / m³
    nitrfac(O₂) = clamp(0.4 * (6e-6 - O₂ / 1e6) / (1e-6 + O₂ / 1e6), 0, 1)
    nitrfac2(NO₃) = clamp((1e-6 - NO₃ / nitrogen_scale) / (1e-6 + NO₃ / nitrogen_scale), 0, 1)

    Δt = 3600 # s, PISCES's time step at BATS

    pisces_oxygen(FT = Float64) = Oxygen(FT; production_oxygen_carbon_ratio = o2ut,
                                             nitrification_oxygen_nitrogen_ratio = o2nit / rno3,
                                             low_oxygen_limit = (0.4 * 6 - 1) / 1.4,
                                             low_oxygen_width = 6 - (0.4 * 6 - 1) / 1.4,
                                             low_oxygen_half_saturation = 1,
                                             limit_plankton_oxygen = false,
                                             denitrification_carbon_nitrogen_ratio = 1 / (rno3 * rdenit),
                                             denitrification_nitrate_threshold = 1e-6 * nitrogen_scale,
                                             nitrate_depletion_timescale = Δt)

    tendency(model, name) = CUDA.@allowscalar model.biogeochemistry(1, 1, 1, model.grid, Val(name), model.clock, fields(model))

    interface_light(grid, surface_PAR) =
        SingleBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; interface_field = ZFaceField(grid))

    grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 10))

    # the plankton are absent unless `P` and `Z` are set, so in the dark only the detritus remineralises
    function redox_model(; nitrogen = NitrateAmmonia(), oxygen = pisces_oxygen(), surface_PAR = 0,
                           O₂, NO₃ = 20, NH₄ = 1, P = 0, Z = 0)

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen),
                                                    plankton = PhytoZoo(grid),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                    inorganic_carbon = CarbonateSystem(; nitrogen_only_alkalinity = true),
                                                    oxygen,
                                                    light_attenuation = interface_light(grid, surface_PAR))

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)
        set!(model; O₂, NO₃, NH₄, P, Z, DOC = 30, DON = 3, rDOC = 40, rDON = 2, POC = 5, DIC = 2000, Alk = 2300)

        return model
    end

    # the carbon remineralised by the plankton or the detritus
    function remineralised_carbon(model, component)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

        return CUDA.@allowscalar inorganic_carbon_waste(1, 1, 1, model.grid, getproperty(bgc, component), bgc, fields(model), aux)
    end

    rate = 5.8e-7

    @testset "PISCES's oxic and anoxic remineralisation (O₂ $O₂, NO₃ $NO₃)" for O₂ in (200, 5, 2, 1.2, 0.5), NO₃ in (20, 0.05, 1e-4)
        model = redox_model(; O₂, NO₃)

        a = nitrfac(O₂)
        C = remineralised_carbon(model, :detritus)

        # p4zrem.F90:117-136, as the NO₃ and O₂ lost per second
        denitrification = min(a * (1 - nitrfac2(NO₃)) * C * rno3 * rdenit, NO₃ / Δt)

        @test tendency(model, :NO₃) ≈ rate * 1 - denitrification rtol = 1e-12
        @test tendency(model, :O₂) ≈ -o2ut * (1 - a) * C - o2nit / rno3 * rate * 1 rtol = 1e-12
    end

    @testset "Plankton respiration takes O₂ however little there is" begin
        reference = redox_model(; O₂ = 0.5, P = 1, Z = 1, oxygen = Oxygen(; low_oxygen_limit = 1, low_oxygen_width = 5, low_oxygen_half_saturation = 1))
        model = redox_model(; O₂ = 0.5, P = 1, Z = 1, oxygen = Oxygen(; low_oxygen_limit = 1, low_oxygen_width = 5, low_oxygen_half_saturation = 1,
                                                                         limit_plankton_oxygen = false))

        plankton_carbon = remineralised_carbon(model, :plankton)

        @test plankton_carbon > 0
        @test tendency(model, :O₂) - tendency(reference, :O₂) ≈ -131 / 122 * plankton_carbon rtol = 1e-9
    end

    @testset "PISCES's nitrification and anammox (O₂ $O₂, NO₃ $NO₃, oxygen limited $limited, anammox $with_anammox)" for
        O₂ in (200, 2, 0.5), NO₃ in (20, 1e-4), limited in (true, false), with_anammox in (true, false)

        nitrogen = NitrateAmmonia(; nitrification_light_limit = HyperbolicLightInhibition(), oxygen_limited_nitrification = limited,
                                    anammox_nitrate_ratio = with_anammox ? rdenita : nothing)

        model = redox_model(; nitrogen, O₂, NO₃, surface_PAR = 30)
        reference = redox_model(; nitrogen = NitrateAmmonia(; nitrification_rate = 0), O₂, NO₃, surface_PAR = 30)

        PAR = CUDA.@allowscalar biogeochemical_auxiliary_fields(model.biogeochemistry).PAR[1, 1, 1]
        a = nitrfac(O₂)

        @test 0 < PAR < 30

        # p4zrem.F90:157-160
        nitrification = rate * 1 * (limited ? 1 - a : 1) / (1 + PAR)
        anammox = with_anammox ? max(0, min(rate * 1 * a, NO₃ / rdenita / Δt)) : 0

        @test tendency(model, :NH₄) - tendency(reference, :NH₄) ≈ -nitrification - anammox rtol = 1e-9
        @test tendency(model, :NO₃) - tendency(reference, :NO₃) ≈ nitrification - rdenita * anammox rtol = 1e-9
        @test tendency(model, :O₂) - tendency(reference, :O₂) ≈ -o2nit / rno3 * nitrification rtol = 1e-9
        @test tendency(model, :Alk) - tendency(reference, :Alk) ≈ -2 * nitrification + (rdenita - 1) * anammox rtol = 1e-9
    end

    @testset "Nitrogen and oxygen budgets (O₂ $O₂)" for O₂ in (200, 2, 0.5)
        nitrogen = NitrateAmmonia(; nitrification_light_limit = HyperbolicLightInhibition(), oxygen_limited_nitrification = true, anammox_nitrate_ratio = rdenita)
        model = redox_model(; nitrogen, O₂, NO₃ = 1, P = 1, Z = 1)

        a = nitrfac(O₂)
        C = remineralised_carbon(model, :detritus)

        denitrification = min(a * (1 - nitrfac2(1)) * C * rno3 * rdenit, 1 / Δt)
        anammox = max(0, min(rate * 1 * a, 1 / rdenita / Δt))

        groups = conserved_tracers(model.biogeochemistry.underlying_biogeochemistry)
        budget(group) = sum(coefficient * tendency(model, name) for (name, coefficient) in pairs(group))

        # the nitrogen of denitrification and anammox is lost to N₂
        @test budget(groups.nitrogen) ≈ -denitrification - (1 + rdenita) * anammox atol = 1e-12 * rate

        # the O₂ which the detritus does not take, and the O₂ the nitrate lost would have given back
        @test budget(groups.oxygen) ≈ o2ut * a * C - o2nit / rno3 * (denitrification + rdenita * anammox) atol = 1e-12 * rate
    end

    @testset "Sea ice concentration $(summary(sea_ice_concentration))" for sea_ice_concentration in (0.3, Field{Center, Center, Nothing}(grid))
        sea_ice_concentration isa Field && set!(sea_ice_concentration, 0.3)

        light_limit = HyperbolicLightInhibition(; sea_ice_concentration)
        nitrogen_fixation = ImplicitNitrogenFixation(; sea_ice_concentration)

        function ammonium_tendency(nitrogen)
            biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                        nutrients = Nutrients(; nitrogen, phosphate = NutrientsModels.PO₄, iron = NutrientsModels.Fe),
                                                        plankton = PhytoZoo(grid),
                                                        light_attenuation = interface_light(grid, 50))

            model = NonhydrostaticModel(grid; biogeochemistry, tracers = :T, advection = nothing)
            set!(model; T = 20, NH₄ = 1, NO₃ = 0.05, PO₄ = 0.02, Fe = 1e-3)

            return tendency(model, :NH₄), CUDA.@allowscalar biogeochemical_auxiliary_fields(model.biogeochemistry).PAR[1, 1, 1]
        end

        # p4zrem.F90:157-158
        reference, PAR = ammonium_tendency(NitrateAmmonia(; nitrification_light_limit = HyperbolicLightInhibition()))
        @test first(ammonium_tendency(NitrateAmmonia(; nitrification_light_limit = light_limit))) ≈ (1 + 0.3 * PAR) * reference rtol = 1e-12

        # p4zsed.F90:224
        reference, _ = ammonium_tendency(NitrateAmmonia(; nitrogen_fixation = ImplicitNitrogenFixation(), nitrification_rate = 0))
        @test reference > 0
        @test first(ammonium_tendency(NitrateAmmonia(; nitrogen_fixation, nitrification_rate = 0))) ≈ 0.7 * reference rtol = 1e-12
    end

    @testset "The detritus may take fixed nitrogen into organic matter" begin
        nitrogen = NitrateAmmonia(; nitrification_rate = 0, nitrogen_fixation = ImplicitNitrogenFixation())

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen, phosphate = NutrientsModels.PO₄, iron = NutrientsModels.Fe),
                                                    detritus = NitrogenFixingTestDetritus(),
                                                    inorganic_carbon = CarbonateSystem(; nitrogen_only_alkalinity = true),
                                                    oxygen = pisces_oxygen(),
                                                    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(50)))

        model = NonhydrostaticModel(grid; biogeochemistry, tracers = :T, advection = nothing)
        set!(model; T = 25, NH₄ = 0.01, NO₃ = 0.01, PO₄ = 0.1, Fe = 1e-3, O₂ = 200, DIC = 2000, Alk = 2300)

        fixed = tendency(model, :NH₄) * 3 # p4zsed.F90:248

        @test fixed > 0
        @test tendency(model, :NO₃) == 0
        @test tendency(model, :DIC) ≈ -2 / 3 * fixed * 117 / 16 rtol = 1e-12 # p4zsed.F90:250
        @test tendency(model, :PO₄) ≈ -2 / 3 * fixed / 16 rtol = 1e-12 # p4zsed.F90:263
        @test tendency(model, :Fe) ≈ -fixed * 117 / 16 * 30e-6 / 3 rtol = 1e-12 # p4zsed.F90:255
        @test tendency(model, :O₂) ≈ ((o2ut + o2nit) * 2 + o2nit) / 3 * fixed / rno3 rtol = 1e-12 # p4zsed.F90:254
        @test tendency(model, :Alk) ≈ fixed / 3 rtol = 1e-12 # p4zsed.F90:249
    end

    @testset "PISCES's nitrogen fixation (T $T, PAR $surface_PAR, NH₄ $NH₄, Fe $Fe)" for
        T in (-2, 15, 28), surface_PAR in (0, 50), NH₄ in (0.01, 1), Fe in (1e-5, 1e-3)

        nitrogen = NitrateAmmonia(; nitrogen_fixation = ImplicitNitrogenFixation())

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen, phosphate = NutrientsModels.PO₄, iron = NutrientsModels.Fe),
                                                    plankton = PhytoZoo(grid),
                                                    oxygen = pisces_oxygen(),
                                                    light_attenuation = interface_light(grid, surface_PAR))

        model = NonhydrostaticModel(grid; biogeochemistry, tracers = :T, advection = nothing)
        set!(model; T, NH₄, NO₃ = 0.05, PO₄ = 0.02, Fe, O₂ = 200)

        PAR = CUDA.@allowscalar biogeochemical_auxiliary_fields(model.biogeochemistry).PAR[1, 1, 1]

        # p4zsed.F90:224-237 in NEMO's units (mol C / L for NH₄, NO₃ and PO₄, mol Fe / L)
        zlight = 1 - exp(-PAR / 30)
        zmudia = max(0, -0.001096 * T^2 + 0.057 * T - 0.637) / rno3
        zdianh4 = NH₄ / nitrogen_scale / (1e-6 + NH₄ / nitrogen_scale)
        zdiano3 = 0.05 / nitrogen_scale / (1e-6 + 0.05 / nitrogen_scale) * (1 - zdianh4)
        ztrfer = Fe / 1e6 / (1.5e-10 + Fe / 1e6)
        ztrpo4 = 0.02 * 117 / 1e6 / (1e-6 + 0.02 * 117 / 1e6)
        nitrpot = zmudia / day * (1 - zdiano3 - zdianh4) * min(ztrfer, ztrpo4) * zlight

        fixation = nitrpot * 2e-7 * nitrogen_scale # mmol N / m³ / s
        nitrification = rate * NH₄

        @test tendency(model, :NH₄) ≈ fixation - nitrification rtol = 1e-12
        @test tendency(model, :O₂) ≈ o2nit / rno3 * (fixation - nitrification) rtol = 1e-12 atol = 1e-12 * nitrification

        # the fixed nitrogen is gained from N₂
        @test tendency(model, :NH₄) + tendency(model, :NO₃) ≈ fixation atol = 1e-12 * nitrification
    end

    @testset "Time stepping a PISCES configuration with $FT" for FT in (Float64, Float32)
        float_grid = RectilinearGrid(architecture, FT; size = (1, 1, 4), extent = (1, 1, 40))

        nitrogen = NitrateAmmonia{FT}(; nitrification_light_limit = HyperbolicLightInhibition(FT),
                                        oxygen_limited_nitrification = true,
                                        anammox_nitrate_ratio = rdenita,
                                        nitrogen_fixation = ImplicitNitrogenFixation(FT))

        biogeochemistry = NutrientsPlanktonDetritus(float_grid;
                                                    nutrients = Nutrients(; nitrogen, phosphate = NutrientsModels.PO₄, iron = NutrientsModels.Fe),
                                                    plankton = PhytoZoo(float_grid),
                                                    oxygen = pisces_oxygen(FT),
                                                    light_attenuation = interface_light(float_grid, 50))

        model = NonhydrostaticModel(float_grid; biogeochemistry, tracers = :T)
        set!(model; T = 20, NO₃ = 1, NH₄ = 0.1, PO₄ = 0.1, Fe = 1e-4, P = 0.5, Z = 0.2, O₂ = 3)

        for _ in 1:3
            time_step!(model, 600)
        end

        @test all(isfinite, Array(interior(model.tracers.O₂)))
        @test eltype(model.tracers.O₂) == FT
    end
end
