include("dependencies_for_runtests.jl")

using OceanBioME.Models.NutrientsPlanktonDetritusModels: Abiotic
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: NutrientsModels
using Oceananigans.Advection: UpwindBiased
using Oceananigans.Models: fields

@testset "MetamodelBurialSediment" begin
    rno3 = 16 / 117
    o2ut = 138 / 117
    o2nit = 32 / 117
    rdenit = ((o2ut + o2nit) * 0.80 - rno3 - rno3 * 0.60) / rno3
    Δt = 3600

    oxygen(FT = Float64) = Oxygen(FT; production_oxygen_carbon_ratio = o2ut, nitrification_oxygen_nitrogen_ratio = 2,
                                      low_oxygen_limit = 1, low_oxygen_width = 5, low_oxygen_half_saturation = 1,
                                      denitrification_carbon_nitrogen_ratio = 1 / (rno3 * rdenit),
                                      denitrification_nitrate_threshold = rno3, nitrate_depletion_timescale = Δt)

    small_speed, large_speed = 2 / day, 50 / day

    function sediment_model(grid; sediment = true, Ω = 0.9, O₂ = 150, NO₃ = 30, POC = 2, GOC = 1, CaCO₃ = 0.5, PSi = 0.2, sPFe = 1e-3, bPFe = 5e-4)
        FT = eltype(grid)

        saturation = CenterField(grid)
        set!(saturation, Ω)

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    plankton = Abiotic(),
                                                    nutrients = Nutrients(; nitrogen = OceanBioME.NitrateAmmonia{FT}(; nitrification_rate = 0),
                                                                            phosphate = NutrientsModels.PO₄, silicate = NutrientsModels.Si),
                                                    detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                                                                    dissolved_remineralisation_rate = 0,
                                                                                    particulate_remineralisation_rate = (0, 0),
                                                                                    sinking_speeds = (small_speed, large_speed),
                                                                                    particulate_iron = (POC = :sPFe, GOC = :bPFe),
                                                                                    biogenic_silica = (GOC = :PSi,)),
                                                    inorganic_carbon = ExplicitCalciumCarbonate(grid; prescribed_saturation = saturation,
                                                                                                      calcium_carbonate_dissolution_rate = 0,
                                                                                                      calcium_carbonate_sinking_speed = large_speed,
                                                                                                      nitrogen_only_alkalinity = true),
                                                    oxygen = oxygen(FT),
                                                    sediment = sediment ? MetamodelBurialSediment(grid) : nothing,
                                                    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(0)))

        model = NonhydrostaticModel(grid; biogeochemistry, advection = UpwindBiased(order = 1))
        set!(model; O₂, NO₃, NH₄ = 1, PO₄ = 1, Si = 10, DOC = 5, POC, GOC, CaCO₃, PSi, sPFe, bPFe, DIC = 2100, Alk = 2300)

        return model
    end

    grid = RectilinearGrid(architecture; size = (1, 1, 3), x = (0, 1), y = (0, 1), z = (-4000, 0))
    Δz = 4000 / 3

    floor_tendency(model, name) = CUDA.@allowscalar model.timestepper.Gⁿ[name][1, 1, 1]
    sediment_tendency(model, reference, name) = floor_tendency(model, name) - floor_tendency(reference, name)

    @testset "Returns to the floor cell (O₂ $O₂, NO₃ $NO₃, Ω $Ω)" for (O₂, NO₃, Ω) in ((150, 30, 0.9), (150, 0.2, 1.2), (3, 30, 0.6), (0.5, 1e-3, 1))
        model = sediment_model(grid; O₂, NO₃, Ω)
        reference = sediment_model(grid; sediment = false, O₂, NO₃, Ω)

        # p4zsed.F90:107-206, in carbon units except the oxygen, nitrate and depth
        F = 2 * small_speed + 1 * large_speed # mmol C m⁻² s⁻¹
        e = 0.02 + 0.08 * (F * day)^2 / (7 + F * day)^2 * min(4000 / 1000, 1)
        zflx = log10(max(1e-3, F * 1e3 * 86400 / 1e4))
        zo2 = log10(max(10, O₂))
        zno3 = log10(max(1, NO₃))
        zdenit2d = 10^(-2.2567 - 1.185 * zflx - 0.221 * zflx^2 - 0.3995 * zno3 * zo2 + 1.25 * zno3 + 0.4721 * zo2 - 0.0996 * log10(4000) + 0.4256 * zflx * zo2)
        zpdenit = min(0.5 * NO₃ / rno3 / rdenit * Δz / Δt, zdenit2d * F * (1 - e))
        z1pdenit = F * (1 - e) - zpdenit
        nitrfac = clamp(0.4 * (6 - O₂) / (1 + O₂), 0, 1)
        zolimit = min(O₂ / o2ut * Δz / Δt, z1pdenit * (1 - nitrfac))
        u = clamp(1 - Ω, -0.1, 0.2)
        dissolved_calcite = 0.99 * (0.3 + 0.7 * min(1, (0.1 + u) / (0.5 - u))) * 0.5 * large_speed

        # `Abiotic`'s ratios of nitrogen and phosphorus to carbon
        N = 16 / 106
        P = 1 / 106

        @test sediment_tendency(model, reference, :DOC) * Δz ≈ z1pdenit - zolimit rtol = 1e-12
        @test sediment_tendency(model, reference, :NH₄) * Δz ≈ N * (zpdenit + zolimit) rtol = 1e-12
        @test sediment_tendency(model, reference, :PO₄) * Δz ≈ P * (zpdenit + zolimit) rtol = 1e-12
        @test sediment_tendency(model, reference, :NO₃) * Δz ≈ -rno3 * rdenit * zpdenit rtol = 1e-12
        @test sediment_tendency(model, reference, :O₂) * Δz ≈ -o2ut * zolimit rtol = 1e-12 atol = 1e-20
        @test sediment_tendency(model, reference, :DIC) * Δz ≈ zpdenit + zolimit + dissolved_calcite rtol = 1e-12
        @test sediment_tendency(model, reference, :Alk) * Δz ≈ N * (zpdenit + zolimit) + rno3 * rdenit * zpdenit + 2 * dissolved_calcite rtol = 1e-12
        @test sediment_tendency(model, reference, :Si) * Δz ≈ 0.97 * 0.2 * large_speed rtol = 1e-12

        for name in (:POC, :GOC, :CaCO₃, :PSi, :sPFe, :bPFe)
            @test sediment_tendency(model, reference, name) == 0
        end
    end

    @testset "Budgets close with the sediment" begin
        model = sediment_model(grid)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        diagnostics = map(burial_diagnostics(model)) do diagnostic
            field = Field(diagnostic)
            compute!(field)
            CUDA.@allowscalar field[1, 1, 1]
        end

        column_total(names, coefficients = map(_ -> 1, names)) =
            sum(coefficient * sum(Array(interior(model.timestepper.Gⁿ[name]))) * Δz for (name, coefficient) in zip(names, coefficients))

        N = 16 / 106
        P = 1 / 106

        @test diagnostics.POC_burial > 0
        @test diagnostics.CaCO₃_burial > 0

        carbon = column_total((:DIC, :DOC, :POC, :GOC, :CaCO₃))
        @test carbon ≈ -(diagnostics.POC_burial + diagnostics.CaCO₃_burial) rtol = 1e-10

        nitrogen = column_total((:NO₃, :NH₄, :DOC, :POC, :GOC), (1, 1, N, N, N))
        @test nitrogen ≈ -(N * diagnostics.POC_burial + rno3 * rdenit * diagnostics.sedimentary_denitrification) rtol = 1e-10

        phosphorus = column_total((:PO₄, :DOC, :POC, :GOC), (1, P, P, P))
        @test phosphorus ≈ -P * diagnostics.POC_burial rtol = 1e-10

        @test diagnostics.silica_floor_flux ≈ 0.2 * large_speed rtol = 1e-12
        @test column_total((:Si, :PSi)) ≈ -diagnostics.silica_burial rtol = 1e-10
        @test column_total((:Si,)) ≈ (1 - 0.03) * diagnostics.silica_floor_flux rtol = 1e-12

        @test diagnostics.PFe_floor_flux ≈ 1e-3 * small_speed + 5e-4 * large_speed rtol = 1e-12
        @test column_total((:sPFe, :bPFe)) ≈ -diagnostics.Fe_burial rtol = 1e-10

        @test diagnostics.POC_floor_flux ≈ 2 * small_speed + large_speed rtol = 1e-12
        @test diagnostics.POC_floor_flux ≈ diagnostics.POC_burial + diagnostics.sedimentary_denitrification +
                                           diagnostics.oxic_remineralisation + diagnostics.returned_organic_carbon rtol = 1e-12
    end

    @testset "Time stepping with $FT" for FT in (Float64, Float32)
        float_grid = RectilinearGrid(architecture, FT; size = (1, 1, 3), x = (0, 1), y = (0, 1), z = (-4000, 0))
        model = sediment_model(float_grid)

        for _ in 1:3
            time_step!(model, 600)
        end

        @test all(isfinite, Array(interior(model.tracers.DOC)))
        @test eltype(model.tracers.DOC) == FT
    end
end
