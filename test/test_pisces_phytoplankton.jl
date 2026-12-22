include("dependencies_for_runtests.jl")

using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels:
    size_scaled_half_saturation, preferential_nitrogen_limitation, iron_uptake_limitation, iron_quota_limitation,
    size_from_biomass, size_from_growth, day_length_factors, light_limited_growth, chlorophyll_production,
    iron_uptake, optimal_silicon_ratio, nitrogen_quota_proxy, phytoplankton_mortality

@testset "PISCES phytoplankton kernels" begin
    for FT in (Float32, Float64)
        @testset "$FT" begin
            K = FT(1)
            ε = FT(1e-10)
            ε₀ = FT(1e-16)

            @test size_scaled_half_saturation(K, FT(2)) ≈ 2^FT(0.81)

            only_ammonium = preferential_nitrogen_limitation(zero(FT), FT(3), K, ε₀)
            @test only_ammonium.nitrate == 0
            @test only_ammonium.ammonium ≈ 3 / 4

            # with as much nitrate as ammonium the ammonium is preferred fivefold
            even = preferential_nitrogen_limitation(FT(1), FT(1), K, ε₀)
            @test even.ammonium ≈ 5 * even.nitrate
            @test even.ammonium + even.nitrate ≈ 2 / 3

            # the optimal allocation is a half where the iron is at its half saturation
            @test iron_uptake_limitation(K, K) ≈ 1 / 4

            Lᶠᵉ = iron_quota_limitation(FT(15e-6), one(FT), zero(FT), zero(FT), zero(FT), FT(10e-6), ε)
            @test Lᶠᵉ.minimum_quota == 0
            @test Lᶠᵉ.limitation ≈ 3 / 2

            @test size_from_biomass(FT(0.5), K, FT(3)) == 1
            @test size_from_biomass(FT(2), K, FT(3)) ≈ 2
            @test size_from_growth(one(FT), FT(1e-5), FT(1e-5), FT(3), ε₀) ≈ 3

            f = day_length_factors(FT(12), FT(100), FT(50), FT(70), ε₀)
            @test f.chlorophyll ≈ 1 / 2
            @test f.production ≈ 1 - exp(-FT(0.26) * 12)

            μᵐᵃˣ = FT(1e-5)
            μ = light_limited_growth(μᵐᵃˣ, FT(2 / 86400), FT(1.033 / 86400), one(FT), FT(0.2), FT(1e6), FT(1e6), f, ε)
            @test μ.production ≈ μᵐᵃˣ * f.production
            @test μ.chlorophyll ≈ μᵐᵃˣ

            @test chlorophyll_production(FT(2), zero(FT), one(FT), μ.αθ, FT(10), f.chlorophyll, FT(0.003), FT(0.033), ε) ≈ 12 * 2 * FT(0.003)

            # no iron is taken up above the maximum quota
            @test iron_uptake(FT(70e-6), one(FT), μᵐᵃˣ, zero(FT), one(FT), FT(0.5), FT(20e-6), FT(60e-6), ε, ε₀) == 0

            # nor silicon by diatoms above three times their mean ratio raised by the silicate
            @test optimal_silicon_ratio(FT(8), one(FT), one(FT), μᵐᵃˣ, μᵐᵃˣ, one(FT), false, one(FT), FT(8), FT(20), FT(0.13), ε, ε₀) == 0

            @test nitrogen_quota_proxy(one(FT), μᵐᵃˣ / 2, μᵐᵃˣ, ε₀) == 1

            # nutrient replete cells do not aggregate
            m = phytoplankton_mortality(FT(2), one(FT), one(FT), FT(1e-7), FT(1e-7), FT(0.1), FT(1e-3))
            @test m.aggregation == 0
            @test m.linear ≈ 1e-7 * (2 - 1e-3) / (0.1 + 2) * 2

            @test typeof(μ.production) == typeof(m.linear) == FT
        end
    end
end
