include("dependencies_for_runtests.jl")

using Oceananigans: Clock
using Oceananigans.Grids: znode

@testset "External inputs" begin
    grid = RectilinearGrid(architecture; size = (1, 1, 4), x = (0, 1), y = (0, 1), z = (-400, 0))
    clock = Clock(time = 0)

    tracer(value) = (field = CenterField(grid); set!(field, value); field)
    fields = (Fe = tracer(1e-3), PO₄ = tracer(0.05), DOC = tracer(30))

    value(forcing, k) = CUDA.@allowscalar forcing(1, 1, k, grid, clock, fields)
    depth(k) = -znode(1, 1, k, grid, Center(), Center(), Center())

    @testset "DustDissolution" begin
        F₀ = 1e-10 # kg m⁻² s⁻¹
        dissolution = DustDissolution(F₀; mass_fraction = 0.035, molar_mass = 55.85e-6)

        # p4zbc.F90:96,103
        for k in 1:size(grid, 3) - 1
            @test value(dissolution, k) ≈ F₀ * 0.035 / 55.85e-6 * 0.03 / 500 * exp(-depth(k) / 500) rtol = 1e-14
        end

        @test value(dissolution, size(grid, 3)) == 0
        @test value(DustDissolution(F₀; mass_fraction = 0.035, molar_mass = 55.85e-6, top_cell_dissolution = true), size(grid, 3)) ≈
              F₀ * 0.035 / 55.85e-6 * 0.03 / 500 * exp(-depth(size(grid, 3)) / 500) rtol = 1e-14

        shifted = DustDissolution(F₀; mass_fraction = 0.035, molar_mass = 55.85e-6, depth = tracer(123))
        @test value(shifted, 1) ≈ F₀ * 0.035 / 55.85e-6 * 0.03 / 500 * exp(-123 / 500) rtol = 1e-14

        # the dust adds iron below the top cell when time stepped
        biogeochemistry = NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; iron = OceanBioME.Models.NutrientsPlanktonDetritusModels.Fe))
        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing, forcing = (; Fe = Forcing(dissolution; discrete_form = true)))
        time_step!(model, 600)

        iron = Array(interior(model.tracers.Fe))[1, 1, :]
        @test all(iron[1:end-1] .> 0)
        @test iron[end] == 0
    end

    @testset "InorganicParticulateIronSource" begin
        PAR = tracer(20)
        source = InorganicParticulateIronSource(PAR; light_saturation = 30, sea_ice_concentration = 0.25)

        # p4zsed.F90:224,239-240
        @test value(source, 1) ≈ 1.2e-6 / day * 2e-5 / (2e-5 + 1e-3) * (1 - exp(-20 / 30)) * 0.75 rtol = 1e-14
        @test value(InorganicParticulateIronSource(PAR), 1) ≈ value(source, 1) / 0.75 rtol = 1e-14
    end

    @testset "DissolvedOrganicPhosphateRelease" begin
        release = DissolvedOrganicPhosphateRelease()

        # p4zsed.F90:264-265, in phosphorus
        @test value(release, 1) ≈ 0.001 / day / 117 * 30 * (3 / 117) / (3 / 117 + 0.05) rtol = 1e-14
    end
end
