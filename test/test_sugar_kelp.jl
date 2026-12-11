include("dependencies_for_runtests.jl")

using Oceananigans.Architectures: on_architecture
using OceanBioME: conserved_tracers

# the amount of an element in the tracers, where `group` is one of the `conserved_tracers` of the biogeochemistry
sum_tracers(tracers, group) = sum(scale * sum(on_architecture(CPU(), interior(tracers[name]))) for (name, scale) in pairs(group))

@testset "SLatissima particle setup and conservations" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 1))

    particles = SugarKelpParticles(2; grid, advection = nothing)

    @test particles isa BiogeochemicalParticles
    @test particles.biogeochemistry isa SugarKelp
    @test length(particles) == 2

    biogeochemistry = LOBSTER(grid;
                              particles,
                              inorganic_carbon = CarbonateSystem(),
                              detritus = CarbonNitrogenDissolvedParticulate(grid),
                              oxygen = Oxygen())

    tracer_groups = conserved_tracers(biogeochemistry)

    model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing, tracers = (:T, :S))

    set!(model, NO₃ = 10.0, NH₄ = 1.0, DIC = 2000, Alk = 2000, T = 10, S = 35)

    particles.x .= 0.5
    particles.y .= 0.5
    particles.z .= -0.5

    particles.fields.A .= 2
    particles.fields.N .= 1
    particles.fields.C .= 1

    A = on_architecture(CPU(), particles.fields.A)
    N = on_architecture(CPU(), particles.fields.N)
    C = on_architecture(CPU(), particles.fields.C)

    Nₛ = particles.biogeochemistry.structural_nitrogen
    Cₛ = particles.biogeochemistry.structural_carbon
    kₐ = particles.biogeochemistry.structural_dry_weight_per_area

    initial_tracer_N = sum_tracers(model.tracers, tracer_groups.nitrogen)
    initial_kelp_N = sum(A .* kₐ .* (N .+ Nₛ)) / (14 * 0.001)

    initial_tracer_C = sum_tracers(model.tracers, tracer_groups.carbon)
    initial_kelp_C = sum(A .* kₐ .* (C .+ Cₛ)) / (12 * 0.001)

    model.clock.time = 60days # get to a high growth phase

    for _ in 1:10
        time_step!(model, 1)
    end

    # not sure we need to repeat this
    A = on_architecture(CPU(), particles.fields.A)
    N = on_architecture(CPU(), particles.fields.N)
    C = on_architecture(CPU(), particles.fields.C)

    final_tracer_N = sum_tracers(model.tracers, tracer_groups.nitrogen)
    final_kelp_N = sum(A .* kₐ .* (N .+ Nₛ)) / (14 * 0.001)

    final_tracer_C = sum_tracers(model.tracers, tracer_groups.carbon)
    final_kelp_C = sum(A .* kₐ .* (C .+ Cₛ)) / (12 * 0.001)

    # kelp is being integrated
    @test initial_kelp_N != final_kelp_N
    @test initial_kelp_C != final_kelp_C

    # conservaitons
    # (GPU eps is much larger (~10⁻⁷) than on CPU), is this true??? And is this conservation good enough???
    # this is definitly too high since I didn't catch a sign error of an uptake was the wrong way around
    rtol = ifelse(isa(architecture, CPU), max(√eps(initial_tracer_N + initial_kelp_N), √eps(final_tracer_N + final_kelp_N)), 2e-7)
    @test isapprox(initial_tracer_N + initial_kelp_N, final_tracer_N + final_kelp_N; rtol)

    rtol = ifelse(isa(architecture, CPU), max(√eps(initial_tracer_C + initial_kelp_C), √eps(final_tracer_C + final_kelp_C)), 7e-7)
    @test isapprox(initial_tracer_C + initial_kelp_C, final_tracer_C + final_kelp_C; rtol)
end

using OceanBioME.Models.SugarKelpModel: growth, base_growth_limitation, potential_ammonia_uptake

@testset "SLatissima ammonium supported growth" begin
    kelp = SugarKelp()

    Nₘ = kelp.minimum_nitrogen_reserve
    Nₛ = kelp.structural_nitrogen
    kₐ = kelp.structural_dry_weight_per_area

    t, A, C = 60days, 2.0, 0.1
    u = v = w = 0.0

    # with no spare nitrogen reserve, growth is the rate that ammonium uptake can support
    # (Fossberg et al., 2018), not that rate scaled again by the maximum growth rate f
    T, NH₄, N = 10.0, 1.0, Nₘ

    f = base_growth_limitation(kelp, t, A, N, C, T)
    μNH₄ = potential_ammonia_uptake(kelp, NH₄, u, v, w) / kₐ / (N + Nₛ)
    μC = 1 - kelp.minimum_carbon_reserve / C

    @test 0 < μNH₄ < f * μC # i.e. neither the carbon reserve nor f limits this case
    @test growth(kelp, t, A, N, C, T, NH₄, u, v, w) ≈ μNH₄

    # above the upper temperature limit f = 0, so there is no growth (and no NaN from 0/0)
    T, NH₄, N = 25.0, 0.0, 0.015

    @test base_growth_limitation(kelp, t, A, N, C, T) == 0
    @test growth(kelp, t, A, N, C, T, NH₄, u, v, w) == 0
end

using OceanBioME.Particles: particle_diagnostics, compute_particle_tendencies!, compute_particle_diagnostics!

@testset "SLatissima diagnostics" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 1))

    # off by default
    @test isempty(SugarKelpParticles(2; grid, advection = nothing).diagnostics)

    # a subset, and bad requests
    some = SugarKelpParticles(2; grid, advection = nothing, diagnostics = (:growth, :erosion))
    @test keys(some.diagnostics) == (:growth, :erosion)
    @test_throws ArgumentError SugarKelpParticles(2; grid, diagnostics = (:not_a_diagnostic, ))
    @test_throws ArgumentError SugarKelpParticles(2; grid, diagnostics = (:growth, :growth))
    @test_throws ArgumentError SugarKelpParticles(2; grid, diagnostics = "growth")

    particles = SugarKelpParticles(2; grid, advection = nothing, diagnostics = :all)

    @test keys(particles.diagnostics) == particle_diagnostics(particles.biogeochemistry)

    biogeochemistry = LOBSTER(grid;
                              particles,
                              inorganic_carbon = CarbonateSystem(),
                              detritus = CarbonNitrogenDissolvedParticulate(grid),
                              oxygen = Oxygen())

    model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing, tracers = (:T, :S))

    set!(model, NO₃ = 10.0, NH₄ = 1.0, DIC = 2000, Alk = 2000, T = 10, S = 35)
    set!(particles, x = 0.5, y = 0.5, z = -0.5, A = 2, N = 0.015, C = 0.1)

    model.clock.time = 60days

    time_step!(model, 1)

    # the diagnostics are filled in during the step (nitrogen exudation is zero by default
    # because `exudation_redfield_ratio = Inf`)
    filled = Base.structdiff(particles.diagnostics, NamedTuple{(:nitrogen_exudation, )})
    @test all(map(d -> any(!iszero, on_architecture(CPU(), d)), values(filled)))
    @test all(iszero, on_architecture(CPU(), particles.diagnostics.nitrogen_exudation))

    # and, from the same state, the terms rebuild the tendencies
    compute_particle_tendencies!(particles, model)
    compute_particle_diagnostics!(particles, model)

    G = map(g -> on_architecture(CPU(), g), particles.timestepper.tendencies)
    d = map(x -> on_architecture(CPU(), x), particles.diagnostics)
    A, N, C = map(x -> on_architecture(CPU(), x), values(particles.fields))

    Nₛ = particles.biogeochemistry.structural_nitrogen
    Cₛ = particles.biogeochemistry.structural_carbon
    kₐ = particles.biogeochemistry.structural_dry_weight_per_area

    @test G.A ≈ A .* (d.growth .- d.erosion) ./ day
    @test G.N ≈ ((d.nitrate_uptake .+ d.ammonia_uptake .- d.nitrogen_exudation) ./ kₐ .- d.growth .* (N .+ Nₛ)) ./ day
    @test G.C ≈ ((d.photosynthesis .* (1 .- d.carbon_exudation_fraction) .- d.respiration) ./ kₐ .- d.growth .* (C .+ Cₛ)) ./ day

    # and they are written with the particles
    filename = tempname() * ".jld2"
    writer = JLD2Writer(model, (; particles); filename, schedule = IterationInterval(1), overwrite_files = true)
    simulation = Simulation(model; Δt = 1, stop_iteration = model.clock.iteration + 1)
    simulation.output_writers[:particles] = writer
    run!(simulation)

    output = jldopen(filename) do file
        file["timeseries/particles/$(model.clock.iteration)"]
    end

    @test output.growth ≈ on_architecture(CPU(), particles.diagnostics.growth)
    @test haskey(output, :photosynthesis)
end
