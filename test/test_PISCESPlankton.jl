include("dependencies_for_runtests.jl")

using Oceananigans.Biogeochemistry: required_biogeochemical_tracers

# the light, mixed layer, euphotic depth, day length and complexed iron, which other components will provide
function prescribed_environment(grid; PAR = (30, 20, 10), mixed_layer_depth = 30)
    centre(value) = (field = CenterField(grid); set!(field, value); field)
    column(value) = (field = Field{Center, Center, Nothing}(grid); set!(field, value); field)

    return (PAR₁ = centre(z -> PAR[1] * exp(z / 20)), PAR₂ = centre(z -> PAR[2] * exp(z / 10)), PAR₃ = centre(z -> PAR[3] * exp(z / 5)),
            mixed_layer_mean_PAR₁ = centre(PAR[1] / 2), mixed_layer_mean_PAR₂ = centre(PAR[2] / 2), mixed_layer_mean_PAR₃ = centre(PAR[3] / 2),
            mixed_layer_depth = column(mixed_layer_depth), euphotic_depth = column(60), day_length = column(12hours),
            complexed_iron_fraction = centre(0.9))
end

function pisces_column(grid; kwargs...)
    FT = eltype(grid)

    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                nutrients = Nutrients(NitrateAmmonia{FT}(), OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                plankton = PISCESPlankton(grid; latitude = 31.5, kwargs...),
                                                detritus = DissolvedParticulate(grid, :DOC, (:POC, ); open_bottom = false))

    model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), auxiliary_fields = prescribed_environment(grid))

    set!(model; nanoC = 1, nanoChl = 0.2, nanoFe = 2e-5, diatC = 0.5, diatChl = 0.1, diatFe = 1e-5, diatSi = 0.08,
         NO₃ = 1, NH₄ = 0.1, PO₄ = 0.05, Fe = 5e-4, Si = 2, T = 18, S = 35)

    return model
end

total(model, group) = sum(coefficient * sum(Array(interior(model.tracers[name]))) for (name, coefficient) in pairs(group))

@testset "PISCESPlankton" begin
    grid = RectilinearGrid(architecture; size = 8, z = (-100, 0), topology = (Flat, Flat, Bounded))

    @test required_biogeochemical_tracers(PISCESPlankton(grid)) == (:nanoC, :nanoChl, :nanoFe, :diatC, :diatChl, :diatFe, :diatSi)

    model = pisces_column(grid)
    rN, rP = 16 / 117, 1 / 117

    groups = OceanBioME.conserved_tracers(model.biogeochemistry)
    nitrogen, phosphorus, iron, silicon = groups.nitrogen, groups.phosphate, groups.iron, groups.silicate

    # the tracers of each group with their coefficients, where those are not zero
    nonzero(group) = Dict(name => coefficient for (name, coefficient) in pairs(group) if !iszero(coefficient))

    @test nonzero(nitrogen) == Dict(pairs((NO₃ = 1, NH₄ = 1, nanoC = rN, diatC = rN, DOC = rN, POC = rN)))
    @test nonzero(phosphorus) == Dict(pairs((PO₄ = 1, nanoC = rP, diatC = rP, DOC = rP, POC = rP)))
    @test nonzero(iron) == Dict(pairs((Fe = 1, nanoFe = 1, diatFe = 1)))
    @test nonzero(silicon) == Dict(pairs((Si = 1, diatSi = 1)))

    initial = map(group -> total(model, group), (; nitrogen, phosphorus, iron, silicon))

    for _ in 1:5
        time_step!(model, 1hour)
    end

    @test all(map((group, before) -> isapprox(total(model, group), before; rtol = 1e-12), (; nitrogen, phosphorus, iron, silicon), initial))

    # both groups grow, and their cells have been sized from the state of the step before
    @test total(model, (; nanoC = 1)) > 8
    @test all(Array(interior(model.biogeochemistry.underlying_biogeochemistry.plankton.phytoplankton.nano.size.current)) .> 1)

    # the carbon fixation is scaled by the open water fraction
    open_water = pisces_column(grid)
    half_ice = pisces_column(grid; sea_ice_concentration = 0.5)
    tendency(model, name) = CUDA.@allowscalar model.biogeochemistry(1, 1, 4, grid, Val(name), model.clock, merge(model.tracers, model.auxiliary_fields))
    @test tendency(half_ice, :nanoC) ≈ tendency(open_water, :nanoC) / 2

    # the state updates read the biogeochemistry's auxiliary fields in a `HydrostaticFreeSurfaceModel`, which only has
    # those (here the light model's)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(prescribed_environment(grid))
    biogeochemistry = NutrientsPlanktonDetritus(grid; light_attenuation,
                                                nutrients = Nutrients(NitrateAmmonia(), OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                plankton = PISCESPlankton(grid; latitude = 31.5),
                                                detritus = DissolvedParticulate(grid, :DOC, (:POC, ); open_bottom = false))

    hydrostatic = HydrostaticFreeSurfaceModel(grid; biogeochemistry, tracers = (:T, :S), buoyancy = nothing,
                                                    velocities = PrescribedVelocityFields())
    set!(hydrostatic; nanoC = 1, nanoChl = 0.2, nanoFe = 2e-5, diatC = 0.5, diatChl = 0.1, diatFe = 1e-5, diatSi = 0.08,
                      NO₃ = 1, NH₄ = 0.1, PO₄ = 0.05, Fe = 5e-4, Si = 2, T = 18, S = 35)
    time_step!(hydrostatic, 1hour)

    @test all(Array(interior(hydrostatic.biogeochemistry.underlying_biogeochemistry.plankton.phytoplankton.nano.size.next)) .> 1)
end
