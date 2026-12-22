include("dependencies_for_runtests.jl")

using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels: nutrient_uptake

# the light and complexed iron, which other components will provide
function prescribed_environment(grid; PAR = (30, 20, 10))
    centre(value) = (field = CenterField(grid); set!(field, value); field)

    return (PAR₁ = centre(z -> PAR[1] * exp(z / 20)), PAR₂ = centre(z -> PAR[2] * exp(z / 10)), PAR₃ = centre(z -> PAR[3] * exp(z / 5)),
            complexed_iron_fraction = centre(0.9))
end

function pisces_column(grid; kwargs...)
    FT = eltype(grid)

    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                nutrients = Nutrients(NitrateAmmonia{FT}(), OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                plankton = PISCESPlankton(grid; latitude = 31.5, euphotic_depth = 60, day_length = 12hours,
                                                                          mixed_layer = MixedLayerProperties(grid; depth = 30, averaged_fields = (:PAR₁, :PAR₂, :PAR₃)),
                                                                          kwargs...),
                                                detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); open_bottom = false,
                                                                                particulate_iron = (POC = :sPFe, GOC = :bPFe),
                                                                                biogenic_silica = (GOC = :PSi,)),
                                                inorganic_carbon = ExplicitCalciumCarbonate(grid; prescribed_saturation = CenterField(grid),
                                                                                                  open_bottom = false))

    model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), auxiliary_fields = prescribed_environment(grid))

    set!(model; nanoC = 1, nanoChl = 0.2, nanoFe = 2e-5, diatC = 0.5, diatChl = 0.1, diatFe = 1e-5, diatSi = 0.08,
         NO₃ = 1, NH₄ = 0.1, PO₄ = 0.05, Fe = 5e-4, Si = 2, T = 18, S = 35, DIC = 2100, Alk = 2350, DOC = 5, POC = 1, GOC = 0.5,
         sPFe = 5e-6, bPFe = 3e-6, PSi = 0.05)

    return model
end

total(model, group) = sum(coefficient * sum(Array(interior(model.tracers[name]))) for (name, coefficient) in pairs(group))

@testset "PISCESPlankton" begin
    grid = RectilinearGrid(architecture; size = 8, z = (-100, 0), topology = (Flat, Flat, Bounded))

    @test required_biogeochemical_tracers(PISCESPlankton(grid)) == (:nanoC, :nanoChl, :nanoFe, :diatC, :diatChl, :diatFe, :diatSi)

    model = pisces_column(grid)
    rN, rP = 16 / 117, 1 / 117

    # a detritus which does not carry the iron and silica of the losses
    @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients = Nutrients(NitrateAmmonia(), OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                               plankton = PISCESPlankton(grid; latitude = 31.5),
                                                               detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC)))

    groups = OceanBioME.conserved_tracers(model.biogeochemistry)

    # the tracers of each group with their coefficients, where those are not zero
    nonzero(group) = Dict(name => coefficient for (name, coefficient) in pairs(group) if !iszero(coefficient))
    organic(r) = (nanoC = r, diatC = r, DOC = r, POC = r, GOC = r)

    @test nonzero(groups.carbon) == Dict(pairs(merge(organic(1), (DIC = 1, CaCO₃ = 1))))
    @test nonzero(groups.nitrogen) == Dict(pairs(merge(organic(rN), (NO₃ = 1, NH₄ = 1))))
    @test nonzero(groups.phosphate) == Dict(pairs(merge(organic(rP), (; PO₄ = 1))))
    @test nonzero(groups.iron) == Dict(pairs((Fe = 1, nanoFe = 1, diatFe = 1, sPFe = 1, bPFe = 1)))
    @test nonzero(groups.silicate) == Dict(pairs((Si = 1, diatSi = 1, PSi = 1)))

    # the plankton conserve every element in every cell, with the particulate iron and biogenic silica the detritus carries
    fields = merge(model.tracers, model.auxiliary_fields)
    npd = model.biogeochemistry.underlying_biogeochemistry
    tendency(name, k) = CUDA.@allowscalar model.biogeochemistry(1, 1, k, grid, Val(name), model.clock, fields)
    budget(group, k) = sum(coefficient * tendency(name, k) for (name, coefficient) in pairs(group))

    for k in 1:size(grid, 3)
        carbon = budget(groups.carbon, k)
        nitrogen = budget(groups.nitrogen, k)
        phosphorus = budget(groups.phosphate, k)
        iron = budget(groups.iron, k)
        silicon = budget(groups.silicate, k)
        scale = abs(tendency(:nanoC, k)) + abs(tendency(:diatC, k))

        @test all(abs.((carbon, nitrogen, phosphorus)) .< 1e-12 * scale)
        @test abs(iron) < 1e-12 * scale * 1e-4
        @test abs(silicon) < 1e-12 * scale
    end

    # the nanophytoplankton calcify with their losses
    @test tendency(:CaCO₃, 4) > 0

    for _ in 1:5
        time_step!(model, 1hour)
    end

    # both groups grow, and their cells have been sized from the state of the step before
    @test total(model, (; nanoC = 1)) > 8
    @test all(Array(interior(model.biogeochemistry.underlying_biogeochemistry.plankton.phytoplankton.nano.size.current)) .> 1)

    # the carbon fixation is scaled by the open water fraction
    open_water = pisces_column(grid)
    half_ice = pisces_column(grid; sea_ice_concentration = 0.5)
    fixation(model) = CUDA.@allowscalar nutrient_uptake(1, 1, 4, grid, model.biogeochemistry.underlying_biogeochemistry.plankton,
                                      model.biogeochemistry.underlying_biogeochemistry, merge(model.tracers, model.auxiliary_fields),
                                      merge(model.tracers, model.auxiliary_fields))
    @test fixation(half_ice) ≈ fixation(open_water) / 2

    # the state updates read the biogeochemistry's auxiliary fields in a `HydrostaticFreeSurfaceModel`, which only has
    # those (here the light model's)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(prescribed_environment(grid))
    biogeochemistry = NutrientsPlanktonDetritus(grid; light_attenuation,
                                                nutrients = Nutrients(NitrateAmmonia(), OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                plankton = PISCESPlankton(grid; latitude = 31.5, euphotic_depth = 60, day_length = 12hours,
                                                                          mixed_layer = MixedLayerProperties(grid; depth = 30, averaged_fields = (:PAR₁, :PAR₂, :PAR₃))),
                                                detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); open_bottom = false,
                                                                                particulate_iron = (POC = :sPFe, GOC = :bPFe),
                                                                                biogenic_silica = (GOC = :PSi,)),
                                                inorganic_carbon = ExplicitCalciumCarbonate(grid; prescribed_saturation = CenterField(grid),
                                                                                                  open_bottom = false))

    hydrostatic = HydrostaticFreeSurfaceModel(grid; biogeochemistry, tracers = (:T, :S), buoyancy = nothing,
                                                    velocities = PrescribedVelocityFields())
    set!(hydrostatic; nanoC = 1, nanoChl = 0.2, nanoFe = 2e-5, diatC = 0.5, diatChl = 0.1, diatFe = 1e-5, diatSi = 0.08,
                      NO₃ = 1, NH₄ = 0.1, PO₄ = 0.05, Fe = 5e-4, Si = 2, T = 18, S = 35, DIC = 2100, Alk = 2350)
    time_step!(hydrostatic, 1hour)

    @test all(Array(interior(hydrostatic.biogeochemistry.underlying_biogeochemistry.plankton.phytoplankton.nano.size.next)) .> 1)
end
