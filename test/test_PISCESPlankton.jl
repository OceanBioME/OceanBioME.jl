include("dependencies_for_runtests.jl")

using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels: nutrient_uptake

const NPDModels = OceanBioME.Models.NutrientsPlanktonDetritusModels
using .NPDModels.PlanktonModels: feeding

# the light and complexed iron, which other components will provide
function prescribed_environment(grid; PAR = (30, 20, 10))
    centre(value) = (field = CenterField(grid); set!(field, value); field)

    return (PAR₁ = centre(z -> PAR[1] * exp(z / 20)), PAR₂ = centre(z -> PAR[2] * exp(z / 10)), PAR₃ = centre(z -> PAR[3] * exp(z / 5)),
            complexed_iron_fraction = centre(0.9))
end

function pisces_column(grid; oxygen = nothing, O₂ = 200, kwargs...)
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
                                                                                                  open_bottom = false),
                                                oxygen)

    model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), auxiliary_fields = prescribed_environment(grid))

    state = (nanoC = 1, nanoChl = 0.2, nanoFe = 2e-5, diatC = 0.5, diatChl = 0.1, diatFe = 1e-5, diatSi = 0.08,
             NO₃ = 1, NH₄ = 0.1, PO₄ = 0.05, Fe = 5e-4, Si = 2, T = 18, S = 35, DIC = 2100, Alk = 2350, DOC = 5, POC = 1, GOC = 0.5,
             microzooC = 0.4, mesozooC = 0.3, grazerC = 0.2, sPFe = 5e-6, bPFe = 3e-6, PSi = 0.05, CaCO₃ = 0.1, O₂)

    set!(model; (name => value for (name, value) in pairs(state) if name in keys(model.tracers))...)

    return model
end

total(model, group) = sum(coefficient * sum(Array(interior(model.tracers[name]))) for (name, coefficient) in pairs(group))

@testset "PISCESPlankton" begin
    grid = RectilinearGrid(architecture; size = 8, z = (-100, 0), topology = (Flat, Flat, Bounded))

    @test required_biogeochemical_tracers(PISCESPlankton(grid)) == (:nanoC, :nanoChl, :nanoFe, :diatC, :diatChl, :diatFe, :diatSi, :microzooC, :mesozooC)

    model = pisces_column(grid)
    rN, rP = 16 / 117, 1 / 117

    # a detritus which does not carry the iron and silica of the losses
    @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients = Nutrients(NitrateAmmonia(), OceanBioME.PO₄, OceanBioME.Fe, OceanBioME.Si),
                                                               plankton = PISCESPlankton(grid; latitude = 31.5),
                                                               detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC)))

    groups = OceanBioME.conserved_tracers(model.biogeochemistry)
    microzoo, mesozoo = model.biogeochemistry.underlying_biogeochemistry.plankton.zooplankton

    # the tracers of each group with their coefficients, where those are not zero
    nonzero(group) = Dict(name => coefficient for (name, coefficient) in pairs(group) if !iszero(coefficient))
    organic(r) = (nanoC = r, diatC = r, microzooC = r, mesozooC = r, DOC = r, POC = r, GOC = r)

    @test nonzero(groups.carbon) == Dict(pairs(merge(organic(1), (DIC = 1, CaCO₃ = 1))))
    @test nonzero(groups.nitrogen) == Dict(pairs(merge(organic(rN), (NO₃ = 1, NH₄ = 1))))
    @test nonzero(groups.phosphate) == Dict(pairs(merge(organic(rP), (; PO₄ = 1))))
    @test nonzero(groups.iron) == Dict(pairs((Fe = 1, nanoFe = 1, diatFe = 1, microzooC = microzoo.iron_ratio, mesozooC = mesozoo.iron_ratio,
                                              sPFe = 1, bPFe = 1)))
    @test nonzero(groups.silicate) == Dict(pairs((Si = 1, diatSi = 1, PSi = 1)))

    # the plankton, with grazing, conserve every element in every cell, with the particulate iron and biogenic silica the
    # detritus carries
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
        scale = abs(tendency(:nanoC, k)) + abs(tendency(:diatC, k)) + abs(tendency(:microzooC, k)) + abs(tendency(:mesozooC, k))

        @test all(abs.((carbon, nitrogen, phosphorus)) .< 1e-12 * scale)
        # the regularisation of the ratio of the iron to the carbon the zooplankton eat releases up to itself of iron
        @test abs(iron) < microzoo.ingestion_regularisation + mesozoo.ingestion_regularisation + 1e-12 * scale * 1e-4
        @test abs(silicon) < 1e-12 * scale
    end

    # the nanophytoplankton calcify with their losses and when they are grazed
    @test CUDA.@allowscalar(NPDModels.InorganicCarbonModels.biological_calcium_carbonate_precipitation(1, 1, 4, grid, npd.plankton, npd, fields, fields)) > 0

    for _ in 1:5
        time_step!(model, 1hour)
    end

    # both groups grow, and their cells have been sized from the state of the step before
    @test total(model, (; nanoC = 1)) > 8
    @test all(Array(interior(model.biogeochemistry.underlying_biogeochemistry.plankton.phytoplankton.nano.size.current)) .> 1)

    # a grazer of one class of particles grazes it at its maximum rate times its saturation by the food above the thresholds
    grazer = FoodQualityHeterotroph(preferences = (; POC = 2), thresholds = (; POC = 0.1), interference = nothing, refuge = nothing)
    model = pisces_column(grid; zooplankton = (; grazer))
    fields = merge(model.tracers, model.auxiliary_fields)
    npd = model.biogeochemistry.underlying_biogeochemistry
    F = 2 * (1 - 0.1)
    F′ = F - min(grazer.food_threshold, F / 2)
    expected = grazer.maximum_grazing_rate * exp(grazer.temperature_sensitivity * 18) * F′ / (grazer.grazing_half_saturation + F′)
    weight = 2 * (1 - 0.1)^2
    @test CUDA.@allowscalar(feeding(1, 1, 4, grid, npd.plankton.zooplankton.grazer, npd, fields, fields)).grazed.POC ≈
          expected * 0.2 * weight / (weight + grazer.food_regularisation) rtol = 1e-12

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

# The feeding of a zooplankton written out from its description, for the prey concentrations `c`, the nitrogen,
# iron and silicon ratios and calcifying fractions `q` of its prey, the sinking speeds `w` of the particles, and the
# sizes `s` of the phytoplankton
function expected_feeding(z, Z, T, c, q, w, s, anoxic, K, threshold, ε)
    tf = exp(z.temperature_sensitivity * T)
    keys_ = keys(z.preferences)

    refuge(key) = if !isnothing(z.refuge) && key == :diat
        e = max(-25, (0.53 * (s.diat - 3)^2 - 3.25) / (s.diat - 1)) + 1
        exp(-0.48 * log(s.diat)) * (1 - (10^e - 2^e) / (10^e - 1))
    else
        1
    end

    F = NamedTuple{keys_}(map(key -> refuge(key) * max(c[key] - z.thresholds[key], 0), keys_))
    food = sum(z.preferences[key] * F[key] for key in keys_)
    F′ = max(0, food - min(z.food_threshold, food / 2))
    saturation = F′ / (z.grazing_half_saturation + F′)
    σ = z.minimum_feeding_window + z.feeding_window_increase * (1 - saturation^2 / (0.05^2 + saturation^2))
    d = exp(-(z.interference.log_size_ratio + log(s.nano) - log(s.diat))^2 / σ^2)
    normaliser = z.interference.normalised ? 1 + d : 1

    weight(key) = key == :nano ? z.preferences.nano * F.nano * (F.nano + d * F.diat) / normaliser :
                  key == :diat ? z.preferences.diat * F.diat * (F.diat + d * F.nano) / normaliser :
                                 z.preferences[key] * F[key]^2

    weights = NamedTuple{keys_}(map(weight, keys_))
    G = z.maximum_grazing_rate * tf * (1 - anoxic) * Z * saturation
    regular = map(wᵢ -> G * wᵢ / (sum(weights) + z.food_regularisation), weights)

    ff = (small = 0.0, large = 0.0, fragmentation = 0.0, small_iron = 0.0, large_iron = 0.0, dissolved_calcite = 0.0)
    share = 0.0

    if !isnothing(z.flux_feeding)
        r = z.flux_feeding.rate
        small = r * w.POC * tf * (1 - anoxic) * c.POC * Z
        large = r * w.GOC * tf * (1 - anoxic) * c.GOC * Z
        share = (small + large) / (z.ingestion_regularisation + sum(regular) + small + large)
        silica = c.PSi / (c.GOC + ε)
        fragmentation = share * r * w.GOC * c.GOC * Z * (0.4 + 3.6 * silica^2 / (1 + silica^2))
        ff = (small = share * small, large = share * large, fragmentation,
              small_iron = share * small * q.iron.POC, large_iron = share * large * q.iron.GOC,
              dissolved_calcite = share * large * (1 - z.undissolved_calcite_fraction) * c.CaCO₃ / (c.GOC + ε))
    end

    grazed = map(g -> (1 - share) * g, regular)
    carbon = sum(grazed) + ff.small + ff.large
    nitrogen = sum(grazed[key] * get(q.nitrogen, key, 1) for key in keys_) + ff.small + ff.large
    iron = sum(grazed[key] * q.iron[key] for key in keys_) + ff.small_iron + ff.large_iron

    δ = z.ingestion_regularisation
    quality = min(1, (nitrogen + δ) / (carbon + δ), (iron + δ) / (carbon + δ) / z.iron_ratio)
    β = z.maximum_growth_efficiency - z.minimum_growth_efficiency
    efficiency = (z.minimum_growth_efficiency + β / (1 + z.food_quantity_sensitivity * food * β)) * quality *
                 (0.5 + 0.5 * 2 * quality / (1 + quality))

    Z′ = max(Z - threshold, 0)
    linear = z.linear_mortality_rate * tf * Z′ * (Z / (K + Z) + 3 * anoxic)
    quadratic = z.quadratic_mortality_rate * tf * Z′ * Z * (1 - anoxic)
    u, e = z.unassimilated_fraction, z.maximum_growth_efficiency
    eaten_by_predators = z.predator_closure ? quadratic * (1 - e - u) / (1 - e) : 0.0
    dead = (z.predator_closure ? quadratic * u / (1 - e) : quadratic) + linear

    return (; grazed, ff, assimilated = efficiency * carbon, mortality = linear + quadratic,
            respired = carbon * (1 - efficiency - u) + eaten_by_predators, particles = carbon * u + dead,
            calcite = z.undissolved_calcite_fraction * sum(grazed[key] * get(q.calcification, key, 0) for key in keys_))
end

# NEMO's anoxic fraction `nitrfac` (p4zlim.F90:296-297)
nemo_anoxic_fraction(O₂, oxymin) = min(1, max(0, 0.4 * (6 - O₂) / (oxymin + O₂)))

@testset "PISCESPlankton zooplankton" begin
    # in oxygenated water and in water low in oxygen, with NEMO's oxygen (as `pisces_oxygen` in the regression)
    for FT in (Float64, Float32), O₂ in (200, 3.6)
        grid = RectilinearGrid(architecture, FT; size = 4, z = (-100, 0), topology = (Flat, Flat, Bounded))
        oxymin = 1
        limit = (0.4 * 6 - oxymin) / 1.4
        oxygen = Oxygen(FT; low_oxygen_limit = limit, low_oxygen_width = 6 - limit, low_oxygen_half_saturation = oxymin)
        model = pisces_column(grid; oxygen, O₂)
        npd = model.biogeochemistry.underlying_biogeochemistry
        p = npd.plankton

        set!(p.phytoplankton.nano.size.current, 1.4)
        set!(p.phytoplankton.diat.size.current, 2.3)

        fields = merge(model.tracers, model.auxiliary_fields)
        k = 3
        c = map(name -> Float64(Array(interior(fields[name]))[1, 1, k]), (nano = :nanoC, diat = :diatC, microzoo = :microzooC, POC = :POC, GOC = :GOC, PSi = :PSi, CaCO₃ = :CaCO₃))
        s = (nano = 1.4, diat = 2.3)
        w = map(class -> -Float64(Array(interior(npd.detritus.sinking.sinking_speeds[class].w))[1, 1, k]), (POC = :POC, GOC = :GOC))

        PM = NPDModels.PlanktonModels
        nitrogen = CUDA.@allowscalar (nano = PM.prey_nitrogen_quota(1, 1, k, grid, p.phytoplankton.nano, npd, fields, fields),
                                      diat = PM.prey_nitrogen_quota(1, 1, k, grid, p.phytoplankton.diat, npd, fields, fields))
        calcification = CUDA.@allowscalar (; nano = PM.prey_calcification(1, 1, k, grid, p.phytoplankton.nano, npd, fields, fields))
        ε = p.concentration_regularisation
        iron = (nano = 2e-5 / (1 + ε), diat = 1e-5 / (0.5 + ε), microzoo = p.zooplankton.microzoo.iron_ratio, POC = 5e-6 / (1 + ε), GOC = 3e-6 / (0.5 + ε))
        q = (; nitrogen, iron, calcification)

        for (key, Z) in ((:microzoo, 0.4), (:mesozoo, 0.3))
            z = getproperty(p.zooplankton, key)
            f = CUDA.@allowscalar feeding(1, 1, k, grid, z, npd, fields, fields)
            expected = expected_feeding(z, Z, 18, c, q, w, s, nemo_anoxic_fraction(O₂, oxymin), p.mortality_half_saturation, p.mortality_threshold, ε)

            for prey in keys(z.preferences)
                @test getproperty(f.grazed, prey) ≈ getproperty(expected.grazed, prey) rtol = 10eps(FT)
            end

            for flux in keys(expected.ff)
                @test getproperty(f.ff, flux) ≈ getproperty(expected.ff, flux) rtol = 10eps(FT) atol = 10eps(FT) * f.ff.large
            end

            # its growth is the difference of these, which nearly cancel in places
            @test f.assimilated ≈ expected.assimilated rtol = 100eps(FT)
            @test f.mortality ≈ expected.mortality rtol = 100eps(FT)
            @test f.respired ≈ expected.respired rtol = 100eps(FT)
            @test f.particles ≈ expected.particles rtol = 100eps(FT)
            @test f.calcite ≈ expected.calcite rtol = 100eps(FT)
            @test typeof(f.growth) == FT
        end
    end
end
