include("dependencies_for_runtests.jl")

using OceanBioME: conserved_tracers
using OceanBioME.Models.NutrientsPlanktonDetritusModels: InstantRemineralisationDetritus, 
                                                         CarbonNitrogenDissolvedParticulate
using Oceananigans, CUDA, Random

Random.seed!(42)

grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 2))

test_models = []

light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100))

using CUDA
using OceanBioME: conserved_tracers

function get_conservation_values(bgc, fields, transform = identity)
    tracer_groups = conserved_tracers(bgc)

    conserved_values = NamedTuple()

    for (group_name, group) in pairs(tracer_groups)
        value = 0.0

        for (name, sf) in pairs(group)
            value += transform(sf * (CUDA.@allowscalar first(Field(Integral(fields[name])))))
        end

        conserved_values = merge(conserved_values, NamedTuple{(group_name,)}((value, )))
    end

    return conserved_values
end

# everything should be fine as long as everythings positive right???
set_default!(model) = [set!(tracer, rand()*10) for tracer in model.tracers]

function check_stepped(model)
    set_default!(model)
    initial_values = NamedTuple(name => CUDA.@allowscalar model.tracers[name][1, 1, 1]
                                for name in keys(model.tracers))
    time_step!(model, 1)
    for (name, initial) in pairs(initial_values)
        if !iszero(initial)
            @test CUDA.@allowscalar model.tracers[name][1, 1, 1] != initial
        end
    end

    return nothing
end

function check_conservations(model, n_timesteps = 100)
    set_default!(model)

    initial_values = get_conservation_values(model.biogeochemistry, model.tracers)
    # a group's sum can cancel to far less than its terms, but its round-off error scales with the terms
    scales = get_conservation_values(model.biogeochemistry, model.tracers, abs)

    for _ in 1:n_timesteps
        time_step!(model, 1)
    end

    final_values = get_conservation_values(model.biogeochemistry, model.tracers)

    for (name, value) in pairs(initial_values)
        @info "Checking conservation of $(name)"
        @test isapprox(final_values[name], value, atol = n_timesteps*eps(scales[name]))
    end
end

# need to do at least one test of detritus and dissolved particulate with advection on
nutrients_options = (Nutrients(; nitrogen = OceanBioME.N),
                     Nutrients(; nitrogen = NitrateAmmonia()),
                     Nutrients(; phosphate = OceanBioME.PO₄),
                     Nutrients(; iron = OceanBioME.Fe),
                     Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄),
                     Nutrients(; nitrogen = OceanBioME.N, iron = OceanBioME.Fe),
                     Nutrients(; nitrogen = NitrateAmmonia(), phosphate = OceanBioME.PO₄),
                     Nutrients(; nitrogen = NitrateAmmonia(), iron = OceanBioME.Fe),
                     Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄, iron = OceanBioME.Fe),
                     Nutrients(; nitrogen = NitrateAmmonia(), phosphate = OceanBioME.PO₄, iron = OceanBioME.Fe))

# SimpleIron has scavenging (a permanent sink), so it does not conserve iron — tested separately
simple_iron_nutrients_options = (Nutrients(; iron = SimpleIron()),
                                Nutrients(; phosphate = OceanBioME.PO₄, iron = SimpleIron()),
                                Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄, iron = SimpleIron()))

detritus_options = (InstantRemineralisationDetritus(),
                    Detritus(grid), 
                    DissolvedParticulate(grid, :DOP, :POP), 
                    DissolvedParticulate(grid),
                    CarbonNitrogenDissolvedParticulate(grid))

# TODO: test multiple separately
inorganic_carbon_options = (nothing, 
                            CarbonateSystem(),)#, CarbonateSystem(2))

oxygen_options = (nothing, 
                  Oxygen(),)

@testset "Elemental conservations" begin 
    # maybe this is pointless but would like to keep Abiotic working for testing
    # (abiotic is going to result in everything being remineralised since theres no path to make detritus)
    for nutrients in nutrients_options[end-3:end], # empty slot, nitrate/ammonia, and N
        detritus in detritus_options,
        inorganic_carbon in inorganic_carbon_options,
        oxygen in oxygen_options

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    plankton = Abiotic(),
                                                    nutrients,
                                                    detritus,
                                                    inorganic_carbon,
                                                    oxygen)

        @info summary(biogeochemistry.underlying_biogeochemistry)

        model = NonhydrostaticModel(grid; 
                                    advection = nothing,
                                    biogeochemistry)

        time_step!(model, 1.0) 
        @test (CUDA.@allowscalar all([all(values .== 0) for values in values(model.tracers)]))

        check_conservations(model)
    end

    for plankton in (PhytoZoo, ImplicitProductivity),
        nutrients in nutrients_options[end-3:end], # empty slot, nitrate/ammonia, and N
        detritus in detritus_options,
        inorganic_carbon in inorganic_carbon_options,
        oxygen in oxygen_options

        nutrient_half_saturations = 
            NamedTuple(name=>half_sat for 
                        (name, half_sat) in pairs((phosphate = 1, iron = 0.001)) 
                        if !isnothing(getproperty(nutrients, name)))

        if nutrients.nitrogen isa NitrateAmmonia
            nutrient_half_saturations = merge(nutrient_half_saturations, (nitrate = 0.5, ammonia = 0.1))
        elseif nutrients.nitrogen isa OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels.SingleTracerNutrient
            nutrient_half_saturations = merge(nutrient_half_saturations, (; nitrate = 0.5))
        end

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    plankton = plankton(; nutrient_half_saturations),
                                                    nutrients,
                                                    detritus,
                                                    inorganic_carbon,
                                                    oxygen,
                                                    light_attenuation)

        @info summary(biogeochemistry.underlying_biogeochemistry)

        model = NonhydrostaticModel(grid; 
                                    advection = nothing,
                                    biogeochemistry)

        time_step!(model, 1.0) 
        @test (CUDA.@allowscalar all([all(values .== 0) for values in values(model.tracers)]))

        check_conservations(model)

        if !((detritus isa InstantRemineralisationDetritus)&(plankton == ImplicitProductivity))
            check_stepped(model)
        end
    end

    # its photodegradation needs the PAR at the cell faces
    for plankton in (PhytoZoo, ImplicitProductivity),
        nutrients in nutrients_options[end-3:end],
        inorganic_carbon in inorganic_carbon_options,
        oxygen in oxygen_options

        nutrient_half_saturations =
            NamedTuple(name=>half_sat for
                        (name, half_sat) in pairs((phosphate = 1, iron = 0.001))
                        if !isnothing(getproperty(nutrients, name)))

        if nutrients.nitrogen isa NitrateAmmonia
            nutrient_half_saturations = merge(nutrient_half_saturations, (nitrate = 0.5, ammonia = 0.1))
        else
            nutrient_half_saturations = merge(nutrient_half_saturations, (; nitrate = 0.5))
        end

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    plankton = plankton(; nutrient_half_saturations),
                                                    nutrients,
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                    inorganic_carbon,
                                                    oxygen,
                                                    light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid)))

        @info summary(biogeochemistry.underlying_biogeochemistry)

        model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)

        check_conservations(model)
        check_stepped(model)
    end
end

@testset "Alkalinity sign" begin
    biogeochemistry = LOBSTER(grid; inorganic_carbon = CarbonateSystem(), plankton = PhytoZoo(rain_ratio = 0))

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)

    set!(model, NO₃ = 10, NH₄ = 0, P = 1, Z = 0.1, DOM = 0.1, sPOM = 0.1, bPOM = 0.1, DIC = 2000, Alk = 1900)

    NO₃₀, NH₄₀, Alk₀ = CUDA.@allowscalar model.tracers.NO₃[1, 1, 1], model.tracers.NH₄[1, 1, 1], model.tracers.Alk[1, 1, 1]
    time_step!(model, 1) 
    ΔNO₃, ΔNH₄, ΔAlk = CUDA.@allowscalar model.tracers.NO₃[1, 1, 1] - NO₃₀, model.tracers.NH₄[1, 1, 1] - NH₄₀, model.tracers.Alk[1, 1, 1] - Alk₀

    @test ΔNO₃ < 0 && ΔAlk > 0 # net nitrate uptake raises alkalinity
    @test isapprox(ΔAlk, -(1 + 1/16) * ΔNO₃ + (1 - 1/16) * ΔNH₄, atol=1e-12)
end

@testset "Explicit particle sinking" begin # not sure how essential this is but seems worth doing
    grid = RectilinearGrid(architecture; size=(1, 1, 2), extent=(1, 1, 2))

    biogeochemistry = NPZD(grid; 
                           detritus = Detritus(grid;
                                               sinking_speed=1,
                                               remineralisation_rate=0.0,
                                               open_bottom = true))

    model = NonhydrostaticModel(grid; 
                                biogeochemistry, 
                                advection = UpwindBiased(order=1),
                                timestepper = :QuasiAdamsBashforth2)

    set!(model, D = (x, y, z) -> z>-1)

    for _ in 1:100
        time_step!(model, 0.01)
    end

    CUDA.@allowscalar begin
        @test isapprox(model.tracers.D[1, 1, 2], exp(-0.01*100), atol = 1e-3)
    end 

    biogeochemistry = NPZD(grid; 
                           detritus = Detritus(grid;
                                               sinking_speed=1,
                                               remineralisation_rate=0.0,
                                               open_bottom = false))

    # we scale to zero at the bottom which in a normal situation is fine but in this situation means the top cell is also not as set
    first_cell_flux_velocity = CUDA.@allowscalar biogeochemistry.underlying_biogeochemistry.detritus.sinking.sinking_speeds.w[1, 1, 2]

    model = NonhydrostaticModel(grid; 
                                biogeochemistry, 
                                advection = UpwindBiased(order=1),
                                timestepper = :QuasiAdamsBashforth2)

    set!(model, D = (x, y, z) -> z>-1)

    for _ in 1:100
        time_step!(model, 0.01)
    end

    CUDA.@allowscalar begin
        @test isapprox(model.tracers.D[1, 1, 2], exp(0.01*100 * first_cell_flux_velocity), atol = 1e-3)
        @test Field(Integral(model.tracers.D))[1, 1, 1] ≈ 1
    end  

    biogeochemistry = NPZD(grid; 
                           detritus = DissolvedParticulate(grid;
                                                           sinking_speeds=(0.1, 1),
                                                           particulate_remineralisation_rate=(0.0, 0.0),
                                                           open_bottom = true))

    model = NonhydrostaticModel(grid; 
                                biogeochemistry, 
                                advection = UpwindBiased(order=1),
                                timestepper = :QuasiAdamsBashforth2)

    set!(model, sPOM = (x, y, z) -> z>-1, bPOM = (x, y, z) -> z>-1)

    for _ in 1:100
        time_step!(model, 0.01)
    end

    CUDA.@allowscalar begin
        @test isapprox(model.tracers.sPOM[1, 1, 2], exp(-0.01*100*0.1), atol = 1e-3)
        @test isapprox(model.tracers.bPOM[1, 1, 2], exp(-0.01*100), atol = 1e-3)
    end 
end

using Oceananigans.Biogeochemistry: update_biogeochemical_state!, required_biogeochemical_tracers
using OceanBioME: DepthOxygenDependentDissolutionLength
using Adapt

# sinking classes produced at the rates held by the tracers of the same names
struct TracerProduction{S}
    sinking :: S
end

Adapt.adapt_structure(to, component::TracerProduction) = TracerProduction(Adapt.adapt(to, component.sinking))

@inline OceanBioME.implicit_sinking_production(i, j, k, grid, ::TracerProduction, bgc, fields, auxiliary_fields, ::Val{name}) where name =
    @inbounds fields[name][i, j, k]

# sinking classes with no production which enter the top of the column at the rates given
struct SurfaceFluxes{S, F}
    sinking :: S
    surface_fluxes :: F
end

Adapt.adapt_structure(to, component::SurfaceFluxes) = SurfaceFluxes(Adapt.adapt(to, component.sinking), component.surface_fluxes)

@inline OceanBioME.implicit_sinking_production(i, j, k, grid, ::SurfaceFluxes, bgc, fields, auxiliary_fields, val_name) = zero(grid)

@inline OceanBioME.implicit_sinking_surface_flux(i, j, grid, component::SurfaceFluxes, bgc, clock, fields, ::Val{name}) where name =
    component.surface_fluxes[name]

@testset "Implicit particle sinking" begin
    on_cpu(field) = Array(interior(field))
    column(field) = vec(on_cpu(field))

    @testset "The sinking classes are not tracers" begin
        grid = RectilinearGrid(architecture; size=(1, 1, 10), extent=(1, 1, 100))

        @test required_biogeochemical_tracers(Detritus(grid; implicit_sinking = true)) == ()
        @test required_biogeochemical_tracers(DissolvedParticulate(grid; implicit_sinking = true)) == (:DOM, )
        @test required_biogeochemical_tracers(CarbonNitrogenDissolvedParticulate(grid; implicit_sinking = true)) == (:DON, :DOC)
        @test required_biogeochemical_tracers(MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true)) ==
            (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP)

        @test_throws ArgumentError MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = false, dust_deposition = 1e-9)

        @test :D ∉ keys(NonhydrostaticModel(grid; biogeochemistry = NPZD(grid; implicit_sinking = true)).tracers)
        @test :D ∈ keys(NonhydrostaticModel(grid; biogeochemistry = NPZD(grid)).tracers)
    end

    @testset "Nitrogen is conserved with a closed bottom ($name, $FT)" for FT in (Float64, Float32),
        (name, biogeochemistry, initial_conditions, nitrogen) in
            (("NPZD", grid -> NPZD(grid; implicit_sinking = true, open_bottom = false),
              (N = 10, P = 1, Z = 0.5), (:N, :P, :Z)),
             ("NPZD scaling negatives", grid -> NPZD(grid; implicit_sinking = true, open_bottom = false, scale_negatives = true),
              (N = 10, P = 1, Z = 0.5), (:N, :P, :Z)),
             ("LOBSTER", grid -> LOBSTER(grid; implicit_sinking = true, open_bottom = false),
              (NO₃ = 10, NH₄ = 0.1, P = 1, Z = 0.5, DOM = 0.5), (:NO₃, :NH₄, :P, :Z, :DOM)),
             ("CarbonNitrogenDissolvedParticulate",
              grid -> NutrientsPlanktonDetritus(grid;
                                                nutrients = Nutrients(NitrateAmmonia{FT}(), nothing, nothing, nothing),
                                                plankton = PhytoZoo(grid),
                                                detritus = CarbonNitrogenDissolvedParticulate(grid; implicit_sinking = true, open_bottom = false),
                                                light_attenuation = TwoBandPhotosyntheticallyActiveRadiation(grid, 100)),
              (NO₃ = 10, NH₄ = 0.1, P = 1, Z = 0.5, DON = 0.5, DOC = 5), (:NO₃, :NH₄, :P, :Z, :DON)),
             ("MultiElementRefractoryDissolvedParticulate",
              grid -> NutrientsPlanktonDetritus(grid;
                                                nutrients = Nutrients(; nitrogen = OceanBioME.N),
                                                plankton = PhytoZoo(grid),
                                                detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, open_bottom = false),
                                                light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid))),
              (N = 10, P = 1, Z = 0.5, DON = 0.5, rDON = 0.5), (:N, :P, :Z, :DON, :rDON)))

        grid = RectilinearGrid(architecture, FT; size=(1, 1, 20), extent=(1, 1, 200))

        model = NonhydrostaticModel(grid; biogeochemistry = biogeochemistry(grid))
        set!(model; initial_conditions...)

        total_nitrogen() = sum(sum(column(model.tracers[tracer])) for tracer in nitrogen)

        initial_nitrogen = total_nitrogen()
        initial_surface_phytoplankton = last(column(model.tracers.P))

        for _ in 1:10
            time_step!(model, 600)
        end

        @test eltype(model.tracers.P) == FT
        @test last(column(model.tracers.P)) != initial_surface_phytoplankton
        @test total_nitrogen() ≈ initial_nitrogen rtol = (FT == Float64 ? 1e-12 : 1e-5)
    end

    # the detritus of an NPZD model with plankton in the top 10 m only, so that is where all of it is produced
    function sinking_column(grid; kwargs...)
        biogeochemistry = NPZD(grid; detritus = Detritus(grid; implicit_sinking = true, kwargs...))
        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)

        set!(model, N = 10, P = (x, y, z) -> z > -10 ? 1 : 0, Z = (x, y, z) -> z > -10 ? 0.5 : 0)
        update_biogeochemical_state!(model.biogeochemistry, model)

        return biogeochemistry.underlying_biogeochemistry.detritus.sinking
    end

    uniform_faces = collect(-200:10:0)
    stretched_faces = [-200, -160, -125, -95, -70, -50, -35, -20, -10, 0]

    column_grid(faces) = RectilinearGrid(architecture; size = (1, 1, length(faces) - 1), x = (0, 1), y = (0, 1), z = faces)

    # everything is remineralised in a closed column, which gives the production
    production = sum(column(sinking_column(column_grid(uniform_faces); dissolution_length = 50, open_bottom = false).remineralisation.D) .* 10)

    @testset "Remineralisation profile ($name)" for (name, faces, floor_depth, dissolution_length, ℓ) in
        (("uniform grid",              uniform_faces,   nothing, 50, z -> 50),
         ("stretched grid",            stretched_faces, nothing, 50, z -> 50),
         ("immersed bottom",           uniform_faces,   -150,    50, z -> 50),
         ("depth dependent length",    uniform_faces,   nothing, DepthDependentDissolutionLength(z -> 20 - z / 2), z -> 20 - z / 2))

        underlying_grid = column_grid(faces)
        grid = isnothing(floor_depth) ? underlying_grid : ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(floor_depth))

        Δz = diff(faces)
        centres = (faces[1:end-1] .+ faces[2:end]) ./ 2
        Nz = length(Δz)
        floor_index = isnothing(floor_depth) ? 1 : findfirst(>(floor_depth), centres)

        # the flux out of the bottom of each cell is what is left of that which entered and was produced, after
        # remineralisation over ℓ on the way down the cell
        expected_remineralisation = zeros(Nz)
        F = 0.0

        for k in Nz:-1:floor_index
            Π = k == Nz ? production / Δz[k] : 0.0

            Fᵢₙ = F
            transmitted = exp(-Δz[k] / ℓ(centres[k]))
            F = Fᵢₙ * transmitted + Π * ℓ(centres[k]) * (1 - transmitted)

            expected_remineralisation[k] = Π + (Fᵢₙ - F) / Δz[k]
        end

        sinking = sinking_column(grid; dissolution_length, store_flux = true)

        remineralisation = column(sinking.remineralisation.D)
        floor_flux = first(on_cpu(sinking.floor_flux.D))

        @test floor_flux > 0
        @test remineralisation ≈ expected_remineralisation rtol = 1e-12
        @test floor_flux ≈ F rtol = 1e-12

        # what is produced is remineralised or leaves through the floor
        @test sum(remineralisation .* Δz) + floor_flux ≈ production rtol = 1e-12

        # the flux through the bottom face of the floor cell is the floor flux
        @test column(sinking.flux.D)[floor_index] == floor_flux

        closed_sinking = sinking_column(grid; dissolution_length, open_bottom = false)

        @test first(on_cpu(closed_sinking.floor_flux.D)) == 0
        @test sum(column(closed_sinking.remineralisation.D) .* Δz) ≈ production rtol = 1e-12
    end

    @testset "Infinite dissolution length" begin
        faces = uniform_faces
        Δz = diff(faces)

        sinking = sinking_column(column_grid(faces); dissolution_length = Inf)

        # nothing is remineralised on the way down, so all that is produced leaves through the floor
        @test all(isapprox.(column(sinking.remineralisation.D), 0, atol = 1e-12 * production / first(Δz)))
        @test first(on_cpu(sinking.floor_flux.D)) ≈ production rtol = 1e-12
    end

    # the classes of `dissolution_length` sunk down a column with the production rates and other `tracers` given
    function sink_tracer_production(faces, dissolution_length; tracers...)
        grid = RectilinearGrid(architecture; size = (1, 1, length(faces) - 1), x = (0, 1), y = (0, 1), z = faces)
        model = NonhydrostaticModel(grid; tracers = keys(tracers))
        set!(model; tracers...)

        sinking = ImplicitSinking(grid, dissolution_length; store_flux = true)
        OceanBioME.compute_implicit_sinking!(model, sinking, TracerProduction(sinking), nothing)

        return sinking
    end

    # cells 30, 20 and 10 m thick, from the bottom up
    three_cell_faces = [-60, -30, -10, 0]

    @testset "UndecayedProduction" begin
        sinking = sink_tracer_production(three_cell_faces, (; hard = UndecayedProduction(40)); hard = (x, y, z) -> z > -10 ? 2 : z > -30 ? 0 : 0.5)

        # what is produced in a cell leaves it whole, and what enters decays over the dissolution length
        F₃ = 2 * 10
        F₂ = F₃ * exp(-20 / 40)
        F₁ = F₂ * exp(-30 / 40) + 0.5 * 30

        @test column(sinking.flux.hard)[1:3] ≈ [F₁, F₂, F₃] rtol = 1e-12
        @test column(sinking.remineralisation.hard) ≈ [F₂ * (1 - exp(-30 / 40)) / 30, (F₃ - F₂) / 20, 0] atol = 1e-12
        @test first(on_cpu(sinking.floor_flux.hard)) ≈ F₁ rtol = 1e-12
    end

    @testset "ProportionalRemineralisation" begin
        ℓ = 25

        sinking = sink_tracer_production(three_cell_faces, (carbon = ℓ, phosphorus = ProportionalRemineralisation(:carbon));
                                         carbon = (x, y, z) -> z > -10 ? 1 : z > -30 ? 0 : 4,
                                         phosphorus = (x, y, z) -> z > -10 ? 0.3 : 0)

        F₃ = 1 * ℓ * (1 - exp(-10 / ℓ))
        F₂ = F₃ * exp(-20 / ℓ)
        F₁ = F₂ * exp(-30 / ℓ) + 4 * ℓ * (1 - exp(-30 / ℓ))

        R₃ = 1 - F₃ / 10
        R₂ = (F₃ - F₂) / 20
        R₁ = 4 + (F₂ - F₁) / 30

        @test column(sinking.remineralisation.carbon) ≈ [R₁, R₂, R₃] rtol = 1e-12

        # nothing enters the top cell, where the phosphorus remineralises in the ratio of the productions, and below it
        # in the ratio of the fluxes entering each cell, until that would take more than there is
        @test 0.3 * R₁ * 30 > 0.3 * F₂

        @test column(sinking.remineralisation.phosphorus) ≈ [0.3 * F₂ / 30, 0.3 * R₂, 0.3 * R₃] rtol = 1e-12
        @test column(sinking.flux.phosphorus)[1:3] ≈ [0, 0.3 * F₂, 0.3 * F₃] rtol = 1e-12
        @test first(on_cpu(sinking.floor_flux.phosphorus)) == 0

        # where there is neither a flux nor a production of the class it follows it does not remineralise
        sinking = sink_tracer_production(three_cell_faces, (carbon = ℓ, phosphorus = ProportionalRemineralisation(:carbon));
                                         carbon = 0, phosphorus = (x, y, z) -> z > -10 ? 0.3 : 0)

        @test all(column(sinking.remineralisation.phosphorus) .== 0)
        @test first(on_cpu(sinking.floor_flux.phosphorus)) ≈ 0.3 * 10 rtol = 1e-12

        grid = RectilinearGrid(architecture; size = (1, 1, 3), x = (0, 1), y = (0, 1), z = three_cell_faces)
        @test_throws ArgumentError ImplicitSinking(grid, (carbon = ℓ, phosphorus = ProportionalRemineralisation(:carbon)))

        # a class followed must come before the class which follows it
        @test_throws ArgumentError ImplicitSinking(grid, (phosphorus = ProportionalRemineralisation(:carbon), carbon = ℓ); store_flux = true)

        # a flux of the class followed into the top of the column is the flux entering the surface cell
        model = NonhydrostaticModel(grid)
        sinking = ImplicitSinking(grid, (carbon = ℓ, phosphorus = ProportionalRemineralisation(:carbon)); store_flux = true)
        OceanBioME.compute_implicit_sinking!(model, sinking, SurfaceFluxes(sinking, (carbon = 10.0, phosphorus = 1.0)), nothing)

        @test column(sinking.flux.carbon)[4] == 10
        @test column(sinking.remineralisation.phosphorus) ≈ 0.1 * column(sinking.remineralisation.carbon) rtol = 1e-12
        @test column(sinking.flux.phosphorus) ≈ 0.1 * column(sinking.flux.carbon) rtol = 1e-12

        # a class following a class of another component does not need to store its flux
        @test ImplicitSinking(grid, (; PFe = ProportionalRemineralisation(:POC))) isa ImplicitSinking

        @test sprint(show, ProportionalRemineralisation(:POC)) == "ProportionalRemineralisation(:POC)"
        @test sprint(show, ProportionalRemineralisation(:POC; desorption_rate = 1e-4, reference_ratio = 3e-6)) ==
              "ProportionalRemineralisation(:POC; desorption_rate = 0.0001, reference_ratio = 3.0e-6)"

        # with a reference ratio the iron remineralises at that ratio to the carbon where no carbon enters, and with a
        # desorption rate that fraction of the iron entering a cell is also remineralised per metre
        desorption_rate, reference_ratio = 0.01, 0.2

        sinking = sink_tracer_production(three_cell_faces,
                                         (carbon = ℓ, iron = ProportionalRemineralisation(:carbon; desorption_rate, reference_ratio));
                                         carbon = (x, y, z) -> z > -10 ? 1 : z > -30 ? 0 : 4,
                                         iron = (x, y, z) -> z > -10 ? 0.3 : 0)

        top_iron_flux = (0.3 - reference_ratio * R₃) * 10
        middle_iron_remineralisation = top_iron_flux / F₃ * R₂ + desorption_rate * top_iron_flux
        middle_iron_flux = top_iron_flux - middle_iron_remineralisation * 20

        @test (middle_iron_flux / F₂ * R₁ + desorption_rate * middle_iron_flux) * 30 > middle_iron_flux > 0

        @test column(sinking.remineralisation.iron) ≈ [middle_iron_flux / 30, middle_iron_remineralisation, reference_ratio * R₃] rtol = 1e-12
        @test column(sinking.flux.iron)[1:3] ≈ [0, middle_iron_flux, top_iron_flux] rtol = 1e-12
    end

    @testset "Depth and oxygen dependent dissolution length ($name)" for (name, oxygen, oxygen_stretch) in
        (("with oxygen",    (; O₂ = (x, y, z) -> z > -50 ? 300 : z > -100 ? 100 : z > -175 ? 45 : z > -250 ? 25 : z > -750 ? 5 : 0),
          [2.6, 2.6, 1 + (2.6 - 1) * (45 - 25) / (45 - 5), 1, 1, 1]),
         ("without oxygen", (;), ones(6)))

        # the lower faces are 2000, 750, 250, 175, 100 and 50 m deep
        faces = [-2000, -750, -250, -175, -100, -50, 0]
        Δz = diff(faces)

        # MARBL's `parm_scalelen_vals` (1, 3.6, 4.7, 4.8) at `parm_scalelen_z` (100, 250, 500, 1000 m), interpolated at the
        # depth of the lower face
        depth_factor = [4.8, 4.7 + (4.8 - 4.7) * (750 - 500) / (1000 - 500), 3.6, 1 + (3.6 - 1) * (175 - 100) / (250 - 100), 1, 1]

        ℓ = 100 .* oxygen_stretch .* depth_factor

        sinking = sink_tracer_production(faces, (; soft = DepthOxygenDependentDissolutionLength(base_length = 100)); soft = (x, y, z) -> z > -50 ? 1 : 0, oxygen...)

        expected_flux = zeros(6)
        F = 0.0

        for k in 6:-1:1
            Π = k == 6 ? 1 : 0
            F = F * exp(-Δz[k] / ℓ[k]) + Π * ℓ[k] * (1 - exp(-Δz[k] / ℓ[k]))
            expected_flux[k] = F
        end

        @test column(sinking.flux.soft)[1:6] ≈ expected_flux rtol = 1e-12
    end

    @testset "A sediment receives the floor flux" begin
        grid = RectilinearGrid(architecture; size=(1, 1, 20), extent=(1, 1, 200))

        sediment = InstantRemineralisationSediment(grid)
        biogeochemistry = NPZD(grid; implicit_sinking = true, sediment)

        model = NonhydrostaticModel(grid; biogeochemistry)
        set!(model, N = 10, P = 1, Z = 0.5)

        total_nitrogen() = sum(sum(column(model.tracers[tracer])) for tracer in (:N, :P, :Z)) * 10 +
                           first(on_cpu(sediment.fields.storage))

        initial_nitrogen = total_nitrogen()

        for _ in 1:10
            time_step!(model, 600)
        end

        floor_flux = first(on_cpu(biogeochemistry.underlying_biogeochemistry.detritus.sinking.floor_flux.D))

        @test floor_flux > 0
        @test first(on_cpu(sediment.tracked_fields.D)) == floor_flux
        @test total_nitrogen() ≈ initial_nitrogen rtol = 1e-12
    end
end

using OceanBioME.Models.NutrientsPlanktonDetritusModels: dissolved_waste, solid_waste
using Oceananigans: fields
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.Fields: ZeroField
using Oceananigans.Architectures: on_architecture

const NPDModels = OceanBioME.Models.NutrientsPlanktonDetritusModels

# a plankton without biomass which turns the nitrogen it takes up in the light straight into waste, with silicon and
# calcium carbonate
struct SiliceousPlankton end

Oceananigans.Biogeochemistry.required_biogeochemical_tracers(::SiliceousPlankton) = ()
Oceananigans.Biogeochemistry.required_biogeochemical_auxiliary_fields(::SiliceousPlankton) = (:PAR, )

OceanBioME.chlorophyll(::SiliceousPlankton, model) = ZeroField()
NPDModels.group_element_tracers(::SiliceousPlankton, args...) = NamedTuple()

@inline NPDModels.silicon_ratio(::SiliceousPlankton, ::NPDModels.NutrientsPlanktonDetritus{FT}) where FT = convert(FT, 2)
@inline NPDModels.calcium_carbonate_rain_ratio(::SiliceousPlankton, ::NPDModels.NutrientsPlanktonDetritus{FT}) where FT = convert(FT, 0.07)

@inline NPDModels.nutrient_uptake(i, j, k, grid, ::SiliceousPlankton, ::NPDModels.NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields) where FT =
    @inbounds convert(FT, 1e-8) * fields.N[i, j, k] * auxiliary_fields.PAR[i, j, k]

@inline NPDModels.solid_waste(i, j, k, grid, plankton::SiliceousPlankton, bgc, fields, auxiliary_fields) =
    NPDModels.nutrient_uptake(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) * 3 / 4

@inline NPDModels.dissolved_waste(i, j, k, grid, plankton::SiliceousPlankton, bgc, fields, auxiliary_fields) =
    NPDModels.nutrient_uptake(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) / 4

@inline NPDModels.inorganic_waste(i, j, k, grid, ::SiliceousPlankton, ::NPDModels.NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields) where FT = zero(FT)

@testset "MultiElementRefractoryDissolvedParticulate" begin
    year = 365days

    interface_light(grid, surface_PAR) =
        SingleBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; interface_field = ZFaceField(grid))

    tendency(model, name) = CUDA.@allowscalar model.biogeochemistry(1, 1, 1, model.grid, Val(name), model.clock, fields(model))

    @testset "Dissolved remineralisation (surface PAR $surface_PAR)" for surface_PAR in (100, 0)
        # one surface cell 2 m deep with no nutrients, so there is no production and the dissolved pools only remineralise
        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄),
                                                    plankton = ImplicitProductivity(; nutrient_half_saturations = (phosphate = 0.5, nitrate = 7.17)),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                    light_attenuation = interface_light(grid, surface_PAR))

        model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
        set!(model, N = 0, PO₄ = 0, DOC = 2, DON = 3, DOP = 5, rDOC = 7, rDON = 11, rDOP = 13)

        lit = surface_PAR > 0
        photodegradation = lit ? 1 / (18year) * 0.4373 * log(surface_PAR) * 10 / 2 : 0

        semi_labile_rates = lit ? (DOC = 1 / (15year), DON = 1 / (15year), DOP = 1 / (60year)) :
                                  (DOC = 1 / (6year), DON = 1 / (5.5year), DOP = 1 / (4.5year))

        refractory_rates = (rDOC = 1 / (16000year), rDON = 1 / (9500year), rDOP = 1 / (5500year))

        remineralisation = (; (name => rate * CUDA.@allowscalar(model.tracers[name][1, 1, 1]) for (name, rate) in pairs(semi_labile_rates))...,
                              (name => (rate + photodegradation) * CUDA.@allowscalar(model.tracers[name][1, 1, 1]) for (name, rate) in pairs(refractory_rates))...)

        for name in keys(remineralisation)
            @test tendency(model, name) ≈ -remineralisation[name] rtol = 1e-12
        end

        @test tendency(model, :N) ≈ remineralisation.DON + remineralisation.rDON rtol = 1e-12
        @test tendency(model, :PO₄) ≈ remineralisation.DOP + remineralisation.rDOP rtol = 1e-12
    end

    @testset "Photodegradation is in the surface cell only, over its own thickness" begin
        stretched_grid = RectilinearGrid(architecture; size = (1, 1, 3), x = (0, 1), y = (0, 1), z = [-10, -6, -3, 0])

        biogeochemistry = NutrientsPlanktonDetritus(stretched_grid;
                                                    nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄),
                                                    plankton = ImplicitProductivity(; nutrient_half_saturations = (phosphate = 0.5, nitrate = 7.17)),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(stretched_grid),
                                                    light_attenuation = interface_light(stretched_grid, 100))

        model = NonhydrostaticModel(stretched_grid; advection = nothing, biogeochemistry)
        set!(model, N = 0, PO₄ = 0, rDOC = 7)

        rDOC_tendency(k) = CUDA.@allowscalar model.biogeochemistry(1, 1, k, stretched_grid, Val(:rDOC), model.clock, fields(model))

        photodegradation = 1 / (18year) * 0.4373 * log(100) * 10 / 3

        @test rDOC_tendency(3) ≈ -(1 / (16000year) + photodegradation) * 7 rtol = 1e-12
        @test rDOC_tendency(2) ≈ -1 / (16000year) * 7 rtol = 1e-12
        @test rDOC_tendency(1) ≈ -1 / (16000year) * 7 rtol = 1e-12
    end

    @testset "Unsupported combinations" begin
        detritus = MultiElementRefractoryDissolvedParticulate(grid)
        light_attenuation = interface_light(grid, 100)
        nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄)

        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; phosphate = OceanBioME.PO₄), detritus,
                                                             light_attenuation, inorganic_carbon = CarbonateSystem())

        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients, detritus, light_attenuation,
                                                             inorganic_carbon = ImplicitCalciumCarbonate(grid),
                                                             sediment = BurialSediment(grid))
    end

    @testset "Dissolved remineralisation with sub-columns" begin
        # no nutrients, so there is no production and the dissolved pools only remineralise
        function no_production_model(subcolumns)
            light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 2; interface_field = ZFaceField(grid), subcolumns)

            biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                        nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄),
                                                        plankton = ImplicitProductivity(; nutrient_half_saturations = (phosphate = 0.5, nitrate = 7.17)),
                                                        detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                        light_attenuation)

            model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
            set!(model, N = 0, PO₄ = 0, DOC = 2, DON = 3, DOP = 5, rDOC = 7, rDON = 11, rDOP = 13)

            return model
        end

        pools = (:DOC, :DON, :DOP, :rDOC, :rDON, :rDOP)

        # the first sub-column is lit and the second dark, both in the cell and at its top face
        model = no_production_model(SubcolumnPAR(area_fractions = (0.25, 0.75), shortwave_ratios = (3.4, 0.2)))

        PAR = CUDA.@allowscalar model.biogeochemistry.light_attenuation.field[1, 1, 1]
        PAR⁰ = 2

        @test 3.4 * PAR > 1 > 0.2 * PAR
        @test 3.4 * PAR⁰ > 1 > 0.2 * PAR⁰

        semi_labile_rates = (DOC = 0.25 / (15year) + 0.75 / (6year),
                             DON = 0.25 / (15year) + 0.75 / (5.5year),
                             DOP = 0.25 / (60year) + 0.75 / (4.5year))

        photodegradation = 0.25 / (18year) * 0.4373 * log(3.4 * PAR⁰) * 10 / 2

        refractory_rates = (rDOC = 1 / (16000year) + photodegradation,
                            rDON = 1 / (9500year) + photodegradation,
                            rDOP = 1 / (5500year) + photodegradation)

        for (name, rate) in pairs(merge(semi_labile_rates, refractory_rates))
            @test tendency(model, name) ≈ -rate * CUDA.@allowscalar(model.tracers[name][1, 1, 1]) rtol = 1e-12
        end

        # sub-columns which all receive the mean light change nothing
        split_model = no_production_model(SubcolumnPAR(area_fractions = (0.5, 0.5), shortwave_ratios = (1, 1)))
        unsplit_model = no_production_model(nothing)

        for name in pools
            @test tendency(split_model, name) ≈ tendency(unsplit_model, name) rtol = 1e-14
        end
    end

    @testset "Production of the dissolved and particulate pools" begin
        plankton = PhytoZoo(grid)

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄),
                                                    plankton,
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                    light_attenuation = interface_light(grid, 100))

        model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
        set!(model, N = 10, PO₄ = 1, P = 1, Z = 0.5)

        npd = biogeochemistry.underlying_biogeochemistry

        dissolved, solid = CUDA.@allowscalar map(waste -> waste(1, 1, 1, grid, plankton, npd, fields(model), biogeochemical_auxiliary_fields(model.biogeochemistry)),
                                                 (dissolved_waste, solid_waste))

        @test dissolved > 0
        @test solid > 0

        for (semi_labile, refractory, ratio, refractory_fraction) in ((:DOC, :rDOC, plankton.carbon_ratio, 0.01),
                                                                      (:DON, :rDON, 1, 0.0115),
                                                                      (:DOP, :rDOP, plankton.phosphate_ratio, 0.003))
            @test tendency(model, semi_labile) + tendency(model, refractory) ≈ ratio * dissolved rtol = 1e-12
            @test tendency(model, refractory) ≈ refractory_fraction * ratio * dissolved rtol = 1e-12
        end

        @test tendency(model, :POC) ≈ plankton.carbon_ratio * solid rtol = 1e-12
        @test tendency(model, :POP) ≈ plankton.phosphate_ratio * solid rtol = 1e-12
    end

    @testset "Elements are conserved in a column with a closed bottom ($name)" for (name, plankton, nutrients, initial_conditions) in
        (("PhytoZoo", PhytoZoo, Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄, iron = OceanBioME.Fe),
          (N = 10, PO₄ = 1, Fe = 1e-3, P = 1, Z = 0.5, DIC = 2000, Alk = 2300)),
         ("ImplicitProductivity", ImplicitProductivity, Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄, iron = OceanBioME.Fe),
          (N = 10, PO₄ = 1, Fe = 1e-3, DIC = 2000, Alk = 2300)))

        grid = RectilinearGrid(architecture; size = (1, 1, 20), extent = (1, 1, 200))

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients,
                                                    plankton = plankton == PhytoZoo ? PhytoZoo(grid) : ImplicitProductivity(),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, open_bottom = false),
                                                    inorganic_carbon = CarbonateSystem(),
                                                    light_attenuation = interface_light(grid, 100))

        model = NonhydrostaticModel(grid; biogeochemistry)
        set!(model; initial_conditions...)

        initial_values = get_conservation_values(biogeochemistry.underlying_biogeochemistry, model.tracers)

        for _ in 1:10
            time_step!(model, 600)
        end

        @test maximum(Array(interior(model.tracers.rDOC))) > 0

        final_values = get_conservation_values(biogeochemistry.underlying_biogeochemistry, model.tracers)

        for name in (:nitrogen, :phosphate, :iron, :carbon)
            @test final_values[name] ≈ initial_values[name] rtol = 1e-12
        end
    end

    siliceous_nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄, iron = OceanBioME.Fe, silicate = OceanBioME.Si)

    @testset "Elements are conserved with silicon, calcium carbonate and dust ($sinking, $FT)" for FT in (Float64, Float32),
        (sinking, detritus_kwargs) in (("explicit sinking", (;)), ("implicit sinking", (implicit_sinking = true, dust_deposition = 1e-8)))

        grid = RectilinearGrid(architecture, FT; size = (1, 1, 20), extent = (1, 1, 200))

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = siliceous_nutrients,
                                                    plankton = SiliceousPlankton(),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid; open_bottom = false, detritus_kwargs...),
                                                    inorganic_carbon = ImplicitCalciumCarbonate(grid; open_bottom = false, store_flux = true),
                                                    light_attenuation = interface_light(grid, 100))

        model = NonhydrostaticModel(grid; biogeochemistry)
        set!(model, N = 10, PO₄ = 1, Fe = 1e-3, Si = 20, DIC = 2000, Alk = 2300)

        initial_values = get_conservation_values(biogeochemistry.underlying_biogeochemistry, model.tracers)

        for _ in 1:10
            time_step!(model, 600)
        end

        @test minimum(Array(interior(model.tracers.Si))) < 20

        final_values = get_conservation_values(biogeochemistry.underlying_biogeochemistry, model.tracers)

        for name in (:nitrogen, :phosphate, :iron, :silicate, :carbon)
            @test final_values[name] ≈ initial_values[name] rtol = (FT == Float64 ? 1e-12 : 1e-5)
        end
    end

    # a column of the classes with one length for the soft particulate organic carbon, after one update of the state
    function ballasted_column(; dust_deposition = nothing, hard_organic_carbon_ratio = 0, detritus_kwargs...)
        grid = RectilinearGrid(architecture; size = (1, 1, 20), extent = (1, 1, 2000))

        detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dust_deposition,
                                                              dissolution_length = (; POC = 150), detritus_kwargs...)

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = siliceous_nutrients,
                                                    plankton = SiliceousPlankton(),
                                                    detritus,
                                                    inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true, hard_organic_carbon_ratio),
                                                    light_attenuation = interface_light(grid, 100))

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)
        set!(model, N = 10, PO₄ = 1, Fe = 1e-3, Si = 20, DIC = 2000, Alk = 2300)

        return model, biogeochemistry.underlying_biogeochemistry
    end

    cpu_column(field) = vec(on_architecture(CPU(), interior(field)))
    floor_value(field) = first(on_architecture(CPU(), interior(field)))

    function production(model, bgc, component, name)
        auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

        return CUDA.@allowscalar [OceanBioME.implicit_sinking_production(1, 1, k, model.grid, component, bgc, fields(model), auxiliary_fields, Val(name))
                                  for k in 1:size(model.grid, 3)]
    end

    Δz = 100

    @testset "Each class is remineralised or leaves through the floor" begin
        dust_deposition = 1e-8

        model, bgc = ballasted_column(; dust_deposition, hard_organic_carbon_ratio = 0.01 * 100.09 / 12.01)
        sinking = bgc.detritus.sinking

        surface_flux = (soft_dust = 0.02 * dust_deposition, hard_dust = 0.98 * dust_deposition, dust_POC = 0, PSi = 0, POC = 0, POP = 0)

        @test issetequal(keys(sinking.remineralisation), keys(surface_flux))

        for name in keys(surface_flux)
            produced = sum(production(model, bgc, bgc.detritus, name)) * Δz

            @test floor_value(sinking.floor_flux[name]) > 0
            @test sum(cpu_column(sinking.remineralisation[name])) * Δz + floor_value(sinking.floor_flux[name]) ≈ surface_flux[name] + produced rtol = 1e-12
        end

        # the sediments read the flux of all of the particulate organic carbon
        floor_fluxes = OceanBioME.Sediments.implicit_floor_fluxes(bgc)

        @test floor_value(floor_fluxes.POC) == first(cpu_column(sinking.flux.POC))
        @test floor_value(floor_fluxes.POC) > 0.01 * 100.09 / 12.01 * sum(floor_value, bgc.inorganic_carbon.sinking.floor_flux)
    end

    @testset "Hard organic carbon carried by the $mineral" for (mineral, kwargs, carried) in
        (("calcium carbonate", (hard_organic_carbon_ratio = 0.3, opal_hard_organic_carbon_ratio = 0),
          (model, bgc, sinking_or_production) -> 0.3 .* sum(name -> sinking_or_production(bgc.inorganic_carbon, name), (:soft_CaCO₃, :hard_CaCO₃))),
         ("opal", (; opal_hard_organic_carbon_ratio = 0.2),
          (model, bgc, sinking_or_production) -> 0.2 .* sinking_or_production(bgc.detritus, :PSi)),
         ("dust", (dust_deposition = 1e-8, dust_hard_organic_carbon_ratio = 500, opal_hard_organic_carbon_ratio = 0),
          (model, bgc, sinking_or_production) -> sinking_or_production(bgc.detritus, :dust_POC)))

        model, bgc = ballasted_column(; kwargs...)

        Nz = size(model.grid, 3)

        flux(component, name) = cpu_column(component.sinking.flux[name])[1:Nz]

        hard_flux = carried(model, bgc, flux)
        hard_production = carried(model, bgc, (component, name) -> production(model, bgc, component, name))

        # what the mineral does not carry dissolves over the dissolution length of the particulate organic carbon
        soft_production = production(model, bgc, bgc.detritus, :POC) .- hard_production
        soft_flux = 0.0

        for k in Nz:-1:1
            soft_flux = soft_flux * exp(-Δz / 150) + soft_production[k] * 150 * (1 - exp(-Δz / 150))

            @test hard_flux[k] > 0
            @test flux(bgc.detritus, :POC)[k] - soft_flux ≈ hard_flux[k] rtol = 1e-10
        end
    end

    @testset "Dust protects the organic carbon it meets" begin
        ratio = 0.01 * 1e6 / 12.01 # mmol C / kg

        # little enough dust that the production in the surface cell fills what it can protect
        model, bgc = ballasted_column(; dust_deposition = 1e-8)
        sinking = bgc.detritus.sinking

        Nz = size(model.grid, 3)

        # through the bottom face of every cell
        dust_flux = cpu_column(sinking.flux.soft_dust)[1:Nz] .+ cpu_column(sinking.flux.hard_dust)[1:Nz]

        @test cpu_column(sinking.flux.dust_POC)[1:Nz] ≈ ratio .* dust_flux rtol = 1e-12

        # and the dust deposited is the flux through the top face of the surface cell
        @test cpu_column(sinking.flux.soft_dust)[Nz + 1] + cpu_column(sinking.flux.hard_dust)[Nz + 1] ≈ 1e-8

        # so much that it takes all of the production, and none is left to dissolve over the dissolution length of the
        # particulate organic carbon
        model, bgc = ballasted_column(; dust_deposition = 1, opal_hard_organic_carbon_ratio = 0)
        sinking = bgc.detritus.sinking

        Nz = size(model.grid, 3)

        dust_flux = cpu_column(sinking.flux.soft_dust) .+ cpu_column(sinking.flux.hard_dust)

        @test cpu_column(sinking.flux.dust_POC)[Nz] < ratio * dust_flux[Nz]
        @test cpu_column(sinking.flux.POC)[Nz] ≈ production(model, bgc, bgc.detritus, :POC)[Nz] * Δz rtol = 1e-12
        @test cpu_column(sinking.flux.POC) ≈ cpu_column(sinking.flux.dust_POC) rtol = 1e-12
    end
end

using OceanBioME.Models.NutrientsPlanktonDetritusModels: SingleTracerNutrient

@testset "NutrientsPlanktonDetritus constructors and float types" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 2))

    lobster = LOBSTER(grid)
    npzd = NPZD(grid)
    implicit = ImplicitBiology(grid)
    dic = MITgcmDIC(grid)

    @test lobster isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}
    @test npzd isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}
    @test implicit isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}
    @test dic isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}

    @test lobster.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float64, <:Nutrients{<:NitrateAmmonia, Nothing, Nothing, Nothing}, <:PhytoZoo, <:DissolvedParticulate{1, 2}}
    @test npzd.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float64, <:Nutrients{<:SingleTracerNutrient, Nothing, Nothing, Nothing}, <:PhytoZoo, <:Detritus}
    @test implicit.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float64, <:Nutrients{<:SingleTracerNutrient, <:SingleTracerNutrient, <:SingleTracerNutrient, Nothing}, <:ImplicitProductivity, <:DissolvedParticulate{1, 1}}
    @test dic.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float64, <:Nutrients{Nothing, <:SingleTracerNutrient, <:SimpleIron, Nothing}, <:ImplicitProductivity, <:DissolvedParticulate{1, 1}}

    grid = RectilinearGrid(architecture, Float32; size=(1, 1, 1), extent=(1, 1, 2))

    lobster = LOBSTER(grid; oxygen = Oxygen(Float32))
    npzd = NPZD(grid)
    implicit = ImplicitBiology(grid)
    dic = MITgcmDIC(grid)

    @test lobster isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}
    @test npzd isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}
    @test implicit isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}
    @test dic isa OceanBioME.DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}

    @test lobster.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float32, <:Nutrients{<:NitrateAmmonia, Nothing, Nothing, Nothing}, <:PhytoZoo, <:DissolvedParticulate{1, 2}}
    @test npzd.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float32, <:Nutrients{<:SingleTracerNutrient, Nothing, Nothing, Nothing}, <:PhytoZoo, <:Detritus}
    @test implicit.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float32, <:Nutrients{<:SingleTracerNutrient, <:SingleTracerNutrient, <:SingleTracerNutrient, Nothing}, <:ImplicitProductivity, <:DissolvedParticulate{1, 1}}
    @test dic.underlying_biogeochemistry isa NutrientsPlanktonDetritus{Float32, <:Nutrients{Nothing, <:SingleTracerNutrient, <:SimpleIron{Float32}, Nothing}, <:ImplicitProductivity, <:DissolvedParticulate{1, 1}}

    # light is converted
    par = lobster.light_attenuation
    @test par.water_red_attenuation isa Float32
    @test par.water_blue_attenuation isa Float32
    @test par.chlorophyll_red_attenuation isa Float32
    @test par.chlorophyll_blue_attenuation isa Float32
    @test par.chlorophyll_red_exponent isa Float32
    @test par.chlorophyll_blue_exponent isa Float32
    @test par.pigment_ratio isa Float32

    # nutrients is converted
    @test lobster.underlying_biogeochemistry.nutrients.nitrogen |> ((::NitrateAmmonia{FT}) where FT) -> FT == Float32

    # plankton is converted
    @test lobster.underlying_biogeochemistry.plankton |> ((::PhytoZoo{<:Any, <:Any, <:Any, FT}) where FT) -> FT == Float32
    @test implicit.underlying_biogeochemistry.plankton |> ((::ImplicitProductivity{FT}) where FT) -> FT == Float32

    # detritus
    @test npzd.underlying_biogeochemistry.detritus |> ((::Detritus{FT}) where FT) -> FT == Float32
    @test lobster.underlying_biogeochemistry.detritus |> ((::DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, FT}) where FT) -> FT == Float32
    @test MultiElementRefractoryDissolvedParticulate(grid) |> ((::MultiElementRefractoryDissolvedParticulate{FT}) where FT) -> FT == Float32

    @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                         nutrients = Nutrients(; nitrogen = OceanBioME.N),
                                                         plankton = PhytoZoo(grid),
                                                         detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                         light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100))

    @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                         nutrients = Nutrients(; phosphate = OceanBioME.PO₄),
                                                         plankton = PhytoZoo(grid),
                                                         detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                         oxygen = Oxygen(),
                                                         light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid)))

    # oxygen (carbonate system doesn't carry any numbers)
    @test lobster.underlying_biogeochemistry.oxygen |> ((::Oxygen{FT}) where FT) -> FT == Float32
end

using OceanBioME.Models.NutrientsPlanktonDetritusModels.OxygenModels: oxygen_consumption_fraction

@testset "Oxygen's low oxygen limit" begin
    @test_throws ArgumentError Oxygen(; nitrification_oxygen_carbon_ratio = 31 / 122, nitrification_oxygen_nitrogen_ratio = 2)
    @test_throws ArgumentError Oxygen(; nitrification_oxygen_carbon_ratio = nothing)

    @test oxygen_consumption_fraction(nothing, 1.0) == 1
    @test oxygen_consumption_fraction(5.0, 2.0) == 0
    @test oxygen_consumption_fraction(5.0, 5.0) == 0
    @test oxygen_consumption_fraction(5.0, 7.5) == 0.5
    @test oxygen_consumption_fraction(5.0, 12.0) == 1
    @test oxygen_consumption_fraction(5f0, 7.5f0) === 0.5f0

    @test Oxygen(Float32; low_oxygen_limit = 5).low_oxygen_limit === 5f0
    @test_throws ArgumentError Oxygen(; low_oxygen_limit = 0)
    @test_throws ArgumentError Oxygen(; low_oxygen_limit = -1)

    # in the dark there is only remineralisation: it takes O₂ unless the O₂ is at or below the limit
    grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 2))
    dark = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(0))

    function oxygen_change(biogeochemistry, O₂; initial_conditions...)
        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)

        set!(model; O₂, initial_conditions...)
        time_step!(model, 60)

        return CUDA.@allowscalar model.tracers.O₂[1, 1, 1] - O₂
    end

    # one nutrient, without nitrification
    function phosphate_oxygen_change(limit, O₂)
        oxygen = Oxygen(; production_oxygen_carbon_ratio = 170 / 117, nitrification_oxygen_carbon_ratio = 0, low_oxygen_limit = limit)
        biogeochemistry = MITgcmDIC(grid; oxygen, light_attenuation = dark)

        return oxygen_change(biogeochemistry, O₂; Fe = 1e-4, PO₄ = 1.0, DOP = 0.1, POP = 0.1, DIC = 2000.0, Alk = 2300.0)
    end

    # one nutrient and detritus with carbon and nitrogen, whose nitrogen is nitrified
    function carbon_nitrogen_oxygen_change(limit, O₂)
        biogeochemistry = LOBSTER(grid;
                                  limiting_nutrients = (:nitrate, ),
                                  detritus = CarbonNitrogenDissolvedParticulate(grid),
                                  oxygen = Oxygen(; low_oxygen_limit = limit),
                                  light_attenuation = dark)

        return oxygen_change(biogeochemistry, O₂; N = 5.0, P = 0.1, Z = 0.1,
                             DON = 0.1, sPON = 0.1, bPON = 0.1, DOC = 0.7, sPOC = 0.7, bPOC = 0.7)
    end

    for change in (phosphate_oxygen_change, carbon_nitrogen_oxygen_change)
        @test change(nothing, 3.0) < 0
        @test change(5.0, 3.0) == 0
        @test change(5.0, 7.5) ≈ change(nothing, 7.5) / 2 rtol = 1e-3
        @test change(5.0, 200.0) == change(nothing, 200.0)
    end
end

using OceanBioME.Models.NutrientsPlanktonDetritusModels: carbon_ratio, nitrogen_ratio

@testset "Nitrification takes nitrification_oxygen_carbon_ratio × C:N of O₂ per nitrogen nitrified" begin
    grid = RectilinearGrid(architecture; size = (1, 1, 1), extent = (1, 1, 2))
    dark = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(0))
    nitrification_rate = 1e-6 # 1/s
    nutrient_half_saturations = (phosphate = 1, nitrate = 0.5, ammonia = 0.1)

    # nothing is taken up or remineralised in the dark with no organic matter, so ammonium is only nitrified
    function oxygen_change(plankton, nitrification_oxygen_carbon_ratio)
        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    plankton,
                                                    nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_rate), phosphate = OceanBioME.PO₄),
                                                    detritus = DissolvedParticulate(grid, :DOP, :POP),
                                                    oxygen = Oxygen(; nitrification_oxygen_carbon_ratio),
                                                    light_attenuation = dark)

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)
        set!(model; NO₃ = 1, NH₄ = 1, PO₄ = 1, DOP = 0, POP = 0, O₂ = 200)
        time_step!(model, 60)

        return CUDA.@allowscalar model.tracers.O₂[1, 1, 1] - 200, biogeochemistry.underlying_biogeochemistry
    end

    # ImplicitProductivity's nitrogen ratio (N:P) is not one
    for plankton in (PhytoZoo, ImplicitProductivity)
        change, underlying = oxygen_change(plankton(; nutrient_half_saturations), 0.3)
        nitrogen_nitrified = nitrification_rate * 1 * 60
        carbon_to_nitrogen = carbon_ratio(underlying.plankton, underlying) / nitrogen_ratio(underlying.plankton, underlying)

        @test change ≈ -0.3 * carbon_to_nitrogen * nitrogen_nitrified rtol = 1e-3
    end
end

@testset "Oxygen and nitrogen redox" begin
    year = 365days

    tendency(model, name, k = 1) = CUDA.@allowscalar model.biogeochemistry(1, 1, k, model.grid, Val(name), model.clock, fields(model))

    interface_light(grid, surface_PAR; kwargs...) =
        SingleBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; interface_field = ZFaceField(grid), kwargs...)

    @testset "Oxygen is conserved with MultiElementRefractoryDissolvedParticulate ($plankton, $(nameof(typeof(nitrogen))), $sinking, $FT)" for
        FT in (Float64, Float32),
        plankton in (PhytoZoo, ImplicitProductivity),
        nitrogen in (OceanBioME.N, NitrateAmmonia{FT}()),
        (sinking, implicit_sinking) in (("explicit sinking", false), ("implicit sinking", true))

        grid = RectilinearGrid(architecture, FT; size = (1, 1, 5), extent = (1, 1, 50))

        nutrient_half_saturations = nitrogen isa NitrateAmmonia ? (nitrate = 0.5, ammonia = 0.1) : (; nitrate = 0.5)

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen),
                                                    plankton = plankton(FT; nutrient_half_saturations),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking, open_bottom = false),
                                                    oxygen = Oxygen(FT),
                                                    light_attenuation = interface_light(grid, 100))

        model = NonhydrostaticModel(grid; biogeochemistry)

        nitrogen isa NitrateAmmonia ? set!(model, NO₃ = 10, NH₄ = 1) : set!(model, N = 10)
        plankton == PhytoZoo && set!(model, P = 1, Z = 0.5)
        set!(model, O₂ = 200, DOC = 5, DON = 1, rDOC = 5, rDON = 1)

        initial_values = get_conservation_values(biogeochemistry.underlying_biogeochemistry, model.tracers)

        for _ in 1:10
            time_step!(model, 600)
        end

        @test maximum(abs, Array(interior(model.tracers.O₂)) .- 200) > 0

        final_values = get_conservation_values(biogeochemistry.underlying_biogeochemistry, model.tracers)

        for name in (:nitrogen, :oxygen)
            @test final_values[name] ≈ initial_values[name] rtol = (FT == Float64 ? 1e-12 : 1e-5)
        end
    end

    # with no plankton in the dark there is only the remineralisation of the detritus and the nitrification
    function dark_model(grid = grid; oxygen, O₂, NO₃ = 20, inorganic_carbon = CarbonateSystem())
        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen = NitrateAmmonia()),
                                                    plankton = PhytoZoo(grid),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid),
                                                    inorganic_carbon,
                                                    oxygen,
                                                    light_attenuation = interface_light(grid, 0))

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)
        set!(model; O₂, NO₃, NH₄ = 1, DOC = 30, DON = 3, rDOC = 40, rDON = 2, POC = 5, DIC = 2000, Alk = 2300)

        return model
    end

    remineralised_carbon = 30 / (6year) + 40 / (16000year) + (1 - 0.01 * 0.06) * 5.88e-7 * 5
    nitrification = 5.8e-7 * 1

    @testset "Denitrification (limit $limit, width $width, O₂ $O₂)" for (limit, width, O₂, anoxic_fraction) in
        ((5, 5, 2, 1), (5, 5, 7.5, 0.5), (4, 8, 10, 0.25), (5, 5, 200, 0))

        oxygen = Oxygen(; low_oxygen_limit = limit, low_oxygen_width = width)
        denitrifying_oxygen = Oxygen(; low_oxygen_limit = limit, low_oxygen_width = width, denitrification_carbon_nitrogen_ratio = 117 / 136)

        denitrification = anoxic_fraction * remineralised_carbon / (117 / 136)

        reference = dark_model(; oxygen, O₂)
        model = dark_model(; oxygen = denitrifying_oxygen, O₂)

        @test tendency(reference, :NO₃) ≈ nitrification rtol = 1e-12
        @test tendency(model, :NO₃) ≈ nitrification - denitrification rtol = 1e-12

        for name in (:NH₄, :DIC, :O₂)
            @test tendency(model, name) == tendency(reference, name)
        end

        # the nitrogen denitrified is lost
        nitrogen = conserved_tracers(model.biogeochemistry.underlying_biogeochemistry).nitrogen
        @test sum(coefficient * tendency(model, name) for (name, coefficient) in pairs(nitrogen)) ≈ -denitrification atol = 1e-12 * nitrification

        # denitrification moves no phosphate, so the alkalinity rises by one for each nitrate lost
        for nitrogen_only_alkalinity in (true, false)
            inorganic_carbon = CarbonateSystem(; nitrogen_only_alkalinity)

            reference = dark_model(; oxygen, O₂, inorganic_carbon)
            model = dark_model(; oxygen = denitrifying_oxygen, O₂, inorganic_carbon)

            @test tendency(model, :Alk) - tendency(reference, :Alk) ≈ denitrification rtol = 1e-9
        end
    end

    @testset "Denitrification takes no more than the nitrate in the depletion timescale" begin
        oxygen = Oxygen(; low_oxygen_limit = 5, denitrification_carbon_nitrogen_ratio = 117 / 136, nitrate_depletion_timescale = 5days)

        @test tendency(dark_model(; oxygen, O₂ = 2, NO₃ = 1e-3), :NO₃) ≈ nitrification - 1e-3 / 5days rtol = 1e-12
        @test tendency(dark_model(; oxygen, O₂ = 2, NO₃ = 20), :NO₃) ≈ nitrification - remineralised_carbon / (117 / 136) rtol = 1e-12
    end

    @testset "Denitrification without a low oxygen limit (O₂ $O₂)" for (O₂, anoxic_fraction) in ((-1, 1), (0, 1), (1, 0))
        oxygen = Oxygen(; denitrification_carbon_nitrogen_ratio = 117 / 136)

        @test tendency(dark_model(; oxygen, O₂), :NO₃) ≈ nitrification - anoxic_fraction * remineralised_carbon / (117 / 136) rtol = 1e-12
        @test tendency(dark_model(; oxygen = Oxygen(), O₂), :NO₃) ≈ nitrification rtol = 1e-12
    end

    @testset "Alkalinity without phosphate" begin
        model = dark_model(; oxygen = Oxygen(), O₂ = 200, inorganic_carbon = CarbonateSystem(; nitrogen_only_alkalinity = true))

        calcium_carbonate_dissolution = tendency(model, :DIC) - remineralised_carbon

        @test tendency(model, :Alk) ≈ tendency(model, :NH₄) - tendency(model, :NO₃) + 2 * calcium_carbonate_dissolution rtol = 1e-12
    end

    # mol O₂ per mol C and per mol N of the default `Oxygen`, with the carbon to nitrogen ratio of the default `PhytoZoo` (6.56)
    rP = 131 / 122
    rN = 31 / 122 * 6.56

    @testset "Oxygen consumption ($name)" for (name, kwargs, O₂, consumption) in
        (("defaults", (;), 200, rP * remineralised_carbon + rN * nitrification),
         ("nitrification per nitrogen", (; nitrification_oxygen_nitrogen_ratio = 2), 200, rP * remineralised_carbon + 2 * nitrification),
         ("low oxygen", (; low_oxygen_limit = 5), 7.5, rP * remineralised_carbon / 2 + rN * nitrification),
         ("low oxygen with a width", (low_oxygen_limit = 4, low_oxygen_width = 8), 10, rP * remineralised_carbon * 3 / 4 + rN * nitrification),
         ("low oxygen width without a limit", (; low_oxygen_width = 8), 2, rP * remineralised_carbon / 4 + rN * nitrification),
         ("low oxygen limiting nitrification", (low_oxygen_limit = 5, limit_nitrification_oxygen = true), 7.5, (rP * remineralised_carbon + rN * nitrification) / 2),
         ("scale factor", (; oxygen_consumption_scale_factor = 0.7), 200, 0.7 * (rP * remineralised_carbon + rN * nitrification)))

        @test tendency(dark_model(; oxygen = Oxygen(; kwargs...), O₂), :O₂) ≈ -consumption rtol = 1e-12
    end

    @testset "Oxygen consumption scale factor field" begin
        column = RectilinearGrid(architecture; size = (1, 1, 3), extent = (1, 1, 30))

        scale_factor = CenterField(column)
        set!(scale_factor, (x, y, z) -> -z / 10)

        reference = dark_model(column; oxygen = Oxygen(), O₂ = 200)
        model = dark_model(column; oxygen = Oxygen(; oxygen_consumption_scale_factor = scale_factor), O₂ = 200)

        scale_factors = Array(interior(scale_factor))[1, 1, :]

        @test length(unique(scale_factors)) == size(column, 3)

        for k in 1:size(column, 3)
            @test tendency(model, :O₂, k) ≈ scale_factors[k] * tendency(reference, :O₂, k) rtol = 1e-12
        end
    end

    @testset "Nitrification light limit ($name)" for (name, subcolumns, area_fractions, shortwave_ratios) in
        (("one column", nothing, (1, ), (1, )),
         ("sub-columns", SubcolumnPAR(area_fractions = (0.25, 0.75), shortwave_ratios = (3.4, 0.2)), (0.25, 0.75), (3.4, 0.2)))

        column = RectilinearGrid(architecture; size = (1, 1, 6), extent = (1, 1, 120))

        function nitrifying_model(nitrification_light_limit)
            biogeochemistry = NutrientsPlanktonDetritus(column;
                                                        nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_light_limit)),
                                                        plankton = PhytoZoo(column),
                                                        light_attenuation = interface_light(column, 10; subcolumns))

            model = NonhydrostaticModel(column; biogeochemistry, advection = nothing)
            set!(model, NH₄ = 2)

            return model
        end

        unlimited = nitrifying_model(nothing)

        light = biogeochemical_auxiliary_fields(unlimited.biogeochemistry).PAR_interface
        face_light = Array(interior(light))[1, 1, :]

        top, bottom = face_light[2:end], face_light[1:end-1]

        # the limit is between the light at the faces of a cell in some sub-column
        limit = sqrt(top[3] * bottom[3])

        # MARBL's `compute_nitrif`
        function light_fraction(top, bottom)
            bottom < limit || return 0.0
            top > limit || return 1.0

            return log(bottom / limit) / log(bottom / top)
        end

        fractions = [sum(φ * light_fraction(r * top[k], r * bottom[k]) for (φ, r) in zip(area_fractions, shortwave_ratios)) for k in 1:size(column, 3)]

        @test any(0 .< fractions .< 1)

        model = nitrifying_model(limit)

        for k in 1:size(column, 3)
            @test tendency(unlimited, :NO₃, k) ≈ 5.8e-7 * 2 rtol = 1e-12
            @test tendency(model, :NO₃, k) ≈ 5.8e-7 * 2 * fractions[k] rtol = 1e-12
            @test tendency(model, :NH₄, k) == -tendency(model, :NO₃, k)
        end
    end

    @testset "Unsupported combinations" begin
        # a nitrification light limit needs the light at the cell faces
        @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                             nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_light_limit = 1)),
                                                             light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100))

        # denitrification needs nitrate
        @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                             nutrients = Nutrients(; nitrogen = OceanBioME.N),
                                                             oxygen = Oxygen(; low_oxygen_limit = 5, denitrification_carbon_nitrogen_ratio = 117 / 136))
    end
end

using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: free_and_bound_iron
using OceanBioME.Models.NutrientsPlanktonDetritusModels: carbon_ratio, iron_ratio
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields, required_biogeochemical_tracers
using Oceananigans.Grids: znode, Center


free_iron(Fe, iron) = first(free_and_bound_iron(Fe, iron.total_ligand, iron.ligand_stability))

@testset "SimpleIron" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 2))
    iron = SimpleIron()

    # ligand equilibrium
    @test free_iron(0.0, iron) == 0.0
    @test free_iron(-1e-4, iron) == 0.0
    @test 0 < free_iron(1e-3, iron) < 1e-3
    @test free_iron(1.0, iron) ≈ 1.0 - iron.total_ligand
    @test free_iron(1e-6, iron) ≈ 1e-6 / 101 rtol = 2e-3 # with almost all the ligand free, Fe / (1 + 1e5 m³/mmol × 1e-3 mmol/m³)

    # scavenging tendency (Abiotic → only scavenging contributes)
    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                plankton = Abiotic(),
                                                nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron = SimpleIron()),
                                                detritus = InstantRemineralisationDetritus(),
                                                light_attenuation)

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
    set!(model, Fe = 1e-3, PO₄ = 1.0)

    bgc = model.biogeochemistry.underlying_biogeochemistry
    aux = biogeochemical_auxiliary_fields(model.biogeochemistry)
    tendency = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Fe), model.clock, model.tracers, aux)

    @test tendency < 0
    @test tendency ≈ -iron.scavenging * free_iron(1e-3, iron)

    # stepping with ImplicitProductivity
    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                plankton = ImplicitProductivity(; nutrient_half_saturations = (phosphate = 1.0, iron = 0.001)),
                                                nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron = SimpleIron()),
                                                detritus = DissolvedParticulate(grid, :DOP, :POP),
                                                light_attenuation)

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
    set!(model, Fe = 1e-3, PO₄ = 1.0, DOP = 0.1, POP = 0.1)
    time_step!(model, 1.0)
    @test CUDA.@allowscalar model.tracers.Fe[1, 1, 1] != 1e-3
end

@testset "SimpleIron with ParticleScavenging" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 2), extent=(1, 1, 2))
    iron = SimpleIron(scavenging = ParticleScavenging())

    # the detritus has to store its sinking flux
    @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                         nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                                         detritus = InstantRemineralisationDetritus(),
                                                         light_attenuation)

    # and so does implicitly sinking calcium carbonate
    @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                         nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                                         detritus = DissolvedParticulate(grid, :DOP, :POP;
                                                                                         implicit_sinking = true,
                                                                                         store_flux = true),
                                                         inorganic_carbon = ImplicitCalciumCarbonate(grid),
                                                         light_attenuation)

    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                plankton = Abiotic(),
                                                nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                                detritus = DissolvedParticulate(grid, :DOP, :POP;
                                                                                dissolution_lengths = (; POP = 100.0),
                                                                                implicit_sinking = true,
                                                                                store_flux = true),
                                                light_attenuation)

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
    set!(model, Fe = 1e-3, PO₄ = 1.0)

    bgc = model.biogeochemistry.underlying_biogeochemistry
    aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

    # a POP flux of 1e-6 mmol P m⁻² s⁻¹ into the bottom cell, through the face above it
    F = 1e-6
    CUDA.@allowscalar bgc.detritus.sinking.flux.POP[1, 1, 2] = F
    tendency = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Fe), model.clock, model.tracers, aux)

    Fe′, FeL = free_and_bound_iron(1e-3, iron.total_ligand, iron.ligand_stability)
    M = F * carbon_ratio(bgc.plankton, bgc) * 100 * 3 * 12.01 # ng cm⁻² s⁻¹
    @test tendency ≈ -M * (22 * Fe′ + 1.2 * FeL) / (365 * 86400)

    # no flux, no scavenging
    CUDA.@allowscalar bgc.detritus.sinking.flux.POP[1, 1, 2] = 0
    @test CUDA.@allowscalar(bgc(1, 1, 1, grid, Val(:Fe), model.clock, model.tracers, aux)) == 0

    time_step!(model, 1.0)
    @test CUDA.@allowscalar isfinite(model.tracers.Fe[1, 1, 1])

    # sinking calcium carbonate adds its mass and that of the organic matter it carries
    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                plankton = Abiotic(),
                                                nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                                detritus = DissolvedParticulate(grid, :DOP, :POP;
                                                                                dissolution_lengths = (; POP = 100.0),
                                                                                implicit_sinking = true,
                                                                                store_flux = true),
                                                inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true),
                                                light_attenuation)

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
    set!(model, Fe = 1e-3, PO₄ = 1.0, DIC = 2000.0, Alk = 2300.0)

    bgc = model.biogeochemistry.underlying_biogeochemistry
    aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

    CUDA.@allowscalar bgc.detritus.sinking.flux.POP[1, 1, 2] = 0
    CUDA.@allowscalar bgc.inorganic_carbon.sinking.flux.soft_CaCO₃[1, 1, 2] = F
    tendency = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Fe), model.clock, model.tracers, aux)

    M = F * 100 * (100.09 + bgc.inorganic_carbon.hard_organic_carbon_ratio * 3 * 12.01)
    @test tendency ≈ -M * (22 * Fe′ + 1.2 * FeL) / (365 * 86400)
end

using OceanBioME: ImplicitSinking

@testset "Hard organic matter in the scavenging particle mass" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 4), extent=(1, 1, 400))

    function scavenged_iron(detritus, hard_organic_carbon_ratio)
        iron = SimpleIron(scavenging = ParticleScavenging())

        biogeochemistry = MITgcmDIC(grid;
                                    detritus,
                                    nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                    inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true, hard_organic_carbon_ratio),
                                    light_attenuation)

        model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
        set!(model, Fe = 1e-3, PO₄ = 2, DIC = 2000, Alk = 2300, O₂ = 200)

        for _ in 1:3
            time_step!(model, 3600)
        end

        return Array(interior(model.tracers.Fe))
    end

    dissolved_particulate() = DissolvedParticulate(grid, :DOP, :POP; implicit_sinking = true, store_flux = true)
    single_class() = Detritus(grid; implicit_sinking = true, store_flux = true)

    # `DissolvedParticulate` gives up production to the hard organic matter, so it adds to the mass which scavenges
    @test all(scavenged_iron(dissolved_particulate(), 0.1) .<= scavenged_iron(dissolved_particulate(), 0))
    @test scavenged_iron(dissolved_particulate(), 0.1) != scavenged_iron(dissolved_particulate(), 0)

    # other detritus do not, so there is none
    @test scavenged_iron(single_class(), 0.1) == scavenged_iron(single_class(), 0)
end

@testset "SimpleIron with sinking particulate iron" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 4), extent=(1, 1, 400))

    for open_bottom in (true, false)
        iron = SimpleIron(scavenging = ParticleScavenging(),
                          sinking = ImplicitSinking(grid, (; PFe = 100); open_bottom))

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    plankton = ImplicitProductivity(; nutrient_half_saturations = (phosphate = 1.0, iron = 0.001)),
                                                    nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                                    detritus = DissolvedParticulate(grid, :DOP, :POP;
                                                                                    implicit_sinking = true,
                                                                                    store_flux = true,
                                                                                    open_bottom = false),
                                                    light_attenuation)

        model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
        set!(model, Fe = 1e-3, PO₄ = 1, DOP = 0.1)

        bgc = model.biogeochemistry.underlying_biogeochemistry

        total_iron() = sum(Array(interior(model.tracers.Fe))) + iron_ratio(bgc.plankton, bgc) * sum(Array(interior(model.tracers.DOP)))

        initial_iron = total_iron()

        for _ in 1:10
            time_step!(model, 3600)
        end

        released = Array(interior(iron.sinking.remineralisation.PFe))
        floor_flux = first(Array(interior(iron.sinking.floor_flux.PFe)))

        # nothing sinks into the top cell, and what is scavenged below is released as it sinks
        @test all(released[1, 1, 1:3] .> 0)

        if open_bottom
            # the scavenged iron reaching the floor leaves
            @test floor_flux > 0
            @test total_iron() < initial_iron
        else
            # fails if the iron is updated before the detritus, whose flux it is scavenged onto
            @test floor_flux == 0
            @test total_iron() ≈ initial_iron rtol = 1e-12
        end
    end
end

using Oceananigans: fields
using OceanBioME.Models.NutrientsPlanktonDetritusModels: solid_waste, particulate_iron_production, dissolved_waste

@testset "SimpleIron with PrognosticLigand" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 2), extent=(1, 1, 2))
    Δz = 1
    PAR = 100 # `light_attenuation`'s

    @test_throws ArgumentError SimpleIron(total_ligand = PrognosticLigand())

    # explicitly sinking detritus is not supported
    @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                         nutrients = Nutrients(; phosphate = OceanBioME.PO₄,
                                                                                 iron = SimpleIron(; scavenging = ParticleScavenging(),
                                                                                                     total_ligand = PrognosticLigand())),
                                                         detritus = DissolvedParticulate(grid, :DOP, :POP),
                                                         light_attenuation)

    detritus() = DissolvedParticulate(grid, :DOP, :POP; dissolution_lengths = (; POP = 100.0),
                                      implicit_sinking = true, store_flux = true)

    iron_biogeochemistry(total_ligand; detritus = detritus(), light_attenuation = light_attenuation,
                         phosphate = OceanBioME.PO₄, nitrogen = nothing) =
        NutrientsPlanktonDetritus(grid;
                                  plankton = Abiotic(),
                                  nutrients = Nutrients(; phosphate, nitrogen,
                                                          iron = SimpleIron(; scavenging = ParticleScavenging(),
                                                                              ligand_stability = 1e8, total_ligand)),
                                  detritus,
                                  light_attenuation)

    Lₜ = PrognosticLigand()
    biogeochemistry = iron_biogeochemistry(Lₜ)
    @test :Lig in required_biogeochemical_tracers(biogeochemistry)

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
    uniform_model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry = iron_biogeochemistry(1e-3))

    Fe, Lig = 1e-3, 1e-3
    set!(model, Fe = Fe, Lig = Lig, PO₄ = 1.0)
    set!(uniform_model, Fe = Fe, PO₄ = 1.0)

    bgc = model.biogeochemistry.underlying_biogeochemistry
    uniform_bgc = uniform_model.biogeochemistry.underlying_biogeochemistry
    aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

    # a POP flux of 1e-6 mmol P m⁻² s⁻¹ into the bottom cell, and remineralisation in both
    F, R = 1e-6, 1e-8
    function prescribe_sinking!(bgc)
        CUDA.@allowscalar bgc.detritus.sinking.flux.POP[1, 1, 2] = F
        interior(bgc.detritus.sinking.remineralisation.POP) .= R
    end

    prescribe_sinking!(bgc)
    prescribe_sinking!(uniform_bgc)

    # the iron sees the ligand tracer as the uniform ligand
    for k in 1:2
        @test CUDA.@allowscalar(bgc(1, 1, k, grid, Val(:Fe), model.clock, model.tracers, aux)) ≈
              CUDA.@allowscalar(uniform_bgc(1, 1, k, grid, Val(:Fe), uniform_model.clock, uniform_model.tracers, aux))
    end

    R_C = R * carbon_ratio(bgc.plankton, bgc)
    M = F * carbon_ratio(bgc.plankton, bgc) * 100 * 3 * 12.01 # ng cm⁻² s⁻¹
    FeL = last(free_and_bound_iron(Fe, Lig, 1e8))
    ramp = Lig / Lₜ.low_ligand_threshold

    bottom = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Lig), model.clock, model.tracers, aux)
    top    = CUDA.@allowscalar bgc(1, 1, 2, grid, Val(:Lig), model.clock, model.tracers, aux)

    @test bottom ≈ Lₜ.production_ratio * R_C - Lₜ.scavenging_rate * M * FeL / (365 * 86400) - ramp * Lₜ.degradation_ratio * R_C
    @test top ≈ Lₜ.production_ratio * R_C -
                Lₜ.photodegradation_rate * log(PAR) * Lₜ.photodegradation_depth / Δz * Lig -
                ramp * Lₜ.degradation_ratio * R_C

    # the uptake and bacterial degradation are not reduced above the low ligand threshold
    set!(model, Lig = 2e-3)
    prescribe_sinking!(bgc) # setting the model recomputes it
    bottom = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Lig), model.clock, model.tracers, aux)
    @test bottom ≈ Lₜ.production_ratio * R_C - Lₜ.scavenging_rate * M * last(free_and_bound_iron(Fe, 2e-3, 1e8)) / (365 * 86400) -
                   Lₜ.degradation_ratio * R_C

    # and without ligand, or where it is negative, there is only the production
    for Lig in (0, -1e-3)
        set!(model, Lig = Lig)
        prescribe_sinking!(bgc)
        @test CUDA.@allowscalar(bgc(1, 1, 1, grid, Val(:Lig), model.clock, model.tracers, aux)) ≈ Lₜ.production_ratio * R_C
    end

    set!(model, Lig = Lig)
    prescribe_sinking!(bgc)

    # the photodegradation needs the light, and there is none where the PAR is below 1 W m⁻²
    @test :PAR in Oceananigans.Biogeochemistry.required_biogeochemical_auxiliary_fields(biogeochemistry)

    dark_model = NonhydrostaticModel(grid; advection = nothing,
                                     biogeochemistry = iron_biogeochemistry(Lₜ; light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(0.5))))
    set!(dark_model, Fe = Fe, Lig = Lig, PO₄ = 1.0)
    dark_bgc = dark_model.biogeochemistry.underlying_biogeochemistry
    interior(dark_bgc.detritus.sinking.remineralisation.POP) .= R

    @test CUDA.@allowscalar(dark_bgc(1, 1, 2, grid, Val(:Lig), dark_model.clock, dark_model.tracers,
                                     biogeochemical_auxiliary_fields(dark_model.biogeochemistry))) ≈
          Lₜ.production_ratio * R_C - ramp * Lₜ.degradation_ratio * R_C

    # the particulate remineralisation of single class detritus
    single_class_model = NonhydrostaticModel(grid; advection = nothing,
                                             biogeochemistry = iron_biogeochemistry(Lₜ; phosphate = nothing, nitrogen = OceanBioME.N,
                                                                                    detritus = Detritus(grid; implicit_sinking = true, store_flux = true)))
    set!(single_class_model, Fe = Fe, Lig = Lig, N = 1.0)
    single_class_bgc = single_class_model.biogeochemistry.underlying_biogeochemistry
    interior(single_class_bgc.detritus.sinking.remineralisation.D) .= R

    @test CUDA.@allowscalar(single_class_bgc(1, 1, 1, grid, Val(:Lig), single_class_model.clock, single_class_model.tracers, aux)) ≈
          (Lₜ.production_ratio - ramp * Lₜ.degradation_ratio) * R * carbon_ratio(single_class_bgc.plankton, single_class_bgc)

    time_step!(model, 1.0)
    @test CUDA.@allowscalar all(isfinite, interior(model.tracers.Lig))

    # with an `IronQuota` the plankton's gross iron uptake is the quota times all of their production
    plankton = ImplicitProductivity(; iron_ratio = IronQuota(), nutrient_half_saturations = (phosphate = 0.5, iron = 1e-4))

    function quota_model(Lₜ; plankton = plankton)
        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    plankton,
                                                    nutrients = Nutrients(; phosphate = OceanBioME.PO₄,
                                                                            iron = SimpleIron(; scavenging = ParticleScavenging(),
                                                                                                total_ligand = Lₜ,
                                                                                                sinking = ImplicitSinking(grid, (; PFe = 100)))),
                                                    detritus = detritus(),
                                                    light_attenuation)

        model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
        set!(model, Fe = Fe, Lig = Lig, PO₄ = 1.0)

        return model, model.biogeochemistry.underlying_biogeochemistry, biogeochemical_auxiliary_fields(model.biogeochemistry)
    end

    Lig_tendency(model, bgc, aux) = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Lig), model.clock, model.tracers, aux)

    # only the uptake (`dissolved_production_ratio` defaults to `production_ratio`)
    Lₜ = PrognosticLigand(; production_ratio = 0, degradation_ratio = 0, scavenging_rate = 0, photodegradation_rate = 0)
    model, bgc, aux = quota_model(Lₜ)

    particulate = CUDA.@allowscalar particulate_iron_production(1, 1, 1, grid, bgc.plankton, bgc, fields(model), aux)
    U = particulate / (1 - plankton.dissolved_fraction_of_waste)
    @test particulate > 0
    @test Lig_tendency(model, bgc, aux) ≈ -ramp * Lₜ.uptake_ratio * U

    # and with a fixed Fe:P the ratio times their production
    fixed_ratio = ImplicitProductivity(; nutrient_half_saturations = (phosphate = 0.5, iron = 1e-4))
    model, bgc, aux = quota_model(Lₜ; plankton = fixed_ratio)

    production = CUDA.@allowscalar solid_waste(1, 1, 1, grid, bgc.plankton, bgc, fields(model), aux) / (1 - fixed_ratio.dissolved_fraction_of_waste)
    @test production > 0
    @test Lig_tendency(model, bgc, aux) ≈ -ramp * Lₜ.uptake_ratio * fixed_ratio.iron_ratio * production

    # only the production from the dissolved organic matter
    Lₜ = PrognosticLigand(; production_ratio = 0, dissolved_production_ratio = 6e-6, degradation_ratio = 0,
                            uptake_ratio = 0, scavenging_rate = 0, photodegradation_rate = 0)
    model, bgc, aux = quota_model(Lₜ)

    Dₚ = CUDA.@allowscalar dissolved_waste(1, 1, 1, grid, bgc.plankton, bgc, fields(model), aux) * carbon_ratio(bgc.plankton, bgc)
    @test Dₚ > 0
    @test Lig_tendency(model, bgc, aux) ≈ Lₜ.dissolved_production_ratio * Dₚ
end

@testset "ImplicitProductivity with IronQuota" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 4), extent=(1, 1, 400))

    plankton = ImplicitProductivity(; iron_ratio = IronQuota(; maximum_ratio = 4e-3, minimum_ratio = 3e-4, saturating_iron = 3e-4),
                                      nutrient_half_saturations = (phosphate = 0.5, iron = 1e-4))

    @test occursin("Fe = 106.0:16.0:1:(0.0003 to 0.004, varying with the dissolved iron)", sprint(show, plankton))

    # without a sinking class the iron of the solid waste would be lost
    @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                         plankton,
                                                         nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron = SimpleIron()),
                                                         detritus = DissolvedParticulate(grid, :DOP, :POP),
                                                         light_attenuation)

    iron = SimpleIron(scavenging = ParticleScavenging(),
                      sinking = ImplicitSinking(grid, (; PFe = 100); open_bottom = false))

    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                plankton,
                                                nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                                detritus = DissolvedParticulate(grid, :DOP, :POP;
                                                                                dissolution_lengths = (; POP = 100),
                                                                                implicit_sinking = true,
                                                                                store_flux = true,
                                                                                open_bottom = false),
                                                light_attenuation)

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)

    # from the bottom: the quota at its minimum, on its ramp, saturated, and above saturation
    Fe = [1e-5, 1.5e-4, 3e-4, 1e-3]
    Q  = [3e-4, 2e-3,   4e-3, 4e-3]
    set!(model, Fe = reshape(Fe, 1, 1, 4), PO₄ = 1, DOP = 0.1)

    bgc = model.biogeochemistry.underlying_biogeochemistry
    aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

    produced = CUDA.@allowscalar [particulate_iron_production(1, 1, k, grid, bgc.plankton, bgc, fields(model), aux) for k in 1:4]
    waste    = CUDA.@allowscalar [solid_waste(1, 1, k, grid, bgc.plankton, bgc, fields(model), aux) for k in 1:4]

    @test all(waste .> 0)
    @test produced ≈ Q .* waste

    for _ in 1:10
        time_step!(model, 3600)
    end

    final_Fe = Array(interior(model.tracers.Fe, 1, 1, :))

    # the organic matter carries no iron, so with a closed bottom the dissolved iron is conserved: what the solid waste
    # takes and what is scavenged is released below
    @test sum(final_Fe) ≈ sum(Fe) rtol = 1e-12

    # and it is carried from the top to the bottom
    @test final_Fe[4] < Fe[4]
    @test final_Fe[1] > Fe[1]
end

@testset "IronQuota without iron" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 4), extent=(1, 1, 400))

    biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                plankton = ImplicitProductivity(; iron_ratio = IronQuota(),
                                                                                  nutrient_half_saturations = (; phosphate = 0.5)),
                                                nutrients = Nutrients(; phosphate = OceanBioME.PO₄),
                                                detritus = DissolvedParticulate(grid, :DOP, :POP;
                                                                                implicit_sinking = true,
                                                                                open_bottom = false),
                                                light_attenuation)

    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry)
    set!(model, PO₄ = 1, DOP = 0.1)

    total_phosphorus() = sum(Array(interior(model.tracers.PO₄))) + sum(Array(interior(model.tracers.DOP)))

    initial_phosphorus = total_phosphorus()

    for _ in 1:10
        time_step!(model, 3600)
    end

    # the quota has nothing to act on, and the model runs as it does with a fixed ratio
    @test CUDA.@allowscalar model.tracers.PO₄[1, 1, 4] < 1
    @test total_phosphorus() ≈ initial_phosphorus rtol = 1e-12
end

using OceanBioME.Models.NutrientsPlanktonDetritusModels: nutrient_uptake

@testset "MARBL's iron and ligand with MultiElementRefractoryDissolvedParticulate" begin
    year = 365days
    Nz, Δz = 20, 100
    dust_deposition = 1e-8 # kg m⁻² s⁻¹

    # the parameters of MARBL (cesm2.2)
    marbl_particulate_iron = ProportionalRemineralisation(:POC; desorption_rate = 1e-4, reference_ratio = 3e-6)

    marbl_ligand() = PrognosticLigand(; uptake_ratio = 0.2, photodegradation_rate = 0.4373 * 4 / year,
                                        low_ligand_threshold = nothing, interface_light = true)

    interface_light(grid, surface_PAR = 100; kwargs...) =
        SingleBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; interface_field = ZFaceField(grid), kwargs...)

    # a column with silicon, calcium carbonate and dust whose organic matter and minerals cannot leave, after one update
    # of the state
    function iron_column(FT = Float64; total_ligand = 1e-3, open_bottom = false, store_flux = false, surface_PAR = 100, subcolumns = nothing,
                                       particulate_iron = marbl_particulate_iron, initial_conditions...)

        grid = RectilinearGrid(architecture, FT; size = (1, 1, Nz), extent = (1, 1, Nz * Δz))

        iron = SimpleIron{FT}(; scavenging = ParticleScavenging(), ligand_stability = 1e8, total_ligand,
                                sinking = ImplicitSinking(grid, (; PFe = particulate_iron); open_bottom, store_flux))

        biogeochemistry = NutrientsPlanktonDetritus(grid;
                                                    nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄,
                                                                            iron, silicate = OceanBioME.Si),
                                                    plankton = SiliceousPlankton(),
                                                    detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dust_deposition,
                                                                                                          open_bottom = false),
                                                    inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true, open_bottom = false),
                                                    light_attenuation = interface_light(grid, surface_PAR; subcolumns))

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)
        set!(model; N = 10, PO₄ = 1, Fe = 1e-3, Si = 20, DIC = 2000, Alk = 2300, initial_conditions...)

        return model, biogeochemistry.underlying_biogeochemistry
    end

    cpu_column(field) = vec(on_architecture(CPU(), interior(field)))
    flux_into(flux) = cpu_column(flux)[2:end]

    column_tendency(model, bgc, name) =
        CUDA.@allowscalar [bgc(1, 1, k, model.grid, Val(name), model.clock, fields(model), biogeochemical_auxiliary_fields(model.biogeochemistry))
                           for k in 1:Nz]

    # MARBL's `sinking_mass` in `compute_scavenging` (ng cm⁻² s⁻¹), into the top of each cell
    function sinking_particle_mass(bgc)
        detritus_flux = bgc.detritus.sinking.flux
        calcium_carbonate_flux = bgc.inorganic_carbon.sinking.flux

        dust = flux_into(detritus_flux.soft_dust) .+ flux_into(detritus_flux.hard_dust)
        dust[Nz] = dust_deposition

        organic_matter = 100 * 3 * 12.01 .* flux_into(detritus_flux.POC)
        opal = 100 * 60.08 .* flux_into(detritus_flux.PSi)
        calcium_carbonate = 100 * 100.09 .* (flux_into(calcium_carbonate_flux.soft_CaCO₃) .+ flux_into(calcium_carbonate_flux.hard_CaCO₃))

        # 1 kg m⁻² is 0.1 g cm⁻², which MARBL's `dust_Fe_scavenge_scale` turns into ng cm⁻²
        return organic_matter, opal, calcium_carbonate, 1e9 * 0.1 .* dust
    end

    @testset "Sinking particle mass" begin
        model, bgc = iron_column()
        auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

        masses = sinking_particle_mass(bgc)
        Fe′, FeL = free_and_bound_iron(1e-3, 1e-3, 1e8)

        scavenging = CUDA.@allowscalar [OceanBioME.implicit_sinking_production(1, 1, k, model.grid, bgc.nutrients.iron, bgc, fields(model),
                                                                              auxiliary_fields, Val(:PFe)) for k in 1:Nz]

        # only the dust enters the surface cell, and all four sink into the floor cell
        @test sum(masses)[Nz] == last(masses)[Nz] > 0
        @test all(mass -> first(mass) > 0, masses)

        @test all(isapprox.(scavenging, sum(masses) .* (22 * Fe′ + 1.2 * FeL) ./ year, rtol = 1e-10))
    end

    @testset "The class the particulate iron follows is one the detritus stores the flux of" begin
        grid = RectilinearGrid(architecture; size = (1, 1, Nz), extent = (1, 1, Nz * Δz))
        iron = SimpleIron(; sinking = ImplicitSinking(grid, (; PFe = marbl_particulate_iron)))

        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; iron),
                                                             detritus = Detritus(grid; implicit_sinking = true, store_flux = true))

        @test_throws ArgumentError NutrientsPlanktonDetritus(grid; nutrients = Nutrients(; iron), detritus = Detritus(grid))
    end

    @testset "A class followed by any component's sinking is one whose flux is stored" begin
        grid = RectilinearGrid(architecture; size = (1, 1, Nz), extent = (1, 1, Nz * Δz))

        build(; particulate_iron = marbl_particulate_iron, detritus_lengths = NamedTuple(), calcium_carbonate_lengths = (soft_CaCO₃ = 500, hard_CaCO₃ = 40000)) =
            NutrientsPlanktonDetritus(grid;
                                      nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄, silicate = OceanBioME.Si,
                                                              iron = SimpleIron(; scavenging = ParticleScavenging(), ligand_stability = 1e8,
                                                                                  sinking = ImplicitSinking(grid, (; PFe = particulate_iron)))),
                                      plankton = SiliceousPlankton(),
                                      detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dissolution_length = detritus_lengths),
                                      inorganic_carbon = ImplicitCalciumCarbonate(grid; store_flux = true, dissolution_lengths = calcium_carbonate_lengths),
                                      light_attenuation = interface_light(grid))

        @test build() isa OceanBioME.DiscreteBiogeochemistry

        @test_throws "`PFe` remineralises with `POCC`" build(particulate_iron = ProportionalRemineralisation(:POCC))
        @test_throws "`POP` remineralises with `POCC`" build(detritus_lengths = (; POP = ProportionalRemineralisation(:POCC)))
        @test_throws "`hard_CaCO₃` remineralises with `soft`" build(calcium_carbonate_lengths = (soft_CaCO₃ = 500, hard_CaCO₃ = ProportionalRemineralisation(:soft)))
    end

    @testset "Particulate iron remineralises with the particulate organic carbon" begin
        # the plankton here have a fixed Fe:C, so the particulate iron is the scavenged iron alone and has no reference ratio
        particulate_iron = ProportionalRemineralisation(:POC; desorption_rate = 1e-4, reference_ratio = 0)

        model, bgc = iron_column(; open_bottom = true, store_flux = true, particulate_iron)
        iron_sinking = bgc.nutrients.iron.sinking
        detritus_sinking = bgc.detritus.sinking

        iron_flux = flux_into(iron_sinking.flux.PFe)
        carbon_flux = flux_into(detritus_sinking.flux.POC)
        carbon_remineralisation = cpu_column(detritus_sinking.remineralisation.POC)
        iron_remineralisation = cpu_column(iron_sinking.remineralisation.PFe)

        # only the dust (10⁻⁸ kg m⁻² s⁻¹, which is 1 ng cm⁻² s⁻¹) enters the surface cell, and all the iron it scavenges
        # there sinks out of it
        Fe′, FeL = free_and_bound_iron(1e-3, 1e-3, 1e8)

        @test iron_remineralisation[Nz] == 0
        @test cpu_column(iron_sinking.flux.PFe)[Nz] ≈ (22 * Fe′ + 1.2 * FeL) / year * Δz rtol = 1e-10

        # below, 10⁻⁴ m⁻¹ of the flux entering each cell desorbs, and the rest is lost in the proportion that the
        # particulate organic carbon is
        proportional = carbon_remineralisation[1:Nz-1] .* iron_flux[1:Nz-1] ./ carbon_flux[1:Nz-1]

        @test all(cpu_column(iron_sinking.flux.PFe)[1:Nz] .> 0)
        @test all(isapprox.(iron_remineralisation[1:Nz-1], proportional .+ 1e-4 .* iron_flux[1:Nz-1], rtol = 1e-10))
        @test iron_remineralisation[Nz-1] / iron_flux[Nz-1] > 1e-4

        # the scavenged iron leaves only through the floor
        floor_flux = first(cpu_column(iron_sinking.floor_flux.PFe))

        @test floor_flux > 0
        @test sum(column_tendency(model, bgc, :Fe)) * Δz ≈ -floor_flux rtol = 1e-8
    end

    @testset "Iron is conserved with a closed bottom ($FT)" for FT in (Float64, Float32)
        model, bgc = iron_column(FT; total_ligand = marbl_ligand(), Lig = 1e-3)

        initial_iron = sum(cpu_column(model.tracers.Fe))

        for _ in 1:10
            time_step!(model, 600)
        end

        @test maximum(cpu_column(bgc.nutrients.iron.sinking.remineralisation.PFe)) > 0
        @test cpu_column(model.tracers.Fe)[Nz] < 1e-3
        @test sum(cpu_column(model.tracers.Fe)) ≈ initial_iron rtol = (FT == Float64 ? 1e-12 : 1e-5)
    end

    @testset "Ligand" begin
        surface_PAR, Lig = 2, 1e-3

        # the first sub-column is lit at the top face of the surface cell and the second dark
        @test 3.4 * surface_PAR > 1 > 0.2 * surface_PAR

        model, bgc = iron_column(; total_ligand = marbl_ligand(), surface_PAR, Lig,
                                   subcolumns = SubcolumnPAR(area_fractions = (0.25, 0.75), shortwave_ratios = (3.4, 0.2)))

        auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

        plankton_column(rate) = CUDA.@allowscalar [rate(1, 1, k, model.grid, bgc.plankton, bgc, fields(model), auxiliary_fields) for k in 1:Nz]

        particulate_remineralisation = cpu_column(bgc.detritus.sinking.remineralisation.POC)
        dissolved_production = carbon_ratio(bgc.plankton, bgc) .* plankton_column(dissolved_waste)
        iron_uptake = iron_ratio(bgc.plankton, bgc) .* plankton_column(nutrient_uptake)

        M = sum(sinking_particle_mass(bgc))
        FeL = last(free_and_bound_iron(1e-3, Lig, 1e8))

        production = 1e-4 .* (particulate_remineralisation .+ dissolved_production)
        scavenging = 0.015 .* M .* FeL ./ year
        uptake = 0.2 .* iron_uptake
        degradation = 9.4e-5 .* particulate_remineralisation

        photodegradation = zeros(Nz)
        photodegradation[Nz] = 0.25 * log(3.4 * surface_PAR) * 0.4373 * (10 / Δz) * (4 / year) * Lig

        @test all(term -> all(term .> 0), (production, scavenging, uptake, degradation))

        @test all(isapprox.(column_tendency(model, bgc, :Lig), production .- scavenging .- uptake .- photodegradation .- degradation, rtol = 1e-8))
    end

    @testset "Construction" begin
        grid = RectilinearGrid(architecture; size = (1, 1, Nz), extent = (1, 1, Nz * Δz))

        # the scavenged iron needs a sinking class
        @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                             nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄,
                                                                                     iron = SimpleIron(; scavenging = ParticleScavenging())),
                                                             detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true),
                                                             light_attenuation = interface_light(grid))

        # and the ligand's `interface_light` a light attenuation model which records the light at the cell faces
        @test_throws ArgumentError NutrientsPlanktonDetritus(grid;
                                                             nutrients = Nutrients(; phosphate = OceanBioME.PO₄,
                                                                                     iron = SimpleIron(; scavenging = ParticleScavenging(),
                                                                                                         total_ligand = marbl_ligand())),
                                                             detritus = DissolvedParticulate(grid, :DOP, :POP; implicit_sinking = true, store_flux = true),
                                                             light_attenuation)
    end
end

@testset "MITgcmDIC stepping" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 2))
    model = NonhydrostaticModel(grid; advection = nothing, biogeochemistry = MITgcmDIC(grid))
    set!(model, Fe = 1e-4, PO₄ = 1.0, DOP = 0.1, POP = 0.1, DIC = 2000.0, Alk = 2300.0, O₂ = 200.0)
    time_step!(model, 1.0)
    @test CUDA.@allowscalar model.tracers.Fe[1, 1, 1] != 1e-4
end

using Oceananigans.Units: day
using OceanBioME.Models.CarbonChemistryModel: calcium_carbonate_saturation

# a single-cell explicit-calcium-carbonate model with prescribed T/S (T and S are required for the carbon
# chemistry). Ω is not automatically updated, so tests that call the tendency directly set it by hand.
function explicit_calcium_carbonate_model(grid;
                                plankton = Abiotic(),
                                nutrients = Nutrients(nothing, nothing, nothing, nothing),
                                detritus = InstantRemineralisationDetritus(),
                                T = 15.0, S = 35.0,
                                kwargs...)
    inorganic_carbon = ExplicitCalciumCarbonate(grid; kwargs...)

    biogeochemistry = NutrientsPlanktonDetritus(grid;
        plankton, nutrients, detritus, inorganic_carbon,
        light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100)))

    return NonhydrostaticModel(grid;
        biogeochemistry, advection = nothing,
        auxiliary_fields = (T = ConstantField(T), S = ConstantField(S)))
end

@testset "ExplicitCalciumCarbonate" begin
    grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 2))

    @testset "construction and tracers" begin
        model  = explicit_calcium_carbonate_model(grid)
        model2 = explicit_calcium_carbonate_model(grid; replicates = 2)

        @test :CaCO₃ in keys(model.tracers)
        @test (:DIC, :Alk, :CaCO₃) ⊆ keys(model.tracers)

        @test (:DIC1, :DIC2, :Alk1, :Alk2, :CaCO₃1, :CaCO₃2) ⊆ keys(model2.tracers)
        @test model2.biogeochemistry.underlying_biogeochemistry.inorganic_carbon isa ExplicitCalciumCarbonate{2}
    end

    @testset "dissolution rate law (machine precision)" begin
        k, m = 0.2 / day, 1.5
        model = explicit_calcium_carbonate_model(grid;
            calcium_carbonate_dissolution_rate = k, calcium_carbonate_dissolution_exponent = m)

        set!(model, DIC = 2000, Alk = 2300, CaCO₃ = 3.0)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        Ωfield = bgc.inorganic_carbon.calcium_carbonate_saturation[1]

        Ωval  = 0.4                # undersaturated → dissolution active
        CaCO₃ = 3.0
        set!(Ωfield, Ωval)

        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)
        expected_dissolution = k * max(0, 1 - Ωval)^m * CaCO₃

        tCaCO₃ = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃), model.clock, model.tracers, aux)
        tDIC   = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:DIC),   model.clock, model.tracers, aux)
        tAlk   = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Alk),   model.clock, model.tracers, aux)

        # calcium carbonate dissolves; DIC and Alk gain 1× and 2× that (no biology ⇒ no other carbon/alkalinity source)
        @test tCaCO₃ ≈ -expected_dissolution
        @test tDIC   ≈  expected_dissolution
        @test tAlk   ≈  2 * expected_dissolution

        # supersaturated ⇒ no dissolution and, by default, no precipitation
        set!(Ωfield, 2.5)
        @test (CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃), model.clock, model.tracers, aux)) == 0
    end

    @testset "abiotic precipitation rate law" begin
        k, n = 0.1 / day, 2.0
        model = explicit_calcium_carbonate_model(grid;
            calcium_carbonate_precipitation_rate = k, calcium_carbonate_precipitation_exponent = n)

        set!(model, DIC = 2000, Alk = 2300, CaCO₃ = 3.0)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        Ωfield = bgc.inorganic_carbon.calcium_carbonate_saturation[1]

        Ωval  = 2.5                # supersaturated → precipitation active
        CaCO₃ = 3.0
        set!(Ωfield, Ωval)

        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)
        expected_precipitation = k * max(0, Ωval - 1)^n * CaCO₃

        tCaCO₃ = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃), model.clock, model.tracers, aux)
        tDIC   = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:DIC),   model.clock, model.tracers, aux)
        tAlk   = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Alk),   model.clock, model.tracers, aux)

        @test tCaCO₃ ≈  expected_precipitation
        @test tDIC   ≈ -expected_precipitation
        @test tAlk   ≈ -2 * expected_precipitation
    end

    @testset "prescribed Ω" begin
        k, m = 2e-5, 4.7
        Ω = CenterField(grid)
        set!(Ω, 0.7)

        model = explicit_calcium_carbonate_model(grid; prescribed_saturation = Ω,
            calcium_carbonate_dissolution_rate = k, calcium_carbonate_dissolution_exponent = m)

        # `set!` updates the state, which leaves a prescribed Ω as it is, and computes the tendencies
        set!(model, DIC = 2000, Alk = 2300, CaCO₃ = 3.0)

        @test first(on_architecture(CPU(), interior(model.timestepper.Gⁿ.CaCO₃))) ≈ -k * 0.3^m * 3.0
    end

    @testset "dissolution with a near-saturation regime" begin
        k, m, Ω₀, n = 3e-5, 4.7, 0.8, 0.11
        Ω = CenterField(grid)

        model = explicit_calcium_carbonate_model(grid; prescribed_saturation = Ω,
            calcium_carbonate_dissolution_rate = k, calcium_carbonate_dissolution_exponent = m,
            calcium_carbonate_dissolution_threshold = Ω₀, calcium_carbonate_near_saturation_dissolution_exponent = n)

        function dissolution(Ωval)
            set!(Ω, Ωval)
            set!(model, DIC = 2000, Alk = 2300, CaCO₃ = 3.0)
            return -first(on_architecture(CPU(), interior(model.timestepper.Gⁿ.CaCO₃)))
        end

        @test dissolution(0.5) ≈ k * 0.5^m * 3.0
        @test dissolution(0.9) ≈ k * (1 - Ω₀)^(m - n) * 0.1^n * 3.0
        @test dissolution(1.2) == 0
        @test dissolution(prevfloat(Ω₀)) ≈ dissolution(Ω₀)
    end

    @testset "Ω matches a direct carbon-chemistry call" begin
        model = explicit_calcium_carbonate_model(grid; T = 12.0, S = 34.0)
        set!(model, DIC = 2100, Alk = 2350, CaCO₃ = 4.0)

        update_biogeochemical_state!(model.biogeochemistry, model)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        Ωfield = bgc.inorganic_carbon.calcium_carbonate_saturation[1]

        z = znode(1, 1, 1, grid, Center(), Center(), Center())
        P = abs(z) * Oceananigans.defaults.gravitational_acceleration * 1026 / 100000
        Ωdirect = calcium_carbonate_saturation(bgc.inorganic_carbon.carbon_chemistry;
                                     DIC = 2100.0, T = 12.0, S = 34.0, Alk = 2350.0, water_pressure = P)

        @test (CUDA.@allowscalar Ωfield[1, 1, 1]) ≈ Ωdirect
    end

    @testset "biological calcium carbonate production (PhytoZoo, machine precision)" begin
        NPDM = OceanBioME.Models.NutrientsPlanktonDetritusModels
        function pz_model(ρ)
            biogeochemistry = NutrientsPlanktonDetritus(grid;
                plankton = PhytoZoo(grid; rain_ratio = ρ),
                nutrients = Nutrients(; nitrogen = OceanBioME.N),
                detritus = DissolvedParticulate(grid),
                inorganic_carbon = ExplicitCalciumCarbonate(grid),      # precipitation off by default
                light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100)))
            m = NonhydrostaticModel(grid; biogeochemistry, advection = nothing,
                auxiliary_fields = (T = ConstantField(15.0), S = ConstantField(35.0)))
            set!(m, N = 5, P = 1, Z = 0.5, DOM = 1, sPOM = 1, bPOM = 1, DIC = 2000, Alk = 2300, CaCO₃ = 3)
            return m
        end

        ρ = 0.1
        model_ρ = pz_model(ρ)
        model_0 = pz_model(0.0)

        bgc  = model_ρ.biogeochemistry.underlying_biogeochemistry
        bgc0 = model_0.biogeochemistry.underlying_biogeochemistry
        pl   = bgc.plankton

        Ωfield_ρ = bgc.inorganic_carbon.calcium_carbonate_saturation[1]
        Ωfield_0 = bgc0.inorganic_carbon.calcium_carbonate_saturation[1]
        set!(Ωfield_ρ, 2.5)
        set!(Ωfield_0, 2.5)

        aux = biogeochemical_auxiliary_fields(model_ρ.biogeochemistry)

        μP = CUDA.@allowscalar NPDM.PlanktonModels.phytoplankton_growth(1, 1, 1, grid, pl, bgc, model_ρ.tracers, aux)
        Gp = CUDA.@allowscalar NPDM.DetritusModels.grazing(1, 1, 1, grid, Val(:P), pl, bgc, model_ρ.tracers, aux)
        P  = CUDA.@allowscalar model_ρ.tracers.P[1, 1, 1]

        R = pl.carbon_ratio
        γ = pl.phytoplankton_exudation_fraction
        m = pl.phytoplankton_mortality_rate
        η = pl.zooplankton_calcium_carbonate_dissolution

        # ∂CaCO₃ = ρR[(1−η)Gₚ + m P²]   
        expected_CaCO₃ = ρ * R * ((1 - η) * Gp + m * P^2)
        tCaCO₃ = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃), model_ρ.clock, model_ρ.tracers, aux)
        @test tCaCO₃ ≈ expected_CaCO₃

        # DIC calcium carbonate term (isolated against ρ=0): −ρR[(1−γ)μP − η Gₚ]
        tDIC_calcium_carbonate = CUDA.@allowscalar (bgc(1, 1, 1, grid, Val(:DIC), model_ρ.clock, model_ρ.tracers, aux)
                                        - bgc0(1, 1, 1, grid, Val(:DIC), model_0.clock, model_0.tracers, aux))
        tAlk_calcium_carbonate = CUDA.@allowscalar (bgc(1, 1, 1, grid, Val(:Alk), model_ρ.clock, model_ρ.tracers, aux)
                                        - bgc0(1, 1, 1, grid, Val(:Alk), model_0.clock, model_0.tracers, aux))

        expected_DIC_calcium_carbonate = -ρ * R * ((1 - γ) * μP - η * Gp)
        @test tDIC_calcium_carbonate ≈ expected_DIC_calcium_carbonate
        @test tAlk_calcium_carbonate ≈ 2 * expected_DIC_calcium_carbonate

        # tendency-level carbon closure: ρR·∂P + ∂CaCO₃ + (DIC calcium carbonate term) = 0
        ∂P = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:P), model_ρ.clock, model_ρ.tracers, aux)
        @test ρ * R * ∂P + tCaCO₃ + tDIC_calcium_carbonate ≈ 0 atol = 1e-16
    end

    @testset "carbon conservation (explicit CaCO₃ pool)" begin
        ic = ExplicitCalciumCarbonate(grid)
        biogeochemistry = NutrientsPlanktonDetritus(grid;
            plankton = PhytoZoo(grid),
            nutrients = Nutrients(; nitrogen = OceanBioME.N),
            detritus = DissolvedParticulate(grid),
            inorganic_carbon = ic,
            light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100)))

        model = NonhydrostaticModel(grid;
            biogeochemistry, advection = nothing,
            auxiliary_fields = (T = ConstantField(15.0), S = ConstantField(35.0)))

        set!(model, N = 5, P = 1, Z = 0.5, DOM = 1, sPOM = 1, bPOM = 1, DIC = 2000, Alk = 2300, CaCO₃ = 3)

        # explicit element sum: total carbon = DIC + CaCO₃ + organic-pool carbon + living calcium carbonate (ρRP,
        # the calcium carbonate carried by phytoplankton under formation-at-production, weight R(1+ρ) on P).
        bgcu = model.biogeochemistry.underlying_biogeochemistry
        R = OceanBioME.Models.NutrientsPlanktonDetritusModels.carbon_ratio(bgcu.plankton, bgcu)
        ρ = bgcu.plankton.rain_ratio
        total_carbon(m) = CUDA.@allowscalar (m.tracers.DIC[1,1,1] + m.tracers.CaCO₃[1,1,1]
            + R * (1 + ρ) * m.tracers.P[1,1,1]
            + R * (m.tracers.Z[1,1,1] + m.tracers.DOM[1,1,1] + m.tracers.sPOM[1,1,1] + m.tracers.bPOM[1,1,1]))

        C₀ = total_carbon(model)
        initial = get_conservation_values(model.biogeochemistry, model.tracers)

        for _ in 1:100
            time_step!(model, 100)
        end

        C₁ = total_carbon(model)
        final = get_conservation_values(model.biogeochemistry, model.tracers)

        # total carbon is conserved, both by an explicit element sum and via conserved_tracers
        @test isapprox(C₁, C₀; rtol = 1e-8)
        @test isapprox(final.carbon, initial.carbon; rtol = 1e-8)
    end

    @testset "replicates are independent" begin
        model = explicit_calcium_carbonate_model(grid; replicates = 2,
            plankton = PhytoZoo(grid),
            nutrients = Nutrients(; nitrogen = OceanBioME.N),
            detritus = DissolvedParticulate(grid))

        bgc = model.biogeochemistry.underlying_biogeochemistry
        Ω1, Ω2 = bgc.inorganic_carbon.calcium_carbonate_saturation
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

        # identical state in both realisations ⇒ identical CaCO₃ tendency. Ω is set by hand
        # (undersaturated ⇒ dissolution active) *after* set!(model, …) since that recomputes it.
        set!(model, N = 5, P = 1, Z = 0.5, DOM = 1, sPOM = 1, bPOM = 1,
             DIC1 = 2000, Alk1 = 2300, CaCO₃1 = 3, DIC2 = 2000, Alk2 = 2300, CaCO₃2 = 3)
        set!(Ω1, 0.5)
        set!(Ω2, 0.5)

        t1 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃1), model.clock, model.tracers, aux)
        t2 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃2), model.clock, model.tracers, aux)
        @test t1 == t2

        # differing CaCO₃ ⇒ differing tendency (dissolution scales with the realisation's own CaCO₃)
        set!(model, CaCO₃2 = 30)
        set!(Ω1, 0.5)
        set!(Ω2, 0.5)
        t1b = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃1), model.clock, model.tracers, aux)
        t2b = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃2), model.clock, model.tracers, aux)
        @test t1b != t2b
    end

    @testset "per-replicate rate parameters (machine precision)" begin
        k1, k2 = 0.2 / day, 0.05 / day    # dissolution rates
        p1, p2 = 0.0, 0.1 / day           # precipitation rates
        m1, m2 = 1.0, 2.0                 # dissolution exponents

        model = explicit_calcium_carbonate_model(grid; replicates = 2,
            calcium_carbonate_dissolution_rate = (k1, k2),
            calcium_carbonate_dissolution_exponent = (m1, m2),
            calcium_carbonate_precipitation_rate = (p1, p2),
            calcium_carbonate_precipitation_exponent = 2)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        ic  = bgc.inorganic_carbon

        # scalars broadcast, tuples are kept per replicate and in order
        @test ic.calcium_carbonate_dissolution_rate       == (k1, k2)
        @test ic.calcium_carbonate_dissolution_exponent   == (m1, m2)
        @test ic.calcium_carbonate_precipitation_rate     == (p1, p2)
        @test ic.calcium_carbonate_precipitation_exponent == (2.0, 2.0)

        Ω1, Ω2 = ic.calcium_carbonate_saturation
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

        # identical state, undersaturated ⇒ only the dissolution parameters differ
        CaCO₃, Ωval = 3.0, 0.4
        set!(model, DIC1 = 2000, Alk1 = 2300, CaCO₃1 = CaCO₃,
                    DIC2 = 2000, Alk2 = 2300, CaCO₃2 = CaCO₃)
        set!(Ω1, Ωval)
        set!(Ω2, Ωval)

        t1 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃1), model.clock, model.tracers, aux)
        t2 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃2), model.clock, model.tracers, aux)

        # each replicate must use *its own* k and m (Abiotic plankton ⇒ no biological production)
        @test t1 ≈ -k1 * (1 - Ωval)^m1 * CaCO₃
        @test t2 ≈ -k2 * (1 - Ωval)^m2 * CaCO₃
        @test t1 != t2

        # DIC/Alk pick up the same per-replicate rates, 1x and 2x
        d1 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:DIC1), model.clock, model.tracers, aux)
        d2 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:DIC2), model.clock, model.tracers, aux)
        a2 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:Alk2), model.clock, model.tracers, aux)
        @test d1 ≈  k1 * (1 - Ωval)^m1 * CaCO₃
        @test d2 ≈  k2 * (1 - Ωval)^m2 * CaCO₃
        @test a2 ≈ 2k2 * (1 - Ωval)^m2 * CaCO₃

        # supersaturated ⇒ only the precipitation parameters differ, and p1 = 0 disables it
        set!(Ω1, 2.5)
        set!(Ω2, 2.5)
        s1 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃1), model.clock, model.tracers, aux)
        s2 = CUDA.@allowscalar bgc(1, 1, 1, grid, Val(:CaCO₃2), model.clock, model.tracers, aux)
        @test s1 == 0
        @test s2 ≈ p2 * (2.5 - 1)^2 * CaCO₃

        # a wrong-length tuple is rejected up front rather than in a kernel
        @test_throws ArgumentError ExplicitCalciumCarbonate(grid; replicates = 2,
            calcium_carbonate_dissolution_rate = (k1, k2, k1))
    end
end

using OceanBioME.Models.NutrientsPlanktonDetritusModels: nitrogen_ratio, carbon_ratio, solid_waste, inorganic_waste,
                                                         hard_organic_production, hard_organic_remineralisation,
                                                         calcium_carbonate_rain_ratio
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: growth_dependent_rain_ratio
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: primary_production,
                                                                               biological_calcium_carbonate_precipitation,
                                                                               net_calcium_carbonate_production,
                                                                               sinking_calcium_carbonate_dissolution,
                                                                               hard_organic_ratio

@testset "ImplicitCalciumCarbonate" begin
    Nz = 20
    grid = RectilinearGrid(architecture; size = (1, 1, Nz), extent = (1, 1, 2000))
    Δz = 100.0

    # light (and so production) decays over 50 m and is cut off below 300 m
    PAR = CenterField(grid)
    set!(PAR, (x, y, z) -> z > -300 ? 100 * exp(z / 50) : 0)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)

    function implicit_calcium_carbonate_model(; open_bottom, timestepper = :RungeKutta3, biogeochemistry_kwargs = (;), tracers = (), kwargs...)
        inorganic_carbon = ImplicitCalciumCarbonate(grid; replicates = 2, open_bottom, store_flux = true, kwargs...)
        biogeochemistry = MITgcmDIC(grid; inorganic_carbon, light_attenuation, open_bottom, implicit_sinking = true, store_flux = true,
                                    biogeochemistry_kwargs...)

        model = NonhydrostaticModel(grid; biogeochemistry, tracers, advection = nothing, timestepper)
        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC1 = 2000, Alk1 = 2300, DIC2 = 2100, Alk2 = 2350, O₂ = 200)

        return model
    end

    function growth_dependent_rain_ratio_model(; kwargs...)
        plankton = ImplicitProductivity(; maximum_community_productivity = 2 / 360days,
                                          light_half_saturation = 30,
                                          carbon_ratio = 117,
                                          rain_ratio = GrowthDependentRainRatio(),
                                          nutrient_half_saturations = (phosphate = 0.5, iron = 1.2e-4))

        model = implicit_calcium_carbonate_model(; biogeochemistry_kwargs = (; plankton), tracers = (:T, ), kwargs...)

        # 2, 0 and -2 °C in the three lit cells
        set!(model, T = (x, y, z) -> 3 + z / 50)

        return model
    end

    @testset "construction and tracers" begin
        @test required_biogeochemical_tracers(ImplicitCalciumCarbonate(grid)) == (:DIC, :Alk)
        @test required_biogeochemical_tracers(ImplicitCalciumCarbonate(grid; replicates = 2)) == (:DIC1, :DIC2, :Alk1, :Alk2)

        # the classes' shares of the production must sum to one for the calcium carbonate to be conserved
        @test_throws ArgumentError ImplicitCalciumCarbonate(grid; production_partitioning = (soft_CaCO₃ = 0.9, hard_CaCO₃ = 0.2))
    end

    @testset "carbon conservation with a closed bottom ($name)" for (name, biogeochemistry, initial_conditions, advection) in
        (("two particulate classes, part of their remineralisation dissolved",
          MITgcmDIC(grid;
                    detritus = DissolvedParticulate(grid, :DOP, (:sPOP, :bPOP);
                                                    particulate_waste_partitioning = (0.3, 0.7),
                                                    dissolved_fraction_of_remineralisation = (0.4, 0.2),
                                                    dissolution_lengths = (sPOP = 300, bPOP = 1500),
                                                    implicit_sinking = true,
                                                    open_bottom = false),
                    inorganic_carbon = ImplicitCalciumCarbonate(grid; open_bottom = false),
                    light_attenuation),
          (Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200), nothing),
         ("explicitly sinking detritus",
          MITgcmDIC(grid; open_bottom = false, inorganic_carbon = ImplicitCalciumCarbonate(grid; open_bottom = false), light_attenuation),
          (Fe = 1e-3, PO₄ = 2, DOP = 0.1, POP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200), Centered()),
         ("PhytoZoo",
          LOBSTER(grid; open_bottom = false, implicit_sinking = true, inorganic_carbon = ImplicitCalciumCarbonate(grid; open_bottom = false), light_attenuation),
          (NO₃ = 10, NH₄ = 0.1, P = 1, Z = 0.5, DOM = 0.5, DIC = 2000, Alk = 2300), nothing))

        model = NonhydrostaticModel(grid; biogeochemistry, advection)
        set!(model; initial_conditions...)

        initial_values = get_conservation_values(model.biogeochemistry, model.tracers)

        for _ in 1:10
            time_step!(model, 1day)
        end

        final_values = get_conservation_values(model.biogeochemistry, model.tracers)

        # calcium carbonate is sinking and dissolving
        sinking = biogeochemistry.underlying_biogeochemistry.inorganic_carbon.sinking
        @test sum(sum(Array(interior(dissolution))) for dissolution in sinking.remineralisation) > 0

        @test final_values.carbon ≈ initial_values.carbon rtol = 1e-12
    end

    @testset "particulate fraction" begin
        for f in (0.67, 0.4)
            model = implicit_calcium_carbonate_model(; open_bottom = true, particulate_fraction = f)

            bgc = model.biogeochemistry.underlying_biogeochemistry
            ic = bgc.inorganic_carbon
            aux = biogeochemical_auxiliary_fields(model.biogeochemistry)
            ρ = bgc.plankton.rain_ratio

            CUDA.@allowscalar for k in Nz-2:Nz
                # all the calcium carbonate formed, rain ratio × primary production, whatever the organic waste split
                formed = biological_calcium_carbonate_precipitation(1, 1, k, grid, bgc.plankton, bgc, model.tracers, aux)
                @test formed > 0
                @test formed ≈ ρ * primary_production(1, 1, k, grid, bgc.plankton, bgc, model.tracers, aux) rtol = 1e-12

                Π = sum(name -> OceanBioME.implicit_sinking_production(1, 1, k, grid, ic, bgc, model.tracers, aux, Val(name)),
                        keys(ic.production_partitioning))

                @test Π ≈ f * formed rtol = 1e-12

                # the rest dissolves where it forms
                dissolution = sinking_calcium_carbonate_dissolution(1, 1, k, values(ic.sinking.remineralisation))
                @test net_calcium_carbonate_production(1, 1, k, grid, bgc, model.tracers, aux) ≈ Π - dissolution rtol = 1e-12
            end
        end
    end

    @testset "hard organic matter" begin
        model = implicit_calcium_carbonate_model(; open_bottom = true)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        ic = bgc.inorganic_carbon
        detritus = bgc.detritus
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)
        fields = model.tracers

        r = 0.01 * 100.09 / 12.01 / bgc.plankton.carbon_ratio # mol P / mol CaCO₃

        CUDA.@allowscalar begin
            @test hard_organic_ratio(1, 1, Nz, grid, ic, bgc, fields) ≈ r rtol = 1e-12

            # its production is taken out of the POP's
            @test OceanBioME.implicit_sinking_production(1, 1, Nz, grid, detritus, bgc, fields, aux, Val(:POP)) ≈
                    solid_waste(1, 1, Nz, grid, bgc.plankton, bgc, fields, aux) -
                    r * sum(name -> OceanBioME.implicit_sinking_production(1, 1, Nz, grid, ic, bgc, fields, aux, Val(name)),
                            keys(ic.production_partitioning)) rtol = 1e-12

            # the organic phosphorus flux through each face, from what is produced and remineralised (into PO₄, as
            # `dissolved_fraction_of_remineralisation = 0`) above it, is the POP flux and the ratio × the calcium
            # carbonate flux
            F = 0.0
            for k in Nz:-1:1
                particulate_remineralisation = inorganic_waste(1, 1, k, grid, detritus, bgc, fields, aux) -
                                               detritus.dissolved_remineralisation_rate * fields.DOP[1, 1, k]

                F += (solid_waste(1, 1, k, grid, bgc.plankton, bgc, fields, aux) - particulate_remineralisation) * Δz

                F_CaCO₃ = ic.sinking.flux.soft_CaCO₃[1, 1, k] + ic.sinking.flux.hard_CaCO₃[1, 1, k]

                @test F ≈ detritus.sinking.flux.POP[1, 1, k] + r * F_CaCO₃ rtol = 1e-10
            end

            F_hard = r * (ic.sinking.floor_flux.soft_CaCO₃[1, 1, 1] + ic.sinking.floor_flux.hard_CaCO₃[1, 1, 1])
            @test F_hard > 0
            @test F ≈ detritus.sinking.floor_flux.POP[1, 1, 1] + F_hard rtol = 1e-10
        end

        # a ratio of 0 turns it off
        model = implicit_calcium_carbonate_model(; open_bottom = true, hard_organic_carbon_ratio = 0)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

        CUDA.@allowscalar begin
            @test hard_organic_production(1, 1, Nz, grid, bgc.inorganic_carbon, bgc, model.tracers, aux) == 0
            @test all(k -> hard_organic_remineralisation(1, 1, k, grid, bgc.inorganic_carbon, bgc, model.tracers, aux) == 0, 1:Nz)
            @test OceanBioME.implicit_sinking_production(1, 1, Nz, grid, bgc.detritus, bgc, model.tracers, aux, Val(:POP)) ==
                    solid_waste(1, 1, Nz, grid, bgc.plankton, bgc, model.tracers, aux)
        end
    end

    @testset "growth dependent rain ratio" begin
        r = GrowthDependentRainRatio()

        @test growth_dependent_rain_ratio(r, 0, -2) == 0
        @test growth_dependent_rain_ratio(r, 0, -5) == 0
        @test growth_dependent_rain_ratio(r, 0, 1) ≈ 0.095 / 2
        @test growth_dependent_rain_ratio(r, 0, 4) == 0.095
        @test growth_dependent_rain_ratio(r, 0, 20) == 0.095
        @test growth_dependent_rain_ratio(r, 0.1, 20) ≈ 0.095 / 3.25
        @test growth_dependent_rain_ratio(r, 1, 20) ≈ 0.095 / 226
        @test growth_dependent_rain_ratio(r, 0.1, 1) ≈ 0.095 / 6.5

        # a `CarbonateSystem`'s calcium carbonate is carried by the detritus at a fixed ratio
        @test_throws ArgumentError MITgcmDIC(grid; plankton = ImplicitProductivity(; rain_ratio = r,
                                                                                     nutrient_half_saturations = (phosphate = 0.5, iron = 1.2e-4)),
                                             light_attenuation)

        @test ImplicitProductivity(Float32; rain_ratio = r).rain_ratio isa GrowthDependentRainRatio{Float32}
        @test ImplicitProductivity(Float32).rain_ratio === 0.07f0

        # a number is the ratio of every cell
        model = implicit_calcium_carbonate_model(; open_bottom = true)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

        @test CUDA.@allowscalar calcium_carbonate_rain_ratio(1, 1, Nz, grid, bgc.plankton, bgc, model.tracers, aux) === 0.07

        model = growth_dependent_rain_ratio_model(; open_bottom = true)
        bgc = model.biogeochemistry.underlying_biogeochemistry
        ic = bgc.inorganic_carbon
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)
        α = bgc.plankton.maximum_community_productivity

        # the temperature is the model's tracer, not one the biogeochemistry requires
        @test :T ∉ required_biogeochemical_tracers(model.biogeochemistry)

        # the temperature term is 0, 1/3 and 2/3 in the three cells
        CUDA.@allowscalar for (k, temperature_term) in zip(Nz-2:Nz, (0, 1/3, 2/3))
            production = primary_production(1, 1, k, grid, bgc.plankton, bgc, model.tracers, aux)
            L = production / bgc.plankton.carbon_ratio / α
            R = 0.095 * temperature_term / (1 + (15 * L)^2)

            formed = biological_calcium_carbonate_precipitation(1, 1, k, grid, bgc.plankton, bgc, model.tracers, aux)
            @test 0 < L < 1
            @test formed ≈ R * production rtol = 1e-12

            # the tendencies and the sinking are given the same ratio
            Π = sum(name -> OceanBioME.implicit_sinking_production(1, 1, k, grid, ic, bgc, model.tracers, aux, Val(name)),
                    keys(ic.production_partitioning))

            @test Π ≈ ic.particulate_fraction * formed rtol = 1e-12
        end
    end

    @testset "growth dependent rain ratio with ExplicitCalciumCarbonate" begin
        one_cell_grid = RectilinearGrid(architecture; size=(1, 1, 1), extent=(1, 1, 2))

        biogeochemistry = MITgcmDIC(one_cell_grid;
                                    open_bottom = false,
                                    plankton = ImplicitProductivity(; rain_ratio = GrowthDependentRainRatio(),
                                                                      nutrient_half_saturations = (phosphate = 0.5, iron = 1.2e-4)),
                                    inorganic_carbon = ExplicitCalciumCarbonate(one_cell_grid),
                                    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100)))

        model = NonhydrostaticModel(one_cell_grid; biogeochemistry, advection = nothing,
                                    auxiliary_fields = (T = ConstantField(15.0), S = ConstantField(35.0)))

        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, POP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200, CaCO₃ = 3)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        R = carbon_ratio(bgc.plankton, bgc)

        total_carbon() = CUDA.@allowscalar model.tracers.DIC[1, 1, 1] + model.tracers.CaCO₃[1, 1, 1] +
                                           R * (model.tracers.DOP[1, 1, 1] + model.tracers.POP[1, 1, 1])

        initial_carbon = total_carbon()
        initial = get_conservation_values(model.biogeochemistry, model.tracers)

        for _ in 1:100
            time_step!(model, 100)
        end

        final = get_conservation_values(model.biogeochemistry, model.tracers)

        final_CaCO₃ = CUDA.@allowscalar model.tracers.CaCO₃[1, 1, 1]
        @test final_CaCO₃ > 3
        @test total_carbon() ≈ initial_carbon rtol = 1e-12
        @test final.carbon ≈ initial.carbon rtol = 1e-12
    end

    @testset "budget with an open bottom, $name rain ratio" for (name, construct_model) in
            (("constant", implicit_calcium_carbonate_model), ("growth dependent", growth_dependent_rain_ratio_model))

        model = construct_model(; open_bottom = true, timestepper = :QuasiAdamsBashforth2)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        ic = bgc.inorganic_carbon
        tracers = model.tracers
        R_CP = bgc.plankton.carbon_ratio
        R_AlkP = nitrogen_ratio(bgc.plankton, bgc) + 1
        Δt = 1day

        inventory(c) = CUDA.@allowscalar sum(interior(c)) * Δz

        phosphorus(tracers) = inventory(tracers.PO₄) + inventory(tracers.DOP)
        carbon(tracers, DIC) = inventory(DIC) + R_CP * inventory(tracers.DOP)
        alkalinity(tracers, Alk) = inventory(Alk) + R_AlkP * inventory(tracers.PO₄)

        # the floor fluxes of the state the Euler step's tendencies are computed from
        F_CaCO₃, F_P = CUDA.@allowscalar begin
            F_CaCO₃ = ic.sinking.floor_flux.soft_CaCO₃[1, 1, 1] + ic.sinking.floor_flux.hard_CaCO₃[1, 1, 1]
            F_CaCO₃, bgc.detritus.sinking.floor_flux.POP[1, 1, 1] + hard_organic_ratio(1, 1, 1, grid, ic, bgc, tracers) * F_CaCO₃
        end

        P₀ = phosphorus(tracers)
        C₀ = (carbon(tracers, tracers.DIC1), carbon(tracers, tracers.DIC2))
        A₀ = (alkalinity(tracers, tracers.Alk1), alkalinity(tracers, tracers.Alk2))

        time_step!(model, Δt; euler = true)

        P₁ = phosphorus(tracers)
        C₁ = (carbon(tracers, tracers.DIC1), carbon(tracers, tracers.DIC2))
        A₁ = (alkalinity(tracers, tracers.Alk1), alkalinity(tracers, tracers.Alk2))

        @test all(name -> all(isfinite, interior(tracers[name])), keys(tracers))

        @test F_P > 0 && F_CaCO₃ > 0
        @test (P₁ - P₀) / Δt ≈ -F_P rtol = 1e-8 atol = 1e-13 * P₀ / Δt

        for n in 1:2
            @test (C₁[n] - C₀[n]) / Δt ≈ -(F_CaCO₃ + R_CP * F_P) rtol = 1e-8 atol = 1e-13 * C₀[n] / Δt
            @test (A₁[n] - A₀[n]) / Δt ≈ -2 * F_CaCO₃ rtol = 1e-8 atol = 1e-13 * A₀[n] / Δt
        end
    end

    @testset "dissolution follows the length scale (machine precision)" begin
        ℓ = 300.0
        model = implicit_calcium_carbonate_model(; open_bottom = true,
                                                   dissolution_lengths = (; CaCO₃ = ℓ),
                                                   production_partitioning = (; CaCO₃ = 1))

        bgc = model.biogeochemistry.underlying_biogeochemistry
        sinking = bgc.inorganic_carbon.sinking
        aux = biogeochemical_auxiliary_fields(model.biogeochemistry)

        CUDA.@allowscalar begin
            # the flux leaving the bottom of each cell is what entered it and was produced in it, dissolving over ℓ
            F = 0.0
            for k in Nz:-1:1
                Π = OceanBioME.implicit_sinking_production(1, 1, k, grid, bgc.inorganic_carbon, bgc,
                                                           model.tracers, aux, Val(:CaCO₃))
                F_in = F
                F = F_in * exp(-Δz / ℓ) + Π * ℓ * (1 - exp(-Δz / ℓ))

                @test sinking.remineralisation.CaCO₃[1, 1, k] ≈ Π + (F_in - F) / Δz rtol = 1e-12
            end

            @test sinking.floor_flux.CaCO₃[1, 1, 1] ≈ F rtol = 1e-12

            # well below the production the flux decays by exp(-Δz / ℓ) a cell
            R = [sinking.remineralisation.CaCO₃[1, 1, k] for k in 1:Nz]
            @test R[5] / R[6] ≈ exp(-Δz / ℓ) rtol = 1e-12
        end
    end

    @testset "carbon and alkalinity conservation" begin
        model = implicit_calcium_carbonate_model(; open_bottom = false)

        bgc = model.biogeochemistry.underlying_biogeochemistry
        R_AlkP = nitrogen_ratio(bgc.plankton, bgc) + 1

        # organic matter leaves Alk + R_AlkP PO₄ unchanged, and the calcium carbonate formed is all dissolved in the
        # same step (the bottom is closed)
        C₀ = get_conservation_values(model.biogeochemistry, model.tracers)
        A₀ = CUDA.@allowscalar sum(interior(model.tracers.Alk1)) + R_AlkP * sum(interior(model.tracers.PO₄))

        for _ in 1:10
            time_step!(model, 1day)
        end

        C₁ = get_conservation_values(model.biogeochemistry, model.tracers)
        A₁ = CUDA.@allowscalar sum(interior(model.tracers.Alk1)) + R_AlkP * sum(interior(model.tracers.PO₄))

        # the carbon of each replicate is its DIC and the DOP's carbon
        @test keys(conserved_tracers(model.biogeochemistry).carbon1) == (:DIC1, :DOP)
        @test isapprox(C₁.carbon1, C₀.carbon1; rtol = 1e-12)
        @test isapprox(C₁.carbon2, C₀.carbon2; rtol = 1e-12)
        @test isapprox(A₁, A₀; rtol = 1e-12)

        # the replicates have the same tendencies (compared on the CPU: `≈` would broadcast a GPU array with a CPU one)
        @test Array(interior(model.tracers.DIC2) .- interior(model.tracers.DIC1)) ≈ fill(100, 1, 1, Nz) rtol = 1e-12
        @test Array(interior(model.tracers.Alk2) .- interior(model.tracers.Alk1)) ≈ fill(50, 1, 1, Nz) rtol = 1e-12
    end
end

using Oceananigans.Architectures: on_architecture

@testset "Sinking fluxes into a sediment" begin
    Nz = 20
    grid = RectilinearGrid(architecture; size = (1, 1, Nz), extent = (1, 1, 2000))
    Δz = 2000 / Nz

    PAR = CenterField(grid)
    set!(PAR, (x, y, z) -> z > -300 ? 100 * exp(z / 50) : 0)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)

    floor_value(field) = first(on_architecture(CPU(), interior(field)))
    inventory(field) = sum(on_architecture(CPU(), interior(field))) * Δz

    @testset "hard organic matter" begin
        partitioning = (0.3, 0.7)

        detritus = DissolvedParticulate(grid, :DOP, (:sPOP, :bPOP);
                                        particulate_waste_partitioning = partitioning,
                                        dissolution_lengths = (sPOP = 500, bPOP = 3000),
                                        implicit_sinking = true)

        sediment = InstantRemineralisationSediment(grid; sinking_tracers = (:sPOP, :bPOP), remineralisation_reciever = :PO₄)

        biogeochemistry = MITgcmDIC(grid; detritus, inorganic_carbon = ImplicitCalciumCarbonate(grid), light_attenuation, sediment)

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)
        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200)

        phosphorus() = inventory(model.tracers.PO₄) + inventory(model.tracers.DOP) + floor_value(sediment.fields.storage)

        P₀ = phosphorus()

        for _ in 1:5
            time_step!(model, 1day)
        end

        @test phosphorus() ≈ P₀ rtol = 1e-12

        bgc = biogeochemistry.underlying_biogeochemistry
        ic = bgc.inorganic_carbon

        # mol P / mol CaCO₃ × the calcium carbonate leaving
        hard_organic_flux = ic.hard_organic_carbon_ratio / bgc.plankton.carbon_ratio * sum(floor_value, ic.sinking.floor_flux)

        @test hard_organic_flux > 0

        for (name, share) in zip((:sPOP, :bPOP), partitioning)
            @test floor_value(sediment.tracked_fields[name]) ≈
                    floor_value(detritus.sinking.floor_flux[name]) + share * hard_organic_flux rtol = 1e-12
        end
    end

    @testset "hard organic matter with an explicitly sinking detritus" begin
        sediment = InstantRemineralisationSediment(grid; sinking_tracers = (:POP, ), remineralisation_reciever = :PO₄)

        biogeochemistry = MITgcmDIC(grid;
                                    detritus = DissolvedParticulate(grid, :DOP, :POP; open_bottom = true),
                                    inorganic_carbon = ImplicitCalciumCarbonate(grid),
                                    light_attenuation, sediment)

        model = NonhydrostaticModel(grid; biogeochemistry, advection = Centered())
        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, POP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200)

        phosphorus() = inventory(model.tracers.PO₄) + inventory(model.tracers.DOP) + inventory(model.tracers.POP) +
                       floor_value(sediment.fields.storage)

        P₀ = phosphorus()

        for _ in 1:5
            time_step!(model, 1day)
        end

        @test phosphorus() ≈ P₀ rtol = 1e-12

        bgc = biogeochemistry.underlying_biogeochemistry
        ic = bgc.inorganic_carbon

        hard_organic_flux = ic.hard_organic_carbon_ratio / bgc.plankton.carbon_ratio * sum(floor_value, ic.sinking.floor_flux)

        w = Oceananigans.Biogeochemistry.biogeochemical_drift_velocity(biogeochemistry, Val(:POP)).w
        POP_flux = CUDA.@allowscalar OceanBioME.Sediments.sinking_flux(1, 1, 1, grid, Centered(), w, model.tracers.POP)

        @test hard_organic_flux > 0
        @test POP_flux > 0
        @test floor_value(sediment.tracked_fields.POP) ≈ POP_flux + hard_organic_flux rtol = 1e-12
    end

    @testset "calcium carbonate and particulate iron" begin
        iron = SimpleIron(; sinking = ImplicitSinking(grid, (; PFe = 1000)))

        # tracked by a sediment for organic matter, as none takes these classes
        sediment = InstantRemineralisationSediment(grid;
                                                   sinking_tracers = (:soft_CaCO₃, :hard_CaCO₃, :PFe),
                                                   remineralisation_reciever = :PO₄)

        biogeochemistry = MITgcmDIC(grid;
                                    nutrients = Nutrients(; phosphate = OceanBioME.PO₄, iron),
                                    inorganic_carbon = ImplicitCalciumCarbonate(grid),
                                    implicit_sinking = true,
                                    light_attenuation,
                                    sediment)

        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)
        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200)

        time_step!(model, 1day)

        bgc = biogeochemistry.underlying_biogeochemistry
        floor_fluxes = merge(bgc.inorganic_carbon.sinking.floor_flux, bgc.nutrients.iron.sinking.floor_flux)

        for name in (:soft_CaCO₃, :hard_CaCO₃, :PFe)
            @test floor_value(floor_fluxes[name]) > 0
            @test floor_value(sediment.tracked_fields[name]) == floor_value(floor_fluxes[name])
        end
    end

    @testset "explicit sinking" begin
        sinking_speed = 2 / day

        sediment = InstantRemineralisationSediment(grid)
        biogeochemistry = NPZD(grid; detritus = Detritus(grid; sinking_speed), light_attenuation, sediment)

        model = NonhydrostaticModel(grid; biogeochemistry)
        set!(model, N = 1, P = 1, Z = 1, D = 3)

        time_step!(model, 60)

        @test floor_value(sediment.tracked_fields.D) ≈ sinking_speed * floor_value(model.tracers.D) rtol = 1e-12
    end

    @testset "immersed bottom" begin
        underlying_grid = RectilinearGrid(architecture; size = (3, 3, 8), extent = (3, 3, 800))
        grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom((x, y) -> -500 - 50x))

        PAR = CenterField(grid)
        set!(PAR, (x, y, z) -> 100 * exp(z / 50))

        sediment = InstantRemineralisationSediment(grid; sinking_tracers = (:POP,), remineralisation_reciever = :PO₄)

        biogeochemistry = MITgcmDIC(grid;
                                    implicit_sinking = true,
                                    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR),
                                    sediment)

        # no free surface: the cells are too narrow for the barotropic substeps of the default
        model = HydrostaticFreeSurfaceModel(grid; biogeochemistry, tracers = (:T, :S), buoyancy = nothing, free_surface = nothing)
        set!(model, Fe = 1e-3, PO₄ = 2, DOP = 0.1, DIC = 2000, Alk = 2300, O₂ = 200)

        on_cpu(field) = on_architecture(CPU(), interior(field))

        phosphorus() = sum(on_cpu(Field(Integral(model.tracers.PO₄ + model.tracers.DOP, dims = 3)))) +
                       sum(on_cpu(sediment.fields.storage))

        P₀ = phosphorus()

        for _ in 1:20
            time_step!(model, 600)
        end

        floor_flux = on_cpu(biogeochemistry.underlying_biogeochemistry.detritus.sinking.floor_flux.POP)

        @test all(floor_flux .> 0)
        @test on_cpu(sediment.tracked_fields.POP) == floor_flux
        @test phosphorus() ≈ P₀ rtol = 1e-12
    end
end
