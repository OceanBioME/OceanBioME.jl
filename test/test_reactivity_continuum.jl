include("dependencies_for_runtests.jl")

using Oceananigans.Architectures: on_architecture
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: gamma_lability_classes, class_remineralisation_rate

# NEMO 4.2's `p4z_goc_lab` and `p4z_poc_lab` (p4zpoc.F90:247-442) for one column, levels counting down from the surface,
# in NEMO's units: rates per day, the sinking speeds in m/day, and the production, consumption (negative for a loss)
# and shrinking per day; `shrinking_fraction` × the large particles' rate × τ × GOC is the shrinking. NEMO's `rtrn` is
# `concentration_rtrn` where it is added to a concentration
function nemo_lability(Δz, depths, mixed_layer_depth, τ, POC, GOC, prodpoc, conspoc, prodgoc, consgoc, wsbio3, wsbio4,
                       alphan, reminp, xremip, shrinking_fraction; rtrn = eps() / 2, concentration_rtrn = rtrn, rbound = 10)
    Nz = length(Δz)
    alphan, reminp = collect(alphan), collect(reminp)
    pdep = max(mixed_layer_depth, depths[1])
    J = length(alphan)
    bound(x) = min(rbound, max(-rbound, x))

    remintgoc = fill(xremip, Nz)
    alphag = [collect(alphan) for _ in 1:Nz]
    alpham1 = collect(alphan)

    for k in 2:Nz
        depths[k] > pdep || continue
        zsizek = Δz[k] / 2 / (wsbio4[k] + rtrn)
        zpoc1 = bound(consgoc[k] / (GOC[k] + concentration_rtrn))
        zpoc2 = bound(prodgoc[k] / (GOC[k] + concentration_rtrn))
        for n in 1:J
            zreminp1 = reminp[n] * τ[k] - zpoc1
            ztemp1 = exp(-bound(zreminp1 * zsizek))
            ztemp2 = zpoc2 * (1 - ztemp1) / zreminp1 * alphan[n]
            alphag[k][n] = alpham1[n] * ztemp1 + ztemp2
            alpham1[n] = alphag[k][n] * ztemp1 + ztemp2
        end
        alpham1 ./= sum(alpham1) + rtrn
        alphag[k] ./= sum(alphag[k]) + rtrn
        remintgoc[k] = min(xremip, sum(alphag[k] .* reminp))
    end

    orem3 = shrinking_fraction .* remintgoc .* τ .* GOC

    remintpoc = fill(xremip, Nz)
    alphap = [collect(alphan) for _ in 1:Nz]
    mixed = depths .<= pdep

    totprod = sum(prodpoc[mixed] .* Δz[mixed])
    totthick = sum(Δz[mixed] .* τ[mixed])
    totcons = sum(-conspoc[mixed] .* Δz[mixed] ./ (POC[mixed] .+ concentration_rtrn))

    for k in findall(mixed)
        alphap[k] = max.(0, totprod .* alphan ./ (reminp .* totthick .+ totcons .+ wsbio3[k] .+ rtrn))
        alphap[k] ./= sum(alphap[k]) + concentration_rtrn
        remintpoc[k] = min(xremip, sum(alphap[k] .* reminp))
    end

    alpham1 = copy(alphap[1])

    for k in 2:Nz
        mixed[k] && continue
        zsizek = Δz[k] / 2 / (wsbio3[k] + rtrn)
        zpoc1 = bound(conspoc[k] / (POC[k] + concentration_rtrn))
        zpoc2 = bound(prodpoc[k] / (POC[k] + concentration_rtrn))
        zpoc3 = bound(orem3[k] / (POC[k] + concentration_rtrn))
        for n in 1:J
            zreminp1 = reminp[n] * τ[k] - zpoc1
            ztemp1 = exp(-bound(zreminp1 * zsizek))
            ztemp2 = zpoc2 * (1 - ztemp1) / zreminp1 * alphan[n]
            ztemp3 = zpoc3 * (1 - ztemp1) / zreminp1 * alphag[k][n]
            alphap[k][n] = alpham1[n] * ztemp1 + ztemp2 + ztemp3
            alpham1[n] = alphap[k][n] * ztemp1 + ztemp2 + ztemp3
        end
        alpham1 ./= sum(alpham1) + rtrn
        alphap[k] ./= sum(alphap[k]) + rtrn
        remintpoc[k] = min(xremip, sum(alphap[k] .* reminp))
    end

    return remintpoc, remintgoc
end

struct ShrinkingRate{FT}
    fraction :: FT
end

@inline (s::ShrinkingRate)(i, j, k, grid, bgc, fields, auxiliary_fields) =
    s.fraction * class_remineralisation_rate(i, j, k, grid, bgc.detritus, Val(:GOC), bgc, fields, auxiliary_fields)

top_down(field) = reverse(vec(on_architecture(CPU(), interior(field))))
bottom_up(values) = reshape(reverse(values), 1, 1, :)

@testset "ReactivityContinuum" begin
    @testset "Lability classes" begin
        for shape in (1, 2.5)
            fractions, rates = gamma_lability_classes(shape, 15, (1 / 400, 10))
            @test sum(fractions) ≈ 1
            @test sum(fractions .* rates) ≈ 1
        end

        # with a shape of 1 the distribution is exponential
        fractions, _ = gamma_lability_classes(1, 15, (1 / 400, 10))
        bounds = [exp(n * log(4000) / 14) / 400 for n in 1:14]
        @test collect(fractions) ≈ diff([0; -expm1.(-bounds); 1]) rtol = 1e-13
    end

    @testset "The column sweep against p4zpoc.F90" begin
        Nz = 12
        grid = RectilinearGrid(architecture; size = (1, 1, Nz), x = (0, 1), y = (0, 1), z = -(400 .* ((Nz:-1:0) ./ Nz) .^ 1.5))
        z_faces = -reverse(collect(znodes(grid, Face())))
        Δz = diff(z_faces)
        depths = (z_faces[1:end-1] .+ z_faces[2:end]) ./ 2
        mixed_layer_depth = 60

        T = 20 .- depths ./ 40
        POC = 4 .* exp.(-depths ./ 100) .+ 0.1
        GOC = 1 .* exp.(-depths ./ 200) .+ 0.05
        production_POC = 1e-6 .* exp.(-depths ./ 80)
        consumption_POC = 2e-7 .* POC ./ (1 .+ POC) .- 5e-8
        production_GOC = 3e-7 .* exp.(-depths ./ 150)
        consumption_GOC = 1e-7 .* GOC

        field_of(values) = (field = CenterField(grid); set!(field, bottom_up(values)); field)

        mixed_layer = Field{Center, Center, Nothing}(grid)
        set!(mixed_layer, mixed_layer_depth)

        xremip = 0.035 # 1/day
        continuum = ReactivityContinuum(grid; mean_rate = xremip / day, mixed_layer_depth = mixed_layer, temperature_sensitivity = 0.0631,
                                              steady_mixed_layer = (:POC,), inflows = (; POC = :GOC),
                                              production = (POC = field_of(production_POC), GOC = field_of(production_GOC)),
                                              consumption = (POC = field_of(consumption_POC), GOC = field_of(consumption_GOC)))

        solgoc = 0.04 / 2.56 / (1 - 50^(-0.04))

        detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); particulate_remineralisation_rate = continuum,
                                        sinking_speeds = (2 / day, 50 / day),
                                        class_transfers = ClassTransfers(Fragmentation(source = :GOC, destination = :POC, rate = ShrinkingRate(solgoc))))

        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(), nutrients = Nutrients(; nitrogen = OceanBioME.N), detritus)
        model = NonhydrostaticModel(grid; biogeochemistry, tracers = :T, advection = nothing)

        set!(model, T = bottom_up(T), POC = bottom_up(POC), GOC = bottom_up(GOC))
        Oceananigans.TimeSteppers.update_state!(model)

        τ = exp.(0.0631 .* T)
        w(speed) = fill(speed, Nz)
        alphan = continuum.fresh_fractions
        reminp = continuum.class_rates .* day

        remintpoc, remintgoc = nemo_lability(Δz, depths, mixed_layer_depth, τ, POC, GOC,
                                             production_POC .* day, -consumption_POC .* day, production_GOC .* day, -consumption_GOC .* day,
                                             w(2), w(50), alphan, reminp, xremip, solgoc; concentration_rtrn = 1e6 * eps() / 2)

        rates = model.biogeochemistry.underlying_biogeochemistry.detritus.particulate_remineralisation_rate.rates

        @test top_down(rates[1]) .* day ≈ remintpoc rtol = 1e-12
        @test top_down(rates[2]) .* day ≈ remintgoc rtol = 1e-12
        @test top_down(rates[1])[end] < xremip / day
        @test top_down(rates[2])[end] < xremip / day
    end

    @testset "Update interval" begin
        grid = RectilinearGrid(architecture; size = (1, 1, 6), extent = (1, 1, 300))

        continuum = ReactivityContinuum(grid; temperature_sensitivity = 0.0631, update_interval = day,
                                              production = (POC = 1e-7, GOC = 1e-7))

        detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); particulate_remineralisation_rate = continuum)
        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(), nutrients = Nutrients(; nitrogen = OceanBioME.N), detritus)
        model = NonhydrostaticModel(grid; biogeochemistry, tracers = :T, advection = nothing)

        rates = model.biogeochemistry.underlying_biogeochemistry.detritus.particulate_remineralisation_rate.rates

        set!(model, T = 10, POC = 1, GOC = 1)
        time_step!(model, 600)
        first_rates = top_down(rates[2])

        set!(model, T = 25)
        time_step!(model, 600)
        @test top_down(rates[2]) == first_rates

        time_step!(model, day)
        time_step!(model, 600)
        @test top_down(rates[2]) != first_rates
    end

    @testset "Float32" begin
        grid = RectilinearGrid(architecture, Float32; size = (1, 1, 6), extent = (1, 1, 300))
        detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); particulate_remineralisation_rate = ReactivityContinuum(grid))
        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(), nutrients = Nutrients(; nitrogen = OceanBioME.N), detritus)
        model = NonhydrostaticModel(grid; biogeochemistry, advection = nothing)

        set!(model, POC = 1, GOC = 1)
        time_step!(model, 600)

        @test eltype(model.tracers.POC) == Float32
        @test all(isfinite, on_architecture(CPU(), interior(model.tracers.POC)))
    end
end
