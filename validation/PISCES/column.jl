# # [PISCES in a water column](@id PISCES_column)
# A one dimensional water column with the [PISCES](@ref pisces_preset) preset, forced by an idealised seasonal cycle of the
# surface light, the mixed layer depth and the temperature typical of the North Atlantic.

using OceanBioME, Oceananigans, JLD2, Printf
using Oceananigans.Fields: FunctionField, ConstantField
using Oceananigans.Biogeochemistry: biogeochemical_drift_velocity
using Oceananigans.Units

const year = years = 365days
nothing #hide

# ## Surface light, mixed layer, mixing and temperature

@inline PAR⁰(t) = 300 * (1 - cos((t + 15days) * 2π / year)) * (1 / (1 + 0.2 * exp(-((mod(t, year) - 200days) / 50days)^2))) + 10

@inline H(t, t₀, t₁) = ifelse(t₀ < t < t₁, 1.0, 0.0)

@inline fmld1(t) = H(t, 50days, year) * (1 / (1 + exp(-(t - 100days) / 5days))) * (1 / (1 + exp((t - 330days) / 25days)))

@inline MLD(t) = - (10 + 340 * (1 - fmld1(year - eps(year)) * exp(-mod(t, year) / 25days) - fmld1(mod(t, year))))

@inline κₜ(z, t) = (1e-2 * (1 + tanh((z - MLD(t)) / 10)) / 2 + 1e-4)

@inline temp(z, t) = 2.4 * (1 + cos(t * 2π / year + 50days)) * ifelse(z > MLD(t), 1, exp((z - MLD(t))/20)) + 8

grid = RectilinearGrid(topology = (Flat, Flat, Bounded), size = (100, ), extent = (400, ))

clock = Clock(; time = 0.0)

κ = FunctionField{Center, Center, Center}(κₜ, grid; clock)

# ## Model
# The mixed layer depth is prescribed (`MixedLayerProperties` diagnoses it from the buoyancy otherwise), and the
# air-sea fluxes of carbon dioxide and oxygen are boundary conditions.

mixed_layer_depth = Field{Center, Center, Nothing}(grid)

carbon_chemistry = CarbonChemistry()

biogeochemistry = PISCES(grid; latitude = 31.7,
                               mixed_layer = MixedLayerProperties(grid; depth = mixed_layer_depth,
                                                                        averaged_fields = (:PAR, :PAR₁, :PAR₂, :PAR₃)),
                               surface_PAR = PAR⁰,
                               carbon_chemistry)

CO₂_flux = CarbonDioxideGasExchangeBoundaryCondition(; carbon_chemistry)
O₂_flux = OxygenGasExchangeBoundaryCondition()

model = HydrostaticFreeSurfaceModel(grid;
                                    velocities = PrescribedVelocityFields(),
                                    tracer_advection = FluxFormAdvection(nothing, nothing, WENO(order = 5)),
                                    momentum_advection = nothing,
                                    buoyancy = nothing,
                                    tracers = (:T, :S),
                                    clock,
                                    closure = ScalarDiffusivity(VerticallyImplicitTimeDiscretization(); κ),
                                    biogeochemistry,
                                    boundary_conditions = (DIC = FieldBoundaryConditions(top = CO₂_flux),
                                                           O₂ = FieldBoundaryConditions(top = O₂_flux)))

set!(model, nanoC = 0.1, nanoChl = 0.025, nanoFe = 5e-6,
            diatC = 0.01, diatChl = 0.003, diatFe = 6e-7, diatSi = 0.004,
            microzooC = 0.06, mesozooC = 0.5,
            DOC = 4, POC = 5.4, GOC = 8.2, sPFe = 3.4e-4, bPFe = 5e-4, PSi = 0.04, CaCO₃ = 1e-10,
            NO₃ = 10, NH₄ = 0.1, PO₄ = 0.6, Fe = 6e-4, Si = 8.6,
            DIC = 2205, Alk = 2560, O₂ = 317, T = 10, S = 35)

simulation = Simulation(model, Δt = 30minutes, stop_time = 5years)

progress_message(sim) = @printf("Iteration: %04d, time: %s, Δt: %s, wall time: %s\n",
                                iteration(sim), prettytime(sim), prettytime(sim.Δt), prettytime(sim.run_wall_time))

add_callback!(simulation, progress_message, TimeInterval(10days))

# the temperature and the mixed layer depth are prescribed
function update_physics!(simulation)
    t = time(simulation)

    set!(model.tracers.T, z -> temp(z, t))
    set!(mixed_layer_depth, -MLD(t))

    return nothing
end

add_callback!(simulation, update_physics!, IterationInterval(1))

filename = "pisces_column"
simulation.output_writers[:tracers] = JLD2Writer(model, model.tracers,
                                                 filename = "$filename.jld2",
                                                 schedule = TimeInterval(3days),
                                                 overwrite_files = true)

# ## Run!
run!(simulation)

# ## Results
# The air-sea CO₂ flux and the carbon sinking out of the mixed layer.

tracers = FieldDataset("$filename.jld2")

z = znodes(tracers["nanoC"])
times = tracers["nanoC"].times

w_POC = biogeochemical_drift_velocity(biogeochemistry, Val(:POC)).w
w_GOC = biogeochemical_drift_velocity(biogeochemistry, Val(:GOC)).w

air_sea_CO₂_flux = zeros(length(times))
carbon_export = zeros(length(times))

S = ConstantField(35)

for (n, t) in enumerate(times)
    clock.time = t

    k_export = floor(Int, grid.Nz + MLD(t) / minimum_zspacing(grid))

    air_sea_CO₂_flux[n] = CO₂_flux.condition.func(1, 1, grid, clock, (; DIC = tracers["DIC"][n], Alk = tracers["Alk"][n], T = tracers["T"][n], S))

    carbon_export[n] = -(w_POC[1, 1, k_export] * tracers["POC"][n][1, 1, k_export] + w_GOC[1, 1, k_export] * tracers["GOC"][n][1, 1, k_export])
end

using CairoMakie

fig = Figure(size = (4000, 2100), fontsize = 20);

start_day = 366
end_day   = length(times)

axis_kwargs = (xlabel = "Time (days)", ylabel = "z (m)", limits = ((times[start_day], times[end_day]) ./ days, (-200, 0)))

for (n, name) in enumerate(keys(model.tracers))
    if !(name == :S)
        i = floor(Int, (n-1)/4) + 1
        j = mod(2 * (n-1), 8) + 1
        ax = Axis(fig[i, j]; title = "$name", axis_kwargs...)
        hm = heatmap!(ax, times[start_day:end] ./ days, z, interior(tracers["$name"], 1, 1, :, start_day:end_day)')
        Colorbar(fig[i, j+1], hm)
        lines!(ax, times[start_day:end_day] ./ days, t -> MLD(t * day), linewidth = 2, color = :black, linestyle = :dash)
    end
end

CO₂_molar_mass = (12 + 2 * 16) * 1e-3 # kg / mol

axDIC = Axis(fig[7, 7], xlabel = "Time (days)", ylabel = "Flux (kgCO₂/m²/year)",
                         title = "Air-sea CO₂ flux and Sinking", limits = ((times[start_day], times[end_day]) ./ days, nothing))

lines!(axDIC, times[start_day:end_day] / days, air_sea_CO₂_flux[start_day:end_day] / 1e3 * CO₂_molar_mass * year, linewidth = 3, label = "Air-sea flux")
lines!(axDIC, times[start_day:end_day] / days, carbon_export[start_day:end_day] / 1e3 * CO₂_molar_mass * year, linewidth = 3, label = "Sinking below mixed layer")
Legend(fig[7, 8], axDIC, framevisible = false)

fig
