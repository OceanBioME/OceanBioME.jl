"""
    SizeInterference([FT = Float64;] small = :nano, large = :diat, log_size_ratio = log(1.67 / 5), normalised = false)

The interference between two phytoplankton prey of a [`FoodQualityHeterotroph`](@ref) in its choice of food: each is
taken with the other in proportion to `exp(-(log_size_ratio + log(s_small / s_large))² / σ²)`, where `s` are their
mean cell sizes and `σ` the width of the grazer's feeding window, which narrows as food becomes plentiful. With
`normalised` the two weights are divided by one plus that proportion.
"""
struct SizeInterference{S, L, FT}
    log_size_ratio :: FT
        normalised :: Bool
end

SizeInterference(FT = Float64; small = :nano, large = :diat, log_size_ratio = log(1.67 / 5), normalised = false) =
    SizeInterference{small, large, FT}(convert(FT, log_size_ratio), normalised)

"""
    SizeRefuge(; prey = :diat)

The refuge of the larger cells of the phytoplankton `prey` of a [`FoodQualityHeterotroph`](@ref): only the fraction
of the prey small enough to be eaten, which falls as the prey's mean cell size grows (from a power law distribution
of its sizes), is available.
"""
struct SizeRefuge{P} end

SizeRefuge(; prey = :diat) = SizeRefuge{prey}()

"""
    FluxFeeding([FT = Float64;] rate = 3e-3, small = :POC, large = :GOC)

The feeding of a [`FoodQualityHeterotroph`](@ref) on the sinking particles of the detritus classes `small` and
`large`, at `rate` times the class's sinking speed, its carbon and the grazer's carbon, made by the share of flux
feeders among the grazers, the share of their food which the particles are. The flux feeders also break large
particles into small ones, faster for particles rich in biogenic silica, and dissolve a share of the calcium carbonate
of the large particles they eat.

Keyword Arguments
=================

- `rate`: 1/m / (mmol C/m³) (PISCES's `grazflux` per μmol C/L)
- `small`, `large`: the names of the particulate classes
"""
struct FluxFeeding{S, L, FT}
    rate :: FT # 1/m / (mmol C/m³)
end

FluxFeeding(FT = Float64; rate = 3e-3, small = :POC, large = :GOC) = FluxFeeding{small, large, FT}(convert(FT, rate))

"""
    FoodQualityHeterotroph([FT = Float64;] kwargs...)

A zooplankton of a [`PISCESPlankton`](@ref), after the microzooplankton and mesozooplankton of NEMO 4.2's standard
PISCES (`p4zmicro.F90`, `p4zmeso.F90`): one carbon tracer, named after the key it is given (`microzoo` has `microzooC`), with
nitrogen and phosphorus at the `PISCESPlankton`'s ratios and iron at `iron_ratio` to the carbon.

It grazes its prey, phytoplankton and zooplankton of the `PISCESPlankton` and particulate classes of the detritus, in
proportion to their carbon above a threshold weighted by its `preferences`, at `maximum_grazing_rate × Z F′ / (K + F′)`
of its carbon `Z`, where the food `F′` is the weighted prey above a food threshold, and shares the grazing between the
prey in proportion to the square of their weighted carbon (with a [`SizeInterference`](@ref) between two
phytoplankton prey and a [`SizeRefuge`](@ref) of one). Its rates rise with temperature as
`exp(temperature_sensitivity × T)` and stop where the water is anoxic (the oxygen's `anoxic_fraction`).

It keeps the fraction of what it eats given by its growth efficiency, the `maximum_growth_efficiency` lowered when
food is plentiful down to the `minimum_growth_efficiency`, and by the food quality: the least of the nitrogen of the
food (from the nitrogen quota of the phytoplankton) and its iron relative to the grazer's. It egests the
`unassimilated_fraction` to the particulate class `particle_class`, and excretes the rest, `inorganic_fraction` as
inorganic nutrients and the rest as dissolved organic matter, with the iron it does not keep. It dies linearly (more
where the water is anoxic) and quadratically, the carbon of the dying going to `particle_class`, unless
`predator_closure`, when the quadratic mortality is eaten by predators which egest and excrete it at the grazer's own
maximum efficiency. It eats the silicon of diatoms with them as biogenic silica, and forms calcium carbonate from the
dissolved inorganic carbon with the calcifying fraction of the phytoplankton it eats, of which
`undissolved_calcite_fraction` remains in particles.

Keyword Arguments
=================

- `preferences`: a `NamedTuple` of the preference for each prey, by the key of a member of the `PISCESPlankton` or
  the name of a particulate class of the detritus
- `thresholds`: a `NamedTuple` of the carbon of each prey which is not grazed (mmol C/m³)
- `interference`: `nothing` or a [`SizeInterference`](@ref)
- `refuge`: `nothing` or a [`SizeRefuge`](@ref)
- `flux_feeding`: `nothing` or a [`FluxFeeding`](@ref)
- `maximum_grazing_rate`: at 0 °C (1/s)
- `temperature_sensitivity`: 1/°C
- `grazing_half_saturation`, `food_threshold`: mmol C/m³
- `minimum_feeding_window`, `feeding_window_increase`: the width of the feeding window when food is plentiful and how
  much it widens when food is scarce
- `maximum_growth_efficiency`, `minimum_growth_efficiency`
- `food_quantity_sensitivity`: how fast the growth efficiency falls with food (m³/mmol C)
- `unassimilated_fraction`, `inorganic_fraction`
- `iron_ratio`: mol Fe / mol C
- `linear_mortality_rate`: at 0 °C (1/s)
- `quadratic_mortality_rate`: at 0 °C (1/s / (mmol C/m³))
- `undissolved_calcite_fraction`
- `particle_class`: the particulate class of the detritus its egested and dead carbon goes to
- `predator_closure`: whether its quadratic mortality is eaten by predators
- `ingestion_regularisation`: added to the ingestion rates whose ratio is the food quality (mmol/m³/s; PISCES's
  `rtrn` per time step of an hour)
- `food_regularisation`: added to the sum of the squares of the weighted prey which divides ((mmol C/m³)²)

The defaults are NEMO 4.2's microzooplankton.
"""
struct FoodQualityHeterotroph{FT, TR, P, T, I, R, F, PC}
                          tracers :: TR
                      preferences :: P
                       thresholds :: T
                     interference :: I
                           refuge :: R
                     flux_feeding :: F
                   particle_class :: PC
                 predator_closure :: Bool
             maximum_grazing_rate :: FT # 1/s
          temperature_sensitivity :: FT # 1/°C
          grazing_half_saturation :: FT # mmol C/m³
                   food_threshold :: FT # mmol C/m³
           minimum_feeding_window :: FT
          feeding_window_increase :: FT
        maximum_growth_efficiency :: FT
        minimum_growth_efficiency :: FT
        food_quantity_sensitivity :: FT # m³/mmol C
           unassimilated_fraction :: FT
               inorganic_fraction :: FT
                       iron_ratio :: FT # mol Fe / mol C
            linear_mortality_rate :: FT # 1/s
         quadratic_mortality_rate :: FT # 1/s / (mmol C/m³)
     undissolved_calcite_fraction :: FT
         ingestion_regularisation :: FT # mmol/m³/s
              food_regularisation :: FT # (mmol C/m³)²
end

function FoodQualityHeterotroph(FT = Float64;
                                preferences = (nano = 1, POC = 0.15, diat = 0.8),                 # (xprefn, xprefc, xprefd)
                                thresholds = (nano = 0.01, POC = 0.01, diat = 0.01),              # mmol C/m³ (xthreshphy, ...)
                                interference = SizeInterference(FT),
                                refuge = SizeRefuge(),
                                flux_feeding = nothing,
                                particle_class = :POC,                                            # (p4zmicro.F90:250,267)
                                predator_closure = false,
                                maximum_grazing_rate = 2 / day,                                   # 1/s (grazrat)
                                temperature_sensitivity = 0.0761,                                 # 1/°C (p4zint.F90:50)
                                grazing_half_saturation = 20,                                     # mmol C/m³ (xkgraz)
                                food_threshold = 0.3,                                             # mmol C/m³ (xthresh)
                                minimum_feeding_window = 0.5,                                     # (xsigma)
                                feeding_window_increase = 1,                                      # (xsigmadel)
                                maximum_growth_efficiency = 0.4,                                  # (epsher)
                                minimum_growth_efficiency = 0.4,                                  # (epshermin)
                                food_quantity_sensitivity = 0.04 * 12,                            # m³/mmol C (p4zmicro.F90:213)
                                unassimilated_fraction = 0.3,                                     # (unass)
                                inorganic_fraction = 0.6,                                         # (sigma1)
                                iron_ratio = 10e-6,                                               # mol Fe / mol C (feratz)
                                linear_mortality_rate = 0.02 / day,                               # 1/s (resrat)
                                quadratic_mortality_rate = 0.005 / day,                   # 1/s / (mmol C/m³) (mzrat)
                                undissolved_calcite_fraction = 0.75,                              # (part)
                                ingestion_regularisation = 1e6 * eps() / 2 / 3600,                # mmol/m³/s (rtrn per hour)
                                food_regularisation = 1e12 * eps() / 2)                           # (mmol C/m³)² (rtrn)

    parameters = (maximum_grazing_rate, temperature_sensitivity, grazing_half_saturation, food_threshold,
                  minimum_feeding_window, feeding_window_increase, maximum_growth_efficiency, minimum_growth_efficiency,
                  food_quantity_sensitivity, unassimilated_fraction, inorganic_fraction, iron_ratio, linear_mortality_rate,
                  quadratic_mortality_rate, undissolved_calcite_fraction, ingestion_regularisation,
                  food_regularisation)

    return FoodQualityHeterotroph(nothing, map(x -> convert(FT, x), preferences), map(x -> convert(FT, x), thresholds),
                                  interference, refuge, flux_feeding, Val(particle_class), predator_closure,
                                  map(x -> convert(FT, x), parameters)...)
end

"""
    pisces_microzooplankton([FT = Float64;] kwargs...)

NEMO 4.2's microzooplankton, a [`FoodQualityHeterotroph`](@ref).
"""
pisces_microzooplankton(FT = Float64; kwargs...) = FoodQualityHeterotroph(FT; kwargs...)

"""
    pisces_mesozooplankton([FT = Float64;] kwargs...)

NEMO 4.2's mesozooplankton, a [`FoodQualityHeterotroph`](@ref) which also eats the microzooplankton `microzoo` and feeds
on the flux of sinking particles, and whose quadratic mortality is eaten by predators.
"""
pisces_mesozooplankton(FT = Float64;
                       preferences = (diat = 1, microzoo = 1, nano = 0.3, POC = 0.3),                    # (xpref2d, ...)
                       thresholds = (diat = 0.01, microzoo = 0.01, nano = 0.01, POC = 0.01),             # mmol C/m³
                       interference = SizeInterference(FT; normalised = true),
                       refuge = nothing,
                       flux_feeding = FluxFeeding(FT),
                       particle_class = :GOC,                                                         # (p4zmeso.F90:414)
                       predator_closure = true,
                       maximum_grazing_rate = 0.5 / day,                                              # 1/s (grazrat2)
                       iron_ratio = 15e-6,                                                            # mol Fe / mol C (feratm)
                       linear_mortality_rate = 0.005 / day,                                           # 1/s (resrat2)
                       quadratic_mortality_rate = 0.01 / day,                                 # 1/s / (mmol C/m³) (mzrat2)
                       kwargs...) =
    FoodQualityHeterotroph(FT; preferences, thresholds, interference, refuge, flux_feeding, particle_class,
                               predator_closure, maximum_grazing_rate, iron_ratio, linear_mortality_rate,
                               quadratic_mortality_rate, kwargs...)

named(z::FoodQualityHeterotroph, name, grid) =
    FoodQualityHeterotroph((; C = Val(Symbol(name, :C))), ntuple(n -> getfield(z, n + 1), fieldcount(FoodQualityHeterotroph) - 1)...)

Adapt.@adapt_structure FoodQualityHeterotroph
