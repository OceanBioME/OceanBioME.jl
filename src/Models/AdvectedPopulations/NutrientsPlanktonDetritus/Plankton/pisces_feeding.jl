#####
##### What the other components provide
#####

@inline calcite_concentration(i, j, k, inorganic_carbon, fields) = 0
@inline calcite_concentration(i, j, k, ::ExplicitCalciumCarbonate, fields) = @inbounds fields.CaCO₃[i, j, k]

#####
##### The prey
#####

# the member of the plankton named `key`, or the detritus class `key`
@generated function prey(p::PISCESPlankton{FT, P, Z}, ::Val{key}) where {FT, P, Z, key}
    key in fieldnames(P) && return :(p.phytoplankton.$key)
    key in fieldnames(Z) && return :(p.zooplankton.$key)

    return :(Val($(QuoteNode(key))))
end

@inline prey_carbon(i, j, k, a::MixedQuotaAutotroph, bgc, fields, auxiliary_fields) = biomass(i, j, k, a, fields).C
@inline prey_carbon(i, j, k, z::FoodQualityHeterotroph, bgc, fields, auxiliary_fields) = @inbounds getproperty(fields, tracer_name(z.tracers.C))[i, j, k]
@inline prey_carbon(i, j, k, ::Val{class}, bgc, fields, auxiliary_fields) where class = @inbounds getproperty(fields, class)[i, j, k]

@inline prey_iron_quota(i, j, k, grid, a::MixedQuotaAutotroph, bgc, fields, auxiliary_fields) =
    quota(biomass(i, j, k, a, fields), Val(:Fe), bgc.plankton.concentration_regularisation)

@inline prey_iron_quota(i, j, k, grid, z::FoodQualityHeterotroph, bgc, fields, auxiliary_fields) = z.iron_ratio

@inline prey_iron_quota(i, j, k, grid, class::Val, bgc, fields, auxiliary_fields) =
    particulate_iron_concentration(i, j, k, grid, bgc.detritus, class, bgc, fields, auxiliary_fields) /
    (prey_carbon(i, j, k, class, bgc, fields, auxiliary_fields) + bgc.plankton.concentration_regularisation)

# p4zprod.F90:190-195: the nitrogen of the prey relative to its maximum
@inline function prey_nitrogen_quota(i, j, k, grid, a::MixedQuotaAutotroph, bgc, fields, auxiliary_fields)
    L = limitation(i, j, k, grid, a, bgc, fields, auxiliary_fields)
    μ = light_limited_rates(i, j, k, grid, a, bgc, fields, auxiliary_fields)

    return nitrogen_quota_proxy(min(L.phosphate, L.nitrate + L.ammonium), μ.production, μ.maximum, bgc.plankton.regularisation)
end

@inline prey_nitrogen_quota(i, j, k, grid, prey, bgc, fields, auxiliary_fields) = 1

@inline prey_calcification(i, j, k, grid, a::MixedQuotaAutotroph, bgc, fields, auxiliary_fields) =
    calcification(i, j, k, grid, a.calcification, limitation(i, j, k, grid, a, bgc, fields, auxiliary_fields),
                  bgc.plankton.mixed_layer, fields, bgc.plankton.regularisation)

@inline prey_calcification(i, j, k, grid, prey, bgc, fields, auxiliary_fields) = 0

@inline prey_silicon_quota(i, j, k, a::MixedQuotaAutotroph, bgc, fields) =
    quota(biomass(i, j, k, a, fields), Val(:Si), bgc.plankton.concentration_regularisation)

@inline prey_silicon_quota(i, j, k, prey, bgc, fields) = 0

# p4zmicro.F90:103-111: the fraction of the prey small enough to be eaten
@inline refuge_fraction(i, j, k, ::Nothing, ::Val, p, ε₀) = 1
@inline refuge_fraction(i, j, k, ::SizeRefuge{R}, ::Val{key}, p, ε₀) where {R, key} = 1

@inline function refuge_fraction(i, j, k, ::SizeRefuge{key}, ::Val{key}, p, ε₀) where key
    s = @inbounds getproperty(p.phytoplankton, key).size.current[i, j, k]
    exponent = max(-25, (53 // 100 * (s - 3)^2 - 13 // 4) / (s - 1 + ε₀)) + 1
    largest = exp(log(oftype(exponent, 10)) * exponent)

    return exp(-12 // 25 * log(s)) * (1 - (largest - exp(log(oftype(exponent, 2)) * exponent)) / (largest - 1))
end

# the weight of each prey in the share of the grazing (p4zmicro.F90:172-185, p4zmeso.F90:180-194)
@inline switching_weight(i, j, k, ::Nothing, ::Val, preference, compa, available, p, σ²) = preference * compa * compa
@inline switching_weight(i, j, k, ::SizeInterference, ::Val, preference, compa, available, p, σ²) = preference * compa * compa

@inline function interference_proportion(i, j, k, s::SizeInterference{S, L}, p, σ²) where {S, L}
    @inbounds begin
        small = log(getproperty(p.phytoplankton, S).size.current[i, j, k])
        large = log(getproperty(p.phytoplankton, L).size.current[i, j, k])
    end

    difference = s.log_size_ratio + (small - large)

    return exp(-difference * difference / σ²)
end

@inline function switching_weight(i, j, k, s::SizeInterference{S, L}, ::Val{S}, preference, compa, available, p, σ²) where {S, L}
    d = interference_proportion(i, j, k, s, p, σ²)
    weight = preference * compa * (compa + d * getproperty(available, L))

    return ifelse(s.normalised, weight / (1 + d), weight)
end

@inline function switching_weight(i, j, k, s::SizeInterference{S, L}, ::Val{L}, preference, compa, available, p, σ²) where {S, L}
    d = interference_proportion(i, j, k, s, p, σ²)
    weight = preference * compa * (d * getproperty(available, S) + compa)

    return ifelse(s.normalised, weight / (1 + d), weight)
end

#####
##### Feeding
#####

@inline zero_flux_feeding(T) = (small = zero(T), large = zero(T), small_iron = zero(T), large_iron = zero(T),
                                fragmentation = zero(T), fragmentation_iron = zero(T), dissolved_calcite = zero(T), share = zero(T))

# p4zmeso.F90:200-260: the flux feeding on small and large particles, made by the share of flux feeders among the
# grazers, who also break large particles into small ones and dissolve some of their calcium carbonate
@inline flux_feeding(i, j, k, grid, ::Nothing, z, regular, Z, rate_factor, bgc, fields, auxiliary_fields) = zero_flux_feeding(regular)

@inline function flux_feeding(i, j, k, grid, f::FluxFeeding{S, L}, z, regular, Z, rate_factor, bgc, fields, auxiliary_fields) where {S, L}
    ε = bgc.plankton.concentration_regularisation

    POC = prey_carbon(i, j, k, Val(S), bgc, fields, auxiliary_fields)
    GOC = prey_carbon(i, j, k, Val(L), bgc, fields, auxiliary_fields)
    w_small = particulate_sinking_speed(i, j, k, grid, bgc.detritus, Val(S))
    w_large = particulate_sinking_speed(i, j, k, grid, bgc.detritus, Val(L))

    large = f.rate * w_large * rate_factor * GOC * Z
    small = f.rate * w_small * rate_factor * POC * Z

    share = (small + large) / (z.ingestion_regularisation + (regular + small + large))

    r = biogenic_silica_concentration(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields) / (GOC + ε)
    r² = r * r
    fragmentation = share * f.rate * w_large * GOC * Z * (2 // 5 + 18 // 5 * r² / (1 + r²))

    small_iron = prey_iron_quota(i, j, k, grid, Val(S), bgc, fields, auxiliary_fields)
    large_iron = prey_iron_quota(i, j, k, grid, Val(L), bgc, fields, auxiliary_fields)
    calcite = calcite_concentration(i, j, k, bgc.inorganic_carbon, fields) / (GOC + ε)

    return (small = share * small, large = share * large,
            small_iron = share * (small * small_iron), large_iron = share * (large * large_iron),
            fragmentation, fragmentation_iron = fragmentation * large_iron,
            dissolved_calcite = share * large * (1 - z.undissolved_calcite_fraction) * calcite, share)
end

"""
    feeding(i, j, k, grid, z::FoodQualityHeterotroph, bgc, fields, auxiliary_fields)

The carbon `z` grazes from each of its prey (a `NamedTuple` by prey) and by flux feeding, the iron, nitrogen, silicon
and calcium carbonate it takes with it, its growth efficiency and mortality, and where all of it goes
(p4zmicro.F90:114-284, p4zmeso.F90:116-418).
"""
@inline function feeding(i, j, k, grid, z::FoodQualityHeterotroph, bgc, fields, auxiliary_fields)
    p = bgc.plankton
    ε₀ = p.regularisation
    prey_keys = keys(z.preferences)
    prey_names = prey_values(z.preferences)
    preys = map(name -> prey(p, name), prey_names)

    Z = prey_carbon(i, j, k, z, bgc, fields, auxiliary_fields)
    T = @inbounds fields.T[i, j, k]
    anoxic = anoxic_fraction(i, j, k, grid, bgc.oxygen, bgc, fields, auxiliary_fields)

    temperature = exp(z.temperature_sensitivity * T)
    rate_factor = temperature * (1 - anoxic)
    Z′ = max(Z - p.mortality_threshold, 0)

    available = NamedTuple{prey_keys}(map(prey_names, preys) do name, prey
        threshold = value_of(z.thresholds, name)
        refuge_fraction(i, j, k, z.refuge, name, p, ε₀) * max(prey_carbon(i, j, k, prey, bgc, fields, auxiliary_fields) - threshold, 0)
    end)

    food = sum(map(*, values(z.preferences), values(available)))
    limited_food = max(0, food - min(z.food_threshold, food / 2))
    saturation = limited_food / (z.grazing_half_saturation + limited_food)
    grazing = z.maximum_grazing_rate * rate_factor * Z

    saturation² = saturation * saturation
    σ = z.minimum_feeding_window + z.feeding_window_increase * (1 - saturation² / (1 // 400 + saturation²))
    σ² = σ * σ

    weights = map(prey_names, values(z.preferences), values(available)) do name, preference, compa
        switching_weight(i, j, k, z.interference, name, preference, compa, available, p, σ²)
    end

    total_weight = sum(weights) + z.food_regularisation
    regular = map(w -> grazing * (w / total_weight) * saturation, weights)

    ff = flux_feeding(i, j, k, grid, z.flux_feeding, z, sum(regular), Z, rate_factor, bgc, fields, auxiliary_fields)
    grazed = NamedTuple{prey_keys}(map(g -> (1 - ff.share) * g, regular))

    iron = map((g, prey) -> g * prey_iron_quota(i, j, k, grid, prey, bgc, fields, auxiliary_fields), values(grazed), preys)
    nitrogen = map((g, prey) -> g * prey_nitrogen_quota(i, j, k, grid, prey, bgc, fields, auxiliary_fields), values(grazed), preys)
    silicon = map((g, prey) -> g * prey_silicon_quota(i, j, k, prey, bgc, fields), values(grazed), preys)
    calcite = map((g, prey) -> prey_calcification(i, j, k, grid, prey, bgc, fields, auxiliary_fields) * g, values(grazed), preys)

    total_carbon = sum(grazed) + ff.small + ff.large
    total_nitrogen = sum(nitrogen) + ff.small + ff.large
    total_iron = sum(iron) + ff.small_iron + ff.large_iron

    δ = z.ingestion_regularisation
    iron_ratio = (total_iron + δ) / (total_carbon + δ)
    nitrogen_ratio = (total_nitrogen + δ) / (total_carbon + δ)

    quality = min(1, nitrogen_ratio, iron_ratio / z.iron_ratio)
    β = max(0, z.maximum_growth_efficiency - z.minimum_growth_efficiency)
    quantity_efficiency = z.minimum_growth_efficiency + β / (1 + z.food_quantity_sensitivity * food * β)
    quality_efficiency = 1 // 2 + 1 // 2 * quality * 2 / (quality + 1)
    efficiency = quantity_efficiency * quality * quality_efficiency

    K = p.mortality_half_saturation
    linear = z.linear_mortality_rate * temperature * Z′ * (Z / (K + Z) + 3 * anoxic)
    quadratic = z.quadratic_mortality_rate * temperature * Z′ * Z * (1 - anoxic)

    # the predators which eat the quadratic mortality egest and excrete it at the grazer's maximum efficiency
    u, e = z.unassimilated_fraction, z.maximum_growth_efficiency
    predation_respired = ifelse(z.predator_closure, (1 - e - u) / (1 - e) * quadratic, zero(quadratic))
    to_particles = ifelse(z.predator_closure, u / (1 - e) * quadratic, quadratic) + linear

    respired = total_carbon * (1 - efficiency - u) + predation_respired
    inorganic = respired * z.inorganic_fraction

    assimilated = efficiency * total_carbon
    mortality = quadratic + linear
    egested = total_carbon * u
    egested_iron = total_iron * u
    dead_iron = z.iron_ratio * to_particles

    return (; grazed, grazed_iron = NamedTuple{prey_keys}(iron), ff, assimilated, mortality, growth = assimilated - mortality,
            respired, inorganic, dissolved = respired - inorganic,
            dissolved_iron = total_carbon * max(0, (1 - u) * iron_ratio - z.iron_ratio * efficiency) + z.iron_ratio * predation_respired,
            egested, dead = to_particles, particles = egested + to_particles,
            egested_iron, dead_iron, particle_iron = egested_iron + dead_iron,
            silica = sum(silicon), calcite = z.undissolved_calcite_fraction * sum(calcite))
end

# the keys of a `NamedTuple` as `Val`s, so that each can be dispatched on
@generated prey_values(::NamedTuple{K}) where K = :($(Tuple(Val(key) for key in K)))

@inline value_of(values::NamedTuple, ::Val{key}) where key = getproperty(values, key)

# the carbon `z` grazes from the prey `key`, nothing if it does not eat it
@generated function eaten(grazed::NamedTuple{N}, ::Val{key}) where {N, key}
    return key in N ? :(grazed.$key) : :(zero(eltype(grazed)))
end

@inline eaten(grazed::NamedTuple{()}, ::Val) = 0

# its growth less what the zooplankton graze of it, from one evaluation of the feeding of each zooplankton
@inline function member_tendency(i, j, k, grid, z::FoodQualityHeterotroph, ::Val{:C}, p, bgc, fields, auxiliary_fields)
    zooplankton = values(p.zooplankton)
    feedings = map(predator -> feeding(i, j, k, grid, predator, bgc, fields, auxiliary_fields), zooplankton)

    growth = sum(map((predator, f) -> ifelse(predator.tracers.C isa typeof(z.tracers.C), f.growth, zero(f.growth)), zooplankton, feedings))
    grazed = sum(map(f -> eaten(f.grazed, member_key(z)), feedings))

    return growth - grazed
end

Base.summary(::FoodQualityHeterotroph) = "FoodQualityHeterotroph"
Base.show(io::IO, z::FoodQualityHeterotroph) = print(io, summary(z))
