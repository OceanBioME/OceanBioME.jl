# The phytoplankton physiology of NEMO 4.2's standard PISCES (`src/TOP/PISCES/P4Z`, tag 4.2.3) for one group, in
# the model's units: carbon and nutrients in mmol/m³, chlorophyll in mg Chl/m³, rates in 1/s, light in W/m² and
# depths in m. `ε` is a small concentration and `ε₀` a small number, added where a denominator can vanish.

# p4zlim.F90:107,118-126: the half saturation `K` of the group's smallest cells scaled to its mean size `s`
@inline size_scaled_half_saturation(K, s) = K * exp(log(s) * (81 // 100))

# p4zlim.F90:172-176: the nitrate and ammonium limitation, with ammonium preferred fivefold
@inline function preferential_nitrogen_limitation(NO₃, NH₄, K, ε₀)
    Lₙₕ₄ = NH₄ / (K + NH₄)
    Lₙₒ₃ = NO₃ / (K + NO₃)
    Lₙ   = (NH₄ + NO₃) / (K + NH₄ + NO₃)

    return (nitrate  = Lₙ * Lₙₒ₃ / (Lₙₒ₃ + 5 * Lₙₕ₄ + ε₀),
            ammonium = Lₙ * 5 * Lₙₕ₄ / (Lₙₒ₃ + 5 * Lₙₕ₄ + ε₀))
end

# p4zlim.F90:134-140,168-169: the limitation of the iron uptake by the bioavailable iron `Fe`, with the optimal
# allocation of Pahlow and Smith
@inline function iron_uptake_limitation(Fe, K)
    f = max(convert(typeof(K), 0.01), min(convert(typeof(K), 0.99), 1 / (sqrt(Fe / K) + 1)))

    return (1 - f) * Fe / (Fe + (1 - f) / f * K)
end

# p4zlim.F90:66-69,180-189: the limitation by the iron quota `Fe / C` above the minimum quota of Flynn and Hipkin
# (1999), which rises with the chlorophyll to carbon ratio (mg Chl / mmol C) and the nitrogen limitations
@inline function iron_quota_limitation(Fe, C, Chl, Lₙ, Lₙₒ₃, optimal_quota, ε)
    c₁ = convert(typeof(Fe), 0.0016 / 55.85)
    c₂ = convert(typeof(Fe), 1.21e-5 * 14 / 55.85 / 7.3125 * 0.5 * 1.5)
    c₃ = convert(typeof(Fe), 1.15e-4 * 14 / 55.85 / 7.3125 * 0.5)

    r = 1 / (C + ε)
    minimum_quota = c₁ * Chl * r + c₂ * Lₙ + c₃ * Lₙₒ₃

    return (limitation = max(0, (Fe * r - minimum_quota) / optimal_quota),
            minimum_quota = minimum_quota)
end

# p4zlim.F90:227-230: the size the group would have from its biomass alone
@inline function size_from_biomass(C, threshold, maximum_size)
    C′ = C - min(threshold, C)

    return 1 + (maximum_size - 1) * C′ / (threshold + C′)
end

# p4zprod.F90:254-256,281-283: the size of a group growing at `μ` (light and nutrient limited) of its maximum `μᵐᵃˣ`,
# no smaller than `size`
@inline function size_from_growth(size, μ, μᵐᵃˣ, maximum_size, ε₀)
    L = μ / (μᵐᵃˣ + ε₀)
    s = 1 + 13 // 10 * (maximum_size - 1) * L^3 / (3 // 10 + L^3)

    return min(maximum_size, max(size, s))
end

# p4zprod.F90:124-133: the factors of the production and of the chlorophyll synthesis for the day length (hours) and,
# in the mixed layer, for the time spent in the euphotic layer, for a cell whose bottom face is at `depth`
@inline function day_length_factors(day_length, euphotic_depth, mixed_layer_depth, depth, ε₀)
    hours = max(1, day_length)
    mixed = hours * min(1, euphotic_depth / (mixed_layer_depth + ε₀))
    exposure = ifelse(depth <= mixed_layer_depth, mixed, hours)

    return (production = 1 - exp(-13 // 50 * exposure), chlorophyll = exposure / 24)
end

# p4zprod.F90:152-153,167-171,179-182: the growth rates of the group limited by light (but not by nutrients) for its
# carbon fixation, from the light `PAR` it absorbs, and for its chlorophyll synthesis, from the mean of that light over
# the mixed layer `PARₘ`. `α` is the initial slope (1/s / (W/m²) per mg Chl / mg C), `μᵐᵃˣ` the maximum growth rate,
# `μʳ` the rate the slope of the carbon fixation is relative to and `f` the day length factors
@inline function light_limited_growth(μᵐᵃˣ, α, μʳ, C, Chl, PAR, PARₘ, f, ε)
    αθ = α * Chl / (C * 12 + ε)

    production = μᵐᵃˣ * f.production * (1 - exp(-αθ / (μʳ * f.production) * PAR))
    chlorophyll = μᵐᵃˣ * (1 - exp(-αθ / (μᵐᵃˣ * f.chlorophyll) * PARₘ))

    return (; production, chlorophyll, αθ)
end

# p4zprod.F90:305-309: the chlorophyll (mg Chl/m³/s) synthesised with the carbon fixed at `P` (mmol C/m³/s), between
# the minimum and maximum chlorophyll to carbon ratios (mg Chl / mg C); `ε` (1/s) regularises the rate `αθ PARₘ / fᶜʰˡ`
@inline function chlorophyll_production(P, μᶜʰˡ, L, αθ, PARₘ, fᶜʰˡ, minimum_ratio, maximum_ratio, ε)
    PAR = PARₘ / fᶜʰˡ

    return minimum_ratio * 12 * P + (maximum_ratio - minimum_ratio) * 12 * (P * μᶜʰˡ * L) / (αθ * PAR + ε)
end

# p4zprod.F90:262-268,289-295: the iron uptake (mmol Fe/m³/s) at the maximum growth rate `μᵐᵃˣ`, up to the quota which
# rises from the limiting quota `Qˡⁱᵐ` (the minimum plus the optimal) to `maximum_quota` with the nitrogen limitations,
# raised by nitrate use where iron uptake is limited (`Lᶠᵉ`)
@inline function iron_uptake(Fe, C, μᵐᵃˣ, Lₙₒ₃, Lₙₕ₄, Lᶠᵉ, Qˡⁱᵐ, maximum_quota, ε, ε₀)
    Qᵐᵃˣ = Qˡⁱᵐ + (maximum_quota - Qˡⁱᵐ) * (Lₙₒ₃ + Lₙₕ₄)
    deficit = 1 - min(1, Fe / (C * Qᵐᵃˣ + ε))
    regulation = max(0, min(1, deficit^2 / (convert(typeof(deficit), 0.05)^2 + deficit^2)))

    return Qᵐᵃˣ * μᵐᵃˣ * (1 + 4 // 5 * Lₙₒ₃ / (ε₀ + Lₙₒ₃ + Lₙₕ₄) * (1 - Lᶠᵉ)) * Lᶠᵉ * regulation * C
end

# p4zprod.F90:211-226: the optimal silicon to carbon ratio of diatom growth (mol Si / mol C). `μ` is the light limited
# growth rate, `L` the nutrient limitation and `silicate_limited` whether the silicate limits it more than the others;
# `K₁` and `K₂` are the silicate half saturations of the uptake and of the raised ratio, and `enhancement` multiplies
# the raise
@inline function optimal_silicon_ratio(Si, DSi, C, μ, μᵐᵃˣ, L, silicate_limited, enhancement, K₁, K₂, mean_ratio, ε, ε₀)
    Lₛᵢ = Si / (Si + K₁)
    Lμ = L * μ / (μᵐᵃˣ + ε₀)
    Si³ = Si * Si * Si
    raised = 1 + enhancement * Si³ / (Si³ + K₂^3)

    R = max(0, min(1, 1 - DSi / (C + ε) / (raised * mean_ratio * 3 + ε₀)))
    R⁴ = R^4
    a⁴ = convert(typeof(R), 0.1)^4
    saturation = (1 + a⁴) * R⁴ / (R⁴ + a⁴)

    ratio = Lₛᵢ * raised * mean_ratio

    return ifelse(silicate_limited, ratio * saturation, ratio * Lμ^(7 // 10) * saturation)
end

# p4zprod.F90:190-195: the proxy of the nitrogen quota (relative to its maximum) from the nitrogen and phosphate
# limitation `Lₙₚ` and the light limited growth rate `μ`
@inline nitrogen_quota_proxy(Lₙₚ, μ, μᵐᵃˣ, ε₀) = min(1, 3 // 10 + 7 // 10 * (Lₙₚ * μᵐᵃˣ / (μ + ε₀)))

# p4zmort.F90:78-93,157-173: the aggregation, faster for nutrient limited cells and with more shear, and the linear
# mortality, saturating at the half saturation `Kₘ`, of the carbon above `threshold`
@inline function phytoplankton_mortality(C, L, shear, aggregation_rate, linear_rate, Kₘ, threshold)
    C′ = max(C - threshold, 0)
    L² = L * L
    stress = 1 // 4 * (1 - L²) / (1 // 4 + L²)

    return (aggregation = aggregation_rate * stress * C * shear * C′,
            linear = linear_rate * C′ / (Kₘ + C) * C)
end

# p4zlim.F90:238-254: the fraction of the nanophytoplankton which calcifies, `mean_ratio` modulated by the nutrient
# limitation (with the phosphate and iron half saturations `Kₚ` and `Kᶠᵉ`), the temperature `T` (°C), the light `PAR`
# (W/m²) and the mixed layer depth (m), between 0.02 and 0.8
@inline function calcifying_fraction(Lₙ, PO₄, Kₚ, Fe, Kᶠᵉ, T, PAR, mixed_layer_depth, mean_ratio, ε₀)
    L = min(Lₙ, PO₄ / (PO₄ + Kₚ), Fe / (Fe + Kᶠᵉ))
    warmth = max(0, T + 9 // 5)
    temperate = T - 10
    light = max(0, PAR - 1) / (4 + PAR)
    unsaturated = 30 / (30 + PAR)

    # NEMO also multiplies by max(1, C × 1 µmol C/L) evaluated in mol²/L², which is 1 for any biomass, so it is left out
    fraction = mean_ratio * L * warmth / (1 // 10 + warmth) * light * unsaturated * (1 + exp(-temperate * temperate / 25)) *
               min(1, 50 / (mixed_layer_depth + ε₀))

    return min(convert(typeof(fraction), 0.8), max(convert(typeof(fraction), 0.02), fraction))
end
