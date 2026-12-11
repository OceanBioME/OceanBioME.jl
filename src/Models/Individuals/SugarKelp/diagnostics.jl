# Intermediate quantities of the growth equations, which can be stored for each particle with
# `SugarKelpParticles(n; grid, diagnostics = :all)` (or a tuple of the names below).
# Units follow how each quantity enters the tendencies in `equations.jl`; rates are per day.

@inline particle_diagnostics(::SugarKelp) = (:growth,                           # μ   (1/day)
                                             :erosion,                          # ν   (1/day)
                                             :temperature_limitation,           # fₜ  (-)
                                             :area_limitation,                  # fₐ  (as m₁, m₂)
                                             :seasonal_limitation,              # fₚ  (-)
                                             :carbon_limited_growth,            # μC  (-)
                                             :nitrogen_reserve_limited_growth,  # μN  (-)
                                             :ammonia_limited_growth,           # μNH₄ (1/day)
                                             :current_factor,                   # fᶜ  (-)
                                             :nitrate_uptake,                   # J_NO₃ (gN/dm²/day)
                                             :ammonia_uptake,                   # J_NH₄ (gN/dm²/day)
                                             :photosynthesis,                   # P   (gC/dm²/day)
                                             :respiration,                      # R   (gC/dm²/day)
                                             :carbon_exudation_fraction,        # e   (-)
                                             :nitrogen_exudation)               # e_N (gN/dm²/day)

@inline (kelp::SugarKelp)(::Val{:growth}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    growth(kelp, t, A, N, C, T, NH₄, u, v, w)

@inline (kelp::SugarKelp)(::Val{:erosion}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    erosion(kelp, t, A, N, C, T)

@inline (kelp::SugarKelp)(::Val{:temperature_limitation}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    kelp.temperature_limit(T)

@inline (kelp::SugarKelp)(::Val{:area_limitation}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    area_limitation(kelp, A)

@inline (kelp::SugarKelp)(::Val{:seasonal_limitation}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    seasonal_limitation(kelp, t)

@inline (kelp::SugarKelp)(::Val{:carbon_limited_growth}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    1 - kelp.minimum_carbon_reserve / C

@inline (kelp::SugarKelp)(::Val{:nitrogen_reserve_limited_growth}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    1 - kelp.minimum_nitrogen_reserve / N

@inline (kelp::SugarKelp)(::Val{:ammonia_limited_growth}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    potential_ammonia_uptake(kelp, NH₄, u, v, w) / kelp.structural_dry_weight_per_area / (N + kelp.structural_nitrogen)

@inline (kelp::SugarKelp)(::Val{:current_factor}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    current_factor(kelp, u, v, w)

@inline (kelp::SugarKelp)(::Val{:nitrate_uptake}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    nitrate_uptake(kelp, N, NO₃, u, v, w)

@inline (kelp::SugarKelp)(::Val{:ammonia_uptake}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    ammonia_uptake(kelp, t, A, N, C, T, NH₄, u, v, w)

@inline (kelp::SugarKelp)(::Val{:photosynthesis}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    photosynthesis(kelp, T, PAR)

@inline function (kelp::SugarKelp)(::Val{:respiration}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR)
    μ = growth(kelp, t, A, N, C, T, NH₄, u, v, w)

    return respiration(kelp, t, A, N, C, T, NO₃, NH₄, u, v, w, μ)
end

@inline (kelp::SugarKelp)(::Val{:carbon_exudation_fraction}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    specific_carbon_exudate(kelp, C)

@inline (kelp::SugarKelp)(::Val{:nitrogen_exudation}, t, A, N, C, u, v, w, T, NO₃, NH₄, PAR) =
    nitrogen_exudate(kelp, C, T, PAR)
