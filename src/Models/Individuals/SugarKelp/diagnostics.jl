# Intermediate quantities of the growth equations, which can be stored for each particle with
# `SugarKelpParticles(n; grid, diagnostics = :all)` (or a tuple of the names below). They are
# stored where the tendencies in `equations.jl` compute them, with `store_diagnostic!`.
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
