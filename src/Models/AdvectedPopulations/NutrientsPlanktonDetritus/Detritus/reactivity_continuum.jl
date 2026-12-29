using KernelAbstractions: @kernel, @index
using Oceananigans: fields
using Oceananigans.Architectures: architecture
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Fields: CenterField
using Oceananigans.Grids: znode, Center
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans.Utils: launch!

"""
    ReactivityContinuum(grid, classes = (:POC, :GOC);
                        mean_rate = 0.035 / day,
                        shape = 1,
                        number_of_lability_classes = 15,
                        lability_range = (1 / 400, 10),
                        lability_classes = gamma_lability_classes(shape, number_of_lability_classes, lability_range),
                        mixed_layer = 0,
                        temperature_sensitivity = nothing,
                        steady_mixed_layer = (),
                        inflows = NamedTuple(),
                        production = NamedTuple(),
                        consumption = NamedTuple(),
                        update_interval = nothing,
                        rate_bound = 10 / day,
                        decay_bound = 10,
                        concentration_regularisation = 1e6 * eps() / 2,
                        speed_regularisation = eps() / 2 / day,
                        regularisation = eps() / 2)

The remineralisation rates of the particulate `classes` of a [`DissolvedParticulate`](@ref) (in the order of its
particulate classes), given as its `particulate_remineralisation_rate`, from the lability of the particles: a reactivity
continuum after PISCES (`p4zpoc.F90`, NEMO 4.2). Organic matter is produced with a gamma distribution of its
remineralisation rate, of `shape` and mean `mean_rate`, divided into `number_of_lability_classes` classes between
geometrically spaced bounds up to `lability_range[2]` times the mean rate, above `lability_range[1]` times it. The share
of each lability class in each particulate class is computed down each column, and the remineralisation rate of a
particulate class is the mean rate of its lability classes, no more than the `mean_rate`, times
`exp(temperature_sensitivity × T)`.

In the mixed layer, in cells whose centres are above the deeper of the depth of the `mixed_layer` and of the top cell's centre,, the classes named in
`steady_mixed_layer` are in the steady state of the production, remineralisation, consumption and sinking summed over
the mixed layer, and the others are freshly produced. Below, each lability class decays at its rate plus the
specific consumption of the particulate class over the time it takes to sink through half a cell, and the production
adds the fresh mixture and the transfer from the class named in `inflows` (by the detritus's class transfers) its
mixture. `production` and `consumption` (mmol/m³/s) of a class are, unless given (a number, a field, or a function
called as `f(i, j, k, grid, bgc, fields, auxiliary_fields)`), the plankton's particulate production of the class (as
the detritus has it) and the plankton's grazing on it.

The rates are recomputed in the detritus's `update_biogeochemical_state!`, every time or, with an
`update_interval` (s), at the first update in each interval of the model time, as PISCES does daily.

Keyword Arguments
=================

- `mean_rate`: the mean remineralisation rate of fresh organic matter, and the most a class's can be (1/s; PISCES's
  `xremip`)
- `shape`: the shape of the gamma distribution (PISCES's `rshape`)
- `number_of_lability_classes`: (PISCES's `jcpoc`)
- `lability_range`: the range of the bounds between the lability classes, in units of the `mean_rate`
- `lability_classes`: the share of fresh organic matter in each lability class and the mean rate of each in units of
  the `mean_rate`, as two tuples, computed from the gamma distribution unless given
- `mixed_layer`: a [`MixedLayerProperties`](@ref OceanBioME.MixedLayerProperties), or the mixed layer depth (m)
- `temperature_sensitivity`: (1/°C) or `nothing` for no dependence on the temperature `T`
- `steady_mixed_layer`: the classes in steady state in the mixed layer
- `inflows`: a `NamedTuple` of the class whose transfer into each class carries its lability
- `production`, `consumption`: `NamedTuple`s of the production and consumption of the classes
- `update_interval`: (s) or `nothing`
- `rate_bound`: the bound on the magnitude of the specific production, consumption and inflow (1/s; PISCES's `rbound`
  per day)
- `decay_bound`: the bound on the decay of a lability class over half a cell (PISCES's `rbound`)
- `concentration_regularisation`: added to the concentrations which divide (mmol/m³)
- `speed_regularisation`: added to the sinking speeds which divide (m/s)
- `regularisation`: added to the sums of the lability classes' shares which divide
"""
struct ReactivityContinuum{CN, N, FT, R, D, T, P, C, I, S, U, L}
                     class_names :: Val{CN}
                 fresh_fractions :: NTuple{N, FT}
                     class_rates :: NTuple{N, FT} # 1/s
                       mean_rate :: FT            # 1/s
                           rates :: R
                     mixed_layer :: D
         temperature_sensitivity :: T             # 1/°C
                      production :: P
                     consumption :: C
                         inflows :: I
              steady_mixed_layer :: S
                 update_interval :: U             # s
                     last_update :: L
                      rate_bound :: FT            # 1/s
                     decay_bound :: FT
    concentration_regularisation :: FT            # mmol/m³
            speed_regularisation :: FT            # m/s
                  regularisation :: FT
end

# the transfer from the `n`th class, `name`, carries its lability
struct InflowFrom{name, n} end

function ReactivityContinuum(grid::AbstractGrid{FT}, classes = (:POC, :GOC);
                             mean_rate = 0.035 / day,                        # 1/s (xremip)
                             shape = 1,                                      # (rshape)
                             number_of_lability_classes = 15,                # (jcpoc)
                             lability_range = (1 / 400, 10),                 # (p4zpoc.F90:497-517)
                             lability_classes = gamma_lability_classes(shape, number_of_lability_classes, lability_range),
                             mixed_layer = 0,                                # m
                             temperature_sensitivity = nothing,              # 1/°C
                             steady_mixed_layer = (),
                             inflows = NamedTuple(),
                             production = NamedTuple(),
                             consumption = NamedTuple(),
                             update_interval = nothing,                      # s
                             rate_bound = 10 / day,                          # 1/s (rbound)
                             decay_bound = 10,                               # (rbound)
                             concentration_regularisation = 1e6 * eps() / 2, # mmol/m³ (rtrn mol/L)
                             speed_regularisation = eps() / 2 / day,         # m/s (rtrn m/day)
                             regularisation = eps() / 2) where FT            # (rtrn)

    fresh_fractions, relative_rates = lability_classes

    inflow(name) = haskey(inflows, name) ? InflowFrom{inflows[name], findfirst(==(inflows[name]), classes)}() : nothing
    class_value(values, name) = convert_parameter(FT, get(values, name, nothing))

    return ReactivityContinuum(Val(classes),
                               convert.(FT, fresh_fractions),
                               convert.(FT, relative_rates .* mean_rate),
                               convert(FT, mean_rate),
                               map(_ -> CenterField(grid), classes),
                               convert_parameter(FT, mixed_layer),
                               convert_parameter(FT, temperature_sensitivity),
                               map(name -> class_value(production, name), classes),
                               map(name -> class_value(consumption, name), classes),
                               map(inflow, classes),
                               map(name -> Val(name in steady_mixed_layer), classes),
                               convert_parameter(FT, update_interval),
                               Ref(-Inf),
                               convert(FT, rate_bound),
                               convert(FT, decay_bound),
                               convert(FT, concentration_regularisation),
                               convert(FT, speed_regularisation),
                               convert(FT, regularisation))
end

Adapt.adapt_structure(to, c::ReactivityContinuum) =
    ReactivityContinuum(c.class_names, c.fresh_fractions, c.class_rates, c.mean_rate, adapt(to, c.rates),
                        adapt(to, c.mixed_layer), c.temperature_sensitivity, adapt(to, c.production),
                        adapt(to, c.consumption), c.inflows, c.steady_mixed_layer, c.update_interval, nothing,
                        c.rate_bound, c.decay_bound, c.concentration_regularisation, c.speed_regularisation, c.regularisation)

#####
##### The lability classes
#####

# the regularised lower incomplete gamma function P(a, x), by its series below a + 1 and its continued fraction above
function lower_incomplete_gamma(a, x)
    x <= 0 && return zero(x)

    log_prefactor = a * log(x) - x - log_gamma(a)

    if x < a + 1
        term = total = 1 / a
        n = a
        while abs(term) > eps(total)
            n += 1
            term *= x / n
            total += term
        end
        return total * exp(log_prefactor)
    else
        b = x + 1 - a
        c = 1 / floatmin()
        d = 1 / b
        h = d
        n = 0
        while true
            n += 1
            an = -n * (n - a)
            b += 2
            d = an * d + b
            d = ifelse(abs(d) < floatmin(), floatmin(), d)
            c = b + an / c
            c = ifelse(abs(c) < floatmin(), floatmin(), c)
            d = 1 / d
            Δ = d * c
            h *= Δ
            abs(Δ - 1) < eps() && break
        end
        return 1 - exp(log_prefactor) * h
    end
end

# log Γ(a) for a > 0, by the Lanczos approximation (g = 7, n = 9)
function log_gamma(a)
    a < 1/2 && return log(π / sin(π * a)) - log_gamma(1 - a)

    coefficients = (0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
                    -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
                    1.5056327351493116e-7)
    z = a - 1
    series = coefficients[1] + sum(coefficients[n] / (z + n - 1) for n in 2:9)
    t = z + 7.5

    return log(2π) / 2 + (z + 1/2) * log(t) - t + log(series)
end

# the share of fresh organic matter in each lability class, and the mean rate of each relative to the mean of all
# (p4zpoc.F90:495-522)
function gamma_lability_classes(shape, N, (lowest, highest))
    N == 1 && return (1.0,), (1.0,)

    Δ = log(highest / lowest) / (N - 1)
    bounds = [lowest * exp(n * Δ) for n in 1:N-1]

    mass(x) = lower_incomplete_gamma(shape, x)
    rate(x) = lower_incomplete_gamma(shape + 1, x)

    masses = [mass(bounds[1]); [mass(bounds[n]) - mass(bounds[n-1]) for n in 2:N-1]; 1 - mass(bounds[N-1])]
    rates = [rate(bounds[1]); [rate(bounds[n]) - rate(bounds[n-1]) for n in 2:N-1]; 1 - rate(bounds[N-1])]

    return Tuple(masses), Tuple(rates ./ masses)
end

#####
##### The rates the detritus applies
#####

# the remineralisation rate of a class: the mean rate of its lability classes times the temperature dependence
struct ContinuumRate{R, T}
                   rate :: R
    temperature_sensitivity :: T
end

@inline temperature_dependence(::Nothing, i, j, k, fields) = 1
@inline temperature_dependence(sensitivity, i, j, k, fields) = @inbounds exp(sensitivity * fields.T[i, j, k])

@inline (r::ContinuumRate)(i, j, k, grid, bgc, fields, auxiliary_fields) =
    @inbounds r.rate[i, j, k] * temperature_dependence(r.temperature_sensitivity, i, j, k, fields)

@inline class_parameter(c::ReactivityContinuum, n) = @inbounds ContinuumRate(c.rates[n], c.temperature_sensitivity)

#####
##### The column sweep
#####

@inline class_production(::Nothing, n, name, i, j, k, grid, detritus, bgc, fields, auxiliary_fields) =
    particulate_class_production(i, j, k, grid, bgc.plankton, name, class_parameter(detritus.particulate_waste_partitioning, n),
                                 bgc, fields, auxiliary_fields)

@inline class_production(production, n, name, i, j, k, grid, detritus, bgc, fields, auxiliary_fields) =
    local_value(production, i, j, k, grid, bgc, fields, auxiliary_fields)

@inline class_consumption(::Nothing, name, i, j, k, grid, bgc, fields, auxiliary_fields) =
    grazing(i, j, k, grid, name, bgc.plankton, bgc, fields, auxiliary_fields)

@inline class_consumption(consumption, name, i, j, k, grid, bgc, fields, auxiliary_fields) =
    local_value(consumption, i, j, k, grid, bgc, fields, auxiliary_fields)

@inline class_inflow(::Nothing, name, i, j, k, grid, detritus, bgc, fields, auxiliary_fields) = 0

@inline class_inflow(::InflowFrom{source}, name, i, j, k, grid, detritus, bgc, fields, auxiliary_fields) where source =
    class_transfer_rate(i, j, k, grid, detritus, Val(source), name, bgc, fields, auxiliary_fields) * @inbounds(fields[source][i, j, k])

@inline normalised(a, ε) = a ./ (sum(a) + ε)

@inline mean_class_rate(c, a) = min(c.mean_rate, sum(a .* c.class_rates))

# the production, consumption, concentration and sinking speed of class `n` in cell `k`; the class is a `Val` so that
# the parameters of each class, which may differ in type, are known when compiled
@inline function class_terms(c::ReactivityContinuum{CN}, ::Val{n}, i, j, k, grid, detritus, bgc, fields, auxiliary_fields) where {CN, n}
    name = Val(CN[n])
    C = @inbounds fields[CN[n]][i, j, k]

    P = class_production(c.production[n], n, name, i, j, k, grid, detritus, bgc, fields, auxiliary_fields)
    L = class_consumption(c.consumption[n], name, i, j, k, grid, bgc, fields, auxiliary_fields)
    w = - @inbounds detritus.sinking.sinking_speeds[n].w[i, j, k]

    return P, L, C, w
end

# the lability of class `n` in a mixed layer cell, steady with the mixed layer `sums`, or fresh
@inline function mixed_layer_lability(c, ::Val{true}, sums, w)
    production, thickness, consumption = sums
    # in mmol/m³, so normalised with the concentration regularisation
    a = map((α, r) -> max(0, production * α / (r * thickness + consumption + w + c.speed_regularisation)), c.fresh_fractions, c.class_rates)
    a = normalised(a, c.concentration_regularisation)

    return a, mean_class_rate(c, a)
end

@inline mixed_layer_lability(c, ::Val{false}, sums, w) = c.fresh_fractions, c.mean_rate

# the lability of a class below the mixed layer in a cell of thickness Δz, from that carried from above, `previous`,
# its specific production `p`, consumption `l` and inflow `q` with lability `inflowing`, and the temperature factor τ
@inline function deep_lability(c, previous, p, l, q, inflowing, Δz, w, τ)
    half_cell_time = Δz / 2 / (w + c.speed_regularisation)

    decays = map(r -> r * τ + l, c.class_rates)
    retained = map(d -> exp(-clamp(d * half_cell_time, -c.decay_bound, c.decay_bound)), decays)
    added = map((α, β, d, e) -> (p * α + q * β) * (1 - e) / d, c.fresh_fractions, inflowing, decays, retained)

    a = map((a₀, e, s) -> a₀ * e + s, previous, retained, added)
    carried = map((a₁, e, s) -> a₁ * e + s, a, retained, added)

    return normalised(a, c.regularisation), normalised(carried, c.regularisation)
end

@inline specific(x, C, c) = clamp(x / (C + c.concentration_regularisation), -c.rate_bound, c.rate_bound)

@inline function level_lability(c, class::Val{n}, inflow, previous, inflowing, at_top, mixed, sums, i, j, k, grid, detritus, bgc, fields, auxiliary_fields) where n
    P, L, C, w = class_terms(c, class, i, j, k, grid, detritus, bgc, fields, auxiliary_fields)
    Q = class_inflow(inflow, Val(class_name(c, n)), i, j, k, grid, detritus, bgc, fields, auxiliary_fields)
    τ = temperature_dependence(c.temperature_sensitivity, i, j, k, fields)

    mixed_a, mixed_rate = mixed_layer_lability(c, c.steady_mixed_layer[n], sums, w)
    deep_a, deep_carried = deep_lability(c, previous, specific(P, C, c), specific(L, C, c), specific(Q, C, c), inflowing,
                                         Δzᶜᶜᶜ(i, j, k, grid), w, τ)

    a = map((x, y) -> ifelse(mixed, x, y), mixed_a, deep_a)
    carried = map((x, y, z) -> ifelse(at_top, x, ifelse(mixed, y, z)), mixed_a, previous, deep_carried)
    rate = ifelse(mixed, mixed_rate, mean_class_rate(c, deep_a))

    return a, carried, rate
end

@inline class_name(::ReactivityContinuum{CN}, n) where CN = CN[n]

@kernel function _compute_reactivity_continuum!(c::ReactivityContinuum{CN, N}, detritus, bgc, grid, fields, auxiliary_fields, Nz) where {CN, N}
    i, j = @index(Global, NTuple)

    M = length(CN)
    classes = ntuple(Val, Val(M))
    top_depth = - znode(i, j, Nz, grid, Center(), Center(), Center())
    mixed_layer_bottom = max(mixed_layer_depth(i, j, c.mixed_layer), top_depth)

    sums = map(_ -> (zero(grid), zero(grid), zero(grid)), classes)

    for k in Nz:-1:1
        mixed = - znode(i, j, k, grid, Center(), Center(), Center()) <= mixed_layer_bottom
        Δz = Δzᶜᶜᶜ(i, j, k, grid)
        τ = temperature_dependence(c.temperature_sensitivity, i, j, k, fields)

        sums = map(classes, sums) do class, class_sums
            P, L, C, w = class_terms(c, class, i, j, k, grid, detritus, bgc, fields, auxiliary_fields)
            production, thickness, consumption = class_sums
            (production + ifelse(mixed, P * Δz, zero(grid)),
             thickness + ifelse(mixed, Δz * τ, zero(grid)),
             consumption + ifelse(mixed, L / (C + c.concentration_regularisation) * Δz, zero(grid)))
        end
    end

    carried = map(_ -> c.fresh_fractions, classes)

    for k in Nz:-1:1
        mixed = - znode(i, j, k, grid, Center(), Center(), Center()) <= mixed_layer_bottom
        at_top = k == Nz

        # every class without its inflow, which is all there is to those into which no class carries its lability
        first_pass = map(classes, carried, sums) do class, previous, class_sums
            level_lability(c, class, nothing, previous, c.fresh_fractions, at_top, mixed, class_sums, i, j, k, grid, detritus, bgc, fields, auxiliary_fields)
        end

        map((class, result) -> store_rate!(c, class, i, j, k, result[3]), classes, first_pass)

        # then those into which one does, from its lability in this cell
        results = map(classes, carried, sums) do class, previous, class_sums
            inflow_lability(c, class, first_pass, previous, at_top, mixed, class_sums, i, j, k, grid, detritus, bgc, fields, auxiliary_fields)
        end

        map((class, result) -> store_rate!(c, class, i, j, k, result[3]), classes, results)

        carried = map(result -> result[2], results)
    end
end

@inline store_rate!(c, ::Val{n}, i, j, k, rate) where n = (@inbounds c.rates[n][i, j, k] = rate; nothing)

@inline inflow_lability(c, class::Val{n}, args...) where n = inflow_lability(c, @inbounds(c.inflows[n]), class, args...)

@inline inflow_lability(c, ::Nothing, ::Val{n}, first_pass, args...) where n = @inbounds first_pass[n]

@inline inflow_lability(c, inflow::InflowFrom{source, s}, class, first_pass, previous, at_top, mixed, sums, args...) where {source, s} =
    level_lability(c, class, inflow, previous, @inbounds(first_pass[s][1]), at_top, mixed, sums, args...)

"""
    compute_remineralisation_rates!(model, rate, detritus, bgc)

Recompute the remineralisation rates of the particulate classes of `detritus` if they are a
[`ReactivityContinuum`](@ref) whose update is due.
"""
compute_remineralisation_rates!(model, rate, detritus, bgc) = nothing

function compute_remineralisation_rates!(model, c::ReactivityContinuum, detritus, bgc)
    update_due(c.update_interval, c.last_update, model.clock.time) || return nothing

    grid = model.grid
    launch!(architecture(grid), grid, :xy, _compute_reactivity_continuum!, c, detritus, bgc, grid, fields(model),
            biogeochemical_auxiliary_fields(model.biogeochemistry), size(grid, 3))

    foreach(fill_halo_regions!, c.rates)

    return nothing
end

update_due(::Nothing, last_update, time) = true

function update_due(interval, last_update, time)
    interval_index = floor(time / interval)
    due = interval_index > last_update[]
    due && (last_update[] = interval_index)
    return due
end
