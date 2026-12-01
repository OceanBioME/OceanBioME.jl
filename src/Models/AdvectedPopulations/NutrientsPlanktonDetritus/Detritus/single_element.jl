"""
    DissolvedParticulate(grid, dissolved_names = :DOM, particulate_names = (:sPOM, :bPOM); kwargs...)

A single-element detritus component for the `detritus` slot of a [`NutrientsPlanktonDetritus`](@ref)
model that splits organic matter into any number of dissolved classes (which do not sink) and
particulate classes (which sink). The tracers added are the `dissolved_names` and `particulate_names`
(e.g. the default `DOM`, `sPOM`, `bPOM`). Plankton dissolved/solid waste is partitioned between the
classes, particulate matter sinks and remineralises, and a fraction of particulate remineralisation
may be routed through the dissolved pool.

With `implicit_sinking = true` the particulate classes are not tracers: the solid waste is sunk and
remineralised down each column by an [`ImplicitSinking`](@ref), and zooplankton do not graze on the
particulate classes.

Keyword Arguments
=================

- `grid`: (required) the geometry, needed to configure the sinking
- `dissolved_names`, `particulate_names`: the tracer name(s) of each dissolved / particulate class
- `dissolved_remineralisation_rate`, `particulate_remineralisation_rate`: per-class remineralisation
  rates (1/s); with `implicit_sinking` the particulate rates only set the default `dissolution_lengths`
- `dissolved_waste_partitioning`, `particulate_waste_partitioning`: how dissolved / solid plankton
  waste is split across the classes (each sums to 1)
- `dissolved_fraction_of_remineralisation`: the fraction of each particulate class's remineralisation
  that passes through the dissolved pool rather than directly to inorganic nutrients
- `sinking_speeds`: the downward sinking speed of each particulate class (m/s); with
  `implicit_sinking` they only set the default `dissolution_lengths`
- `dissolution_lengths`: a `NamedTuple` by particulate name of the dissolution length scale of each
  particulate class (m), numbers or functions of `(i, j, k, grid, clock, fields)`; only used with
  `implicit_sinking`
- `implicit_sinking`: whether the particulate classes sink implicitly
- `store_flux`: with `implicit_sinking`, whether the sinking flux through the bottom face of every cell
  is stored
- `open_bottom`: whether particulate detritus can sink out of the bottom of the domain
"""
struct DissolvedParticulate{N, M, DN, PN, FN, FM, SK} <: AbstractSinkingDetritus{SK}
         dissolved_remineralisation_rate :: FN
       particulate_remineralisation_rate :: FM

            dissolved_waste_partitioning :: FN
          particulate_waste_partitioning :: FM

  dissolved_fraction_of_remineralisation :: FM

                                 sinking :: SK
end

function DissolvedParticulate(FT = Float64;
                              dissolved_remineralisation_rate,
                              particulate_remineralisation_rate,
                              dissolved_waste_partitioning,
                              particulate_waste_partitioning,
                              dissolved_fraction_of_remineralisation,
                              sinking,
                              dissolved_names,
                              particulate_names)

    dissolved_names = possibly_tuple(dissolved_names)
    particulate_names = possibly_tuple(particulate_names)

    dissolved_remineralisation_rate = convert.(FT, dissolved_remineralisation_rate)
    particulate_remineralisation_rate = convert.(FT, particulate_remineralisation_rate)
    dissolved_waste_partitioning = convert.(FT, dissolved_waste_partitioning)
    particulate_waste_partitioning = convert.(FT, particulate_waste_partitioning)
    dissolved_fraction_of_remineralisation = convert.(FT, dissolved_fraction_of_remineralisation)

    DN = typeof(dissolved_names)
    PN = typeof(particulate_names)
    FN = typeof(dissolved_remineralisation_rate)
    FM = typeof(particulate_remineralisation_rate)
    SK = typeof(sinking)

    return DissolvedParticulate{length(dissolved_names),
                                length(particulate_names),
                                dissolved_names,
                                particulate_names,
                                FN, FM, SK}(dissolved_remineralisation_rate,
                                            particulate_remineralisation_rate,
                                            dissolved_waste_partitioning,
                                            particulate_waste_partitioning,
                                            dissolved_fraction_of_remineralisation,
                                            sinking)
end

required_biogeochemical_tracers(dp::DissolvedParticulate{N, M, DN, PN}) where {N, M, DN, PN} =
    (DN..., PN...)

required_biogeochemical_tracers(dp::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:ImplicitSinking}) where {N, M, DN, PN} =
    (DN...,)

required_biogeochemical_auxiliary_fields(::DissolvedParticulate) = tuple()

const NPD_DP{FT, N, M} = NutrientsPlanktonDetritus{FT, <:Any, <:Any, <:DissolvedParticulate{N, M}}

function DissolvedParticulate(grid::AbstractGrid{FT}, dissolved_names = :DOM, particulate_names = (:sPOM, :bPOM);
                              dissolved_remineralisation_rate = repeat_property(dissolved_names, 3.86e-7), # 1/s
                              particulate_remineralisation_rate =  repeat_property(particulate_names, 5.88e-7),
                              dissolved_waste_partitioning =  default_partitioning(dissolved_names),
                              particulate_waste_partitioning = default_partitioning(particulate_names),
                              dissolved_fraction_of_remineralisation = repeat_property(particulate_names, one(FT)),
                              sinking_speeds = default_sinking_speeds(particulate_names),
                              dissolution_lengths = # m
                                NamedTuple{possibly_tuple(particulate_names)}(possibly_tuple(values(sinking_speeds) ./ values(particulate_remineralisation_rate))),
                              implicit_sinking = false,
                              store_flux = false,
                              open_bottom = true) where FT

    particulate_names = possibly_tuple(particulate_names)

    if implicit_sinking
        sinking = ImplicitSinking(grid, dissolution_lengths; open_bottom, store_flux)
    else
        sinking_velocities = setup_velocity_fields(NamedTuple{particulate_names}(sinking_speeds), grid, open_bottom; three_D = true)
        sinking = ExplicitSinking(sinking_velocities)
    end

    return DissolvedParticulate(FT;
                                dissolved_remineralisation_rate,
                                particulate_remineralisation_rate,
                                dissolved_waste_partitioning,
                                particulate_waste_partitioning,
                                dissolved_fraction_of_remineralisation,
                                sinking,
                                dissolved_names,
                                particulate_names)
end

possibly_tuple(names) = names
possibly_tuple(names::Symbol) = tuple(names)
possibly_tuple(names::Number) = tuple(names)

repeat_property(names, value) = tuple(repeat([value], length(names))...)
repeat_property(::Symbol, value) = value


default_sinking_speeds(names, FT=Float64) = tuple(repeat([convert(FT, 10/day)], length(names))...)
default_sinking_speeds(::NTuple{2}, FT=Float64) = (convert(FT, 3/day), convert(FT, 200/day))
default_sinking_speeds(::Symbol, FT=Float64) = convert(FT, 10/day)

default_partitioning(names, FT=Float64) = tuple(repeat([convert(FT, 1/length(names))], length(names))...)
default_partitioning(::Symbol, FT=Float64) = one(FT)

# The tendencies of the detritus classes. Their tracer names are only fixed when the component
# is constructed (they are the `DN` and `PN` type parameters), so rather than one method per name
# the tendency of `name` is generated from its position in those tuples; a name that is not one
# of the classes contributes nothing (see `component_tendency` in nutrients_plankton_detritus.jl).
@inline @generated function component_tendency(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, val_name::Val{name},
                                               bgc::NPD_DP{FT}, clock, fields, auxiliary_fields) where {N, M, DN, PN, name, FT}
    n = findfirst(==(name), DN)
    m = findfirst(==(name), PN)
    tracer = QuoteNode(name)

    if !isnothing(n) # a dissolved class
        return quote
            $(Expr(:meta, :inline))
            @inbounds (
                dissolved_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) * detritus.dissolved_waste_partitioning[$n]
              + dissolved_remineralisation(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) * detritus.dissolved_waste_partitioning[$n]
              - grazing(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
              - detritus.dissolved_remineralisation_rate[$n] * fields[$tracer][i, j, k]
            )
        end
    elseif !isnothing(m) # a particulate class
        return quote
            $(Expr(:meta, :inline))
            @inbounds (
                particulate_production(i, j, k, grid, bgc, fields, auxiliary_fields) * detritus.particulate_waste_partitioning[$m]
              - grazing(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
              - detritus.particulate_remineralisation_rate[$m] * fields[$tracer][i, j, k]
            )
        end
    else
        return :(zero($FT))
    end
end

# only the particulate classes sink
@inline @generated function component_drift_velocity(detritus::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:ExplicitSinking}, ::Val{name}, fallback) where {N, M, DN, PN, name}
    m = findfirst(==(name), PN)

    return isnothing(m) ? :fallback : :(detritus.sinking.sinking_speeds[$m])
end

@inline @generated function implicit_sinking_production(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, bgc, fields, aux, ::Val{name}) where {N, M, DN, PN, name}
    m = findfirst(==(name), PN)

    return quote
        $(Expr(:meta, :inline))
        particulate_production(i, j, k, grid, bgc, fields, aux) * detritus.particulate_waste_partitioning[$m]
    end
end

@inline hard_organic_carbon_ratio(inorganic_carbon, ::DissolvedParticulate) = inorganic_carbon.hard_organic_carbon_ratio

@inline particulate_production(i, j, k, grid, bgc, fields, auxiliary_fields) =
    solid_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    hard_organic_production(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)

@inline @generated function dissolved_remineralisation(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    push!(combined.args, :(hard = hard_organic_remineralisation(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += (fields[$(QuoteNode(name))][i, j, k] * detritus.particulate_remineralisation_rate[$m] +
                                         hard * detritus.particulate_waste_partitioning[$m]) *
                        detritus.dissolved_fraction_of_remineralisation[$m]))
    end
    push!(combined.args, :(return total))
    return combined
end

@inline @generated function dissolved_remineralisation(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:ImplicitSinking}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    push!(combined.args, :(hard = hard_organic_remineralisation(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += (detritus.sinking.remineralisation[$(QuoteNode(name))][i, j, k] +
                                         hard * detritus.particulate_waste_partitioning[$m]) *
                        detritus.dissolved_fraction_of_remineralisation[$m]))
    end
    push!(combined.args, :(return total))
    return combined
end

@inline particulate_remineralisation(i, j, k, grid, detritus::DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:ImplicitSinking}, bgc, fields, auxiliary_fields) =
    sum(map(R -> @inbounds(R[i, j, k]), values(detritus.sinking.remineralisation))) +
    hard_organic_remineralisation(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)

@inline @generated function inorganic_waste(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    push!(combined.args, :(hard = hard_organic_remineralisation(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += (fields[$(QuoteNode(name))][i, j, k] * detritus.particulate_remineralisation_rate[$m] +
                                         hard * detritus.particulate_waste_partitioning[$m]) *
                        (one($FT) - detritus.dissolved_fraction_of_remineralisation[$m])))
    end
    for (n, name) in enumerate(DN)
        push!(combined.args, :(total += fields[$(QuoteNode(name))][i, j, k] *
                        detritus.dissolved_remineralisation_rate[$n]))
    end
    push!(combined.args, :(return total))
    return combined
end

@inline @generated function inorganic_waste(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:ImplicitSinking}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    push!(combined.args, :(hard = hard_organic_remineralisation(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += (detritus.sinking.remineralisation[$(QuoteNode(name))][i, j, k] +
                                         hard * detritus.particulate_waste_partitioning[$m]) *
                        (one($FT) - detritus.dissolved_fraction_of_remineralisation[$m])))
    end
    for (n, name) in enumerate(DN)
        push!(combined.args, :(total += fields[$(QuoteNode(name))][i, j, k] *
                        detritus.dissolved_remineralisation_rate[$n]))
    end
    push!(combined.args, :(return total))
    return combined
end

@inline @generated function calcium_carbonate_dissolution(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += fields[$(QuoteNode(name))][i, j, k] *
                        detritus.particulate_remineralisation_rate[$m]))
    end
    push!(combined.args, :(total += dissolved_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)))
    push!(combined.args, :(return total * carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) *
                                         calcium_carbonate_rain_ratio(i, j, k, grid, bgc.plankton, bgc, fields)))
    return combined
end

@inline @generated function calcium_carbonate_dissolution(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:ImplicitSinking}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += detritus.sinking.remineralisation[$(QuoteNode(name))][i, j, k]))
    end
    push!(combined.args, :(total += dissolved_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)))
    push!(combined.args, :(return total * carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) *
                                         calcium_carbonate_rain_ratio(i, j, k, grid, bgc.plankton, bgc, fields)))
    return combined
end

# admin

function Adapt.adapt_structure(to, detritus::DissolvedParticulate{N, M, DN, PN}) where {N, M, DN, PN}
    dissolved_remineralisation_rate = adapt(to, detritus.dissolved_remineralisation_rate)
    particulate_remineralisation_rate = adapt(to, detritus.particulate_remineralisation_rate)
    dissolved_waste_partitioning = adapt(to, detritus.dissolved_waste_partitioning)
    particulate_waste_partitioning = adapt(to, detritus.particulate_waste_partitioning)
    dissolved_fraction_of_remineralisation = adapt(to, detritus.dissolved_fraction_of_remineralisation)
    sinking = adapt(to, detritus.sinking)

    FN = typeof(dissolved_remineralisation_rate)
    FM = typeof(particulate_remineralisation_rate)
    SK = typeof(sinking)

    return DissolvedParticulate{N, M, DN, PN, FN, FM, SK}(
        dissolved_remineralisation_rate,
        particulate_remineralisation_rate,
        dissolved_waste_partitioning,
        particulate_waste_partitioning,
        dissolved_fraction_of_remineralisation,
        sinking
    )
end

Base.summary(dp::DissolvedParticulate{N, M}) where {N, M} =
    string("DissolvedParticulate{dissolved=$N, particulate=$M} $(required_biogeochemical_tracers(dp))")

Base.summary(dp::DissolvedParticulate{1, 1}) =
    string("DissolvedParticulate $(required_biogeochemical_tracers(dp))")

Base.summary(dp::DissolvedParticulate{N, 1}) where N =
    string("DissolvedParticulate{dissolved=$N} $(required_biogeochemical_tracers(dp))")

Base.summary(dp::DissolvedParticulate{1, M}) where M =
    string("DissolvedParticulate{particulate=$M} $(required_biogeochemical_tracers(dp))")

function Base.show(io::IO, dp::DissolvedParticulate{N, M, ND, NP, <:Any, <:Any, <:ExplicitSinking}) where {N, M, ND, NP}
    msg = summary(dp) * "\n"

    if N>1
        msg *= "├── Dissolved waste partitioning : $(dp.dissolved_waste_partitioning)\n"
    end

    if M>1
        msg *= "├── Particulate waste partitioning : $(dp.particulate_waste_partitioning)\n"
    end

    msg *= "└── Particle sinking speeds\n"

    for m in 1:M-1
        msg *= "  ├── $(NP[m]) : " * summary(dp.sinking.sinking_speeds[m].w) * "\n"
    end

    msg *= "  └── $(NP[end]) : " * summary(dp.sinking.sinking_speeds[end].w)

    print(io, msg)

    return nothing
end

function Base.show(io::IO, dp::DissolvedParticulate{N, M, ND, NP, <:Any, <:Any, <:ImplicitSinking}) where {N, M, ND, NP}
    msg = summary(dp) * "\n"

    if N>1
        msg *= "├── Dissolved waste partitioning : $(dp.dissolved_waste_partitioning)\n"
    end

    if M>1
        msg *= "├── Particulate waste partitioning : $(dp.particulate_waste_partitioning)\n"
    end

    msg *= "└── Sinking: $(summary(dp.sinking))"

    print(io, msg)

    return nothing
end
