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
  rates (1/s), each a number, a field, or a function called as `r(i, j, k, grid, bgc, fields, auxiliary_fields)`;
  with `implicit_sinking` the particulate rates only set the default `dissolution_lengths`
- `dissolved_waste_partitioning`, `particulate_waste_partitioning`: how dissolved / solid plankton
  waste is split across the classes (each sums to 1)
- `dissolved_fraction_of_remineralisation`: the fraction of each particulate class's remineralisation
  that passes through the dissolved pool rather than directly to inorganic nutrients
- `sinking_speeds`: the downward sinking speed of each particulate class (m/s), a number, a field, or a
  function called as `w(i, j, k, grid, bgc, fields, auxiliary_fields)` at the bottom face of cell `k` every time
  step; with `implicit_sinking` they only set the default `dissolution_lengths`
- `dissolution_lengths`: a `NamedTuple` by particulate name of the dissolution length scale of each
  particulate class (m), numbers or functions of `(i, j, k, grid, clock, fields)`; only used with
  `implicit_sinking`
- `implicit_sinking`: whether the particulate classes sink implicitly
- `store_flux`: with `implicit_sinking`, whether the sinking flux through the bottom face of every cell
  is stored
- `open_bottom`: whether particulate detritus can sink out of the bottom of the domain
- `class_transfers`: `nothing` or the [`ClassTransfers`](@ref) between the classes, which need the classes to be
  tracers, so cannot be used with `implicit_sinking`
- `fixed_nitrogen_partitioning`: `nothing`, or a `NamedTuple` by class name of the fraction of the nitrogen fixed by
  the nutrients' `nitrogen_fixation` (see [`NitrateAmmonia`](@ref)) which each class takes into organic matter, with
  the carbon, phosphate and iron at the plankton's ratios, from the nutrients and the dissolved inorganic carbon
- `particulate_iron`: `nothing`, or a `NamedTuple` of the tracer of the iron (mmol Fe/m³) each particulate class carries,
  e.g. `(POC = :sPFe, GOC = :bPFe)`; the iron sinks with its class, is remineralised to the nutrients' iron at its
  class's rate and moves between the classes which carry iron as the class transfers move them, and the plankton put
  iron into it (their `particulate_iron_production` of its class)
- `biogenic_silica`: `nothing`, or a `NamedTuple` of the tracer of the biogenic silica (mmol Si/m³) one particulate
  class carries, e.g. `(GOC = :PSi,)`; it sinks with its class and the plankton make it (their `solid_silicon_waste`)
- `fixed_iron_ratio`: `nothing`, or the iron to carbon ratio (mol Fe / mol C) of the organic matter of fixed nitrogen
  which the particulate classes with `particulate_iron` take from the nutrients' iron as their own, besides that at the
  plankton's ratio; PISCES's is 30e-6 (`p4zsed.F90:255-257`), and its plankton's ratio is zero
- `silica_dissolution`: `nothing`, or a [`SilicaDissolution`](@ref) of the `biogenic_silica` into the nutrients' silicate
"""
struct DissolvedParticulate{N, M, DN, PN, FN, FM, SK, RN, RM, CT, FX, PI, BS, FI, SD} <: AbstractSinkingDetritus{SK}
         dissolved_remineralisation_rate :: RN
       particulate_remineralisation_rate :: RM

            dissolved_waste_partitioning :: FN
          particulate_waste_partitioning :: FM

  dissolved_fraction_of_remineralisation :: FM

                                 sinking :: SK

                         class_transfers :: CT
             fixed_nitrogen_partitioning :: FX
                        particulate_iron :: PI
                         biogenic_silica :: BS
                        fixed_iron_ratio :: FI # mol Fe / mol C
                      silica_dissolution :: SD
end

function DissolvedParticulate(FT = Float64;
                              dissolved_remineralisation_rate,
                              particulate_remineralisation_rate,
                              dissolved_waste_partitioning,
                              particulate_waste_partitioning,
                              dissolved_fraction_of_remineralisation,
                              sinking,
                              dissolved_names,
                              particulate_names,
                              class_transfers = nothing,
                              fixed_nitrogen_partitioning = nothing,
                              particulate_iron = nothing,
                              biogenic_silica = nothing,
                              fixed_iron_ratio = nothing,
                              silica_dissolution = nothing)

    sinking isa ImplicitSinking && !isnothing(class_transfers) &&
        throw(ArgumentError("Class transfers need the particulate classes to be tracers, so cannot be used with implicit sinking"))

    dissolved_names = possibly_tuple(dissolved_names)
    particulate_names = possibly_tuple(particulate_names)

    dissolved_remineralisation_rate = convert_parameter(FT, dissolved_remineralisation_rate)
    particulate_remineralisation_rate = convert_parameter(FT, particulate_remineralisation_rate)
    dissolved_waste_partitioning = convert.(FT, dissolved_waste_partitioning)
    particulate_waste_partitioning = convert.(FT, particulate_waste_partitioning)
    dissolved_fraction_of_remineralisation = convert.(FT, dissolved_fraction_of_remineralisation)
    fixed_nitrogen_partitioning = class_fractions(FT, fixed_nitrogen_partitioning, (dissolved_names..., particulate_names...))
    particulate_iron = class_contents(particulate_iron)
    biogenic_silica = class_contents(biogenic_silica)
    fixed_iron_ratio = convert(Union{Nothing, FT}, fixed_iron_ratio)

    return DissolvedParticulate{length(dissolved_names),
                                length(particulate_names),
                                dissolved_names,
                                particulate_names,
                                typeof(dissolved_waste_partitioning),
                                typeof(particulate_waste_partitioning),
                                typeof(sinking),
                                typeof(dissolved_remineralisation_rate),
                                typeof(particulate_remineralisation_rate),
                                typeof(class_transfers),
                                typeof(fixed_nitrogen_partitioning),
                                typeof(particulate_iron),
                                typeof(biogenic_silica),
                                typeof(fixed_iron_ratio),
                                typeof(silica_dissolution)}(dissolved_remineralisation_rate,
                                                            particulate_remineralisation_rate,
                                                            dissolved_waste_partitioning,
                                                            particulate_waste_partitioning,
                                                            dissolved_fraction_of_remineralisation,
                                                            sinking,
                                                            class_transfers,
                                                            fixed_nitrogen_partitioning,
                                                            particulate_iron,
                                                            biogenic_silica,
                                                            fixed_iron_ratio,
                                                            silica_dissolution)
end

class_fractions(FT, ::Nothing, names) = nothing
class_fractions(FT, fractions::NamedTuple, names) = map(name -> convert(FT, get(fractions, name, 0)), names)

required_biogeochemical_tracers(dp::DissolvedParticulate{N, M, DN, PN}) where {N, M, DN, PN} =
    (DN..., PN..., content_tracers(dp.particulate_iron)..., content_tracers(dp.biogenic_silica)...)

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
                              dissolution_lengths = nothing, # m
                              implicit_sinking = false,
                              store_flux = false,
                              open_bottom = true,
                              class_transfers = nothing,
                              fixed_nitrogen_partitioning = nothing,
                              particulate_iron = nothing,
                              biogenic_silica = nothing,
                              fixed_iron_ratio = nothing,
                              silica_dissolution = nothing) where FT

    particulate_names = possibly_tuple(particulate_names)

    if implicit_sinking
        lengths = something(dissolution_lengths,
                            NamedTuple{particulate_names}(possibly_tuple(values(sinking_speeds) ./ values(particulate_remineralisation_rate))))
        sinking = ImplicitSinking(grid, lengths; open_bottom, store_flux)
    else
        sinking = ExplicitSinking(grid, NamedTuple{particulate_names}(possibly_tuple(sinking_speeds)), open_bottom)
    end

    return DissolvedParticulate(FT;
                                dissolved_remineralisation_rate,
                                particulate_remineralisation_rate,
                                dissolved_waste_partitioning,
                                particulate_waste_partitioning,
                                dissolved_fraction_of_remineralisation,
                                sinking,
                                dissolved_names,
                                particulate_names,
                                class_transfers,
                                fixed_nitrogen_partitioning,
                                particulate_iron,
                                biogenic_silica,
                                fixed_iron_ratio,
                                silica_dissolution)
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
@inline @generated function component_tendency(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:Any, <:Any, <:Any, CT, FX},
                                               val_name::Val{name}, bgc::NPD_DP{FT}, clock, fields, auxiliary_fields) where {N, M, DN, PN, CT, FX, name, FT}
    n = findfirst(==(name), DN)
    m = findfirst(==(name), PN)
    tracer = QuoteNode(name)
    class = something(n, isnothing(m) ? nothing : N + m, 0)

    # the transfers between classes and the organic matter of the fixed nitrogen, which add nothing to the tendency without them
    transfers = CT === Nothing ? () : (:(net_transfer(i, j, k, grid, detritus.class_transfers, val_name, bgc, fields, auxiliary_fields)),)
    fixed = FX === Nothing ? () : (:(detritus.fixed_nitrogen_partitioning[$class] * fixed_organic_production(i, j, k, grid, bgc, fields, auxiliary_fields)),)

    if !isnothing(n) # a dissolved class
        return quote
            $(Expr(:meta, :inline))
            @inbounds +(
                dissolved_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) * detritus.dissolved_waste_partitioning[$n]
              + dissolved_remineralisation(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) * detritus.dissolved_waste_partitioning[$n]
              - grazing(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
              - class_remineralisation_rate(i, j, k, grid, detritus, val_name, bgc, fields, auxiliary_fields) * fields[$tracer][i, j, k],
              $(transfers...),
              $(fixed...)
            )
        end
    elseif !isnothing(m) # a particulate class
        return quote
            $(Expr(:meta, :inline))
            @inbounds +(
                particulate_class_production(i, j, k, grid, bgc.plankton, val_name, detritus.particulate_waste_partitioning[$m], bgc, fields, auxiliary_fields)
              - grazing(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
              - class_remineralisation_rate(i, j, k, grid, detritus, val_name, bgc, fields, auxiliary_fields) * fields[$tracer][i, j, k],
              $(transfers...),
              $(fixed...)
            )
        end
    elseif !isnothing(content_index(fieldtype(detritus, :particulate_iron), name))
        return :(particulate_iron_tendency(i, j, k, grid, detritus, val_name, bgc, fields, auxiliary_fields))
    elseif !isnothing(content_index(fieldtype(detritus, :biogenic_silica), name))
        return :(biogenic_silica_tendency(i, j, k, grid, detritus, bgc, fields, auxiliary_fields))
    else
        return :(zero($FT))
    end
end

"""
    class_remineralisation_rate(i, j, k, grid, detritus::DissolvedParticulate, val_name::Val, bgc, fields, auxiliary_fields)

Return the rate (1/s) at which each unit of the class `val_name` of `detritus` is remineralised in cell `(i, j, k)`.
"""
@inline @generated function class_remineralisation_rate(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, ::Val{name},
                                                        bgc, fields, auxiliary_fields) where {N, M, DN, PN, name}
    n = findfirst(==(name), DN)
    rate = isnothing(n) ? :(class_parameter(detritus.particulate_remineralisation_rate, $(findfirst(==(name), PN)))) :
                          :(class_parameter(detritus.dissolved_remineralisation_rate, $n))

    return quote
        $(Expr(:meta, :inline))
        local_value($rate, i, j, k, grid, bgc, fields, auxiliary_fields)
    end
end

# only the particulate classes, with the iron and biogenic silica they carry, sink
@inline @generated function component_drift_velocity(detritus::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:ExplicitSinking}, ::Val{name}, fallback) where {N, M, DN, PN, name}
    PI, BS = fieldtype(detritus, :particulate_iron), fieldtype(detritus, :biogenic_silica)
    iron, silica = content_index(PI, name), content_index(BS, name)

    class = !isnothing(iron) ? content_class(PI, iron) : !isnothing(silica) ? content_class(BS, silica) : name
    m = findfirst(==(class), PN)

    return isnothing(m) ? :fallback : :(detritus.sinking.sinking_speeds[$m])
end

@inline @generated function implicit_sinking_production(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, FX},
                                                        bgc, fields, aux, ::Val{name}) where {N, M, DN, PN, FX, name}
    m = findfirst(==(name), PN)
    fixed = FX === Nothing ? () : (:(detritus.fixed_nitrogen_partitioning[$(N + m)] * fixed_organic_production(i, j, k, grid, bgc, fields, aux)),)

    return quote
        $(Expr(:meta, :inline))
        +(particulate_class_production(i, j, k, grid, bgc.plankton, Val($(QuoteNode(name))), detritus.particulate_waste_partitioning[$m], bgc, fields, aux),
          $(fixed...))
    end
end

# the organic matter of the nitrogen fixed by the nutrients, in the plankton's units
@inline fixed_organic_production(i, j, k, grid, bgc, fields, auxiliary_fields) =
    nitrogen_fixation(i, j, k, grid, bgc.nutrients.nitrogen.nitrogen_fixation, fields, auxiliary_fields) /
    nitrogen_ratio(i, j, k, grid, bgc.plankton, bgc, fields)

@inline element_ratio(::Val{:N}, i, j, k, grid, bgc, fields) = nitrogen_ratio(i, j, k, grid, bgc.plankton, bgc, fields)
@inline element_ratio(::Val{:C}, i, j, k, grid, bgc, fields) = carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields)
@inline element_ratio(::Val{:P}, i, j, k, grid, bgc, fields) = phosphate_ratio(i, j, k, grid, bgc.plankton, bgc, fields)
@inline element_ratio(::Val{:Fe}, i, j, k, grid, bgc, fields) = iron_ratio(i, j, k, grid, bgc.plankton, bgc, fields)

@inline fixed_organic_matter(i, j, k, grid, detritus::DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Tuple},
                             bgc, fields, auxiliary_fields, element) =
    element_ratio(element, i, j, k, grid, bgc, fields) * sum(detritus.fixed_nitrogen_partitioning) *
    fixed_organic_production(i, j, k, grid, bgc, fields, auxiliary_fields)

@inline hard_organic_carbon_ratio(inorganic_carbon, ::DissolvedParticulate) = inorganic_carbon.hard_organic_carbon_ratio

@inline particulate_production(i, j, k, grid, bgc, fields, auxiliary_fields) =
    solid_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    hard_organic_production(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)

# the sinking speed (m/s) of the particulate class `name` at the bottom face of cell `k`
@inline particulate_sinking_speed(i, j, k, grid, detritus::DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:ExplicitSinking}, ::Val{name}) where name =
    @inbounds -getproperty(detritus.sinking.sinking_speeds, name).w[i, j, k]

# the particulate production of the class `name`, whose share of the solid waste is `fraction` unless the plankton
# route their solid waste to the classes themselves
@inline particulate_class_production(i, j, k, grid, plankton, ::Val, fraction, bgc, fields, auxiliary_fields) =
    particulate_production(i, j, k, grid, bgc, fields, auxiliary_fields) * fraction

@inline @generated function dissolved_remineralisation(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    push!(combined.args, :(hard = hard_organic_remineralisation(i, j, k, grid, bgc.inorganic_carbon, bgc, fields, auxiliary_fields)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += (fields[$(QuoteNode(name))][i, j, k] * class_remineralisation_rate(i, j, k, grid, detritus, Val($(QuoteNode(name))), bgc, fields, auxiliary_fields) +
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
        push!(combined.args, :(total += (fields[$(QuoteNode(name))][i, j, k] * class_remineralisation_rate(i, j, k, grid, detritus, Val($(QuoteNode(name))), bgc, fields, auxiliary_fields) +
                                         hard * detritus.particulate_waste_partitioning[$m]) *
                        (one($FT) - detritus.dissolved_fraction_of_remineralisation[$m])))
    end
    for (n, name) in enumerate(DN)
        push!(combined.args, :(total += fields[$(QuoteNode(name))][i, j, k] *
                        class_remineralisation_rate(i, j, k, grid, detritus, Val($(QuoteNode(name))), bgc, fields, auxiliary_fields)))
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
                        class_remineralisation_rate(i, j, k, grid, detritus, Val($(QuoteNode(name))), bgc, fields, auxiliary_fields)))
    end
    push!(combined.args, :(return total))
    return combined
end

@inline @generated function calcium_carbonate_dissolution(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, bgc::NPD_DP{FT}, fields, auxiliary_fields) where {N, M, DN, PN, FT}
    combined = Expr(:block)
    push!(combined.args, :(total = zero($FT)))
    for (m, name) in enumerate(PN)
        push!(combined.args, :(total += fields[$(QuoteNode(name))][i, j, k] *
                        class_remineralisation_rate(i, j, k, grid, detritus, Val($(QuoteNode(name))), bgc, fields, auxiliary_fields)))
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

function Adapt.adapt_structure(to, detritus::DissolvedParticulate{N, M, DN, PN, FN, FM}) where {N, M, DN, PN, FN, FM}
    dissolved_remineralisation_rate = adapt(to, detritus.dissolved_remineralisation_rate)
    particulate_remineralisation_rate = adapt(to, detritus.particulate_remineralisation_rate)
    sinking = adapt(to, detritus.sinking)
    class_transfers = adapt(to, detritus.class_transfers)
    silica_dissolution = adapt(to, detritus.silica_dissolution)

    return DissolvedParticulate{N, M, DN, PN, FN, FM,
                                typeof(sinking),
                                typeof(dissolved_remineralisation_rate),
                                typeof(particulate_remineralisation_rate),
                                typeof(class_transfers),
                                typeof(detritus.fixed_nitrogen_partitioning),
                                typeof(detritus.particulate_iron),
                                typeof(detritus.biogenic_silica),
                                typeof(detritus.fixed_iron_ratio),
                                typeof(silica_dissolution)}(dissolved_remineralisation_rate,
                                                            particulate_remineralisation_rate,
                                                            detritus.dissolved_waste_partitioning,
                                                            detritus.particulate_waste_partitioning,
                                                            detritus.dissolved_fraction_of_remineralisation,
                                                            sinking,
                                                            class_transfers,
                                                            detritus.fixed_nitrogen_partitioning,
                                                            detritus.particulate_iron,
                                                            detritus.biogenic_silica,
                                                            detritus.fixed_iron_ratio,
                                                            silica_dissolution)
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

    if !isnothing(dp.class_transfers)
        msg *= "├── " * replace(sprint(show, dp.class_transfers), "\n" => "\n│   ") * "\n"
    end

    for (contents, name) in ((dp.particulate_iron, "Particulate iron"), (dp.biogenic_silica, "Biogenic silica"))
        isnothing(contents) ||
            (msg *= "├── $name : " * join(map(((class, tracer),) -> "$(tracer_name(tracer)) in $(tracer_name(class))", contents), ", ") * "\n")
    end

    isnothing(dp.silica_dissolution) || (msg *= "├── Silica dissolution : $(summary(dp.silica_dissolution))\n")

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
