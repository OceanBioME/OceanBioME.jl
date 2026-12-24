# The iron and biogenic silica which particulate classes of a `DissolvedParticulate` carry, each a tracer named for
# its class: `nothing`, or a tuple of `(Val(class), Val(tracer))`

class_contents(::Nothing) = nothing
class_contents(contents::NamedTuple) = map((class, tracer) -> (Val(class), Val(tracer)), keys(contents), values(contents))

content_tracers(::Nothing) = ()
content_tracers(contents) = map(content -> tracer_name(last(content)), contents)

# the position in `contents` (of type `C`) of the content which is the tracer `name`, or of class `class`
content_index(::Type{Nothing}, name) = nothing
content_index(C::Type, name) = findfirst(content -> content.parameters[2].parameters[1] == name, Tuple(C.parameters))
content_class_index(::Type{Nothing}, class) = nothing
content_class_index(C::Type, class) = findfirst(content -> content.parameters[1].parameters[1] == class, Tuple(C.parameters))

content_class(C::Type, n) = C.parameters[n].parameters[1].parameters[1]
content_tracer(C::Type, n) = C.parameters[n].parameters[2].parameters[1]

# the tendency of the iron carried by the class `C`, `tracer`: what the plankton, the nutrients' iron and the detritus
# itself put into the class's particles, less what the plankton graze of it and its remineralisation at the class's
# rate, and moved between the classes which carry iron by the class transfers
@inline @generated function particulate_iron_tendency(i, j, k, grid, detritus::DissolvedParticulate, ::Val{tracer},
                                                      bgc, fields, auxiliary_fields) where tracer
    PI = fieldtype(detritus, :particulate_iron)
    CT = fieldtype(detritus, :class_transfers)
    n = content_index(PI, tracer)
    class = QuoteNode(content_class(PI, n))
    name = QuoteNode(tracer)

    transfers = []

    if CT !== Nothing
        for m in eachindex(PI.parameters)
            m == n && continue
            other_class = QuoteNode(content_class(PI, m))
            other_tracer = QuoteNode(content_tracer(PI, m))

            push!(transfers, :(class_transfer_rate(i, j, k, grid, detritus, Val($other_class), Val($class), bgc, fields, auxiliary_fields) * fields[$other_tracer][i, j, k]))
            push!(transfers, :(-class_transfer_rate(i, j, k, grid, detritus, Val($class), Val($other_class), bgc, fields, auxiliary_fields) * fields[$name][i, j, k]))
        end
    end

    return quote
        $(Expr(:meta, :inline))
        @inbounds +(
            particulate_iron_production(i, j, k, grid, bgc.plankton, Val($class), bgc, fields, auxiliary_fields)
          - particulate_iron_grazing(i, j, k, grid, bgc.plankton, Val($class), bgc, fields, auxiliary_fields)
          + particulate_iron_production(i, j, k, grid, bgc.nutrients.iron, Val($class), bgc, fields, auxiliary_fields)
          + particulate_iron_production(i, j, k, grid, detritus, Val($class), bgc, fields, auxiliary_fields)
          - class_remineralisation_rate(i, j, k, grid, detritus, Val($class), bgc, fields, auxiliary_fields) * fields[$name][i, j, k],
          $(transfers...)
        )
    end
end

# the iron the particles of the class `C` carry, none if they carry none
@inline @generated function particulate_iron_concentration(i, j, k, grid, detritus::DissolvedParticulate, ::Val{C},
                                                           bgc, fields, auxiliary_fields) where C
    PI = fieldtype(detritus, :particulate_iron)
    n = content_class_index(PI, C)

    isnothing(n) && return :(zero(grid))

    return :(@inbounds fields[$(QuoteNode(content_tracer(PI, n)))][i, j, k])
end

# the biogenic silica the particulate classes carry
@inline @generated function biogenic_silica_concentration(i, j, k, grid, detritus::DissolvedParticulate, bgc, fields, auxiliary_fields)
    BS = fieldtype(detritus, :biogenic_silica)

    BS === Nothing && return :(zero(grid))

    return :(@inbounds +($(map(n -> :(fields[$(QuoteNode(content_tracer(BS, n)))][i, j, k]), eachindex(BS.parameters))...)))
end

# the biogenic silica the plankton make, less that which dissolves
@inline biogenic_silica_tendency(i, j, k, grid, detritus::DissolvedParticulate, bgc, fields, auxiliary_fields) =
    solid_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    silica_dissolution(i, j, k, grid, detritus, bgc, fields, auxiliary_fields)

# the iron of the particles remineralised at the rates of their classes (mmol Fe m⁻³ s⁻¹)
@inline @generated function particulate_iron_remineralisation(i, j, k, grid, detritus::DissolvedParticulate, bgc, fields, auxiliary_fields)
    PI = fieldtype(detritus, :particulate_iron)

    terms = [:(class_remineralisation_rate(i, j, k, grid, detritus, Val($(QuoteNode(content_class(PI, n)))), bgc, fields, auxiliary_fields) *
               fields[$(QuoteNode(content_tracer(PI, n)))][i, j, k]) for n in eachindex(PI.parameters)]

    return quote
        $(Expr(:meta, :inline))
        @inbounds +($(terms...))
    end
end

const IronCarryingDissolvedParticulate = DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Tuple}

# the iron the bacteria of the dissolved remineralisation take from the nutrients' iron into the particles of all classes
@inline total_bacterial_particulate_iron(i, j, k, grid, detritus::DissolvedParticulate, bgc, fields, auxiliary_fields) =
    sum(map(content -> bacterial_particulate_iron(i, j, k, grid, detritus.dissolved_remineralisation_rate, first(content), bgc, fields, auxiliary_fields),
            detritus.particulate_iron))

# the iron remineralised with the organic matter at the plankton's ratio and that of the particles, less that the
# bacteria take into the particles
@inline inorganic_iron_waste(i, j, k, grid, detritus::IronCarryingDissolvedParticulate, bgc, fields, auxiliary_fields) =
    iron_ratio(i, j, k, grid, bgc.plankton, bgc, fields) * inorganic_waste(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) +
    particulate_iron_remineralisation(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) -
    total_bacterial_particulate_iron(i, j, k, grid, detritus, bgc, fields, auxiliary_fields)

# the iron the detritus puts into the particles of the class `class` (mmol Fe m⁻³ s⁻¹): that of the bacteria of its
# dissolved remineralisation, and that of the organic matter of fixed nitrogen
@inline particulate_iron_production(i, j, k, grid, detritus::DissolvedParticulate, class::Val, bgc::NPD, fields, auxiliary_fields) =
    bacterial_particulate_iron(i, j, k, grid, detritus.dissolved_remineralisation_rate, class, bgc, fields, auxiliary_fields) +
    fixed_particulate_iron(i, j, k, grid, detritus, class, bgc, fields, auxiliary_fields)

@inline bacterial_particulate_iron(i, j, k, grid, rates::Tuple, class, bgc, fields, auxiliary_fields) =
    sum(map(rate -> bacterial_particulate_iron(i, j, k, grid, rate, class, bgc, fields, auxiliary_fields), rates))

@inline bacterial_particulate_iron(i, j, k, grid, rate, class, bgc, fields, auxiliary_fields) = zero(grid)

# the iron, at `fixed_iron_ratio` to the carbon, of the class's share of the organic matter of fixed nitrogen
@inline @generated function fixed_particulate_iron(i, j, k, grid, detritus::DissolvedParticulate{N, M, DN, PN}, ::Val{class},
                                                   bgc, fields, auxiliary_fields) where {N, M, DN, PN, class}
    m = findfirst(==(class), PN)

    (isnothing(m) || fieldtype(detritus, :fixed_nitrogen_partitioning) === Nothing || fieldtype(detritus, :fixed_iron_ratio) === Nothing) &&
        return :(zero(grid))

    return quote
        $(Expr(:meta, :inline))
        detritus.fixed_iron_ratio * detritus.fixed_nitrogen_partitioning[$(N + m)] *
        carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields) * fixed_organic_production(i, j, k, grid, bgc, fields, auxiliary_fields)
    end
end

const FixedIronDissolvedParticulate = DissolvedParticulate{<:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Tuple, <:Tuple, <:Any, <:Number}

# with a `fixed_iron_ratio`, the iron of the organic matter of fixed nitrogen at the plankton's ratio and that the
# particulate classes with iron take as their own
@inline fixed_organic_matter(i, j, k, grid, detritus::FixedIronDissolvedParticulate, bgc, fields, auxiliary_fields, val_element::Val{:Fe}) =
    element_ratio(val_element, i, j, k, grid, bgc, fields) * sum(detritus.fixed_nitrogen_partitioning) *
    fixed_organic_production(i, j, k, grid, bgc, fields, auxiliary_fields) +
    sum(map(content -> fixed_particulate_iron(i, j, k, grid, detritus, first(content), bgc, fields, auxiliary_fields), detritus.particulate_iron))
