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

# the tendency of the iron carried by the class `C`, `tracer`: what the plankton put into the class's particles, less
# its remineralisation at the class's rate, and moved between the classes which carry iron by the class transfers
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
          - class_remineralisation_rate(i, j, k, grid, detritus, Val($class), bgc, fields, auxiliary_fields) * fields[$name][i, j, k],
          $(transfers...)
        )
    end
end

# the biogenic silica the plankton make
@inline biogenic_silica_tendency(i, j, k, grid, detritus::DissolvedParticulate, bgc, fields, auxiliary_fields) =
    solid_silicon_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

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

# the iron remineralised with the organic matter at the plankton's ratio and that of the particles
@inline inorganic_iron_waste(i, j, k, grid, detritus::IronCarryingDissolvedParticulate, bgc, fields, auxiliary_fields) =
    iron_ratio(i, j, k, grid, bgc.plankton, bgc, fields) * inorganic_waste(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) +
    particulate_iron_remineralisation(i, j, k, grid, detritus, bgc, fields, auxiliary_fields)
