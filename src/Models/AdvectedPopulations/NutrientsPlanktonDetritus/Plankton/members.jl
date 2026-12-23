# A plankton community is a tuple of members, each with a `NamedTuple` of `tracers` whose values are `Val(name)`,
# or `nothing` for an element the member does not have.

tracer_name(::Val{name}) where name = name

member_tracer_names(members) =
    map(tracer_name, filter(!isnothing, mapreduce(member -> values(member.tracers), (a, b) -> (a..., b...), members)))

@inline add(a::NamedTuple, b::NamedTuple) = NamedTuple{keys(a)}(map(+, values(a), values(b)))

# the sum of a tuple of `NamedTuple`s
@inline summed(terms::Tuple{Any}) = first(terms)
@inline summed(terms::Tuple) = add(first(terms), summed(Base.tail(terms)))

# The tracers of the members are named when the community is constructed, so the member whose tracer `name` is, and
# which of its elements, are found from the types of the members; `none` is the tendency of other tracers.
@inline @generated function community_tendency(i, j, k, grid, members::M, ::Val{name}, community, bgc, fields, auxiliary_fields, none) where {M <: Tuple, name}
    for (n, member) in enumerate(fieldtypes(M)), (element, tracer) in zip(fieldnames(fieldtype(member, :tracers)), fieldtypes(fieldtype(member, :tracers)))
        tracer === Val{name} && return quote
            $(Expr(:meta, :inline))
            return member_tendency(i, j, k, grid, members[$n], $(Val(element)), community, bgc, fields, auxiliary_fields)
        end
    end

    return :none
end
