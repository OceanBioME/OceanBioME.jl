validate_diagnostics(::Tuple{}, biogeochemistry, particle_fields) = ()

validate_diagnostics(diagnostics::Symbol, biogeochemistry, particle_fields) =
    diagnostics == :all ? Tuple(particle_diagnostics(biogeochemistry)) :
                          validate_diagnostics((diagnostics, ), biogeochemistry, particle_fields)

function validate_diagnostics(diagnostics::Tuple, biogeochemistry, particle_fields)
    available = particle_diagnostics(biogeochemistry)

    for name in diagnostics
        name isa Symbol ||
            throw(ArgumentError("diagnostic names must be Symbols, got $(repr(name))"))
        name in available ||
            throw(ArgumentError("$(summary(biogeochemistry)) has no diagnostic $(repr(name)); available diagnostics are $available"))
        name in particle_fields &&
            throw(ArgumentError("diagnostic $(repr(name)) has the same name as a particle field"))
    end

    allunique(diagnostics) || throw(ArgumentError("diagnostics $diagnostics contain duplicates"))

    return diagnostics
end

validate_diagnostics(diagnostics, biogeochemistry, particle_fields) =
    throw(ArgumentError("diagnostics must be (), :all, or a tuple of Symbols, got $(repr(diagnostics))"))

"""
    ParticleDiagnostics(diagnostics, n)

Where the terms of particle `n`'s tendencies are stored while they are computed: passed to
`particle_tendency` by the tendency kernel. `store_diagnostic!` writes a term into it if that
term was selected, and does nothing otherwise (or when the sink is `nothing`).
"""
struct ParticleDiagnostics{D}
    diagnostics :: D
    n :: Int
end

@inline store_diagnostic!(::Nothing, name, value) = nothing

@inline function store_diagnostic!(sink::ParticleDiagnostics{<:NamedTuple{names}}, ::Val{name}, value) where {names, name}
    # `name in names` is known at compile time, so unselected terms cost nothing
    name in names && (@inbounds sink.diagnostics[name][sink.n] = value)
    return nothing
end

"""
    particle_tendency(biogeochemistry, val_name, diagnostics, t, particle_field_values..., tracer_values...)

The tendency of particle field `val_name`, as `biogeochemistry(val_name, t, ...)` returns it,
storing the terms it computes along the way into `diagnostics` with `store_diagnostic!`.
`diagnostics` is a `ParticleDiagnostics`, or `nothing` when nothing is stored.

Defaults to `biogeochemistry(val_name, t, ...)`, which stores nothing; a biogeochemistry that
lists `particle_diagnostics` must extend it to store them.
"""
@inline particle_tendency(biogeochemistry, val_name, diagnostics, t, args...) =
    biogeochemistry(val_name, t, args...)
