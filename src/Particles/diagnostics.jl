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

function compute_particle_diagnostics!(particles::BiogeochemicalParticles{N}, model) where N
    diagnostics = particles.diagnostics

    isempty(diagnostics) && return nothing

    dev = device(architecture(model))

    workgroup = min(N, 256)
    worksize = N

    diagnostic_kernel! = _diagnostic_kernel!(dev, workgroup, worksize)

    for name in keys(diagnostics)
        diagnostic_kernel!(Val(name), particles, model.grid, fields(model), model.clock, diagnostics[name])
    end

    return nothing
end

@kernel function _diagnostic_kernel!(val_name, particles, grid, fields, clock, diagnostic)
    n = @index(Global)

    t = clock.time

    field_names = required_particle_fields(particles)
    Nf = length(field_names)

    field_values = ntuple(nf->particles.fields[nf][n], Val(Nf))

    tracer_values = extract_tracer_values(val_name, particles.field_interpolation, particles, grid, fields, n)

    @inbounds diagnostic[n] = particles.biogeochemistry(val_name, t, field_values..., tracer_values...)
end
