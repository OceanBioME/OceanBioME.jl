module Particles

export BiogeochemicalParticles

using Adapt

using KernelAbstractions: @kernel, @index

using Oceananigans: NonhydrostaticModel, HydrostaticFreeSurfaceModel
using OceanBioME: DiscreteBiogeochemistry, ContinuousBiogeochemistry

using Oceananigans.Architectures: architecture, on_architecture
using Oceananigans.Grids: AbstractGrid

import Oceananigans.Architectures: architecture
import Oceananigans.Biogeochemistry: update_tendencies!
import Oceananigans.Fields: set!
import Oceananigans.TimeSteppers: step_lagrangian_particles!, substep_lagrangian_particles!, update_lagrangian_particle_state!
import Oceananigans.OutputWriters: fetch_output
import Base: length, size, show, summary
import Adapt: adapt_structure

abstract type AbstractBiogeochemicalParticles end

struct BiogeochemicalParticles{N, B, A, F, D, T, I, S, X, Y, Z} <: AbstractBiogeochemicalParticles
      biogeochemistry :: B
            advection :: A
               fields :: F
          diagnostics :: D
          timestepper :: T
  field_interpolation :: I
         scalefactors :: S
                    x :: X # to maintain compatability with lagrangian particle advection from Oceananigans
                    y :: Y
                    z :: Z

    BiogeochemicalParticles(number, biogeochemistry::B, advection::A,
                                    fields::F, diagnostics::D, timestepper::T,
                                    field_interpolation::I, scalefactors::S,
                                    x::X, y::Y, z::Z) where {B, A, F, D, T, I, S, X, Y, Z} =
        new{number, B, A, F, D, T, I, S, X, Y, Z}(biogeochemistry, advection, fields, diagnostics, timestepper,
                                                  field_interpolation, scalefactors, x, y, z)
end

architecture(p::BiogeochemicalParticles) = architecture(p.x)

function required_particle_fields end
function required_tracers end
function coupled_tracers end

"""
    particle_diagnostics(biogeochemistry)

Names of the diagnostics that `biogeochemistry` can compute for each particle.
A biogeochemistry that provides a diagnostic `name` must also define the method
`biogeochemistry(Val(name), t, particle_field_values..., tracer_values...)`,
with the same arguments as its tendencies. Defaults to none.
"""
@inline particle_diagnostics(biogeochemistry) = ()

@inline required_particle_fields(p::BiogeochemicalParticles) = required_particle_fields(p.biogeochemistry)
@inline required_tracers(p::BiogeochemicalParticles) = required_tracers(p.biogeochemistry)
@inline coupled_tracers(p::BiogeochemicalParticles) = coupled_tracers(p.biogeochemistry)
@inline particle_diagnostics(p::BiogeochemicalParticles) = keys(p.diagnostics)

include("atomic_operations.jl")
include("advection.jl")
include("tracer_interpolation.jl")
include("tendencies.jl")
include("diagnostics.jl")
include("time_stepping.jl")
include("update_tracer_tendencies.jl")
include("set.jl")

"""
    BiogeochemicalParticles(number;
                            grid,
                            biogeochemistry,
                            advection = LagrangianAdvection(),
                            timestepper = ForwardEuler,
                            field_interpolation = NearestPoint(),
                            scalefactors = ones(number),
                            diagnostics = ())

Creates `number` particles with `biogeochemistry` on `grid`, advected by
`advection` which defaults to `LagrangianAdvection` (i.e. they comove with
the water). The biogeochemistry is stepped by `timestepper` and tracer fields
are interpolated by `field_interpolation`, which defaults to directly reading
the nearest center point and taking up/depositing in the same.

Particles can also have a `scalefactor` which scales their tracer interaction
(e.g. to mimic the particle representing multiple particles).

`diagnostics` selects intermediate quantities of the biogeochemistry to store
for each particle (in `particles.diagnostics`) and write with the particle output.
It can be `()` (the default: none are stored), `:all` (every one listed by
`particle_diagnostics(biogeochemistry)`), or a tuple of names from that list.
Diagnostics are evaluated from the same state as the tendencies of each step,
so they are the rates that produced the latest step; they are zero before the
first step.
"""
function BiogeochemicalParticles(number;
                                 grid::AbstractGrid{FT},
                                 biogeochemistry,
                                 advection = LagrangianAdvection(),
                                 timestepper = ForwardEuler,
                                 field_interpolation = NearestPoint(),
                                 scalefactors = ones(number),
                                 diagnostics = ()) where FT

    arch = architecture(grid)

    particle_fields = required_particle_fields(biogeochemistry)

    fields = NamedTuple{particle_fields}(ntuple(n->on_architecture(arch, zeros(FT, number)), Val(length(particle_fields))))

    diagnostic_names = validate_diagnostics(diagnostics, biogeochemistry, particle_fields)

    diagnostics = NamedTuple{diagnostic_names}(ntuple(n->on_architecture(arch, zeros(FT, number)), Val(length(diagnostic_names))))

    x = on_architecture(arch, zeros(FT, number))
    y = on_architecture(arch, zeros(FT, number))
    z = on_architecture(arch, zeros(FT, number))

    timestepper = timestepper(particle_fields, number, arch)

    scalefactors = on_architecture(arch, scalefactors)

    return BiogeochemicalParticles(number,
                                   biogeochemistry,
                                   advection,
                                   fields,
                                   diagnostics,
                                   timestepper,
                                   field_interpolation,
                                   scalefactors,
                                   x, y, z)
end

Adapt.adapt_structure(to, p::BiogeochemicalParticles{N}) where N =
    BiogeochemicalParticles(N, adapt(to, p.biogeochemistry),
                               nothing,
                               adapt(to, p.fields),
                               adapt(to, p.diagnostics),
                               nothing,
                               adapt(to, p.field_interpolation),
                               adapt(to, p.scalefactors),
                               adapt(to, p.x),
                               adapt(to, p.y),
                               adapt(to, p.z))

const BiogeochemistryWithParticles = Union{
    <:DiscreteBiogeochemistry{<:Any, <:Any, <:Any, <:AbstractBiogeochemicalParticles},
    <:ContinuousBiogeochemistry{<:Any, <:Any, <:Any, <:AbstractBiogeochemicalParticles}
}

const NonhydrostaticWithBiogeochemicalParticles = NonhydrostaticModel{
    <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any,
    <:Any, <:Any, <:Any, <:Any, <:Any, <:Any, <:Any,
    <:Any, <:Any, <:Any, <:Any, <:BiogeochemistryWithParticles
}

const HydrostaticWithBiogeochemicalParticles = HydrostaticFreeSurfaceModel{
    <:Any, <:Any, <:Any, <:Any, <:Any, <:Any,
    <:Any, <:Any, <:Any, <:Any, <:Any,
    <:BiogeochemistryWithParticles
}

const ModelWithBiogeochemicalParticles = Union{
    <:NonhydrostaticWithBiogeochemicalParticles,
    <:HydrostaticWithBiogeochemicalParticles
}

@inline step_lagrangian_particles!(::Nothing, model::ModelWithBiogeochemicalParticles, Δt) =
    step_lagrangian_particles!(model.biogeochemistry, model, Δt)

@inline step_lagrangian_particles!(bgc::BiogeochemistryWithParticles, model, Δt) =
    advect_particles!(bgc.particles.advection, bgc.particles, model, Δt)

# Time steppers advance particles stage by stage through `substep_lagrangian_particles!`, which does
# nothing when `model.particles` is `nothing`. Biogeochemical particles take one step per time step,
# at the first stage, as Oceananigans does for particles that extend only `step_lagrangian_particles!`.
@inline function substep_lagrangian_particles!(::Nothing, model::ModelWithBiogeochemicalParticles, Δt, stage)
    stage == 1 && step_lagrangian_particles!(model.biogeochemistry, model, Δt)
    return nothing
end

@inline update_lagrangian_particle_state!(::Nothing, model::ModelWithBiogeochemicalParticles) =
    update_lagrangian_particle_state!(model.biogeochemistry, model)

@inline function update_lagrangian_particle_state!(bgc::BiogeochemistryWithParticles, model)
    particles = bgc.particles
    Δt = model.clock.last_stage_Δt

    compute_particle_diagnostics!(particles, model)
    time_step_particle_fields!(particles.timestepper, particles, model, Δt)
    update_particle_state!(particles, model, Δt)

    return nothing
end

@inline update_particle_state!(particles, model, Δt) = nothing

size(particles::BiogeochemicalParticles) = (length(particles), )
length(::BiogeochemicalParticles{N}) where N = N

# todo, fix below
Base.summary(particles::BiogeochemicalParticles{N}) where N =
    string(N, " BiogeochemicalParticles with ", summary(particles.biogeochemistry))

function Base.show(io::IO, particles::BiogeochemicalParticles)
    properties = required_particle_fields(particles)
    tracers = coupled_tracers(particles)

    diagnostics = particle_diagnostics(particles)

    print(io, summary(particles), ":", "\n",
        "├── fields: ", properties, "\n")

    isempty(diagnostics) || print(io, "├── diagnostics: ", diagnostics, "\n")

    print(io, "└── coupled tracers: ", tracers, "\n")
end

# User may want to overload this to not output parameters over and over again
fetch_output(particles::BiogeochemicalParticles, model) =
    (; x = particles.x, y = particles.y, z = particles.z, particles.fields..., particles.diagnostics...)

end #module
