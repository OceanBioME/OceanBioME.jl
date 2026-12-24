"""
Light attenuation by chlorophyll as described by [Karleskind2011](@citet) (implemented as TwoBand) and [Morel1988](@citet) (as MultiBand).
"""
module Light

export TwoBandPhotosyntheticallyActiveRadiation, 
       PrescribedPhotosyntheticallyActiveRadiation, 
       MultiBandPhotosyntheticallyActiveRadiation,
       PrescribedAttenuationPAR,
       PARFromShortwave,
       SingleBandPhotosyntheticallyActiveRadiation,
       SubcolumnPAR,
       TabulatedChlorophyllAttenuation,
       EuphoticDepth

using Adapt

using KernelAbstractions, Oceananigans.Units
using Oceananigans.Architectures: device, architecture, on_architecture
using Oceananigans.Utils: launch!
using Oceananigans: Oceananigans, Center, Face, fields
using Oceananigans.Grids: node, znodes, znode, AbstractGrid
using Oceananigans.Fields: AbstractField, CenterField, ConstantField, Field, TracerFields, interior, location
using Oceananigans.BoundaryConditions: fill_halo_regions!, 
                                       ValueBoundaryCondition, 
                                       FieldBoundaryConditions, 
                                       regularize_field_boundary_conditions, 
                                       ContinuousBoundaryFunction,
                                       z_boundary_node,
                                       domain_boundary_indices,
                                       RightBoundary,
                                       getbc, 
                                       materialize_condition,
                                       regularize_boundary_condition

using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid, immersed_cell
using OceanBioME: chlorophyll

import Adapt: adapt_structure, adapt
import Base: show, summary

import Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields, update_biogeochemical_state!, required_biogeochemical_auxiliary_fields
import Oceananigans.BoundaryConditions: _fill_top_halo!

function PAR_field(grid, surface_PAR, parameters, discrete_form)
    boundary_condition_kwargs = surface_PAR isa Function ? (; parameters, discrete_form) : NamedTuple()

    boundary_conditions =
       regularize_field_boundary_conditions(
           FieldBoundaryConditions(top = ValueBoundaryCondition(surface_PAR; boundary_condition_kwargs...)), grid, :PAR)

    field = CenterField(grid; boundary_conditions)

    # wrap surface_PAR to make it work with the `getbc` interface
    surface_PAR = materialize_condition(surface_PAR, parameters, discrete_form, ())
    surface_PAR = regularize_boundary_condition(surface_PAR, grid, (Center(), Center(), Center()), 3, RightBoundary, nothing)

    return field, surface_PAR
end

include("abstract_light.jl")
include("2band.jl")
include("subcolumns.jl")
include("single_band.jl")
include("multi_band.jl")
include("prescribed.jl")
include("prescribed_attenuation.jl")

include("compute_euphotic_depth.jl")
include("euphotic_depth.jl")

include("PAR_from_shortwave.jl")

end
