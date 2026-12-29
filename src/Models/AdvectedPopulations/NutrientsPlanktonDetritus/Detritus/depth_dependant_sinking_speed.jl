using Oceananigans.Grids: Face

"""
    DepthDependantSinkingSpeed(FT = Float64; minimum_speed = 50 / day,
                                             maximum_speed = 50 / day,
                                             length_scale = 5000,
                                             mixed_layer = 0,
                                             euphotic_depth = 0)

The sinking speed (m/s) of PISCES's large particles (NEMO 4.2, `p4zsink.F90:89-93`), for the `sinking_speeds` of a
[`DissolvedParticulate`](@ref): `minimum_speed` down to the deepest of the depths of the `mixed_layer` and the
`euphotic_depth`, `D`, and below it

    minimum_speed + max(0, maximum_speed - minimum_speed) × (z - D) / length_scale

at the depth `z` of the bottom face of each cell, so the speed is `maximum_speed` `length_scale` below `D` and goes on
increasing below that. NEMO's defaults (`wsbio2`, `wsbio2max`) make it constant.

Keyword Arguments
=================

- `minimum_speed`, `maximum_speed`: m/s (NEMO's `wsbio2` and `wsbio2max` per day)
- `length_scale`: m (NEMO's `wsbio2scale`)
- `mixed_layer`: a [`MixedLayerProperties`](@ref OceanBioME.MixedLayerProperties), or the mixed layer depth (m)
- `euphotic_depth`: an [`EuphoticDepth`](@ref OceanBioME.Light.EuphoticDepth), or the euphotic depth (m)
"""
struct DepthDependantSinkingSpeed{FT, M, E}
     minimum_speed :: FT # m/s
     maximum_speed :: FT # m/s
      length_scale :: FT # m
       mixed_layer :: M
    euphotic_depth :: E
end

DepthDependantSinkingSpeed(FT = Float64; minimum_speed = 50 / day, # m/s (wsbio2)
                                         maximum_speed = 50 / day, # m/s (wsbio2max)
                                         length_scale = 5000,      # m (wsbio2scale)
                                         mixed_layer = 0,          # m
                                         euphotic_depth = 0) =     # m
    DepthDependantSinkingSpeed(convert(FT, minimum_speed), convert(FT, maximum_speed), convert(FT, length_scale),
                               convert_parameter(FT, mixed_layer), convert_parameter(FT, euphotic_depth))

Adapt.@adapt_structure DepthDependantSinkingSpeed

OceanBioME.update_column_properties!(model, w::DepthDependantSinkingSpeed) =
    update_column_properties!(model, (w.mixed_layer, w.euphotic_depth))

@inline function (w::DepthDependantSinkingSpeed)(i, j, k, grid, bgc, fields, auxiliary_fields)
    depth = - znode(i, j, k, grid, Center(), Center(), Face())
    D = max(euphotic_depth(i, j, w.euphotic_depth), mixed_layer_depth(i, j, w.mixed_layer))

    return w.minimum_speed + max(0, w.maximum_speed - w.minimum_speed) * max(0, depth - D) / w.length_scale
end

Base.summary(w::DepthDependantSinkingSpeed) =
    string("DepthDependantSinkingSpeed from ", w.minimum_speed, " m/s, by ", w.maximum_speed - w.minimum_speed, " m/s per ", w.length_scale, " m")
