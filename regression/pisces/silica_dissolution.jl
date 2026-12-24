using OceanBioME: SilicaDissolution
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: silica_dissolution, silica_dissolution_factor
using Oceananigans.Grids: znode
using Oceananigans.Operators: Δzᶜᶜᶜ

"""
    pisces_silica_dissolution(grid, case, column; mixed_layer, euphotic_depth)

A `SilicaDissolution` with the dissolution rates and labile fraction NEMO ran `case` with (p4zrem.F90:201-230), NEMO's
silicate at saturation `M_sio3eq` of `column` and its `rtrn`, and the `mixed_layer` and `euphotic_depth` given.
"""
function pisces_silica_dissolution(grid, case, column; mixed_layer, euphotic_depth)
    parameter(name) = pisces_namelist_parameter(case, name)
    rtrn = pisces_attribute(case, "rtrn")

    equilibrium_silicate = CenterField(grid)
    set_from_reference!(equilibrium_silicate, 1e6 .* pisces_variable(case, "M_sio3eq"), column)

    return SilicaDissolution(grid; labile_rate = parameter("xsiremlab") / day,
                                   refractory_rate = parameter("xsirem") / day,
                                   labile_fraction = parameter("xsilab"),
                                   equilibrium_silicate, mixed_layer, euphotic_depth,
                                   minimum_undersaturation = rtrn,
                                   concentration_regularisation = 1e6 * rtrn)
end

@inline biogenic_silica_dissolution(i, j, k, grid, bgc, fields) = silica_dissolution(i, j, k, grid, bgc.detritus, bgc, fields, fields)

# the ratio of the labile to the refractory biogenic silica at the bottom of cell `k`, NEMO's `zfacsib`, from the
# labile fraction at its middle which the dissolution rate is of
@inline function bottom_labile_ratio(i, j, k, grid, bgc, fields)
    d = bgc.detritus.silica_dissolution
    ν = silica_dissolution_factor(i, j, k, grid, d, bgc, fields, fields)

    f = (d.rate[i, j, k] / ν - d.refractory_rate) / (d.labile_rate - d.refractory_rate)
    w = -@inbounds(bgc.detritus.sinking.sinking_speeds.GOC.w[i, j, k])
    half_cell = exp(-(d.labile_rate - d.refractory_rate) * ν * Δzᶜᶜᶜ(i, j, k, grid) / (2 * w))

    D = max(OceanBioME.mixed_layer_depth(i, j, d.mixed_layer), OceanBioME.Light.euphotic_depth(i, j, d.euphotic_depth))
    below = -znode(i, j, k, grid, Center(), Center(), Center()) >= D

    return f / (1 - f) * ifelse(below, half_cell, one(half_cell))
end

"""
    silica_dissolution_regression(arch, case; tolerance = 1e-12, plankton_tolerance = 1e-11)

Compare the silicon of `phytoplankton_growth`'s model, whose detritus's biogenic silica dissolves by a
[`pisces_silica_dissolution`](@ref) sharing the plankton's mixed layer and euphotic depth, with NEMO's in every column of `case`: the dissolution of the biogenic silica
into silicate against `T_rem_zosil__GSi` and `T_rem_zosil__Si`, the ratio of labile to refractory biogenic silica at
the bottom of each cell, from the labile fraction the dissolution is of, against `F_rem_zfacsib`, and the tendencies of
the silicate and the biogenic silica against NEMO's `Jbio_Si` and `Jbio_GSi`, which also hold the plankton's uptake,
losses and grazing (`phytoplankton_growth`, `phytoplankton_losses` and `zooplankton`), held to `plankton_tolerance`.
NEMO's silicate at saturation `M_sio3eq` is prescribed, since NEMO computes it from its in-situ temperature where the
dissolution reads its model temperature. The relative difference is only measured where NEMO's value exceeds 1e-9 of
its largest magnitude in the column, and elsewhere the absolute difference is held to that. Returns one row per quantity
with the largest absolute and relative differences.
"""
function silica_dissolution_regression(arch, case; tolerance = 1e-12, plankton_tolerance = 1e-11)
    quantities = ("T_rem_zosil__GSi", "T_rem_zosil__Si", "F_rem_zfacsib", "Jbio_Si", "Jbio_GSi")
    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)
    record!(quantity, field, values, column) =
        differences[quantity] = max.(differences[quantity],
                                     reference_difference(field, values, column; threshold = 1e-9 * maximum(abs, values[:, column])))

    for column in eachindex(pisces_variable(case, "gphit"))
        model = pisces_phytoplankton_model(arch, case, column)
        grid = model.grid
        bgc = model.biogeochemistry.underlying_biogeochemistry
        fields = merge(model.tracers, model.auxiliary_fields)

        dissolution = Field(KernelFunctionOperation{Center, Center, Center}(biogenic_silica_dissolution, grid, bgc, fields))
        compute!(dissolution)

        record!("T_rem_zosil__Si", dissolution, pisces_tendency(case, "Si"; term = "T_rem_zosil"), column)
        record!("T_rem_zosil__GSi", Field(-dissolution), pisces_tendency(case, "GSi"; term = "T_rem_zosil"), column)

        ratio = Field(KernelFunctionOperation{Center, Center, Center}(bottom_labile_ratio, grid, bgc, fields))
        compute!(ratio)
        record!("F_rem_zfacsib", ratio, pisces_variable(case, "F_rem_zfacsib"), column)

        record!("Jbio_Si", model.timestepper.Gⁿ.Si, pisces_tendency(case, "Si"; term = "Jbio_"), column)
        record!("Jbio_GSi", model.timestepper.Gⁿ.PSi, pisces_tendency(case, "GSi"; term = "Jbio_"), column)
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2],
               tolerance = startswith(quantity, "Jbio") ? plankton_tolerance : tolerance) for quantity in quantities]
end
