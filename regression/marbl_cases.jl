using NetCDF: ncread, ncgetatt
using Oceananigans
using Oceananigans.Architectures: on_architecture

const MARBL_REGRESSION_DATA = ENV["MARBL_REGRESSION_DATA"]

"""
    marbl_variable(case, name; file = "history")

The variable `name` from the MARBL standalone driver's `history` or `initial_conditions` file for
`case`, as a (level, column) array with levels counted down from the surface.
"""
function marbl_variable(case, name; file = "history")
    path = joinpath(MARBL_REGRESSION_DATA, "$case.$file.nc")
    scale_factor = something(ncgetatt(path, name, "scale_factor"), 1)

    return ncread(path, name) .* scale_factor
end

"""
    marbl_column_grid(arch, case, column)

A vertical grid holding the active levels of MARBL's `column` in `case`.
"""
function marbl_column_grid(arch, case, column)
    Nz = Int(marbl_variable(case, "active_level_cnt"; file = "initial_conditions")[column])
    level_bottoms = marbl_variable(case, "zw"; file = "initial_conditions") # m

    return RectilinearGrid(arch; size = Nz, z = vcat(-reverse(level_bottoms[1:Nz]), 0), topology = (Flat, Flat, Bounded))
end

# MARBL counts levels down from the surface and Oceananigans counts k up from the bottom
bottom_up(values, column, Nz) = values[Nz:-1:1, column]

set_from_marbl!(field, values, column) =
    set!(field, reshape(bottom_up(values, column, size(field, 3)), 1, 1, :))

"""
    marbl_difference(field, values, column)

The largest absolute and relative difference between `field` and MARBL's `values` in `column`.
"""
function marbl_difference(field, values, column)
    computed = on_architecture(CPU(), interior(field))[1, 1, :]
    expected = bottom_up(values, column, length(computed))
    difference = abs.(computed .- expected)

    return maximum(difference), maximum(difference ./ abs.(expected))
end
