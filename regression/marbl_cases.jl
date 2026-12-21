using NCDatasets: NCDataset
using Oceananigans
using Oceananigans.Architectures: on_architecture

using DataDeps

# SHA256 of each file in https://doi.org/10.5281/zenodo.25390011
const MARBL_REGRESSION_FILES = [
    "cesm2.1.history.nc" => "b3108357a3e65328532d5ae49f59978a5b2962b0b82d1a712819be99165eda22",
    "cesm2.1.initial_conditions.nc" => "0fa0ba193aaa82963181b4cbbce05885d826f1143fe76aacc8a4b69d67683411",
    "cesm2.1.settings" => "776f231c7cce72c13c3cdd81f7fcf3d897a2521e22d4dcd8c34cc5e0017cf807",
    "cesm2.1+cocco.history.nc" => "4888a93480c5923c6da26b431dc12a71cbb14d6d5d204d07e7cfb8d52af17a5f",
    "cesm2.1+cocco.initial_conditions.nc" => "df06ed1c8e973d7e727a0598769bab1ed4ac7662bc51a8103500826d57eb7566",
    "cesm2.1+cocco.settings" => "723487c9a98c75d5c0d112f55be9eebb99dd106376361d4ac4f24b70007a54ac",
    "general2.history.nc" => "dad21871962c2bda51fe13de7ad02d15ad0ce0a1099354447805c00404bb6edf",
    "general2.initial_conditions.nc" => "5c320408ec7b31dbf7ad2b75c940b1f15fe9a8ddfe719c3897f4cd9e0bfd0523",
    "general2.settings" => "6889d84b336cf60bf0e98a04617c8482b65eaf61b913b637a9c8537054478e02",
    "general5.history.nc" => "460185ef11ddc1829456ef074fa1a3eef915c9ec635ed22a18bb3541759bd28f",
    "general5.initial_conditions.nc" => "b2ba1ac3e3e8f86f545cde686fd31bd51fbee997725e5a39dca77ddb494ea7f3",
    "general5.settings" => "5ec80d6d567dff10e59e543c8e2a9523256abfd6151bcba3b66db66f0248a93d",
]

marbl_regression_url(file) = "https://zenodo.org/api/records/25390011/files/$(replace(file, "+" => "%2B"))/content"

haskey(DataDeps.registry, "marbl_regression") ||
    register(DataDep("marbl_regression",
                     "MARBL standalone driver output (https://doi.org/10.5281/zenodo.25390011) for the regression against Fortran",
                     marbl_regression_url.(first.(MARBL_REGRESSION_FILES)),
                     last.(MARBL_REGRESSION_FILES)))

"""
    marbl_variable(case, name; file = "history")

The variable `name` from the MARBL standalone driver's `history` or `initial_conditions` file for
`case`, as a (level, column) array with levels counted down from the surface and `NaN` below
the sea floor.
"""
marbl_variable(case, name; file = "history") =
    NCDataset(dataset -> coalesce.(Array(dataset[name]), NaN), joinpath(datadep"marbl_regression", "$case.$file.nc"))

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
    marbl_difference(field, values, column; threshold = 0, cells = :)

The largest absolute difference between `field` and MARBL's `values` in the `cells` (counted up from the
bottom) of `column`, and the largest relative difference where the magnitude of `values` exceeds `threshold`.
The relative difference is `Inf` if the absolute difference exceeds `threshold` in any other cell.
"""
function marbl_difference(field, values, column; threshold = 0, cells = :)
    computed = on_architecture(CPU(), interior(field))[1, 1, :][cells]
    expected = bottom_up(values, column, size(field, 3))[cells]
    difference = abs.(computed .- expected)

    relative = @. ifelse(abs(expected) > threshold, difference / abs(expected), ifelse(difference > threshold, Inf, 0.0))

    return maximum(difference), maximum(relative)
end
