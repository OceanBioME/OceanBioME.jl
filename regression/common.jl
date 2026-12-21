using Oceananigans
using Oceananigans.Architectures: on_architecture

# the references count levels down from the surface and Oceananigans counts k up from the bottom
bottom_up(values, column, Nz) = values[Nz:-1:1, column]

set_from_reference!(field, values, column) =
    set!(field, reshape(bottom_up(values, column, size(field, 3)), 1, 1, :))

"""
    reference_difference(field, values, column; threshold = 0, cells = :)

The largest absolute difference between `field` and the reference `values` in the `cells` (counted up from the
bottom) of `column`, and the largest relative difference where the magnitude of `values` exceeds `threshold`.
The relative difference is `Inf` if the absolute difference exceeds `threshold` in any other cell.
"""
function reference_difference(field, values, column; threshold = 0, cells = :)
    computed = on_architecture(CPU(), interior(field))[1, 1, :][cells]
    expected = bottom_up(values, column, size(field, 3))[cells]
    difference = abs.(computed .- expected)

    relative = @. ifelse(abs(expected) > threshold, difference / abs(expected), ifelse(difference > threshold, Inf, 0.0))

    return maximum(difference), maximum(relative)
end
