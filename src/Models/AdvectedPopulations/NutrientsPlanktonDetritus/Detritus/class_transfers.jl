# a parameter which is a number, a field, or a function called as `f(i, j, k, grid, bgc, fields, auxiliary_fields)`
@inline local_value(x::Number, i, j, k, grid, bgc, fields, auxiliary_fields) = x
@inline local_value(x::AbstractArray, i, j, k, grid, bgc, fields, auxiliary_fields) = @inbounds x[i, j, k]
@inline local_value(x, i, j, k, grid, bgc, fields, auxiliary_fields) = x(i, j, k, grid, bgc, fields, auxiliary_fields)

convert_parameter(FT, x::Number) = convert(FT, x)
convert_parameter(FT, x::Tuple) = map(xₙ -> convert_parameter(FT, xₙ), x)
convert_parameter(FT, x) = x

# the parameter of the `n`th class, from one for each class or one for all
@inline class_parameter(x::Tuple, n) = @inbounds x[n]
@inline class_parameter(x, n) = x

# a transfer of mass from the detritus class `S` to the class `D`
abstract type ClassTransfer{S, D} end

"""
    AggregationTerm(FT = Float64; source, partner, destination, shear_coefficient = 0, constant_coefficient = 0)

A bilinear aggregation term for [`ClassTransfers`](@ref): the detritus class `source` collides with the class
`partner` and becomes the class `destination` at

    (a γ + b) Cₛ Cₚ,

where `γ` is the shear of the `ClassTransfers`, `a` the `shear_coefficient`, `b` the `constant_coefficient`, and `Cₛ`
and `Cₚ` the concentrations of `source` and `partner`, which may be the same class.

Keyword Arguments
=================

- `source`, `partner`, `destination`: (required) the names of the classes
- `shear_coefficient`: the coefficient of the shear (m³/mmol/s per unit shear)
- `constant_coefficient`: the coefficient which does not depend on the shear, for instance of differential settling
  or Brownian motion (m³/mmol/s)
"""
struct AggregationTerm{S, D, P, FT} <: ClassTransfer{S, D}
       shear_coefficient :: FT # m³/mmol/s
    constant_coefficient :: FT # m³/mmol/s
end

AggregationTerm(FT = Float64; source, partner, destination, shear_coefficient = 0, constant_coefficient = 0) =
    AggregationTerm{source, destination, partner, FT}(convert(FT, shear_coefficient), convert(FT, constant_coefficient))

"""
    Fragmentation(FT = Float64; source, destination, rate)

A linear transfer for [`ClassTransfers`](@ref): the detritus class `source` becomes the class `destination` at `rate`
times the concentration of `source`. `rate` (1/s) is a number, a field, or a function called as
`rate(i, j, k, grid, bgc, fields, auxiliary_fields)`.
"""
struct Fragmentation{S, D, R} <: ClassTransfer{S, D}
    rate :: R # 1/s
end

Fragmentation(FT = Float64; source, destination, rate) =
    Fragmentation{source, destination, typeof(convert_parameter(FT, rate))}(convert_parameter(FT, rate))

"""
    ClassTransfers(terms...; shear = 1)

The transfers between the classes of a [`DissolvedParticulate`](@ref) detritus by `terms`, each an
[`AggregationTerm`](@ref) or a [`Fragmentation`](@ref). Each moves mass from one class to another, so the total of the
classes is unchanged.

`shear`, which the `AggregationTerm`s are proportional to, is a number, a field, or a function called as
`γ(i, j, k, grid, bgc, fields, auxiliary_fields)`.

Example
=======

The aggregation of small into large particulate organic carbon in PISCES (NEMO 4.2, `p4zagg.F90`), whose
coefficients are in (mol C/L)⁻¹ day⁻¹, for classes in mmol C/m³ (1 mol C/L = 10⁶ mmol C/m³), with the shear of the
mixed layer everywhere, and the large particles shrinking into small ones (`p4zpoc.F90`) at `solgoc` times the
remineralisation rate of the particles in the mixed layer, `xremip` = 0.035 day⁻¹, at 0 °C:

```jldoctest
julia> using OceanBioME, Oceananigans.Units

julia> c = 1e-6 / day; # (mol C/L)⁻¹ day⁻¹ to (mmol C/m³)⁻¹ s⁻¹

julia> ClassTransfers(AggregationTerm(source = :POC, partner = :POC, destination = :GOC, shear_coefficient = 12.5c, constant_coefficient = 8.63c),
                      AggregationTerm(source = :POC, partner = :GOC, destination = :GOC, shear_coefficient = 169.7c, constant_coefficient = 132.8c),
                      Fragmentation(source = :GOC, destination = :POC, rate = 0.04 / 2.56 / (1 - 50^(-0.04)) * 0.035 / day))
ClassTransfers with shear 1
├── POC + POC → GOC: (1.4467592592592592e-10 γ + 9.988425925925927e-11) POC POC
├── POC + GOC → GOC: (1.9641203703703704e-9 γ + 1.5370370370370371e-9) POC GOC
└── GOC → POC: 4.3696769719030863e-8 GOC
```
"""
struct ClassTransfers{T, G}
    terms :: T
    shear :: G
end

ClassTransfers(terms::ClassTransfer...; shear = 1) = ClassTransfers(terms, shear)

Adapt.adapt_structure(to, transfers::ClassTransfers) = ClassTransfers(adapt(to, transfers.terms), adapt(to, transfers.shear))

Adapt.adapt_structure(to, fragmentation::Fragmentation{S, D}) where {S, D} =
    Fragmentation{S, D, typeof(adapt(to, fragmentation.rate))}(adapt(to, fragmentation.rate))

# the rate (1/s) at which each unit of `S` becomes `D`
@inline specific_transfer_rate(term::AggregationTerm{<:Any, <:Any, P}, γ, i, j, k, grid, bgc, fields, auxiliary_fields) where P =
    (term.shear_coefficient * γ + term.constant_coefficient) * @inbounds(fields[P][i, j, k])

@inline specific_transfer_rate(term::Fragmentation, γ, i, j, k, grid, bgc, fields, auxiliary_fields) =
    local_value(term.rate, i, j, k, grid, bgc, fields, auxiliary_fields)

# the gain of class `name` from `term`, which is negative where `name` is its source
@inline net_transfer(term, ::Val, γ, i, j, k, grid, bgc, fields, auxiliary_fields) = 0

@inline net_transfer(term::ClassTransfer{S}, ::Val{S}, γ, i, j, k, grid, bgc, fields, auxiliary_fields) where S =
    - specific_transfer_rate(term, γ, i, j, k, grid, bgc, fields, auxiliary_fields) * @inbounds(fields[S][i, j, k])

@inline net_transfer(term::ClassTransfer{S, D}, ::Val{D}, γ, i, j, k, grid, bgc, fields, auxiliary_fields) where {S, D} =
    specific_transfer_rate(term, γ, i, j, k, grid, bgc, fields, auxiliary_fields) * @inbounds(fields[S][i, j, k])

@inline function net_transfer(i, j, k, grid, transfers::ClassTransfers, val_name, bgc, fields, auxiliary_fields)
    γ = local_value(transfers.shear, i, j, k, grid, bgc, fields, auxiliary_fields)

    return sum(map(term -> net_transfer(term, val_name, γ, i, j, k, grid, bgc, fields, auxiliary_fields), transfers.terms))
end

@inline pair_transfer_rate(term, source, destination, γ, i, j, k, grid, bgc, fields, auxiliary_fields) = 0

@inline pair_transfer_rate(term::ClassTransfer{S, D}, ::Val{S}, ::Val{D}, γ, i, j, k, grid, bgc, fields, auxiliary_fields) where {S, D} =
    specific_transfer_rate(term, γ, i, j, k, grid, bgc, fields, auxiliary_fields)

@inline pair_transfer_rate(i, j, k, grid, ::Nothing, source, destination, bgc, fields, auxiliary_fields) = 0

@inline function pair_transfer_rate(i, j, k, grid, transfers::ClassTransfers, source, destination, bgc, fields, auxiliary_fields)
    γ = local_value(transfers.shear, i, j, k, grid, bgc, fields, auxiliary_fields)

    return sum(map(term -> pair_transfer_rate(term, source, destination, γ, i, j, k, grid, bgc, fields, auxiliary_fields),
                   transfers.terms))
end

"""
    class_transfer_rate(i, j, k, grid, detritus, source::Val, destination::Val, bgc, fields, auxiliary_fields)

Return the rate (1/s) at which each unit of the class `source` of `detritus` becomes the class `destination` in cell
`(i, j, k)` by its [`ClassTransfers`](@ref), so that the flux is this times the concentration of `source`.
"""
@inline class_transfer_rate(i, j, k, grid, detritus, source, destination, bgc, fields, auxiliary_fields) =
    pair_transfer_rate(i, j, k, grid, detritus.class_transfers, source, destination, bgc, fields, auxiliary_fields)

function Base.show(io::IO, transfers::ClassTransfers)
    print(io, "ClassTransfers with shear ", transfers.shear isa Number ? transfers.shear : summary(transfers.shear))

    for (n, term) in enumerate(transfers.terms)
        print(io, "\n", n == length(transfers.terms) ? "└── " : "├── ", term)
    end

    return nothing
end

Base.show(io::IO, term::AggregationTerm{S, D, P}) where {S, D, P} =
    print(io, "$S + $P → $D: ($(term.shear_coefficient) γ + $(term.constant_coefficient)) $S $P")

Base.show(io::IO, fragmentation::Fragmentation{S, D}) where {S, D} =
    print(io, "$S → $D: ", fragmentation.rate isa Number ? fragmentation.rate : summary(fragmentation.rate), " $S")
