"""
    CarbonateSystem(replicates = 1; alkalinity_includes_phosphate = true)

The inorganic carbon component for the `inorganic_carbon` slot of a
[`NutrientsPlanktonDetritus`](@ref) model. It adds dissolved inorganic carbon (`DIC`) and alkalinity
(`Alk`) tracers whose evolution is driven by primary production, remineralisation of organic waste,
and calcium carbonate production/dissolution (implicit calcium carbonate: calcium carbonate is not tracked as its own tracer).

Passing `replicates > 1` adds `replicates` independent copies of the carbonate tracers
(`DIC1`, `Alk1`, `DIC2`, …), which is useful for ensemble or perturbation experiments; each replicate
evolves with the same tendency as the base `DIC`/`Alk`.

Keyword Arguments
=================

- `alkalinity_includes_phosphate`: whether the alkalinity changes with the phosphate which the plankton take up
  and release with nitrogen, at their phosphate to nitrogen ratio. Without it the alkalinity falls by one for
  each nitrate produced and rises by one for each ammonium, as in MARBL
"""
struct CarbonateSystem{N} <: AbstractInorganicCarbon{N}
    alkalinity_includes_phosphate :: Bool
end

CarbonateSystem(replicates = 1; alkalinity_includes_phosphate = true) = CarbonateSystem{replicates}(alkalinity_includes_phosphate)

required_biogeochemical_auxiliary_fields(::CarbonateSystem) = tuple()

function Base.show(io::IO, c::CarbonateSystem{N}) where N
    msg = "CarbonateSystem $(required_biogeochemical_tracers(c))"

    if N>1
         msg *= "\n└── Realisations: $N"
    end

    print(io, msg)

    return nothing
end
