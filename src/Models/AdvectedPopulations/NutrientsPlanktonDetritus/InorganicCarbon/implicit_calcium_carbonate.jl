"""
    CarbonateSystem(replicates = 1; nitrogen_only_alkalinity = false)

The inorganic carbon component for the `inorganic_carbon` slot of a
[`NutrientsPlanktonDetritus`](@ref) model. It adds dissolved inorganic carbon (`DIC`) and alkalinity
(`Alk`) tracers whose evolution is driven by primary production, remineralisation of organic waste,
and calcium carbonate production/dissolution (implicit calcium carbonate: calcium carbonate is not tracked as its own tracer).

Passing `replicates > 1` adds `replicates` independent copies of the carbonate tracers
(`DIC1`, `Alk1`, `DIC2`, …), which is useful for ensemble or perturbation experiments; each replicate
evolves with the same tendency as the base `DIC`/`Alk`.

Keyword Arguments
=================

- `nitrogen_only_alkalinity`: whether the alkalinity falls by one for each nitrate produced and rises by one for
  each ammonium, as in MARBL. Otherwise it also changes with the phosphate which the plankton take up and release
  with nitrogen, at their phosphate to nitrogen ratio
"""
struct CarbonateSystem{N} <: AbstractInorganicCarbon{N}
    nitrogen_only_alkalinity :: Bool
end

CarbonateSystem(replicates = 1; nitrogen_only_alkalinity = false) = CarbonateSystem{replicates}(nitrogen_only_alkalinity)

required_biogeochemical_auxiliary_fields(::CarbonateSystem) = tuple()

function Base.show(io::IO, c::CarbonateSystem{N}) where N
    msg = "CarbonateSystem $(required_biogeochemical_tracers(c))"

    if N>1
         msg *= "\n└── Realisations: $N"
    end

    print(io, msg)

    return nothing
end
