using OceanBioME: ImplicitSinking, compute_implicit_sinking!

import OceanBioME: implicit_sinking_production

"""
    ImplicitCalciumCarbonate(grid;
                             replicates = 1,
                             particulate_fraction = 0.67,
                             dissolution_lengths = (soft_CaCO₃ = 500, hard_CaCO₃ = 40000),
                             production_partitioning = (soft_CaCO₃ = 0.98, hard_CaCO₃ = 0.02),
                             hard_organic_carbon_ratio = 0.01 * 100.09 / 12.01,
                             open_bottom = true,
                             store_flux = false,
                             nitrogen_only_alkalinity = false)

The inorganic carbon component for the `inorganic_carbon` slot of a [`NutrientsPlanktonDetritus`](@ref) model
whose calcium carbonate sinks implicitly (see [`ImplicitSinking`](@ref)), alongside dissolved inorganic
carbon (`DIC`) and alkalinity (`Alk`). There is no calcium carbonate tracer.

The fraction `particulate_fraction` of the calcium carbonate the plankton release (for
`ImplicitProductivity`, the rain ratio × primary production) is sunk down each column and dissolves
over `dissolution_lengths`, returning `DIC` and `2×` that to `Alk`. The rest dissolves where it is released.
The default is 1 - MARBL's `f_graze_CaCO3_remin` (0.33), which MARBL applies only to the calcium carbonate of
grazed phytoplankton. With `particulate_fraction = nothing` the plankton split what they release: their
particulate calcium carbonate production sinks and their biological dissolution dissolves where it is released,
which for [`ManyPhytoZoo`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.ManyPhytoZoo) is MARBL's split.

Like MARBL's hard particulate organic carbon, the sinking calcium carbonate carries organic matter with it:
`hard_organic_carbon_ratio` (mol C / mol CaCO₃, default MARBL's `parm_hPOC_CaCO3_ratio` of 0.01 g C / g CaCO₃)
times the calcium carbonate flux through every face (of all the classes), converted to the plankton's units with
its `carbon_ratio`. Its production is taken out of the particulate production of `DissolvedParticulate`
detritus (in proportion to its `particulate_waste_partitioning`) and it remineralises with the calcium
carbonate's dissolution like that detritus, so it needs no tracer. That particulate production is negative where
the plankton's solid waste is less than the hard organic production. With an open bottom its floor flux (the
ratio times the calcium carbonate floor flux) leaves the domain, and a sediment adds it to the floor fluxes of that
detritus' particulate classes, whether they sink implicitly or as tracers. With an implicitly sinking
[`MultiElementRefractoryDissolvedParticulate`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels.MultiElementRefractoryDissolvedParticulate) the hard organic matter is part of its `POC` class, which needs
`store_flux = true`. With any other detritus there is no hard organic matter.

The production is split between the classes of `production_partitioning`, which sink independently with the
`dissolution_lengths` of the same names. The defaults are MARBL's `parm_CaCO3_diss` (500 m), with the fraction
`parm_CaCO3_gamma` (0.02) of the production in a hard class which dissolves over 40 000 m.

With `open_bottom = true` the calcium carbonate reaching the floor leaves the domain, and its flux (the sum of
the `sinking.floor_flux` of the classes) is left for a sediment; otherwise it dissolves in the floor cell.
`store_flux = true` also stores the flux through each cell's bottom face (`sinking.flux`).

The production does not depend on the carbonate tracers, so the sinking is solved once and serves every
replicate: passing `replicates > 1` adds `replicates` copies of the carbonate tracers (`DIC1`, `Alk1`, `DIC2`, …)
which evolve with the same tendency as the base `DIC`/`Alk`, and differ only through what a sediment does with
the floor flux.

Keyword Arguments
=================

- `replicates`: the number of copies of the carbonate tracers
- `particulate_fraction`: the fraction of the released calcium carbonate which sinks, or `nothing` for the
  plankton's own split
- `dissolution_lengths`: a `NamedTuple` of the dissolution length of each class (m), numbers or functions of
  `(i, j, k, grid, clock, fields)`
- `production_partitioning`: a `NamedTuple` with the same names of the fraction of the sinking calcium
  carbonate produced in each class, which must sum to 1
- `hard_organic_carbon_ratio`: the organic carbon carried per calcium carbonate (mol C / mol CaCO₃)
- `open_bottom`: whether calcium carbonate can sink out of the bottom of the domain
- `store_flux`: whether the sinking flux through the bottom face of every cell is stored
- `nitrogen_only_alkalinity`: whether the alkalinity changes by exactly one for each nitrate or ammonium transformed,
  as in MARBL, rather than also with the phosphate which the plankton take up and release with nitrogen
"""
struct ImplicitCalciumCarbonate{N, FT, PP, SK, PF} <: AbstractInorganicCarbon{N}
         particulate_fraction :: PF # –
      production_partitioning :: PP # –
    hard_organic_carbon_ratio :: FT # mol C / mol CaCO₃
                      sinking :: SK
     nitrogen_only_alkalinity :: Bool

    ImplicitCalciumCarbonate{N}(particulate_fraction::PF, production_partitioning::PP,
                                hard_organic_carbon_ratio::FT, sinking::SK, nitrogen_only_alkalinity) where {N, FT, PP, SK, PF} =
        new{N, FT, PP, SK, PF}(particulate_fraction, production_partitioning, hard_organic_carbon_ratio, sinking, nitrogen_only_alkalinity)
end

function ImplicitCalciumCarbonate(grid::AbstractGrid{FT};
                                  replicates = 1,
                                  particulate_fraction = 0.67,
                                  dissolution_lengths = (soft_CaCO₃ = 500, hard_CaCO₃ = 40000), # m
                                  production_partitioning = (soft_CaCO₃ = 0.98, hard_CaCO₃ = 0.02),
                                  hard_organic_carbon_ratio = 0.01 * 100.09 / 12.01, # mol C / mol CaCO₃
                                  open_bottom = true,
                                  store_flux = false,
                                  nitrogen_only_alkalinity = false) where FT

    sum(production_partitioning) ≈ 1 ||
        throw(ArgumentError("the `production_partitioning` sums to $(sum(production_partitioning)), not 1, " *
                            "so calcium carbonate would not be conserved"))

    production_partitioning = NamedTuple{keys(production_partitioning)}(convert.(FT, values(production_partitioning)))

    sinking = ImplicitSinking(grid, dissolution_lengths; open_bottom, store_flux)

    return ImplicitCalciumCarbonate{replicates}(isnothing(particulate_fraction) ? nothing : convert(FT, particulate_fraction),
                                                production_partitioning,
                                                convert(FT, hard_organic_carbon_ratio),
                                                sinking,
                                                nitrogen_only_alkalinity)
end

const NPD_ICC{FT} = NPD{FT, <:Any, <:Any, <:Any, <:ImplicitCalciumCarbonate}

const DICAlkCarbonates{N} = Union{CarbonateSystem{N}, ImplicitCalciumCarbonate{N}}

required_biogeochemical_tracers(::DICAlkCarbonates{1}) = (:DIC, :Alk)
required_biogeochemical_tracers(::DICAlkCarbonates{N}) where N = (map(n->Symbol(:DIC, n), 1:N)..., map(n->Symbol(:Alk, n), 1:N)...)
required_biogeochemical_auxiliary_fields(::ImplicitCalciumCarbonate) = tuple()

@inline released_calcium_carbonate(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) =
    particulate_calcium_carbonate_production(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) +
    biological_calcium_carbonate_dissolution(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

@inline sinking_calcium_carbonate_production(i, j, k, grid, ic::ImplicitCalciumCarbonate, bgc, fields, auxiliary_fields) =
    ic.particulate_fraction * released_calcium_carbonate(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

const PlanktonSplitCalciumCarbonate = ImplicitCalciumCarbonate{<:Any, <:Any, <:Any, <:Any, Nothing}

@inline sinking_calcium_carbonate_production(i, j, k, grid, ::PlanktonSplitCalciumCarbonate, bgc, fields, auxiliary_fields) =
    particulate_calcium_carbonate_production(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

@inline implicit_sinking_production(i, j, k, grid, ic::ImplicitCalciumCarbonate, bgc, fields, auxiliary_fields, ::Val{name}) where name =
    getproperty(ic.production_partitioning, name) *
    sinking_calcium_carbonate_production(i, j, k, grid, ic, bgc, fields, auxiliary_fields)

# the dissolution of all the classes, which includes what is formed in the cell and dissolves there
@inline sinking_calcium_carbonate_dissolution(i, j, k, remineralisation::Tuple{Any}) =
    @inbounds first(remineralisation)[i, j, k]

@inline sinking_calcium_carbonate_dissolution(i, j, k, remineralisation::Tuple) =
    @inbounds first(remineralisation)[i, j, k] + sinking_calcium_carbonate_dissolution(i, j, k, Base.tail(remineralisation))

@inline net_calcium_carbonate_production(i, j, k, grid, bgc::NPD_ICC, fields, auxiliary_fields) =
    biological_calcium_carbonate_precipitation(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    (1 - bgc.inorganic_carbon.particulate_fraction) * released_calcium_carbonate(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    sinking_calcium_carbonate_dissolution(i, j, k, values(bgc.inorganic_carbon.sinking.remineralisation))

@inline net_calcium_carbonate_production(i, j, k, grid, bgc::NPD{<:Any, <:Any, <:Any, <:Any, <:PlanktonSplitCalciumCarbonate}, fields, auxiliary_fields) =
    biological_calcium_carbonate_precipitation(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    biological_calcium_carbonate_dissolution(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields) -
    sinking_calcium_carbonate_dissolution(i, j, k, values(bgc.inorganic_carbon.sinking.remineralisation))

# in the plankton's units (e.g. mol P) / mol CaCO₃
@inline hard_organic_ratio(i, j, k, grid, ic::ImplicitCalciumCarbonate, bgc, fields) =
    ic.hard_organic_carbon_ratio / carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields)

@inline hard_organic_production(i, j, k, grid, ic::ImplicitCalciumCarbonate, bgc::NPD, fields, auxiliary_fields) =
    hard_organic_ratio(i, j, k, grid, ic, bgc, fields) *
    sinking_calcium_carbonate_production(i, j, k, grid, ic, bgc, fields, auxiliary_fields)

@inline hard_organic_remineralisation(i, j, k, grid, ic::ImplicitCalciumCarbonate, bgc::NPD, fields, auxiliary_fields) =
    hard_organic_ratio(i, j, k, grid, ic, bgc, fields) *
    sinking_calcium_carbonate_dissolution(i, j, k, values(ic.sinking.remineralisation))

@inline hard_organic_carbon_flux_into(i, j, k, grid, ic::ImplicitCalciumCarbonate, ::NPD) =
    ic.hard_organic_carbon_ratio * sinking_flux_into(i, j, k, ic.sinking.flux)

update_biogeochemical_state!(model, ic::ImplicitCalciumCarbonate, npd::NPD) =
    compute_implicit_sinking!(model, ic.sinking, ic, npd)

implicit_floor_fluxes(ic::ImplicitCalciumCarbonate, bgc::NPD) = ic.sinking.floor_flux

const FluxStoringImplicitCalciumCarbonate = ImplicitCalciumCarbonate{<:Any, <:Any, <:Any, <:ImplicitSinking{<:Any, <:Any, <:Any, <:Any, <:NamedTuple}}

stores_sinking_flux(::FluxStoringImplicitCalciumCarbonate) = true
sinks_implicitly(::ImplicitCalciumCarbonate) = true

# ng cm⁻² s⁻¹: the calcium carbonate of every class and the hard organic matter it carries
@inline sinking_particle_mass_flux(i, j, k, grid, ic::FluxStoringImplicitCalciumCarbonate, bgc::NPD{FT}) where FT =
    sinking_flux_into(i, j, k, ic.sinking.flux) * convert(FT, nmol_per_cm²_per_mmol_per_m²) *
    (convert(FT, calcium_carbonate_molar_mass) +
     hard_organic_carbon_ratio(ic, bgc.detritus) * convert(FT, organic_matter_mass_per_carbon))

# with `replicates > 1` the tracers `DIC1`, `Alk1`, `DIC2`, … each have the tendency of `DIC` or `Alk`
@inline @generated function component_tendency(i, j, k, grid, ::DICAlkCarbonates{N}, ::Val{name},
                                               bgc::NPD{FT}, clock, fields, auxiliary_fields) where {N, name, FT}
    N > 1 || return :(zero($FT))

    for n in 1:N
        name == Symbol(:DIC, n) && return :($(Expr(:meta, :inline)); bgc(i, j, k, grid, Val(:DIC), clock, fields, auxiliary_fields))
        name == Symbol(:Alk, n) && return :($(Expr(:meta, :inline)); bgc(i, j, k, grid, Val(:Alk), clock, fields, auxiliary_fields))
    end

    return :(zero($FT))
end

Adapt.adapt_structure(to, ic::ImplicitCalciumCarbonate{N}) where N =
    ImplicitCalciumCarbonate{N}(adapt(to, ic.particulate_fraction),
                                adapt(to, ic.production_partitioning),
                                adapt(to, ic.hard_organic_carbon_ratio),
                                adapt(to, ic.sinking),
                                ic.nitrogen_only_alkalinity)

Base.summary(carbonates::DICAlkCarbonates{1}) =
    string("$(nameof(typeof(carbonates))) $(required_biogeochemical_tracers(carbonates))")

Base.summary(carbonates::DICAlkCarbonates{N}) where N =
    string("$(nameof(typeof(carbonates))){realisations = $N} $(required_biogeochemical_tracers(carbonates))")

function Base.show(io::IO, ic::ImplicitCalciumCarbonate{N}) where N
    msg = summary(ic) * "\n"

    if N > 1
        msg *= "├── Realisations: $N\n"
    end

    msg *= "├── Particulate fraction: $(ic.particulate_fraction)\n"
    msg *= "├── Production partitioning: $(ic.production_partitioning)\n"
    msg *= "├── Hard organic carbon ratio: $(ic.hard_organic_carbon_ratio) mol C / mol CaCO₃\n"
    msg *= "└── Sinking: $(summary(ic.sinking))"

    print(io, msg)

    return nothing
end
