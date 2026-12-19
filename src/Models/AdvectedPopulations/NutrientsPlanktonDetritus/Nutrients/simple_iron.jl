"""
    SimpleIron(; scavenging = 0.19/(360*86400),
                 ligand_stability = 1e5,
                 total_ligand = 1e-3,
                 sinking = nothing)

A simplified iron cycle for the `iron` slot of [`Nutrients`](@ref). It tracks a single dissolved
iron tracer (`Fe`, in mmol Fe/m³) with two processes beyond the standard biological cycling:

1. **Ligand–iron equilibrium**: total iron is partitioned into ligand-bound and free iron via
   a stability-constant equilibrium (following Parekh et al., 2005 and MITgcm DIC `fe_chem.F`).
2. **Scavenging**: iron adsorbed onto sinking particles. By default (a number) free iron
   is removed at that first-order rate, as MITgcm DIC does; with [`ParticleScavenging`](@ref) free and
   ligand-bound iron are removed at rates proportional to the sinking particle mass, as MARBL does.

The scavenged iron, and the iron of `ImplicitProductivity`'s solid waste when its `iron_ratio` is an
`IronQuota`, make up the particulate iron, as MARBL's `P_iron`. Without `sinking` the scavenged iron is lost,
and an `IronQuota` is not allowed. With `sinking`,
an [`ImplicitSinking`](@ref) with the one class `PFe`, it is carried down and released as dissolved iron over that
class's dissolution length; with an open bottom what reaches the floor leaves through `sinking.floor_flux.PFe`, for a
sediment to bury or return. E.g., with the dissolution length of the sinking organic matter `ℓ`:

```jldoctest
julia> using OceanBioME, Oceananigans

julia> grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 1000));

julia> ℓ = 300; # m

julia> SimpleIron(; scavenging = ParticleScavenging(), sinking = ImplicitSinking(grid, (; PFe = ℓ)))
SimpleIron (:Fe)
├── Scavenging: MARBL-like, free iron 22.0 and bound iron 1.2 yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ of sinking particles
├── Ligand stability: 100000.0 m³/mmol
├── Total ligand: 0.001 mmol/m³
└── Particulate iron: sinks with ImplicitSinking(ℓ=(PFe = 300.0,) m)
```

With an implicitly sinking [`MultiElementRefractoryDissolvedParticulate`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels.MultiElementRefractoryDissolvedParticulate) the scavenged iron is not allowed to
be lost, so `ParticleScavenging` needs a `sinking`, and its `PFe` can be released with the detritus' particulate
organic carbon as MARBL's `P_iron` is, with MARBL's `parm_Fe_desorption_rate0` and `parm_Red_Fe_C`:

    ImplicitSinking(grid, (; PFe = ProportionalRemineralisation(:POC; desorption_rate = 1e-4, reference_ratio = 3e-6)))

The particulate iron of plankton with a fixed iron to carbon ratio is carried by that detritus' `POC`, and the `PFe`
is then the scavenged iron alone.

External iron sources (aeolian dust deposition, the iron of dissolving dust, sediment flux, etc.) should be applied
through Oceananigans `Forcing` on the `Fe` tracer.

Keyword Arguments
=================

- `scavenging`: the first-order scavenging rate of free iron (1/s), or a [`ParticleScavenging`](@ref)
- `ligand_stability`: ligand–free-iron stability constant (m³/mmol; the default is MITgcm's
  `ligand_stab = 1e8` m³/mol)
- `total_ligand`: uniform total ligand concentration (mmol/m³), or a [`PrognosticLigand`](@ref) for a ligand tracer `Lig`
- `sinking`: `nothing`, or the `ImplicitSinking` of the particulate iron (class `PFe`)
"""
struct SimpleIron{FT, S, SK, L}
          scavenging :: S
    ligand_stability :: FT
        total_ligand :: L
             sinking :: SK
end

"""
    ParticleScavenging(FT = Float64; free_rate = 22, bound_rate = 1.2)

Iron scavenging for the `scavenging` of [`SimpleIron`](@ref) which scales with the mass flux of sinking
particles, after MARBL (cesm2.2, `compute_scavenging` in `marbl_interior_tendency_mod.F90`). Free (`Fe′`) and
ligand-bound (`FeL`) iron are removed at

    (free_rate × Fe′ + bound_rate × FeL) × M  per year of 365 days,

where `M` (ng cm⁻² s⁻¹) is the mass flux of sinking particles into the top of the cell, which is zero in the
top cell without dust. As in MARBL it counts the organic matter as 3 × 12.01 g per mol C and calcium carbonate as
100.09 g mol⁻¹, with the organic matter it carries, and with a [`MultiElementRefractoryDissolvedParticulate`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels.MultiElementRefractoryDissolvedParticulate)
its biogenic silica as 60.08 g mol⁻¹ and its dust, which also enters the top cell.

`M` is taken from the implicit sinking fluxes stored with `store_flux = true`: the detritus must be a
[`Detritus`](@ref) or `DissolvedParticulate` which sinks implicitly and stores its flux, or an implicitly sinking
`MultiElementRefractoryDissolvedParticulate`, and an `ImplicitCalciumCarbonate` must store its flux too.

The default `ligand_stability` of `SimpleIron` is 1e5 m³/mmol where MARBL's (`KFeLig1`) is 1e8 m³/mmol.

Keyword Arguments
=================

- `free_rate`: the scavenging rate of free iron per particle mass flux, yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ (MARBL's
  `parm_Fe_scavenge_rate0`)
- `bound_rate`: the scavenging rate of ligand-bound iron per particle mass flux, yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ (MARBL's
  `parm_FeLig_scavenge_rate0`)
"""
struct ParticleScavenging{FT}
     free_rate :: FT # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
    bound_rate :: FT # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
end

ParticleScavenging(FT = Float64;
                   free_rate = 22,     # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
                   bound_rate = 1.2) = # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
    ParticleScavenging(convert(FT, free_rate), convert(FT, bound_rate))

convert_scavenging(FT, rate::Number) = convert(FT, rate)
convert_scavenging(FT, s::ParticleScavenging) = ParticleScavenging(FT; free_rate = s.free_rate, bound_rate = s.bound_rate)

function SimpleIron{FT}(; scavenging = 0.19 / (360 * 86400), # 1/s
                          ligand_stability = 1e5,           # m³/mmol
                          total_ligand = 1e-3,              # mmol/m³
                          sinking = nothing) where FT

    total_ligand isa PrognosticLigand && scavenging isa Number &&
        throw(ArgumentError("a `PrognosticLigand` needs particle scavenging (e.g. `ParticleScavenging()`), not a scavenging rate"))

    return SimpleIron(convert_scavenging(FT, scavenging), convert(FT, ligand_stability), convert_ligand(FT, total_ligand), sinking)
end

SimpleIron(; kwargs...) = SimpleIron{Float64}(; kwargs...)

Adapt.adapt_structure(to, si::SimpleIron) =
    SimpleIron(adapt(to, si.scavenging),
               adapt(to, si.ligand_stability),
               adapt(to, si.total_ligand),
               adapt(to, si.sinking))

Base.summary(::SimpleIron) = string("SimpleIron (:Fe)")

scavenging_summary(rate::Number) = string("free iron at ", rate, "/s")
scavenging_summary(s::ParticleScavenging) =
    string("MARBL-like, free iron ", s.free_rate, " and bound iron ", s.bound_rate, " yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ of sinking particles")

function Base.show(io::IO, si::SimpleIron)
    print(io, summary(si), "\n",
          "├── Scavenging: ", scavenging_summary(si.scavenging), "\n",
          "├── Ligand stability: ", si.ligand_stability, " m³/mmol\n",
          "├── Total ligand: ", ligand_summary(si.total_ligand), "\n",
          "└── Particulate iron: ", isnothing(si.sinking) ? "lost" : "sinks with " * summary(si.sinking))
end

required_biogeochemical_tracers(iron::SimpleIron) = (:Fe, ligand_tracers(iron.total_ligand)...)

const SimpleIronNPD{FT} = NutrientsPlanktonDetritus{FT, <:Nutrients{<:Any, <:Any, <:SimpleIron}}

convert_ligand(FT, Lₜ::Number) = convert(FT, Lₜ)
ligand_summary(Lₜ::Number) = string(Lₜ, " mmol/m³")
ligand_tracers(::Number) = ()
@inline ligand_concentration(i, j, k, Lₜ::Number, fields) = Lₜ

# the free (Fe′) and ligand-bound (FeL) iron for total iron `Fe`, ligand `Lₜ` and stability `β`, both zero where there is no iron
@inline function free_and_bound_iron(Fe, Lₜ, β)
    discriminant = (β * Fe - β * Lₜ + 1)^2 + 4 * β * Lₜ
    L = (-β * Fe + β * Lₜ - 1 + sqrt(discriminant)) / (2 * β)

    FeL = Lₜ - L

    return ifelse(Fe > 0, Fe - FeL, zero(Fe)), ifelse(Fe > 0, FeL, zero(Fe))
end

@inline free_and_bound_iron(i, j, k, iron::SimpleIron, fields) =
    free_and_bound_iron(@inbounds(fields.Fe[i, j, k]), ligand_concentration(i, j, k, iron.total_ligand, fields), iron.ligand_stability)

@inline iron_scavenging(i, j, k, grid, rate::Number, bgc, fields) = rate * first(free_and_bound_iron(i, j, k, bgc.nutrients.iron, fields))

# the mass flux of the sinking particles which scavenge (ng cm⁻² s⁻¹) into the top of the cell
@inline scavenging_particle_mass_flux(i, j, k, grid, ::ParticleScavenging, bgc, fields) =
    sinking_particle_mass_flux(i, j, k, grid, bgc.detritus, bgc) +
    sinking_particle_mass_flux(i, j, k, grid, bgc.inorganic_carbon, bgc)

@inline function iron_scavenging(i, j, k, grid, s, bgc, fields)
    M = scavenging_particle_mass_flux(i, j, k, grid, s, bgc, fields)
    Fe′, FeL = free_and_bound_iron(i, j, k, bgc.nutrients.iron, fields)

    return M * (s.free_rate * Fe′ + s.bound_rate * FeL) / convert(eltype(grid), 365 * 86400) # MARBL's year
end

# `ParticleScavenging` needs the sinking flux of the detritus, and of the calcium carbonate if that sinks implicitly
validate_iron_scavenging(iron, detritus, inorganic_carbon) = nothing

function validate_iron_scavenging(::SimpleIron{<:Any, <:ParticleScavenging}, detritus, inorganic_carbon)
    stores_sinking_flux(detritus) ||
        throw(ArgumentError("`ParticleScavenging` needs detritus that sinks implicitly and stores its flux, not $(summary(detritus))"))

    sinks_implicitly(inorganic_carbon) && !stores_sinking_flux(inorganic_carbon) &&
        throw(ArgumentError("`ParticleScavenging` needs the $(summary(inorganic_carbon)) to store its flux (`store_flux = true`)"))

    return nothing
end

@inline implicit_sinking_production(i, j, k, grid, iron::SimpleIron, bgc, fields, auxiliary_fields, ::Val{:PFe}) =
    iron_scavenging(i, j, k, grid, iron.scavenging, bgc, fields) +
    particulate_iron_production(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)

# a `ProportionalRemineralisation` particulate iron follows a class of the detritus
@inline followed_sinking(::SimpleIron, bgc) = bgc.detritus.sinking

update_biogeochemical_state!(model, iron::SimpleIron{<:Any, <:Any, <:ImplicitSinking}, npd::NutrientsPlanktonDetritus) =
    compute_implicit_sinking!(model, iron.sinking, iron, npd)

implicit_floor_fluxes(iron::SimpleIron{<:Any, <:Any, <:ImplicitSinking}, bgc::NutrientsPlanktonDetritus) = iron.sinking.floor_flux

@inline particulate_iron_release(i, j, k, ::Nothing, Fe) = zero(Fe)
@inline particulate_iron_release(i, j, k, sinking::ImplicitSinking, Fe) = @inbounds sinking.remineralisation.PFe[i, j, k]

@inline function (bgc::SimpleIronNPD)(i, j, k, grid, val_name::Val{:Fe}, clock, fields, auxiliary_fields)
    iron = bgc.nutrients.iron

    biological = (
        inorganic_iron_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
      + inorganic_iron_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)
      - nutrient_uptake(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
    )

    Fe = @inbounds fields.Fe[i, j, k]

    particulate = implicit_sinking_production(i, j, k, grid, iron, bgc, fields, auxiliary_fields, Val(:PFe)) -
                  particulate_iron_release(i, j, k, iron.sinking, Fe)

    return biological - particulate
end
