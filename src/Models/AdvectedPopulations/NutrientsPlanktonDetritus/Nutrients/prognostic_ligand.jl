"""
    PrognosticLigand(FT = Float64; production_ratio = 1e-4,
                                   dissolved_production_ratio = production_ratio,
                                   degradation_ratio = 9.4e-5,
                                   uptake_ratio = 0.4,
                                   scavenging_rate = 0.015,
                                   photodegradation_rate = 0.018 / 86400,
                                   photodegradation_light_coefficient = 0.4373,
                                   photodegradation_depth = 10,
                                   low_ligand_threshold = 1.25e-3,
                                   interface_light = false)

A prognostic iron-binding ligand for the `total_ligand` of [`SimpleIron`](@ref), after MARBL
(`compute_Lig_terms` and `compute_scavenging` in `marbl_interior_tendency_mod.F90`). It adds the tracer `Lig`
(mmol m⁻³), with which the iron is partitioned between free and ligand-bound iron, and

    ∂Lig/∂t = production_ratio × Rₚ + dissolved_production_ratio × Dₚ
            - scavenging_rate × M × FeL
            - photodegradation_rate × photodegradation_light_coefficient × ln(PAR) × (photodegradation_depth / Δz) × Lig
            - clamp(Lig / low_ligand_threshold, 0, 1) × (uptake_ratio × U + degradation_ratio × Rₚ),

where `Rₚ` is the remineralisation of the sinking particulate organic matter and `Dₚ` the plankton's dissolved
waste (both in carbon, mmol C m⁻³ s⁻¹), `U` the plankton's gross iron uptake (mmol Fe m⁻³ s⁻¹; with an
`IronQuota` the quota times all of their production), `FeL` the ligand-bound iron (mmol m⁻³), `M` the mass
flux of the sinking particles of [`ParticleScavenging`](@ref) (ng cm⁻² s⁻¹), and `PAR` (W m⁻²) that of the top cell,
the only one with photodegradation, and only where `PAR` exceeds 1 W m⁻². With `interface_light = true` it is the
`PAR` at the top face of that cell, and the photodegradation is averaged over the sub-columns of a
[`SubcolumnPAR`](@ref OceanBioME.Light.SubcolumnPAR), as in MARBL; the light attenuation must then record `PAR` at the cell faces (an
`interface_field`).

It needs `SimpleIron` with `ParticleScavenging`, detritus which sinks implicitly and stores its flux
(`implicit_sinking = true` and `store_flux = true`; explicitly sinking detritus is not supported), and a model with
`PAR`. Single class [`Detritus`](@ref) has no dissolved organic matter, so with it `Dₚ` is waste which goes into the
sinking detritus.

The default `uptake_ratio`, `photodegradation_rate` and `low_ligand_threshold` are those of MARBL's development
branch, and the default light is the cell's mean. MARBL cesm2.2 has `uptake_ratio = 0.2`,
`photodegradation_rate = 4 / (365 * 86400)`, `low_ligand_threshold = nothing` and `interface_light = true`, with the
other defaults, and a `ligand_stability` of `SimpleIron` of 1e8 m³/mmol (`KFeLig1`). `M` is as in cesm2.2. MARBL
produces ligand from the dissolved organic carbon it makes (`DOC_prod`), which leaves out the losses remineralised at
once (`parm_labile_ratio` = 0.94 of the plankton's non-grazing dissolved losses); here `Dₚ` is all of the dissolved
waste.

Keyword Arguments
=================

- `production_ratio`: ligand produced per carbon of particulate organic matter remineralised, mol / mol C (MARBL's `remin_to_Lig`)
- `dissolved_production_ratio`: ligand produced per carbon of dissolved waste, mol / mol C
- `degradation_ratio`: ligand degraded by bacteria per carbon of particulate organic matter remineralised, mol / mol C (MARBL's `parm_Lig_degrade_rate0`)
- `uptake_ratio`: ligand taken up with the iron, mol / mol Fe (MARBL's literal in `compute_Lig_terms`)
- `scavenging_rate`: the scavenging rate of the ligand of ligand-bound iron per particle mass flux, yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ with a year of 365 days (MARBL's `parm_Lig_scavenge_rate0`)
- `photodegradation_rate`: the photodegradation rate, s⁻¹ (MARBL's literal in `compute_Lig_terms`)
- `photodegradation_light_coefficient`: the photodegradation per natural logarithm of the `PAR` in W m⁻²
  (dimensionless; MARBL's literal in `compute_Lig_terms`)
- `photodegradation_depth`: the depth over which the top cell's photodegradation acts, m (MARBL's literal in
  `compute_Lig_terms`)
- `low_ligand_threshold`: below which the uptake and bacterial degradation fall in proportion to the ligand, mmol m⁻³,
  or `nothing` for no reduction
- `interface_light`: whether the photodegradation reads the `PAR` at the top face of the top cell and is averaged
  over sub-columns

```jldoctest
using OceanBioME

PrognosticLigand()

# output
PrognosticLigand{Float64} (:Lig)
├── Production: 0.0001 mol / mol C remineralised, 0.0001 mol / mol C dissolved
├── Bacterial degradation: 9.4e-5 mol / mol C remineralised
├── Uptake: 0.4 mol / mol Fe
├── Scavenging: 0.015 yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ of ligand-bound iron
├── Photodegradation: 2.083333333333333e-7 s⁻¹ × 0.4373 ln(PAR) over 10.0 m, with the PAR of the top cell
└── Low ligand threshold: 0.00125 mmol/m³
```
"""
struct PrognosticLigand{FT, T, IL}
                      production_ratio :: FT # mol / mol C
            dissolved_production_ratio :: FT # mol / mol C
                     degradation_ratio :: FT # mol / mol C
                          uptake_ratio :: FT # mol / mol Fe
                       scavenging_rate :: FT # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
                 photodegradation_rate :: FT # s⁻¹
    photodegradation_light_coefficient :: FT
                photodegradation_depth :: FT # m
                  low_ligand_threshold :: T  # mmol m⁻³
end

function PrognosticLigand(FT = Float64; production_ratio = 1e-4,                         # mol / mol C
                                        dissolved_production_ratio = production_ratio,   # mol / mol C
                                        degradation_ratio = 9.4e-5,                      # mol / mol C
                                        uptake_ratio = 0.4,                              # mol / mol Fe
                                        scavenging_rate = 0.015,                         # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
                                        photodegradation_rate = 0.018 / 86400,           # s⁻¹
                                        photodegradation_light_coefficient = 0.4373,
                                        photodegradation_depth = 10,                     # m
                                        low_ligand_threshold = 1.25e-3,                  # mmol m⁻³
                                        interface_light = false)

    T = isnothing(low_ligand_threshold) ? Nothing : FT

    return PrognosticLigand{FT, T, interface_light}(production_ratio, dissolved_production_ratio, degradation_ratio, uptake_ratio,
                                                    scavenging_rate, photodegradation_rate, photodegradation_light_coefficient,
                                                    photodegradation_depth, low_ligand_threshold)
end

convert_ligand(FT, ligand::PrognosticLigand{<:Any, <:Any, IL}) where IL =
    PrognosticLigand(FT; ligand.production_ratio, ligand.dissolved_production_ratio, ligand.degradation_ratio, ligand.uptake_ratio,
                         ligand.scavenging_rate, ligand.photodegradation_rate, ligand.photodegradation_light_coefficient,
                         ligand.photodegradation_depth, ligand.low_ligand_threshold, interface_light = IL)

ligand_summary(::PrognosticLigand) = "prognostic (:Lig)"
ligand_tracers(::PrognosticLigand) = (:Lig, )
@inline ligand_concentration(i, j, k, ::PrognosticLigand, fields) = @inbounds max(0, fields.Lig[i, j, k])

Base.summary(::PrognosticLigand{FT}) where FT = string("PrognosticLigand{", FT, "} (:Lig)")

function Base.show(io::IO, ligand::PrognosticLigand{<:Any, <:Any, IL}) where IL
    print(io, summary(ligand), "\n",
          "├── Production: ", ligand.production_ratio, " mol / mol C remineralised, ",
                              ligand.dissolved_production_ratio, " mol / mol C dissolved\n",
          "├── Bacterial degradation: ", ligand.degradation_ratio, " mol / mol C remineralised\n",
          "├── Uptake: ", ligand.uptake_ratio, " mol / mol Fe\n",
          "├── Scavenging: ", ligand.scavenging_rate, " yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ of ligand-bound iron\n",
          "├── Photodegradation: ", ligand.photodegradation_rate, " s⁻¹ × ", ligand.photodegradation_light_coefficient,
                                    " ln(PAR) over ", ligand.photodegradation_depth, " m, with the PAR ",
                                    IL ? "at the top face" : "of the top cell", "\n",
          "└── Low ligand threshold: ", isnothing(ligand.low_ligand_threshold) ? "none" : string(ligand.low_ligand_threshold, " mmol/m³"))
end

# the photodegradation needs the light
required_biogeochemical_auxiliary_fields(::Nutrients{<:Any, <:Any, <:SimpleIron{<:Any, <:Any, <:Any, <:PrognosticLigand}}) = (:PAR, )

const PrognosticLigandNPD{FT} = NutrientsPlanktonDetritus{FT, <:Nutrients{<:Any, <:Any, <:SimpleIron{<:Any, <:Any, <:Any, <:PrognosticLigand}}}

@inline low_ligand_limitation(Lig, ::Nothing) = 1
@inline low_ligand_limitation(Lig, threshold) = clamp(Lig / threshold, 0, 1)

# W m⁻², with its sub-columns at the top face
@inline photodegradation_light(i, j, k, ::PrognosticLigand, auxiliary_fields) = @inbounds auxiliary_fields.PAR[i, j, k]

@inline photodegradation_light(i, j, k, ::PrognosticLigand{<:Any, <:Any, true}, auxiliary_fields) =
    subcolumn_light(auxiliary_fields.PAR_interface, i, j, k + 1)

@inline function (bgc::PrognosticLigandNPD{FT})(i, j, k, grid, ::Val{:Lig}, clock, fields, auxiliary_fields) where FT
    iron = bgc.nutrients.iron
    ligand = iron.total_ligand
    plankton = bgc.plankton

    Rᶜ = carbon_ratio(i, j, k, grid, plankton, bgc, fields)
    Rₚ = particulate_remineralisation(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields) * Rᶜ
    Dₚ = dissolved_waste(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) * Rᶜ
    U  = gross_iron_uptake(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

    M = scavenging_particle_mass_flux(i, j, k, grid, iron.scavenging, bgc, fields)
    FeL = last(free_and_bound_iron(i, j, k, iron, fields))

    Lig = @inbounds fields.Lig[i, j, k]
    PAR = photodegradation_light(i, j, k, ligand, auxiliary_fields)

    production = ligand.production_ratio * Rₚ + ligand.dissolved_production_ratio * Dₚ
    scavenging = ligand.scavenging_rate * M * FeL / convert(FT, 365 * 86400) # MARBL's year
    photodegradation = (k == size(grid, 3)) * (ligand.photodegradation_light_coefficient * ligand.photodegradation_rate) *
                       subcolumn_average(PAR -> log(max(1, PAR)), PAR) *
                       ligand.photodegradation_depth / Δzᶜᶜᶜ(i, j, k, grid) * Lig
    biological = low_ligand_limitation(Lig, ligand.low_ligand_threshold) * (ligand.uptake_ratio * U + ligand.degradation_ratio * Rₚ)

    return production - scavenging - photodegradation - biological
end
