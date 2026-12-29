# [Iron and ligand](@id iron_and_ligand)

With an implicitly sinking [`MultiElementRefractoryDissolvedParticulate`](@ref multi_element_detritus), MARBL's iron and iron-binding ligand are a [`SimpleIron`](@ref) with [`ParticleScavenging`](@ref), a [`PrognosticLigand`](@ref) and a sinking particulate iron class `PFe`. Free and ligand-bound iron are scavenged at rates proportional to the mass flux ``M`` (ng cm⁻² s⁻¹) of the particles sinking into the top of the cell (MARBL's `sinking_mass` in `compute_scavenging`),

```math
M = 100 \left(36.03 \, F_{in, POC} + 100.09 \, F_{in, CaCO_3} + 60.08 \, F_{in, PSi}\right) + 10^8 F_{in, d},
```

with the fluxes of `POC`, calcium carbonate and `PSi` in mmol m⁻² s⁻¹ and that of the dust ``F_{in, d}`` in kg m⁻² s⁻¹, which at the top of the surface cell is the `dust_deposition`. The `POC` is all of the particulate organic carbon, so the organic carbon which the minerals carry is counted once.

The scavenged iron is the production ``\Pi_{PFe}`` of the `PFe`, which must have a `sinking`: building a model with `ParticleScavenging` and this detritus without one throws an `ArgumentError`. Given a [`ProportionalRemineralisation`](@ref) it follows the detritus' `POC` as MARBL's `P_iron` does,

```math
R_{PFe} = R_{POC} \frac{F_{in, PFe}}{F_{in, POC}} + d \, F_{in, PFe}, \qquad F_{PFe} = \max\left(0, F_{in, PFe} + (\Pi_{PFe} - R_{PFe}) \Delta z\right),
```

where ``d`` is its `desorption_rate` and, where no `POC` enters the cell, its `reference_ratio` takes the place of ``F_{in, PFe} / F_{in, POC}``.

The ligand's photodegradation in the surface cell is, with `interface_light = true`, a function of the ``PAR`` at the top face of the cell averaged over the sub-columns like the photodegradation ``\phi`` of the [detritus](@ref multi_element_detritus).

These differ from MARBL:

- the particulate iron of plankton with a fixed iron to carbon ratio is carried by the `POC` and released as it remineralises, so the `PFe` is the scavenged iron alone and only that desorbs;
- the iron released by the dissolving dust and from the sediments is not included, and is left to a `Forcing` on `Fe`;
- the ligand is produced from all of the plankton's dissolved waste, where MARBL uses the dissolved organic carbon it makes (`DOC_prod`);
- the defaults of `SimpleIron` and `PrognosticLigand` are not those of MARBL cesm2.2, which are

| Keyword | MARBL name | Value | Units |
|---------|------------|-------|-------|
| `ligand_stability` of `SimpleIron` | `KFeLig1` | 10⁸ | m³ mmol⁻¹ |
| `free_rate`, `bound_rate` of `ParticleScavenging` (the defaults) | `parm_Fe_scavenge_rate0`, `parm_FeLig_scavenge_rate0` | 22, 1.2 | yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ |
| `desorption_rate` of `ProportionalRemineralisation` | `parm_Fe_desorption_rate0` | 10⁻⁴ (10⁻⁶ cm⁻¹) | m⁻¹ |
| `reference_ratio` of `ProportionalRemineralisation` | `parm_Red_Fe_C` | 3 × 10⁻⁶ | mol Fe / mol C |
| `production_ratio` (the default) | `remin_to_Lig` | 10⁻⁴ | mol / mol C |
| `degradation_ratio` (the default) | `parm_Lig_degrade_rate0` | 9.4 × 10⁻⁵ | mol / mol C |
| `scavenging_rate` (the default) | `parm_Lig_scavenge_rate0` | 0.015 | yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ |
| `uptake_ratio` | literal in `compute_Lig_terms` | 0.2 | mol / mol Fe |
| `photodegradation_rate` | the product of two literals in `compute_Lig_terms` | 0.4373 × 4 / year | s⁻¹ ln(W m⁻²)⁻¹ |
| `photodegradation_depth` (the default) | literal in `compute_Lig_terms` | 10 | m |
| `low_ligand_threshold` | - | `nothing` | mmol m⁻³ |
| `interface_light` | - | `true` | - |

## Example

MARBL's iron and ligand with the sinking particles of an implicitly sinking detritus with dust and an `ImplicitCalciumCarbonate`, using the values above. MARBL's particulate iron holds the plankton's iron as well as the scavenged iron, which is what the `reference_ratio` is for. Plankton with a fixed iron to carbon ratio, as `PhytoZoo` here, release their iron with the `POC`, so `PFe` is the scavenged iron alone and the `reference_ratio` is zero:

```@example iron_and_ligand
using OceanBioME, Oceananigans
using OceanBioME: DepthOxygenDependentDissolutionLength

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 200))

light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid))

dissolution_lengths = (soft_CaCO₃ = DepthOxygenDependentDissolutionLength(base_length = 500), hard_CaCO₃ = UndecayedProduction(40000))

inorganic_carbon = ImplicitCalciumCarbonate(grid; dissolution_lengths, store_flux = true)

detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dust_deposition = 1e-9)

year = 365 * 86400

total_ligand = PrognosticLigand(; uptake_ratio = 0.2, photodegradation_rate = 0.4373 * 4 / year, low_ligand_threshold = nothing, interface_light = true)

particulate_iron = ProportionalRemineralisation(:POC; desorption_rate = 1e-4, reference_ratio = 0)

iron = SimpleIron(; scavenging = ParticleScavenging(), ligand_stability = 1e8, total_ligand,
                    sinking = ImplicitSinking(grid, (; PFe = particulate_iron)))

biogeochemistry = NutrientsPlanktonDetritus(grid;
                                            nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄, iron),
                                            plankton = PhytoZoo(grid),
                                            detritus,
                                            inorganic_carbon,
                                            light_attenuation)
```

