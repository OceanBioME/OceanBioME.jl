# [ManyPhytoZoo](@id many_phyto_zoo)

[`ManyPhytoZoo`](@ref) is a plankton component for the `plankton` slot of a [`NutrientsPlanktonDetritus`](@ref npd_framework) model with any number of phytoplankton ([`Autotroph`](@ref)s) and zooplankton ([`Heterotroph`](@ref)s), which follows the autotrophs, zooplankton and grazing of MARBL (`marbl_interior_tendency_mod.F90`, tag `cesm2.2-n00`). Its unit is carbon. Each autotroph has carbon, chlorophyll, phosphorus and iron tracers, a silicon tracer if it is a silicifier and a calcium carbonate tracer if it calcifies; each zooplankton has a carbon tracer. The tracers are named after the keys the members are given: an autotroph `sp` has `spC`, `spChl`, `spP`, `spFe` (and `spSi`, `spCaCO₃`), and a zooplankton `zoo` has `zooC`. It reads the temperature tracer `T` (°C), which the model must have and the biogeochemistry does not require.

The members are given as `autotrophs` and `zooplankton`. [`MARBL_plankton`](@ref) builds MARBL's CESM2.1 plankton: small phytoplankton `sp` (an implicit calcifier), diatoms `diat`, diazotrophs `diaz` and one zooplankton `zoo` grazing each of them. Their parameters are given by [`MARBL_small_phytoplankton`](@ref), [`MARBL_diatoms`](@ref), [`MARBL_diazotrophs`](@ref) and [`MARBL_zooplankton`](@ref), whose keyword arguments override any of them.

## Model equations

### Growth

An autotroph with carbon ``C`` and chlorophyll ``\text{Chl}`` grows at its maximum rate ``\mu_{\max}`` (`maximum_growth_rate`) limited by its scarcest nutrient and by temperature,

```math
P_{\max} = \mu_{\max} \, L \, Q_{10}^{(T - T_{\text{ref}}) / 10}, \qquad L = \min\left(L_N, L_P, \frac{\text{Fe}}{\text{Fe} + k_{Fe}}, \frac{\text{Si}}{\text{Si} + k_{Si}}\right),
```

where ``L_N = (\text{NO}_3/k_{NO_3} + \text{NH}_4/k_{NH_4}) / (1 + \text{NO}_3/k_{NO_3} + \text{NH}_4/k_{NH_4})`` (1 for a nitrogen fixer), ``L_P`` is the same of `PO₄` and the dissolved organic phosphorus `DOP`, the silicate limits only silicifiers, and ``P_{\max} = 0`` below the autotroph's `temperature_threshold`. Its photosynthesis is

```math
\text{photoC} = P_{\max}\left(1 - e^{-\alpha \theta \, PAR / (P_{\max} + \epsilon)}\right) C, \qquad \theta = \frac{\text{Chl}}{C + \epsilon_C},
```

averaged over the sub-columns of the light when it is split between them ([`SubcolumnPAR`](@ref light)), and it makes chlorophyll at ``\theta_N^{\max} P^2 Q / (\alpha \theta^2 PAR) \, \text{Chl}`` with the same average, where ``P`` is the specific photosynthesis and ``Q`` the nitrogen to carbon ratio. It takes up nitrate and ammonium in proportion to their terms in ``L_N`` (also for a nitrogen fixer, which fixes `nitrogen_fixation_ratio` times the nitrogen it needs less what it takes up and excretes the excess as ammonium), phosphate and `DOP` in proportion to their terms in ``L_P`` at a phosphorus quota rising with the phosphate, and iron and silicon at quotas which fall where they are scarce. A [`GrowthLimitedCalcification`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.GrowthLimitedCalcification) forms calcium carbonate from the photosynthesis.

### Losses and grazing

The carbon of an autotroph above its loss threshold, ``P' = \max(0, C - f(z) \, C_{\text{thres}})`` (with ``f`` 1 above 80 m and 0 below 120 m), is lost to mortality ``m P' Q_{10}^{(T - T_{\text{ref}})/10}``, aggregation ``\min(a_{\max} P', \max(a_{\min} P', m_2 P'^{1.75}))``, and grazing. Each [`Grazing`](@ref) relationship of a zooplankton with carbon ``Z`` grazes its class of prey as one pool,

```math
G = g_{\max} \, Q_{10}^{(T - T_{\text{ref}})/10} \, Z \, \frac{P'_{\text{class}}}{P'_{\text{class}} + K} \quad \left(\text{or } \frac{P'^2_{\text{class}}}{P'^2_{\text{class}} + K^2} \text{ when sigmoidal}\right),
```

where ``P'_{\text{class}}`` is the total of the prey's carbon above their thresholds, and each prey loses its share of ``G``. Prey may be autotrophs or zooplankton. The grazer keeps the fraction `zooplankton_fraction` of what it grazes, and the rest goes to sinking particles, dissolved organic carbon and dissolved inorganic carbon. The zooplankton lose their carbon above their threshold to linear and quadratic mortality, a fraction of which (weighted by what they graze) sinks.

The particulate losses go to the detritus' particulate organic carbon, phosphorus and silicon, the dissolved losses to its dissolved organic carbon, nitrogen and phosphorus, and the rest to the nutrients and dissolved inorganic carbon, as in MARBL's `compute_routing`. The particulate iron goes to the sinking particulate iron of a [`SimpleIron`](@ref) through `particulate_iron_production`.

### Dissolved organic phosphorus

The autotrophs take up dissolved organic phosphorus, which they report as `nutrient_uptake(i, j, k, grid, Val(:DOP), plankton, bgc, fields, auxiliary_fields)`, and which [`MultiElementRefractoryDissolvedParticulate`](@ref) takes from its `DOP`. Where the zooplankton keep more phosphorus than the autotrophs they graze lose, the particulate phosphorus production would be negative; it is then zero, and the deficit is taken from the `DOP` in the same call (MARBL's `DOP_loss_P_bal`).

### Calcium carbonate

The calcium carbonate of a calcifier sinks with what it loses to mortality, aggregation and the share `1 - grazed_calcium_carbonate_dissolution` of its grazing, and the rest of its grazed calcium carbonate dissolves where it is grazed. An [`ImplicitCalciumCarbonate`](@ref) built with `particulate_fraction = nothing` routes them so; a calcifying `ManyPhytoZoo` with a `CarbonateSystem` throws an `ArgumentError`.

### Coccolithophores

MARBL's coccolithophores ([`MARBL_coccolithophores`](@ref), and `MARBL_plankton(grid; coccolithophores = true)` for CESM2.1 with coccolithophores, whose other members are given by `MARBL_small_phytoplankton(; coccolithophores = true)` and so on) differ from the other autotrophs in three ways, each of which any [`Autotroph`](@ref) can have:

- a [`CarbonDioxideDependentCalcification`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.CarbonDioxideDependentCalcification), which forms calcium carbonate at the ratio

  ```math
  \max\left(0, 0.48 \, (1 - V_{PO_4}) + \max\left(0, 0.21 - 0.0136 \, CO_2 + \min(1, \max(0, 10^{-4} T^3))\right)\right)
  ```

  to its photosynthesis, where ``V_{PO_4}`` is the phosphate's share of its phosphorus limitation, and whose grazed carbon goes to sinking particles at the [`Grazing`](@ref)'s `particulate_fraction`;
- growth limited by the dissolved carbon dioxide, ``CO_2 / (CO_2 + k_{CO_2})`` with ``k_{CO_2}`` its `carbon_dioxide_half_saturation`, alongside its nutrient limitations;
- a [`PowerLawTemperatureDependence`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.PowerLawTemperatureDependence), ``0.12 \max(0, \min(T, 27))^{0.4}``, in place of the Q₁₀ of its growth and mortality (zooplankton can have one too, for their grazing and mortality).

The carbon dioxide (mmol m⁻³) is computed each time the model's state is updated from `DIC`, `Alk`, `T`, `S`, `PO₄` and `Si` with the `carbon_chemistry` of `ManyPhytoZoo(grid; carbon_chemistry)`, a [`CarbonChemistry`](@ref), at the pressure of the model's `pressure` field (bar) if it has one and otherwise the hydrostatic pressure, as for [`ExplicitCalciumCarbonate`](@ref)'s saturation. Only a `ManyPhytoZoo` with such members holds the carbon dioxide field and needs `S`.

```@example many_phyto_zoo
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 200))

MARBL_plankton(grid; coccolithophores = true)
```

### Zero consistency

With `zero_consistency = true` (the default) every tracer is read as zero where it is negative, and an autotroph is absent from a cell (all its tracers read as zero) where any of its carbon, chlorophyll, phosphorus, iron or silicon is zero, as MARBL does before it computes its rates.

## Example

```@example many_phyto_zoo
plankton = ManyPhytoZoo(autotrophs = (sp = MARBL_small_phytoplankton(), diat = MARBL_diatoms()),
                        zooplankton = (zoo = Heterotroph(grazing = (Grazing(prey = :sp), Grazing(prey = :diat, particulate_fraction = 0.39))),
                                       zoo2 = Heterotroph(grazing = (Grazing(prey = :zoo, sigmoidal = true), ))))
```

With MARBL's iron and ligand ([iron and ligand](@ref iron_and_ligand)) and oxygen, whose production by the diazotrophs is at their own ratio to the carbon they fix with nitrogen from N₂ (`nitrogen_fixation_oxygen_carbon_ratio`):

```@example many_phyto_zoo
using Oceananigans.Units

iron = SimpleIron(; scavenging = ParticleScavenging(), ligand_stability = 1e8,
                    total_ligand = PrognosticLigand(; uptake_ratio = 0.2, photodegradation_rate = 0.4373 * 4 / 365days,
                                                      low_ligand_threshold = nothing, interface_light = true),
                    sinking = ImplicitSinking(grid, (; PFe = ProportionalRemineralisation(:POC; desorption_rate = 1e-4, reference_ratio = 3e-6))))

oxygen = Oxygen(; production_oxygen_carbon_ratio = 138 / 117, nitrogen_fixation_oxygen_carbon_ratio = 150 / 117,
                  nitrification_oxygen_nitrogen_ratio = 2, low_oxygen_limit = 5, low_oxygen_width = 5,
                  limit_nitrification_oxygen = true, denitrification_carbon_nitrogen_ratio = 117 / 136)

biogeochemistry =
    NutrientsPlanktonDetritus(grid;
                              nutrients = Nutrients(NitrateAmmonia(nitrification_rate = 0.06 / day, nitrification_light_limit = 1),
                                                    OceanBioME.PO₄, iron, OceanBioME.Si),
                              plankton = MARBL_plankton(),
                              detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true),
                              inorganic_carbon = ImplicitCalciumCarbonate(grid; particulate_fraction = nothing, store_flux = true,
                                                                                nitrogen_only_alkalinity = true),
                              oxygen,
                              light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid)))
```

MARBL also releases iron from the dissolving dust and from the sediments (`fesedflux`); here they are left to a `Forcing` on `Fe` (as in `regression/tendencies.jl`).
