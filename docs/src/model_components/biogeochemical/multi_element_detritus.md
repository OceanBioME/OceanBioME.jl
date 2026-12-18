# [MultiElementRefractoryDissolvedParticulate](@id multi_element_detritus)

[`MultiElementRefractoryDissolvedParticulate`](@ref) is a detritus component for the `detritus` slot of a [`NutrientsPlanktonDetritus`](@ref npd_framework) model which follows the dissolved and particulate organic matter of MARBL ([Long2021](@citet); `marbl_interior_tendency_mod.F90`, tag `cesm2.2-n00`). It tracks dissolved organic carbon, nitrogen and phosphorus, each in a semi-labile (`DOC`, `DON`, `DOP`) and a refractory (`rDOC`, `rDON`, `rDOP`) pool, and sinking particulate organic carbon and phosphorus and biogenic silica (`POC`, `POP`, `PSi`).

## Model equations

For each element ``X`` (carbon, nitrogen and phosphorus) the plankton's dissolved waste ``D_X`` is split between the semi-labile and refractory pools by the refractory fraction ``f_X``, and the particulate remineralisation ``R_X`` is split between the refractory pool and the inorganic pool by ``g_X``:

```math
\frac{\partial \text{DO}X}{\partial t} = (1 - f_X) D_X - \lambda_X \text{DO}X,
```

```math
\frac{\partial \text{rDO}X}{\partial t} = f_X D_X + g_X R_X - (\kappa_X + \phi) \text{rDO}X,
```

and the remineralisation returned to the nutrients (or dissolved inorganic carbon) is ``\lambda_X \text{DO}X + (\kappa_X + \phi) \text{rDO}X + (1 - g_X) R_X``.

The semi-labile rate ``\lambda_X`` takes its value in the light where the cell's mean ``PAR`` exceeds ``PAR_t`` (`semi_labile_light_threshold`, 1 W m⁻²), and its value in the dark otherwise. The refractory pools remineralise at ``\kappa_X`` everywhere, and in the surface cell (of thickness ``\Delta z``) they are also photodegraded at

```math
\phi = \phi_0 \, c \ln\left(\max(PAR^0, 1)\right) \frac{h}{\Delta z},
```

where ``PAR^0`` is the ``PAR`` (in W m⁻²) at the top face of the cell, ``c`` is `photodegradation_light_coefficient` (0.4373) and ``h`` is `photodegradation_reference_depth` (10 m). When the light is split between [sub-columns](@ref light) the semi-labile rate and the photodegradation are each averaged over the sub-columns, weighted by their area fractions, as MARBL does. The light attenuation model must therefore record ``PAR`` at the cell faces, e.g. [`SingleBandPhotosyntheticallyActiveRadiation`](@ref light) with `interface_field = ZFaceField(grid)`; building the model with a light attenuation model which does not throws an `ArgumentError`.

The particulate organic carbon and phosphorus and the biogenic silica are produced from the carbon, phosphorus and silicon of the plankton's solid waste, and what they remineralise goes to the refractory pools and the nutrients (the silica all to `Si`). The particulate nitrogen and iron are carried by the particulate organic carbon at the plankton's ratios to carbon, and released as it remineralises; there is no dissolved organic iron or silicon, so the iron and silicon of the plankton's dissolved waste go straight to the nutrients. With a [`CarbonateSystem`](@ref) the calcium carbonate carried by the plankton's waste dissolves with the dissolved waste and as the particulate organic carbon remineralises.

By default the particulate classes are tracers which sink at `sinking_speed` and remineralise at `particulate_remineralisation_rate`. These are not MARBL's, which has no sinking tracers.

## Implicit sinking

With `implicit_sinking = true` the particulate classes are not tracers, and are sunk and remineralised down each column by an [`ImplicitSinking`](@ref) as in MARBL's `compute_particulate_terms`, which its source describes as based upon Armstrong et al. (2000). The flux ``F`` of a class leaving the bottom of a cell of thickness ``\Delta z``, which the flux ``F_{in}`` enters and which produces ``\Pi``, gives its remineralisation in the cell, ``R = \Pi + (F_{in} - F) / \Delta z``.

The biogenic silica `PSi`, and the part of the particulate organic carbon which no mineral carries, dissolve over a length ``\ell``,

```math
F = F_{in} e^{-\Delta z / \ell} + \Pi \ell \left(1 - e^{-\Delta z / \ell}\right), \qquad \ell = \ell_0 \, s(z) \, \left[1 + (o - 1) \min\left(1, \max\left(0, \frac{O_{hi} - O_2}{O_{hi} - O_{lo}}\right)\right)\right],
```

where ``\ell_0`` is 650 m for `PSi` and 100 m for `POC`, ``s`` is interpolated linearly between 1, 3.6, 4.7 and 4.8 at 100, 250, 500 and 1000 m at the depth ``z`` of the lower face of the cell, and the length is stretched by up to ``o = 2.6`` where the oxygen `O₂` falls from ``O_{hi} = 45`` to ``O_{lo} = 5`` mmol m⁻³. In a model without an `O₂` tracer there is no stretch.

The `POC` class is all of the particulate organic carbon. The minerals carry ``\rho_{Si}`` (`opal_hard_organic_carbon_ratio`) times the flux of `PSi` and, with an [`ImplicitCalciumCarbonate`](@ref), its `hard_organic_carbon_ratio` ``\rho_{Ca}`` times the calcium carbonate flux, so that

```math
F_{POC} = F_{soft} + \rho_{Ca} F_{CaCO_3} + \rho_{Si} F_{PSi} + F_{dust\,POC},
```

where ``F_{soft}`` dissolves over ``\ell`` as above from the production ``\Pi_{POC} - \rho_{Ca} \Pi_{CaCO_3} - \rho_{Si} \Pi_{PSi} - \Pi_{dust\,POC}``. The `ImplicitCalciumCarbonate` must store its flux (`store_flux = true`).

The particulate organic phosphorus `POP` follows the `POC` by a [`ProportionalRemineralisation`](@ref): its remineralisation is ``R_{POC} F_{in, POP} / F_{in, POC}`` or, where no `POC` enters the cell, ``R_{POC} \Pi_{POP} / \Pi_{POC}``, and ``F_{POP} = \max(0, F_{in, POP} + (\Pi_{POP} - R_{POP}) \Delta z)``.

The defaults of [`ImplicitCalciumCarbonate`](@ref) are not MARBL's: its calcium carbonate dissolves over a fixed 500 m, and its hard class decays where it is produced. For MARBL's calcium carbonate, and so the `POC` it carries, pass `dissolution_lengths = (soft_CaCO₃ = DepthOxygenDependentDissolutionLength(base_length = 500), hard_CaCO₃ = UndecayedProduction(40000))`.

With a `dust_deposition` ``D`` (kg m⁻² s⁻¹) there are three more classes. The fractions ``1 - \gamma`` and ``\gamma`` (`hard_dust_fraction`) of ``D`` enter the top of the column as `soft_dust` and `hard_dust`, which are not produced and dissolve over 400 m (scaled like ``\ell`` above) and 1.2 × 10⁶ m. The dust can protect ``\rho_{d}`` (`dust_hard_organic_carbon_ratio`) times its flux ``F_d`` of organic carbon. The class `dust_POC` is what it does protect: it is lost in proportion to the dust, and takes what it can of the production of particulate organic carbon which the other minerals do not carry,

```math
F_{dust\,POC} = F_{in, dust\,POC} \frac{F_d}{F_{in, d}} + \Pi_{dust\,POC} \Delta z, \qquad
\Pi_{dust\,POC} \Delta z = \min\left(\rho_d F_d - F_{in, dust\,POC} \frac{F_d}{F_{in, d}}, \; \left(\Pi_{POC} - \rho_{Ca} \Pi_{CaCO_3} - \rho_{Si} \Pi_{PSi}\right) \Delta z\right)
```

where ``\Pi_{POC} > 0``. The first argument of the minimum is MARBL's `QA_dust_def`.

The lengths and rules of the classes are changed with `dissolution_length`, e.g. `dissolution_length = (POC = 200, POP = 300)` for particulate organic carbon whose soft part dissolves over 200 m and phosphorus which dissolves over 300 m on its own. MARBL's hard classes, such as that of its calcium carbonate, leave the cell they are produced in without dissolving, which is an [`UndecayedProduction`](@ref).

MARBL's iron and iron-binding ligand with this detritus are described in [Iron and ligand](@ref iron_and_ligand).

## Example

```@example multi_element_detritus
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 200))

light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid))

biogeochemistry = NutrientsPlanktonDetritus(grid;
                                            nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄),
                                            plankton = PhytoZoo(grid),
                                            detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true),
                                            inorganic_carbon = CarbonateSystem(),
                                            light_attenuation)
```

MARBL's sinking particles are those of an implicitly sinking detritus with dust and an `ImplicitCalciumCarbonate` whose classes dissolve as MARBL's:

```@example multi_element_detritus
using OceanBioME: DepthOxygenDependentDissolutionLength

dissolution_lengths = (soft_CaCO₃ = DepthOxygenDependentDissolutionLength(base_length = 500), hard_CaCO₃ = UndecayedProduction(40000))

inorganic_carbon = ImplicitCalciumCarbonate(grid; dissolution_lengths, store_flux = true)

detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dust_deposition = 1e-9)

biogeochemistry = NutrientsPlanktonDetritus(grid;
                                            nutrients = Nutrients(; nitrogen = OceanBioME.N, phosphate = OceanBioME.PO₄),
                                            plankton = PhytoZoo(grid),
                                            detritus,
                                            inorganic_carbon,
                                            light_attenuation)
```

## Parameters

The defaults are MARBL's (`marbl_settings_mod.F90`, with years of 365 days):

| Keyword | MARBL name | Keys and values | Units |
|---------|------------|-----------------|-------|
| `semi_labile_light_remineralisation_rates` | `DOx_reminR_light` | `DOC` 1 / 15 years, `DON` 1 / 15 years, `DOP` 1 / 60 years | s⁻¹ |
| `semi_labile_dark_remineralisation_rates` | `DOx_reminR_dark` | `DOC` 1 / 6 years, `DON` 1 / 5.5 years, `DOP` 1 / 4.5 years | s⁻¹ |
| `refractory_remineralisation_rates` | `DOxr_reminR0` | `rDOC` 1 / 16000 years, `rDON` 1 / 9500 years, `rDOP` 1 / 5500 years | s⁻¹ |
| `refractory_production_fractions` | `DOxprod_refract` | `rDOC` 0.01, `rDON` 0.0115, `rDOP` 0.003 | - |
| `refractory_particulate_remineralisation_fractions` | `POxremin_refract` | `POC` 0.01 × 0.06, `PON` 0.0115 × 0.03, `POP` 0.003 × 0.06 | - |
| `opal_hard_organic_carbon_ratio` | `parm_hPOC_SiO2_ratio` | 0.01 g C / g SiO₂ = 0.01 × 60.08 / 12.01 | mol C / mol Si |
| `dust_hard_organic_carbon_ratio` | `parm_hPOC_dust_ratio` | 0.01 g C / g = 0.01 × 10⁶ / 12.01 | mmol C / kg |
| `hard_dust_fraction` | `dust%gamma` | 0.98 | - |
| `dissolution_length` | `parm_POC_diss`, `parm_SiO2_diss`, `dust%diss` | `POC` 100, `PSi` 650, `soft_dust` 400, `hard_dust` 1.2 × 10⁶ (`DECAY_HardDust`) | m |

The depths and factors of ``s`` are MARBL's `parm_scalelen_z` and `parm_scalelen_vals`, and ``O_{hi}``, ``O_{lo}`` and ``o`` its `o2_sf_o2_range_hi`, `o2_sf_o2_range_lo` and `o2_sf_val_lo_o2`. MARBL's `parm_SiO2_gamma` is zero, so its biogenic silica has no hard class.

The `semi_labile_light_threshold` (1 W m⁻²), `photodegradation_light_coefficient` (0.4373) and `photodegradation_reference_depth` (10 m) are literals in MARBL's `compute_dissolved_organic_matter`.
The `photodegradation_rate` ``\phi_0`` is MARBL's `DOMr_reminR_photo`, 1 / 18 years. MARBL has no sinking speed or remineralisation rate of the particles, so `sinking_speed` (10 m/day) and `particulate_remineralisation_rate` (5.88 × 10⁻⁷ s⁻¹) are those of a single-class [`DissolvedParticulate`](@ref).
