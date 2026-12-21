# [MultiElementRefractoryDissolvedParticulate](@id multi_element_detritus)

[`MultiElementRefractoryDissolvedParticulate`](@ref) is a detritus component for the `detritus` slot of a [`NutrientsPlanktonDetritus`](@ref npd_framework) model which follows the dissolved and particulate organic matter of MARBL ([Long2021](@citet); `marbl_interior_tendency_mod.F90`, tag `cesm2.2-n00`). It tracks dissolved organic carbon, nitrogen and phosphorus, each in a semi-labile (`DOC`, `DON`, `DOP`) and a refractory (`rDOC`, `rDON`, `rDOP`) pool, and sinking particulate organic carbon and phosphorus (`POC`, `POP`).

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

The particulate organic carbon and phosphorus are produced from the plankton's solid waste and either sink explicitly and remineralise at a constant rate, or (with `implicit_sinking = true`) are not tracers and are sunk and remineralised down each column over a dissolution length by an [`ImplicitSinking`](@ref). The particulate nitrogen, iron and silicon are carried by the particulate organic carbon at the plankton's ratios to carbon, and released as it remineralises; there is no dissolved organic iron or silicon, so the iron and silicon of the plankton's dissolved waste go straight to the nutrients. With a [`CarbonateSystem`](@ref) the calcium carbonate carried by the plankton's waste dissolves with the dissolved waste and as the particulate organic carbon remineralises.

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

## Parameters

The defaults are MARBL's (`marbl_settings_mod.F90`, with years of 365 days):

| Keyword | MARBL name | Keys and values | Units |
|---------|------------|-----------------|-------|
| `semi_labile_light_remineralisation_rates` | `DOx_reminR_light` | `DOC` 1 / 15 years, `DON` 1 / 15 years, `DOP` 1 / 60 years | s⁻¹ |
| `semi_labile_dark_remineralisation_rates` | `DOx_reminR_dark` | `DOC` 1 / 6 years, `DON` 1 / 5.5 years, `DOP` 1 / 4.5 years | s⁻¹ |
| `refractory_remineralisation_rates` | `DOxr_reminR0` | `rDOC` 1 / 16000 years, `rDON` 1 / 9500 years, `rDOP` 1 / 5500 years | s⁻¹ |
| `refractory_production_fractions` | `DOxprod_refract` | `rDOC` 0.01, `rDON` 0.0115, `rDOP` 0.003 | - |
| `refractory_particulate_remineralisation_fractions` | `POxremin_refract` | `POC` 0.01 × 0.06, `PON` 0.0115 × 0.03, `POP` 0.003 × 0.06 | - |

The `semi_labile_light_threshold` (1 W m⁻²), `photodegradation_light_coefficient` (0.4373) and `photodegradation_reference_depth` (10 m) are literals in MARBL's `compute_dissolved_organic_matter`.
The `photodegradation_rate` ``\phi_0`` is MARBL's `DOMr_reminR_photo`, 1 / 18 years. MARBL has no explicit sinking speed or single dissolution length, so `sinking_speed` (10 m/day) and `particulate_remineralisation_rate` (5.88 × 10⁻⁷ s⁻¹), whose ratio is the default `dissolution_length`, are those of a single-class [`DissolvedParticulate`](@ref).
