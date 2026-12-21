# [Burial sediment](@id burial_sediment)

`BurialSediment` is a sediment without a state of its own for phosphorus based [`NutrientsPlanktonDetritus`](@ref) models, such as [`MITgcmDIC`](@ref), and for those with MARBL's implicitly sinking [`MultiElementRefractoryDissolvedParticulate`](@ref) detritus, whose particles sink out of an open bottom.
It takes up everything those models send through the floor (the particulate organic phosphorus, the calcium carbonate with the hard organic matter it carries, and the particulate iron), buries part of it following MARBL (`marbl_interior_tendency_mod.F90`), and returns the rest to the floor cell.
What is buried leaves the model, so over long integrations it has to be balanced by an external source such as rivers.

Unlike the [`BiogeochemicalSediment`](@ref sediment) models it is not time stepped and tracks no fields: it adds tendencies to the floor cell directly from the floor fluxes which the components store.

## Model equations

### Organic matter

The organic phosphorus reaching the floor is the detritus' flux and the hard organic matter carried by the calcium carbonate,

```math
F_P = F_{POP} + \frac{R_{hC}}{R_{CP}}F_{CaCO_3},
```

where ``R_{hC}`` is the `hard_organic_carbon_ratio` of [`ImplicitCalciumCarbonate`](@ref) and ``R_{CP}`` the plankton's carbon to phosphorus ratio.
The fraction of it which is buried is that of [RemineralisationFraction](@citet) with a cap,

```math
E = \min\left(E_{max}, a + b\left(\frac{F_C}{h + F_C}\right)^2\right),
```

where ``F_C = R_{CP}F_P`` is the organic carbon reaching the floor.
The rest, ``F_r = (1 - E)F_P``, is remineralised in the floor cell of thickness ``\Delta z``:

```math
\frac{\partial PO_4}{\partial t} = \frac{F_r}{\Delta z},\quad
\frac{\partial DIC}{\partial t} = \frac{R_{CP}F_r}{\Delta z},\quad
\frac{\partial Alk}{\partial t} = -\frac{(R_{NP} + 1)F_r}{\Delta z},\quad
\frac{\partial O_2}{\partial t} = -\gamma(O_2)\frac{R_{OP}F_r}{\Delta z},
```

where ``R_{OP}`` is the sum of the [`Oxygen`](@ref) component's two ratios times ``R_{CP}``, as for the remineralisation in the water, and ``\gamma`` is its ramp at the `low_oxygen_limit` (1 without one).

### Calcium carbonate

The calcium carbonate reaching the floor, ``F_{CaCO_3}`` (the sum of the classes of [`ImplicitCalciumCarbonate`](@ref)), is buried where the bottom water is saturated enough with calcite and dissolves in the floor cell elsewhere:

```math
B_{CaCO_3} = \begin{cases} f_{sat}F_{CaCO_3} & \Omega_{calcite} > \Omega_{crit},\\ 0 & \text{otherwise,}\end{cases}
\qquad
\frac{\partial DIC}{\partial t} = \frac{F_{CaCO_3} - B_{CaCO_3}}{\Delta z},\quad
\frac{\partial Alk}{\partial t} = 2\frac{F_{CaCO_3} - B_{CaCO_3}}{\Delta z}.
```

``\Omega_{calcite}`` is diagnosed in the floor cell with the sediment's `carbon_chemistry`, at the bottom face of the floor cell.
By default (`seawater_conversion = TEOS10Conversion()`) the model's temperature and salinity are taken to be Conservative Temperature and Absolute Salinity: they are converted to the in-situ temperature and practical salinity (``S_A \times 35 / 35.16504``) which the carbon chemistry takes, and the pressure is the TEOS-10 sea pressure at the floor's depth and latitude (the equator on a rectilinear grid).
With `seawater_conversion = nothing` the temperature and salinity are used as they are, with the hydrostatic pressure or, where the model has a `pressure` field (bar) among its auxiliary fields, its value at the floor cell's centre.
With replicates of the carbonate system the floor flux is shared and each replicate is buried according to its own ``\Omega_{calcite}``.

### Iron

The iron of the organic matter remineralised at the floor is released with it, at the plankton's iron to phosphorus ratio ``R_{FeP}`` (zero with an [`IronQuota`](@ref), which puts all of the organic iron in the particulate iron).
The rest of the iron reaching the floor is that of the buried organic matter and, where [`SimpleIron`](@ref) has sinking particulate iron, its floor flux ``F_{PFe}``.
The fraction ``f_{Fe}`` of it is returned to the floor cell and the rest is buried:

```math
\frac{\partial Fe}{\partial t} = \frac{R_{FeP}F_r + f_{Fe}\left(R_{FeP}EF_P + F_{PFe}\right)}{\Delta z}.
```

### Multi-element detritus

With implicitly sinking [`MultiElementRefractoryDissolvedParticulate`](@ref) detritus the floor fluxes of its classes, ``F_{POC}`` (which includes the organic carbon carried by the minerals), ``F_{POP}`` and ``F_{PSi}``, are each buried in part as MARBL buries them,

```math
B_{POC} = \min\left(E_{max}, c_C E(F_{POC})\right)F_{POC},\quad
B_{POP} = \min\left(E_{max}, c_P E(F_{POC})\right)F_{POP},\quad
B_{PSi} = \min\left(E_{Si}, c_{Si}\,e(F_{PSi})\right)F_{PSi},
```

where ``E(F) = a + b\left(F / (h + F)\right)^2``, ``B_{POP} = 0`` where no organic carbon arrives, and ``e`` is 0.2 where the opal flux exceeds 2 mmol Si m⁻² d⁻¹ and 0.04 elsewhere.
When the biogeochemical state is updated the rest, ``(F_X - B_X)/\Delta z``, is added to the floor cell's remineralisation of each class, so the water column releases it as it does any other remineralisation: to the nutrients, the inorganic carbon and alkalinity, the refractory dissolved organic matter and the ligand, taking oxygen or nitrate.
The nitrogen is carried by the carbon at the plankton's ratio ``R_{NC}``, and of the nitrogen of the buried carbon only the fraction ``c_N`` is buried: the rest, ``(1 - c_N)R_{NC}B_{POC}``, is released to the ammonium and refractory dissolved organic nitrogen as the particulate nitrogen is.
The particulate iron and the dust reaching the floor are buried (but for ``f_{Fe}``), and the calcium carbonate is buried as above.

With a `sedimentary_denitrification_coefficient` ``c_D`` the floor cell also has MARBL's sedimentary denitrification and remineralisation by other oxidants,

```math
D = c_D F_{POC}\left(0.06 + 0.19 \times 0.99^{O_2 - NO_3}\right),\quad
R = \begin{cases} F_{POC} - B_{POC} - r_{CN}D & O_2 < 1\,\text{mmol m}^{-3},\\ \min\left(\min(0.1 + F'_{POC}, 0.5)(F_{POC} - B_{POC}), F_{POC} - B_{POC} - r_{CN}D\right) & \text{otherwise,}\end{cases}
```

where ``F'_{POC}`` is the floor flux in mmol C cm⁻² yr⁻¹ and ``r_{CN}`` the [`Oxygen`](@ref) component's `denitrification_carbon_nitrogen_ratio`.
They take the place of the water column's denitrification and oxygen consumption in the floor cell: with ``\gamma`` the fraction of the oxygen demand taken from the oxygen (the component's ramp between its `low_oxygen_limit` and `low_oxygen_width`),

```math
\frac{\partial NO_3}{\partial t} = \frac{(1 - \gamma)(R / r_{CN} + D) - D}{\Delta z},\quad
\frac{\partial O_2}{\partial t} = s\gamma r_{O}\frac{r_{CN}D + R}{\Delta z},
```

and the alkalinity changes with the nitrate and ammonium, where ``r_O`` is the component's `production_oxygen_carbon_ratio` and ``s`` its `oxygen_consumption_scale_factor`.
As in MARBL, where the water column's denitrification and ``D`` would together take more than the nitrate over the component's `nitrate_depletion_timescale`, both are scaled by the factor which makes their sum that, and the nitrate and oxygen above are computed from the scaled values.

### Parameter variable names

| Symbol              | Variable name                        | Default        | Units           |
|---------------------|--------------------------------------|----------------|-----------------|
| ``a``               | `particulate_burial_intercept`       | 0.013          | -               |
| ``b``               | `particulate_burial_coefficient`     | 0.53           | -               |
| ``h``               | `particulate_burial_half_saturation` | 7 / day        | mmol C / m² / s |
| ``E_{max}``         | `maximum_organic_burial_fraction`    | 0.8            | -               |
| ``\Omega_{crit}``   | `calcite_saturation_threshold`       | 0.89           | -               |
| ``f_{sat}``         | `saturated_calcite_burial_fraction`  | 1              | -               |
| ``f_{Fe}``          | `iron_return_fraction`               | 0              | -               |
| ``c_C``             | `organic_carbon_burial_coefficient`  | 1 (MARBL's `POC_bury_coeff`: 2.54) | - |
| ``c_N``             | `organic_nitrogen_burial_coefficient` | 1 (MARBL's `PON_bury_coeff`: 0.5) | - |
| ``c_P``             | `organic_phosphorus_burial_coefficient` | 1 (MARBL's `POP_bury_coeff`: 0.36) | - |
| ``c_{Si}``          | `silica_burial_coefficient`          | 1 (MARBL's `bSi_bury_coeff`: 1.53) | - |
| ``E_{Si}``          | `maximum_silica_burial_fraction`     | 1 (MARBL's `bSi_bury_frac_max`) | - |
| ``c_D``             | `sedimentary_denitrification_coefficient` | `nothing`, for neither ``D`` nor ``R`` (MARBL's `parm_sed_denitrif_coeff`: 1) | mol N / mol C |

``c_P`` also scales the burial fraction ``E`` of the phosphorus based configuration.

The parameters from ``a`` to ``f_{Fe}`` are stored as `Ref`s, so they can be changed while a simulation runs, for example to tune the burial to balance a river source (`sediment.particulate_burial_coefficient[] = 0.4`). Those from ``c_C`` on are stored as the numbers given; to change one while a simulation runs give it as a `Ref` (`organic_carbon_burial_coefficient = Ref(2.54)`). Whether there is a `sedimentary_denitrification_coefficient` is fixed when the sediment is built.

## Model conservations

Phosphorus, carbon, alkalinity and iron leave the model only through the burial, which [`burial_diagnostics`](@ref) returns as maps along with the floor fluxes and the floor ``\Omega_{calcite}``.

With multi-element detritus carbon, nitrogen, phosphorus, silicon and iron leave only through the burial and, for nitrogen, the sedimentary denitrification.
[`burial_diagnostics`](@ref) then returns, in mmol m⁻² s⁻¹, positive out of the ocean:

| Diagnostic | Flux |
|------------|------|
| `POC_floor_flux`, `POC_burial` | ``F_{POC}``, ``B_{POC}`` |
| `PON_floor_flux`, `PON_burial` | ``R_{NC}F_{POC}``, ``c_N R_{NC}B_{POC}`` |
| `POP_floor_flux`, `POP_burial` | ``F_{POP}``, ``B_{POP}`` |
| `PSi_floor_flux`, `PSi_burial` | ``F_{PSi}``, ``B_{PSi}`` |
| `PFe_floor_flux`, `Fe_burial` | ``F_{PFe}``, ``(1 - f_{Fe})(R_{FeC}B_{POC} + F_{PFe})``, where the model has iron |
| `sedimentary_denitrification`, `other_remineralisation` | ``D`` and ``R``, with a `sedimentary_denitrification_coefficient` |
| `CaCO₃_floor_flux`, `CaCO₃_burial`, `Ω_calcite` | as for the phosphorus based configuration, for each replicate |

The buried fluxes are computed by the same functions as the tendencies, so the sum of an element's buried fluxes is what its column inventory loses.

## Model compatibility

The sediment needs:
- [`DissolvedParticulate`](@ref) detritus with a particulate class `POP`, sinking implicitly with an open bottom or explicitly, or implicitly sinking [`MultiElementRefractoryDissolvedParticulate`](@ref) detritus with [`NitrateAmmonia`](@ref) nutrients;
- [`ImplicitCalciumCarbonate`](@ref) inorganic carbon with an open bottom;
- the temperature `T` and salinity `S` among the model's tracers.

The oxygen and iron terms are added where the model has those components.

```@example burial
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 2000))

biogeochemistry = MITgcmDIC(grid;
                            implicit_sinking = true,
                            inorganic_carbon = ImplicitCalciumCarbonate(grid),
                            sediment = BurialSediment(grid))

model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), advection = nothing)

model.biogeochemistry.sediment
```

MARBL's burial, for MARBL's [`MultiElementRefractoryDissolvedParticulate`](@ref) detritus and an [`Oxygen`](@ref) component with its denitrification, is

```@example burial
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 2000))

BurialSediment(grid; organic_carbon_burial_coefficient = 2.54,
                     organic_nitrogen_burial_coefficient = 0.5,
                     organic_phosphorus_burial_coefficient = 0.36,
                     silica_burial_coefficient = 1.53,
                     sedimentary_denitrification_coefficient = 1)
```
