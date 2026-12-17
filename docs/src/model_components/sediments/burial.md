# [Burial sediment](@id burial_sediment)

`BurialSediment` is a sediment without a state of its own for phosphorus based [`NutrientsPlanktonDetritus`](@ref) models, such as [`MITgcmDIC`](@ref), whose particles sink implicitly out of an open bottom.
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
With `seawater_conversion = nothing` the temperature and salinity are used as they are, with the hydrostatic pressure.
With replicates of the carbonate system the floor flux is shared and each replicate is buried according to its own ``\Omega_{calcite}``.

### Iron

The iron of the organic matter remineralised at the floor is released with it, at the plankton's iron to phosphorus ratio ``R_{FeP}`` (zero with an [`IronQuota`](@ref), which puts all of the organic iron in the particulate iron).
The rest of the iron reaching the floor is that of the buried organic matter and, where [`SimpleIron`](@ref) has sinking particulate iron, its floor flux ``F_{PFe}``.
The fraction ``f_{Fe}`` of it is returned to the floor cell and the rest is buried:

```math
\frac{\partial Fe}{\partial t} = \frac{R_{FeP}F_r + f_{Fe}\left(R_{FeP}EF_P + F_{PFe}\right)}{\Delta z}.
```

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

The parameters are stored as `Ref`s, so they can be changed while a simulation runs, for example to tune the burial to balance a river source:

```julia
sediment.particulate_burial_coefficient[] = 0.4
```

## Model conservations

Phosphorus, carbon, alkalinity and iron leave the model only through the burial, which [`burial_diagnostics`](@ref) returns as maps along with the floor fluxes and the floor ``\Omega_{calcite}``.

## Model compatibility

The sediment needs:
- [`DissolvedParticulate`](@ref) detritus with a particulate class `POP`, sinking implicitly with an open bottom or explicitly;
- [`ImplicitCalciumCarbonate`](@ref) inorganic carbon with an open bottom;
- the temperature `T` and salinity `S` among the model's tracers.

It throws an error when the tendencies are first computed, which is when the model is built, if one of these is missing.
The oxygen and iron terms are added where the model has those components.

```julia
grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 2000))

biogeochemistry = MITgcmDIC(grid;
                            implicit_sinking = true,
                            inorganic_carbon = ImplicitCalciumCarbonate(grid),
                            sediment = BurialSediment(grid))

model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), advection = nothing)
```
