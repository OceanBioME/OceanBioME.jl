# [Nutrients-Plankton-Detritus framework](@id npd_framework)

The Nutrient-Plankton-Detritus framework allows biogeochemical models to be built from shared components. Individual biogeochemical models like [LOBSTER](@ref LOBSTER) or [NPZD](@ref NPZD) can be thought of as 'recipes' that combine these ingredients in different ways. 

The framework includes five component types: Nutrients, Plankton (including phytoplankton and zooplankton), Detritus, Inorganic Carbon, and Oxygen. This framework is extremely flexible. Models built using this framework don't need to use all of these component types, but they can also include mutiple components. For example, multiple nutrient and phytoplankton types can be used in the biogeochemical model and it is even possible not to include explicit phytoplankton (as in [ImplicitBiology](@ref ImplicitBiology)). This framework allows biogeochemical models to be highly composable, and greatly aids development of new biogeochemical models. For a step-by-step guide to creating a new biogeochemical model using the Nutrient-Plankton-Detritus framework, see [Implementing new models](@ref model_implementation).

The `NutrientsPlanktonDetritus` framework organises the biogeochemistry into five component types. Biogeochemical models must specify which of the existing types are used for each component (or use the default of `nothing` in the case of Inorganic Carbon and Oxygen).

| Component | Keyword | Available types |
|------|---------|-----------------|
| Nutrients | `nutrients` | `Nutrients` (constructed with `NitrateAmmonia`, `N`, `PO₄`, `Fe`, or `Si` sub-components) |
| Plankton | `plankton` | `Abiotic`, `ImplicitProductivity`, `PhytoZoo`, `ManyPhytoZoo` |
| Detritus | `detritus` | `InstantRemineralisationDetritus`, `Detritus`, `DissolvedParticulate`, `CarbonNitrogenDissolvedParticulate`, `MultiElementRefractoryDissolvedParticulate` |
| Inorganic Carbon | `inorganic_carbon` | `nothing` (default), `CarbonateSystem` |
| Oxygen | `oxygen` | `nothing` (default), `Oxygen` |

## Component structure

Components fall into two categories: **configuration objects** that hold scalar parameters and specify which tracers to include, and **spatial components** that may also hold grid-aligned fields (for example, sinking velocities). The `grid` argument to `NutrientsPlanktonDetritus(grid; ...)` is always required to build the full model; individual components only need `grid` when they configure such fields.

### Nutrients

[`Nutrients`](@ref) groups the inorganic nutrient pools that can limit plankton growth. It has four fixed slots — nitrogen, phosphate, iron, and silicate — each of which may be `nothing` (that nutrient is not tracked) or one of the types below. `Nutrients` stores only scalar parameters and does not require `grid`; the actual tracer fields are created when the model is assembled.

When using positional arguments, the four slots are passed in order: `Nutrients(nitrogen, phosphate, iron, silicate)`. The keyword `nothing` can be used to omit any of the nutrients. For example, `Nutrients(NitrateAmmonia(), PO₄, Fe, nothing)` tracks nitrate, ammonia, phosphate, and iron, but not silicate.

- **`N`** — a single combined nitrogen tracer (`N`).
- **`NitrateAmmonia`** — separate nitrate and ammonia tracers (`NO₃`, `NH₄`) with nitrification between them, at `nitrification_rate` (1/s; MARBL's `parm_kappa_nitrif` is 0.06 per day). With a `nitrification_light_limit` (W/m²; MARBL's `parm_nitrif_par_lim` is 1) nitrification stops in the light, as in MARBL's `compute_nitrif`: in each cell (and each [sub-column](@ref light)) the fraction of the nitrification which remains is
  ```math
  \begin{cases} 0 & PAR_{bottom} \geq PAR_{lim}, \\ 1 & PAR_{top} \leq PAR_{lim}, \\ \ln\left(PAR_{bottom} / PAR_{lim}\right) / \ln\left(PAR_{bottom} / PAR_{top}\right) & \text{otherwise}, \end{cases}
  ```
  where ``PAR_{top}`` and ``PAR_{bottom}`` are the light at the top and bottom faces of the cell, so the light attenuation model must record ``PAR`` at the cell faces (an `interface_field`); building the model with one which does not throws an `ArgumentError`. With a [`HyperbolicLightInhibition`](@ref) instead the nitrification is multiplied by ``1 / (1 + PAR / PAR_{1/2})``, as in PISCES. Two further options are off by default:
  - `oxygen_limited_nitrification = true` multiplies the nitrification by ``1 - a``, where ``a = 1 - f`` is the oxygen component's anoxic fraction (see the oxygen component below; zero without one).
  - `anammox_nitrate_ratio` (``r_a``, mol N / mol N) adds the oxidation of ammonium with nitrate where there is no oxygen, ``A = \max(0, \min(a \lambda NH_4, (NO_3 - N_{res}) / (r_a \tau)))`` at the nitrification rate ``\lambda``, which the light does not reduce and which takes ``r_a A`` nitrate, the nitrogen of both being lost. ``\tau`` and ``N_{res}`` are the oxygen component's `nitrate_depletion_timescale` and `residual_nitrate`. PISCES's `p4z_rem` (`p4zrem.F90:157-166`, NEMO 4.2) has both options.
  - `nitrogen_fixation`, an [`ImplicitNitrogenFixation`](@ref), releases the nitrogen fixed from N₂ by implicit diazotrophs as ammonium, less what the detritus takes into organic matter. Its rate is PISCES's (`p4z_sed`, `p4zsed.F90`, NEMO 4.2), which depends on the temperature, light, ammonium, nitrate, iron and phosphate.
- **`PO₄`** — a phosphate tracer.
- **`Fe`** — an iron tracer.
- **`Si`** — a silicate tracer.

### Plankton

Phytoplankton and zooplankton are grouped together in the `Plankton` component. The available component types for building biogeochemical models using the NPD framework are:

- **`Abiotic`** (default) — phytoplankton and zooplankton are not explicitly tracked. Adds no tracers and produces no biological source or sink terms. Useful for purely abiotic experiments (for example, carbonate chemistry without biology).
- **`ImplicitProductivity`** — nutrient- and light-limited community productivity with no explicit plankton biomass (used by [`ImplicitBiology`](@ref ImplicitBiology)).
- **`PhytoZoo`** — explicit phytoplankton (`P`) and zooplankton (`Z`) with growth, grazing, and loss terms (used by [`LOBSTER`](@ref LOBSTER) and [`NPZD`](@ref NPZD)). Call `PhytoZoo(grid; ...)` to configure sinking-velocity fields on the grid; call `PhytoZoo(; ...)` without `grid` when sinking is not needed (for example, in a box model).

### Detritus

There are several options for handling detritus in the NPD constructor. Detritus can be treated implicitly by assuming that organic waste is instantly remineralised and made available in the dissolved inorganic nutrient pool. Detritus in dissolved and particulate forms can also be tracked explicitly with varying degrees of complexity.

- **`InstantRemineralisationDetritus`** (default) — detritus is not explicitly tracked as a tracer. Instead, the model returns plankton waste straight into the inorganic nutrient pool. Useful for closed-budget box models.
- **`Detritus`** — a single sinking detritus pool (`D`); requires `grid` as an argument to configure sinking speeds.
- **`DissolvedParticulate`** — configurable dissolved and particulate organic pools (for example, `DOM`, `sPOM`, `bPOM`); requires `grid` to configure particulate sinking speeds. The classes can aggregate and fragment into each other, and their remineralisation rates and sinking speeds can vary; see [detritus class transfers](@ref detritus_class_transfers).
- **`CarbonNitrogenDissolvedParticulate`** — variable-Redfield carbon and nitrogen tracked separately in dissolved, small-particulate, and large-particulate pools (`DON`, `DOC`, `sPON`, `sPOC`, `bPON`, `bPOC`); requires `grid`.
- **`MultiElementRefractoryDissolvedParticulate`** — MARBL's semi-labile and refractory dissolved organic carbon, nitrogen and phosphorus (`DOC`, `DON`, `DOP`, `rDOC`, `rDON`, `rDOP`) and sinking particulate organic carbon and phosphorus (`POC`, `POP`); requires `grid` and a light attenuation model which records `PAR` at the cell faces. See the [multi-element detritus](@ref multi_element_detritus) page.

### Inorganic carbon

The `Inorganic Carbon` component can be used to enable carbon chemistry. This component can be used with or without explicit biology.

- **`nothing`** (default) — inorganic carbon is not tracked.
- **`CarbonateSystem`** — dissolved inorganic carbon and alkalinity (`DIC`, `Alk`), driven by primary production, remineralisation, and implicit calcite production/dissolution.

By default the alkalinity changes with the phosphate which the plankton take up and release alongside nitrogen, at their phosphate to nitrogen ratio ``R_{P:N}``: it rises by ``1 + R_{P:N}`` for each nitrate taken up and falls by ``1 - R_{P:N}`` for each ammonium. With `nitrogen_only_alkalinity = true` (a keyword of `CarbonateSystem`, `ImplicitCalciumCarbonate` and `ExplicitCalciumCarbonate`) there is no phosphate term, as in MARBL, where the alkalinity changes by ``-\partial_t NO_3 + \partial_t NH_4`` and twice the net dissolution of calcium carbonate. Denitrification moves no phosphate, so it raises the alkalinity by one for each nitrate lost in both forms.

### Oxygen

The `Oxygen` component can be used to track dissolved oxygen.

- **`nothing`** (default) — oxygen is not tracked.
- **`Oxygen`** — an oxygen tracer (`O₂`) produced by photosynthesis and consumed by remineralisation and nitrification. Oxygen is one-way coupled, meaning that the current implementation of biology does not depend on oxygen, except through denitrification.

With [`NitrateAmmonia`](@ref) nutrients the oxygen evolves like

```math
\frac{\partial O_2}{\partial t} = R_P \, PP + R_N \left(U_{NO_3} + F_{N_2}\right) + (R_{fix} - R_P) \, C_{N_2} - s \left[R_P \left(f_P C_{plankton} + f C_{detritus}\right) + f_N R_N \, nitrification\right],
```

where ``PP`` is the primary production (in carbon), ``U_{NO_3}`` the nitrate taken up (for a plankton which fixes nitrogen, the nitrogen of the carbon it fixes with nitrate at its nitrogen to carbon ratio), ``C_{N_2}`` the carbon fixed with nitrogen from N₂ (zero unless the plankton fix nitrogen, as [`ManyPhytoZoo`](@ref)'s diazotrophs do), ``F_{N_2}`` the nitrogen fixed by `NitrateAmmonia`'s `nitrogen_fixation`, which produces the oxygen its nitrification will take, ``R_{fix}`` is `nitrogen_fixation_oxygen_carbon_ratio` (by default ``R_P``), ``C_{plankton}`` and ``C_{detritus}`` the carbon remineralised by the plankton and the detritus, ``R_P`` is `production_oxygen_carbon_ratio` and ``R_N`` is the O₂ taken per nitrogen nitrified: `nitrification_oxygen_nitrogen_ratio`, or when that is not given `nitrification_oxygen_carbon_ratio` times the plankton's carbon to nitrogen ratio. With other nutrients the nitrogen taken up is counted as nitrate and the nitrogen remineralised is nitrified at once. The other terms are options which are off by default:

- `low_oxygen_limit` (``O_{min}``, mmol O₂/m³) and `low_oxygen_width` (``\Delta O``, by default equal to the limit) reduce the consumption where the oxygen is low: ``f = \min(\max((O_2 - O_{min}) / \Delta O, 0), 1)``. The remineralisation itself is not changed. With a width or denitrification and no limit the limit is zero, and with no width ``f`` is one above the limit and zero at and below it.
- `low_oxygen_half_saturation` (``K``, mmol O₂/m³) makes the rise hyperbolic: ``1 - f = \min(\max((O_{min} + \Delta O - O_2) / \Delta O \times (K + O_{min}) / (K + O_2), 0), 1)``, which is PISCES's `nitrfac` (`p4zint.F90`, NEMO 4.2), ``\min(\max(0.4 (6 - O_2) / (oxymin + O_2), 0), 1)`` in μmol O₂/L, with ``O_{min} = (2.4 - oxymin) / 1.4``, ``\Delta O = 6 - O_{min}`` and ``K = oxymin``.
- `limit_nitrification_oxygen = true` also reduces the oxygen taken by nitrification, ``f_N = f``; otherwise ``f_N = 1``.
- `limit_plankton_oxygen = false` leaves the oxygen taken by the plankton's remineralisation unreduced, ``f_P = 1``, as in PISCES; otherwise ``f_P = f``.
- `oxygen_consumption_scale_factor` (``s``), a number or a field, multiplies the consumption.
- `denitrification_carbon_nitrogen_ratio` (``R_{denit}``, mol C / mol N) turns on denitrification, which needs [`NitrateAmmonia`](@ref) nutrients. The part of the detritus' carbon remineralisation which takes no oxygen takes nitrate instead,
  ```math
  denitrification = \min\left((1 - f) \frac{C_{detritus}}{R_{denit}}, \frac{\max(NO_3, 0)}{\tau}\right),
  ```
  where ``\tau`` is `nitrate_depletion_timescale`. The nitrate is lost from the model (there is no N₂ tracer), so nitrogen is then not conserved.
- `residual_nitrate` (``N_{res}``, mmol N/m³) is the nitrate which denitrification and anammox leave: they take no more than ``\max(NO_3 - N_{res}, 0) / \tau``.
- `denitrification_nitrate_threshold` (``N_{min}``, mmol N/m³) multiplies the first term of the denitrification by ``1 - \min(\max((N_{min} - NO_3) / (N_{min} + NO_3), 0), 1)``, PISCES's `1 - nitrfac2`; the rest of the remineralisation which takes no oxygen takes no nitrate either.

These are the terms of MARBL's `compute_denitrif` and `compute_local_tendencies` (`marbl_interior_tendency_mod.F90`, tag `cesm2.2-n00`) without its sediment, and MARBL's values are not the defaults:

```@example oxygen
using OceanBioME
using Oceananigans.Units

oxygen = Oxygen(; production_oxygen_carbon_ratio = 138 / 117,           # 1 / parm_Remin_D_C_O2
                  nitrogen_fixation_oxygen_carbon_ratio = 150 / 117,    # 1 / parm_Red_D_C_O2_diaz
                  nitrification_oxygen_nitrogen_ratio = 2,
                  low_oxygen_limit = 5,                                 # parm_o2_min
                  low_oxygen_width = 5,                                 # parm_o2_min_delta
                  limit_nitrification_oxygen = true,
                  denitrification_carbon_nitrogen_ratio = 117 / 136,    # denitrif_C_N
                  nitrate_depletion_timescale = 10days)

nitrogen = NitrateAmmonia(; nitrification_rate = 0.06 / day,           # parm_kappa_nitrif
                            nitrification_light_limit = 1)              # parm_nitrif_par_lim

inorganic_carbon = CarbonateSystem(; nitrogen_only_alkalinity = true)
nothing # hide
```

The same options reproduce the nitrogen and oxygen terms of standard PISCES in NEMO 4.2 (`p4zint.F90`, `p4zrem.F90`, `p4zprod.F90`, `p4zmicro.F90`, `p4zmeso.F90` and `p4zsed.F90`; values from `namelist_pisces_ref` and `trcini_pisces.F90`). PISCES's concentrations are in mol/L, and its nitrate, ammonium and phosphate in carbon units, so ``1`` mol C/L of nitrate is ``10^6 \times 16 / 117`` mmol N/m³ and of phosphate ``10^6 / 117`` mmol P/m³:

```@example oxygen
rno3 = 16 / 117   # mol N / mol C
o2ut = 138 / 117  # mol O₂ / mol C
o2nit = 32 / 117  # mol O₂ / mol C, O₂ / (nitrogen as carbon) nitrified
rdenit = ((o2ut + o2nit) * 0.80 - rno3 - rno3 * 0.60) / rno3 # nitrate (as carbon) / carbon denitrified
oxymin = 1        # μmol O₂ / L = mmol O₂ / m³
limit = (0.4 * 6 - oxymin) / 1.4

oxygen = Oxygen(; production_oxygen_carbon_ratio = o2ut,
                  nitrification_oxygen_nitrogen_ratio = o2nit / rno3,
                  low_oxygen_limit = limit,
                  low_oxygen_width = 6 - limit,
                  low_oxygen_half_saturation = oxymin,
                  limit_plankton_oxygen = false,
                  denitrification_carbon_nitrogen_ratio = 1 / (rno3 * rdenit),
                  denitrification_nitrate_threshold = 1e-6 * 1e6 * rno3, # 1e-6 mol C / L
                  nitrate_depletion_timescale = 1hour,                 # the time step
                  residual_nitrate = 1e6 * rno3 * eps(1.0) / 2)        # rtrn

nitrogen = NitrateAmmonia(; nitrification_rate = 0.05 / day,                         # nitrif
                            nitrification_light_limit = HyperbolicLightInhibition(), # emoy
                            oxygen_limited_nitrification = true,
                            anammox_nitrate_ratio = 3 / 5,                           # rdenita
                            nitrogen_fixation = ImplicitNitrogenFixation())
nothing # hide
```

The `light` of the `HyperbolicLightInhibition` should be the PAR averaged over the mixed layer (PISCES's `emoy`, a [`MixedLayerProperties`](@ref) given as the `light`, see below) and that
of the `ImplicitNitrogenFixation` the daily mean PAR (`etot_ndcy`), and both take PISCES's sea ice concentration
`fr_i` as their `sea_ice_concentration`. The fixed nitrogen becomes ammonium less what the detritus takes into organic
matter through its `fixed_organic_matter`, which in PISCES is two thirds with the carbon, phosphate and iron that go
with it. The oxygen taken by the remineralisation is not limited to the oxygen there is in a time step, as PISCES's is
(`p4zrem.F90:118`), which in PISCES also limits the remineralisation.

### Column properties

Some components read properties of each water column: [`MixedLayerProperties`](@ref) (the mixed layer depth, diagnosed from the buoyancy or prescribed, the mean of fields over the mixed layer, and a shear rate which is lower below it), [`EuphoticDepth`](@ref) (the depth of the bottom of the deepest cell whose light is above a fraction of the surface light or a fixed level) and [`DayLength`](@ref). Each component is given the ones it reads, and components may be given the same one. Each component updates the ones it holds at the start of its own state update, and each is computed only once in each update of the model's state, after the light. One held only inside a function of your own (such as a sinking speed) is not updated by the model, so update it yourself.

With the definitions of PISCES (NEMO 4.2), for its mixed layer depth `hmld`, the light averaged over it (`emoy`, `enanom` and `ediatm`, which PISCES averages only down to the depth where its light becomes negligible, about 2350 m), its euphotic depth `heup_01`, its shear rate `xdiss` and its day length `strn`, the nitrification and the aggregation of particles read the same mixed layer:

```@example column_properties
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = 50, z = (-200, 0), topology = (Flat, Flat, Bounded))

mixed_layer = MixedLayerProperties(grid; averaged_fields = (:PAR, :PAR₁, :PAR₂, :PAR₃), maximum_averaging_depth = 2350)
euphotic_depth = EuphoticDepth(grid; light_level = 0.1)
day_length = DayLength(grid; latitude = 31.5)

nitrogen = NitrateAmmonia(; nitrification_light_limit = HyperbolicLightInhibition(; light = mixed_layer))
aggregation = ClassTransfers(AggregationTerm(source = :POC, partner = :POC, destination = :GOC, shear_coefficient = 1e-7);
                             shear = mixed_layer)
```

Users can over-ride the default parameters for any component by optionally passing in parameter values. Not all parameters need to be specified.  Any parameters that are not specified will be set to the default value.


## Preset constructors

For common configurations, convenience constructors assemble the components using the 'recipe' for that biogeochemical model with default parameters. You can build each biogeochemical model with default parameters simply by passing the model grid as an argument:

- `LOBSTER(grid)` — medium-complexity model with phytoplankton, zooplankton, nitrate, ammonia, and dissolved/particulate detritus. See the [LOBSTER](@ref LOBSTER) page.
- `NPZD(grid)` — simple four-compartment nutrient–phytoplankton–zooplankton–detritus model from [Kuhn2015](@citet). See the [NPZD](@ref NPZD) page.
- `ImplicitBiology(grid)` — nutrient-limited community productivity with no explicit plankton biomass. See the [ImplicitBiology](@ref ImplicitBiology) page.
- `MARBL(grid)` — the Marine Biogeochemistry Library of CESM2 ([Long2021](@citet)), with several phytoplankton with variable quotas, multi-element dissolved organic matter, mineral ballasted sinking, iron with a ligand, oxygen and burial. See the [MARBL](@ref MARBL) page.

Any of the default parameter values can be over-ridden by passing in parameter values to the NPD components. The following example builds a NPZD model with user-specified phytoplankton and zooplankton growth rates:

```julia
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = 10, extent = 200, topology = (Flat, Flat, Bounded))

model = NonhydrostaticModel(grid;
                            biogeochemistry = NPZD(grid;
                                                   plankton = PhytoZoo(grid;
                                                                      phytoplankton_maximum_growth_rate = 1 / day,
                                                                      maximum_grazing_rate = 2 / day)))
```

All preset constructors accept the same optional keyword arguments as `NutrientsPlanktonDetritus` itself (e.g.`inorganic_carbon`, `oxygen`, `light_attenuation`, `sediment`, and `scale_negatives`) so you can extend any of the constructors without building a model from scratch. For example, the following code adds inorganic carbon and oxygen to the LOBSTER model:

```julia
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = 10, extent = 200, topology = (Flat, Flat, Bounded))

model = NonhydrostaticModel(grid;
                            biogeochemistry = LOBSTER(grid;
                                                      inorganic_carbon = CarbonateSystem(),
                                                      oxygen = Oxygen()))
```

## Custom configurations

You can create a fully custom biogeochemical model by calling `NutrientsPlanktonDetritus` directly and specifying each component. For example, to build a model with Nitrate, Ammonia, Phosphate, and Iron, one phytoplankton and one zooplankton type, one dissolved detritus pool, and an active carbonate system: 

```julia
biogeochemistry = NutrientsPlanktonDetritus(grid;
                                            nutrients  = Nutrients(NitrateAmmonia(), PO₄, Fe, nothing),
                                            plankton   = PhytoZoo(grid),
                                            detritus   = DissolvedParticulate(grid),
                                            inorganic_carbon = CarbonateSystem())
```

The framework dispatches through the components to assemble the required tracers and auxiliary fields automatically, so all standard Oceananigans boundary conditions and output writers work as normal.

