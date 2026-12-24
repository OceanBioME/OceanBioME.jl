# [PISCESPlankton](@id pisces_plankton)

[`PISCESPlankton`](@ref) is a plankton component for the `plankton` slot of a [`NutrientsPlanktonDetritus`](@ref npd_framework) model with any number of phytoplankton ([`MixedQuotaAutotroph`](@ref)s) and zooplankton ([`FoodQualityHeterotroph`](@ref)s), which follows the nanophytoplankton, diatoms, microzooplankton and mesozooplankton of the standard PISCES of NEMO 4.2.3 (`p4zlim.F90`, `p4zprod.F90`, `p4zmort.F90`, `p4zmicro.F90`, `p4zmeso.F90`). Its unit is carbon, and the nitrogen and phosphorus of the plankton are at fixed ratios to it (16/117 and 1/117 by default). Each phytoplankton has carbon, chlorophyll and iron tracers, and a silicon tracer if it has a [`Silicification`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.Silicification). Each zooplankton has a carbon tracer, with iron at a fixed ratio. The tracers are named after the keys the members are given: `nano` has `nanoC`, `nanoChl` and `nanoFe`, `diat` also `diatSi`, and `microzoo` has `microzooC`.

The defaults are NEMO's nanophytoplankton `nano`, diatoms `diat`, microzooplankton `microzoo` and mesozooplankton `mesozoo`, whose parameters are given by `pisces_nanophytoplankton`, `pisces_diatoms`, `pisces_microzooplankton` and `pisces_mesozooplankton`; their keyword arguments override any of them.

With a [`DissolvedParticulate`](@ref) detritus, the classes the losses go to and the zooplankton eat must be among its
particulate classes (`POC` and `GOC` for the defaults), and the mesozooplankton's flux feeding reads their sinking
speeds.

## What it needs

It needs nitrate and ammonium ([`NitrateAmmonia`](@ref)), phosphate, iron and, if any phytoplankton silicifies, silicate nutrients, and a [`DissolvedParticulate`](@ref) detritus whose classes the losses go to carry particulate iron and which carries biogenic silica if any phytoplankton silicifies (see [Mortality](#Mortality)), and reads the temperature tracer `T` (°C), which the model must have. It reads these fields, which other components (or the user, as `auxiliary_fields` of the model) provide:

| field | units | |
|---|---|---|
| `PAR₁`, `PAR₂`, `PAR₃` | W m⁻² | the light in three bands at the cell centres |
| `mixed_layer_mean_PAR₁`, `mixed_layer_mean_PAR₂`, `mixed_layer_mean_PAR₃` | W m⁻² | their means over the mixed layer, and the light itself below it |
| `mixed_layer_depth` | m | on `(Center, Center, Nothing)` |
| `euphotic_depth` | m | on `(Center, Center, Nothing)` |
| `day_length` | s | on `(Center, Center, Nothing)` |
| `complexed_iron_fraction` | | the fraction of the dissolved iron bound to ligands |

The latitude, which the silicon uptake depends on, is the grid's, or the `latitude` given to `PISCESPlankton`. An optional `sea_ice_concentration` (a number or a field on `(Center, Center, Nothing)`) multiplies the carbon fixation and iron uptake by the open water fraction ``1 - c``.

## Model equations

### Nutrient limitation

A phytoplankton with carbon ``C``, chlorophyll ``\text{Chl}`` and iron ``\text{Fe}_P`` and mean cell size ``s`` has half saturations ``K = K_0 s^{0.81}`` for nitrogen, phosphate and iron uptake, where ``K_0`` are those of its smallest cells. Its nitrate and ammonium limitations, with ammonium preferred fivefold, are

```math
L_{NH_4} = L_N \frac{5 l_{NH_4}}{l_{NO_3} + 5 l_{NH_4}}, \quad L_{NO_3} = L_N \frac{l_{NO_3}}{l_{NO_3} + 5 l_{NH_4}}, \quad L_N = \frac{NO_3 + NH_4}{K_N + NO_3 + NH_4}, \quad l_X = \frac{X}{K_N + X},
```

its phosphate limitation ``L_P = PO_4 / (PO_4 + K_P)``, and its iron limitation is set by its iron quota above a minimum quota which rises with its chlorophyll to carbon ratio and its nitrogen limitation (Flynn and Hipkin, 1999),

```math
L_{Fe} = \max\left(0, \frac{\text{Fe}_P / C - Q_{\min}}{Q_{\text{opt}}}\right), \qquad Q_{\min} = c_1 \frac{\text{Chl}}{C} + c_2 (L_{NO_3} + L_{NH_4}) + c_3 L_{NO_3}.
```

A silicifier is also limited by ``L_{Si} = Si / (Si + K_{Si})``. The nutrient limitation is ``L = \min(L_{NO_3} + L_{NH_4}, L_P, L_{Fe}, L_{Si})``.

### Light and growth

The phytoplankton absorbs ``E = \sum_b w_b \, PAR_b`` of the three bands (`light_absorption`), and ``E_m`` of their mixed layer means. Its maximum growth rate is ``\mu_{\max} = \mu_0 e^{0.0631 T}``. The day length ``D`` (hours, at least 1) is reduced in the mixed layer to the time spent in the euphotic layer, ``D \min(1, z_{eu} / z_{ml})``, and gives the factors ``f_P = 1 - e^{-0.26 D}`` and ``f_{Chl} = D / 24``. With the slope ``\alpha \theta`` (``\theta = \text{Chl} / 12 C``, mg Chl / mg C), the growth rates limited by light are

```math
\mu_P = \mu_{\max} f_P \left(1 - e^{-\alpha\theta E / (\mu_r f_P)}\right), \qquad \mu_{Chl} = \mu_{\max} \left(1 - e^{-\alpha\theta E_m / (\mu_{\max} f_{Chl})}\right),
```

where ``\mu_r`` (`reference_photosynthesis_rate`) does not depend on temperature. Where the total light is below `light_threshold` there is no growth. The phytoplankton fixes carbon at ``P = \mu_P L C`` (of which it takes nitrate in proportion to ``L_{NO_3}`` and ammonium in proportion to ``L_{NH_4}``), excretes the fraction `excreted_fraction` of it as dissolved organic carbon, and makes chlorophyll at

```math
12 P \left(\theta_{\min} + (\theta_{\max} - \theta_{\min}) \frac{\mu_{Chl} L}{\alpha \theta E_m / f_{Chl}}\right).
```

### Iron and silicon uptake

The iron uptake does not follow the carbon fixation. It is

```math
Q \mu_{\max} \left(1 + 0.8 \frac{L_{NO_3}}{L_{NO_3} + L_{NH_4}} (1 - L_{Fe}^{u})\right) L_{Fe}^{u} \, r \, C, \qquad Q = Q_{\min} + Q_{\text{opt}} + (Q_{\max} - Q_{\min} - Q_{\text{opt}})(L_{NO_3} + L_{NH_4}),
```

where ``r = x^2/(0.05^2 + x^2)``, with ``x = 1 - \min(1, \text{Fe}_P / QC)``, stops the uptake as the quota reaches ``Q``, and the uptake limitation ``L_{Fe}^u`` depends on the bioavailable iron, in which the free iron counts `free_iron_preference` times as much as that bound to ligands, through the optimal allocation of Pahlow and Smith. The excreted fraction of the iron is not taken up.

A silicifier takes up silicate at ``\mu_{\max} R C``, where the optimal silicon to carbon ratio

```math
R = \frac{Si}{Si + K_1} \left(1 + e \frac{Si^3}{Si^3 + K_2^3}\right) R_0 \left(\frac{\mu_P L}{\mu_{\max}}\right)^{0.7} \frac{(1 + 0.1^4) x^4}{x^4 + 0.1^4}
```

has ``e`` 2 south of 30°S and 1 elsewhere, has no light and nutrient factor ``(\mu_P L / \mu_{\max})^{0.7}`` where the silicate limits growth more than any other nutrient, and falls with ``x = \max(0, \min(1, 1 - (\text{Si}_P / C) / (3 R_0 (1 + e \ldots))))`` as the silicon quota nears three times the raised mean ratio.

### Cell size and silicate half saturation

The mean cell size grows with the biomass above `size_threshold`, ``1 + (s_{\max} - 1) C' / (C_t + C')`` with ``C' = C - \min(C_t, C)``, and, where it is lit, with the light and nutrient limited growth, ``1 + 1.3 (s_{\max} - 1) \lambda^3 / (0.3 + \lambda^3)`` with ``\lambda = \mu_{Chl} L / \mu_{\max}``, whichever is larger, up to `maximum_size` and no smaller than 1. Each time the model's state is updated, the size the tendencies use is set to the size computed at the previous update, and the size for the next update is computed from the current state, so the size lags the state by one update.

The silicate half saturation of a silicifier's growth is fixed for a year. At each update the surface silicate gives ``K_m (1 + 7 Si^2 / (16.5^2 + Si^2))`` (mmol Si m⁻³, with the defaults), and a running maximum keeps the largest of these. At each update during the last day of a year (of `year_length`, counted from the model's time zero) the half saturation is set to the running maximum and the running maximum to zero. With more than one update in that day, the half saturation for the next year is therefore that of the surface silicate at the last update of the year; only with one update on the last day is it the largest of the year.

### Mortality

A phytoplankton loses its carbon above `mortality_threshold`, ``C' = \max(0, C - C_m)``, to linear mortality and to
aggregation,

```math
m_L \frac{C'}{K_m + C} C, \qquad m_A \frac{1}{4} \frac{1 - L^2}{1/4 + L^2} \gamma \, C \, C',
```

where ``m_L`` and ``m_A`` are its `linear_mortality_rate` and `aggregation_rate`, ``K_m`` the
`mortality_half_saturation`, ``L`` its nutrient limitation (so that nutrient starved cells aggregate faster) and
``\gamma`` the `shear` (a number, a field, or a function). Its chlorophyll, iron and silicon are lost at their ratios to
its carbon. The carbon of the linear mortality goes to the particulate detritus class `linear_mortality_class` and that
of the aggregation to `aggregation_class` (both `POC` for the nanophytoplankton; `POC` and `GOC` for the diatoms), and
the iron with them to the particulate iron of the same classes, which the plankton report as
`particulate_iron_production(i, j, k, grid, plankton, Val(class), bgc, fields, auxiliary_fields)`, and the silicon to
biogenic silica, reported as `solid_silicon_waste`. A [`DissolvedParticulate`](@ref) detritus carries them, as tracers
of their own which sink with their classes: its `particulate_iron` names the iron of each class (for PISCES
`(POC = :sPFe, GOC = :bPFe)`) and its `biogenic_silica` the class which carries the silica (`(GOC = :PSi,)`). A model whose
detritus does not carry the iron of the loss classes, or the biogenic silica when a phytoplankton silicifies, throws an
`ArgumentError` when it is built.

A phytoplankton with a [`CalcifyingFraction`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.CalcifyingFraction)
forms calcium carbonate with the fraction ``\rho`` of its losses,

```math
\rho = \min\left(0.8, \max\left(0.02, \rho_0 L_c \frac{T'}{0.1 + T'} \frac{\max(0, E - 1)}{4 + E} \frac{30}{30 + E}
\left(1 + e^{-(T - 10)^2 / 25}\right) \min\left(1, \frac{50}{z_{ml}}\right)\right)\right),
```

where ``T' = \max(0, T + 1.8)``, ``E`` is the total light, ``z_{ml}`` the mixed layer depth (m) and ``L_c`` the smallest
of its nitrogen limitation and the phosphate and iron limitations with the calcifying fraction's own half saturations.
The calcium carbonate is taken from the dissolved inorganic carbon (and twice as much alkalinity) and goes to the
sinking calcium carbonate of an [`ExplicitCalciumCarbonate`](@ref); none of it dissolves where it forms.

### Zooplankton

A zooplankton with carbon ``Z`` eats its prey ``i`` (phytoplankton, zooplankton and particulate detritus classes) in
proportion to their carbon above a threshold, ``F_i = \max(0, C_i - C_i^t)`` (for prey with a
[`SizeRefuge`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.SizeRefuge) only the share of
small enough cells), weighted by its preferences ``p_i``. With the food ``F = \sum_i p_i F_i`` and
``F' = \max(0, F - \min(F_t, F/2))`` it grazes

```math
G = g_{\max} e^{s T} (1 - a) Z \frac{F'}{K + F'},
```

where ``a`` is the oxygen's anoxic fraction, shared between the prey in proportion to ``p_i F_i^2``, or, for two
phytoplankton prey with a [`SizeInterference`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.SizeInterference),
``p_i F_i (F_i + d F_j)`` with ``d = e^{-(\lambda + \ln s_i - \ln s_j)^2 / \sigma^2}`` of their mean cell sizes, the
width ``\sigma`` of the feeding window growing as food becomes scarce. The phytoplankton lose their chlorophyll, iron
and silicon with their grazed carbon at their ratios to it.

A zooplankton with [`FluxFeeding`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.FluxFeeding)
also feeds on the small and large sinking particles in proportion to their sinking speeds, carbon and its own carbon;
the share of flux feeders, the share of the food the particles are, scales this and divides the grazing. The flux
feeders break large particles into small ones, faster where the large particles carry more biogenic silica, and
dissolve a share of the calcium carbonate of the large particles they eat.

The zooplankton keeps the fraction ``\epsilon`` of the carbon it eats: its efficiency, lowered when food is plentiful,
times the quality of the food, the least of one, the nitrogen of the food relative to the carbon (from the nitrogen
quota of the phytoplankton, which falls where they are nutrient limited and grow fast) and its iron relative to the
zooplankton's, times a further factor of the quality between one half and one. It egests the `unassimilated_fraction`
to its particle class, and excretes the rest, the `inorganic_fraction` as nutrients and dissolved inorganic carbon and
the rest as dissolved organic matter, with the iron it does not keep. It dies linearly, at a rate saturating with its
carbon and raised where the water is anoxic, and quadratically, the dead carbon going to its particle class or, with
`predator_closure`, the quadratic mortality being eaten by predators which egest and excrete it at the zooplankton's
own maximum efficiency. The silicon of the diatoms it eats becomes biogenic silica, and the calcifying fraction of the
calcifying phytoplankton it eats forms calcium carbonate from the dissolved inorganic carbon, of which
`undissolved_calcite_fraction` remains.

The zooplankton's grazing on particulate classes is reported to the detritus through `grazing`, and the iron of the
particles it eats through `particulate_iron_grazing`, which the detritus subtracts from the iron its classes carry.
The zooplankton read that iron and the biogenic silica through the detritus' `particulate_iron_concentration` and
`biogenic_silica_concentration`, and give their carbon to the bacteria through `zooplankton_carbon`. The classes the
zooplankton eat and egest to must carry iron, as those of the phytoplankton's losses.

## Example

```@example pisces_plankton
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = 20, z = (-200, 0), topology = (Flat, Flat, Bounded))

PISCESPlankton(grid; latitude = 31.5)
```
