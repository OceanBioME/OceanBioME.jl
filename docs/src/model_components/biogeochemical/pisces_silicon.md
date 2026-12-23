# [PISCES's silicon](@id pisces_silicon)

The silicon of PISCES is the dissolved silicate `Si` of the `silicate` slot of [`Nutrients`](@ref) (e.g. `OceanBioME.Si`)
and the biogenic silica `PSi` (NEMO's `GSi`) which a particulate class of a [`DissolvedParticulate`](@ref) detritus
carries (its `biogenic_silica`, in PISCES `(GOC = :PSi,)`), both in mmol Si/m³. The biogenic silica sinks with its
class, as the particulate iron the classes carry does. With a [`SilicaDissolution`](@ref) with its defaults as the
detritus' `silica_dissolution` it is the silicon of standard PISCES in NEMO 4.2 (`p4zrem.F90:201-230`,
`p4zche.F90:416`, `p4zsink.F90`).

The plankton take up silicate (their `nutrient_uptake` of `Val(:Si)`) and make biogenic silica (their
`solid_silicon_waste`, for a [`PISCESPlankton`](@ref) the silicon of the diatoms which die or are grazed). The biogenic
silica dissolves into silicate (through the detritus' `inorganic_silicon_waste`) at

```math
R = \left(r_l f + r_r (1 - f)\right) \nu, \qquad
\nu = 0.225 \left(1 + \frac{T}{15}\right) s + 0.775 \left(1 + \frac{T}{400}\right)^{37} s^{9.25},
```

where ``s = \max\left(\epsilon_s, (Si_e - Si) / (Si_e + \epsilon)\right)`` is the undersaturation of the silicate,
``Si_e = 10^{6.44 - 968 / (T + 273.15)}`` mmol Si/m³ the silicate at saturation, ``r_l`` = 0.03 day⁻¹ and ``r_r`` = 0.003
day⁻¹ the dissolution rates of labile and refractory silica, and ``f`` the labile fraction. Above the deepest of the
mixed layer and euphotic depths ``D``, ``f`` is 0.5. Below it the labile silica is used up faster as the particles sink at
the speed ``w`` of the class which carries them, so in a steady state the ratio ``f / (1 - f)`` falls by
``\exp(-(r_l - r_r) \nu \Delta z / w)`` through each cell of thickness ``\Delta z``, and ``f`` is that of the ratio at the
middle of the cell. The dissolution rate is computed down each column each time the detritus' state is updated, after
its sinking speeds.

## Example

NEMO 4.2's silicon, with the mixed layer and the euphotic depth of the plankton:

```@example pisces_silicon
using OceanBioME, Oceananigans, Oceananigans.Units

grid = RectilinearGrid(size = 20, z = (-400, 0), topology = (Flat, Flat, Bounded))

mixed_layer = MixedLayerProperties(grid)
euphotic_depth = EuphoticDepth(grid; light_level = 0.1)

detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); biogenic_silica = (GOC = :PSi,),
                                silica_dissolution = SilicaDissolution(grid; mixed_layer, euphotic_depth))
```

The class which carries the biogenic silica must sink explicitly, and the model needs the temperature `T`. The biogenic silica can be one of the particles of a [`ConcentrationScavenging`](@ref), as in PISCES:
`ConcentrationScavenging(; particles = (:POC, :GOC, :CaCO₃, :PSi))`.

## Differences from NEMO

- NEMO computes the silicate at saturation from its in-situ temperature (`p4zche.F90:181-186,416`) and the
  dissolution from its model temperature; here both use the model's `T`.
- The cells below ``D`` are those whose centre is at or below it; NEMO uses the depths of its T points, which are up to 1 m
  from the cell centres.
- The sinking speed through a cell is that at its bottom face; with a closed bottom the bottom cell's labile fraction
  is zero.
- The burial of biogenic silica at the sea floor is not included.

`regression/pisces/silica_dissolution.jl` compares the dissolution, the labile fraction and the tendencies of the
silicate and biogenic silica with NEMO's in eight water columns.
