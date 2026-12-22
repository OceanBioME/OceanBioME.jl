# [PISCES's iron](@id pisces_iron)

A [`SpeciatedIron`](@ref) in the `iron` slot of [`Nutrients`](@ref) has the dissolved iron `Fe`, and the particulate
iron is that the particulate classes of a [`DissolvedParticulate`](@ref) detritus carry (its `particulate_iron`). With
their defaults, and the detritus' `particulate_iron = (POC = :sPFe, GOC = :bPFe)` (NEMO's `SFe` and `BFe`), they are
the iron of standard PISCES in NEMO 4.2 (`p4zfechem.F90`, the iron lines of `p4zagg.F90`, `p4zpoc.F90`, `p4zrem.F90`,
`p4zsed.F90` and `p4zsink.F90`). All concentrations are in mmol/m³ (NEMO's mol/L times 10⁶).

## Speciation

The dissolved iron ``Fe`` is split by the `speciation`, a [`OneLigandEquilibrium`](@ref), into free iron ``Fe'``
and iron ``FeL = Fe - Fe'`` bound to a ligand of total concentration ``L_t``. ``Fe'`` is the positive root of

```math
K Fe'^2 + (1 + K L_t + k_l + k_u - K Fe) \, Fe' - (1 + k_l) \, Fe = 0,
```

with the stability constant ``K = 10^{17.27 - 1565.7 / (T + 273.15)}`` L/mol, ``k_l = 4.77 \times 10^{-7} \times 0.5 \times 10^{6.3} \, PAR``
for the reduction of the bound iron by light ``PAR`` (W/m²), and ``k_u = 10^{6.3} \, \mathrm{s} \times u`` for the uptake of free
iron by the plankton, where ``u`` (1/s) is the rate at which they took up free iron per unit of it when the state was
last updated (NEMO's `consfe3`, carried from the previous time step). Without the light and the uptake this is the
equilibrium of [`SimpleIron`](@ref).

The free iron and the complexed fraction ``FeL / (Fe + \epsilon)`` (the auxiliary field `complexed_iron_fraction`,
which a [`PISCESPlankton`](@ref) reads, NEMO's `plig`) are computed each time the state is updated, and then ``u`` from
the plankton's `specific_free_iron_uptake` with the new complexed fraction. For a `PISCESPlankton` with gross iron
uptake ``U`` and free iron preference ``p`` (75)

```math
u = \frac{p \, U}{(\mathrm{plig} + p (1 - \mathrm{plig})) \, Fe},
```

and ``u`` keeps its previous value where it is dark, as in NEMO (`p4zprod.F90:326,347`).

## Scavenging, coagulation and precipitation

The free iron is scavenged ([`ConcentrationScavenging`](@ref)) at

```math
S = \left(\lambda_0 + (\lambda_d D + \lambda_p P) \max\left(10^{-3}, 1 - e^{-O_2 / 50}\right)\right) Fe',
```

where ``P`` is the concentration of the `particles` (by default `POC` and `GOC`; PISCES's also include its calcite and
biogenic silica, whose tracers are named by their components), ``D`` the dust concentration (kg/m³) and ``O_2``
in mmol/m³. The iron of each particulate class which carries iron gains ``10^{-6} \, POC / P \times S``; the rest is
lost.

The colloidal iron ([`ColloidalCoagulation`](@ref)) is ``0.5 \, FeL \times 0.09 \times 0.667 \times 10^{-3} DOC / L_t``,
and it coagulates into the iron of each particulate class which carries iron at the rate at which the class gains `DOC` by the detritus'
`class_transfers` divided by 0.3, the fraction of the `DOC` those rates are for.

With an [`IronPrecipitation`](@ref) the free iron above its solubility (Liu and Millero 1999, of the temperature,
salinity and pH) precipitates at `rate` times the oxic fraction, and in anoxic water it is oxidised by nitrate.

## The particulate iron

The iron each particulate class carries sinks with it, is remineralised to dissolved iron at the class's
remineralisation rate, moves between the classes at the rates of the detritus' class transfers (the aggregation of
`POC` into `GOC` and the shrinking of `GOC` into `POC`), gains what the plankton, the iron and the detritus put into that
class (their `particulate_iron_production` of the class), and loses what the plankton graze of it (their
`particulate_iron_grazing`, for the zooplankton of a `PISCESPlankton`). The iron the detritus puts into particles is taken
from the dissolved iron, through its `inorganic_iron_waste` and its `fixed_organic_matter` of `Val(:Fe)`: with a [`ImplicitBacterialIronUptake`](@ref) as the `iron_uptake` of an
[`ImplicitBacterialRemineralisation`](@ref), the bacteria's iron demand

```math
U_b = R_{Fe:C} \, \mu \, e^{0.0631 T} \, L_n \, \frac{Fe}{K + Fe} \, E \, B,
```

with their limitation ``L_n`` by the nutrients, their carbon ``B`` and an efficiency ``E`` of 0.3 which falls as
``(D / z)^{0.6}`` below the depth ``D`` under which ``B`` falls, of which 0.08 goes to `sPFe` and 0.02 to `bPFe`
(`p4zrem.F90:177-189`); and with a `fixed_iron_ratio` of the detritus (30 × 10⁻⁶ mol Fe / mol C in PISCES) the particulate classes'
share of the organic matter of fixed nitrogen (`fixed_nitrogen_partitioning`) takes its iron (`p4zsed.F90:255-257`).

## Example

NEMO 4.2's iron with its reference namelist, given the pH of a field `pH` (of the hydrogen ion concentration in mol/L,
which PISCES carries from the previous time step), a dust concentration of 10⁻⁹ kg/m³, and the calcite of an
[`ExplicitCalciumCarbonate`](@ref) among the scavenging particles:

```@example pisces_iron
using OceanBioME, Oceananigans, Oceananigans.Units

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 400))

pH = CenterField(grid)
set!(pH, 8.05)

iron = SpeciatedIron(grid; scavenging = ConcentrationScavenging(; dust = 1e-9, particles = (:POC, :GOC, :CaCO₃)),
                           precipitation = IronPrecipitation(; pH))
```

with a detritus whose `POC` and `GOC` carry iron:

```@example pisces_iron
detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC); particulate_iron = (POC = :sPFe, GOC = :bPFe))
```

The model needs the temperature `T`, the salinity `S` and the light `PAR`.

## Differences from NEMO

- The temperature and salinity are the model's `T` and `S`; NEMO's chemistry uses an in-situ temperature computed from
  its conservative temperature as if that were potential temperature, and practical salinity (`p4zche.F90:170-186`).
- The iron moved by aggregation is the transfer rate times the small particulate iron; NEMO divides by `POC + rtrn`
  (`p4zagg.F90:89`), a relative difference of up to 10⁻⁸.
- Under a multi-stage time stepper the speciation, complexed fraction and uptake rate are updated at each stage.
- The iron of the dust, rivers, sediments and the small light dependent source of `p4zsed.F90:239-240` are not
  included and can be added through a `Forcing` on `Fe`.

`regression/pisces/iron_chemistry.jl` compares every term of `p4zfechem.F90` and the tendencies of the dissolved and
particulate iron with NEMO's in eight water columns.
