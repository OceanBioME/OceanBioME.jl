# [Detritus class transfers](@id detritus_class_transfers)

The classes of a [`DissolvedParticulate`](@ref) detritus can exchange mass with each other, and their remineralisation
rates and sinking speeds can vary in space and time. The transfers between the classes are its `class_transfers`, a
[`ClassTransfers`](@ref) of bilinear [`AggregationTerm`](@ref)s and linear [`Fragmentation`](@ref)s, with the shear
which the aggregation terms are proportional to. Each term moves mass from one class to another, so the total of the
classes is unchanged.

## Aggregation

In an [`AggregationTerm`](@ref) the class ``s`` collides with the class ``p`` (which may be ``s`` itself) and becomes
the class ``d`` at

```math
A_{s p \to d} = (a \gamma + b) \, C_s C_p,
```

where ``\gamma`` is the shear, ``a`` the `shear_coefficient` and ``b`` the `constant_coefficient`, for instance of
differential settling or Brownian motion. ``C_s`` loses ``A_{s p \to d}`` and ``C_d`` gains it. The shear, given
once to the `ClassTransfers`, is a number, a field, or a function called as
`γ(i, j, k, grid, bgc, fields, auxiliary_fields)`.

## Fragmentation

A [`Fragmentation`](@ref) moves the class ``s`` to the class ``d`` at ``r C_s``, where the rate ``r`` (1/s) is a number,
a field, or a function called as `r(i, j, k, grid, bgc, fields, auxiliary_fields)`.

Class transfers need the concentrations of the classes, so a `DissolvedParticulate` with them cannot sink implicitly.

## Remineralisation rates and sinking speeds

The `dissolved_remineralisation_rate` and `particulate_remineralisation_rate` of each class may be a number, a field, or
a function called as `r(i, j, k, grid, bgc, fields, auxiliary_fields)`, evaluated where the tendencies are. Each of the
`sinking_speeds` may be a number, a field, or a function called as `w(i, j, k, grid, bgc, fields, auxiliary_fields)`; a
function is evaluated at the bottom face of every cell `k` in `update_biogeochemical_state!` every time step, into the
vertical drift velocity of its class.

## Remineralisation from the lability of the particles

A [`ReactivityContinuum`](@ref), given as the `particulate_remineralisation_rate`, computes the remineralisation rates of
the particulate classes from the lability of the particles, after PISCES (`p4zpoc.F90`, NEMO 4.2). Fresh organic matter
has a gamma distribution of remineralisation rates, divided into lability classes ``n`` with shares ``\alpha_n`` and
rates ``r_n``. A particulate class with shares ``a_n`` remineralises at ``\min(\bar r, \sum_n a_n r_n) \, \tau``, where
``\bar r`` is the mean rate of fresh matter and ``\tau = \exp(s T)`` the temperature dependence.

The shares are computed down each column in the detritus's `update_biogeochemical_state!`. In the mixed layer a class
is either freshly produced, ``a_n = \alpha_n``, or in the steady state of the mixed layer as a whole,

```math
a_n \propto \max\left(0, \frac{\alpha_n \int P \, dz}{r_n \int \tau \, dz + \int L / C \, dz + w}\right),
```

where ``P`` and ``L`` are the production and consumption of the class by other processes, ``C`` its concentration
and ``w`` its sinking speed. Below, over the time ``\Delta t = \Delta z / 2w`` to sink through half of a cell, each lability
class decays at ``d_n = r_n \tau + L / C`` and is replenished by the production in fresh shares and by the transfer
``Q`` from another class (such as the shrinking of large particles) in that class's shares ``b_n``:

```math
a_n = a_n^{\uparrow} e^{-d_n \Delta t} + \frac{(P \alpha_n + Q b_n)(1 - e^{-d_n \Delta t})}{d_n C},
```

where ``a_n^{\uparrow}`` is carried from the half cell above, and the shares carried on to the cell below are the same
step again from ``a_n``. Both are normalised. The production and consumption are, unless given, the plankton's
particulate production of the class and its grazing on it. The rates can be recomputed at an `update_interval`, as
PISCES does once a day.

## Remineralisation of dissolved matter by bacteria

An [`ImplicitBacterialRemineralisation`](@ref), given as the `dissolved_remineralisation_rate`, remineralises a dissolved class
by bacteria which are not a tracer, as PISCES (`p4zrem.F90`, NEMO 4.2), at

```math
\max\left(\rho \, L \, B, r_{\min}\right),
```

where ``B`` is the bacterial carbon, ``L`` the limitation of the bacteria by nitrogen, phosphate, iron and the dissolved
organic carbon, ``\rho`` the `rate_per_bacterial_carbon` and ``r_{\min}`` the `minimum_rate`. The bacterial carbon is
``B = 0.6 Z^{0.6}`` of the zooplankton carbon ``Z`` above the deepest of the mixed layer and euphotic depths ``D`` and
``B(D) (D / z)^{0.683}`` at depth ``z`` below it, recomputed in the detritus's `update_biogeochemical_state!`. The
zooplankton carbon is the plankton's `zooplankton_carbon`, zero by default, or given.

## Organic matter of fixed nitrogen

With a `fixed_nitrogen_partitioning`, a `NamedTuple` by class name, the detritus takes those fractions of the nitrogen
fixed by the nutrients' `nitrogen_fixation` (see [`NitrateAmmonia`](@ref)) into its classes, with the carbon, phosphate
and iron at the plankton's ratios, from the nutrients and the dissolved inorganic carbon; the rest of the fixed nitrogen
is ammonium. PISCES puts a third into dissolved, two ninths into small and a ninth into large particulate organic matter
(`p4zsed.F90:248-257`).

## PISCES's organic carbon

PISCES (NEMO 4.2) has dissolved organic carbon (`DOC`) and small (`POC`) and large (`GOC`) particulate organic carbon. Its
aggregation (`p4zagg.F90`) is the sum of five bilinear terms, in which 0.3 of the `DOC` can aggregate and the shear is
NEMO's `xdiss`, 1 in the mixed layer and 0.01 below (`p4zbio.F90`). Its coefficients are in (mol C/L)⁻¹ day⁻¹, so for
classes in mmol C/m³ (1 mol C/L = 10⁶ mmol C/m³) they are multiplied by 10⁻⁶ / day:

```@example pisces
using OceanBioME, Oceananigans, Oceananigans.Units
using Oceananigans.Grids: znode, Center, Face

c = 1e-6 / day # (mol C/L)⁻¹ day⁻¹ in (mmol C/m³)⁻¹ s⁻¹

@inline xdiss(i, j, k, grid, bgc, fields, auxiliary_fields) =
    ifelse(-znode(i, j, k, grid, Center(), Center(), Face()) > 50, 0.01, 1.0) # a mixed layer 50 m deep

aggregation_terms = (AggregationTerm(source = :DOC, partner = :DOC, destination = :POC,
                                     shear_coefficient = 0.3^2 * 12.0c, constant_coefficient = 0.3^2 * 127.8c),
                     AggregationTerm(source = :DOC, partner = :POC, destination = :POC,
                                     shear_coefficient = 0.3 * 9.05c, constant_coefficient = 0.3 * (2.49 + 725.7) * c),
                     AggregationTerm(source = :DOC, partner = :GOC, destination = :GOC,
                                     shear_coefficient = 0.3 * 1.94c, constant_coefficient = 0.3 * 1.37c),
                     AggregationTerm(source = :POC, partner = :POC, destination = :GOC,
                                     shear_coefficient = 12.5c, constant_coefficient = 8.63c),
                     AggregationTerm(source = :POC, partner = :GOC, destination = :GOC,
                                     shear_coefficient = 169.7c, constant_coefficient = 132.8c))
```

The `DOC` to `POC` terms are NEMO's `zaggdoc` (shear and differential settling) and `zaggdoc3` (Brownian motion), the
`DOC` to `GOC` term its `zaggdoc2`, and the `POC` to `GOC` terms its `zagg1` to `zagg4`.

The particles remineralise into the `DOC` (`p4zpoc.F90`) at their lability's rate times ``\exp(0.0631 T)``, and the
`GOC` also shrinks into `POC` at `solgoc` ``= 0.04 / 2.56 / (1 - 50^{-0.04})`` times its remineralisation rate. The
`POC` sinks at `wsbio` = 2 m/day and the `GOC` at a speed which increases below the mixed layer and the euphotic zone
when `wsbio2max > wsbio2` (`p4zsink.F90`). The remineralisation rates of the particles come from their lability, with
the `POC` steady and the `GOC` fresh in the mixed layer and the `GOC`'s shrinking carrying its lability into the `POC`.
NEMO's production and consumption of the particles by the plankton and the aggregation are those of the plankton and
the class transfers. The `DOC` is remineralised by bacteria, whose zooplankton are those of the plankton, and
takes a third of the nitrogen fixed by implicit diazotrophs, the `POC` two ninths and the `GOC` a ninth. With NEMO's
default sinking parameters:

```@example pisces
using OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels: class_remineralisation_rate

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 400))

lability = ReactivityContinuum(grid, (:POC, :GOC); mean_rate = 0.035 / day, # xremip
                                                   mixed_layer = 50,
                                                   temperature_sensitivity = 0.0631,
                                                   steady_mixed_layer = (:POC,),
                                                   inflows = (; POC = :GOC),
                                                   update_interval = day)

solgoc = 0.04 / 2.56 / (1 - 50^(-0.04))

@inline shrinking_rate(i, j, k, grid, bgc, fields, auxiliary_fields) =
    solgoc * class_remineralisation_rate(i, j, k, grid, bgc.detritus, Val(:GOC), bgc, fields, auxiliary_fields)

wsbio2, wsbio2max, wsbio2scale = 50, 50, 5000 # m/day, m/day, m

# NEMO's `wsbio4`, with the mixed layer and the euphotic zone 50 m deep
@inline goc_sinking_speed(i, j, k, grid, bgc, fields, auxiliary_fields) =
    (wsbio2 + max(0, wsbio2max - wsbio2) * max(0, -znode(i, j, k, grid, Center(), Center(), Face()) - 50) / wsbio2scale) / day

detritus = DissolvedParticulate(grid, :DOC, (:POC, :GOC);
                                dissolved_remineralisation_rate = ImplicitBacterialRemineralisation(grid; mixed_layer = 50, euphotic_depth = 50),
                                particulate_remineralisation_rate = lability,
                                dissolved_fraction_of_remineralisation = (1, 1),
                                sinking_speeds = (2 / day, goc_sinking_speed),
                                class_transfers = ClassTransfers(aggregation_terms...,
                                                                 Fragmentation(source = :GOC, destination = :POC, rate = shrinking_rate);
                                                                 shear = xdiss),
                                fixed_nitrogen_partitioning = (DOC = 1/3, POC = 2/9, GOC = 1/9))
```

## Iron and biogenic silica carried by the classes

A `DissolvedParticulate`'s particulate classes may carry iron and biogenic silica as tracers of their own, named by its
`particulate_iron` (e.g. `(POC = :sPFe, GOC = :bPFe)`) and `biogenic_silica` (e.g. `(GOC = :PSi,)`). Each sinks at its
class's speed. The iron of a class is remineralised to the nutrients' iron at the class's remineralisation rate, and
moves between the classes which carry iron at the rates the class transfers move their organic matter: where the
transfers move a fraction of `POC` to `GOC`, the same fraction of `sPFe` becomes `bPFe`. The plankton put iron into each
class (their `particulate_iron_production` of the class) and make the biogenic silica (their `solid_silicon_waste`).
With a [`SpeciatedIron`](@ref) as the nutrients' iron, each class's iron also gains the scavenged and coagulated iron
it gives the class, and the iron the detritus takes from the dissolved iron for it: that of the bacteria of an
[`ImplicitBacterialIronUptake`](@ref) and, with a `fixed_iron_ratio`, of the organic matter of fixed nitrogen.
The plankton's grazing on a class takes its iron with it (their `particulate_iron_grazing` of the class).
With a `silica_dissolution`, a [`SilicaDissolution`](@ref), the biogenic silica dissolves into the nutrients' silicate.
