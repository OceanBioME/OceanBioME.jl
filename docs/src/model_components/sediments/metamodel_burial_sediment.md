# [Metamodel burial sediment](@id metamodel_burial_sediment)

`MetamodelBurialSediment` is a sediment without a state of its own for carbon based [`NutrientsPlanktonDetritus`](@ref) models
with a [`DissolvedParticulate`](@ref) detritus whose particles sink explicitly out of an open bottom, such as those
built from the PISCES components. Of what reaches
the sea floor it buries part, which leaves the model, and returns the rest to the floor cell, as standard PISCES does
without its sediment model in NEMO 4.2 (`p4zsed.F90:94-216`). Like [`BurialSediment`](@ref burial_sediment) it is not time
stepped: it adds tendencies to the floor cell from the fluxes through the floor of the model's advection of the sinking
tracers. It takes what reaches the floor from the model's components: the organic carbon of the detritus's
particulate classes, the iron and biogenic silica those classes carry (their `particulate_iron` and `biogenic_silica`),
and the calcium carbonate of an [`ExplicitCalciumCarbonate`](@ref); the organic carbon returned unremineralised goes to
the detritus's (first) dissolved class.

## Model equations

### Organic matter

Of the organic carbon reaching the floor, ``F``, the sum of the fluxes of the detritus's particulate classes, the fraction

```math
e = e_{min} + e_{var}\frac{F^2}{(h + F)^2}\min\left(1, \frac{z}{z_e}\right)
```

is buried, where ``z`` is the depth of the floor. Of the rest, ``R = (1 - e)F``, the part

```math
D = \min\left(f_N \frac{(NO_3 - N_{res})\Delta z}{\tau} R_{denit},\; d\,R\right)
```

denitrifies, where ``d = 10^{-2.2567 - 1.185 F' - 0.221 F'^2 - 0.3995 N' O' + 1.25 N' + 0.4721 O' - 0.0996 z' + 0.4256 F' O'}``
with ``F' = \log_{10}\max(10^{-3}, F)`` (``F`` in μmol C cm⁻² d⁻¹), ``O' = \log_{10}\max(10, O_2)``,
``N' = \log_{10}\max(1, NO_3)`` (in μmol/L) and ``z' = \log_{10} z``, and ``\tau``, ``N_{res}`` and ``R_{denit}`` are the
[`Oxygen`](@ref) component's `nitrate_depletion_timescale`, `residual_nitrate` and `denitrification_carbon_nitrogen_ratio`.
Of what is left, ``R - D``, the part

```math
X = \min\left(\frac{(O_2 - O_{res})\Delta z}{\tau R_P},\; (1 - a)(R - D)\right)
```

is remineralised with oxygen, where ``a`` is the oxygen component's anoxic fraction and ``R_P`` its
`production_oxygen_carbon_ratio`, and the rest, ``R - D - X``, is returned to the floor cell as dissolved organic carbon.
What is denitrified or remineralised with oxygen returns ammonium, phosphate and dissolved inorganic carbon at the
plankton's ratios, the denitrification takes ``D / R_{denit}`` of nitrate, the oxic remineralisation ``R_P X`` of oxygen,
and the alkalinity changes with the ammonium and nitrate as the carbonate system's does.

### Calcium carbonate and biogenic silica

Of the calcium carbonate reaching the floor the fraction

```math
c_d \left(c_{min} + c_{var}\min\left(1, \frac{0.1 + u}{0.5 - u}\right)\right),\quad u = \min(\max(1 - \Omega, -0.1), 0.2),
```

dissolves into the floor cell, adding to its dissolved inorganic carbon and twice that to its alkalinity, where ``\Omega``
is the floor cell's saturation held by the [`ExplicitCalciumCarbonate`](@ref), and the rest is buried. Of the biogenic
silica the detritus's classes carry the `silica_burial_fraction` is buried and the rest is returned as silicate. All the
iron the classes carry is buried.

## Budgets

[`burial_diagnostics`](@ref) gives the floor fluxes and what is buried, denitrified, remineralised and returned, so
that the change of each element in the model is minus what is buried (and, for nitrogen, minus what is denitrified).

## Not included

NEMO also caps the speed at which particles leave the floor cell so that no more than 99 % of it leaves in one time step
(`p4zsed.F90:96-101`); here the floor flux is that of the model's advection. The cap does not bind in the reference
cases of the PISCES regression.
