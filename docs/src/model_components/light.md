# [Light attenuation models](@id light)

Nearly all BGC models require some model of the attenuation of PAR through the water. Usually this depends on the concentration of chlorophyll in the water (in phytoplankton), and may depend on the concentration of coloured dissolved organic matter or particulates.

We have two models implemented, a two band model by [Karleskind2011](@citet), and a more generic "multi band" model which can have the PAR split into arbitary many wavelength bands, but default to the widely used three band model by [Morel1988](@citet). As the light level is diagnostic of the phytoplankton concentration these models are implemented with the light level as various auxiliary fields which are updated within the biogeochemical model.

Models requiring light attenuation models will set these up automatically, for example [LOBSTER](@ref LOBSTER) sets `light_attenuation_model = TwoBandPhotosyntheticallyActiveRadiation()`. You may choose others. Additionally, you can pass the surface PAR as a function of horizontal position and time. The default for LOBSTER is `(x, y, t) -> 100*max(0.0, cos(t*π/(12hours)))`.

The two band, single band and prescribed attenuation models (below) share a common internal implementation of exponential light attenuation, which also allows them to optionally track ``PAR`` at cell faces as well as cell centres — see [Recording PAR at cell faces](@ref) below.

## The multi band model
The surface intensity is split into multiple bands (usually with equal weight, but users may specify custom weights), and the attenuation of each band (i) is computed from the radiative transfer equation:
```math
\frac{\partial PAR^i}{\partial z} = PAR^i (k^w(i) + \chi(i)Chl^{e(i)}),
```
where ``Chl`` is the concentration of chlorophyll, ``k^w(i)`` is the band specific water attenuation coefficient, ``\chi(i)`` the chlorophyll attenuation coefficient, and ``e(i)`` the chlorophyll exponent.

The water concentration of chlorophyll is returned by a function `chlorophyll` with arguments `biogeochemistry` and `model`. For the `LOBSTER` model this returns a constant ratio of the phytoplankton concentration, but may be different for other models.

The ``PAR`` of each band is its value at the centre of each cell, found with the attenuation coefficient ``K^i`` constant within each cell, so that the light at the centre of cell ``k`` is that at the centre of the cell above attenuated through the lower half of that cell and the upper half of cell ``k``:

```math
PAR^i_k = PAR^i_{k+1} \exp\left(-\frac{K^i_{k+1}\Delta z_{k+1} + K^i_k\Delta z_k}{2}\right),
```

with ``K^i_{N_z + 1} = 0`` and ``PAR^i_{N_z+1}`` the surface value of the band.

### Tabulated attenuation

Instead of the power law, the attenuation coefficient of each band can be looked up from a table of chlorophyll classes, by giving a `TabulatedChlorophyllAttenuation` as the `attenuation`. Its defaults are the blue, green and red table of NEMO 4.2 (`trc_oce_rgb` in `src/OCE/trc_oce.F90`) with PISCES's limits on the chlorophyll of 0.05 to 10 mg Chl / m³ (`p4z_opt` in `src/TOP/PISCES/P4Z/p4zopt.F90`), so that, with the surface ``PAR`` divided equally between the bands, the band fields are PISCES's `ze1`, `ze2`, and `ze3` and the total ``PAR`` is its `etot`:

```@example multi_band
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 100))

light_attenuation = MultiBandPhotosyntheticallyActiveRadiation(grid, 100; attenuation = TabulatedChlorophyllAttenuation())
```

The chlorophyll, limited to between `minimum_chlorophyll` and `maximum_chlorophyll`, falls in the class nearest to ``1 + n_d \log_{10}(Chl / Chl_1)``, where ``n_d`` is `classes_per_decade` and ``Chl_1`` is `first_class_chlorophyll`.

| Symbol      | Variable name             | Units           |
|-------------|---------------------------|-----------------|
|             | `coefficients`            | 1 / m           |
| ``Chl_1``   | `first_class_chlorophyll` | mg Chl / m³     |
| ``n_d``     | `classes_per_decade`      | -               |
|             | `minimum_chlorophyll`     | mg Chl / m³     |
|             | `maximum_chlorophyll`     | mg Chl / m³     |

In PISCES the surface ``PAR`` is a fraction of the shortwave radiation, 0.43 or read from a file, entering through the open water only; this is `PARFromShortwave(shortwave; photosynthetic_fraction_of_shortwave, sea_ice_concentration)` (see [Diagnosing the surface PAR from shortwave radiation](@ref)).

## The two band model
Light attenuation is calculated by integrating attenuation (from the surface). The ``PAR`` is considered as two components attenuated at different rates. At depth $z$ the total $PAR$ is given by:

```math
PAR = \frac{PAR_0}{2} \left[\exp\left(k_rz + \chi_r\int_{z=0}^z Chl_r dz\right) + \exp\left(k_bz + \chi_b\int_{z=0}^z Chl_b dz\right)\right],
```

where ``PAR_0`` is the surface value, ``k_r`` and ``k_b`` are the red and blue attenuation coefficients of water, ``\chi_r`` and ``\chi_b`` are the red and blue chlorophyll attenuation coefficients, and ``Chl_r`` and ``Chl_b`` are the red and blue chlorophyll pigment concentrations. Total chlorophyll, ``Chl``, is obtained from `chlorophyll(model.biogeochemistry, model)`. 

 The red and blue pigment concentrations are then found as ``Chl_r = \left(\frac{Chl}{r_\text{pig}}\right)^{e_r}`` and ``Chl_b = \left(\frac{Chl}{r_\text{pig}}\right)^{e_b}``.

### Parameter variable names

| Symbol           | Variable name                     | Units                             |
|------------------|-----------------------------------|-----------------------------------|
| ``k_r``          | `water_red_attenuation`           | 1 / m                             |
| ``k_b``          | `water_blue_attenuation`          | 1 / m                             |
| ``\chi_r``       | `chlorophyll_red_attenuation`     | 1 / m / (mg Chl / m³) ``^ {e_r}`` |
| ``\chi_b``       | `chlorophyll_blue_attenuation`    | 1 / m / (mg Chl / m³) ``^ {e_b}`` |
| ``e_r``          | `chlorophyll_red_exponent`        | -                                 |
| ``e_b``          | `chlorophyll_blue_exponent`       | -                                 |
| ``r_\text{pig}`` | `pigment_ratio`                   | -                                 |

## The single band model

`SingleBandPhotosyntheticallyActiveRadiation` attenuates a single band of ``PAR`` with a coefficient which is a two branch power law in the total chlorophyll, as in MARBL's `compute_PAR` (after Morel and Maritorena, 2001, J. Geophys. Res., 106(C4), 7163–7180). With ``\chi = \max(Chl, \chi_\text{min})``,

```math
k(\chi) = \begin{cases} k^l \chi^{e^l} & \chi < \chi^\star, \\ k^h \chi^{e^h} & \chi \geq \chi^\star, \end{cases}
```

and the ``PAR`` stored in each cell is the mean of the exponential profile over the cell. Like the two band and prescribed attenuation models it accepts an `interface_field` on which to record ``PAR`` at cell faces (see [Recording PAR at cell faces](@ref)):

```@example single_band
using OceanBioME, Oceananigans
using Oceananigans.Fields: ZFaceField

grid = RectilinearGrid(size = (1, 1, 10), extent = (1, 1, 100))

light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid))
```

### Parameter variable names

| Symbol                | Variable name                  | Units                              |
|-----------------------|--------------------------------|------------------------------------|
| ``k^l``               | `low_chlorophyll_attenuation`  | 1 / m / (mg Chl / m³) ``^{e^l}``   |
| ``k^h``               | `high_chlorophyll_attenuation` | 1 / m / (mg Chl / m³) ``^{e^h}``   |
| ``e^l``               | `low_chlorophyll_exponent`     | -                                  |
| ``e^h``               | `high_chlorophyll_exponent`    | -                                  |
| ``\chi^\star``        | `chlorophyll_branch_position`  | mg Chl / m³                        |
| ``\chi_\text{min}``   | `minimum_chlorophyll`          | mg Chl / m³                        |

### Sub-columns

The light in each water column can be split between sub-columns, for example open water and water under sea ice. Sub-column ``n`` covers the fraction ``\phi_n`` of the cell and receives ``r_n`` times the cell mean surface shortwave, so, since the attenuation is shared, its light is ``PAR_n = r_n PAR``. These are given to the single band model with the `subcolumns` keyword, where each weight is a number or a two dimensional field:

```@example single_band
subcolumns = SubcolumnPAR(area_fractions = (0.25, 0.75), shortwave_ratios = (3.4, 0.2))

light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 100; interface_field = ZFaceField(grid), subcolumns)
```

The `PAR` and `PAR_interface` auxiliary fields are then `SubcolumnPAR` fields, which index, and are output, as the mean light, so a rate which is linear in light is unchanged. A rate ``f`` which is not linear is instead averaged over the sub-columns,

```math
\overline{f} = \sum_n \phi_n f(r_n PAR),
```

by `subcolumn_average(f, subcolumn_light(PAR, i, j, k))`, which, when the light is not split, is `f(PAR[i, j, k])`. A rate of several light values, such as the ``PAR`` at the two faces of a cell, is given each of them, and they are all taken in the same sub-column.

## Recording PAR at cell faces

By default, the light attenuation models above return ``PAR`` sampled at the *centre* of each grid cell, found by integrating the attenuation downward from the surface. `TwoBandPhotosyntheticallyActiveRadiation`, `SingleBandPhotosyntheticallyActiveRadiation` and `PrescribedAttenuationPAR` can additionally be given a field on which to record the attenuation at cell *faces* (interfaces), by passing the `interface_field` keyword argument, for example:

```julia
using OceanBioME
using Oceananigans.Fields: ZFaceField

interface_field = ZFaceField(grid)
light_attenuation = TwoBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; interface_field)
```

When `interface_field` is provided, attenuation is instead computed directly between successive interfaces (faces), and the value stored at each cell centre is the exponentially-weighted average of ``PAR`` over that cell, consistent with the tracked face values, rather than a pointwise sample taken at the centre. This is probably a more accurate representation of the light available to a cell than the default pointwise sampling. If ``K`` is the local attenuation coefficient and ``PAR_{k+1}`` is the value at the shallower face of a cell of thickness ``\Delta z``, the cell-averaged value used is

```math
\overline{PAR} = PAR_{k+1} \frac{1 - e^{-K \Delta z}}{K \Delta z}.
```

For `TwoBandPhotosyntheticallyActiveRadiation`, the face values are also exposed as an additional `PAR_interface` auxiliary field. This can be useful on coarse grids, or wherever a flux-consistent estimate of the light available over a whole cell is preferred to a single point sample.

!!! note "Experimental"
    `interface_field` is a new option. For the two band model the red and blue bands' face-to-face attenuations are combined before the cell average above is taken, and this combined-band average has not yet been fully verified — treat it as experimental until confirmed against a reference solution.

## Prescribed attenuation model

`PrescribedAttenuationPAR` is a simpler model that integrates a prescribed attenuation coefficient downward from the surface, rather than computing attenuation from the chlorophyll concentration. At depth ``z`` the PAR is:

```math
PAR(z) = PAR_0 \exp\!\left(-\int_0^z K\, dz'\right),
```

where ``K`` is the attenuation coefficient (units: 1/m). By default ``K`` is a constant, but it may also be a function of position and time.

This model is used by default in `ImplicitBiology` and is useful when no chlorophyll-based feedback on light is desired. It is set up as:

```julia
using OceanBioME

light_attenuation = PrescribedAttenuationPAR(grid, surface_PAR; attenuation = 0.1)
```

where `surface_PAR` may be a constant or a function `f(x, y, t)`, and `attenuation` may be a constant or a function `f(x, y, z, t)`. `PrescribedAttenuationPAR` also accepts the `interface_field` keyword described in [Recording PAR at cell faces](@ref).

## Diagnosing the surface PAR from shortwave radiation

All of the models above take a `surface_PAR`, which is usually a constant or a function of horizontal position and time. When you have a shortwave radiation flux instead — for example from an atmospheric forcing dataset, or from a coupled model — `PARFromShortwave` wraps it and takes a fraction of it:

```math
PAR_0 = f_{PAR}Q_{sw},
```

where ``f_{PAR}`` is `photosynthetic_fraction_of_shortwave`, ``0.43`` by default, which may also vary in space and time. It is used in place of any other `surface_PAR`:

```julia
using OceanBioME

light_attenuation = TwoBandPhotosyntheticallyActiveRadiation(grid, PARFromShortwave(shortwave))
```

where `shortwave` may be a constant, a function, a `Field`, or a `FieldTimeSeries`, as may `photosynthetic_fraction_of_shortwave`.

When the shortwave is a mean over a cell partly covered by sea ice, and none of it passes through the ice, the light entering the open water is larger than the cell mean. Given the `sea_ice_concentration` ``c``, the fraction of the cell covered by ice, `PARFromShortwave` returns the light in the open water,

```math
PAR_0 = f_{PAR}\frac{Q_{sw}}{1 - c + \epsilon},
```

where ``\epsilon`` is half the machine epsilon. The light attenuation models then attenuate this open water light, so a rate which applies only to the open water part of the cell should be scaled by ``1 - c`` where it is used.

When OceanBioME is coupled to [NumericalEarth](https://github.com/NumericalEarth/NumericalEarth.jl), `PARFromShortwave(grid)` builds the surface field for you, and the coupled model writes the ocean's penetrating shortwave radiation (i.e. after reflection and any sea ice blocking) into it every time step.