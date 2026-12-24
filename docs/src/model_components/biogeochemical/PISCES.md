# [PISCES](@id pisces_preset)

PISCES ([PEES-kays, /ˈpiːs.keːs/](https://forvo.com/word/pisc%C4%93s/#la)), the Pelagic Interactions Scheme for Carbon
and Ecosystem Studies ([Aumont2015](@citet)), is the ocean biogeochemistry of the [NEMO](https://www.nemo-ocean.eu/)
ocean model. [`PISCES`](@ref) builds the standard PISCES of NEMO 4.2.3 from the components of the
[NPD framework](@ref npd_framework), with the parameters of NEMO's reference namelist:

```@example pisces
using OceanBioME, Oceananigans

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 400))

biogeochemistry = PISCES(grid; latitude = 30)

Oceananigans.Biogeochemistry.required_biogeochemical_tracers(biogeochemistry)
```

The model must also have the temperature `T` (°C) and salinity `S` tracers, and a buoyancy for the mixed layer to be
diagnosed:

```@example pisces
model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), buoyancy = SeawaterBuoyancy())
```

## Components

| part | component | tracers |
|---|---|---|
| nutrients | [`NitrateAmmonia`](@ref) with nitrification shaded by light ([`HyperbolicLightInhibition`](@ref)), anammox and implicit nitrogen fixation ([`ImplicitNitrogenFixation`](@ref)); phosphate; [`SpeciatedIron`](@ref) (one ligand, scavenging by `POC`, `GOC`, `CaCO₃` and `PSi`, colloidal coagulation, precipitation); silicate | `NO₃`, `NH₄`, `PO₄`, `Fe`, `Si` |
| plankton | [`PISCESPlankton`](@ref): nanophytoplankton, diatoms, micro- and mesozooplankton | `nanoC`, `nanoChl`, `nanoFe`, `diatC`, `diatChl`, `diatFe`, `diatSi`, `microzooC`, `mesozooC` |
| detritus | [`DissolvedParticulate`](@ref) with PISCES's aggregation and shrinking ([`ClassTransfers`](@ref)), lability ([`ReactivityContinuum`](@ref), recomputed once a day), implicit bacteria with their iron uptake ([`ImplicitBacterialRemineralisation`](@ref)), the organic matter of fixed nitrogen with its iron, particulate iron and biogenic silica carried by the particles, and [`SilicaDissolution`](@ref); the large particles sink with a [`DepthDependantSinkingSpeed`](@ref) | `DOC`, `POC`, `GOC`, `sPFe`, `bPFe`, `PSi` |
| inorganic carbon | [`ExplicitCalciumCarbonate`](@ref), its calcite sinking with the large particles and its pH read by the iron precipitation | `DIC`, `Alk`, `CaCO₃` |
| oxygen | [`Oxygen`](@ref) with PISCES's anoxic remineralisation and denitrification | `O₂` |
| light | [`MultiBandPhotosyntheticallyActiveRadiation`](@ref) with [`TabulatedChlorophyllAttenuation`](@ref) | |
| sea floor | [`MetamodelBurialSediment`](@ref) | |

All concentrations are in mmol/m³ of their element: carbon (mmol C/m³), nitrogen (mmol N/m³), phosphorus
(mmol P/m³), iron (mmol Fe/m³), silicon (mmol Si/m³), oxygen (mmol O₂/m³); the alkalinity is in meq/m³ and the
chlorophyll in mg Chl/m³. The nitrogen and phosphorus of the plankton and the organic matter are at 16 and 1 per 117
of their carbon. The pages of the components describe their processes and how each compares with NEMO.

The mixed layer ([`MixedLayerProperties`](@ref), the `mixed_layer` keyword), the euphotic depth (an
[`EuphoticDepth`](@ref) where the light falls to 0.1 W/m²) and the day length ([`DayLength`](@ref) with
[`PISCESDayLength`](@ref) at the `latitude`) are each one object, which every component that reads it holds. The
`sea_ice_concentration` shades the plankton, the nitrification and the nitrogen fixation. Any component can be
replaced through the slot keywords (`nutrients`, `plankton`, `detritus`, `inorganic_carbon`, `oxygen`,
`light_attenuation`, `sediment`); the default iron precipitation reads the pH the default inorganic carbon computes,
so a replacement of one should be given the same field.

## External inputs

PISCES's dust deposition `dust` (kg/m²/s) scavenges iron at every depth inside the model when it is given as
`dust_deposition`. Everything else that enters from outside is added as Oceananigans forcings and boundary conditions:
the dissolution of the dust into iron, phosphate and silicate, the dust's and the atmosphere's surface fluxes, rivers,
the sedimentary and hydrothermal iron, the small light dependent iron source and the phosphate released with the
dissolved organic carbon of `p4zsed.F90`. [External inputs](@ref external_inputs) gives the recipe; from the same
`dust` field:

```julia
biogeochemistry = PISCES(grid; dust_deposition = dust)

dissolution(mass_fraction, molar_mass) =
    Forcing(DustDissolution(dust; mass_fraction, molar_mass, dissolution_length = 250 * 2); discrete_form = true)

forcing = (Fe = dissolution(0.035, 55.85e-6), PO₄ = dissolution(1e-3 / 117, 31e-6), Si = dissolution(0.269, 28e-6))
```

The air-sea fluxes of carbon dioxide and oxygen are boundary conditions on `DIC` and `O₂` (see
[`CarbonDioxideGasExchangeBoundaryCondition`](@ref) and [`OxygenGasExchangeBoundaryCondition`](@ref)).

## Differences from NEMO

The components follow NEMO 4.2.3, and `regression/pisces` compares each process, and with `preset_tendencies` the
total tendency of every tracer of this preset, with NEMO's in eight water columns. They differ in:

- **The mixed layer depth.** NEMO's PISCES uses its turbocline `hmld`, from the vertical diffusivity; the default
  `mixed_layer` is the depth where the buoyancy is 2.87 × 10⁻⁴ m/s² (a density 0.03 kg/m³) below the surface cell's.
  A `MixedLayerProperties(grid; depth)` takes a mixed layer depth from elsewhere.
- **Temperature and salinity.** NEMO's iron chemistry and silicate saturation use an in-situ temperature (from its
  conservative temperature as if it were potential) and practical salinity; here they use the model's `T` and `S`.
- **Memory of earlier steps.** NEMO computes the free iron with the plankton's uptake of the previous step, the
  phytoplankton sizes and the diatoms' silicate half saturation from the previous step, and the iron precipitation
  with the pH of the previous step; here they come from the previous state update and the pH from the current state.
- **Depths of T points.** Below the mixed layer and euphotic depths NEMO scales the bacteria and the labile silica by
  the depths of its T points, which can be up to 1 m from the cell centres used here.
- **Time step limits.** NEMO limits the nitrate its denitrification and anammox use to what there is in one time step;
  here that timescale is NEMO's reference step (5400 s), independent of the model's time step.
- **Aggregation iron.** NEMO divides the iron moved by aggregation by `POC + rtrn` (`p4zagg.F90:89`), a relative
  difference of up to 10⁻⁸.
- **Floor speed cap.** NEMO caps the speed at which particles leave the floor cell (`p4zsed.F90:96-101`); here it is
  the model's advection.
- **Multi-stage time steppers** update the column properties, speciation and uptake rates at each stage.

## Changes for users of the old PISCES

`PISCES` was previously a separate model (`OceanBioME.Models.PISCESModel`), which this preset replaces. The results
change throughout, since the preset follows NEMO 4.2.3.

**Construction.** `PISCES(; grid, ...)` is now `PISCES(grid; ...)`. Of its keywords, `light_attenuation`, `sediment`,
`open_bottom`, `scale_negatives`, `invalid_fill_value`, `particles`, `modifiers`, `oxygen`, `inorganic_carbon`,
`carbon_chemistry` and `latitude` (now a number or `nothing`) keep their meaning. These are replaced:

| old keyword | now |
|---|---|
| `grid` (keyword) | the first argument |
| `phytoplankton`, `zooplankton` | `plankton = PISCESPlankton(grid; phytoplankton, zooplankton)` |
| `dissolved_organic_matter`, `particulate_organic_matter`, `sinking_speeds` | `detritus` |
| `nitrogen`, `iron`, `silicate`, `phosphate` | `nutrients = Nutrients(nitrogen, phosphate, iron, silicate)` |
| `surface_photosynthetically_active_radiation` | `surface_PAR` |
| `mixed_layer_depth`, `mean_mixed_layer_light`, `mean_mixed_layer_vertical_diffusivity`, `mixed_layer_shear`, `background_shear` | `mixed_layer = MixedLayerProperties(...)` |
| `euphotic_depth`, `day_length` | built by the preset and shared; give a `plankton` to change them |
| `first_anoxia_threshold`, `second_anoxia_threshold` | `Oxygen`'s `low_oxygen_limit` and `low_oxygen_width` |
| `nitrogen_redfield_ratio`, `phosphate_redfield_ratio` (16/122, 1/122) | `PISCESPlankton`'s `nitrogen_ratio` and `phosphorus_ratio` (16/117, 1/117) |
| `silicate_climatology` | the diatoms' silicate half saturation, computed as NEMO does |
| `calcite_saturation` | computed by the `ExplicitCalciumCarbonate` |
| `FT` | the grid's float type |

`PrescribedLatitude`, `ModelLatitude` and `PISCESModel` are removed. `DepthDependantSinkingSpeed` is now the
detritus's large particle sinking speed: `minimum_speed` and `maximum_speed` keep their meaning, with NEMO's defaults of
50 m/day; `maximum_depth` (which the old formula did not use) is replaced by `length_scale`, the depth over which the
speed rises by `maximum_speed - minimum_speed` (NEMO's `wsbio2scale`, 5000 m); it holds the `mixed_layer` and
`euphotic_depth` below whose deepest it accelerates, gives a positive speed at the bottom face of each cell, and never
decelerates.

**Tracers.**

| old | new | old | new |
|---|---|---|---|
| `P` | `nanoC` | `Z` | `microzooC` |
| `PChl` | `nanoChl` | `M` | `mesozooC` |
| `PFe` | `nanoFe` | `SFe` | `sPFe` |
| `D` | `diatC` | `BFe` | `bPFe` |
| `DChl` | `diatChl` | | |
| `DFe` | `diatFe` | | |
| `DSi` | `diatSi` | | |

The others keep their names. `T` and `S` are no longer required by the biogeochemistry, so the model must name them.

**Units.** Iron (`Fe`, `nanoFe`, `diatFe`, `sPFe`, `bPFe`) was in μmol Fe/m³ and is now in mmol Fe/m³: divide initial
conditions, forcings and boundary conditions by 1000.

**Processes.** NEMO 4.2.3's anoxic factors in place of the thresholds of Aumont et al. (2005); NEMO's iron chemistry
(one ligand with light and uptake, colloidal coagulation, precipitation, scavenging which keeps 10⁻⁶ of what it takes)
in place of the simple iron; the lability of the particles and diagnosed bacteria in place of fixed remineralisation
rates; silica dissolution with a labile fraction; tabulated chlorophyll attenuation and the euphotic depth at 0.1 W/m²
(not 1/1000 of the surface light); NEMO's dark time with a constant diffusivity (not the model's); `PISCESDayLength`
(not `CBMDayLength`); the latitude of the grid by default (not 45°N); NEMO's calcite production and dissolution and the
iron of fixed nitrogen; NEMO's zooplankton feeding window and flux feeding; and PISCES's sea floor by default, where
the particles previously left the domain.

## Validation

`validation/PISCES/column.jl` runs the preset in a water column at the Bermuda Atlantic Time-series Study site.
