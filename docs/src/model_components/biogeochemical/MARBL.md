# [MARBL](@id MARBL)

[`MARBL`](@ref) is a preset of the [`NutrientsPlanktonDetritus`](@ref npd_framework) framework after the Marine Biogeochemistry Library ([Long2021](@citet); tag `cesm2.2-n00`), the ocean biogeochemistry of CESM2. `MARBL(grid)` is its CESM2.1 configuration with MARBL's parameter values, and `MARBL(grid; coccolithophores = true)` its configuration with coccolithophores.

## Components

| Slot | Component | Tracers |
|------|-----------|---------|
| `nutrients` | [`NitrateAmmonia`](@ref) with nitrification limited by light, phosphate, silicate, and [`SimpleIron`](@ref) with [`ParticleScavenging`](@ref), a [`PrognosticLigand`](@ref) and particulate iron which sinks with the particulate organic carbon ([iron and ligand](@ref iron_and_ligand)) | `NO₃`, `NH₄`, `PO₄`, `Si`, `Fe`, `Lig` |
| `plankton` | [`ManyPhytoZoo`](@ref many_phyto_zoo): small phytoplankton, diatoms, diazotrophs and one zooplankton; with `coccolithophores = true` also coccolithophores, and the small phytoplankton no longer calcify | `spC`, `spChl`, `spP`, `spFe`, `spCaCO₃`, `diatC`, `diatChl`, `diatP`, `diatFe`, `diatSi`, `diazC`, `diazChl`, `diazP`, `diazFe`, `zooC`, and `T` |
| `detritus` | [`MultiElementRefractoryDissolvedParticulate`](@ref multi_element_detritus) sinking implicitly, with mineral ballast and, with a `dust_deposition`, dust | `DOC`, `DON`, `DOP`, `rDOC`, `rDON`, `rDOP` |
| `inorganic_carbon` | [`ImplicitCalciumCarbonate`](@ref) with MARBL's dissolution lengths and alkalinity | `DIC`, `Alk` |
| `oxygen` | [`Oxygen`](@ref) with nitrification, denitrification and the oxygen of nitrogen fixation | `O₂` |
| `light_attenuation` | [`SingleBandPhotosyntheticallyActiveRadiation`](@ref light) with the light at the cell faces | |
| `sediment` | [`BurialSediment`](@ref burial_sediment) with MARBL's burial coefficients and sedimentary denitrification | |

With coccolithophores the tracers `coccoC`, `coccoChl`, `coccoP`, `coccoFe` and `coccoCaCO₃` replace `spCaCO₃`, and the salinity `S` is one of the model's required tracers, for the carbon dioxide they depend on. The sediment also takes the salinity from the model, for the calcite saturation, so without coccolithophores the model must be given the tracer `S`, as an ocean model has.

Each default can be replaced by keyword, as for the other presets, and any other keyword argument goes to [`NutrientsPlanktonDetritus`](@ref).

## Differences from MARBL

- **Carbon chemistry.** The carbon dioxide of the coccolithophores and the calcite saturation at the sea floor are computed with OceanBioME's default [`CarbonChemistry`](@ref carbon-chemistry). MARBL has a seawater density of 1026 kg/m³, the fluoride constant of Dickson and Riley, its own bracketed pH solver, and a calcium concentration of 0.01028 S / 35 mol/kg where OceanBioME's is 0.0103 S / 35 mol/kg. The two differ by about one part in a million. MARBL's is

```@example MARBL
using OceanBioME
using OceanBioME: DRTSafeSolver
using OceanBioME.Models.CarbonChemistryModel: KF_dickson_riley

marbl_carbon_chemistry = CarbonChemistry(; density_function = (T, S, P, longitude, latitude) -> 1026,
                                           fluoride = KF_dickson_riley(),
                                           solver = DRTSafeSolver())
nothing # hide
```

  and can be given as `MARBL(grid; carbon_chemistry = marbl_carbon_chemistry)`; MARBL's calcium is matched by giving the `sediment` a `calcite_saturation_threshold` of `0.89 * 0.0103 / 0.01028`.
- **Iron sources.** The iron which MARBL releases from dissolving dust and adds from the sediments is not included. Both should be applied as a `Forcing` on `Fe`.
- **Sub-columns of light.** MARBL can be forced with the light under several sea ice categories in each column. Here the light is not split by default; pass a `light_attenuation` with [`SubcolumnPAR`](@ref light) to split it.
- **The sea floor.** The calcite saturation which decides whether calcium carbonate is buried is taken at the bottom face of the floor cell, where MARBL takes the cell centre.
- **Sinking out of the bottom.** With `sediment = nothing` the bottom is closed, and what reaches the sea floor remineralises in the floor cell with no burial.

## Comparison with MARBL

The tendencies of every tracer of this preset, given MARBL's carbon chemistry as above and MARBL's state and forcing, are compared with the output of MARBL's Fortran standalone driver in `regression/`. They agree to a relative difference of 10⁻¹¹ in every cell (10⁻⁹ for `Fe` and `Lig`) for four configurations: CESM2.1, CESM2.1 with coccolithophores, and two further sets of plankton with two phytoplankton and one zooplankton, and five phytoplankton and two zooplankton.

## Example

A column with a dust deposition, set to a uniform state and stepped forward:

```@example MARBL
using Oceananigans
using Oceananigans.Units

grid = RectilinearGrid(size = (1, 1, 20), extent = (1, 1, 1000))

biogeochemistry = MARBL(grid; dust_deposition = 1e-9, surface_PAR = 100)

model = NonhydrostaticModel(grid; biogeochemistry, tracers = :S, advection = nothing)

set!(model, T = 15, S = 35, NO₃ = 10, NH₄ = 0.5, PO₄ = 1, Si = 10, Fe = 5e-4, Lig = 1e-3, DIC = 2100, Alk = 2350, O₂ = 200,
            DOC = 10, DON = 1, DOP = 0.1,
            spC = 1, spChl = 0.2, spP = 0.008, spFe = 2e-5,
            diatC = 1, diatChl = 0.2, diatP = 0.008, diatFe = 2e-5, diatSi = 0.1,
            diazC = 0.1, diazChl = 0.02, diazP = 0.0008, diazFe = 2e-6, zooC = 0.5)

for _ in 1:10
    time_step!(model, 10minutes)
end

model.tracers.spC
```
