# MARBL regression

Compares OceanBioME with output of the [MARBL](https://github.com/marbl-ecosys/MARBL) Fortran
standalone driver (tag `cesm2.2-n00`, `call_compute_subroutines` test) for four cases:

| case | plankton |
|---|---|
| `cesm2.1` | MARBL's stock baseline: small phytoplankton, diatoms, diazotrophs, one zooplankton |
| `cesm2.1+cocco` | as `cesm2.1` plus coccolithophores |
| `general2` | small phytoplankton and diatoms, one zooplankton |
| `general5` | five phytoplankton (two calcifiers, two silicifiers), two zooplankton, one eating the other |

The MARBL output for each case (`<case>.history.nc`, `<case>.initial_conditions.nc` and
`<case>.settings`) is published at [10.5281/zenodo.25390011](https://doi.org/10.5281/zenodo.25390011)
and is downloaded with DataDeps on first use.

## Running

```sh
cd regression
julia --project -e 'using Pkg; Pkg.instantiate()'
julia --project run_regression.jl
julia --project run_regression.jl --case=general5 --check=carbonate_chemistry --output=results.md
julia --project run_regression.jl --case="cesm2.1, general2, general5" --check=tendencies
```

The script prints a markdown table of the largest absolute and relative difference for each case and
quantity, writes it to `--output`, and exits non-zero if any relative difference exceeds its tolerance.

## Checks

- `carbonate_chemistry`: `CarbonChemistry`, set up as MARBL's carbonate solver, against MARBL's
  `pH_3D`, `H2CO3`, `CO3`, and the calcite and aragonite saturation `CO3 / co3_sat_calc` and
  `CO3 / co3_sat_arag`.
- `light`: `SingleBandPhotosyntheticallyActiveRadiation`, forced by `0.45 * Σ FRACR_BIN * QSW_BIN`,
  split into MARBL's ice radiation sub-columns, and the sum of the case's `*Chl` tracers, against
  MARBL's `PAR_avg`; the relative difference is only
  measured where `PAR_avg` exceeds 1e-12 W/m², and elsewhere the absolute difference is held to 1e-12 W/m², since MARBL zeroes light below 1e-19 W/m² in each ice
  radiation sub-column separately.

- `tendencies`: a `NutrientsPlanktonDetritus` model of each column with `ManyPhytoZoo` plankton set up as the
  case's plankton (the general sets are in `tendencies.jl`), `MultiElementRefractoryDissolvedParticulate` detritus,
  MARBL's iron, ligand, oxygen and nitrogen redox, `ImplicitCalciumCarbonate`, and MARBL's state, light, dust and
  `o2_consumption_scalef`, with the iron of the dissolving dust and `iron_sed_flux` added as a forcing on `Fe`, against
  MARBL's `J_<tracer>`, separately above the floor cell and in it; the relative difference is only measured where `J`
  exceeds 1e-9 of its largest magnitude in the column, and elsewhere the absolute difference is held to that. The plankton and the semi-labile dissolved organic matter are
  held to the tolerance in every cell, and the other tracers above the floor cell only, since MARBL's sediments act
  in the floor cell. `general5`'s coccolithophores (`cocco`) need traits `ManyPhytoZoo` does not have, so there only
  its other plankton, and `SiO3` above the floor cell, are. Not for `cesm2.1+cocco`.

No column of the cases reaches the calcification of a bloom (`spC` above 2.5 mmol C/m³), and MARBL's
`DOP_loss_P_bal` is zero in all of them, so the cases check neither.

`test/test_MARBL_regression.jl` runs the `cesm2.1` carbonate, light and tendency checks as part of the test suite.
