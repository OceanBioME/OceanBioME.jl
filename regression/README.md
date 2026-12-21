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
julia --project run_regression.jl --check=tendencies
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

- `tendencies`: the `MARBL` preset for each column, with the case's plankton (the general sets are in
  `marbl/tendencies.jl`) and the preset's own nutrients, detritus, calcium carbonate and oxygen, MARBL's carbonate chemistry
  in place of the default, the preset's `BurialSediment` with MARBL's calcium and without the TEOS-10 conversion
  (with MARBL's `pressure` as the model's `pressure` field), and MARBL's state, light, dust and `o2_consumption_scalef` (which replaces the preset's oxygen
  in the case which has it, `cesm2.1`), with the iron of the dissolving dust and `iron_sed_flux` added as a forcing on `Fe`, against
  MARBL's `J_<tracer>`, separately above the floor cell and in it; the relative difference is only measured where `J`
  exceeds 1e-9 of its largest magnitude in the column, and elsewhere the absolute difference is held to that. Every
  tracer is held to the tolerance in every cell. The carbon dioxide of the coccolithophores is the model's own, from
  MARBL's carbonate chemistry (`marbl/carbonate_chemistry.jl`) at MARBL's pressure.

No column of the cases reaches the calcification of a bloom (`spC` above 2.5 mmol C/m³), and MARBL's
`DOP_loss_P_bal` is zero in all of them, so the cases check neither.

`test/test_MARBL_regression.jl` runs the `cesm2.1` carbonate, light and tendency checks as part of the test suite.
