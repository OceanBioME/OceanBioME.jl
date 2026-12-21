# Regression against Fortran models

Compares OceanBioME with output of two Fortran biogeochemical models, one tendency evaluation per water column:
[MARBL](https://github.com/marbl-ecosys/MARBL) (`marbl/`) and the PISCES of
[NEMO](https://www.nemo-ocean.eu) 4.2.3 (`pisces/`). `common.jl` holds what both use: setting a column's fields
from the reference, whose levels count down from the surface, and the largest differences from it.

## Running

```sh
cd regression
julia --project -e 'using Pkg; Pkg.instantiate()'
julia --project run_regression.jl
julia --project run_regression.jl --case=general5 --check=carbonate_chemistry --output=results.md
julia --project run_regression.jl --check=tendencies
julia --project run_regression.jl --model=pisces --case=BATS
```

`--model` is `marbl` (the default) or `pisces`. Without `--case` every case of the model runs, and without
`--check` MARBL runs `carbonate_chemistry` and `light`, and PISCES `calcite_dissolution`, `light`, `phytoplankton_growth`, `phytoplankton_losses`, `particle_transfers`, `particle_lability`, `nitrogen_redox`, `bacterial_remineralisation` and `fixed_organic_matter`. The script prints a
markdown table of the largest absolute and relative difference for each case and quantity, writes it to `--output`
(`<model>_regression.md` by default), and exits non-zero if any relative difference exceeds its tolerance.

## MARBL

Output of the MARBL Fortran standalone driver (tag `cesm2.2-n00`, `call_compute_subroutines` test) for four cases:

| case | plankton |
|---|---|
| `cesm2.1` | MARBL's stock baseline: small phytoplankton, diatoms, diazotrophs, one zooplankton |
| `cesm2.1+cocco` | as `cesm2.1` plus coccolithophores |
| `general2` | small phytoplankton and diatoms, one zooplankton |
| `general5` | five phytoplankton (two calcifiers, two silicifiers), two zooplankton, one eating the other |

The MARBL output for each case (`<case>.history.nc`, `<case>.initial_conditions.nc` and
`<case>.settings`) is published at [10.5281/zenodo.25390011](https://doi.org/10.5281/zenodo.25390011)
and is downloaded with DataDeps on first use.

### Checks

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

## PISCES

Output of NEMO 4.2.3's standard PISCES (`P4Z`, without the ligand tracer or the sediment model) in single water
columns: the stations `BATS`, `HOT`, `KERFIX`, `NABE` and `DYFAMED` of the PISCES 1D demonstrator in the second model
year, and three made from them to reach rarely used branches: `HOT_O2x0.02_200-1200m_NO3x0_450-850m` (oxygen × 0.02
between 200 and 1200 m and no nitrate between 450 and 850 m), `BATS_PO4x0.03` (phosphate × 0.03) and `KERFIX_Fex3`
(iron × 3). NEMO is patched to write, at one time step, `pisces_<case>.nc` holding the
state `p4z_sms` was called with (`<tracer>`), the state after sinking that its tendencies are evaluated from
(`<tracer>_postsink`), the total tendency (`J_<tracer>`), that of each stage (`Jtrcbc_`, `Jbc_`, `Jbio_`, `Jlys_`,
`Jsed_`, `Jflx_`) and of each process term (`T_<routine>_<term>__<tracer>`) before the scaling of negative
concentrations, the fields carried between time steps, intermediate rates and factors, and the physical forcing; the
README that comes with the files describes every variable. Each case's dump and the PISCES namelist NEMO wrote for
it (`<case>.output.namelist.pis`) are published, with the patch and scripts that made them, at
[10.5281/zenodo.25501086](https://doi.org/10.5281/zenodo.25501086) and are downloaded with DataDeps on first use.

`pisces/cases.jl` builds a column's grid from NEMO's level depths `gdepw` down to the bottom of the deepest wet level
`mbkt`, and converts NEMO's tracers (mol/L, of carbon for `PO4`, `NO3` and `NH4`, g Chl/L for chlorophyll) to
OceanBioME's units (mmol/m³ of the element, mg Chl/m³), with NEMO's C:P and C:N of 117:1 and 117:16. A check
names the NEMO tracer behind each of its model's tracers. `pisces_tracer` gives the state after sinking,
`set_from_pisces!` sets a model's tracers from it, `pisces_tendency` gives a total, stage or process tendency to compare
with `reference_difference`, `pisces_namelist_parameter` reads the parameters NEMO ran with, and `pisces_attribute` the dump's global attributes
(e.g. the time step `rfact2`).

NEMO's calcite saturation (`F_lys_zomegaca`) and pH (`pisces_total_pH`) are prescribed to the models rather than
computed by `CarbonChemistry`, which differs from NEMO's `p4zche.F90` and `p4zlys.F90` at the five demonstrator stations by up to
2.1e-3 in pH and 0.9-1.4 % in the carbonate ion and saturation. NEMO

1. applies the pressure corrections of K₁, K₂ and K_B on the seawater scale (`p4zche.F90:318-320,393`), where
   `CarbonChemistry` applies them on the total scale;
2. converts back from the seawater scale with a hydrogen fluoride constant that is itself on the seawater scale
   (`p4zche.F90:388`), so its K₁, K₂ and K_B are 0.24-0.45 % larger even at the surface;
3. takes K_W, whose constant is the total scale one, and K_P1-3 and K_Si as seawater scale constants
   (`p4zche.F90:282,321`), giving a K_W 1.3-1.7 % and K_P and K_Si about 0.2 % from `CarbonChemistry`'s;
4. adds `rtrn` (1.1e-16) to the denominator of the carbonate ion (`p4zlys.F90:81`), which is about 1e-14, lowering
   the carbonate ion and saturation by 0.9-1.4 %.

K₁ and K₂ account for up to 1.7e-3 of the pH, K_B for 6e-4 and K_W for 2e-4.

### Checks

- `calcite_dissolution`: `ExplicitCalciumCarbonate`, given NEMO's saturation, its `kdca` and `nca` as the
  dissolution rate (per month of 365/12 days) and exponent, and its exponent of 0.11 between a saturation of 0.8 and
  saturation (`p4zlys.F90:96-113`), against NEMO's `Jlys_CaCO3`, `Jlys_DIC` and `Jlys_Alkalini`.
- `light`: `MultiBandPhotosyntheticallyActiveRadiation` with `TabulatedChlorophyllAttenuation` (NEMO's red-green-blue
  table, `trc_oce.F90:92-153`, and PISCES's chlorophyll limits, `p4zopt.F90:91-99`), forced by
  `PARFromShortwave(qsr; photosynthetic_fraction_of_shortwave = 3 * F_opt_par_varsw, sea_ice_concentration = fr_i)`
  divided equally between the three bands (NEMO's `par_varsw` is the share of each band, `p4zopt.F90:350`), and the sum
  of `NCHL` and `DCHL`, against NEMO's bands `F_opt_ze1`, `F_opt_ze2`, `F_opt_ze3` and their total `etot`; the
  relative difference is only measured where NEMO's light exceeds 1e-12 W/m², and elsewhere the absolute difference
  is held to 1e-12 W/m², since NEMO stops attenuating at the level `nksr` where its light would fall below 1e-15 W/m²
  for 33 W/m² of the bluest band (`trc_oce.F90:216-257`) and leaves the light zero below it.
- `phytoplankton_growth`: a `PISCESPlankton` with NEMO's nanophytoplankton `nano` and diatoms `diat` and the
  parameters of the case's namelist, against the process terms of `p4zprod.F90`: the production of each
  phytoplankton tracer (`T_prod_zprorcan__PHY`, `T_prod_zprochln__NCHL`, `T_prod_zprofen__NFe` and the diatoms'
  `zprorcad`, `zprochld`, `zprofed` and `zprodsil`), what the phytoplankton take up and release (`NO3`, `NH4`, `PO4`,
  `Fer`, `Si`, `DIC`, `DOC`; the oxygen, as 138/117 of the gross production and 2 per nitrogen of the nitrate uptake;
  and the alkalinity, as the nitrate less the ammonium uptake), and the cell sizes it computes for the next update
  against `sizen_out` and `sized_out`. What other components will provide is prescribed from the dump: the light bands
  `F_opt_ze1..3`, their means over the mixed layer, `hmld`, `heup_01`, the day length `M_strn`, the complexed iron
  fraction `M_plig`, and the sizes `sizen_in`, `sized_in` and silicate half saturation `xksi_in` carried into the step.
  NEMO averages the light over the mixed layer only down to the deepest level the light reaches (about 2350 m,
  `p4zopt.F90:266`, `traqsr.F90:401`), which matters where the mixed layer is deeper (`DYFAMED`); the band means are
  computed so. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in
  the column, and elsewhere the absolute difference is held to that.
- `phytoplankton_losses`: the same `PISCESPlankton`, in a model with `DOC`, `POC` and `GOC` detritus and an
  `ExplicitCalciumCarbonate` given NEMO's calcite saturation, with NEMO's shear `xdiss` and its mortality parameters,
  against `p4zmort.F90`: the aggregation and linear mortality of each phytoplankton (`R_mort_zrespp`, `R_mort_ztortp`,
  `R_mort_zrespp2`, `R_mort_ztortp2`), the tendency of each phytoplankton tracer (against the sum of its `T_prod` and
  `T_mort` terms), the carbon of the losses to `POC` and `GOC` and their iron (against `SFe` and `BFe`) by class, their
  silicon (against `GSi`), and the calcium carbonate formed with them, with the dissolved inorganic carbon and
  alkalinity it takes (`T_mort__CaCO3`, `T_mort__DIC`, `T_mort__Alkalini`). The phytoplankton growth comes from the
  same prescribed fields as in `phytoplankton_growth`, whose production terms are compared there one by one. In both
  checks the detritus carries the particulate iron of `POC` and `GOC` (`sPFe`, `bPFe`) and the biogenic silica of `GOC`
  (`PSi`), set to NEMO's `SFe`, `BFe` and `GSi`.
- `particle_transfers`: a `DissolvedParticulate` with `DOC`, `POC` and `GOC` and the `ClassTransfers` of PISCES's
  aggregation (the bilinear terms of `p4zagg.F90:79-105`, with 0.3 of the `DOC` able to aggregate, NEMO's coefficients
  in (mol C/L)⁻¹ day⁻¹ converted to (mmol C/m³)⁻¹ s⁻¹) and the shrinking of `GOC` into `POC` at `solgoc` times its
  remineralisation rate (`p4zpoc.F90:128,535`), against the process terms of `p4zagg.F90` and `p4zpoc.F90`: each of
  NEMO's aggregation statements (`T_agg_zagg`, `zaggdoc`, `zaggdoc2`, `zaggdoc3`) for the classes it changes, by a
  model with only its terms; the remineralisation and shrinking (`T_poc_zorem`, `zorem2`, `orem3`) from the rates the
  detritus applies (`class_remineralisation_rate`, `class_transfer_rate`); the detritus's tendency of each class with all
  the terms against the sum of the `T_agg` and `T_poc` terms; NEMO's particulate iron (`SFe`, `BFe`) moved at those
  rates against its iron terms of the two routines (`T_agg_zaggfe`, `T_poc_zofer`, `T_poc_zofer2`); and the sinking
  speeds, `wsbio` for `POC` and a function of the depth below the mixed layer and euphotic zone for `GOC`
  (`p4zsink.F90:89-96`), at the bottom face of each level, against `wsbio3` and `wsbio4`. The remineralisation rates are
  those of the `particle_lability` check, and NEMO's shear `xdiss`, `hmld` and `heup_01` are prescribed.
  NEMO's aggregation iron flux is `zagg × SFe / (POC + rtrn)` (`p4zagg.F90:89`), so the iron moved at the detritus's
  rate is multiplied by `POC / (POC + rtrn)`, with the dump's `rtrn`; without it the difference is
  `rtrn / (POC + rtrn)`, up to 1.4e-8. With the namelists' `wsbio2max = wsbio2` the `GOC` speed is the same at every
  depth. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the
  column, and elsewhere the absolute difference is held to that.
- `particle_lability`: the remineralisation rates of the `POC` and `GOC` of a `DissolvedParticulate` from a
  `ReactivityContinuum` set up as `p4z_poc_lab` and `p4z_goc_lab` (`p4zpoc.F90:247-442`): NEMO's lability classes (the
  dump's `alphan` and `reminp`), the `POC` steady and the `GOC` fresh in the mixed layer `hmld`, the shrinking of `GOC`
  into `POC` carrying its lability, the temperature dependence `exp(0.0631 T)`, NEMO's sinking speeds, and NEMO's
  production and consumption of the two classes by the other processes, `M_prodpoc`, `M_conspoc`, `M_prodgoc` and
  `M_consgoc`, prescribed; against `remintpoc_used` and `remintgoc_used`, which NEMO recomputes at the dump step, the
  first of a day. The lability classes of the gamma distribution are also compared with `alphan` and `reminp`, to
  1e-9: NEMO's incomplete gamma function (`gamain`, `p4zpoc.F90`) differs from `ReactivityContinuum`'s by up to
  2.7e-10.
- `nitrogen_redox`: `NitrateAmmonia` with `HyperbolicLightInhibition`, `oxygen_limited_nitrification`, `anammox_nitrate_ratio` and
  `ImplicitNitrogenFixation`, and `Oxygen` with NEMO's anoxic fraction, denitrification and stoichiometry
  (`trcini_pisces.F90:189-194`, `p4zint.F90:87-96`, `p4zrem.F90:112-166`, `p4zsed.F90:222-254`), given NEMO's state after
  sinking, its remineralisation of dissolved organic carbon `zremikc × DOC` (from `M_xlimbac`, `F_rem_zdepbac` and
  `xremikc`) as that of a `Detritus`, its PAR averaged over the mixed layer `M_emoy` for the nitrification, its daily
  mean PAR `etot_ndcy` for the fixation, its temperature, its sea ice concentration `fr_i`, its time step `rfact2` as
  the time over which denitrification and anammox may take the nitrate and its `rtrn` as the nitrate they leave,
  against NEMO's `M_nitrfac`, `M_nitrfac2`, `T_rem_zonitr__NO3`, `T_rem_zdenitnh4__NH4`, `T_rem_zdenitnh4__NO3`,
  `T_rem_denitr__NO3`, the sum of the `T_rem_` terms of `NO3` and of `O2` (which holds the oxic remineralisation
  `zolimic`), three times `T_sed_zfact__NH4` (the nitrogen NEMO fixes, a third of which it puts into ammonium) and the
  share `3 o2nit / (2 o2ut + 3 o2nit)` of `T_sed_zfact__O2` (the oxygen of the nitrification of that nitrogen); the
  relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the column, and
  elsewhere the absolute difference is held to that. The differences left are NEMO's own round-off amplified by
  cancellation: `1 - exp(-PAR / diazolight)` in the fixation where the light is nearly zero (1.6e-10 at BATS) and
  `1 - nitrfac2` in the nitrate-free denitrifying cell (1.0e-10), whose rounding depends on the units it is computed in.
  NEMO caps the oxic remineralisation by the oxygen there is in a time step (`p4zrem.F90:118`), which is not done here;
  it does not bind in any cell of the cases.
- `bacterial_remineralisation`: a `DissolvedParticulate` whose `DOC` is remineralised by an `ImplicitBacterialRemineralisation`
  with the parameters of the case's namelist, `hmld`, `heup_01` and the zooplankton carbon `ZOO + ZOO2` prescribed:
  its bacterial carbon against `F_rem_zdepbac` above the deepest of the mixed layer and euphotic depths and below it,
  its limitation against `M_xlimbac`, and, with NEMO's bacterial carbon, its tendency of the `DOC` and remineralised
  carbon against `T_rem_ztemp__DOC` and `T_rem_ztemp__DIC` (NEMO's oxic and anoxic remineralisation together). Below the
  depth NEMO scales the bacterial carbon by the depths of its T points, `gdept` (`p4zrem.F90:102`), which are up to 1 m
  from the cell centres, so there the difference is about 1e-3 and held to 1e-2.
- `fixed_organic_matter`: a `DissolvedParticulate` with a `fixed_nitrogen_partitioning` of a third to `DOC`, two ninths to
  `POC` and a ninth to `GOC` (NEMO's `xtemp13` and `xtemp23 = xtemp13²`, `p4zsed.F90:248-257,351-352`) and
  `NitrateAmmonia` with the `ImplicitNitrogenFixation` of the `nitrogen_redox` check, against `T_sed_zfact__DOC`,
  `__POC`, `__GOC` (at NEMO's 16/117 mol N / mol C, as `Abiotic`'s currency is nitrogen), `__NH4` and `__PO4`. The
  tolerance is that of `nitrogen_redox`, whose fixation differs by up to 1.6e-10 where the light is almost zero.
