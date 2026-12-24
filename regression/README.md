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
`--check` MARBL runs `carbonate_chemistry` and `light`, and PISCES `calcite_dissolution`, `light`, `environment`, `phytoplankton_growth`, `phytoplankton_losses`, `zooplankton`, `particle_transfers`, `particle_lability`, `nitrogen_redox`, `bacterial_remineralisation`, `fixed_organic_matter`, `iron_chemistry`, `silica_dissolution`, `external_inputs`, `bottom_boundary` and `preset_tendencies`. The script prints a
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
- `environment`: the column properties PISCES reads (`pisces_environment` in `pisces/environment.jl`), which the other
  checks give their components: a `MixedLayerProperties` at NEMO's turbocline depth `hmld` averaging `PAR` and its bands
  down to NEMO's light extinction depth (about 2350 m, the bottom of the level `nksr` holding the depth where 33 W/m² of
  its faintest band would fall to 1e-15 W/m², `traqsr.F90:401`, `trc_oce.F90:244-255`, which matters where the mixed
  layer is deeper, `DYFAMED`), `EuphoticDepth`s at 0.1 W/m² and at 1 % of the light entering the water, and a
  `DayLength` with `PISCESDayLength` at the column's `gphit`, given NEMO's light (`pisces_light`: `etot_ndcy`,
  `F_opt_ze1..3`, and `3 × F_opt_par_varsw × qsr / (1 - fr_i)` at the surface) and the time of the step, against NEMO's
  `heup`, `heup_01`, the shear rate `xdiss`, `M_strn`, and the mixed layer means `M_emoy`, `M_enanom` and `M_ediatm`
  (the band means weighted by each phytoplankton's absorption, `p4zopt.F90:133-134`).
- `phytoplankton_growth`: a `PISCESPlankton` with NEMO's nanophytoplankton `nano` and diatoms `diat` and the
  parameters of the case's namelist, against the process terms of `p4zprod.F90`: the production of each
  phytoplankton tracer (`T_prod_zprorcan__PHY`, `T_prod_zprochln__NCHL`, `T_prod_zprofen__NFe` and the diatoms'
  `zprorcad`, `zprochld`, `zprofed` and `zprodsil`), what the phytoplankton take up and release (`NO3`, `NH4`, `PO4`,
  `Fer`, `Si`, `DIC`, `DOC`; the oxygen, as 138/117 of the gross production and 2 per nitrogen of the nitrate uptake;
  and the alkalinity, as the nitrate less the ammonium uptake), and the cell sizes it computes for the next update
  against `sizen_out` and `sized_out`. NEMO's light (`pisces_light`), `hmld`, the complexed iron fraction `M_plig`, and
  the sizes `sizen_in`, `sized_in` and silicate half saturation `xksi_in` carried into the step are prescribed; the
  plankton hold the `environment` check's mixed layer (from which the band means and the shear come), euphotic depth
  and day length. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in
  the column, and elsewhere the absolute difference is held to that.
- `phytoplankton_losses`: the same `PISCESPlankton`, in a model with `DOC`, `POC` and `GOC` detritus sinking at NEMO's
  speeds, an `ExplicitCalciumCarbonate` given NEMO's calcite saturation and NEMO's oxygen, with its mortality
  parameters, against `p4zmort.F90`: the aggregation and linear mortality of each phytoplankton
  (`R_mort_zrespp`, `R_mort_ztortp`, `R_mort_zrespp2`, `R_mort_ztortp2`); and what all the plankton make and graze of
  the detritus and calcium carbonate against the sum of NEMO's terms of `p4zmort.F90`, `p4zmicro.F90` and
  `p4zmeso.F90`: the carbon of `POC` and `GOC` and their iron (against `SFe` and `BFe`), the biogenic silica (`GSi`),
  and the calcium carbonate with the dissolved inorganic carbon and alkalinity it takes and gives. The phytoplankton
  growth and shear come from the same fields as in `phytoplankton_growth`. In the phytoplankton and zooplankton
  checks the detritus carries the particulate iron of `POC` and `GOC` (`sPFe`, `bPFe`) and the biogenic silica of `GOC`
  (`PSi`), set to NEMO's `SFe`, `BFe` and `GSi`, which the zooplankton read; the biogenic silica dissolves as in
  `silica_dissolution`.
- `zooplankton`: the microzooplankton `microzoo` and mesozooplankton `mesozoo` of the same `PISCESPlankton`, with the
  parameters of the case's namelist, against every process term of `p4zmicro.F90` and `p4zmeso.F90`
  (`T_micro_*` and `T_meso_*`: the grazing of each prey and its chlorophyll, iron and silicon, the flux feeding and
  the breaking of large particles, the growth and mortality, the excretion and egestion, the iron, biogenic silica and
  calcium carbonate), and the tendency of every phytoplankton and zooplankton tracer against NEMO's `Jbio_`. The
  mesozooplankton's alkalinity term of calcium carbonate (`T_meso_zgrazcal__Alkalini`) is the difference of that of the
  calcite it dissolves and that it forms, so each part is also compared (against twice `T_meso_zgrazcal__DIC` and
  `T_meso_zprcaca__DIC`) at the terms' tolerance, and the difference, like the `Jbio_` in which growth, mortality and
  grazing nearly balance in places, at 1e-9. The mortality is proportional to `max(Z - 1e-9 mol C/L, 0)` of the
  zooplankton carbon `Z`, which in the low oxygen water of `HOT_O2…` is barely above the threshold, so the relative
  differences of the mortality terms are divided by `Z / (Z - 1e-9)`, the amplification of the rounding of `Z`.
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
  those of the `particle_lability` check, and the shear and the mixed layer and euphotic depths are the `environment`
  check's.
  NEMO's aggregation iron flux is `zagg × SFe / (POC + rtrn)` (`p4zagg.F90:89`), so the iron moved at the detritus's
  rate is multiplied by `POC / (POC + rtrn)`, with the dump's `rtrn`; without it the difference is
  `rtrn / (POC + rtrn)`, up to 1.4e-8. With the namelists' `wsbio2max = wsbio2` the `GOC` speed is the same at every
  depth. The relative difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the
  column, and elsewhere the absolute difference is held to that.
- `particle_lability`: the remineralisation rates of the `POC` and `GOC` of a `DissolvedParticulate` from a
  `ReactivityContinuum` set up as `p4z_poc_lab` and `p4z_goc_lab` (`p4zpoc.F90:247-442`): NEMO's lability classes (the
  dump's `alphan` and `reminp`), the `POC` steady and the `GOC` fresh in the `environment` check's mixed layer, the shrinking of `GOC`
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
  `xremikc`) as that of a `Detritus`, its PAR `etot` averaged over its mixed layer by a `MixedLayerProperties` (the
  `HyperbolicLightInhibition`'s `light`) for the nitrification, its daily mean PAR `etot_ndcy` for the fixation, its temperature, its sea ice concentration `fr_i`, its time step `rfact2` as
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
  with the parameters of the case's namelist, the `environment` check's mixed layer and euphotic depth, and the
  zooplankton carbon `ZOO + ZOO2` prescribed:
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
- `iron_chemistry`: a `SpeciatedIron` with the parameters of the case's namelist (`ligand`, `xlam1`,
  `xlamdust`, `scaveff`, `kfep`), with `particle_transfers`'s `DissolvedParticulate` whose `POC` and `GOC` carry the
  iron `sPFe` and `bPFe` and whose `GOC` carries the biogenic silica `PSi`, and scavenging by `POC`, `GOC`, calcite and
  `PSi`, against NEMO's iron chemistry
  (`p4zfechem.F90`): the free and bound iron `F_fechem_zFe3` and `F_fechem_zFeL1`, the complexed fraction `M_plig`, the
  colloidal iron `F_fechem_zfecoll`, the solubility `F_fechem_fe3sol` and every process term
  `T_fechem_<term>__<tracer>`; the tendencies of `Fe`, `sPFe` and `bPFe` against NEMO's `Fer`, `SFe` and `BFe` of `Jbio_`
  plus the iron of nitrogen fixation `T_sed_zfact`; and the sinking speeds of the particulate iron against `wsbio3` and
  `wsbio4`. The iron of the plankton (their uptake, mortality and grazing) and the detritus comes from a model with
  NEMO's temperature (`phytoplankton_growth`'s, with `bacterial_remineralisation`'s `ImplicitBacterialRemineralisation` with a
  `ImplicitBacterialIronUptake` (`feratb`, `xkferb`), the `ImplicitNitrogenFixation` of `nitrogen_redox` and `fixed_organic_matter`'s
  partition with a `fixed_iron_ratio` of 30e-6), where it is compared: the `PISCESPlankton`'s uptake rate of free iron
  against `consfe3_out`; the bacteria's uptake efficiency against `F_rem_zdepeff` (below the mixed layer and euphotic
  depths NEMO scales it by the depths of its T points, so there it is held to 1e-2, as the bacterial carbon in
  `bacterial_remineralisation`); and, with NEMO's bacterial carbon and efficiency, the bacterial iron and the iron of
  fixed nitrogen of each particulate class and of the dissolved iron against `T_rem_zbactfer` and `T_sed_zfact` (the
  latter held to `nitrogen_redox`'s 1e-9). The release of the particulate iron at the rates of `particle_lability`'s
  `ReactivityContinuum` is compared with `T_poc_zofer__Fer` and `T_poc_zofer2__Fer`. Prescribed: NEMO's light, the pH
  `-log10(hi_in)`, `consfe3_in`, the remineralisation rates, `CaCO3`, the dust concentration
  (recovered from `T_bc_zdustdep__Fer` of the second level, `p4zbc.F90:98-105`). The iron chemistry is given NEMO's own temperature and salinity,
  `M_tempis` and `M_salinprac`, as the model's `T` and `S`: `SpeciatedIron` uses the model's `T` and `S`
  directly, where NEMO converts its conservative temperature to an in-situ temperature as if it were potential temperature
  and its absolute salinity to practical salinity (`p4zche.F90:170-186`), so a model with NEMO's `T` and `S` differs from
  NEMO in the stability constant and the solubility below the surface. NEMO's `rtrn` is the `concentration_regularisation`
  of the complexed fraction; NEMO's aggregation iron flux divides by `POC + rtrn` (`p4zagg.F90:89`), so that term of its
  particulate iron tendencies is divided by `POC / (POC + rtrn)` before comparison. Free iron above its solubility is
  reached in one cell (`KERFIX_Fex3`), its oxidation by nitrate in the 16 anoxic cells with nitrate of
  `HOT_O2x0.02_200-1200m_NO3x0_450-850m`, colloidal iron above half the bound iron in 26 cells of each `HOT` case, and
  dark cells which keep a `consfe3` of earlier steps in all but `DYFAMED`; the least oxygen factor of the scavenging
  (10⁻³) and the least particle concentration are not reached. The relative difference is only measured where NEMO's
  value exceeds 1e-9 of its largest magnitude in the column, and elsewhere the absolute difference is held to that.
- `silica_dissolution`: `phytoplankton_growth`'s model, whose detritus's `GOC` carries the biogenic silica `PSi` and
  whose `SilicaDissolution` has the case's `xsiremlab`, `xsirem` and `xsilab`, the plankton's mixed layer and euphotic depth,
  NEMO's silicate at saturation `M_sio3eq` (NEMO computes it from its in-situ temperature where the dissolution reads its
  model temperature, `p4zche.F90:416`, `p4zrem.F90:207-209`) and its `rtrn` as the least undersaturation and the
  regularisation of the saturation, against `p4zrem.F90:201-230`: the dissolution of the biogenic silica into silicate
  (`T_rem_zosil__GSi`, `T_rem_zosil__Si`); the ratio of labile to refractory silica at the bottom of each cell
  (`F_rem_zfacsib`), from the labile fraction the dissolution rate is of; and the tendencies of `Si` and `PSi` against
  NEMO's `Jbio_Si` and `Jbio_GSi`, which also hold the plankton's uptake, losses and grazing, held to 1e-11 as those
  checks. No cell of the cases is supersaturated in silicate (where the least undersaturation would bind), and NEMO's
  T points and the cell centres are on the same side of the deepest of the mixed layer and euphotic depths in every
  cell; `DYFAMED`'s mixed layer reaches the floor, so its labile fraction is that of the surface everywhere. The relative
  difference is only measured where NEMO's value exceeds 1e-9 of its largest magnitude in the column, and elsewhere the
  absolute difference is held to that.
- `external_inputs`: OceanBioME's forcing functions for NEMO's external inputs below the surface: `DustDissolution` of
  iron, phosphate (whose phosphorus NEMO adds to its carbon unit phosphate) and silicate below the surface level
  (`p4zbc.F90:85-131`), evaluated at NEMO's T point depths `gdept`, with the dust deposition found from NEMO's release of
  iron in its second level, against `T_bc_zdustdep__Fer`, `__PO4` and `__Si`; `InorganicParticulateIronSource` with NEMO's
  `etot_ndcy` and `fr_i` (`p4zsed.F90:239-240`) against `T_sed_zsoufer__Fer`; and `DissolvedOrganicPhosphateRelease` with NEMO's
  `concdnh4` (`p4zsed.F90:264-265`) against `T_sed_concdnh4__PO4`. The relative difference is only measured where NEMO's
  value exceeds 1e-9 of its largest magnitude in the column, and elsewhere the absolute difference is held to that; the
  light limitation `1 - exp(-PAR / diazolight)` loses precision where the light is nearly zero (1.6e-10 at `BATS`). The
  surface inputs (dust, nitrogen deposition and rivers) are flux boundary conditions, with the alkalinity falling by one
  per nitrate added as NEMO's does (`p4zbc.F90:151,163`), and the iron from the sediments a prescribed field, which
  OceanBioME adds as they are, so they are not compared; the hydrothermal and sea ice iron and the ammonium deposition are
  not in the cases.
- `bottom_boundary`: a `MetamodelBurialSediment` with NEMO's burial, sedimentary denitrification and returns to the floor cell
  (`p4zsed.F90:94-216`), with the case's parameters, as the sea floor of the `PISCES` preset model of the
  `preset_tendencies` check (whose particles sink at NEMO's speeds, with first order upwind advection), against NEMO's
  process terms: the floor fluxes
  of the particulate organic carbon, particulate iron, calcium carbonate and biogenic silica against NEMO's losses of
  them from the floor cell (`T_sed_zws3__POC`, `T_sed_zws4__GOC`, `T_sed_zws3__SFe`, `T_sed_zws4__BFe`,
  `T_sed_zcaloss__CaCO3`, `T_sed_zsiloss__GSi`, times the floor cell's thickness), the iron buried against the iron
  lost, the silica buried against `T_sed_zsiloss__GSi + T_sed_zsiloss__Si`, the sediment's tendencies of the floor cell
  (the difference from the same model without it) against the sum of each tracer's `T_sed_z1pdenit`, `zpdenit`,
  `zolimit`, `zcaloss` and `zsiloss` terms, and the sediment's tendencies of the sinking tracers against zero. All three regimes of the calcite dissolution at
  the floor are reached (undersaturation above 0.2 at `HOT`, below -0.1 at `DYFAMED` and `KERFIX`, between at `BATS` and
  `NABE`); the nitrate and oxygen limits of the sedimentary remineralisation, the bounds of the denitrification metamodel,
  floors shallower than 1000 m and NEMO's cap on the speed of the particles leaving the floor cell are not reached.
- `preset_tendencies`: the `PISCES` preset in each column, with NEMO's state after sinking and given what one NEMO step
  cannot supply: NEMO's light (as `pisces_light`), its mixed layer depth `hmld` (a turbocline, where the preset's default
  is a buoyancy criterion), sea ice concentration `fr_i`, latitude and time, the dust deposition its iron scavenging
  reads, its calcite saturation `F_lys_zomegaca` and the calcite sinking at `wsbio2`, its pH from the previous step
  `hi_in` for the iron precipitation, its oxygen component with the case's time step as the timescale of the nitrate the
  denitrification and anammox may use (as in `nitrogen_redox`; the preset's is NEMO's reference step), the state it
  carried from earlier steps (`consfe3_in`, `sizen_in`, `sized_in`, `xksi_in`), and the two small sources of
  `p4zsed.F90` (`InorganicParticulateIronSource`, `DissolvedOrganicPhosphateRelease`) as forcings. After its state update
  these are also prescribed: the particles' remineralisation rates at the step (`remintpoc_used`, `remintgoc_used`,
  which NEMO recomputes once a day), the bacterial carbon and iron uptake efficiency (`F_rem_zdepbac`, `F_rem_zdepeff`,
  scaled by NEMO's T point depths below the mixed layer and euphotic depths), and what NEMO's chemistry computes with an
  in-situ temperature where the model has NEMO's model temperature: the free iron and complexed fraction
  (`F_fechem_zFe3`, `M_plig`) and the dissolution rate of the biogenic silica (`T_rem_zosil__Si / GSi`). The tendency of
  every tracer, with the sediment's returns to the floor cell and, for the sinking tracers, without the sinking, is
  compared with NEMO's `Jbio_ + Jlys_ + Jsed_` less, for the sinking tracers, their losses from the floor cell (which
  OceanBioME leaves to the sinking). NEMO's external inputs of `trc_bc` and `p4z_bc` (`Jtrcbc_`, `Jbc_`) and its air-sea
  fluxes (`Jflx_`) are boundary conditions and forcings the user attaches, and are not compared.
