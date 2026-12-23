# [External inputs](@id external_inputs)

Inputs to the ocean from outside the biogeochemistry (the atmosphere, rivers, the sea floor) are added with
Oceananigans' boundary conditions and forcings. A few have their own forcing functions here, for use as
`Forcing(f; discrete_form = true)`:

- [`DustDissolution`](@ref): an element released by dust deposited at the surface as it sinks and dissolves, decaying
  exponentially with depth, optionally not in the top cell and at given depths;
- [`IronDustDeposition`](@ref): MARBL's iron from dust, with a soft and a hard fraction;
- [`InorganicParticulateIronSource`](@ref): a small source of dissolved iron which saturates with the light and falls as the iron rises (no particulate pool is tracked);
- [`DissolvedOrganicPhosphateRelease`](@ref): phosphate released in proportion to the dissolved organic carbon, which takes none of it, so it adds phosphorus.

## PISCES's inputs

NEMO 4.2's PISCES adds these inputs (`trcbc.F90`, `p4zbc.F90`, `p4zsed.F90`). With the deposition of dust `dust`
(kg m⁻² s⁻¹), the surface fluxes of the dust's iron, phosphate and silicate and of the nitrogen deposition `F_Fe`, `F_PO₄`,
`F_Si` and `F_N` (mmol m⁻² s⁻¹, as the products of NEMO's deposition fields and its `rn_trsfac`), a field of the
sedimentary iron source `ironsed` (mmol Fe m⁻³ s⁻¹), and the light attenuation's `PAR` field:

```julia
using OceanBioME, Oceananigans
using Oceananigans.Units

surface(F) = FieldBoundaryConditions(top = FluxBoundaryCondition(-F)) # a flux into the ocean

boundary_conditions = (Fe = surface(F_Fe), PO₄ = surface(F_PO₄), Si = surface(F_Si),
                       NO₃ = surface(F_N), Alk = surface(-F_N)) # the alkalinity falls by one per nitrate added

dissolution(mass_fraction, molar_mass) =
    Forcing(DustDissolution(dust; mass_fraction, molar_mass, dissolution_length = 250 * 2); discrete_form = true) # wdust = 2 m/day

forcing = (Fe = (dissolution(0.035, 55.85e-6), Forcing(ironsed), Forcing(InorganicParticulateIronSource(PAR); discrete_form = true)),
           PO₄ = (dissolution(1e-3 / 117, 31e-6), Forcing(DissolvedOrganicPhosphateRelease(); discrete_form = true)),
           Si = dissolution(0.269, 28e-6))
```

The dust releases nothing in the top cell, and NEMO evaluates it at its T points, which are not the centres of its cells
(give their depths as `depth`). NEMO adds the phosphorus of the dust (a mass fraction of 1e-3) to a phosphate it holds in
carbon units, so it adds 1/117 of it in phosphorus, which is the mass fraction above. Rivers are fluxes at the surface (or
forcings over the depth they enter), with the alkalinity falling by one per nitrate they add. NEMO's iron from the
sediments is `sedfeinput` times a field of the area of the coastal margin in each cell, reduced with depth below 500 m,
over the cell's thickness and a day (`p4zbc.F90:331-362`), and its hydrothermal iron is likewise a prescribed field
(`p4zbc.F90:207-216`).
