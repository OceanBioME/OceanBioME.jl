using OceanBioME: DustDissolution, InorganicParticulateIronSource, DissolvedOrganicPhosphateRelease
using Oceananigans: Clock
using Oceananigans.AbstractOperations: KernelFunctionOperation

# the element of dust, its mass fraction and molar mass (kg / mmol) in `p4zbc.F90:105,122,131`, with the phosphorus added
# to PISCES's carbon unit phosphate
pisces_dust_elements(case) = (Fe = ("Fer", pisces_namelist_parameter(case, "mfrac"), 55.85e-6),
                              PO₄ = ("PO4", 1e-3 / 117, 31e-6),
                              Si = ("Si", 0.269, 28e-6))

"""
    pisces_external_inputs_regression(arch, case; tolerance = 1e-9, threshold = 1e-9)

Compare the external inputs of NEMO's `trc_bc` and `p4z_bc`, and the two small sources of `p4z_sed`, in every column of
`case` with OceanBioME's forcings and boundary conditions:

- `DustDissolution` of iron, phosphate and silicate below the surface level (p4zbc.F90:85-131), at NEMO's T point depths
  `gdept`, with the dust deposition found from NEMO's release of iron in its second level, against `T_bc_zdustdep__Fer`,
  `__PO4` and `__Si`;
- `InorganicParticulateIronSource` with NEMO's daily mean PAR `etot_ndcy` and sea ice concentration (p4zsed.F90:239-240) against
  `T_sed_zsoufer__Fer`;
- `DissolvedOrganicPhosphateRelease` with NEMO's `concdnh4` (p4zsed.F90:264-265) against `T_sed_concdnh4__PO4`.

The relative difference is only measured where NEMO's value exceeds `threshold` of its largest magnitude in the column,
and elsewhere the absolute difference is held to that. NEMO's surface inputs (dust, nitrogen deposition and rivers) are
flux boundary conditions and its iron from the sediments a prescribed field, which OceanBioME adds as they are, so they
are not compared; its hydrothermal and sea ice iron are off in the cases.
"""
function pisces_external_inputs_regression(arch, case; tolerance = 1e-9, threshold = 1e-9)
    depths = pisces_variable(case, "gdept")
    dissolution_length = 250 * pisces_namelist_parameter(case, "wdust") # m

    parameter(name) = pisces_namelist_parameter(case, name)

    dust_elements = pisces_dust_elements(case)
    iron_release = pisces_tendency(case, "Fer"; term = "T_bc_zdustdep") # mmol Fe m⁻³ s⁻¹
    _, iron_fraction, iron_molar_mass = dust_elements.Fe

    # the dust deposition (kg m⁻² s⁻¹) which releases NEMO's iron in its second level
    dust = iron_release[2, :] ./ (iron_fraction / iron_molar_mass * 0.03 / dissolution_length .* exp.(-depths[2, :] ./ dissolution_length))

    quantities = merge(NamedTuple{map(name -> Symbol(:dust_, name), keys(dust_elements))}(map(element -> "T_bc_zdustdep__" * element[1], values(dust_elements))),
                       (zsoufer = "T_sed_zsoufer__Fer", concdnh4 = "T_sed_concdnh4__PO4"))

    differences = Dict(name => (0.0, 0.0) for name in keys(quantities))

    for column in axes(depths, 2)
        grid = pisces_column_grid(arch, case, column)
        clock = Clock(time = zero(grid))

        centre(values) = (field = CenterField(grid); set_from_reference!(field, values, column); field)
        compare!(name, computed, expected) =
            differences[name] = max.(differences[name], reference_difference(computed, expected, column;
                                                                             threshold = threshold * maximum(abs, expected[:, column])))

        fields = (Fe = centre(pisces_tracer(case, "Fer")), PO₄ = centre(pisces_tracer(case, "PO4")), DOC = centre(pisces_tracer(case, "DOC")))
        evaluate(forcing) = Field(KernelFunctionOperation{Center, Center, Center}(forcing, grid, clock, fields))

        depth = centre(depths)

        for (name, (nemo_name, mass_fraction, molar_mass)) in pairs(dust_elements)
            release = DustDissolution(dust[column]; mass_fraction, molar_mass, dissolution_length, depth)
            compare!(Symbol(:dust_, name), evaluate(release), pisces_tendency(case, nemo_name; term = "T_bc_zdustdep"))
        end

        iron_source = InorganicParticulateIronSource(centre(pisces_variable(case, "etot_ndcy"));
                                             light_saturation = parameter("diazolight"),
                                             sea_ice_concentration = pisces_variable(case, "fr_i")[column])

        compare!(:zsoufer, evaluate(iron_source), pisces_tendency(case, "Fer"; term = "T_sed_zsoufer"))

        phosphorus_release = DissolvedOrganicPhosphateRelease(; phosphate_half_saturation = 1e6 * parameter("concdnh4") / 117)
        compare!(:concdnh4, evaluate(phosphorus_release), pisces_tendency(case, "PO4"; term = "T_sed_concdnh4"))
    end

    return [(; case, quantity = quantities[name], absolute = differences[name][1], relative = differences[name][2], tolerance)
            for name in keys(quantities)]
end
