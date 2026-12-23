using OceanBioME: DissolvedParticulate, ExplicitCalciumCarbonate, MetamodelBurialSediment, burial_diagnostics
using Oceananigans.Advection: UpwindBiased
using Oceananigans.Units: day

# NEMO's tracers which the bottom boundary returns to, and its process terms of the floor cell's returns (p4zsed.F90:151-206)
const pisces_bottom_tracers = (DOC = "DOC", NH₄ = "NH4", NO₃ = "NO3", PO₄ = "PO4", O₂ = "O2", DIC = "DIC", Alk = "Alkalini", Si = "Si")

const pisces_bottom_returns = (DOC = ("z1pdenit", "zolimit"), NH₄ = ("zpdenit", "zolimit"), NO₃ = ("zpdenit",),
                               PO₄ = ("zpdenit", "zolimit"), O₂ = ("zolimit",), DIC = ("zpdenit", "zolimit", "zcaloss"),
                               Alk = ("zolimit", "zcaloss"), Si = ("zsiloss",))

# a face field holding NEMO's sinking speed (m/day) of each level at that level's bottom face
function pisces_sinking_velocity(grid, case, column, name)
    w = ZFaceField(grid)
    speeds = bottom_up(pisces_variable(case, name), column, size(grid, 3))
    interior(w)[1, 1, 1:size(grid, 3)] .= - speeds ./ day

    return w
end

"""
    pisces_bottom_boundary_regression(arch, case; tolerance = 1e-12)

Compare a `MetamodelBurialSediment` with NEMO's bottom boundary (p4zsed.F90:94-216) in every column of `case`, given NEMO's state
after sinking, its sinking speeds of the small particles and of the large particles, calcium carbonate and biogenic
silica (`wsbio3`, `wsbio4`), its calcite saturation, its oxygen component (as in the `nitrogen_redox` check), and the
plankton of the `phytoplankton_growth` check (whose stoichiometry the returns take). The detritus carries NEMO's
particulate iron and biogenic silica, which sink with their classes. The floor fluxes of the particulate organic
carbon, the particulate iron, the calcium carbonate and the biogenic silica are compared with NEMO's losses of them
from the floor cell (`T_sed_zws3`, `zws4`, `zcaloss` and `zsiloss`), the burial of the biogenic silica with NEMO's loss
of it less the silicate it returns, the sediment's tendencies of the floor cell (the difference from the same model
without it) with the sum of NEMO's terms of each tracer (`T_sed_z1pdenit`, `zpdenit`, `zolimit`, `zcaloss` and
`zsiloss`), and the sediment's tendencies of the sinking tracers, which it leaves to the advection, with zero.
"""
function pisces_bottom_boundary_regression(arch, case; tolerance = 1e-12)
    rtrn = pisces_attribute(case, "rtrn")
    thickness = pisces_variable(case, "e3t")

    parameter(name) = pisces_namelist_parameter(case, name)

    floor_quantities = (POC_floor_flux = "T_sed_zws3__POC + T_sed_zws4__GOC", CaCO₃_floor_flux = "T_sed_zcaloss__CaCO3",
                        PFe_floor_flux = "T_sed_zws3__SFe + T_sed_zws4__BFe", Fe_burial = "Fe burial: T_sed_zws3__SFe + T_sed_zws4__BFe",
                        silica_floor_flux = "T_sed_zsiloss__GSi", silica_burial = "Si burial: T_sed_zsiloss__GSi + T_sed_zsiloss__Si")
    sinking_tracers = (:POC, :GOC, :CaCO₃, :sPFe, :bPFe, :PSi)
    tendency_quantities = NamedTuple{keys(pisces_bottom_returns)}(map(terms -> join("T_sed_" .* terms, " + "), values(pisces_bottom_returns)))

    differences = Dict(name => (0.0, 0.0) for name in (keys(floor_quantities)..., keys(pisces_bottom_returns)..., sinking_tracers...))

    for column in axes(thickness, 2)
        grid = pisces_column_grid(arch, case, column)
        Nz = size(grid, 3)

        sinking_speeds = (pisces_sinking_velocity(grid, case, column, "wsbio3"), pisces_sinking_velocity(grid, case, column, "wsbio4"))

        detritus(grid, plankton) = DissolvedParticulate(grid, :DOC, (:POC, :GOC); dissolved_remineralisation_rate = 0,
                                                                         particulate_remineralisation_rate = (0, 0),
                                                                         sinking_speeds, pisces_particle_contents...)

        inorganic_carbon(grid, prescribed_saturation) =
            ExplicitCalciumCarbonate(grid; prescribed_saturation, calcium_carbonate_dissolution_rate = 0,
                                           calcium_carbonate_sinking_speed = sinking_speeds[2], nitrogen_only_alkalinity = true)

        burial_sediment(grid) = MetamodelBurialSediment(grid; minimum_burial_efficiency = parameter("bureffmin"),
                                                     variable_burial_efficiency = parameter("bureffvar"),
                                                     residual_oxygen = 1e6 * rtrn,
                                                     silica_burial_fraction = parameter("sedsilfrac"),
                                                     calcite_dissolution_fraction = parameter("sedcalfrac"),
                                                     minimum_calcite_dissolution = parameter("sedfactcalmin"),
                                                     variable_calcite_dissolution = parameter("sedfactcalvar"))

        bottom_model(sediment) = pisces_phytoplankton_model(arch, case, column; detritus, inorganic_carbon, sediment,
                                                            advection = UpwindBiased(order = 1))

        model = bottom_model(burial_sediment)
        reference = bottom_model(grid -> nothing)

        floor_thickness = thickness[Nz, column]
        diagnostics = burial_diagnostics(model)

        iron_floor_flux = -(pisces_tendency(case, "SFe"; term = "T_sed_zws3") .+ pisces_tendency(case, "BFe"; term = "T_sed_zws4")) .* floor_thickness
        floor_references = (POC_floor_flux = -(pisces_tendency(case, "POC"; term = "T_sed_zws3") .+ pisces_tendency(case, "GOC"; term = "T_sed_zws4")) .* floor_thickness,
                            CaCO₃_floor_flux = -pisces_tendency(case, "CaCO3"; term = "T_sed_zcaloss") .* floor_thickness,
                            PFe_floor_flux = iron_floor_flux,
                            Fe_burial = iron_floor_flux,
                            silica_floor_flux = -pisces_tendency(case, "GSi"; term = "T_sed_zsiloss") .* floor_thickness,
                            silica_burial = -(pisces_tendency(case, "GSi"; term = "T_sed_zsiloss") .+ pisces_tendency(case, "Si"; term = "T_sed_zsiloss")) .* floor_thickness)

        for name in keys(floor_quantities)
            computed = Field(diagnostics[name])
            compute!(computed)
            floor_flux = CenterField(grid)
            interior(floor_flux)[1, 1, 1] = Array(interior(computed))[1, 1, 1]
            differences[name] = max.(differences[name], reference_difference(floor_flux, floor_references[name], column; cells = 1:1))
        end

        for (name, terms) in pairs(pisces_bottom_returns)
            nemo_name = pisces_bottom_tracers[name]
            expected = sum(term -> pisces_tendency(case, nemo_name; term = "T_sed_" * term), terms)

            sediment_tendency = CenterField(grid)
            interior(sediment_tendency) .= interior(model.timestepper.Gⁿ[name]) .- interior(reference.timestepper.Gⁿ[name])

            differences[name] = max.(differences[name], reference_difference(sediment_tendency, expected, column; cells = 1:1))
        end

        for name in sinking_tracers
            sediment_tendency = CenterField(grid)
            interior(sediment_tendency) .= interior(model.timestepper.Gⁿ[name]) .- interior(reference.timestepper.Gⁿ[name])

            differences[name] = max.(differences[name], reference_difference(sediment_tendency, zeros(size(thickness)), column))
        end
    end

    quantities = merge(floor_quantities, tendency_quantities, NamedTuple{sinking_tracers}(map(name -> "sediment's $name tendency (0)", sinking_tracers)))

    return [(; case, quantity = quantities[name], absolute = differences[name][1], relative = differences[name][2], tolerance)
            for name in keys(quantities)]
end
