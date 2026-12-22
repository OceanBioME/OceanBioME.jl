using OceanBioME: NutrientsPlanktonDetritus, MixedLayerProperties, EuphoticDepth, DayLength, PrescribedPhotosyntheticallyActiveRadiation,
                  update_column_properties!, shear_rate
using OceanBioME.Models.NutrientsPlanktonDetritusModels: Abiotic
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.TimeSteppers: update_state!
using Oceananigans.Units: day, hour

# the depth below which NEMO takes the light to vanish, the bottom of the level `nksr` holding the depth where 33 W/m²
# of its faintest band would fall to 10⁻¹⁵ W/m² (traqsr.F90:401, trc_oce.F90:93,157,244-255)
const pisces_light_extinction_depth = 1 / 0.01618 * (log(10) * 15 + log(33)) # m

"""
    pisces_light(grid, case, column)

NEMO's light in `column` of `case` as a `PrescribedPhotosyntheticallyActiveRadiation`: its daily mean PAR `etot_ndcy`
as `PAR`, its bands `F_opt_ze1..3` as `PAR₁..₃`, and the light entering the water,
`3 × F_opt_par_varsw × qsr / (1 - fr_i)` (p4zopt.F90:200,350), at the top of `PAR_interface`.
"""
function pisces_light(grid, case, column)
    centre(name) = (field = CenterField(grid); set_from_reference!(field, pisces_variable(case, name), column); field)

    surface_PAR = 3 * pisces_variable(case, "F_opt_par_varsw")[1, column] * pisces_variable(case, "qsr")[column] /
                  (1 - pisces_variable(case, "fr_i")[column])

    PAR_interface = Field{Center, Center, Face}(grid)
    set!(PAR_interface, surface_PAR)

    return PrescribedPhotosyntheticallyActiveRadiation((PAR = centre("etot_ndcy"), PAR₁ = centre("F_opt_ze1"),
                                                        PAR₂ = centre("F_opt_ze2"), PAR₃ = centre("F_opt_ze3"),
                                                        PAR_interface))
end

"""
    pisces_environment(grid, case, column)

The column properties PISCES reads in `column` of `case`: a `mixed_layer` at NEMO's mixed layer depth `hmld`, averaging
`PAR` and its bands down to NEMO's light extinction depth (p4zopt.F90:259-292), whose shear rate is `xdiss`
(p4zbio.F90:74-76), the `euphotic_depth` at 0.1 W/m² (`heup_01`) and the `relative_euphotic_depth` at 1 % of the
surface light (`heup`, p4zopt.F90:233-255), and the `day_length` `strn` (p4zint.F90:76-88) at the latitude of the column.
"""
pisces_environment(grid, case, column) =
    (mixed_layer = MixedLayerProperties(grid; depth = pisces_variable(case, "hmld")[column],
                                              averaged_fields = (:PAR, :PAR₁, :PAR₂, :PAR₃),
                                              maximum_averaging_depth = pisces_light_extinction_depth),
     euphotic_depth = EuphoticDepth(grid; light_level = 0.1),
     relative_euphotic_depth = EuphoticDepth(grid; light_fraction = 0.01),
     day_length = DayLength(grid; latitude = pisces_variable(case, "gphit")[column]))

"""
    set_pisces_time!(model, case)

Set the time of `model` to the start of NEMO's step in `case`: `nsec_day` is the middle of the step.
"""
set_pisces_time!(model, case) =
    model.clock.time = (pisces_attribute(case, "nday_year") - 1) * day + pisces_attribute(case, "nsec_day") - pisces_attribute(case, "rfact2") / 2

"""
    environment_regression(arch, case; tolerance = 1e-13)

Compare [`pisces_environment`](@ref), given NEMO's light ([`pisces_light`](@ref)), mixed layer depth and time, with
NEMO's euphotic depths `heup` and `heup_01`, shear `xdiss`, day length `M_strn`, and the PAR averaged over the mixed
layer for the remineralisation `M_emoy`, the nanophytoplankton `M_enanom` and the diatoms `M_ediatm` (each band's
mean weighted by the absorption of each, p4zopt.F90:133-134) in every column of `case`. Returns one row per quantity
with the largest absolute and relative differences.
"""
function environment_regression(arch, case; tolerance = 1e-13)
    gphit = pisces_variable(case, "gphit")

    quantities = ("heup", "heup_01", "xdiss", "M_strn", "M_emoy", "M_enanom", "M_ediatm")
    differences = Dict(quantity => (0.0, 0.0) for quantity in quantities)

    for column in eachindex(gphit)
        grid = pisces_column_grid(arch, case, column)

        biogeochemistry = NutrientsPlanktonDetritus(grid; plankton = Abiotic(), light_attenuation = pisces_light(grid, case, column))

        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, advection = nothing, closure = nothing)
        set_pisces_time!(model, case)
        update_state!(model)

        environment = pisces_environment(grid, case, column)
        update_column_properties!(model, values(environment))

        means = environment.mixed_layer.mixed_layer_means
        weighted(a, b, c) = Field(a * means.PAR₁ + b * means.PAR₂ + c * means.PAR₃)

        surface(field, scale = 1) = (values = CenterField(grid); set!(values, on_architecture(CPU(), interior(field))[1, 1, 1] / scale); values)

        computed = (heup = surface(environment.relative_euphotic_depth.depth),
                    heup_01 = surface(environment.euphotic_depth.depth),
                    xdiss = Field(KernelFunctionOperation{Center, Center, Center}(shear_rate, grid, environment.mixed_layer)),
                    M_strn = surface(environment.day_length.day_length, hour),
                    M_emoy = means.PAR,
                    M_enanom = weighted(1.85, 0.69, 0.46),
                    M_ediatm = weighted(1.62, 0.74, 0.63))

        for quantity in quantities
            field = computed[Symbol(quantity)]
            compute!(field)
            reference = pisces_variable(case, quantity)
            values = reference isa AbstractVector ? repeat(permutedims(reference), size(grid, 3)) : reference
            differences[quantity] = max.(differences[quantity], reference_difference(field, values, column))
        end
    end

    return [(; case, quantity, absolute = differences[quantity][1], relative = differences[quantity][2], tolerance) for quantity in quantities]
end
