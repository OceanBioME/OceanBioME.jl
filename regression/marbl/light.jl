using NCDatasets: NCDataset
using OceanBioME: NPZD, SingleBandPhotosyntheticallyActiveRadiation, SubcolumnPAR
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.TimeSteppers: update_state!

"""
    light_regression(arch, case; tolerance = 1e-13, threshold = 1e-12)

Compare `SingleBandPhotosyntheticallyActiveRadiation`, forced by MARBL's surface shortwave, split
between its ice radiation sub-columns, and the total chlorophyll of `case`, with MARBL's `PAR_avg` in
every column. The relative difference is only measured where `PAR_avg` exceeds `threshold` (W/m²), and elsewhere the
absolute difference is held to `threshold`.
"""
function light_regression(arch, case; tolerance = 1e-13, threshold = 1e-12)
    history = joinpath(datadep"marbl_regression", "$case.history.nc")
    chlorophyll_names = filter(name -> occursin(r"^[A-Za-z0-9]+Chl$", name), NCDataset(keys, history))
    total_chlorophyll = sum(name -> marbl_variable(case, name), chlorophyll_names) # mg Chl/m³

    shortwave = marbl_variable(case, "QSW_BIN"; file = "initial_conditions") # W/m²
    area_fraction = marbl_variable(case, "FRACR_BIN"; file = "initial_conditions")
    PAR_avg = marbl_variable(case, "PAR_avg")

    absolute = relative = 0.0

    for column in axes(PAR_avg, 2)
        grid = marbl_column_grid(arch, case, column)

        area_fractions = Tuple(area_fraction[:, column])
        mean_shortwave = sum(area_fractions .* shortwave[:, column])

        # every sub-column is dark when the mean is
        shortwave_ratios = mean_shortwave > 0 ? Tuple(shortwave[:, column] ./ mean_shortwave) : map(one, area_fractions)

        subcolumns = SubcolumnPAR(; area_fractions, shortwave_ratios)
        surface_PAR = 0.45 * mean_shortwave # MARBL's f_qsw_par

        light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, surface_PAR; subcolumns)
        biogeochemistry = NPZD(grid; light_attenuation)
        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, tracers = nothing)

        set_from_reference!(model.tracers.P, total_chlorophyll ./ biogeochemistry.underlying_biogeochemistry.plankton.chlorophyll_ratio, column)
        update_state!(model)

        column_absolute, column_relative = reference_difference(biogeochemical_auxiliary_fields(light_attenuation).PAR, PAR_avg, column; threshold)
        absolute = max(absolute, column_absolute)
        relative = max(relative, column_relative)
    end

    return [(; case, quantity = "PAR_avg", absolute, relative, tolerance)]
end
