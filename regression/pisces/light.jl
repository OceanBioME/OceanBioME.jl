using OceanBioME: NPZD, MultiBandPhotosyntheticallyActiveRadiation, TabulatedChlorophyllAttenuation, PARFromShortwave
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.TimeSteppers: update_state!

"""
    pisces_light_regression(arch, case; tolerance = 1e-13, threshold = 1e-12)

Compare a `MultiBandPhotosyntheticallyActiveRadiation` with NEMO's red-green-blue
`TabulatedChlorophyllAttenuation`, forced by `PARFromShortwave` of NEMO's `qsr` with three times NEMO's share of
the shortwave in each band `F_opt_par_varsw` divided equally between the bands, the sea ice concentration `fr_i`,
and NEMO's total chlorophyll, with NEMO's bands `F_opt_ze1..3` and their total `etot` in every column of `case`. The
relative difference is only measured where NEMO's light exceeds `threshold` (W/m²), and elsewhere the absolute
difference is held to `threshold`, since NEMO leaves the light zero below the level at which it stops attenuating.
"""
function pisces_light_regression(arch, case; tolerance = 1e-13, threshold = 1e-12)
    chlorophyll = pisces_tracer(case, "NCHL") .+ pisces_tracer(case, "DCHL") # mg Chl/m³
    shortwave = pisces_variable(case, "qsr") # W/m²
    sea_ice_concentration = pisces_variable(case, "fr_i")
    band_share = pisces_variable(case, "F_opt_par_varsw")[1, :] # p4zopt.F90:350

    nemo_names = (PAR = "etot", PAR₁ = "F_opt_ze1", PAR₂ = "F_opt_ze2", PAR₃ = "F_opt_ze3")
    differences = Dict(name => (0.0, 0.0) for name in keys(nemo_names))

    for column in axes(chlorophyll, 2)
        grid = pisces_column_grid(arch, case, column)

        surface_PAR = PARFromShortwave(shortwave[column];
                                       photosynthetic_fraction_of_shortwave = 3 * band_share[column],
                                       sea_ice_concentration = sea_ice_concentration[column])

        light_attenuation = MultiBandPhotosyntheticallyActiveRadiation(grid, surface_PAR;
                                                                       attenuation = TabulatedChlorophyllAttenuation())

        biogeochemistry = NPZD(grid; light_attenuation)
        model = NonhydrostaticModel(grid; biogeochemistry, buoyancy = nothing, tracers = nothing)

        chlorophyll_ratio = biogeochemistry.underlying_biogeochemistry.plankton.chlorophyll_ratio
        set_from_reference!(model.tracers.P, chlorophyll ./ chlorophyll_ratio, column)
        update_state!(model)

        light = biogeochemical_auxiliary_fields(light_attenuation)

        for (name, nemo_name) in pairs(nemo_names)
            column_differences = reference_difference(Field(light[name]), pisces_variable(case, nemo_name), column; threshold)
            differences[name] = max.(differences[name], column_differences)
        end
    end

    return [(; case, quantity = nemo_name, absolute = differences[name][1], relative = differences[name][2], tolerance)
            for (name, nemo_name) in pairs(nemo_names)]
end
