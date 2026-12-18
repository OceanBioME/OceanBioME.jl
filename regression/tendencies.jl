using OceanBioME: OceanBioME, NutrientsPlanktonDetritus, Nutrients, NitrateAmmonia, SimpleIron, ManyPhytoZoo, Autotroph, Heterotroph, Grazing,
                  MultiElementRefractoryDissolvedParticulate, ImplicitCalciumCarbonate, Oxygen, ImplicitSinking,
                  DepthOxygenDependentDissolutionLength, UndecayedProduction
using OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels: small_phytoplankton, diatoms, diazotrophs, zooplankton
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day

# the plankton the MARBL driver was run with (`<case>.settings`)
marbl_plankton(::Val{Symbol("cesm2.1")}) = ManyPhytoZoo()

marbl_plankton(::Val{:general2}) =
    ManyPhytoZoo(autotrophs = (sp = small_phytoplankton(), diat = diatoms()),
                 zooplankton = (; zoo = Heterotroph(grazing = zooplankton().grazing[1:2])))

# the coccolithophores `cocco` calcify, are limited by CO₂ and respond to temperature as MARBL's explicit calcifiers
# do, which `Autotroph` does not have, so only their biomass above the loss threshold, which is grazed, is MARBL's
function marbl_plankton(::Val{:general5})
    cocco = small_phytoplankton(nutrient_half_saturations = (NO₃ = 0.2, NH₄ = 0.01, PO₄ = 0.006, DOP = 0.25, Fe = 3.15e-5),
                                maximum_growth_rate = 4.7 / day, initial_light_slope = 0.28 / day,
                                maximum_chlorophyll_nitrogen_ratio = 3.5, temperature_threshold = 0,
                                maximum_iron_quota = 35e-6, minimum_iron_quota = 3e-6)

    diat2 = diatoms(nutrient_half_saturations = (NO₃ = 0.8, NH₄ = 0.08, PO₄ = 0.06, DOP = 0.6, Fe = 9e-5, Si = 1.1),
                    maximum_growth_rate = 3.6 / day, initial_light_slope = 0.32 / day,
                    maximum_chlorophyll_nitrogen_ratio = 3.8, quadratic_mortality_rate = 0.012 / day,
                    loss_threshold = 0.025, maximum_iron_quota = 40e-6, minimum_iron_quota = 3e-6)

    zoo = Heterotroph(grazing = (Grazing(prey = (:sp, :cocco)),
                                 zooplankton().grazing[2],
                                 Grazing(prey = (:diaz, :diat2), grazing_half_saturation = 1.05, particulate_fraction = 0.1)))

    zoo2 = Heterotroph(grazing = (Grazing(prey = :diat2, maximum_grazing_rate = 2.4 / day, grazing_half_saturation = 0.9,
                                          zooplankton_fraction = 0.28, particulate_fraction = 0.35, detritus_fraction = 0.2),
                                  Grazing(prey = :zoo, maximum_grazing_rate = 1.8 / day, grazing_half_saturation = 0.75,
                                          zooplankton_fraction = 0.32, particulate_fraction = 0.25, detritus_fraction = 0.15,
                                          sigmoidal = true),
                                  Grazing(prey = :sp, maximum_grazing_rate = 2.1 / day, grazing_half_saturation = 1.1,
                                          zooplankton_fraction = 0.26, particulate_fraction = 0.05, detritus_fraction = 0.1)),
                       mortality_rate = 0.12 / day, quadratic_mortality_rate = 0.35 / day, loss_threshold = 0.06)

    return ManyPhytoZoo(autotrophs = (sp = small_phytoplankton(), diat = diatoms(), diaz = diazotrophs(), cocco = cocco, diat2 = diat2),
                        zooplankton = (; zoo, zoo2))
end

function marbl_name(name)
    special = (Si = "SiO3", Alk = "ALK", rDOC = "DOCr", rDON = "DONr", rDOP = "DOPr", T = "insitu_temp")

    return get(special, name, replace(string(name), "₂" => "2", "₃" => "3", "₄" => "4"))
end

# the tracers whose tendencies must be MARBL's: without its coccolithophores, iron scavenging, oxygen and sediments
# these are the plankton and the semi-labile dissolved organic matter
function gated(case, name, plankton_names)
    case == "general5" && return name in plankton_names && !startswith(string(name), "cocco")

    return name in (plankton_names..., :DOC, :DON, :DOP)
end

"""
    tendency_regression(arch, case; tolerance = 1e-11, relative_threshold = 1e-9)

Compare the tendency of every tracer of a `NutrientsPlanktonDetritus` model with `ManyPhytoZoo` plankton, set up
as MARBL and given MARBL's state and forcing, with MARBL's `J_<tracer>` in every column of `case`. The relative
difference is only measured where `J` exceeds `relative_threshold` times its largest magnitude in the column.
"""
function tendency_regression(arch, case; tolerance = 1e-11, relative_threshold = 1e-9)
    shortwave = marbl_variable(case, "QSW_BIN"; file = "initial_conditions") # W/m²
    area_fraction = marbl_variable(case, "FRACR_BIN"; file = "initial_conditions")
    dust_flux = marbl_variable(case, "dust_flux"; file = "initial_conditions") # kg/m²/s
    salinity = marbl_variable(case, "salinity"; file = "initial_conditions")

    plankton = marbl_plankton(Val(Symbol(case)))
    plankton_names = filter(!=(:T), required_biogeochemical_tracers(plankton))

    differences = Dict{Symbol, NTuple{2, Float64}}()

    for column in axes(salinity, 2)
        grid = marbl_column_grid(arch, case, column)

        mean_shortwave = sum(area_fraction[:, column] .* shortwave[:, column])

        # MARBL makes a column without light one dark sub-column covering all of it
        area_fractions = mean_shortwave > 0 ? Tuple(area_fraction[:, column]) : ntuple(n -> n == 1 ? 1.0 : 0.0, size(area_fraction, 1))
        shortwave_ratios = mean_shortwave > 0 ? Tuple(shortwave[:, column] ./ mean_shortwave) : map(one, area_fractions)

        light_attenuation = SingleBandPhotosyntheticallyActiveRadiation(grid, 0.45 * mean_shortwave;
                                                                        subcolumns = SubcolumnPAR(; area_fractions, shortwave_ratios),
                                                                        interface_field = ZFaceField(grid))

        calcium_carbonate_lengths = (soft_CaCO₃ = DepthOxygenDependentDissolutionLength(base_length = 500),
                                     hard_CaCO₃ = UndecayedProduction(40000))

        biogeochemistry = NutrientsPlanktonDetritus(grid;
            nutrients = Nutrients(NitrateAmmonia(nitrification_rate = 0.06 / day), OceanBioME.PO₄,
                                  SimpleIron(sinking = ImplicitSinking(grid, (; PFe = 100))), OceanBioME.Si),
            plankton,
            detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dust_deposition = dust_flux[column]),
            inorganic_carbon = ImplicitCalciumCarbonate(grid; particulate_fraction = nothing, store_flux = true,
                                                              dissolution_lengths = calcium_carbonate_lengths),
            oxygen = Oxygen(low_oxygen_limit = 5),
            light_attenuation)

        model = NonhydrostaticModel(grid; biogeochemistry, tracers = :S, buoyancy = nothing, advection = nothing, closure = nothing)

        for name in filter(!=(:S), keys(model.tracers))
            set_from_marbl!(model.tracers[name], marbl_variable(case, marbl_name(name)), column)
        end

        set_from_marbl!(model.tracers.S, salinity, column)
        update_state!(model)

        for name in filter(name -> !(name in (:T, :S)), keys(model.tracers))
            J = marbl_variable(case, "J_" * marbl_name(name))
            threshold = relative_threshold * maximum(abs, J[1:size(grid, 3), column])

            absolute, relative = marbl_difference(model.timestepper.Gⁿ[name], J, column; threshold)
            differences[name] = max.(get(differences, name, (0.0, 0.0)), (absolute, relative))
        end
    end

    return [(; case, quantity = "J_" * marbl_name(name), absolute = differences[name][1], relative = differences[name][2],
             tolerance = gated(case, name, plankton_names) ? tolerance : Inf)
            for name in sort(collect(keys(differences)))]
end
