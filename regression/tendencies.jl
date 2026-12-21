using OceanBioME: OceanBioME, NutrientsPlanktonDetritus, Nutrients, ManyPhytoZoo, Autotroph, Heterotroph, Grazing, MARBL_plankton,
                  MARBL_small_phytoplankton, MARBL_diatoms, MARBL_diazotrophs, MARBL_zooplankton,
                  MultiElementRefractoryDissolvedParticulate, ImplicitCalciumCarbonate, Oxygen, ImplicitSinking,
                  DepthOxygenDependentDissolutionLength, UndecayedProduction, ParticleScavenging, PrognosticLigand,
                  ProportionalRemineralisation
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day
using Oceananigans.Operators: Δzᶜᶜᶜ

# the plankton the MARBL driver was run with (`<case>.settings`)
marbl_plankton(::Val{Symbol("cesm2.1")}) = MARBL_plankton()

marbl_plankton(::Val{:general2}) =
    ManyPhytoZoo(autotrophs = (sp = MARBL_small_phytoplankton(), diat = MARBL_diatoms()),
                 zooplankton = (; zoo = Heterotroph(grazing = MARBL_zooplankton().grazing[1:2])))

# the coccolithophores `cocco` calcify, are limited by CO₂ and respond to temperature as MARBL's explicit calcifiers
# do, which `Autotroph` does not have, so only their biomass above the loss threshold, which is grazed, is MARBL's
function marbl_plankton(::Val{:general5})
    cocco = MARBL_small_phytoplankton(nutrient_half_saturations = (NO₃ = 0.2, NH₄ = 0.01, PO₄ = 0.006, DOP = 0.25, Fe = 3.15e-5),
                                maximum_growth_rate = 4.7 / day, initial_light_slope = 0.28 / day,
                                maximum_chlorophyll_nitrogen_ratio = 3.5, temperature_threshold = 0,
                                maximum_iron_quota = 35e-6, minimum_iron_quota = 3e-6)

    diat2 = MARBL_diatoms(nutrient_half_saturations = (NO₃ = 0.8, NH₄ = 0.08, PO₄ = 0.06, DOP = 0.6, Fe = 9e-5, Si = 1.1),
                    maximum_growth_rate = 3.6 / day, initial_light_slope = 0.32 / day,
                    maximum_chlorophyll_nitrogen_ratio = 3.8, quadratic_mortality_rate = 0.012 / day,
                    loss_threshold = 0.025, maximum_iron_quota = 40e-6, minimum_iron_quota = 3e-6)

    zoo = Heterotroph(grazing = (Grazing(prey = (:sp, :cocco)),
                                 MARBL_zooplankton().grazing[2],
                                 Grazing(prey = (:diaz, :diat2), grazing_half_saturation = 1.05, particulate_fraction = 0.1)))

    zoo2 = Heterotroph(grazing = (Grazing(prey = :diat2, maximum_grazing_rate = 2.4 / day, grazing_half_saturation = 0.9,
                                          zooplankton_fraction = 0.28, particulate_fraction = 0.35, detritus_fraction = 0.2),
                                  Grazing(prey = :zoo, maximum_grazing_rate = 1.8 / day, grazing_half_saturation = 0.75,
                                          zooplankton_fraction = 0.32, particulate_fraction = 0.25, detritus_fraction = 0.15,
                                          sigmoidal = true),
                                  Grazing(prey = :sp, maximum_grazing_rate = 2.1 / day, grazing_half_saturation = 1.1,
                                          zooplankton_fraction = 0.26, particulate_fraction = 0.05, detritus_fraction = 0.1)),
                       mortality_rate = 0.12 / day, quadratic_mortality_rate = 0.35 / day, loss_threshold = 0.06)

    return ManyPhytoZoo(autotrophs = (sp = MARBL_small_phytoplankton(), diat = MARBL_diatoms(), diaz = MARBL_diazotrophs(), cocco = cocco, diat2 = diat2),
                        zooplankton = (; zoo, zoo2))
end

function marbl_name(name)
    special = (Si = "SiO3", Alk = "ALK", rDOC = "DOCr", rDON = "DONr", rDOP = "DOPr", T = "insitu_temp")

    return get(special, name, replace(string(name), "₂" => "2", "₃" => "3", "₄" => "4"))
end

# the tracers whose tendencies must be MARBL's everywhere, and those which must be in the cells above the floor cell,
# where MARBL's sediments act; `general5`'s coccolithophores (`cocco`) need traits which `Autotroph` does not have and
# change every other tracer but `Si` and the other plankton
function gated_cells(case, name, plankton_names)
    case == "general5" && return name in plankton_names && !startswith(string(name), "cocco") ? :all :
                                 name == :Si ? :interior : :none

    name in (plankton_names..., :DOC, :DON, :DOP) && return :all
    name in (:NO₃, :NH₄, :Alk, :O₂, :Fe, :Lig, :PO₄, :Si, :DIC, :rDOC, :rDON, :rDOP) && return :interior

    return :none
end

# MARBL's `dust_to_Fe` (nmol Fe / g dust)
const dust_iron_ratio = 0.035 / 55.845 * 1e9

# mmol Fe m⁻³ s⁻¹: the iron MARBL releases from dissolving dust (kg m⁻³ s⁻¹ of dust, so 1e-3 g cm⁻³ s⁻¹) and adds from
# the sediments (`fesedflux`, nmol cm⁻² s⁻¹, so 1e-2 mmol m⁻² s⁻¹)
@inline function marbl_iron_sources(i, j, k, grid, clock, fields, p)
    dust = @inbounds p.dust.soft_dust[i, j, k] + p.dust.hard_dust[i, j, k]

    return dust * 1e-3 * dust_iron_ratio + @inbounds(p.sediment_flux[k]) * 1e-2 / Δzᶜᶜᶜ(i, j, k, grid)
end

"""
    tendency_regression(arch, case; tolerance = 1e-11, tolerances = (Fe = 1e-9, Lig = 1e-9), relative_threshold = 1e-9)

Compare the tendency of every tracer of a `NutrientsPlanktonDetritus` model with `ManyPhytoZoo` plankton, set up
as MARBL and given MARBL's state and forcing, with MARBL's `J_<tracer>` in every column of `case`, separately in the
cells above the floor cell (`J_<tracer>`) and in the floor cell (`J_<tracer> floor`). The relative difference is only
measured where `J` exceeds `relative_threshold` times its largest magnitude in the column, and elsewhere the absolute
difference is held to that.
"""
function tendency_regression(arch, case; tolerance = 1e-11, tolerances = (Fe = 1e-9, Lig = 1e-9), relative_threshold = 1e-9)
    shortwave = marbl_variable(case, "QSW_BIN"; file = "initial_conditions") # W/m²
    area_fraction = marbl_variable(case, "FRACR_BIN"; file = "initial_conditions")
    dust_flux = marbl_variable(case, "dust_flux"; file = "initial_conditions") # kg/m²/s
    sediment_iron_flux = marbl_variable(case, "iron_sed_flux"; file = "initial_conditions") # nmol/cm²/s
    oxygen_consumption_scale_factor = marbl_variable(case, "o2_consumption_scalef"; file = "initial_conditions")
    salinity = marbl_variable(case, "salinity"; file = "initial_conditions")

    scaled_oxygen_consumption = occursin("lo2_consumption_scalef = .true.", read(joinpath(datadep"marbl_regression", "$case.settings"), String))

    plankton = marbl_plankton(Val(Symbol(case)))
    plankton_names = required_biogeochemical_tracers(plankton)

    differences = Dict{Tuple{Symbol, Bool}, NTuple{2, Float64}}()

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

        total_ligand = PrognosticLigand(; uptake_ratio = 0.2, photodegradation_rate = 0.4373 * 4 / (365day), low_ligand_threshold = nothing,
                                          interface_light = true)

        particulate_iron = ProportionalRemineralisation(:POC; desorption_rate = 1e-4, reference_ratio = 3e-6)

        # `SimpleIron` and `NitrateAmmonia` are qualified since PISCES has its own, which the test suite imports before this
        iron = OceanBioME.SimpleIron(; scavenging = ParticleScavenging(), ligand_stability = 1e8, total_ligand,
                                      sinking = ImplicitSinking(grid, (; PFe = particulate_iron)))

        scale_factor = CenterField(grid)
        scaled_oxygen_consumption ? set_from_marbl!(scale_factor, oxygen_consumption_scale_factor, column) : set!(scale_factor, 1)

        oxygen = Oxygen(; production_oxygen_carbon_ratio = 138 / 117, nitrogen_fixation_oxygen_carbon_ratio = 150 / 117,
                          nitrification_oxygen_nitrogen_ratio = 2, low_oxygen_limit = 5, low_oxygen_width = 5,
                          limit_nitrification_oxygen = true, denitrification_carbon_nitrogen_ratio = 117 / 136,
                          oxygen_consumption_scale_factor = scale_factor)

        biogeochemistry = NutrientsPlanktonDetritus(grid;
            nutrients = Nutrients(OceanBioME.NitrateAmmonia(nitrification_rate = 0.06 / day, nitrification_light_limit = 1), OceanBioME.PO₄,
                                  iron, OceanBioME.Si),
            plankton,
            detritus = MultiElementRefractoryDissolvedParticulate(grid; implicit_sinking = true, dust_deposition = dust_flux[column]),
            inorganic_carbon = ImplicitCalciumCarbonate(grid; particulate_fraction = nothing, store_flux = true,
                                                              dissolution_lengths = calcium_carbonate_lengths,
                                                              nitrogen_only_alkalinity = true),
            oxygen,
            light_attenuation)

        iron_sources = Forcing(marbl_iron_sources; discrete_form = true,
                               parameters = (dust = biogeochemistry.underlying_biogeochemistry.detritus.sinking.remineralisation,
                                             sediment_flux = on_architecture(arch, bottom_up(sediment_iron_flux, column, size(grid, 3)))))

        model = NonhydrostaticModel(grid; biogeochemistry, tracers = (:T, :S), forcing = (; Fe = iron_sources),
                                          buoyancy = nothing, advection = nothing, closure = nothing)

        for name in filter(!=(:S), keys(model.tracers))
            set_from_marbl!(model.tracers[name], marbl_variable(case, marbl_name(name)), column)
        end

        set_from_marbl!(model.tracers.S, salinity, column)
        update_state!(model)

        Nz = size(grid, 3)

        for name in filter(name -> !(name in (:T, :S)), keys(model.tracers)), floor in (false, true)
            J = marbl_variable(case, "J_" * marbl_name(name))
            threshold = relative_threshold * maximum(abs, J[1:Nz, column])

            absolute, relative = marbl_difference(model.timestepper.Gⁿ[name], J, column; threshold, cells = floor ? (1:1) : (2:Nz))
            differences[(name, floor)] = max.(get(differences, (name, floor), (0.0, 0.0)), (absolute, relative))
        end
    end

    function quantity_tolerance(name, floor)
        cells = gated_cells(case, name, plankton_names)
        gated = cells == :all || (cells == :interior && !floor)

        return gated ? get(tolerances, name, tolerance) : Inf
    end

    return [(; case, quantity = "J_" * marbl_name(name) * (floor ? " floor" : ""), absolute = differences[(name, floor)][1],
             relative = differences[(name, floor)][2], tolerance = quantity_tolerance(name, floor))
            for (name, floor) in sort(collect(keys(differences)))]
end
