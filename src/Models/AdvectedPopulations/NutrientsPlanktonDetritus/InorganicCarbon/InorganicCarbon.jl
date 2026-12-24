module InorganicCarbonModels

export CarbonateSystem, ExplicitCalciumCarbonate, ImplicitCalciumCarbonate

using Oceananigans.Units

using ..NutrientsPlanktonDetritusModels:
    NutrientsPlanktonDetritus,
    NPD,
    carbon_ratio,
    nitrogen_ratio,
    phosphate_ratio,
    iron_ratio,
    silicon_ratio,
    calcium_carbonate_rain_ratio

using ..NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients,
    SingleTracerNutrient,
    NitrateAmmonia

using ..NutrientsPlanktonDetritusModels:
    dissolved_waste,
    calcium_carbonate_dissolution,
    nutrient_uptake,
    inorganic_waste,
    inorganic_carbon_waste,
    solid_carbon_waste,
    dissolved_carbon_waste,
    hard_organic_carbon_ratio,
    sinking_flux_into,
    organic_matter_mass_per_carbon,
    calcium_carbonate_molar_mass,
    nmol_per_cm²_per_mmol_per_m²,
    denitrification,
    fixed_organic_matter

import Base: summary, show

import Oceananigans.Biogeochemistry: 
    required_biogeochemical_tracers,
    required_biogeochemical_auxiliary_fields

import ..NutrientsPlanktonDetritusModels:
    carbon_ratio,
    component_tendency,
    component_drift_velocity,
    hard_organic_production,
    hard_organic_remineralisation,
    hard_organic_carbon_flux_into,
    implicit_floor_fluxes,
    sinking_particle_mass_flux,
    stores_sinking_flux,
    sinks_implicitly

include("abstract_inorganic_carbon.jl")
include("defaults.jl")
include("implicit_calcium_carbonate.jl")
include("explicit_calcium_carbonate.jl")
include("implicit_sinking_calcium_carbonate.jl")

end # module