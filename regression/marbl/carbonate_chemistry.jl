using OceanBioME: CarbonChemistry, DRTSafeSolver
using OceanBioME.Models.CarbonChemistryModel: KF_dickson_riley, KSP_calcite, KSP_aragonite,
                                              carbonate_concentration, calcium_carbonate_saturation
using Oceananigans.AbstractOperations: KernelFunctionOperation

# MARBL's pH bracket (6 to 9), tolerance and iteration caps are the `DRTSafeSolver` defaults
marbl_carbon_chemistry(calcium_carbonate_solubility) =
    CarbonChemistry(; density_function = (T, S, P, longitude, latitude) -> 1026, # kg/m³, MARBL's rho_sw
                      fluoride = KF_dickson_riley(),
                      calcium_carbonate_solubility,
                      solver = DRTSafeSolver())

@inline total_pH(carbon_chemistry; kwargs...) = carbon_chemistry(; kwargs..., output = Val(:pHᵗ))
@inline aqueous_carbon_dioxide(carbon_chemistry; kwargs...) = carbon_chemistry(; kwargs..., output = Val(:CO₂))

# MARBL's calcium concentration is 0.01028 S / 35 mol/kg
@inline marbl_saturation(carbon_chemistry; S, kwargs...) =
    calcium_carbonate_saturation(carbon_chemistry; S, calcium_ion_concentration = 0.01028 * S / 35, kwargs...)

@inline carbonate_system(i, j, k, grid, quantity, carbon_chemistry, fields) =
    quantity(carbon_chemistry; map(field -> @inbounds(field[i, j, k]), fields)...)

"""
    carbonate_chemistry_regression(arch, case; tolerance = 1e-9)

Compare `CarbonChemistry`, configured as MARBL's carbonate solver, with the pH, H₂CO₃, CO₃ and
calcite and aragonite saturation MARBL computed in every column of `case`. Returns one row per
quantity with the largest absolute and relative differences.
"""
function carbonate_chemistry_regression(arch, case; tolerance = 1e-9)
    inputs = (DIC = marbl_variable(case, "DIC"),
              Alk = marbl_variable(case, "ALK"),
              T = marbl_variable(case, "insitu_temp"),
              phosphate = marbl_variable(case, "PO4"),
              silicate = marbl_variable(case, "SiO3"),
              S = marbl_variable(case, "salinity"; file = "initial_conditions"),
              water_pressure = marbl_variable(case, "pressure"; file = "initial_conditions"))

    calcite = marbl_carbon_chemistry(KSP_calcite())
    aragonite = marbl_carbon_chemistry(KSP_aragonite())
    CO₃ = marbl_variable(case, "CO3")

    function compare(quantity, name, carbon_chemistry, expected)
        absolute = relative = 0.0

        for column in axes(expected, 2)
            grid = marbl_column_grid(arch, case, column)

            fields = map(inputs) do values
                field = CenterField(grid)
                set_from_reference!(field, values, column)
                return field
            end

            computed = Field(KernelFunctionOperation{Center, Center, Center}(carbonate_system, grid, quantity, carbon_chemistry, fields))
            compute!(computed)

            column_absolute, column_relative = reference_difference(computed, expected, column)
            absolute = max(absolute, column_absolute)
            relative = max(relative, column_relative)
        end

        return (; case, quantity = name, absolute, relative, tolerance)
    end

    return [compare(total_pH, "pH_3D", calcite, marbl_variable(case, "pH_3D")),
            compare(aqueous_carbon_dioxide, "H2CO3", calcite, marbl_variable(case, "H2CO3")),
            compare(carbonate_concentration, "CO3", calcite, CO₃),
            compare(marbl_saturation, "CO3 / co3_sat_calc", calcite, CO₃ ./ marbl_variable(case, "co3_sat_calc")),
            compare(marbl_saturation, "CO3 / co3_sat_arag", aragonite, CO₃ ./ marbl_variable(case, "co3_sat_arag"))]
end
