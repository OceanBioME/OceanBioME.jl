# the default assumptions

function dissolved_waste end
function solid_waste end
function calcium_carbonate_dissolution end
function inorganic_waste end
function nutrient_uptake end
function class_transfer_rate end

# a parameter which is a number, a field, a function called as `f(i, j, k, grid, bgc, fields, auxiliary_fields)`, or
# the shear rate of a mixed layer
@inline local_value(x::Number, i, j, k, grid, bgc, fields, auxiliary_fields) = x
@inline local_value(x::MixedLayerProperties, i, j, k, grid, bgc, fields, auxiliary_fields) = shear_rate(i, j, k, grid, x)
@inline local_value(x::AbstractArray, i, j, k, grid, bgc, fields, auxiliary_fields) = @inbounds x[i, j, k]
@inline local_value(x, i, j, k, grid, bgc, fields, auxiliary_fields) = x(i, j, k, grid, bgc, fields, auxiliary_fields)

convert_parameter(FT, x::Number) = convert(FT, x)
convert_parameter(FT, x::Tuple) = map(xₙ -> convert_parameter(FT, xₙ), x)
convert_parameter(FT, x) = x

@inline nitrogen_ratio(i, j, k, grid, plankton, bgc, fields) = nitrogen_ratio(plankton, bgc)
@inline nitrogen_ratio(plankton, ::NutrientsPlanktonDetritus{FT}) where FT = one(FT)

@inline carbon_ratio(i, j, k, grid, plankton, bgc, fields) = carbon_ratio(plankton, bgc)
@inline carbon_ratio(plankton, ::NutrientsPlanktonDetritus{FT}) where FT = convert(FT, 106/16)

@inline phosphate_ratio(i, j, k, grid, plankton, bgc, fields) = phosphate_ratio(plankton, bgc)
@inline phosphate_ratio(plankton, ::NutrientsPlanktonDetritus{FT}) where FT = convert(FT, 1/16)

@inline iron_ratio(i, j, k, grid, plankton, bgc, fields) = iron_ratio(plankton, bgc)
@inline iron_ratio(plankton, ::NutrientsPlanktonDetritus{FT}) where FT = convert(FT, 0.0032/16) 

@inline silicon_ratio(i, j, k, grid, plankton, bgc, fields) = silicon_ratio(plankton, bgc)
@inline silicon_ratio(plankton, ::NutrientsPlanktonDetritus{FT}) where FT = zero(FT)

@inline calcium_carbonate_rain_ratio(i, j, k, grid, plankton, bgc, fields) = calcium_carbonate_rain_ratio(plankton, bgc)
@inline calcium_carbonate_rain_ratio(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) = calcium_carbonate_rain_ratio(i, j, k, grid, plankton, bgc, fields)
@inline calcium_carbonate_rain_ratio(plankton, ::NutrientsPlanktonDetritus{FT}) where FT = zero(FT)

@inline chlorophyll_ratio(plankton, ::Val) = chlorophyll_ratio(plankton)

# organic matter carried down by the inorganic carbon's particles (the plankton's units per second)
@inline hard_organic_production(i, j, k, grid, inorganic_carbon, ::NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields) where FT = zero(FT)
@inline hard_organic_remineralisation(i, j, k, grid, inorganic_carbon, ::NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields) where FT = zero(FT)

# organic carbon carried by the inorganic carbon's particles into the top of cell `k` (mmol C m⁻² s⁻¹)
@inline hard_organic_carbon_flux_into(i, j, k, grid, inorganic_carbon, ::NutrientsPlanktonDetritus{FT}) where FT = zero(FT)

tracer_name(::Val{name}) where name = name

# the iron the plankton put into sinking particles (mmol Fe m⁻³ s⁻¹)
@inline particulate_iron_production(i, j, k, grid, plankton, ::NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields) where FT = zero(FT)

# the iron the plankton put into the particles of the detritus class `class` (mmol Fe m⁻³ s⁻¹)
@inline particulate_iron_production(i, j, k, grid, plankton, ::Val, ::NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields) where FT = zero(FT)

# the iron of the particles of the detritus class `class` which the plankton graze (mmol Fe m⁻³ s⁻¹)
@inline particulate_iron_grazing(i, j, k, grid, plankton, ::Val, ::NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields) where FT = zero(FT)

# the iron (mmol Fe m⁻³) the particles of the detritus class `class` carry, and the biogenic silica (mmol Si m⁻³) of
# the detritus, none for a detritus which carries none
@inline particulate_iron_concentration(i, j, k, grid, detritus, class::Val, bgc, fields, auxiliary_fields) = zero(grid)
@inline biogenic_silica_concentration(i, j, k, grid, detritus, bgc, fields, auxiliary_fields) = zero(grid)

# the rate at which the plankton take up the free (inorganic) iron per unit of it (1/s), given its `previous` value
@inline specific_free_iron_uptake(i, j, k, grid, plankton, ::NutrientsPlanktonDetritus{FT}, fields, auxiliary_fields, previous) where FT = zero(FT)

# mmol Fe m⁻³ s⁻¹
@inline gross_iron_uptake(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) =
    nutrient_uptake(i, j, k, grid, Val(:Fe), plankton, bgc, fields, auxiliary_fields)

# the nitrate lost to denitrification (mmol N m⁻³ s⁻¹)
@inline denitrification(i, j, k, grid, oxygen, bgc, fields, auxiliary_fields) = 0

# the nitrate which denitrification would take were there enough of it (mmol N m⁻³ s⁻¹)
function denitrification_demand end

# the nitrogen (`element = Val(:N)`), carbon (`Val(:C)`), phosphate (`Val(:P)`) or iron (`Val(:Fe)`) which the detritus
# takes from the nutrients and the dissolved inorganic carbon into organic matter with the nitrogen fixed by the
# nutrients (mmol m⁻³ s⁻¹), without it a negative zero, whose sum with any number is exact
@inline fixed_organic_matter(i, j, k, grid, detritus, bgc, fields, auxiliary_fields, element) = -zero(grid)

# the nitrate above a `residual` which denitrification and anammox may take (mmol N m⁻³)
@inline available_nitrate(NO₃, ::Nothing) = NO₃
@inline available_nitrate(NO₃, residual) = NO₃ - residual

# the carbon of the zooplankton (mmol C m⁻³)
@inline zooplankton_carbon(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) = zero(grid)

# the fraction of the remineralisation which takes no O₂
@inline anoxic_fraction(i, j, k, grid, oxygen, bgc, fields, auxiliary_fields) = 0

# the carbon the plankton fix with nitrogen they take from N₂ (mmol C m⁻³ s⁻¹)
@inline dinitrogen_fixation_carbon(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) = 0

# the carbon the plankton fix with nitrate, at their nitrogen to carbon ratio (mmol N m⁻³ s⁻¹)
@inline nitrate_photosynthesis(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) =
    nutrient_uptake(i, j, k, grid, Val(:NO₃), plankton, bgc, fields, auxiliary_fields)

# the dissolved organic phosphorus the plankton take (mmol P m⁻³ s⁻¹)
@inline nutrient_uptake(i, j, k, grid, ::Val{:DOP}, plankton, bgc, fields, auxiliary_fields) = zero(grid)

# the remineralisation of the sinking particulate organic matter (the plankton's units per second)
function particulate_remineralisation end

# the sinking particle mass flux into the top of cell `k` (ng cm⁻² s⁻¹, positive downward)
@inline sinking_particle_mass_flux(i, j, k, grid, component, ::NutrientsPlanktonDetritus{FT}) where FT = zero(FT)

# mol C / mol CaCO₃ of hard organic matter in the sinking particle mass: none unless the detritus gives it up
@inline hard_organic_carbon_ratio(inorganic_carbon, detritus) = 0
stores_sinking_flux(component) = false
sinks_implicitly(component) = false

# the masses of `compute_scavenging` in MARBL's `marbl_interior_tendency_mod.F90` (cesm2.2)
const organic_matter_mass_per_carbon = 3 * 12.01 # g / mol C
const calcium_carbonate_molar_mass   = 100.09    # g / mol
const nmol_per_cm²_per_mmol_per_m²   = 100       # (nmol cm⁻²) / (mmol m⁻²)

# the total of the stored implicit sinking fluxes (`F[i, j, k]` leaves the bottom of cell `k`) into the top of cell `k`
@inline sinking_flux_into(i, j, k, flux::NamedTuple) = sum(map(F -> @inbounds(F[i, j, k + 1]), values(flux)))

for (element, symbol) in pairs((nitrogen = :N, phosphate = :PO₄, iron = :Fe, silicon = :Si, carbon = :C))
    inorganic_waste_name  = Symbol(:inorganic_, element, :_waste)
    solid_waste_name      = Symbol(:solid_,     element, :_waste)
    dissolved_waste_name  = Symbol(:dissolved_, element, :_waste)
    ratio_name            = Symbol(element, :_ratio)
    @eval begin
        @inline $inorganic_waste_name(i, j, k, grid, plankton_or_detritus, bgc, fields, auxiliary_fields) =
            $ratio_name(i, j, k, grid, bgc.plankton, bgc, fields) *
            inorganic_waste(i, j, k, grid, plankton_or_detritus, bgc, fields, auxiliary_fields)

        @inline $solid_waste_name(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) =
            $ratio_name(i, j, k, grid, bgc.plankton, bgc, fields) *
            solid_waste(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

        @inline $dissolved_waste_name(i, j, k, grid, plankton, bgc, fields, auxiliary_fields) =
            $ratio_name(i, j, k, grid, bgc.plankton, bgc, fields) *
            dissolved_waste(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)

        @inline nutrient_uptake(i, j, k, grid, ::Val{$(QuoteNode(symbol))}, plankton, bgc, fields, auxiliary_fields) =
            $ratio_name(i, j, k, grid, bgc.plankton, bgc, fields) *
            nutrient_uptake(i, j, k, grid, plankton, bgc, fields, auxiliary_fields)
    end
end
