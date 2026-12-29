using Oceananigans.Fields: CenterField
using Oceananigans.Architectures: architecture
using Oceananigans.Utils: launch!
using KernelAbstractions: @kernel, @index

"""
    OneLigandEquilibrium(grid; total_ligand = 1e-3,
                               stability_constant = (17.27, 1565.7),
                               photoreduction_coefficient = 4.77e-7 / 2 * 10^6.3,
                               uptake_timescale = 10^6.3,
                               light = :PAR)

The `speciation` of a [`SpeciatedIron`](@ref): the dissolved iron `Fe` is split into free iron `Fe′`
and iron bound to one ligand of concentration `total_ligand` (`Lₜ`), in equilibrium with the stability constant
`K = 10^(a - b / (T + 273.15))` (L/mol, of the temperature `T` in °C, with `(a, b)` the `stability_constant`). Light
reduces the bound iron and the plankton's uptake of free iron moves the equilibrium towards free iron, so that `Fe′` is
the positive root of

    K Fe′² + (1 + K Lₜ + kₗ + kᵤ - K Fe) Fe′ - (1 + kₗ) Fe = 0,

where `kₗ` is the `photoreduction_coefficient` times the light (the auxiliary field named `light`, W/m²) and `kᵤ` the
`uptake_timescale` times the rate at which the plankton took up the free iron per unit of it (1/s) when the state was
last updated. This is the iron chemistry of NEMO 4.2's PISCES without the ligand tracer and with a constant ligand
(`p4zfechem.F90:84-115`, `p4zche.F90:417`, `p4zprod.F90:347`).

The free iron, the complexed fraction of the dissolved iron (the auxiliary field `complexed_iron_fraction`, which a
[`PISCESPlankton`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.PlanktonModels.PISCESPlankton) reads) and the plankton's uptake rate of free iron are computed each time the model's state
is updated: first the free iron and the complexed fraction, with the uptake rate of the previous update, and then the
uptake rate, with the new complexed fraction, from the plankton's `specific_free_iron_uptake` (a `PISCESPlankton`
keeps the previous rate where it is dark, as NEMO does, `p4zprod.F90:326`).

Keyword Arguments
=================

- `total_ligand`: mmol/m³ (NEMO's `ligand`, 1 nmol/L)
- `stability_constant`: `(a, b)` of the stability constant (`b` in K)
- `photoreduction_coefficient`: (W/m²)⁻¹
- `uptake_timescale`: s
- `light`: the name of the auxiliary field of the light
"""
struct OneLigandEquilibrium{FT, L, F}
                  total_ligand :: FT # mmol/m³
            stability_constant :: NTuple{2, FT}
    photoreduction_coefficient :: FT # (W/m²)⁻¹
              uptake_timescale :: FT # s
                    light_name :: Val{L}
                     free_iron :: F  # mmol Fe/m³
       complexed_iron_fraction :: F
         free_iron_uptake_rate :: F  # 1/s
end

function OneLigandEquilibrium(grid::AbstractGrid{FT};
                              total_ligand = 1e-3,                                # mmol/m³ (p4zfechem.F90:93)
                              stability_constant = (17.27, 1565.7),               # (p4zche.F90:417)
                              photoreduction_coefficient = 4.77e-7 / 2 * 10^6.3, # (W/m²)⁻¹ (p4zfechem.F90:105)
                              uptake_timescale = 10^6.3,                          # s (p4zfechem.F90:106)
                              light = :PAR) where FT

    return OneLigandEquilibrium(convert(FT, total_ligand), map(x -> convert(FT, x), stability_constant),
                                convert(FT, photoreduction_coefficient), convert(FT, uptake_timescale), Val(light),
                                CenterField(grid), CenterField(grid), CenterField(grid))
end

Adapt.@adapt_structure OneLigandEquilibrium

@inline ligand_concentration(i, j, k, speciation::OneLigandEquilibrium, fields) = speciation.total_ligand

# p4zfechem.F90:102-113, with the stability constant in m³/mmol
@inline function free_iron(i, j, k, grid, speciation::OneLigandEquilibrium{FT, L}, bgc, fields, auxiliary_fields) where {FT, L}
    Fe  = @inbounds fields.Fe[i, j, k]
    T   = @inbounds fields.T[i, j, k]
    PAR = @inbounds getproperty(auxiliary_fields, L)[i, j, k]
    Lₜ  = ligand_concentration(i, j, k, speciation, fields)

    a, b = speciation.stability_constant
    K = 10^(a - b / (T + convert(FT, 273.15))) / 10^6
    kₗ = speciation.photoreduction_coefficient * PAR
    kᵤ = speciation.uptake_timescale * @inbounds(speciation.free_iron_uptake_rate[i, j, k])

    a₁ = 1 + Lₜ * K + kₗ + kᵤ - K * Fe

    return (-a₁ + sqrt(a₁^2 + 4 * (1 + kₗ) * Fe * K)) / (2K)
end

"""
    ConcentrationScavenging(FT = Float64; background_rate = 3e-5 / day,
                                          particle_rate = 0.02 / day,
                                          dust_rate = 150 / day,
                                          dust = nothing,
                                          particles = (:POC, :GOC),
                                          oxygen_scale = 50,
                                          minimum_oxygen_factor = 1e-3,
                                          retained_fraction = 1e-6,
                                          retaining_particles = :POC)

The `scavenging` of a [`SpeciatedIron`](@ref): the free iron `Fe′` is adsorbed onto particles at

    (background_rate + (dust_rate × D + particle_rate × P) × max(minimum_oxygen_factor, 1 - exp(-O₂ / oxygen_scale))) Fe′,

where `P` is the total concentration of the tracers or auxiliary fields `particles` (mmol/m³), `D` the concentration of
dust (kg/m³), and `O₂` the oxygen (mmol/m³; without an oxygen component the factor is one). PISCES's particles are
its small and large particulate organic carbon, calcite and biogenic silica. Each particulate class of the detritus
which carries iron gains `retained_fraction × Pᵣ / P` of the scavenged iron, where `Pᵣ` is the concentration of
`retaining_particles`, and the rest of it is lost. This is the scavenging of NEMO 4.2's PISCES
(`p4zfechem.F90:150-172,190-191`), whose dust concentration is the dust deposition divided by the dust's sinking speed
at every depth, and in which the scavenged iron each of the small and large particulate iron gains is the share of the
small particles in mol/L divided by the particle concentration in µmol/L, so `retained_fraction = 1e-6` and
`retaining_particles = :POC` for both.

Keyword Arguments
=================

- `background_rate`: 1/s
- `particle_rate`: m³/mmol/s (NEMO's `xlam1` per day)
- `dust_rate`: m³/kg/s (NEMO's `xlamdust` per day)
- `dust`: `nothing`, or the dust concentration (kg/m³), a number, a field, or a function called as
  `D(i, j, k, grid, bgc, fields, auxiliary_fields)`
- `particles`: the names of the particles which scavenge
- `oxygen_scale`: mmol O₂/m³, and `minimum_oxygen_factor`
- `retained_fraction`, `retaining_particles`: of the scavenged iron which each particulate class with iron gains
"""
struct ConcentrationScavenging{FT, D, P, R}
          background_rate :: FT # 1/s
            particle_rate :: FT # m³/mmol/s
                dust_rate :: FT # m³/kg/s
                     dust :: D  # kg/m³
                particles :: P
             oxygen_scale :: FT # mmol O₂/m³
    minimum_oxygen_factor :: FT
        retained_fraction :: FT
      retaining_particles :: R
end

function ConcentrationScavenging(FT = Float64; background_rate = 3e-5 / day, # 1/s (p4zfechem.F90:171)
                                               particle_rate = 0.02 / day,   # m³/mmol/s (xlam1)
                                               dust_rate = 150 / day,        # m³/kg/s (xlamdust)
                                               dust = nothing,               # kg/m³
                                               particles = (:POC, :GOC),
                                               oxygen_scale = 50,            # mmol O₂/m³ (p4zfechem.F90:170)
                                               minimum_oxygen_factor = 1e-3, # (p4zfechem.F90:170)
                                               retained_fraction = 1e-6,     # (p4zfechem.F90:190-191)
                                               retaining_particles = :POC)

    return ConcentrationScavenging(convert(FT, background_rate), convert(FT, particle_rate), convert(FT, dust_rate),
                                   convert_parameter(FT, dust), map(Val, particles), convert(FT, oxygen_scale),
                                   convert(FT, minimum_oxygen_factor), convert(FT, retained_fraction), Val(retaining_particles))
end

Adapt.@adapt_structure ConcentrationScavenging

@inline concentration(::Val{name}, i, j, k, fields) where name = @inbounds fields[name][i, j, k]

@inline dust_concentration(::Nothing, i, j, k, grid, bgc, fields, auxiliary_fields) = 0
@inline dust_concentration(D, i, j, k, grid, bgc, fields, auxiliary_fields) = local_value(D, i, j, k, grid, bgc, fields, auxiliary_fields)

@inline scavenging_oxygen_factor(i, j, k, scavenging, ::Nothing, fields) = 1
@inline scavenging_oxygen_factor(i, j, k, scavenging, oxygen, fields) =
    max(scavenging.minimum_oxygen_factor, 1 - exp(-@inbounds(fields.O₂[i, j, k]) / scavenging.oxygen_scale))

# the scavenged iron, and the part of it each particulate class with iron gains (mmol Fe m⁻³ s⁻¹)
@inline function scavenging(i, j, k, grid, s::ConcentrationScavenging, Fe′, ε, bgc, fields, auxiliary_fields)
    P = max(ε, sum(map(name -> concentration(name, i, j, k, fields), s.particles)))
    D = dust_concentration(s.dust, i, j, k, grid, bgc, fields, auxiliary_fields)
    χ = scavenging_oxygen_factor(i, j, k, s, bgc.oxygen, fields)

    scavenged = (s.background_rate + (s.dust_rate * D + s.particle_rate * P) * χ) * Fe′

    return scavenged, scavenged * s.retained_fraction * concentration(s.retaining_particles, i, j, k, fields) / P
end

"""
    ColloidalCoagulation(FT = Float64; dissolved_organic_matter = :DOC,
                                       colloidal_fraction = 0.5,
                                       ligand_carbon_ratio = 0.09 * 0.667e-3,
                                       aggregating_fraction = 0.3)

The `coagulation` of a [`SpeciatedIron`](@ref): the colloidal iron

    colloidal_fraction × FeL × ligand_carbon_ratio × DOM / Lₜ,

where `FeL` is the bound iron, `DOM` the dissolved organic class `dissolved_organic_matter` of the detritus
(mmol C/m³) and `Lₜ` the total ligand, coagulates into each particulate class of the detritus at the rate at which
that class gains the dissolved organic matter by its `class_transfers` divided by `aggregating_fraction`, and so
becomes the iron that class carries. This is NEMO 4.2's PISCES with a constant ligand
(`p4zfechem.F90:142-145,178-185,204-205`), in which the colloidal iron coagulates with the coefficients of the
aggregation of dissolved organic carbon of `p4zagg.F90` without its fraction of 0.3 of the carbon able to aggregate;
since the bound iron is not capped by the ligand from the dissolved organic carbon, more than `colloidal_fraction`
of the bound iron is colloidal where that ligand exceeds `Lₜ`.

Keyword Arguments
=================

- `dissolved_organic_matter`: the name of the dissolved organic class
- `colloidal_fraction`: of the bound iron
- `ligand_carbon_ratio`: mol ligand / mol C
- `aggregating_fraction`: of the dissolved organic matter whose aggregation the detritus' rates are of
"""
struct ColloidalCoagulation{FT, D}
    dissolved_organic_matter :: Val{D}
          colloidal_fraction :: FT
         ligand_carbon_ratio :: FT # mol / mol C
        aggregating_fraction :: FT
end

ColloidalCoagulation(FT = Float64; dissolved_organic_matter = :DOC,
                                   colloidal_fraction = 0.5,               # (p4zfechem.F90:143)
                                   ligand_carbon_ratio = 0.09 * 0.667e-3, # mol / mol C (p4zfechem.F90:143)
                                   aggregating_fraction = 0.3) =          # (p4zagg.F90:96)
    ColloidalCoagulation(Val(dissolved_organic_matter), convert(FT, colloidal_fraction),
                         convert(FT, ligand_carbon_ratio), convert(FT, aggregating_fraction))

# mmol Fe/m³
@inline function colloidal_iron(i, j, k, c::ColloidalCoagulation, FeL, Lₜ, fields)
    DOM = concentration(c.dissolved_organic_matter, i, j, k, fields)

    return c.colloidal_fraction * FeL * c.ligand_carbon_ratio * DOM / Lₜ
end

@inline coagulation_rate(i, j, k, grid, c::ColloidalCoagulation, class, bgc, fields, auxiliary_fields) =
    class_transfer_rate(i, j, k, grid, bgc.detritus, c.dissolved_organic_matter, class, bgc, fields, auxiliary_fields) /
    c.aggregating_fraction

"""
    IronPrecipitation(FT = Float64; pH, rate = 0.01 / day, nitrate_oxidation_rate = 260 / day * 1e-6 * 117 / 16)

The `precipitation` of a [`SpeciatedIron`](@ref): the free iron above its solubility precipitates at
`rate` times the oxic fraction, and where there is no oxygen the free iron is oxidised by nitrate and precipitates
at `nitrate_oxidation_rate × NO₃` times the anoxic fraction of the oxygen component. The precipitated iron is lost.
The solubility is that of Liu and Millero (1999) as NEMO 4.2's PISCES computes it from the temperature `T` (°C, no
less than 5 °C), the practical salinity `S` and the hydrogen ion concentration 10⁻ᵖᴴ mol/L (`p4zche.F90:418-424`,
`p4zfechem.F90:154-165`).

Keyword Arguments
=================

- `pH`: (required) the negative decimal logarithm of the hydrogen ion concentration in mol/L, a number, a field, or a
  function called as `pH(i, j, k, grid, bgc, fields, auxiliary_fields)`
- `rate`: 1/s (NEMO's `kfep` per day)
- `nitrate_oxidation_rate`: m³/mmol N/s, or `nothing` for none (NEMO's 2 × 130 (mol/L)⁻¹ per day, per carbon of
  nitrate)
"""
struct IronPrecipitation{FT, H, N}
                      pH :: H
                    rate :: FT # 1/s
  nitrate_oxidation_rate :: N  # m³/mmol N/s
end

IronPrecipitation(FT = Float64; pH, rate = 0.01 / day,                        # 1/s (kfep)
                                nitrate_oxidation_rate = 260 / day * 1e-6 * 117 / 16) = # m³/mmol N/s (p4zfechem.F90:163)
    IronPrecipitation(convert_parameter(FT, pH), convert(FT, rate), convert(Union{Nothing, FT}, nitrate_oxidation_rate))

Adapt.@adapt_structure IronPrecipitation

# mmol Fe/m³, p4zche.F90:241,418-424 and p4zfechem.F90:155-157
@inline function iron_solubility(T::FT, S, H) where FT
    Tₖ = max(5, T) + convert(FT, 273.16)
    I = convert(FT, 19.924) * S / (1000 - convert(FT, 1.005) * S)
    √I = sqrt(I)

    K₁ = 10^(convert(FT, -13.486) - convert(FT, 0.1856) * √I + convert(FT, 0.3073) * I + 5254 / Tₖ)
    K₂ = 10^(convert(FT, 2.517) - convert(FT, 0.8885) * √I + convert(FT, 0.2139) * I - 1320 / Tₖ)
    K₃ = 10^(convert(FT, 0.4511) - convert(FT, 0.3305) * √I - 1996 / Tₖ)
    K₄ = 10^(convert(FT, -0.2965) - convert(FT, 0.7881) * √I - 4086 / Tₖ)
    K₅ = 10^(convert(FT, 4.4466) - convert(FT, 0.8505) * √I - 7980 / Tₖ)

    return 10^6 * K₁ * (H^3 + K₂ * H^2 + K₃ * H + K₄ + K₅ / H)
end

@inline nitrate_oxidation(i, j, k, ::Nothing, a, Fe′, fields) = 0
@inline nitrate_oxidation(i, j, k, rate, a, Fe′, fields) = rate * @inbounds(fields.NO₃[i, j, k]) * a * Fe′

@inline precipitation(i, j, k, grid, ::Nothing, Fe′, bgc, fields, auxiliary_fields) = 0

@inline function precipitation(i, j, k, grid, p::IronPrecipitation, Fe′, bgc, fields, auxiliary_fields)
    T = @inbounds fields.T[i, j, k]
    S = @inbounds fields.S[i, j, k]
    H = 10^(-local_value(p.pH, i, j, k, grid, bgc, fields, auxiliary_fields))
    a = anoxic_fraction(i, j, k, grid, bgc.oxygen, bgc, fields, auxiliary_fields)

    return max(0, Fe′ - iron_solubility(T, S, H)) * p.rate * (1 - a) + nitrate_oxidation(i, j, k, p.nitrate_oxidation_rate, a, Fe′, fields)
end

"""
    SpeciatedIron(grid; speciation = OneLigandEquilibrium(grid),
                        scavenging = ConcentrationScavenging(eltype(grid)),
                        coagulation = ColloidalCoagulation(eltype(grid)),
                        precipitation = nothing,
                        concentration_regularisation = 1e6 * eps() / 2)

An iron cycle for the `iron` slot of [`Nutrients`](@ref) with dissolved iron (`Fe`, mmol Fe/m³), after NEMO 4.2's
standard PISCES. The dissolved iron is split into free and bound iron by the `speciation`. The free iron is scavenged
onto particles (`scavenging`) and precipitates (`precipitation`), and the colloidal part of the bound iron coagulates
into particles (`coagulation`). The particulate iron is that which the particulate classes of a
[`DissolvedParticulate`](@ref OceanBioME.Models.NutrientsPlanktonDetritusModels.DetritusModels.DissolvedParticulate) detritus carry (its `particulate_iron`): the iron gives each of them its scavenged and
coagulated iron (its `particulate_iron_production` of the class), and the detritus returns the iron it remineralises. The model's
detritus must be such a `DissolvedParticulate`.

The plankton take up dissolved iron (their `nutrient_uptake` of `Val(:Fe)`) and release it (their
`inorganic_iron_waste`), and the detritus exchanges it with the dissolved iron through its `inorganic_iron_waste` and
its `fixed_organic_matter` of `Val(:Fe)`. The model must have the temperature `T`, and for the precipitation the
salinity `S`.

`concentration_regularisation` is added to the dissolved iron which divides the bound iron in its complexed fraction
and is the least particle concentration of the scavenging.

External iron sources (dust, rivers, sediments, ...) should be added through Oceananigans `Forcing` on `Fe`.

Keyword Arguments
=================

- `speciation`: a [`OneLigandEquilibrium`](@ref)
- `scavenging`: a [`ConcentrationScavenging`](@ref)
- `coagulation`: a [`ColloidalCoagulation`](@ref)
- `precipitation`: `nothing` or an [`IronPrecipitation`](@ref)
- `concentration_regularisation`: mmol Fe/m³ (NEMO's `rtrn` mol/L)
"""
struct SpeciatedIron{FT, SP, SC, C, P}
                    speciation :: SP
                    scavenging :: SC
                   coagulation :: C
                 precipitation :: P
  concentration_regularisation :: FT # mmol Fe/m³
end

SpeciatedIron(grid::AbstractGrid{FT}; speciation = OneLigandEquilibrium(grid),
                                      scavenging = ConcentrationScavenging(FT),
                                      coagulation = ColloidalCoagulation(FT),
                                      precipitation = nothing,
                                      concentration_regularisation = 1e6 * eps() / 2) where FT = # mmol Fe/m³ (rtrn)
    SpeciatedIron(speciation, scavenging, coagulation, precipitation, convert(FT, concentration_regularisation))

Adapt.@adapt_structure SpeciatedIron

required_biogeochemical_tracers(::SpeciatedIron) = (:Fe, )

const SpeciatedIronNutrients = Nutrients{<:Any, <:Any, <:SpeciatedIron}
const SpeciatedIronNPD{FT} = NutrientsPlanktonDetritus{FT, <:SpeciatedIronNutrients}

biogeochemical_auxiliary_fields(nutrients::SpeciatedIronNutrients) =
    (; complexed_iron_fraction = nutrients.iron.speciation.complexed_iron_fraction)

function update_biogeochemical_state!(model, iron::SpeciatedIron, npd::NutrientsPlanktonDetritus)
    fields = Oceananigans.fields(model)

    launch!(architecture(model.grid), model.grid, :xyz, _update_iron_speciation!, iron, npd, model.grid, fields)

    return nothing
end

@kernel function _update_iron_speciation!(iron, bgc, grid, fields)
    i, j, k = @index(Global, NTuple)

    speciation = iron.speciation
    Fe = @inbounds fields.Fe[i, j, k]
    Fe′ = free_iron(i, j, k, grid, speciation, bgc, fields, fields)
    previous = @inbounds speciation.free_iron_uptake_rate[i, j, k]

    @inbounds speciation.free_iron[i, j, k] = Fe′
    @inbounds speciation.complexed_iron_fraction[i, j, k] = (Fe - Fe′) / (Fe + iron.concentration_regularisation)
    @inbounds speciation.free_iron_uptake_rate[i, j, k] = specific_free_iron_uptake(i, j, k, grid, bgc.plankton, bgc, fields, fields, previous)
end

# the scavenged iron, the part of it each particulate class with iron gains, the colloidal iron and the precipitated iron
@inline function dissolved_iron_losses(i, j, k, grid, iron::SpeciatedIron, bgc, fields, auxiliary_fields)
    speciation = iron.speciation
    Fe  = @inbounds fields.Fe[i, j, k]
    Fe′ = @inbounds speciation.free_iron[i, j, k]
    FeL = Fe - Fe′
    Lₜ  = ligand_concentration(i, j, k, speciation, fields)

    scavenged, retained = scavenging(i, j, k, grid, iron.scavenging, Fe′, iron.concentration_regularisation, bgc, fields, auxiliary_fields)

    return (; scavenged, retained,
              colloidal = colloidal_iron(i, j, k, iron.coagulation, FeL, Lₜ, fields),
              precipitated = precipitation(i, j, k, grid, iron.precipitation, Fe′, bgc, fields, auxiliary_fields))
end

# the iron coagulated into the particles of `class`
@inline particle_coagulation(i, j, k, grid, iron::SpeciatedIron, class, colloidal, bgc, fields, auxiliary_fields) =
    coagulation_rate(i, j, k, grid, iron.coagulation, class, bgc, fields, auxiliary_fields) * colloidal

# the scavenged and coagulated iron the particles of `class` gain
@inline function particulate_iron_production(i, j, k, grid, iron::SpeciatedIron, class::Val, bgc::NutrientsPlanktonDetritus, fields, auxiliary_fields)
    losses = dissolved_iron_losses(i, j, k, grid, iron, bgc, fields, auxiliary_fields)

    return losses.retained + particle_coagulation(i, j, k, grid, iron, class, losses.colloidal, bgc, fields, auxiliary_fields)
end

@inline function (bgc::SpeciatedIronNPD)(i, j, k, grid, val_name::Val{:Fe}, clock, fields, auxiliary_fields)
    iron = bgc.nutrients.iron
    losses = dissolved_iron_losses(i, j, k, grid, iron, bgc, fields, auxiliary_fields)

    coagulated = sum(map(content -> particle_coagulation(i, j, k, grid, iron, first(content), losses.colloidal, bgc, fields, auxiliary_fields),
                         bgc.detritus.particulate_iron))

    return (inorganic_iron_waste(i, j, k, grid, bgc.plankton, bgc, fields, auxiliary_fields)
          + inorganic_iron_waste(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields)
          - nutrient_uptake(i, j, k, grid, val_name, bgc.plankton, bgc, fields, auxiliary_fields)
          - fixed_organic_matter(i, j, k, grid, bgc.detritus, bgc, fields, auxiliary_fields, Val(:Fe))
          - losses.scavenged - coagulated - losses.precipitated)
end

Base.summary(::SpeciatedIron) = "SpeciatedIron (:Fe)"
Base.summary(::OneLigandEquilibrium) = "OneLigandEquilibrium"
Base.summary(::ConcentrationScavenging) = "ConcentrationScavenging"
Base.summary(::ColloidalCoagulation) = "ColloidalCoagulation"
Base.summary(::IronPrecipitation) = "IronPrecipitation"

Base.show(io::IO, iron::SpeciatedIron) =
    print(io, summary(iron), "\n",
          "├── Speciation: ", summary(iron.speciation), " with ", iron.speciation.total_ligand, " mmol/m³ of ligand\n",
          "├── Scavenging: ", summary(iron.scavenging), " by ", join(map(tracer_name, iron.scavenging.particles), ", "), "\n",
          "├── Coagulation: ", summary(iron.coagulation), " with ", tracer_name(iron.coagulation.dissolved_organic_matter), "\n",
          "└── Precipitation: ", isnothing(iron.precipitation) ? "none" : summary(iron.precipitation))
