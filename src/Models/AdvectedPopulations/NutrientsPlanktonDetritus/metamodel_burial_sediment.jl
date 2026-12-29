using Oceananigans.Biogeochemistry: biogeochemical_drift_velocity

"""
    MetamodelBurialSediment(grid;
                            minimum_burial_efficiency = 0.02,
                            variable_burial_efficiency = 0.08,
                            burial_half_saturation = 7 / day,
                            burial_saturation_depth = 1000,
                            denitrification_nitrate_fraction = 0.5,
                            residual_oxygen = 0,
                            silica_burial_fraction = 0.03,
                            calcite_dissolution_fraction = 0.99,
                            minimum_calcite_dissolution = 0.3,
                            variable_calcite_dissolution = 0.7)

A sediment for a carbon based [`NutrientsPlanktonDetritus`](@ref) model with a [`DissolvedParticulate`](@ref) detritus
whose particles sink explicitly out of the bottom of the domain (`open_bottom = true`). It has no state: of what sinks
out of each column it buries some, which leaves the model, and returns the rest to the floor cell, as PISCES does
without its sediment model (`p4z_sed`, `p4zsed.F90:94-216`, NEMO 4.2). What reaches the floor is the flux of the
model's advection of each sinking tracer out of the floor cell.

Of the organic carbon reaching the floor, `F` (that of all the particulate classes of the detritus), the fraction

    e = minimum_burial_efficiency + variable_burial_efficiency × F² / (burial_half_saturation + F)² × min(1, z / burial_saturation_depth)

is buried, where `z` is the depth of the floor. Of the rest, `R = (1 - e) F`, the fraction `d` given by PISCES's
metamodel of sedimentary denitrification (`p4zsed.F90:104-118`), from `F`, the floor cell's oxygen and nitrate and `z`,
denitrifies, but no more than `denitrification_nitrate_fraction` of the nitrate above the oxygen component's
`residual_nitrate` over its `nitrate_depletion_timescale` (and with the oxygen component's
`denitrification_carbon_nitrogen_ratio`). Of what is left, the oxic fraction (one minus the oxygen component's anoxic
fraction) is remineralised with oxygen, but no more than the oxygen above `residual_oxygen` over the
`nitrate_depletion_timescale`, and the rest is returned to the detritus's (first) dissolved class. What is
remineralised returns ammonium, phosphate and dissolved inorganic carbon at the plankton's ratios, and the alkalinity
changes with the nitrate and ammonium.

Of the calcium carbonate of an [`ExplicitCalciumCarbonate`](@ref) reaching the floor the fraction
`calcite_dissolution_fraction × (minimum_calcite_dissolution + variable_calcite_dissolution × min(1, (0.1 + u) / (0.5 - u)))`
dissolves into the floor cell, where `u` is the floor cell's undersaturation `1 - Ω`, clamped between -0.1 and 0.2,
and the rest is buried. Of the biogenic silica the detritus's classes carry the `silica_burial_fraction` is buried and
the rest is returned as silicate (`Si`). All the iron the detritus's classes carry is buried.

Keyword Arguments
=================

- `minimum_burial_efficiency`, `variable_burial_efficiency`: of the organic carbon (PISCES's `bureffmin` and `bureffvar`)
- `burial_half_saturation`: (mmol C m⁻² s⁻¹; PISCES's is 7 mmol C m⁻² d⁻¹)
- `burial_saturation_depth`: the depth from which the burial efficiency does not increase with depth (m)
- `denitrification_nitrate_fraction`: of the nitrate available to the sedimentary denitrification
- `residual_oxygen`: the oxygen which the remineralisation leaves (mmol O₂ / m³; PISCES's is its `rtrn`)
- `silica_burial_fraction`: (PISCES's `sedsilfrac`)
- `calcite_dissolution_fraction`, `minimum_calcite_dissolution`, `variable_calcite_dissolution`: (PISCES's
  `sedcalfrac`, `sedfactcalmin` and `sedfactcalvar`)
"""
struct MetamodelBurialSediment{FT, FI}
        minimum_burial_efficiency :: FT # –
       variable_burial_efficiency :: FT # –
           burial_half_saturation :: FT # mmol C m⁻² s⁻¹
          burial_saturation_depth :: FT # m
 denitrification_nitrate_fraction :: FT # –
                  residual_oxygen :: FT # mmol O₂ / m³
           silica_burial_fraction :: FT # –
     calcite_dissolution_fraction :: FT # –
      minimum_calcite_dissolution :: FT # –
     variable_calcite_dissolution :: FT # –
                    floor_indices :: FI
end

function MetamodelBurialSediment(grid;
                                 minimum_burial_efficiency = 0.02,
                                 variable_burial_efficiency = 0.08,
                                 burial_half_saturation = 7 / day, # mmol C m⁻² s⁻¹
                                 burial_saturation_depth = 1000,   # m
                                 denitrification_nitrate_fraction = 0.5,
                                 residual_oxygen = 0,              # mmol O₂ / m³
                                 silica_burial_fraction = 0.03,
                                 calcite_dissolution_fraction = 0.99,
                                 minimum_calcite_dissolution = 0.3,
                                 variable_calcite_dissolution = 0.7)

    FT = eltype(grid)

    return MetamodelBurialSediment(convert(FT, minimum_burial_efficiency), convert(FT, variable_burial_efficiency),
                                   convert(FT, burial_half_saturation), convert(FT, burial_saturation_depth),
                                   convert(FT, denitrification_nitrate_fraction), convert(FT, residual_oxygen),
                                   convert(FT, silica_burial_fraction), convert(FT, calcite_dissolution_fraction),
                                   convert(FT, minimum_calcite_dissolution), convert(FT, variable_calcite_dissolution),
                                   calculate_bottom_indices(grid))
end

Adapt.adapt_structure(to, s::MetamodelBurialSediment) =
    MetamodelBurialSediment(s.minimum_burial_efficiency, s.variable_burial_efficiency, s.burial_half_saturation,
                            s.burial_saturation_depth, s.denitrification_nitrate_fraction, s.residual_oxygen,
                            s.silica_burial_fraction, s.calcite_dissolution_fraction, s.minimum_calcite_dissolution,
                            s.variable_calcite_dissolution, adapt(to, s.floor_indices))

Base.summary(::MetamodelBurialSediment) = "MetamodelBurialSediment"

function Base.show(io::IO, s::MetamodelBurialSediment)
    msg = summary(s) * "\n"
    msg *= "├── Burial efficiency: $(s.minimum_burial_efficiency) + $(s.variable_burial_efficiency) F² / ($(s.burial_half_saturation * day) mmol C m⁻² d⁻¹ + F)²\n"
    msg *= "├── Calcite dissolution: $(s.calcite_dissolution_fraction) × ($(s.minimum_calcite_dissolution) + $(s.variable_calcite_dissolution) × ...)\n"
    msg *= "└── Biogenic silica buried: $(s.silica_burial_fraction)"

    print(io, msg)

    return nothing
end

#####
##### Floor fluxes (per m² per s, positive downward)
#####

# the tracers of the detritus and the inorganic carbon which reach the floor, and that which receives the organic
# carbon returned unremineralised
floor_classes(detritus::DissolvedParticulate{N, M, DN, PN}, inorganic_carbon) where {N, M, DN, PN} =
    (organic_carbon = PN,
     dissolved_organic_carbon = first(DN),
     particulate_iron = DetritusModels.content_tracers(detritus.particulate_iron),
     biogenic_silica = DetritusModels.content_tracers(detritus.biogenic_silica),
     calcium_carbonate = calcium_carbonate_tracer(inorganic_carbon))

floor_classes(detritus, inorganic_carbon) =
    throw(ArgumentError("MetamodelBurialSediment needs a DissolvedParticulate detritus, not $(summary(detritus))"))

calcium_carbonate_tracer(inorganic_carbon) = ()
calcium_carbonate_tracer(::ExplicitCalciumCarbonate{1}) = (:CaCO₃,)

# the flux of the model's advection of tracer `C` with velocity `w` out of the bottom of the floor cell
struct AdvectedFloorFlux{A, W, C}
    advection :: A
            w :: W
       tracer :: C
end

Adapt.adapt_structure(to, f::AdvectedFloorFlux) = AdvectedFloorFlux(adapt(to, f.advection), adapt(to, f.w), adapt(to, f.tracer))

floor_flux_source(model, name) =
    AdvectedFloorFlux(vertical_advection_scheme(model, name), biogeochemical_drift_velocity(model.biogeochemistry, Val(name)).w,
                      model.tracers[name])

@inline floor_flux(i, j, k, grid, f::AdvectedFloorFlux) = sinking_flux(i, j, k, grid, f.advection, f.w, f.tracer)
@inline floor_flux(i, j, k, grid, sources::Tuple) = sum(map(source -> floor_flux(i, j, k, grid, source), sources))
@inline floor_flux(i, j, k, grid, ::Tuple{}) = 0

function floor_flux_sources(sediment::MetamodelBurialSediment, model)
    npd = model.biogeochemistry.underlying_biogeochemistry
    classes = floor_classes(npd.detritus, npd.inorganic_carbon)
    sources(names) = map(name -> floor_flux_source(model, name), names)

    return (organic_carbon = sources(classes.organic_carbon),
            particulate_iron = sources(classes.particulate_iron),
            calcium_carbonate = sources(classes.calcium_carbonate),
            biogenic_silica = sources(classes.biogenic_silica))
end

#####
##### Burial and returns (per m² per s), following `p4zsed.F90` (NEMO 4.2)
#####

# the depth of the bottom face of the floor cell `k` (m)
@inline floor_depth(i, j, k, grid) = - znode(i, j, k, grid, Center(), Center(), Face())

# lines 120-122
@inline function organic_burial_efficiency(sediment, carbon_flux, depth)
    h = sediment.burial_half_saturation

    return sediment.minimum_burial_efficiency +
           sediment.variable_burial_efficiency * carbon_flux^2 / (h + carbon_flux)^2 * min(depth / sediment.burial_saturation_depth, 1)
end

# the fraction of the organic carbon remineralised in the sediment which denitrifies, by PISCES's metamodel of the carbon
# flux (μmol C cm⁻² d⁻¹), the oxygen and nitrate (μmol / L) and the depth (m), lines 110-118
@inline function sedimentary_denitrification_fraction(carbon_flux, O₂, NO₃, depth)
    FT = typeof(carbon_flux)
    c(x) = convert(FT, x)

    F = log10(max(c(1e-3), carbon_flux * 8640))
    O = log10(max(10, O₂))
    N = log10(max(1, NO₃))
    z = log10(depth)

    return 10^(c(-2.2567) - c(1.185) * F - c(0.221) * F^2 - c(0.3995) * N * O + c(1.25) * N + c(0.4721) * O - c(0.0996) * z + c(0.4256) * F * O)
end

# the organic carbon buried, denitrified, remineralised with oxygen and returned unremineralised, lines 195-200
@inline function organic_floor_budget(i, j, k, grid, sediment, bgc, fields, auxiliary_fields, sources)
    oxygen = bgc.oxygen

    carbon_flux = floor_flux(i, j, k, grid, sources.organic_carbon)
    depth = floor_depth(i, j, k, grid)

    buried = organic_burial_efficiency(sediment, carbon_flux, depth) * carbon_flux
    returned = carbon_flux - buried

    O₂ = @inbounds fields.O₂[i, j, k]
    NO₃ = @inbounds fields.NO₃[i, j, k]

    τ = oxygen.nitrate_depletion_timescale
    Δz = Δzᶜᶜᶜ(i, j, k, grid)

    nitrate = sediment.denitrification_nitrate_fraction * available_nitrate(NO₃, oxygen.residual_nitrate) * Δz / τ
    denitrified = min(nitrate * oxygen.denitrification_carbon_nitrogen_ratio,
                      sedimentary_denitrification_fraction(carbon_flux, O₂, NO₃, depth) * returned)

    unremineralised = returned - denitrified
    anoxic = anoxic_fraction(i, j, k, grid, oxygen, bgc, fields, auxiliary_fields)
    oxidised = min((O₂ - sediment.residual_oxygen) * Δz / τ / oxygen.production_oxygen_carbon_ratio, unremineralised * (1 - anoxic))

    return (; buried, denitrified, oxidised, dissolved = unremineralised - oxidised)
end

# the fraction of the calcium carbonate reaching the floor which dissolves, lines 153-155
@inline function calcite_dissolution_fraction(sediment, Ω)
    u = clamp(1 - Ω, -one(Ω) / 10, one(Ω) / 5)
    return sediment.calcite_dissolution_fraction *
           (sediment.minimum_calcite_dissolution + sediment.variable_calcite_dissolution * min(1, (1 // 10 + u) / (1 // 2 - u)))
end

# the calcium carbonate reaching the floor of cell `k` which dissolves, at the cell's saturation
@inline floor_calcite_dissolution(i, j, k, grid, sediment, inorganic_carbon, ::Tuple{}) = 0

@inline function floor_calcite_dissolution(i, j, k, grid, sediment, inorganic_carbon, source)
    Ω = @inbounds first(values(inorganic_carbon.calcium_carbonate_saturation))[i, j, k]
    return calcite_dissolution_fraction(sediment, Ω) * floor_flux(i, j, k, grid, source)
end

#####
##### Tendencies of the floor cell
#####

@kernel function _add_metamodel_burial_sediment_tendencies!(tendencies, grid, sediment, bgc, fields, auxiliary_fields, sources)
    i, j = @index(Global, NTuple)

    k = @inbounds sediment.floor_indices[i, j, 1]
    Δz = Δzᶜᶜᶜ(i, j, k, grid)

    organic = organic_floor_budget(i, j, k, grid, sediment, bgc, fields, auxiliary_fields, sources)

    remineralised = organic.denitrified + organic.oxidised

    C = carbon_ratio(i, j, k, grid, bgc.plankton, bgc, fields)
    N = nitrogen_ratio(i, j, k, grid, bgc.plankton, bgc, fields) / C
    P = phosphate_ratio(i, j, k, grid, bgc.plankton, bgc, fields) / C

    ammonium = N * remineralised
    nitrate = - organic.denitrified / bgc.oxygen.denitrification_carbon_nitrogen_ratio
    PN = alkalinity_phosphate_nitrogen_ratio(i, j, k, grid, bgc, fields)

    dissolved_calcite = floor_calcite_dissolution(i, j, k, grid, sediment, bgc.inorganic_carbon, sources.calcium_carbonate)

    silica = floor_flux(i, j, k, grid, sources.biogenic_silica)

    @inbounds begin
        tendencies.DOC[i, j, k] += organic.dissolved / Δz
        tendencies.NH₄[i, j, k] += ammonium / Δz
        tendencies.NO₃[i, j, k] += nitrate / Δz
        tendencies.PO₄[i, j, k] += P * remineralised / Δz
        tendencies.O₂[i, j, k] -= bgc.oxygen.production_oxygen_carbon_ratio * organic.oxidised / Δz
        tendencies.DIC[i, j, k] += (remineralised + dissolved_calcite) / Δz
        tendencies.Alk[i, j, k] += (ammonium * (1 - PN) - nitrate * (1 + PN) + 2 * dissolved_calcite) / Δz
    end

    add_floor_tendency!(tendencies.Si, i, j, k, (1 - sediment.silica_burial_fraction) * silica / Δz)
end

Oceananigans.Biogeochemistry.update_tendencies!(bgc, sediment::MetamodelBurialSediment, model) =
    add_metamodel_burial_sediment_tendencies!(bgc.underlying_biogeochemistry, sediment, model)

function add_metamodel_burial_sediment_tendencies!(npd, sediment, model)
    grid = model.grid
    Gⁿ = model.timestepper.Gⁿ

    classes = floor_classes(npd.detritus, npd.inorganic_carbon)

    tendencies = (DOC = Gⁿ[classes.dissolved_organic_carbon], NH₄ = Gⁿ.NH₄, NO₃ = Gⁿ.NO₃, PO₄ = Gⁿ.PO₄, O₂ = Gⁿ.O₂,
                  DIC = Gⁿ.DIC, Alk = Gⁿ.Alk, Si = isempty(classes.biogenic_silica) ? nothing : Gⁿ.Si)

    launch!(architecture(grid), grid, :xy, _add_metamodel_burial_sediment_tendencies!,
            tendencies, grid, sediment, npd, Oceananigans.fields(model),
            biogeochemical_auxiliary_fields(model.biogeochemistry), floor_flux_sources(sediment, model))

    return nothing
end

Oceananigans.Biogeochemistry.update_biogeochemical_state!(model, ::MetamodelBurialSediment) = nothing

#####
##### Diagnostics
#####

@inline organic_floor_term(i, j, k, grid, sediment, bgc, fields, auxiliary_fields, sources, ::Val{term}) where term =
    getproperty(organic_floor_budget(i, j, sediment.floor_indices[i, j, 1], grid, sediment, bgc, fields, auxiliary_fields, sources), term)

@inline floor_flux_diagnostic(i, j, k, grid, sediment, source) = floor_flux(i, j, @inbounds(sediment.floor_indices[i, j, 1]), grid, source)

@inline function calcite_burial(i, j, k, grid, sediment, bgc, source)
    kf = @inbounds sediment.floor_indices[i, j, 1]
    return floor_flux(i, j, kf, grid, source) - floor_calcite_dissolution(i, j, kf, grid, sediment, bgc.inorganic_carbon, source)
end

function burial_diagnostics(model, sediment::MetamodelBurialSediment)
    npd = model.biogeochemistry.underlying_biogeochemistry
    sources = floor_flux_sources(sediment, model)
    model_fields = Oceananigans.fields(model)
    auxiliary_fields = biogeochemical_auxiliary_fields(model.biogeochemistry)

    floor_operation(func, args...) = KernelFunctionOperation{Center, Center, Nothing}(func, model.grid, sediment, args...)
    organic(term) = floor_operation(organic_floor_term, npd, model_fields, auxiliary_fields, sources, Val(term))
    floor_flux_operation(source) = floor_operation(floor_flux_diagnostic, source)

    silica = floor_flux_operation(sources.biogenic_silica)

    return (POC_floor_flux = floor_flux_operation(sources.organic_carbon),
            POC_burial = organic(:buried),
            sedimentary_denitrification = organic(:denitrified),
            oxic_remineralisation = organic(:oxidised),
            returned_organic_carbon = organic(:dissolved),
            PFe_floor_flux = floor_flux_operation(sources.particulate_iron),
            Fe_burial = floor_flux_operation(sources.particulate_iron),
            CaCO₃_floor_flux = floor_flux_operation(sources.calcium_carbonate),
            CaCO₃_burial = floor_operation(calcite_burial, npd, sources.calcium_carbonate),
            silica_floor_flux = silica,
            silica_burial = sediment.silica_burial_fraction * silica)
end
