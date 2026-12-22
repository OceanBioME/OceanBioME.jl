import OceanBioME: conserved_tracers
using OceanBioME: ImplicitSinking

using .InorganicCarbonModels: AbstractInorganicCarbon
using .OxygenModels: nitrification_oxygen_nitrogen_ratio

# possible conservations are N/P/Fe/Si/C/O
# when a nutrient class is nothing it is implicitly conserved so we will not include that in the conservations
@inline function conserved_tracers(bgc::NutrientsPlanktonDetritus)
    conserved_elements = available_nutrients(bgc.nutrients)

    if !isnothing(bgc.inorganic_carbon)
        conserved_elements = (conserved_elements..., :carbon)
    end

    if !isnothing(bgc.oxygen)
        conserved_elements = (conserved_elements..., :oxygen)
    end

    conserved_tracers = NamedTuple()

    for element in conserved_elements
        element_tracers = group_element_tracers(bgc.nutrients, bgc, Val(element))
        element_tracers = merge(element_tracers, group_element_tracers(bgc.plankton, bgc, Val(element)))
        element_tracers = merge(element_tracers, group_element_tracers(bgc.detritus, bgc, Val(element)))
        element_tracers = merge(element_tracers, group_element_tracers(bgc.oxygen, bgc, Val(element)))

        conserved_tracers = merge(conserved_tracers, element_groups(bgc.inorganic_carbon, bgc, Val(element), element_tracers))
    end

    return conserved_tracers
end

element_groups(inorganic_carbon, bgc, ::Val{element}, element_tracers) where element =
    NamedTuple{(element, )}((element_tracers, ))

# each replicate of the inorganic carbon (`DIC1`, `DIC2`, ...) has its own total carbon, which includes the organic carbon
function element_groups(inorganic_carbon::AbstractInorganicCarbon{N}, bgc, ::Val{:carbon}, organic_carbon) where N
    names = N == 1 ? (:carbon, ) : ntuple(n -> Symbol(:carbon, n), N)
    groups = ntuple(n -> merge(inorganic_carbon_tracers(inorganic_carbon, bgc, n), organic_carbon), N)

    return NamedTuple{names}(groups)
end

# the tracers of plankton and detritus which contain elements, which excludes e.g. the temperature
# that `PhytoZoo` requires for temperature dependent growth
organic_tracers(group) = filter(name -> !(name in (:T, :S)), required_biogeochemical_tracers(group))

# tracer conservations

group_element_tracers(Nutrients::Nutrients, bgc, val_element) = NamedTuple()
group_element_tracers(nutrients::Nutrients, bgc, val_element::Val{:nitrogen}) =
    group_element_tracers(nutrients.nitrogen, bgc, val_element)
group_element_tracers(nutrients::Nutrients, bgc, val_element::Val{:phosphate}) =
    group_element_tracers(nutrients.phosphate, bgc, val_element)
group_element_tracers(nutrients::Nutrients, bgc, val_element::Val{:iron}) =
    group_element_tracers(nutrients.iron, bgc, val_element)
group_element_tracers(nutrients::Nutrients, bgc, val_element::Val{:silicate}) =
    group_element_tracers(nutrients.silicate, bgc, val_element)
group_element_tracers(nutrient::SingleTracerNutrient, ::NPD{FT}, val_element) where FT =
    NamedTuple{(Symbol(nutrient),)}((one(FT), ))
group_element_tracers(::NitrateAmmonia, ::NPD{FT}, val_element) where FT =
    (NO₃ = one(FT), NH₄ = one(FT))

group_element_tracers(::SimpleIron, ::NPD{FT}, val_element) where FT =
    NamedTuple{(:Fe,)}((one(FT), ))

group_element_tracers(::SpeciatedIron, ::NPD{FT}, val_element) where FT =
    NamedTuple{(:Fe,)}((one(FT), ))

group_element_tracers(::Abiotic, args...) = NamedTuple()
group_element_tracers(::ImplicitProductivity, args...) = NamedTuple()
group_element_tracers(::InstantRemineralisationDetritus, args...) = NamedTuple()
group_element_tracers(::Nothing, args...) = NamedTuple()

function group_element_tracers(group, bgc, val_element)
    if group !== bgc.plankton
        return NamedTuple()
    end

    if val_element isa Val{:nitrogen}
        coefficient = nitrogen_ratio(group, bgc)
    elseif val_element isa Val{:iron}
        coefficient = iron_ratio(group, bgc)
    elseif val_element isa Val{:phosphate}
        coefficient = phosphate_ratio(group, bgc)
    elseif val_element isa Val{:silicate}
        coefficient = silicon_ratio(group, bgc)
    elseif val_element isa Val{:carbon}
        coefficient = carbon_ratio(group, bgc) * (1 + calcium_carbonate_rain_ratio(group, bgc))
    elseif val_element isa Val{:oxygen}
        bgc.oxygen isa Oxygen || return NamedTuple()
        coefficient = -carbon_ratio(group, bgc) * bgc.oxygen.production_oxygen_carbon_ratio
    else
        return NamedTuple()
    end

    names = organic_tracers(group)
    return NamedTuple{names}(repeat([coefficient], length(names)))
end

for thing in (PhytoZoo, Detritus, DissolvedParticulate)
    for element in (:nitrogen, :iron, :phosphate)
        ratio_name = Symbol(element, :_ratio)
        @eval begin
            function group_element_tracers(group::$thing, bgc, val_element::Val{$(QuoteNode(element))})
                ratio = $(ratio_name)(bgc.plankton, bgc)
                names = organic_tracers(group)
                return merge(NamedTuple{names}(repeat([ratio], length(names))), carried_element_tracers(group, bgc, val_element))
            end
        end
    end

    @eval begin
        function group_element_tracers(group::$thing, bgc, val_element::Val{:silicate})
            ratio = silicon_ratio(bgc.plankton, bgc)
            names = organic_tracers(group)
            return merge(NamedTuple{names}(repeat([ratio], length(names))), carried_element_tracers(group, bgc, val_element))
        end
    end
end

# the iron and biogenic silica the particulate classes of a `DissolvedParticulate` carry as tracers of their own
organic_tracers(dp::DissolvedParticulate) = filter(name -> !(name in carried_tracers(dp)), required_biogeochemical_tracers(dp))

carried_tracers(dp::DissolvedParticulate) =
    (DetritusModels.content_tracers(dp.particulate_iron)..., DetritusModels.content_tracers(dp.biogenic_silica)...)

carried_element_tracers(group, ::NPD, element) = NamedTuple()

carried_element_tracers(dp::DissolvedParticulate, ::NPD{FT}, ::Val{:iron}) where FT =
    NamedTuple{DetritusModels.content_tracers(dp.particulate_iron)}(map(name -> one(FT), DetritusModels.content_tracers(dp.particulate_iron)))

carried_element_tracers(dp::DissolvedParticulate, ::NPD{FT}, ::Val{:silicate}) where FT =
    NamedTuple{DetritusModels.content_tracers(dp.biogenic_silica)}(map(name -> one(FT), DetritusModels.content_tracers(dp.biogenic_silica)))

# calcium carbonate which sinks on its own rather than being carried by the organic detritus
const SeparateCalciumCarbonate = Union{ExplicitCalciumCarbonate, ImplicitCalciumCarbonate}

@inline organic_carbon_calcium_carbonate_factor(bgc::NPD{FT}) where FT = one(FT) + calcium_carbonate_rain_ratio(bgc.plankton, bgc)
@inline organic_carbon_calcium_carbonate_factor(bgc::NPD{FT, <:Any, <:Any, <:Any, <:SeparateCalciumCarbonate}) where FT = one(FT)

for thing in (PhytoZoo, Detritus)
    @eval begin
        function group_element_tracers(group::$thing, bgc, ::Val{:carbon})
            ratio = carbon_ratio(bgc.plankton, bgc) * organic_carbon_calcium_carbonate_factor(bgc)

            names = organic_tracers(group)

            return NamedTuple{names}(repeat([ratio], length(names)))
        end
    end
end

function group_element_tracers(group::PhytoZoo, bgc::NPD{<:Any, <:Any, <:Any, <:Any, <:SeparateCalciumCarbonate}, ::Val{:carbon})
    R = carbon_ratio(bgc.plankton, bgc)
    ρ = calcium_carbonate_rain_ratio(bgc.plankton, bgc)

    names = organic_tracers(group)

    return NamedTuple{names}(map(name -> name === :P ? R * (1 + ρ) : R, names))
end

function group_element_tracers(::DissolvedParticulate{N, M, DN, PN}, bgc, ::Val{:carbon}) where {N, M, DN, PN}
    ratio = carbon_ratio(bgc.plankton, bgc)
    particulate_ratio = ratio * organic_carbon_calcium_carbonate_factor(bgc)

    ratios = (repeat([ratio], N)...,
              repeat([particulate_ratio], M)...)

    return NamedTuple{(DN..., PN...)}(ratios)
end

function group_element_tracers(::DissolvedParticulate{N, M, DN, PN, <:Any, <:Any, <:ImplicitSinking}, bgc, ::Val{:carbon}) where {N, M, DN, PN}
    ratio = carbon_ratio(bgc.plankton, bgc)
    return NamedTuple{DN}(ntuple(_ -> ratio, N))
end

inorganic_carbon_tracers(::Union{CarbonateSystem{1}, ImplicitCalciumCarbonate{1}}, bgc::NPD{FT}, n) where FT =
    (; DIC = one(FT))
inorganic_carbon_tracers(::Union{CarbonateSystem, ImplicitCalciumCarbonate}, bgc::NPD{FT}, n) where FT =
    NamedTuple{(Symbol(:DIC, n), )}((one(FT), ))

inorganic_carbon_tracers(::ExplicitCalciumCarbonate{1}, bgc::NPD{FT}, n) where FT =
    (DIC = one(FT), CaCO₃ = one(FT))
inorganic_carbon_tracers(::ExplicitCalciumCarbonate, bgc::NPD{FT}, n) where FT =
    NamedTuple{(Symbol(:DIC, n), Symbol(:CaCO₃, n))}((one(FT), one(FT)))

group_element_tracers(::Oxygen, args...) = NamedTuple()
group_element_tracers(::Oxygen, bgc::NPD{FT}, ::Val{:oxygen}) where FT =
    (; O₂ = one(FT))

for thing in (PhytoZoo, Detritus, DissolvedParticulate)
    @eval begin
        function group_element_tracers(group::$thing, bgc::NPD{<:Any, <:Any, <:Any, <:Any, <:Any, <:Oxygen}, ::Val{:oxygen})
            ratio = carbon_ratio(bgc.plankton, bgc)
            rO = - bgc.oxygen.production_oxygen_carbon_ratio

            names = organic_tracers(group)

            return NamedTuple{names}(repeat([ratio * rO], length(names)))
        end
    end
end

group_element_tracers(::Nutrients{<:NitrateAmmonia}, bgc::NPD{<:Any, <:Any, <:Any, <:Any, <:Any, <:Oxygen}, ::Val{:oxygen}) =
    (; NO₃ = nitrification_oxygen_nitrogen_ratio(bgc.oxygen, carbon_ratio(bgc.plankton, bgc) / nitrogen_ratio(bgc.plankton, bgc)))

# got to give up on dispatch for this
function group_element_tracers(nutrients::Nutrients, bgc::NPD{<:Any, <:Any, <:Any, <:Any, <:Any, <:Oxygen}, ::Val{:oxygen})
    carbon_nitrogen_ratio = carbon_ratio(bgc.plankton, bgc) / nitrogen_ratio(bgc.plankton, bgc)

    # mol O₂ per unit of the plankton
    rO = nitrogen_ratio(bgc.plankton, bgc) * nitrification_oxygen_nitrogen_ratio(bgc.oxygen, carbon_nitrogen_ratio)

    if nutrients.nitrogen isa SingleTracerNutrient
        return (; N = rO / nitrogen_ratio(bgc.plankton, bgc))
    elseif nutrients.phosphate isa SingleTracerNutrient
        return (; PO₄ = rO / phosphate_ratio(bgc.plankton, bgc))
    elseif nutrients.iron isa SingleTracerNutrient || nutrients.iron isa SimpleIron
        return (; Fe = rO / iron_ratio(bgc.plankton, bgc))
    elseif nutrients.silicate isa SingleTracerNutrient
        return (; Si = rO / silicon_ratio(bgc.plankton, bgc))
    else
        return NamedTuple()
    end
end

available_nutrients(nutrients) =
    [name for name in propertynames(nutrients) if !isnothing(getproperty(nutrients, name))]

group_element_tracers(::CarbonNitrogenDissolvedParticulate{FT}, bgc, ::Val{:nitrogen}) where FT =
    (; DON = one(FT), sPON = one(FT), bPON = one(FT))

group_element_tracers(::CarbonNitrogenDissolvedParticulate{FT, <:ImplicitSinking}, bgc, ::Val{:nitrogen}) where FT =
    (; DON = one(FT))

function group_element_tracers(::CarbonNitrogenDissolvedParticulate, bgc::NPD, ::Val{:phosphate})
    R_PN = phosphate_ratio(bgc.plankton, bgc) /
          nitrogen_ratio(bgc.plankton, bgc)

    return (; DON = R_PN, sPON = R_PN, bPON = R_PN)
end

function group_element_tracers(::CarbonNitrogenDissolvedParticulate{<:Any, <:ImplicitSinking}, bgc::NPD, ::Val{:phosphate})
    R_PN = phosphate_ratio(bgc.plankton, bgc) /
          nitrogen_ratio(bgc.plankton, bgc)

    return (; DON = R_PN)
end

function group_element_tracers(::CarbonNitrogenDissolvedParticulate, bgc::NPD, ::Val{:iron})
    R_FeN = iron_ratio(bgc.plankton, bgc) /
            nitrogen_ratio(bgc.plankton, bgc)

    return (; DON = R_FeN, sPON = R_FeN, bPON = R_FeN)
end

function group_element_tracers(::CarbonNitrogenDissolvedParticulate{<:Any, <:ImplicitSinking}, bgc::NPD, ::Val{:iron})
    R_FeN = iron_ratio(bgc.plankton, bgc) /
            nitrogen_ratio(bgc.plankton, bgc)

    return (; DON = R_FeN)
end

function group_element_tracers(::CarbonNitrogenDissolvedParticulate{FT}, bgc, ::Val{:carbon}) where FT
    particulate_factor = organic_carbon_calcium_carbonate_factor(bgc)

    return (; DOC = one(FT), sPOC = particulate_factor, bPOC = particulate_factor)
end

function group_element_tracers(::CarbonNitrogenDissolvedParticulate{FT, <:ImplicitSinking}, bgc, ::Val{:carbon}) where FT
    return (; DOC = one(FT))
end

function group_element_tracers(::CarbonNitrogenDissolvedParticulate, bgc::NPD, ::Val{:oxygen})
    rO = - bgc.oxygen.production_oxygen_carbon_ratio

    return (; DOC = rO, sPOC = rO, bPOC = rO)
end

function group_element_tracers(::CarbonNitrogenDissolvedParticulate{<:Any, <:ImplicitSinking}, bgc::NPD, ::Val{:oxygen})
    rO = - bgc.oxygen.production_oxygen_carbon_ratio

    return (; DOC = rO)
end

# with implicit sinking the particulate classes are not tracers
detritus_tracers(detritus, group) = group[filter(in(required_biogeochemical_tracers(detritus)), keys(group))]

group_element_tracers(detritus::MultiElementRefractoryDissolvedParticulate, bgc::NPD{FT}, ::Val{:carbon}) where FT =
    detritus_tracers(detritus, (DOC = one(FT), rDOC = one(FT), POC = organic_carbon_calcium_carbonate_factor(bgc)))

group_element_tracers(detritus::MultiElementRefractoryDissolvedParticulate, bgc::NPD{FT}, ::Val{:nitrogen}) where FT =
    detritus_tracers(detritus, (DON = one(FT), rDON = one(FT), POC = nitrogen_ratio(bgc.plankton, bgc) / carbon_ratio(bgc.plankton, bgc)))

group_element_tracers(detritus::MultiElementRefractoryDissolvedParticulate, bgc::NPD{FT}, ::Val{:phosphate}) where FT =
    detritus_tracers(detritus, (DOP = one(FT), rDOP = one(FT), POP = one(FT)))

group_element_tracers(detritus::MultiElementRefractoryDissolvedParticulate, bgc::NPD{FT}, ::Val{:silicate}) where FT =
    detritus_tracers(detritus, (; PSi = one(FT)))

function group_element_tracers(detritus::MultiElementRefractoryDissolvedParticulate, bgc, ::Val{:oxygen})
    rO = - bgc.oxygen.production_oxygen_carbon_ratio

    return detritus_tracers(detritus, (DOC = rO, rDOC = rO, POC = rO))
end

group_element_tracers(detritus::MultiElementRefractoryDissolvedParticulate, bgc, ::Val{:iron}) =
    detritus_tracers(detritus, (; POC = iron_ratio(bgc.plankton, bgc) / carbon_ratio(bgc.plankton, bgc)))

# the tracers of a `ManyPhytoZoo` which hold an element: those of each autotroph in `autotroph_ratios`, keyed
# by (C, Chl, P, Fe, Si, CaCO₃), and the carbon of each zooplankton
function member_element_tracers(p::ManyPhytoZoo, autotroph_ratios, zooplankton_ratio)
    autotroph_tracers = map(values(p.autotrophs)) do a
        names = filter(name -> !isnothing(a.tracers[name]), keys(autotroph_ratios))
        NamedTuple{map(name -> PlanktonModels.tracer_name(a.tracers[name]), names)}(values(autotroph_ratios[names]))
    end

    zooplankton_tracers = map(z -> (; PlanktonModels.tracer_name(z.tracers.C) => zooplankton_ratio), values(p.zooplankton))

    return merge(NamedTuple(), autotroph_tracers..., zooplankton_tracers...)
end

group_element_tracers(p::ManyPhytoZoo{FT}, bgc, ::Val{:carbon}) where FT =
    member_element_tracers(p, (C = one(FT), CaCO₃ = one(FT)), one(FT))

group_element_tracers(p::ManyPhytoZoo, bgc, ::Val{:nitrogen}) =
    member_element_tracers(p, (; C = p.nitrogen_ratio), p.nitrogen_ratio)

group_element_tracers(p::ManyPhytoZoo{FT}, bgc, ::Val{:phosphate}) where FT =
    member_element_tracers(p, (; P = one(FT)), p.zooplankton_phosphorus_ratio)

group_element_tracers(p::ManyPhytoZoo{FT}, bgc, ::Val{:iron}) where FT =
    member_element_tracers(p, (; Fe = one(FT)), p.zooplankton_iron_ratio)

group_element_tracers(p::ManyPhytoZoo{FT}, bgc, ::Val{:silicate}) where FT =
    member_element_tracers(p, (; Si = one(FT)), zero(FT))

group_element_tracers(p::ManyPhytoZoo, bgc, ::Val{:oxygen}) =
    member_element_tracers(p, (; C = -bgc.oxygen.production_oxygen_carbon_ratio), -bgc.oxygen.production_oxygen_carbon_ratio)

# the tracers of a `PISCESPlankton` which hold an element: those of each phytoplankton in `phytoplankton_ratios`, keyed
# by (C, Chl, Fe, Si), and the carbon of each zooplankton at `zooplankton_ratio(z)`
function member_element_tracers(p::PISCESPlankton, phytoplankton_ratios, zooplankton_ratio)
    phytoplankton_tracers = map(values(p.phytoplankton)) do a
        names = filter(name -> !isnothing(a.tracers[name]), keys(phytoplankton_ratios))
        NamedTuple{map(name -> PlanktonModels.tracer_name(a.tracers[name]), names)}(values(phytoplankton_ratios[names]))
    end

    zooplankton_tracers = map(z -> (; PlanktonModels.tracer_name(z.tracers.C) => zooplankton_ratio(z)), values(p.zooplankton))

    return merge(NamedTuple(), phytoplankton_tracers..., zooplankton_tracers...)
end

group_element_tracers(p::PISCESPlankton{FT}, bgc, ::Val{:carbon}) where FT =
    member_element_tracers(p, (; C = one(FT)), z -> one(FT))

group_element_tracers(p::PISCESPlankton, bgc, ::Val{:nitrogen}) =
    member_element_tracers(p, (; C = p.nitrogen_ratio), z -> p.nitrogen_ratio)

group_element_tracers(p::PISCESPlankton, bgc, ::Val{:phosphate}) =
    member_element_tracers(p, (; C = p.phosphorus_ratio), z -> p.phosphorus_ratio)

group_element_tracers(p::PISCESPlankton{FT}, bgc, ::Val{:iron}) where FT =
    member_element_tracers(p, (; Fe = one(FT)), z -> z.iron_ratio)

group_element_tracers(p::PISCESPlankton{FT}, bgc, ::Val{:silicate}) where FT =
    member_element_tracers(p, (; Si = one(FT)), z -> zero(FT))

group_element_tracers(p::PISCESPlankton, bgc, ::Val{:oxygen}) =
    member_element_tracers(p, (; C = -bgc.oxygen.production_oxygen_carbon_ratio), z -> -bgc.oxygen.production_oxygen_carbon_ratio)
