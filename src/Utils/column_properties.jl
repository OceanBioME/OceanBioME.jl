"""
    AbstractColumnProperty

A property of each water column, such as [`MixedLayerProperties`](@ref), [`EuphoticDepth`](@ref) or
[`DayLength`](@ref), which components of a [`NutrientsPlanktonDetritus`](@ref) model hold and read. Components may hold
the same one. Each component updates the properties it holds at the start of its own state update, and a property is
computed only the first time in each update of the model's state, so it is computed once however many components hold
it, and before the first of them is updated. A property held only inside a function of the user's (for example a
sinking speed) is not updated by the model unless the function's type has a method of
[`update_column_properties!`](@ref) which updates it.

A property has the field `computed_at`, a `Ref` holding the state update it was last computed for.
"""
abstract type AbstractColumnProperty end

# the number of updates of the state of a `NutrientsPlanktonDetritus` model so far
const state_updates = Ref(0)

begin_state_update!() = state_updates[] += 1

"""
    update_column_properties!(model, holder)

Compute the [`AbstractColumnProperty`](@ref)s which `holder` holds, unless already computed in this update of the
model's state.
"""
update_column_properties!(model, holder) = nothing
update_column_properties!(model, holders::Union{Tuple, NamedTuple}) = foreach(holder -> update_column_properties!(model, holder), holders)
update_column_properties!(model, sinking::ExplicitSinking) = update_column_properties!(model, sinking.varying_sinking_speeds)

function update_column_properties!(model, property::AbstractColumnProperty)
    property.computed_at[] == state_updates[] && return nothing

    update_biogeochemical_state!(model, property)
    property.computed_at[] = state_updates[]

    return nothing
end

# the tracers and auxiliary fields of the model and of its biogeochemistry
column_property_sources(model) =
    merge(model.tracers, model.auxiliary_fields, biogeochemical_auxiliary_fields(model.biogeochemistry))
