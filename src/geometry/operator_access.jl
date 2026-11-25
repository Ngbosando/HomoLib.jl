# geometry/operator_access.jl — Accès aux opérateurs élémentaires
# (extrait de assembler/Precompute_data.jl, sans modification)

# =============================================================================
# Access to element operators
# =============================================================================

Base.getindex(
    B_indexable::BIndexable,
    e::Int,
) = BAtElem(B_indexable.storage, e)

@inline function number_of_elements(
        B_indexable::BIndexable)

    size(
        B_indexable.storage.consistent_mass_template,
        3,
    )
end

Base.size(
    B_indexable::BIndexable,
) = (
    number_of_elements(B_indexable),
)

function Base.size(
        B_indexable::BIndexable,
        dimension::Integer)

    dimension >= 1 ||
        throw(ArgumentError("dimension must be positive"))

    dimension == 1 ?
        number_of_elements(B_indexable) :
        1
end

Base.length(
    B_indexable::BIndexable,
) = number_of_elements(B_indexable)

Base.ndims(
    ::Type{<:BIndexable},
) = 1

Base.axes(
    B_indexable::BIndexable,
) = (
    Base.OneTo(number_of_elements(B_indexable)),
)

Base.firstindex(
    ::BIndexable,
) = 1

Base.lastindex(
    B_indexable::BIndexable,
) = number_of_elements(B_indexable)

Base.IteratorSize(
    ::Type{<:BIndexable},
) = Base.HasLength()

Base.iterate(
        B_indexable::BIndexable,
        state=1,
) =
    state > length(B_indexable) ?
    nothing :
    (
        B_indexable[state],
        state + 1,
    )

voigt_gradient_operator(B::BAtElem) =
    B.storage.voigt_gradient_operator === nothing ?
    nothing :
    view(
        B.storage.voigt_gradient_operator,
        :,
        :,
        :,
        B.e,
    )

vector_gradient_operator(B::BAtElem) =
    B.storage.vector_gradient_operator === nothing ?
    nothing :
    view(
        B.storage.vector_gradient_operator,
        :,
        :,
        :,
        B.e,
    )

scalar_interpolation_operator(B::BAtElem) =
    B.storage.scalar_interpolation_operator === nothing ?
    nothing :
    view(
        B.storage.scalar_interpolation_operator,
        :,
        :,
        :,
        B.e,
    )

beam_strain_operator(B::BAtElem) =
    B.storage.beam_strain_operator === nothing ?
    nothing :
    view(
        B.storage.beam_strain_operator,
        :,
        :,
        :,
        B.e,
    )

beam_interpolation_operator(B::BAtElem) =
    B.storage.beam_interpolation_operator === nothing ?
    nothing :
    view(
        B.storage.beam_interpolation_operator,
        :,
        :,
        :,
        B.e,
    )

local_frame_data(B::BAtElem) =
    B.storage.local_frame_data === nothing ?
    nothing :
    view(
        B.storage.local_frame_data,
        :,
        :,
        :,
        B.e,
    )

mass_template(B::BAtElem) =
    B.storage.consistent_mass_template === nothing ?
    nothing :
    view(
        B.storage.consistent_mass_template,
        :,
        :,
        B.e,
    )

Base.propertynames(::BAtElem) = (
    :voigt_gradient_operator,
    :vector_gradient_operator,
    :scalar_interpolation_operator,
    :beam_strain_operator,
    :beam_interpolation_operator,
    :local_frame_data,
    :mass_template,
)

function Base.getproperty(
        B::BAtElem,
        name::Symbol)

    if name === :voigt_gradient_operator
        return voigt_gradient_operator(B)
    elseif name === :vector_gradient_operator
        return vector_gradient_operator(B)
    elseif name === :scalar_interpolation_operator
        return scalar_interpolation_operator(B)
    elseif name === :beam_strain_operator
        return beam_strain_operator(B)
    elseif name === :beam_interpolation_operator
        return beam_interpolation_operator(B)
    elseif name === :local_frame_data
        return local_frame_data(B)
    elseif name === :mass_template
        return mass_template(B)
    end

    getfield(B, name)
end
