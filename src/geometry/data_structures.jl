# geometry/data_structures.jl — Structures de données géométriques et dimensions des éléments
# (extrait de assembler/Precompute_data.jl, sans modification)

# =============================================================================
# Data structures
# =============================================================================

"""
Shape-function data evaluated at the integration points.

`ED` is the reference/topological dimension of the element:
- line: 1;
- surface element: 2;
- volume element: 3.

It is deliberately independent of the spatial dimension of the nodal
coordinates. A line element can therefore be embedded in three-dimensional
space.
"""
struct FiniteElementShapeData{NN,NGP,ED,T<:AbstractFloat}
    N::Vector{SVector{NN,T}}
    ∇N_ξ::Vector{SVector{NN,T}}
    ∇N_η::Vector{SVector{NN,T}}
    ∇N_ζ::Vector{SVector{NN,T}}
    weights::SVector{NGP,T}
end

const SHAPE_DATA_CACHE = Dict{
    Tuple{Symbol,Int,Int,DataType,Int},
    FiniteElementShapeData{NN,NGP,ED,Float64} where {NN,NGP,ED},
}()

"""
Container returned by `precompute_geometric_data`.

- `shape_function_data`: reference-element interpolation data;
- `jacobian_transformation_data`: geometric mapping data;
- `differential_operator_matrices`: continuum, scalar and beam operators.
"""
struct GeometricData{SD<:FiniteElementShapeData,JD,BD}
    shape_function_data::SD
    jacobian_transformation_data::JD
    differential_operator_matrices::BD
end

"""
Storage for all precomputed differential and interpolation operators.

The continuum fields retain their existing layout. The beam fields are added
without changing the continuum conventions.

Array layouts:

- `voigt_gradient_operator`:
  `(nstrain × spatial_dim*NN × NGP × Ne)`;

- `vector_gradient_operator`:
  `(nrows × NN × NGP × Ne)`;

- `scalar_interpolation_operator`:
  `(1 × nscalar_nodes × NGP × Ne)`;

- `beam_strain_operator`:
  `(6 × 6*NN × NGP × Ne)`;

- `beam_interpolation_operator`:
  `(6 × 6*NN × NGP × Ne)`;

- `local_frame_data`:
  `(3 × 3 × NGP × Ne)`, with columns `(e₁,e₂,e₃)`;

- `consistent_mass_template`:
  `(NN × NN × Ne)`.
"""
struct DifferentialOperatorStorage{T}
    voigt_gradient_operator::
        Union{Nothing,Array{T,4}}

    vector_gradient_operator::
        Union{Nothing,Array{T,4}}

    scalar_interpolation_operator::
        Union{Nothing,Array{T,4}}

    beam_strain_operator::
        Union{Nothing,Array{T,4}}

    beam_interpolation_operator::
        Union{Nothing,Array{T,4}}

    local_frame_data::
        Union{Nothing,Array{T,4}}

    consistent_mass_template::
        Union{Nothing,Array{T,3}}
end

"Element-indexable handle: `B[e]` returns the operators of element `e`."
struct BIndexable{S}
    storage::S
end

struct BAtElem{S}
    storage::S
    e::Int
end

struct BFieldAtElem{A}
    A::A
    e::Int
end


# =============================================================================
# Element dimensions
# =============================================================================

"""
    element_reference_dimension(element_type)

Return the topological/reference dimension associated with an element symbol.

The function is based on element families rather than individual polynomial
orders, so it remains valid for `Lin2`, `Lin3`, ..., `Tri3`, `Tri6`, etc.
"""
function element_reference_dimension(element_type::Symbol)
    name = lowercase(String(element_type))

    if startswith(name, "lin")
        return 1
    elseif startswith(name, "tri") ||
           startswith(name, "quad")
        return 2
    elseif startswith(name, "tet") ||
           startswith(name, "hex") ||
           startswith(name, "pyr") ||
           startswith(name, "pri") ||
           startswith(name, "wedge")
        return 3
    end

    error(
        "Unable to infer the reference dimension of element type " *
        "`$element_type`. Extend `element_reference_dimension` for this family.",
    )
end


