# =============================================
# Precompute_data.jl
# =============================================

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


# =============================================================================
# Main precomputation entry point
# =============================================================================

"""
    precompute_geometric_data(
        element_type,
        int_order,
        spatial_dim,
        connectivity,
        nodes,
        material;
        beam_orientation=nothing,
    )

Precompute shape data, geometric mappings and differential operators.

`spatial_dim` is the dimension of the nodal coordinates. The reference
dimension is inferred from `element_type`.

For a spatial beam:

```julia
precompute_geometric_data(
    :Lin2,
    2,
    3,
    connectivity,
    nodes,
    beam_material;
    beam_orientation = [0.0, 0.0, 1.0],
)
```

The optional `beam_orientation` defines a reference direction for the local
second beam axis. It can be:

- `nothing`: automatic per-element reference direction;
- a length-three vector shared by all elements;
- an `Ne × 3` or `3 × Ne` matrix containing one vector per element;
- a callable `(element, qp, position, tangent) -> direction`.

The automatic orientation is deterministic, but an explicit orientation is
recommended when section orientation is mechanically meaningful.
"""
function precompute_geometric_data(
        element_type::Symbol,
        int_order::Int,
        spatial_dim::Int,
        connectivity::Matrix{Int},
        nodes::Matrix{Float64},
        material::AbstractMaterial;
        beam_orientation=nothing)

    spatial_dim >= 1 ||
        error("The spatial dimension must be positive.")

    size(nodes, 2) == spatial_dim ||
        error(
            "The node matrix has $(size(nodes,2)) coordinate columns, " *
            "but spatial_dim=$spatial_dim.",
        )

    any(_has_repeated_nodes,eachrow(connectivity)) &&
        throw(ArgumentError("Repeated node indices require normalization: use normalize_degenerate_mesh or assemble_degenerate_KMF before precomputation"))

    reference_dim = element_reference_dimension(element_type)

    fields = material.B_types
    if :beam_strain in fields
        reference_dim == 1 ||
            error("A beam formulation requires a line element.")
        spatial_dim == 3 ||
            error("BeamMaterial3D requires nodal coordinates in 3D.")
    end

    shape_function_data = compute_shape_function_data(
        element_type,
        int_order,
        reference_dim,
        size(connectivity, 2),
    )

    jacobian_transformation_data = compute_element_jacobian_data(
        connectivity,
        nodes,
        shape_function_data,
        Val(spatial_dim),
    )

    differential_operator_matrices = compute_differential_operator_matrices(
        material,
        shape_function_data,
        jacobian_transformation_data;
        element_type_sym=element_type,
        int_order=int_order,
        connectivity=connectivity,
        nodes=nodes,
        beam_orientation=beam_orientation,
    )

    GeometricData(
        shape_function_data,
        jacobian_transformation_data,
        differential_operator_matrices,
    )
end


# =============================================================================
# Shape-function computation
# =============================================================================

"""
    compute_shape_function_data(
        element_type,
        int_order,
        reference_dim,
        n_nodes,
    )

Evaluate and cache the shape functions and reference derivatives.
"""
function compute_shape_function_data(
        element_type_sym::Symbol,
        int_order::Int,
        reference_dim::Int,
        n_nodes::Int)

    key = (
        element_type_sym,
        int_order,
        reference_dim,
        Float64,
        n_nodes,
    )

    get!(SHAPE_DATA_CACHE, key) do
        gauss_pts, gauss_w =
            integration_rule(
                element_type_sym,
                int_order,
                Val(reference_dim),
            )

        nqp = length(gauss_w)

        N_all =
            Vector{SVector{n_nodes,Float64}}(undef, nqp)

        dN_dξ_all =
            Vector{SVector{n_nodes,Float64}}(undef, nqp)

        dN_dη_all =
            Vector{SVector{n_nodes,Float64}}(
                undef,
                reference_dim >= 2 ? nqp : 0,
            )

        dN_dζ_all =
            Vector{SVector{n_nodes,Float64}}(
                undef,
                reference_dim == 3 ? nqp : 0,
            )

        @inbounds for q in 1:nqp
            ξηζ = gauss_pts[q]

            N, dN_dξ, dN_dη, dN_dζ =
                shape_functions(element_type_sym, ξηζ...)

            N_all[q] = N
            dN_dξ_all[q] = dN_dξ

            if reference_dim >= 2
                dN_dη_all[q] = dN_dη
            end

            if reference_dim == 3
                dN_dζ_all[q] = dN_dζ
            end
        end

        FiniteElementShapeData{
            n_nodes,
            nqp,
            reference_dim,
            Float64,
        }(
            N_all,
            dN_dξ_all,
            dN_dη_all,
            dN_dζ_all,
            SVector{nqp,Float64}(gauss_w),
        )
    end
end


# =============================================================================
# Element Jacobian computation
# =============================================================================

"""
Geometric mapping data for every quadrature point and element.

Each tuple contains:

1. the positive line/surface/volume measure;
2. the inverse mapping `∂ξ/∂x`, size `ED × SD`;
3. the Jacobian `∂x/∂ξ`, size `SD × ED`.

For embedded elements, the inverse mapping is the metric pseudo-inverse

```text
(JᵀJ)⁻¹Jᵀ.
```
"""
function compute_element_jacobian_data(
        connectivity::Matrix{Int},
        nodes::Matrix{T},
        shp::FiniteElementShapeData{NN,NGP,ED,T},
        ::Val{SD}) where {NN,NGP,ED,T<:AbstractFloat,SD}

    Ne = size(connectivity, 1)

    TupleType = Tuple{
        T,
        SMatrix{ED,SD,T,ED*SD},
        SMatrix{SD,ED,T,SD*ED},
    }

    out = Matrix{TupleType}(undef, NGP, Ne)
    coords = MMatrix{NN,SD,T}(undef)

    @inbounds for e in 1:Ne
        out_e = view(out, :, e)

        compute_jacobian_at_gauss_points!(
            out_e,
            coords,
            view(connectivity, e, :),
            nodes,
            shp,
            Val(SD),
            Val(ED),
        )
    end

    out
end

function compute_jacobian_at_gauss_points!(
        out_for_elem,
        coords::MMatrix{NN,SD,T},
        elem_conn::AbstractVector{Int},
        nodes::Matrix{T},
        shp::FiniteElementShapeData{NN,NGP,ED,T},
        ::Val{SD},
        ::Val{EDkw}) where {
            NN,
            NGP,
            SD,
            ED,
            T<:AbstractFloat,
            EDkw,
        }

    @inbounds for i in 1:NN, j in 1:SD
        coords[i, j] = nodes[elem_conn[i], j]
    end

    coords_static = SMatrix(coords)

    @inbounds for qp in 1:NGP
        J = calculate_jacobian_at_gauss_point(
            coords_static,
            shp,
            qp,
            Val(SD),
            Val(EDkw),
        )

        measure, inverse_map =
            jacobian_measure_and_inverse(J, Val(SD), Val(EDkw))

        out_for_elem[qp] = (
            measure,
            inverse_map,
            J,
        )
    end

    nothing
end

"""
    jacobian_measure_and_inverse(J, Val(SD), Val(ED))

Return the integration measure and inverse geometric mapping.
"""
function jacobian_measure_and_inverse(
        J::SMatrix{SD,ED,T},
        ::Val{SD},
        ::Val{ED}) where {SD,ED,T<:AbstractFloat}

    if SD == ED
        determinant = det(J)
        measure = abs(determinant)

        isfinite(measure) && measure > zero(T) ||
            error("Degenerate or invalid element Jacobian.")

        inverse_map =
            SMatrix{ED,SD,T,ED*SD}(inv(J))

        return measure, inverse_map
    end

    metric = transpose(J) * J
    metric_det = det(metric)

    isfinite(metric_det) && metric_det > zero(T) ||
        error("Degenerate or invalid embedded-element Jacobian.")

    measure = sqrt(metric_det)

    inverse_map =
        SMatrix{ED,SD,T,ED*SD}(
            inv(metric) * transpose(J),
        )

    measure, inverse_map
end


# =============================================================================
# Reference gradients
# =============================================================================

function reference_gradients(
        shp::FiniteElementShapeData{NN,NGP,ED,T},
        qp::Int,
        ::Val{1}) where {NN,NGP,ED,T<:AbstractFloat}

    M = MMatrix{1,NN,T}(undef)
    @inbounds M[1, :] .= shp.∇N_ξ[qp]

    SMatrix{1,NN,T}(M)
end

function reference_gradients(
        shp::FiniteElementShapeData{NN,NGP,ED,T},
        qp::Int,
        ::Val{2}) where {NN,NGP,ED,T<:AbstractFloat}

    M = MMatrix{2,NN,T}(undef)

    @inbounds begin
        M[1, :] .= shp.∇N_ξ[qp]
        M[2, :] .= shp.∇N_η[qp]
    end

    SMatrix{2,NN,T}(M)
end

function reference_gradients(
        shp::FiniteElementShapeData{NN,NGP,ED,T},
        qp::Int,
        ::Val{3}) where {NN,NGP,ED,T<:AbstractFloat}

    M = MMatrix{3,NN,T}(undef)

    @inbounds begin
        M[1, :] .= shp.∇N_ξ[qp]
        M[2, :] .= shp.∇N_η[qp]
        M[3, :] .= shp.∇N_ζ[qp]
    end

    SMatrix{3,NN,T}(M)
end

"""
    calculate_jacobian_at_gauss_point(...)

Compute `J = ∂x/∂ξ = Xᵀ ∇N_refᵀ`.
"""
function calculate_jacobian_at_gauss_point(
        coords::SMatrix{NN,SD,T},
        shp::FiniteElementShapeData{NN,NGP,ED,T},
        qp::Int,
        ::Val{SD},
        ::Val{EDkw}) where {
            NN,
            NGP,
            SD,
            ED,
            T<:AbstractFloat,
            EDkw,
        }

    ∇N_ref = reference_gradients(
        shp,
        qp,
        Val(EDkw),
    )

    SMatrix{SD,ED,T}(transpose(coords) * transpose(∇N_ref))
end


# =============================================================================
# Pressure element support for mixed formulations
# =============================================================================

"""
    pressure_element_nnodes(shp_data, Val(D))

Number of pressure nodes for mixed interpolation.
"""
function pressure_element_nnodes(
        shp_data::FiniteElementShapeData{NN,NGP,ED,T},
        ::Val{Dv}) where {NN,NGP,ED,T,Dv}

    if Dv == 2
        if NN == 6
            return 3
        elseif NN == 3
            return 3
        elseif NN == 10
            return 6
        elseif NN == 9
            return 4
        elseif NN == 4
            return 4
        elseif NN == 8
            return 4
        else
            return NN
        end
    elseif Dv == 3
        if NN == 10
            return 4
        elseif NN == 4
            return 4
        elseif NN == 27
            return 8
        elseif NN == 8
            return 8
        else
            return NN
        end
    end

    NN
end

"""
    pressure_nodes_indices(NN, D)

Indices, in the element connectivity, of nodes that carry pressure DOFs.
"""
function pressure_nodes_indices(NN::Int, D::Int)
    if D == 2
        if NN == 6
            return collect(1:3)
        elseif NN == 10
            return collect(1:6)
        elseif NN == 9
            return collect(1:4)
        elseif NN == 8
            return collect(1:4)
        else
            return collect(1:NN)
        end
    elseif D == 3
        if NN == 10
            return collect(1:4)
        elseif NN == 27
            return collect(1:8)
        else
            return collect(1:NN)
        end
    end

    collect(1:NN)
end

"""
    pressure_element_symbol(NN, D)

Element symbol used for the pressure interpolation.
"""
function pressure_element_symbol(NN::Int, D::Int)
    if D == 2
        if NN == 6 || NN == 3
            return :Tri3
        elseif NN == 10
            return :Tri6
        elseif NN == 9 || NN == 8 || NN == 4
            return :Quad4
        else
            return :Tri3
        end
    elseif D == 3
        if NN == 10 || NN == 4
            return :Tet4
        elseif NN == 27 || NN == 8
            return :Hex8
        else
            return :Tet4
        end
    end

    :Lin2
end

"""
    fill_pressure_shape_functions!(Bs, shp_data, Val(D))

Fill the scalar pressure interpolation at every quadrature point.
"""
function fill_pressure_shape_functions!(
        Bs::Array{T,4},
        shp_data::FiniteElementShapeData{NN,NGP,ED,T},
        ::Val{Dv}) where {NN,NGP,ED,T,Dv}

    n_p = size(Bs, 2)
    n_elem = size(Bs, 4)
    p_sym = pressure_element_symbol(NN, Dv)

    ref_coords = reference_node_coords(NN, Val(Dv))
    Np_at_gp = Matrix{T}(undef, NGP, n_p)

    for qp in 1:NGP
        N_vel = shp_data.N[qp]

        if Dv == 2
            ξ = zero(T)
            η = zero(T)

            @inbounds for i in 1:NN
                ξ += N_vel[i] * ref_coords[i, 1]
                η += N_vel[i] * ref_coords[i, 2]
            end

            Np_vals, =
                shape_functions(p_sym, ξ, η)
        else
            ξ = zero(T)
            η = zero(T)
            ζ = zero(T)

            @inbounds for i in 1:NN
                ξ += N_vel[i] * ref_coords[i, 1]
                η += N_vel[i] * ref_coords[i, 2]
                ζ += N_vel[i] * ref_coords[i, 3]
            end

            Np_vals, =
                shape_functions(p_sym, ξ, η, ζ)
        end

        @inbounds for j in 1:n_p
            Np_at_gp[qp, j] = Np_vals[j]
        end
    end

    @inbounds for e in 1:n_elem, qp in 1:NGP, j in 1:n_p
        Bs[1, j, qp, e] = Np_at_gp[qp, j]
    end

    nothing
end


# =============================================================================
# Reference-node coordinates for mixed interpolation
# =============================================================================

function reference_node_coords(NN::Int, ::Val{2})
    if NN == 3
        return SMatrix{3,2,Float64}(
            0, 1, 0,
            0, 0, 1,
        )
    elseif NN == 6
        return SMatrix{6,2,Float64}(
            0, 1, 0, 0.5, 0.5, 0,
            0, 0, 1, 0, 0.5, 0.5,
        )
    elseif NN == 10
        return SMatrix{10,2,Float64}(
            0, 1, 0, 1/3, 2/3, 2/3, 1/3, 0, 0, 1/3,
            0, 0, 1, 0, 0, 1/3, 2/3, 2/3, 1/3, 1/3,
        )
    elseif NN == 4
        return SMatrix{4,2,Float64}(
            -1, 1, 1, -1,
            -1, -1, 1, 1,
        )
    elseif NN == 8
        return SMatrix{8,2,Float64}(
            -1, 1, 1, -1, 0, 1, 0, -1,
            -1, -1, 1, 1, -1, 0, 1, 0,
        )
    elseif NN == 9
        return SMatrix{9,2,Float64}(
            -1, 1, 1, -1, 0, 1, 0, -1, 0,
            -1, -1, 1, 1, -1, 0, 1, 0, 0,
        )
    end

    error("Unsupported NN=$NN for 2D reference coordinates.")
end

function reference_node_coords(NN::Int, ::Val{3})
    if NN == 4
        return SMatrix{4,3,Float64}(
            0, 1, 0, 0,
            0, 0, 1, 0,
            0, 0, 0, 1,
        )
    elseif NN == 10
        return SMatrix{10,3,Float64}(
            0, 1, 0, 0, 0.5, 0.5, 0, 0.5, 0, 0.5,
            0, 0, 1, 0, 0, 0.5, 0.5, 0, 0.5, 0.5,
            0, 0, 0, 1, 0, 0, 0, 0.5, 0.5, 0.5,
        )
    elseif NN == 8
        return SMatrix{8,3,Float64}(
            -1, 1, 1, -1, -1, 1, 1, -1,
            -1, -1, 1, 1, -1, -1, 1, 1,
            -1, -1, -1, -1, 1, 1, 1, 1,
        )
    end

    error("Unsupported NN=$NN for 3D reference coordinates.")
end


# =============================================================================
# Differential-operator allocation and precomputation
# =============================================================================

"""
    compute_differential_operator_matrices(...)

Allocate and fill all operators required by `material.B_types`.
"""
function compute_differential_operator_matrices(
        material::AbstractMaterial,
        shp_data::FiniteElementShapeData{NN,NGP,ED,T},
        jac_all;
        element_type_sym::Symbol=:unknown,
        int_order::Int=0,
        connectivity=nothing,
        nodes=nothing,
        beam_orientation=nothing) where {NN,NGP,ED,T}

    n_elem = size(jac_all, 2)
    spatial_dim = size(jac_all[1, 1][3], 1)

    fields = material.B_types

    COMPUTE_STRAIN =
        (:strain in fields) ||
        (:velocity_gradient in fields)

    COMPUTE_GRADIENT =
        (:temperature_gradient in fields) ||
        (:electric_field in fields)

    COMPUTE_PRESSURE =
        :pressure in fields

    COMPUTE_BEAM =
        :beam_strain in fields

    if COMPUTE_STRAIN && spatial_dim != ED
        error(
            "Embedded continuum strain is not defined by the current " *
            "continuum operator. Use a dedicated line, membrane, shell or beam " *
            "formulation.",
        )
    end

    continuum_dofs = spatial_dim * NN

    rowsV =
        COMPUTE_STRAIN ?
        rows_voigt(spatial_dim, material.symmetry) :
        0

    rowsG =
        COMPUTE_GRADIENT ?
        vec_rows(spatial_dim, material.symmetry) :
        0

    Bv =
        COMPUTE_STRAIN ?
        zeros(T, rowsV, continuum_dofs, NGP, n_elem) :
        nothing

    Bx =
        COMPUTE_GRADIENT ?
        zeros(T, rowsG, NN, NGP, n_elem) :
        nothing

    Bs = if COMPUTE_PRESSURE
        n_p_nodes =
            pressure_element_nnodes(
                shp_data,
                Val(spatial_dim),
            )

        zeros(T, 1, n_p_nodes, NGP, n_elem)
    else
        nothing
    end

    Bb = if COMPUTE_BEAM
        ED == 1 ||
            error("Beam operators require a line reference element.")

        spatial_dim == 3 ||
            error("The current BeamMaterial3D operator requires 3D coordinates.")

        get_dofs_per_node(material) == 6 ||
            error("The spatial beam operator requires six DOFs per node.")

        zeros(T, 6, 6 * NN, NGP, n_elem)
    else
        nothing
    end

    Hb =
        COMPUTE_BEAM ?
        zeros(T, 6, 6 * NN, NGP, n_elem) :
        nothing

    frames =
        COMPUTE_BEAM ?
        zeros(T, 3, 3, NGP, n_elem) :
        nothing

    NNT = zeros(T, NN, NN, n_elem)

    storage = DifferentialOperatorStorage{T}(
        Bv,
        Bx,
        Bs,
        Bb,
        Hb,
        frames,
        NNT,
    )

    if COMPUTE_PRESSURE && Bs !== nothing
        fill_pressure_shape_functions!(
            Bs,
            shp_data,
            Val(spatial_dim),
        )
    end

    if COMPUTE_STRAIN || COMPUTE_GRADIENT
        fill_B_matrices!(
            storage,
            jac_all,
            shp_data,
            material,
            Val(spatial_dim),
        )
    end

    if COMPUTE_BEAM
        connectivity === nothing &&
            error("Beam precomputation requires element connectivity.")

        nodes === nothing &&
            error("Beam precomputation requires nodal coordinates.")

        fill_beam_operator_matrices!(
            storage,
            jac_all,
            shp_data,
            connectivity,
            nodes;
            beam_orientation=beam_orientation,
        )
    end

    fill_mass_template!(
        NNT,
        shp_data,
        jac_all,
    )

    BIndexable(storage)
end


# =============================================================================
# Continuum and scalar operators
# =============================================================================

function fill_B_matrices!(
        storage::DifferentialOperatorStorage{T},
        jac_all::AbstractMatrix{<:Tuple},
        shp_data::FiniteElementShapeData{NN,NGP,ED,T},
        material::AbstractMaterial,
        ::Val{SD}) where {NN,NGP,ED,T,SD}

    n_elem = size(jac_all, 2)

    COMPUTE_STRAIN =
        storage.voigt_gradient_operator !== nothing

    COMPUTE_GRADIENT =
        storage.vector_gradient_operator !== nothing

    scratch_phys = [
        MMatrix{SD,NN,T}(undef)
        for _ in 1:Threads.maxthreadid()
    ]

    scratch_ref = [
        MMatrix{ED,NN,T}(undef)
        for _ in 1:Threads.maxthreadid()
    ]

    Threads.@threads for e in 1:n_elem
        tid = Threads.threadid()
        ∇N_phys = scratch_phys[tid]
        ∇N_ref = scratch_ref[tid]

        for qp in 1:NGP
            inverse_map = jac_all[qp, e][2]

            compute_physical_gradients!(
                ∇N_phys,
                ∇N_ref,
                shp_data,
                qp,
                inverse_map,
                Val(SD),
                Val(ED),
            )

            if COMPUTE_STRAIN
                Bstrain = view(
                    storage.voigt_gradient_operator,
                    :,
                    :,
                    qp,
                    e,
                )

                fill_strain_B!(
                    Bstrain,
                    ∇N_phys,
                    material.symmetry,
                    Val(SD),
                )
            end

            if COMPUTE_GRADIENT
                Bgradient = view(
                    storage.vector_gradient_operator,
                    :,
                    :,
                    qp,
                    e,
                )

                fill_gradient_B!(
                    Bgradient,
                    ∇N_phys,
                    Val(SD),
                )
            end
        end
    end

    nothing
end

function fill_mass_template!(
        NNT::Array{T,3},
        shp_data::FiniteElementShapeData{NN,NGP,ED,T},
        jac_all::AbstractMatrix{<:Tuple}) where {NN,NGP,ED,T}

    n_elem = size(jac_all, 2)
    fill!(NNT, zero(T))

    @inbounds for e in 1:n_elem
        for qp in 1:NGP
            dΩ =
                abs(jac_all[qp, e][1]) *
                shp_data.weights[qp]

            N = shp_data.N[qp]

            for j in 1:NN
                Nj_dΩ = N[j] * dΩ

                @simd for i in 1:NN
                    NNT[i, j, e] += N[i] * Nj_dΩ
                end
            end
        end
    end

    nothing
end


# =============================================================================
# Physical-gradient computation
# =============================================================================

"""
    compute_physical_gradients!(...)

Compute

```text
∇ₓN = (∂ξ/∂x)ᵀ ∇ξN
```

for square and embedded mappings.
"""
function compute_physical_gradients!(
        ∇N_phys::MMatrix{SD,NN,T},
        ∇N_ref::MMatrix{ED,NN,T},
        shp_data::FiniteElementShapeData{NN,NGP,ED,T},
        qp::Int,
        inverse_map::SMatrix{ED,SD,T},
        ::Val{SD},
        ::Val{ED}) where {NN,NGP,SD,ED,T}

    if ED == 1
        @inbounds ∇N_ref[1, :] .= shp_data.∇N_ξ[qp]
    elseif ED == 2
        @inbounds begin
            ∇N_ref[1, :] .= shp_data.∇N_ξ[qp]
            ∇N_ref[2, :] .= shp_data.∇N_η[qp]
        end
    elseif ED == 3
        @inbounds begin
            ∇N_ref[1, :] .= shp_data.∇N_ξ[qp]
            ∇N_ref[2, :] .= shp_data.∇N_η[qp]
            ∇N_ref[3, :] .= shp_data.∇N_ζ[qp]
        end
    else
        error("Unsupported reference dimension ED=$ED.")
    end

    mul_transpose_left!(
        ∇N_phys,
        inverse_map,
        ∇N_ref,
    )

    nothing
end

"""
Compute `Y = Aᵀ X` for small static matrices.
"""
function mul_transpose_left!(
        Y::AbstractMatrix{T},
        A::SMatrix{ED,SD,T},
        X::AbstractMatrix{T}) where {ED,SD,T}

    @inbounds for i in 1:SD
        for j in axes(X, 2)
            value = zero(T)

            @simd for k in 1:ED
                value += A[k, i] * X[k, j]
            end

            Y[i, j] = value
        end
    end

    Y
end


# =============================================================================
# Scalar-gradient operator
# =============================================================================

function fill_gradient_B!(
        B_storage::AbstractMatrix{T},
        ∇N_phys::MMatrix{SD,NN,T},
        ::Val{SD}) where {T,SD,NN}

    fill!(B_storage, zero(T))

    nrows = min(size(B_storage, 1), SD)

    @inbounds for row in 1:nrows
        @simd for i in 1:NN
            B_storage[row, i] = ∇N_phys[row, i]
        end
    end

    nothing
end


# =============================================================================
# Continuum strain operators
# =============================================================================

function fill_strain_B!(
        B_storage::AbstractMatrix{T},
        ∇N_phys::MMatrix{1,NN,T},
        symmetry::Symbol,
        ::Val{1}) where {T,NN}

    fill!(B_storage, zero(T))
    @inbounds B_storage[1, :] .= ∇N_phys[1, :]

    nothing
end

function fill_strain_B!(
        B_storage::AbstractMatrix{T},
        ∇N_phys::MMatrix{2,NN,T},
        symmetry::Symbol,
        ::Val{2}) where {T,NN}

    fill!(B_storage, zero(T))

    @inbounds for i in 1:NN
        ix = 2i - 1
        iy = 2i

        B_storage[1, ix] = ∇N_phys[1, i]
        B_storage[2, iy] = ∇N_phys[2, i]

        B_storage[3, ix] = ∇N_phys[2, i]
        B_storage[3, iy] = ∇N_phys[1, i]
    end

    nothing
end

function fill_strain_B!(
        B_storage::AbstractMatrix{T},
        ∇N_phys::MMatrix{3,NN,T},
        symmetry::Symbol,
        ::Val{3}) where {T,NN}

    fill!(B_storage, zero(T))

    @inbounds for i in 1:NN
        ix = 3i - 2
        iy = 3i - 1
        iz = 3i

        B_storage[1, ix] = ∇N_phys[1, i]
        B_storage[2, iy] = ∇N_phys[2, i]
        B_storage[3, iz] = ∇N_phys[3, i]

        B_storage[4, iy] = ∇N_phys[3, i]
        B_storage[4, iz] = ∇N_phys[2, i]

        B_storage[5, ix] = ∇N_phys[3, i]
        B_storage[5, iz] = ∇N_phys[1, i]

        B_storage[6, ix] = ∇N_phys[2, i]
        B_storage[6, iy] = ∇N_phys[1, i]
    end

    nothing
end


# =============================================================================
# Spatial beam operators
# =============================================================================

const BEAM_E1_CROSS = @SMatrix [
    0.0  0.0   0.0
    0.0  0.0  -1.0
    0.0  1.0   0.0
]

"""
    fill_beam_operator_matrices!(...)

Construct the linear spatial-beam operators in global nodal coordinates.

At a quadrature point, with local frame `R = [e₁ e₂ e₃]`, the linearized
generalized strains are

```text
γ = Rᵀ u′ + e₁ × (Rᵀ θ)
κ = Rᵀ θ′
```

with ordering

```text
(ε₁, γ₂, γ₃, κ₁, κ₂, κ₃).
```

The nodal DOF order is

```text
(ux, uy, uz, θx, θy, θz)
```

for every node. This form is valid for initially straight or curved line
geometry and exactly annihilates infinitesimal rigid-body motions represented
by the interpolation.
"""
function fill_beam_operator_matrices!(
        storage::DifferentialOperatorStorage{T},
        jac_all::AbstractMatrix{<:Tuple},
        shp_data::FiniteElementShapeData{NN,NGP,1,T},
        connectivity::Matrix{Int},
        nodes::Matrix{Float64};
        beam_orientation=nothing) where {NN,NGP,T}

    B_all = storage.beam_strain_operator
    H_all = storage.beam_interpolation_operator
    frame_all = storage.local_frame_data

    B_all === nothing &&
        error("Beam strain storage was not allocated.")

    H_all === nothing &&
        error("Beam interpolation storage was not allocated.")

    frame_all === nothing &&
        error("Beam frame storage was not allocated.")

    n_elem = size(connectivity, 1)

    @inbounds for e in 1:n_elem
        element_nodes = view(connectivity, e, :)
        element_coords = nodes[element_nodes, :]

        automatic_reference =
            automatic_beam_reference_direction(
                element_coords,
                jac_all,
                e,
            )

        for qp in 1:NGP
            measure = jac_all[qp, e][1]
            J = jac_all[qp, e][3]

            tangent =
                SVector{3,T}(
                    J[1, 1],
                    J[2, 1],
                    J[3, 1],
                ) / measure

            position =
                interpolate_line_position(
                    element_coords,
                    shp_data.N[qp],
                )

            reference_direction =
                resolve_beam_orientation(
                    beam_orientation,
                    automatic_reference,
                    e,
                    qp,
                    position,
                    tangent,
                    n_elem,
                )

            frame =
                orthonormal_beam_frame(
                    tangent,
                    reference_direction,
                )

            frame_all[:, :, qp, e] .= frame

            B = view(B_all, :, :, qp, e)
            H = view(H_all, :, :, qp, e)

            fill_beam_B_and_H!(
                B,
                H,
                shp_data.N[qp],
                shp_data.∇N_ξ[qp],
                measure,
                frame,
            )
        end
    end

    nothing
end

function interpolate_line_position(
        element_coords::AbstractMatrix{<:Real},
        N::SVector{NN,T}) where {NN,T}

    SVector{3,T}(
        sum(N[a] * element_coords[a, 1] for a in 1:NN),
        sum(N[a] * element_coords[a, 2] for a in 1:NN),
        sum(N[a] * element_coords[a, 3] for a in 1:NN),
    )
end

"""
Choose a deterministic, fixed reference direction for one element.

The direction is selected from the global basis vector least aligned with the
element chord. If the endpoint chord is zero, the tangent at the first
quadrature point is used.
"""
function automatic_beam_reference_direction(
        element_coords::AbstractMatrix{<:Real},
        jac_all,
        e::Int)

    chord = SVector{3,Float64}(
        element_coords[2, 1] - element_coords[1, 1],
        element_coords[2, 2] - element_coords[1, 2],
        element_coords[2, 3] - element_coords[1, 3],
    )

    direction = if norm(chord) > 0.0
        chord / norm(chord)
    else
        J = jac_all[1, e][3]
        tangent = SVector{3,Float64}(J[1, 1], J[2, 1], J[3, 1])
        tangent / norm(tangent)
    end

    least_aligned_global_axis(direction)
end

function least_aligned_global_axis(
        direction::SVector{3,T}) where {T}

    axes = (
        SVector{3,T}(one(T), zero(T), zero(T)),
        SVector{3,T}(zero(T), one(T), zero(T)),
        SVector{3,T}(zero(T), zero(T), one(T)),
    )

    alignments = (
        abs(dot(direction, axes[1])),
        abs(dot(direction, axes[2])),
        abs(dot(direction, axes[3])),
    )

    axes[argmin(alignments)]
end

"""
Resolve a beam reference direction from the supported orientation inputs.
"""
function resolve_beam_orientation(
        orientation,
        automatic_reference,
        e::Int,
        qp::Int,
        position,
        tangent,
        n_elem::Int)

    value = if orientation === nothing
        automatic_reference
    elseif orientation isa Function
        orientation(e, qp, position, tangent)
    elseif orientation isa AbstractVector
        length(orientation) == 3 ||
            error("A beam orientation vector must contain three components.")

        orientation
    elseif orientation isa AbstractMatrix
        if size(orientation) == (n_elem, 3)
            view(orientation, e, :)
        elseif size(orientation) == (3, n_elem)
            view(orientation, :, e)
        else
            error(
                "A beam orientation matrix must have size Ne×3 or 3×Ne.",
            )
        end
    else
        error(
            "Unsupported beam_orientation. Provide nothing, a three-component " *
            "vector, an Ne×3 or 3×Ne matrix, or a callable.",
        )
    end

    length(value) == 3 ||
        error("The resolved beam orientation must contain three components.")

    reference = SVector{3,Float64}(
        Float64(value[1]),
        Float64(value[2]),
        Float64(value[3]),
    )

    all(isfinite, reference) ||
        error("The beam orientation contains non-finite values.")

    norm(reference) > 0.0 ||
        error("The beam orientation vector must be non-zero.")

    reference
end

"""
Construct a right-handed orthonormal local frame.

- `e₁`: tangent;
- `e₂`: projection of the supplied reference direction;
- `e₃ = e₁ × e₂`.
"""
function orthonormal_beam_frame(
        tangent::SVector{3,T},
        reference_direction::SVector{3,<:Real}) where {T}

    e1 = tangent / norm(tangent)

    reference = SVector{3,T}(
        T(reference_direction[1]),
        T(reference_direction[2]),
        T(reference_direction[3]),
    )

    e2_raw =
        reference -
        dot(reference, e1) * e1

    tolerance =
        sqrt(eps(T)) *
        max(norm(reference), one(T))

    if norm(e2_raw) <= tolerance
        fallback = least_aligned_global_axis(e1)
        e2_raw = fallback - dot(fallback, e1) * e1
    end

    norm(e2_raw) > tolerance ||
        error("Unable to construct a beam frame from the supplied orientation.")

    e2 = e2_raw / norm(e2_raw)
    e3_raw = cross(e1, e2)

    norm(e3_raw) > tolerance ||
        error("Unable to construct a right-handed beam frame.")

    e3 = e3_raw / norm(e3_raw)

    # Final re-orthogonalization limits round-off accumulation.
    e2 = cross(e3, e1)
    e2 = e2 / norm(e2)

    SMatrix{3,3,T}(
        e1[1], e1[2], e1[3],
        e2[1], e2[2], e2[3],
        e3[1], e3[2], e3[3],
    )
end

"""
Fill the beam strain operator `B` and generalized-velocity interpolation `H`.
"""
function fill_beam_B_and_H!(
        B::AbstractMatrix{T},
        H::AbstractMatrix{T},
        N::SVector{NN,T},
        dN_dξ::SVector{NN,T},
        measure::T,
        frame::SMatrix{3,3,T}) where {NN,T}

    size(B) == (6, 6 * NN) ||
        error("The beam B operator has an invalid size.")

    size(H) == (6, 6 * NN) ||
        error("The beam interpolation operator has an invalid size.")

    fill!(B, zero(T))
    fill!(H, zero(T))

    Rt = transpose(frame)
    shear_rotation_block = BEAM_E1_CROSS * Rt

    @inbounds for a in 1:NN
        Na = N[a]
        dNa_ds = dN_dξ[a] / measure

        translation_columns =
            6 * (a - 1) + 1 : 6 * (a - 1) + 3

        rotation_columns =
            6 * (a - 1) + 4 : 6 * a

        for local_component in 1:3
            for global_component in 1:3
                B[
                    local_component,
                    translation_columns[global_component],
                ] =
                    dNa_ds *
                    Rt[local_component, global_component]

                B[
                    local_component,
                    rotation_columns[global_component],
                ] =
                    Na *
                    shear_rotation_block[
                        local_component,
                        global_component,
                    ]

                B[
                    local_component + 3,
                    rotation_columns[global_component],
                ] =
                    dNa_ds *
                    Rt[local_component, global_component]

                H[
                    local_component,
                    translation_columns[global_component],
                ] =
                    Na *
                    Rt[local_component, global_component]

                H[
                    local_component + 3,
                    rotation_columns[global_component],
                ] =
                    Na *
                    Rt[local_component, global_component]
            end
        end
    end

    nothing
end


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
