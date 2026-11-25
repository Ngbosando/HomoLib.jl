# geometry/precompute.jl — Point d entrée du précalcul et fonctions de forme
# (extrait de assembler/Precompute_data.jl, sans modification)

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


