# geometry/beam_operators.jl — Opérateurs de poutre spatiale
# (extrait de assembler/Precompute_data.jl, sans modification)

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


