# geometry/jacobians.jl — Jacobiens élémentaires et gradients de référence
# (extrait de assembler/Precompute_data.jl, sans modification)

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


