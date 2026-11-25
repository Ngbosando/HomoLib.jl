# geometry/gradients_and_strain.jl — Gradients physiques, gradient scalaire, déformations du continu
# (extrait de assembler/Precompute_data.jl, sans modification)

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


