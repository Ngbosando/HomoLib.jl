# geometry/mixed_pressure.jl — Éléments de pression (formulations mixtes) et noeuds de référence
# (extrait de assembler/Precompute_data.jl, sans modification)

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


