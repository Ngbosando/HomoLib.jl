# geometry/operator_storage.jl — Allocation et précalcul des opérateurs différentiels
# (extrait de assembler/Precompute_data.jl, sans modification)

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


