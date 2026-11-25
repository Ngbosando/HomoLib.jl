# assembly/global_assembly.jl — Assemblage global (K, M, F)
# (extrait de assembler/assemble.jl, sans modification)

# Assembly Logic

function scatter_block!(
    I_global, J_global, V_global, ptr::Int,
    K_local::AbstractMatrix{T},
    g_rows::Vector{Int}, g_cols::Vector{Int},
    val_multiplier::T = one(T)) where {T}  

    n_rows, n_cols = size(K_local)
    @inbounds for j in 1:n_cols
        g_col_j = g_cols[j]
        base = ptr + (j - 1) * n_rows - 1
        @simd for i in 1:n_rows
            I_global[base + i] = g_rows[i]
            J_global[base + i] = g_col_j
            V_global[base + i] = K_local[i, j] * val_multiplier
        end
    end
    return n_rows * n_cols
end

function assemble_system_matrices!(
    I::NamedTuple{(:K, :M), Tuple{Vector{Int}, Vector{Int}}},
    J::NamedTuple{(:K, :M), Tuple{Vector{Int}, Vector{Int}}},
    V::NamedTuple{(:K, :M), Tuple{Vector{Float64}, Vector{Float64}}},
    connectivity::Matrix{Int}, nodes::Matrix{Float64},
    materials::Vector{<:AbstractMaterial}, spatial_dim::Int,
    geometric_data::GeometricData,
    material_indices_per_element::Vector{Int},
    compute_mass::Symbol,
    compute_forces::Bool,
    boundary_data,
    nodal_forces::Union{Nothing,Dict},
    boundary_faces::Union{Nothing,Dict},
    local_force_vectors::Dict{Symbol, Vector{Vector{Float64}}},
    dofs_per_node::Int, Nu::Int, Ns::Int)

    Ne, NN = size(connectivity)
    shape_functions, jacobians, B_operators = geometric_data.shape_function_data, geometric_data.jacobian_transformation_data, geometric_data.differential_operator_matrices
    D = spatial_dim

    elastic_matrices = nothing
    thermal_matrices = nothing
    piezo_matrices = nothing
    poro_matrices = nothing
    stokes_matrices = nothing
    beam_matrices = nothing

    # Local DOFs. Nu is the number of mechanical/vector unknowns per node.
    # It equals spatial_dim for continuum mechanics and Stokes, but is 6 for a
    # spatial beam.
    mech_dofs = Nu > 0 ? Vector{Int}(undef, Nu * NN) : nothing
    scalar_dofs = Ns > 0 ? Vector{Int}(undef, NN) : nothing

    # Stokes-specific: pressure DOFs (only corner nodes for P2/P1)
    _is_stokes = materials[1] isa StokesMaterial
    p_node_indices = _is_stokes ? pressure_nodes_indices(NN, D) : Int[]
    n_p_local = length(p_node_indices)
    pressure_dofs = n_p_local > 0 ? Vector{Int}(undef, n_p_local) : nothing
    # Total velocity DOFs = D * num_nodes, pressure DOFs start after
    Nu_total = _is_stokes ? D * size(nodes, 1) : 0
    # Build node → pressure index map (0 if node has no pressure DOF)
    p1_map = if _is_stokes
        n_nodes = size(nodes, 1)
        corner_nodes = sort!(unique(vec(connectivity[:, p_node_indices])))
       map = zeros(Int, n_nodes)
        for (k, nd) in enumerate(corner_nodes)
           map[nd] = k
        end
       map
    else
        Int[]
    end

    # Pre-allocate combined DOF vector for piezoelectric force assembly.
    combined_conn = (Nu > 0 && Ns > 0) ?
                    Vector{Int}(undef, Nu * NN + NN) :
                    nothing

    stiffness_ptr = 1
    mass_ptr = 1

    @views @inbounds for e in 1:Ne
        current_material = materials[material_indices_per_element[e]]
        element_connectivity = connectivity[e, :]

        if current_material isa BeamMaterial3D
            beam_matrices === nothing &&
                (beam_matrices = allocate_element_matrices(current_material, NN))

            compute_element_matrices_beam!(
                beam_matrices,
                current_material,
                B_operators[e],
                shape_functions,
                jacobians,
                e;
                compute_mass=compute_mass,
            )

            local_mech_dofs!(
                mech_dofs,
                element_connectivity,
                dofs_per_node,
                6,
            )

            stiffness_ptr += scatter_block!(
                I.K,
                J.K,
                V.K,
                stiffness_ptr,
                beam_matrices.Kbb,
                mech_dofs,
                mech_dofs,
            )

            if compute_mass !== :none
                mass_ptr += scatter_block!(
                    I.M,
                    J.M,
                    V.M,
                    mass_ptr,
                    beam_matrices.Mbb,
                    mech_dofs,
                    mech_dofs,
                )
            end

        elseif current_material isa ElasticMaterial
            elastic_matrices === nothing && (elastic_matrices = allocate_element_matrices(current_material, NN))
            compute_element_matrices_elastic!(elastic_matrices, current_material, B_operators[e], shape_functions, jacobians, e; compute_mass=compute_mass)
            local_mech_dofs!(mech_dofs, element_connectivity, dofs_per_node, D)

            # Stiffness matrix assembly
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, elastic_matrices.Kuu, mech_dofs, mech_dofs)

            # Mass matrix assembly
            if compute_mass !== :none
                mass_ptr += scatter_block!(I.M, J.M, V.M, mass_ptr, elastic_matrices.Muu, mech_dofs, mech_dofs)
            end

            # Force vector assembly
            if compute_forces
                assemble_F_elem!(current_material, mech_dofs, nodes,
                                       jacobians, B_operators[e], shape_functions,
                                       dofs_per_node,
                                       local_force_vectors,
                                       nodal_forces, boundary_faces,
                                       boundary_data.jacobian_fcache, boundary_data.global_dofsforces, boundary_data.face_gauss_fdata,
                                       e)
            end

        elseif current_material isa ThermalMaterial
            thermal_matrices === nothing && (thermal_matrices = allocate_element_matrices(current_material, NN))
            compute_element_matrices_thermal!(thermal_matrices, current_material, B_operators[e], shape_functions, jacobians, e; compute_mass=compute_mass)
            local_scal_dofs!(scalar_dofs, element_connectivity, dofs_per_node, 0, 1)
            n_local = length(scalar_dofs)

            # Stiffness matrix assembly
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, thermal_matrices.Kss, scalar_dofs, scalar_dofs)

            # Mass matrix assembly
            if compute_mass !== :none
                for j in 1:n_local
                    global_col_j = scalar_dofs[j]
                    base = mass_ptr + (j-1)*n_local - 1
                    @simd for i in 1:n_local
                        I.M[base+i] = scalar_dofs[i]
                        J.M[base+i] = global_col_j
                        V.M[base+i] = (thermal_matrices.Css::Matrix{Float64})[i,j]
                    end
                end
                mass_ptr += n_local*n_local
            end

        elseif current_material isa PiezoelectricMaterial
            piezo_matrices === nothing && (piezo_matrices = allocate_element_matrices(current_material, NN))
            compute_element_matrices_piezo!(piezo_matrices, current_material, B_operators[e], shape_functions, jacobians, e; compute_mass=compute_mass)
            local_mech_dofs!(mech_dofs, element_connectivity, dofs_per_node, D)
            local_scal_dofs!(scalar_dofs, element_connectivity, dofs_per_node, D, 1)
            nu, ns = length(mech_dofs), length(scalar_dofs)

            # Kuu block - mechanical stiffness
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, piezo_matrices.Kuu, mech_dofs, mech_dofs)
            
            # Kus block - mechanical-electrical coupling
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, piezo_matrices.Kus, mech_dofs, scalar_dofs)
            
            # Ksu block - electrical-mechanical coupling (transpose of Kus)
            Ksu_transposed = transpose(piezo_matrices.Kus)
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, Ksu_transposed, scalar_dofs, mech_dofs, -1.0)
            
            # Kss block - electrical stiffness
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, piezo_matrices.Kss, scalar_dofs, scalar_dofs)
            
            # Mass matrix assembly (only mechanical)
            if compute_mass !== :none
                mass_ptr += scatter_block!(I.M, J.M, V.M, mass_ptr, piezo_matrices.Muu, mech_dofs, mech_dofs)
            end

            if compute_forces
                idx = 1
                @inbounds for node in 1:NN
                   
                    mstart = (node - 1) * D + 1
                    mend   = node * D
                    @inbounds for k in mstart:mend
                        combined_conn[idx] = mech_dofs[k]; idx += 1
                    end
                    
                    combined_conn[idx] = scalar_dofs[node]; idx += 1
                end
                assemble_F_elem!(current_material, combined_conn, nodes,
                                       jacobians, B_operators[e], shape_functions,
                                       dofs_per_node,
                                       local_force_vectors,
                                       nodal_forces, boundary_faces,
                                       boundary_data.jacobian_fcache, boundary_data.global_dofsforces, boundary_data.face_gauss_fdata,
                                       e)
            end
        elseif current_material isa PoroelasticMaterial
            if current_material.B_types == [:strain]
                elastic_matrices === nothing && (elastic_matrices = allocate_element_matrices(current_material, NN))
                compute_element_matrices_elastic!(elastic_matrices, current_material, B_operators[e], shape_functions, jacobians, e; compute_mass=compute_mass)
                local_mech_dofs!(mech_dofs, element_connectivity, dofs_per_node, D)

                # Stiffness matrix assembly
                stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, elastic_matrices.Kuu, mech_dofs, mech_dofs)

                # Mass matrix assembly
                if compute_mass !== :none
                    mass_ptr += scatter_block!(I.M, J.M, V.M, mass_ptr, elastic_matrices.Muu, mech_dofs, mech_dofs)
                end

                # Force vector assembly
                if compute_forces
                    assemble_F_elem!(current_material, mech_dofs, nodes,
                                        jacobians, B_operators[e], shape_functions,
                                        dofs_per_node,
                                        local_force_vectors,
                                        nodal_forces, boundary_faces,
                                        boundary_data.jacobian_fcache, boundary_data.global_dofsforces, boundary_data.face_gauss_fdata,
                                        e)
                end

            else
                # Place holder
            end

        elseif current_material isa StokesMaterial
            stokes_matrices === nothing && (stokes_matrices = allocate_element_matrices(current_material, NN; n_p_nodes=n_p_local))
            compute_element_matrices_stokes!(stokes_matrices, current_material, B_operators[e], shape_functions, jacobians, e)

            # Velocity DOFs (fieldwise): node i → DOFs [(i-1)*D+1 : i*D]
            local_mech_dofs_fieldwise!(mech_dofs, element_connectivity, D)

            # Pressure DOFs (fieldwise): only pressure nodes, offset by Nu_total
            @inbounds for j in 1:n_p_local
                nd = element_connectivity[p_node_indices[j]]
                pressure_dofs[j] = Nu_total + p1_map[nd]
            end

            # Kvv block → (vel_dofs, vel_dofs)
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, stokes_matrices.Kvv, mech_dofs, mech_dofs)

            # Kvp block → (vel_dofs, p_dofs)
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, stokes_matrices.Kvp, mech_dofs, pressure_dofs)

            # Kpv block → (p_dofs, vel_dofs) = Kvp'
            Kpv_transposed = transpose(stokes_matrices.Kvp)
            stiffness_ptr += scatter_block!(I.K, J.K, V.K, stiffness_ptr, Kpv_transposed, pressure_dofs, mech_dofs)

            # Body force assembly
            if compute_forces
                assemble_F_elem_stokes!(local_force_vectors, current_material, mech_dofs,
                                        shape_functions, jacobians, e)
            end
        end
    end
    return nothing
end

function assemble_KMF(
    connectivity::Matrix{Int}, nodes::Matrix{Float64},
    materials::Vector{<:AbstractMaterial}, dim::Int,
    connect_elem_phase::Vector{Int}, geom::GeometricData;
    compute_mass::Union{Bool,Symbol}=false, NodalForces::Union{Nothing, Dict}=nothing,
    PointForces::Union{Nothing, Dict}=nothing,
    BoundaryFace=nothing,
    body_force::Union{Nothing, Vector{Float64}}=nothing)
    # Normalize compute_mass: Bool → Symbol
    mass_type = if compute_mass isa Bool
        compute_mass ? :consistent : :none
    else
        compute_mass::Symbol
    end

    Ne, NN = size(connectivity)

    if any(material isa BeamMaterial3D for material in materials)
        NodalForces === nothing ||
            error(
                "Distributed NodalForces for BeamMaterial3D are not implemented " *
                "yet. Use PointForces for nodal forces and moments.",
            )

        BoundaryFace === nothing ||
            error(
                "BoundaryFace loading is not defined for line-beam elements " *
                "yet. Use PointForces for endpoint forces and moments.",
            )

        body_force === nothing ||
            error(
                "The generic beam body-force operator is not implemented yet.",
            )
    end

    unique_phases = sort(unique(connect_elem_phase))
    if length(unique_phases) != length(materials)
        @warn "The number of unique phases ($(length(unique_phases))) does not match the number of materials provided ($(length(materials)))."
    end
    phase_to_material_idx = Dict{Int, Int}(phase => i for (i, phase) in enumerate(unique_phases))
    material_indices_per_element = [phase_to_material_idx[p] for p in connect_elem_phase]

    # Function barrier: call _assemble_KMF_inner with mat0 as concrete type
    # so Julia specializes all downstream calls.
    mat0 = materials[1]
    return _assemble_KMF_inner(mat0, connectivity, nodes, materials, dim, geom,
                               material_indices_per_element, mass_type,
                               NodalForces, PointForces, BoundaryFace, body_force)
end

# Inner function — Julia will specialize on the concrete type of mat0
function _assemble_KMF_inner(
    mat0::MatType, connectivity::Matrix{Int}, nodes::Matrix{Float64},
    materials::Vector{<:AbstractMaterial}, dim::Int, geom::GeometricData,
    material_indices_per_element::Vector{Int}, mass_type::Symbol,
    NodalForces::Union{Nothing, Dict}, PointForces::Union{Nothing, Dict},
    BoundaryFace, body_force::Union{Nothing, Vector{Float64}}) where {MatType<:AbstractMaterial}

    Ne, NN = size(connectivity)
    dofs_per_node = get_dofs_per_node(mat0)::Int
    num_nodes = size(nodes, 1)

    # Stokes uses fieldwise DOFs: D*num_nodes velocity + num_pressure_nodes pressure
    total_dofs = if mat0 isa StokesMaterial
        p_indices = pressure_nodes_indices(NN, dim)
        n_pressure_nodes = length(unique(connectivity[:, p_indices]))
        dim * num_nodes + n_pressure_nodes
    else
        num_nodes * dofs_per_node
    end::Int

    nnzK = (nnz_K_per_elem(mat0, NN) * Ne)::Int
    nnzM = (mass_type !== :none ? nnz_M_per_elem(mat0, NN, true) * Ne : 0)::Int
    compute_F = !isnothing(NodalForces) || !isnothing(BoundaryFace) || !isnothing(PointForces) ||
                any(should_apply_internal_force(m) for m in materials)
    compute_BoundaryFace = !isnothing(BoundaryFace)

    boundary_data = compute_BoundaryFace ? preprocess_boundary_faces(BoundaryFace, connectivity, materials) :
                 (jacobian_fcache=nothing, global_dofsforces=nothing, face_element_map=nothing, face_gauss_fdata=nothing)

    I = (K=Vector{Int}(undef, nnzK), M=Vector{Int}(undef, nnzM))
    J = (K=Vector{Int}(undef, nnzK), M=Vector{Int}(undef, nnzM))
    V = (K=Vector{Float64}(undef, nnzK), M=Vector{Float64}(undef, nnzM))
    local_F = make_local_F(mat0, total_dofs, compute_F)

    # Pre-compute DOF layout as concrete Int values for the hot loop
    Nu = dofs_u_per_node(mat0)::Int
    Ns = dofs_s_per_node(mat0)::Int

    assemble_system_matrices!(I, J, V, connectivity, nodes, materials, dim, geom,
                      material_indices_per_element, mass_type, compute_F, boundary_data,
                      NodalForces, BoundaryFace, local_F, dofs_per_node, Nu, Ns)

    K = sparse(I.K, J.K, V.K, total_dofs, total_dofs)
    M = mass_type !== :none ? sparse(I.M, J.M, V.M, total_dofs, total_dofs) : spzeros(total_dofs, total_dofs)
    F = compute_F ? finalize_F(local_F, mat0, total_dofs, dofs_per_node, PointForces) : zeros(total_dofs)

    # Stokes body force: F_vel[I] += ∫ N_I · f dΩ (fieldwise velocity DOFs)
    if body_force !== nothing && mat0 isa StokesMaterial
        shp = geom.shape_function_data
        jacs = geom.jacobian_transformation_data
        NGP = length(shp.weights)
        @inbounds for e in 1:Ne
            elem_conn = @view connectivity[e, :]
            for qp in 1:NGP
                detJ = abs(jacs[qp, e][1])
                dΩ = detJ * shp.weights[qp]
                N_qp = shp.N[qp]
                for i in 1:NN
                    nd = elem_conn[i]
                    for d in 1:dim
                        F[(nd-1)*dim + d] += N_qp[i] * body_force[d] * dΩ
                    end
                end
            end
        end
    end

    return (K=K, M=M, F=F)
end

# for single material case
function assemble_KMF(
    connectivity::Matrix{Int}, nodes::Matrix{Float64},
    material::AbstractMaterial, dim::Int, geom::GeometricData;
    compute_mass=false,
    NodalForces::Union{Nothing,Dict}=nothing,
    PointForces::Union{Nothing,Dict}=nothing,
    BoundaryFace=nothing,
    body_force::Union{Nothing, Vector{Float64}}=nothing)

    Ne = size(connectivity, 1)
    assemble_KMF(connectivity, nodes, [material], dim, ones(Int, Ne), geom;
                compute_mass=compute_mass, NodalForces=NodalForces, PointForces=PointForces,
                BoundaryFace=BoundaryFace, body_force=body_force)
end
 
