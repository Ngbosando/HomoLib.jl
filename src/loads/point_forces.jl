# loads/point_forces.jl — Forces ponctuelles et redimensionnement
# (extrait de assembler/assemble.jl, sans modification)

# Point force computation
function apply_point_forces!(F::Vector{Float64}, PF::Dict{Int,<:AbstractVector{<:Real}}, dofs_per_node::Int)
    @inbounds for (node, v) in PF
        base = (node-1)*dofs_per_node
        @assert length(v) == dofs_per_node
        for i in 1:dofs_per_node
            F[base+i] += Float64(v[i])
        end
    end
    F
end

function apply_point_forces!(F::Vector{Float64}, PF::Dict{Int,<:Real}, dofs_per_node::Int)
    @inbounds for (node, s) in PF
        base = (node-1)*dofs_per_node
        F[base+1] += Float64(s)
    end
    F
end

                            
# assemble force
function assemble_F_elem!(mat::AbstractMaterial, conn, nodes::Matrix{Float64},
                          J_data::BJacs, B_dict::BElem, shp::FESD{NN,NGP,D},
                          dofs_per_node::Int,
                          local_F::Dict{Symbol, Vector{Vector{Float64}}},
                           NodalForces::Union{Nothing,Dict}, BoundaryFace::Union{Nothing,Dict},
                          jacobian_fcache, global_dofsforces, face_gauss_fdata,
                          e::Int) where {NN,NGP,D}

    # Surface Force Computation 
    
    if NodalForces !== nothing
        
        for (face_name, fsrc) in NodalForces
            isnothing(fsrc.fᵥ) && isnothing(fsrc.fₜ) && continue

            face_conn = Int[]
            jac_fcache = nothing
            face_coords = nothing
            face_idx = 0

            # Boundary face matching 
            if !isnothing(fsrc.fₜ) && BoundaryFace !== nothing && haskey(BoundaryFace, face_name)
                
                bf_faces = global_dofsforces[face_name]
                bf_jacs  = jacobian_fcache[face_name]
                
                for (i, face) in enumerate(eachrow(bf_faces))
                    if all(dof -> dof in conn, face)
                      
                        face_conn  = collect(face)
                        jac_fcache = bf_jacs
                        node_ids   = unique(floor.(Int, (face_conn .- 1) ./ dofs_per_node) .+ 1)
                        face_coords = nodes[node_ids, :]
                        face_idx = i
                        break
                    end
                end
            end

            isempty(face_conn) && continue

            face_conn_dofs = face_conn
            NF = length(face_conn_dofs) ÷ dofs_per_node 
            ElementMatrices  = allocate_force_element_matrices(mat, Val(NN), Val(D))
            f_ElementMatrices = allocate_face_element_matrices(mat, Val(NF), Val(D))

            fᵉ = compute_element_force!(
                mat,
                J_data, shp,
                jac_fcache, face_gauss_fdata,
                fsrc,
                face_conn,
                B_dict, face_coords,
                ElementMatrices, e; face_idx=face_idx, face_ElementMatrices=f_ElementMatrices)
            
            local_F[:default][1][face_conn] .+= fᵉ
        end
    end

    # Volume Force Computation
    if NodalForces === nothing || !any(f -> !isnothing(f.fᵥ), values(NodalForces))
        jac_fcache = nothing
        gauss_fdata_local = nothing
        face_conn = nothing
        face_coords = nothing
        
        default_f = should_apply_internal_force(mat) ?
                    (fᵥ = zeros(D), fₜ = nothing) :
                    (fᵥ = nothing,  fₜ = nothing)
        ElementMatrices = allocate_force_element_matrices(mat, Val(NN), Val(D))

        fᵉ = compute_element_force!(
            mat,
            J_data, shp,
            jac_fcache, gauss_fdata_local,
            default_f,
            face_conn,
            B_dict, face_coords,
            ElementMatrices, e)
            
        if length(mat.type) != 1 && mat.symmetry == :out_of_plane
            #  multiphysic case : tuple of fields
            for (i, bt) in enumerate(mat.B_types)
                local_F[bt][1][conn] .+= fᵉ[i]
            end

        else
            local_F[:default][1][conn] .+= fᵉ
        end
    end
    return nothing
end

# Force resizing
function finalize_F(local_F, ref_mat::AbstractMaterial, total_dofs::Int, dofs_per_node::Int, PointForces)
    if length(ref_mat.type) != 1 && ref_mat.symmetry == :out_of_plane
        final_forces = Dict{Symbol, Vector{Float64}}()
        for bt in ref_mat.B_types
            final_forces[bt] = reduce(+, local_F[bt])
        end
        
        if PointForces !== nothing && haskey(final_forces, :u)
            apply_point_forces!(final_forces[:u], PointForces, dofs_per_node)
        end
        
        return final_forces
        
    else 
        F = reduce(+, local_F[:default])
        
        if PointForces !== nothing
            apply_point_forces!(F, PointForces, dofs_per_node)
        end
        
        return F
    end
end

