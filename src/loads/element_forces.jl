# loads/element_forces.jl — Forces élémentaires
# (extrait de assembler/assemble.jl, sans modification)

# Element force computation
function compute_element_force!(
    mat::Union{ElasticMaterial, PoroelasticMaterial},
    jac_all,                                    
    shp::FESD{NN,NGP,D,T},
    jac_fdata,
    shp_face::Union{Nothing,FiniteElementShapeData},
    forces,
    face_conn::Union{Nothing,AbstractVector{Int}},
    Bdict::BElem{T},
    face_coords::Union{Nothing,AbstractMatrix{T}},
    ElementMatrices,
    e::Int; face_idx::Int = 0,
    face_ElementMatrices::Union{Nothing, ElasticFaceMatrices} = nothing) where {NN,NGP,D,T<:Float64}
    
    # - FACE -
    if face_conn !== nothing
          
        @assert shp_face !== nothing && jac_fdata !== nothing && face_ElementMatrices !== nothing
        ff = face_ElementMatrices.f; n = face_ElementMatrices.n; x = face_ElementMatrices.x
        
        fill!(ff, zero(T))

        if forces !== nothing && !isnothing(forces.fₜ)
          
            fτ = forces.fₜ isa AbstractTraction ? forces.fₜ : force_computation(forces.fₜ)
            center = mean(face_coords, dims=1)
            @inbounds for qp in eachindex(shp_face.weights)
                Nf = shp_face.N[qp]
                detJ, _, J = jac_fdata[qp, face_idx]
                face_normal!(n, J)
                gauss_pos = Nf' * face_coords
                outward_check = dot(n, gauss_pos' - center[:]) < 0
                if !outward_check
                    n = -n 
                end
                scaling = abs(detJ) * shp_face.weights[qp]

                # build block-diagonal N for vector traction
                Nmat = build_N_matrix(Nf, D)
               
                # accumulate (dim*NF) vector
                ff .+= compute_surface_force_vector(Nmat, scaling, fτ, D, face_coords, n) 
            end
        end
        return ff
    end

    # VOLUME 
    f = ElementMatrices.f; fill!(f, zero(T))
    if forces !== nothing && !isnothing(forces.fᵥ)
       
        b = forces.fᵥ
        Bv_e = Bdict.voigt_gradient_operator
        @inbounds for qp in eachindex(shp.weights)
            detJ = (jac_all[qp,e])[1]::T
            scaling = detJ * shp.weights[qp]
            Bv = @view Bv_e[:, :, qp]
            
            if getfield(mat, :symmetry) === :out_of_plane
                add_out_of_plane!(f, Bv, getfield(mat, :C), scaling)

            elseif haskey(getfield(mat, :props), :α)
                add_thermal_expansion!(f, Bv, getfield(mat, :C), scaling)
            else
                add_volume_mech!(f, shp.N[qp], scaling, b, D)
            end
        end
    end

    return f
end

function compute_element_force!(
    mat::ThermalMaterial,
    jac_all::BJacs,
    shp::FESD{NN,NGP,D,T},
    jac_fdata::Union{Nothing,AbstractMatrix{<:Tuple}},
    shp_face::Union{Nothing,FiniteElementShapeData},
    forces,
    face_conn::Union{Nothing,AbstractVector{Int}},
    Bdict::BElem{T},
    face_coords::Union{Nothing,AbstractMatrix{T}},
    ElementMatrices::ThermalElementForceMatrices{NN,D,T},
    e::Int; face_idx::Int = 0,
    face_ElementMatrices::Union{Nothing,ThermalFaceMatrices} = nothing) where {NN,NGP,D,T<:Float64}

    # FACE
    if face_conn !== nothing
        @assert shp_face !== nothing && jac_fdata !== nothing && face_ElementMatrices !== nothing
        ff = face_ElementMatrices.f; n = face_ElementMatrices.n; x = face_ElementMatrices.x
        fill!(ff, zero(T))

        if forces !== nothing && !isnothing(forces.fₜ)
            fτ = forces.fₜ isa AbstractTraction ? forces.fₜ : force_computation(forces.fₜ)

            @inbounds for qp in eachindex(shp_face.weights)
                Nf = shp_face.N[qp]
                detJ, _, J = jac_fdata[qp, face_idx]
                face_normal!(n, J)
                scaling = abs(detJ) * shp_face.weights[qp]

                # evaluate scalar heat flux at x_qp
                x_from_face!(x, Nf, face_coords)
                q = evaluate(fτ, x)
                qv = q isa Real ? T(q) : T(q[1])

                # accumulate NF vector
                @inbounds @simd for i in eachindex(Nf)
                    ff[i] += Nf[i] * qv * s
                end
            end
        end
        return ff
    end

    # VOLUME 
    f = ElementMatrices.f; fill!(f, zero(T))
    if forces !== nothing && !isnothing(forces.fᵥ)
        qv = T(forces.fᵥ)
        Gs_e = Bdict.vector_gradient_operator
        @inbounds for qp in eachindex(shp.weights)
            detJ = (jac_all[qp,e])[1]::T
            scaling = abs(detJ) * shp.weights[qp]
            Gs = @view Gs_e[:, :, qp]

            if getfield(mat, :symmetry) === :out_of_plane
                add_out_of_plane!(f, Gs, getfield(mat, :κ), scaling)
            else
                add_volume_scalar!(f, shp.N[qp], scaling, qv)
            end
        end
    end
    return f
end

function compute_element_force!(
    mat::PiezoelectricMaterial,
    jac_all,
    shp::FESD{NN,NGP,D,T},
    jac_fdata,
    shp_face::Union{Nothing,FiniteElementShapeData},
    forces,
    face_conn::Union{Nothing,AbstractVector{Int}},
    Bdict::BElem{T},
    face_coords::Union{Nothing,AbstractMatrix{T}},
    ElementMatrices::PiezoElementForceMatrices{DNN,NN,D,T},
    e::Int; face_idx::Int = 0,
    face_ElementMatrices::Union{Nothing,PiezoFaceMatrices} = nothing) where {NN,NGP,D,T,DNN}

    # Volume force calculation block
    if face_conn === nothing
        if getfield(mat, :symmetry) === :out_of_plane
            Bu_e = Bdict.voigt_gradient_operator
            Bϕ_e = Bdict.vector_gradient_operator
            C, e_mat, ε = getfield(mat, :C), getfield(mat, :e), getfield(mat, :ε)
    
            F_u, F_ϕ = zeros(T, DNN), zeros(T, NN)
            G_u, G_ϕ = zeros(T, DNN), zeros(T, NN)
    
            @inbounds for qp in eachindex(shp.weights)
                detJ = (jac_all[qp,e])[1]::T; scaling = abs(detJ) * shp.weights[qp]
                Bu = @view Bu_e[:, :, qp]; Bϕ = @view Bϕ_e[:, :, qp]
                
                # F vector contributions (related to epss33)
                add_out_of_plane!(F_u, Bu, C, scaling)
                add_out_of_plane!(F_ϕ, Bϕ, e_mat, scaling)
                
                # G vector contributions (related to E3)
                add_out_of_plane!(G_u, Bu, transpose(e_mat), -scaling)
                add_out_of_plane!(G_ϕ, Bϕ, ε, scaling)

            end
            
            dofs_per_node = D + 1
            f_F_interleaved = zeros(T, DNN + NN)
            f_G_interleaved = zeros(T, DNN + NN)
            
            for i in 1:NN
                base_u = (i-1)*D; base_comb = (i-1)*dofs_per_node
                for d in 1:D
                    f_F_interleaved[base_comb+d] = F_u[base_u+d]
                    f_G_interleaved[base_comb+d] = G_u[base_u+d]
                end
                f_F_interleaved[base_comb+D+1] = F_ϕ[i]
                f_G_interleaved[base_comb+D+1] = G_ϕ[i]
            end
            return (f_F_interleaved, f_G_interleaved)

        elseif !isnothing(forces) && !isnothing(forces.fᵥ) # Standard volume forces
            fu, fϕ = ElementMatrices.fu, ElementMatrices.fϕ
            fill!(fu, zero(T)); fill!(fϕ, zero(T))
            for qp in eachindex(shp.weights)
                detJ = (jac_all[qp,e])[1]::T; scaling = abs(detJ) * shp.weights[qp]
                add_volume_mech!(fu, shp.N[qp], scaling, forces.fᵥ, D)
                if hasproperty(forces, :qᵥ) && !isnothing(forces.qᵥ)
                    add_volume_scalar!(fϕ, shp.N[qp], scaling, T(forces.qᵥ))
                end
            end
            # Combine into a single vector
            combined_f = zeros(T, DNN + NN); dofs_per_node = D + 1
            for i in 1:NN
                base_u = (i-1)*D; base_comb = (i-1)*dofs_per_node
                for d in 1:D; combined_f[base_comb+d] = fu[base_u+d]; end
                combined_f[base_comb+D+1] = fϕ[i]
            end
            return combined_f
        end
    end

    # Surface force calculation block
    if face_conn !== nothing
        @assert face_ElementMatrices !== nothing && shp_face !== nothing
        ff_u, ff_ϕ = face_ElementMatrices.fu, face_ElementMatrices.fϕ
        n, xf = face_ElementMatrices.n, face_ElementMatrices.x
        fill!(ff_u, zero(T)); fill!(ff_ϕ, zero(T))

        if !isnothing(forces) && !isnothing(forces.fₜ)
            fτ = force_computation(forces.fₜ)
            for qp in eachindex(shp_face.weights)
                Nf = shp_face.N[qp]; detJ, _, J = jac_fdata[qp, face_idx]
                face_normal!(n, J); scaling = abs(detJ) * shp_face.weights[qp]
                Nmat = build_N_matrix(Nf, D)
                ff_u .+= compute_surface_force_vector(Nmat, scaling, fτ, D, face_coords, n)
            end
        end
        if !isnothing(forces) && hasproperty(forces, :f_q) && !isnothing(forces.f_q)
             f_q_traction = force_computation(forces.f_q)
             for qp in eachindex(shp_face.weights)
                Nf = shp_face.N[qp]; detJ, _, _ = jac_fdata[qp, face_idx]
                scaling = abs(detJ) * shp_face.weights[qp]
                x_from_face!(xf, Nf, face_coords)
                q_val = evaluate(f_q_traction, xf)
                qv = q_val isa Real ? T(q_val) : T(q_val[1])
                @inbounds @simd for i in eachindex(Nf); ff_ϕ[i] += Nf[i] * qv * scaling; end
            end
        end
        
        # Combine into a single vector for the face
        DNF, NF = length(ff_u), length(ff_ϕ)
        combined_f = zeros(T, DNF + NF); dofs_per_node_face = D + 1
        for i in 1:NF
            base_u = (i-1)*D; base_comb = (i-1)*dofs_per_node_face
            for d in 1:D; combined_f[base_comb+d] = ff_u[base_u+d]; end
            combined_f[base_comb+D+1] = ff_ϕ[i]
        end
        return combined_f
    end

    return mat.symmetry == :out_of_plane ? (zeros(T, DNN + NN), zeros(T, DNN + NN)) : zeros(T, DNN + NN)
end


