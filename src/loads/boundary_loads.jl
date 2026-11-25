# loads/boundary_loads.jl — Faces de bord, normales, dilatation thermique, tractions
# (extrait de assembler/assemble.jl, sans modification)

# Preprocessing boundary
function preprocess_boundary_faces(BoundaryFace,
                                   connectivity::Matrix{Int},
                                   materials::Vector{<:AbstractMaterial})
    jacobian_fcache = nothing
    global_dofsforces = nothing
    face_element_map = nothing
    gauss_fdata = nothing

    if !isnothing(BoundaryFace)
        jacobian_fcache = Dict{Symbol, AbstractMatrix{<:Tuple}}()
        global_dofsforces = Dict{Symbol, Matrix{Int}}()
        face_element_map = Dict{Symbol, Dict{Int, Int}}()
        for (name, bf) in BoundaryFace
            face_map = Dict{Int, Int}()
            for e in 1:size(connectivity, 1)
                for (idx, face) in enumerate(eachrow(bf.element_border))
                    if all(node -> node in connectivity[e, :], face)
                        face_map[e] = idx
                        break
                    end
                end
            end
            if !isempty(face_map)
                gauss_fdata = compute_shape_function_data(bf.element_type, bf.int_order, bf.dim-1, size(bf.element_border,2))
                ref_mat = materials[1]
                jacobian_fcache[name] = compute_element_jacobian_data(bf.element_border, bf.nodes, gauss_fdata, Val(bf.dim))
                global_dofsforces[name] = build_global_dofs(bf.element_border, get_dofs_per_node(ref_mat))
                face_element_map[name] = face_map
            end
        end
    end
    return (jacobian_fcache=jacobian_fcache,
            global_dofsforces=global_dofsforces,
            face_element_map=face_element_map,
            face_gauss_fdata=gauss_fdata)
end

# build stockage
function make_local_F(mat::AbstractMaterial, total_dofs::Int, compute_F::Bool)
    if !compute_F
        return Dict{Symbol, Vector{Vector{Float64}}}()
    end
    if length(mat.type) != 1 && mat.symmetry == :out_of_plane
        return Dict{Symbol, Vector{Vector{Float64}}}(
            bt => [zeros(total_dofs)]
            for bt in mat.B_types
        )
    else
        return Dict{Symbol, Vector{Vector{Float64}}}(
            :default => [zeros(total_dofs)]
        )
    end
end

# permutation function for couple system 
function get_node_wise_permutation(material::AbstractMaterial, n_nodes::Int)

    dofs_u = dofs_u_per_node(material)
    dofs_s = dofs_s_per_node(material)
    
    if dofs_u == 0 && dofs_s == 0
        return collect(1:n_nodes)
    end

    dofs_per_field_per_node = []
    field_types = Symbol[]

    if dofs_u > 0
        push!(dofs_per_field_per_node, dofs_u)
        push!(field_types, :mechanical)
    end
    if dofs_s > 0
        push!(dofs_per_field_per_node, dofs_s)
        push!(field_types, :scalar)
    end

    n_fields = length(dofs_per_field_per_node)
    dofs_per_node = sum(dofs_per_field_per_node)
    total_dofs = n_nodes * dofs_per_node
    p = zeros(Int, total_dofs)
    
    node_wise_field_offsets = cumsum(dofs_per_field_per_node)
    field_wise_offsets = cumsum([0; dofs_per_field_per_node]) .* n_nodes
    
    for i in 1:n_nodes
        node_offset_node_wise = (i - 1) * dofs_per_node
        
        for j in 1:n_fields
            dof_field = dofs_per_field_per_node[j]
            
            node_offset_field_wise = (i - 1) * dof_field
            field_offset_field_wise = field_wise_offsets[j]
            
            node_offset_in_node_wise = (j > 1) ? node_wise_field_offsets[j-1] : 0
            
            for k in 1:dof_field
                # Calculate the index in the node-wise ordered vector
                node_wise_idx = node_offset_node_wise + node_offset_in_node_wise + k
                
                # Calculate the corresponding index in the field-wise ordered vector
                field_wise_idx = field_offset_field_wise + node_offset_field_wise + k
                
                p[node_wise_idx] = field_wise_idx
            end
        end
    end
    
    return p
end

# Shape function and face normal 
function build_N_matrix(N_face::AbstractVector{T}, dim::Int) where {T<:Real}
    n_nodes = length(N_face)
    N = zeros(T, dim, dim * n_nodes)
    @inbounds for i in 1:n_nodes, d in 1:dim
        N[d, dim*(i-1)+d] = N_face[i]
    end
    return N
end

function face_normal!(n::AbstractVector{T}, J) where {T}
    D = length(n)
    if D == 2
       
        if size(J,1) == 2 && size(J,2) == 1
            @inbounds (tx = J[1,1]; ty = J[2,1])
        elseif size(J,1) == 1 && size(J,2) == 2
            @inbounds (tx = J[1,1]; ty = J[1,2])
        else
            @inbounds (tx = J[1,1]; ty = J[2,1])
        end
        n[1] =  ty
        n[2] = -tx
    else
        @inbounds begin
            t1x,t1y,t1z = J[1,1], J[2,1], J[3,1]
            t2x,t2y,t2z = J[1,2], J[2,2], J[3,2]
            n[1] = t1y*t2z - t1z*t2y
            n[2] = t1z*t2x - t1x*t2z
            n[3] = t1x*t2y - t1y*t2x
        end
    end
    s = sqrt(sum(n[i]^2 for i in eachindex(n)))
    if s > 0
        @inbounds @simd for i in eachindex(n)
            n[i] /= s
        end
    end
    return n
end

function face_center!(c::AbstractVector{T}, X::AbstractMatrix{T}) where {T}
    D = size(X,2); n = size(X,1)
    @inbounds for d in 1:D
        s = zero(T)
        for i in 1:n; s += X[i,d]; end
        c[d] = s / T(n)
    end
    return c
end
# Case of force application other than boundary Type
should_apply_internal_force(mat::AbstractMaterial)::Bool =
    mat.symmetry == :out_of_plane || haskey(mat.properties, :α) 

# Out-of-plane force computation
function add_out_of_plane!(f::AbstractVector{T}, B::AbstractMatrix{T}, tensor::AbstractMatrix{T}, scaling::T) where {T}
    M = zeros(eltype(f), size(tensor, 2))
    M[end] = 1.0
    B_M = tensor * M
    mul!(f, B', B_M, -scaling, 1.0)
    return nothing
end

# Thermal Dilatation
function add_thermal_expansion!(f::AbstractVector{T}, B::AbstractMatrix{T}, C::AbstractMatrix{T}, s::T) where {T}
    nstr = size(B,1); ndofs = size(B,2)
    @inbounds for j in 1:ndofs
        accj = zero(T)
        for i in 1:nstr
            vi = zero(T)
            for k in 1:(nstr-1) # ε_th[k]=1, ε_th[end]=0
                vi += C[i,k]
            end
            accj += B[i,j] * vi
        end
        f[j] += s * accj
    end
    return f
end

# Function to compute traction/volume 
function add_volume_mech!(f::AbstractVector{T}, N::AbstractVector{T}, s::T, b::AbstractVector{T}, D::Int) where {T}
    NN = length(N)
    @inbounds for i in 1:NN
        Ni = N[i]*s; base = (i-1)*D
        @simd for d in 1:D
            f[base+d] += Ni * b[d]
        end
    end
    f
end

add_volume_scalar!(f::AbstractVector{T}, N::AbstractVector{T}, s::T, q::T) where {T} =
    (@inbounds @simd for i in eachindex(N); f[i] += N[i]*q*s; end; f)

function compute_surface_force_vector(
    N_face::AbstractMatrix{T},
    scaling::T, fₜ::AbstractTraction,
    dim::Int, face_coords::Matrix{T}, n::AbstractVector{T}) where {T<:Real}

    # position x_qp
    n_nodes = size(N_face,2) ÷ dim
    x = zeros(T, dim)
    for d in 1:dim
        s = zero(T)
        for i in 1:n_nodes
            s += N_face[d, (i-1)*dim + d] * face_coords[i,d]
        end
        x[d] = s
    end
    τ = evaluate(fₜ, x)
    if τ isa Real
        τv = similar(x)
        @inbounds @simd for d in 1:dim; τv[d] = -T(τ)*n[d]; end
        return N_face' * τv * scaling
    else
        return N_face' * τ * scaling
    end
end

