# assembly/blocks_piezo_desactive.jl — ANCIEN CODE ENTIÈREMENT COMMENTÉ — non inclus, conservé pour mémoire
# (extrait de assembler/assemble.jl, sans modification)

# Bloc part
# ============================================================
# 10) Assemblage multiphysique bloc (piézo)
#       -> Kuu, Kϕϕ, Kϕu (+ Muu, Fu, Fϕ)
# ============================================================
# function assemble_K_blocks_piezo(
#     connectivity::Matrix{Int}, nodes::Matrix{Float64},
#     materials::Vector{<:PiezoelectricMaterial}, dim::Int,
#     connect_elem_phase::Vector{Int}, geom::GeometricData;
#     compute_mass::Bool=false,
#     NodalForces::Union{Nothing, Dict}=nothing,
#     BoundaryFace=nothing,
#     kwargs...
# )
#     @assert all(m->m isa PiezoelectricMaterial, materials)
#     Ne, NN  = size(connectivity)
#     nnode   = size(nodes,1)
#     Nu      = nnode * dim
#     Nϕ      = nnode
#     shp, jacs, Bset = geom.shape_function_data, geom.jacobian_transformation_data, geom.differential_operator_matrices

#     unique_phases = sort(unique(connect_elem_phase))
#     phase_to_material_idx = Dict{Int, Int}(p => i for (i,p) in enumerate(unique_phases))
#     midx = [phase_to_material_idx[p] for p in connect_elem_phase]

#     # nnz par bloc (majorants simples)
#     nnz_uu = (dim*NN)^2 * Ne
#     nnz_up = (dim*NN)*NN * Ne
#     nnz_pp = (NN)^2 * Ne
#     nnz_M  = compute_mass ? (dim*NN)^2 * Ne : 0

#     Iuu = Vector{Int}(undef, nnz_uu); Juu = similar(Iuu); Vuu = Vector{Float64}(undef, nnz_uu)
#     Iup = Vector{Int}(undef, nnz_up); Jup = similar(Iup); Vup = Vector{Float64}(undef, nnz_up)   # K_{uϕ} (utilité: signe ensuite)
#     Ipu = Vector{Int}(undef, nnz_up); Jpu = similar(Ipu); Vpu = Vector{Float64}(undef, nnz_up)   # K_{ϕu}
#     Ipp = Vector{Int}(undef, nnz_pp); Jpp = similar(Ipp); Vpp = Vector{Float64}(undef, nnz_pp)

#     IM  = Vector{Int}(undef, nnz_M);  JM = similar(IM);  VM = Vector{Float64}(undef, nnz_M)

#     # ElementMatrices
#     mat0 = materials[1]
#     ElementMatricesP = allocate_element_matrices(mat0, NN)

#     # Forces bloc
#     Fu = zeros(Float64, Nu)
#     Fϕ = zeros(Float64, Nϕ)

#     # Face data
#     boundary_data = preprocess_boundary_faces(BoundaryFace, connectivity, materials, dim, true)

#     #  locaux field-wise
#     gU  = Vector{Int}(undef, dim*NN)
#     gPg = Vector{Int}(undef, NN)       # indices globaux φ (Nu + node)
#     gPl = Vector{Int}(undef, NN)       # indices locaux φ (1..Nϕ)

#     #  forces élémentaires
#     fu_e = zeros(Float64, dim*NN)
#     fp_e = zeros(Float64, NN)

#     pKuu = 1; pKup = 1; pKpu = 1; pKpp = 1; pM = 1

#     @views @inbounds for e in 1:Ne
#         mat = materials[midx[e]]
#         conn = connectivity[e,:]

#         # K local
#         compute_element_matrices_piezo!(ElementMatricesP, mat, Bset[e], shp, jacs, e; compute_mass)

#         # DOFs field-wise
#         local_mech_dofs_fieldwise!(gU, conn, dim)
#         local_scalar_dofs_fieldwise!(gPg, conn, Nu)
#         for i in 1:NN; gPl[i] = gPg[i] - Nu; end

#         nu, ns = length(gU), length(gPg)

#         # Kuu
#         for j in 1:nu
#             gUj = gU[j]; base = pKuu + (j-1)*nu - 1
#             @simd for i in 1:nu
#                 Iuu[base+i] = gU[i];  Juu[base+i] = gUj;  Vuu[base+i] = ElementMatricesP.Kuu[i,j]
#             end
#         end
#         pKuu += nu*nu

#         # K_{uϕ} (positif ici = B' e^T G) ; on renverra Kϕu et laisserons l’utilisateur faire Kuϕ = -Kϕu'
#         for j in 1:ns
#             gPj = gPg[j]; base = pKup + (j-1)*nu - 1
#             @simd for i in 1:nu
#                 Iup[base+i] = gU[i];  Jup[base+i] = gPj;  Vup[base+i] = ElementMatricesP.Kus[i,j]
#             end
#         end
#         pKup += nu*ns

#         # K_{ϕu} = (K_{uϕ})'
#         for j in 1:nu
#             gUj = gU[j]; base = pKpu + (j-1)*ns - 1
#             @simd for i in 1:ns
#                 Ipu[base+i] = gPg[i];  Jpu[base+i] = gUj;  Vpu[base+i] = ElementMatricesP.Kus[j,i]
#             end
#         end
#         pKpu += ns*nu

#         # Kϕϕ
#         for j in 1:ns
#             gPj = gPg[j]; base = pKpp + (j-1)*ns - 1
#             @simd for i in 1:ns
#                 Ipp[base+i] = gPg[i];  Jpp[base+i] = gPj;  Vpp[base+i] = ElementMatricesP.Kss[i,j]
#             end
#         end
#         pKpp += ns*ns

#         # Muu
#         if compute_mass
#             for j in 1:nu
#                 gUj = gU[j]; base = pM + (j-1)*nu - 1
#                 @simd for i in 1:nu
#                     IM[base+i] = gU[i]; JM[base+i] = gUj; VM[base+i] = (ElementMatricesP.Muu::Matrix{Float64})[i,j]
#                 end
#             end
#             pM += nu*nu
#         end

#         #---FORCES bloc-------
#         # volume + internes out_of_plane
#         fill!(fu_e, 0.0); fill!(fp_e, 0.0)
#         compute_element_force!(mat, jacs, shp, nothing, nothing,
#                                (fᵥ = nothing, f_qv = nothing, fₜ = nothing, f_q=nothing),
#                                nothing, conn, Bset[e], nothing, fu_e, fp_e, e)

#         # scatter vers Fu/Fϕ (bloc)
#         @simd for i in 1:nu; Fu[gU[i]] += fu_e[i]; end
#         @simd for i in 1:ns; Fϕ[gPl[i]] += fp_e[i]; end

#         # forces de surface (sur bords)
#         if NodalForces !== nothing
#             for (face_name, fsrc) in NodalForces
#                 (isnothing(fsrc.fᵥ) && isnothing(fsrc.fₜ) && !(hasproperty(fsrc,:f_q) && !isnothing(fsrc.f_q))) && continue
#                 bd = boundary_data
#                 if bd.face_element_map !== nothing &&
#                    haskey(bd.face_element_map, face_name) &&
#                    haskey(bd.face_element_map[face_name], e)

#                     face_idx = bd.face_element_map[face_name][e]
#                     jac_fcache = bd.jacobian_fcache[face_name]
#                     face_nodes = @view BoundaryFace[face_name].element_border[face_idx, :]
#                     Xface = @view nodes[face_nodes, :]
#                     shp_face = bd.face_gauss_fdata

#                     fill!(fu_e, 0.0); fill!(fp_e, 0.0)
#                     compute_element_force!(mat, jacs, shp, jac_fcache, shp_face,
#                                            fsrc, face_nodes, conn, Bset[e],
#                                            Xface, fu_e, fp_e, e; face_idx=face_idx)

#                     # indices globaux bloc pour la face
#                     NF = length(face_nodes)
#                     gUf = Vector{Int}(undef, dim*NF)
#                     local_mech_dofs_fieldwise!(gUf, face_nodes, dim)
#                     for k in 1:NF
#                         # phi local pour la face = node-id (1..Nϕ)
#                         Fϕ[face_nodes[k]] += fp_e[k]
#                     end
#                     @simd for i in 1:length(gUf); Fu[gUf[i]] += fu_e[i]; end
#                 end
#             end
#         end
#     end

#     # Matrices
#     Kuu = sparse(Iuu, Juu, Vuu, Nu, Nu)
#     Kϕu = sparse(Ipu, Jpu, Vpu, Nϕ, Nu)    # K_{ϕu}
#     Kϕϕ = sparse(Ipp, Jpp, Vpp, Nϕ, Nϕ)
#     Muu = compute_mass ? sparse(IM, JM, VM, Nu, Nu) : spzeros(Nu, Nu)

#     return (Kuu, Kϕϕ, Kϕu, Muu, Fu, Fϕ)
# end

# function assemble_K_blocks_piezo(
#     connectivity::Matrix{Int}, nodes::Matrix{Float64},
#     material::PiezoelectricMaterial, dim::Int, geom::GeometricData; kwargs...
# )
#     Ne = size(connectivity, 1)
#     assemble_K_blocks_piezo(connectivity, nodes, [material], dim, ones(Int,Ne), geom; kwargs...)
# end
# function assemble_K_blocks_piezo(
#     connectivity::Matrix{Int}, nodes::Matrix{Float64},
#     materials::Vector{<:PiezoelectricMaterial}, dim::Int,
#     connect_elem_phase::Vector{Int}, geom::GeometricData;
#     compute_mass::Bool=false,
#     NodalForces::Union{Nothing, Dict}=nothing,
#     BoundaryFace=nothing,
#     kwargs...
# )
#     @assert all(m->m isa PiezoelectricMaterial, materials)
#     Ne, NN  = size(connectivity)
#     nnode   = size(nodes,1)
#     Nu      = nnode * dim
#     Nϕ      = nnode
#     shp, jacs, Bset = geom.shape_function_data, geom.jacobian_transformation_data, geom.differential_operator_matrices

#     unique_phases = sort(unique(connect_elem_phase))
#     phase_to_material_idx = Dict{Int, Int}(p => i for (i,p) in enumerate(unique_phases))
#     midx = [phase_to_material_idx[p] for p in connect_elem_phase]

#     # nnz majorants
#     nnz_uu = (dim*NN)^2 * Ne
#     nnz_pu = (NN*dim*NN) * Ne
#     nnz_pp = (NN)^2 * Ne
#     nnz_M  = compute_mass ? (dim*NN)^2 * Ne : 0

#     # Triplets (we only keep Kuu, Kϕu, Kϕϕ; Kuϕ is not needed)
#     Iuu = Vector{Int}(undef, nnz_uu); Juu = similar(Iuu); Vuu = Vector{Float64}(undef, nnz_uu)
#     Ipu = Vector{Int}(undef, nnz_pu); Jpu = similar(Ipu); Vpu = Vector{Float64}(undef, nnz_pu)   # K_{ϕu}
#     Ipp = Vector{Int}(undef, nnz_pp); Jpp = similar(Ipp); Vpp = Vector{Float64}(undef, nnz_pp)
#     IM  = Vector{Int}(undef, nnz_M);  JM = similar(IM);  VM = Vector{Float64}(undef, nnz_M)

#     # ElementMatrices
#     mat0 = materials[1]
#     ElementMatricesP = allocate_element_matrices(mat0, NN)

#     # Forces bloc
#     Fu = zeros(Float64, Nu)
#     Fϕ = zeros(Float64, Nϕ)

#     # Face data
#     boundary_data = preprocess_boundary_faces(BoundaryFace, connectivity, materials, dim, true)

#     # Local DOF  (field-wise)
#     gU  = Vector{Int}(undef, dim*NN)   # 1..Nu
#     gPg = Vector{Int}(undef, NN)       # Nu + node
#     gPl = Vector{Int}(undef, NN)       # 1..Nϕ  (== node)

#     # Element force 
#     fu_e = zeros(Float64, dim*NN)
#     fp_e = zeros(Float64, NN)

#     pKuu = 1; pKpu = 1; pKpp = 1; pM = 1

#     @views @inbounds for e in 1:Ne
#         mat = materials[midx[e]]
#         conn = connectivity[e,:]

#         # Local K
#         compute_element_matrices_piezo!(ElementMatricesP, mat, Bset[e], shp, jacs, e; compute_mass)

#         # DOFs field-wise
#         local_mech_dofs_fieldwise!(gU, conn, dim)   # -> 1..Nu
#         local_scalar_dofs_fieldwise!(gPg, conn, Nu) # -> Nu + node
#         @inbounds for i in 1:NN; gPl[i] = gPg[i] - Nu; end  # -> 1..Nϕ

#         nu, ns = length(gU), length(gPl)

#         #--Kuu (Nu×Nu)-----
#         for j in 1:nu
#             gUj = gU[j]
#             base = pKuu + (j-1)*nu - 1
#             @simd for i in 1:nu
#                 Iuu[base+i] = gU[i]
#                 Juu[base+i] = gUj
#                 Vuu[base+i] = ElementMatricesP.Kuu[i,j]
#             end
#         end
#         pKuu += nu*nu

#         #--Kϕu (Nϕ×Nu)  rows=φ(local), cols=u(local)-----
#         for j in 1:nu
#             gUj = gU[j]
#             base = pKpu + (j-1)*ns - 1
#             @simd for i in 1:ns
#                 Ipu[base+i] = gPl[i]    # 1..Nϕ
#                 Jpu[base+i] = gUj       # 1..Nu
#                 Vpu[base+i] = ElementMatricesP.Kus[j,i]  # (K_{uϕ})' → K_{ϕu}
#             end
#         end
#         pKpu += ns*nu

#         #--Kϕϕ (Nϕ×Nϕ) rows=φ(local), cols=φ(local)-----
#         for j in 1:ns
#             gPj = gPl[j]
#             base = pKpp + (j-1)*ns - 1
#             @simd for i in 1:ns
#                 Ipp[base+i] = gPl[i]    # 1..Nϕ
#                 Jpp[base+i] = gPj       # 1..Nϕ
#                 Vpp[base+i] = ElementMatricesP.Kss[i,j]
#             end
#         end
#         pKpp += ns*ns

#         #--Muu (optionnel)-----
#         if compute_mass
#             for j in 1:nu
#                 gUj = gU[j]
#                 base = pM + (j-1)*nu - 1
#                 @simd for i in 1:nu
#                     IM[base+i] = gU[i]
#                     JM[base+i] = gUj
#                     VM[base+i] = (ElementMatricesP.Muu::Matrix{Float64})[i,j]
#                 end
#             end
#             pM += nu*nu
#         end

#         #--FORCES bloc (vol + internes out_of_plane)-----
#         fill!(fu_e, 0.0); fill!(fp_e, 0.0)
#         compute_element_force!(mat, jacs, shp, nothing, nothing,
#                                (fᵥ = nothing, f_qv = nothing, fₜ = nothing, f_q = nothing),
#                                nothing, conn, Bset[e], nothing, fu_e, fp_e, e)

#         @simd for i in 1:nu; Fu[gU[i]]  += fu_e[i]; end
#         @simd for i in 1:ns; Fϕ[gPl[i]] += fp_e[i]; end

#         #--Surface forces (si demandées)-----
#         if NodalForces !== nothing
#             for (face_name, fsrc) in NodalForces
#                 (isnothing(fsrc.fᵥ) && isnothing(fsrc.fₜ) && !(hasproperty(fsrc,:f_q) && !isnothing(fsrc.f_q))) && continue

#                 bd = boundary_data
#                 if bd.face_element_map !== nothing &&
#                    haskey(bd.face_element_map, face_name) &&
#                    haskey(bd.face_element_map[face_name], e)

#                     face_idx = bd.face_element_map[face_name][e]
#                     jac_fcache = bd.jacobian_fcache[face_name]
#                     face_nodes = @view BoundaryFace[face_name].element_border[face_idx, :]
#                     Xface = @view nodes[face_nodes, :]
#                     shp_face = bd.face_gauss_fdata

#                     fill!(fu_e, 0.0); fill!(fp_e, 0.0)
#                     compute_element_force!(mat, jacs, shp, jac_fcache, shp_face,
#                                            fsrc, face_nodes, conn, Bset[e],
#                                            Xface, fu_e, fp_e, e; face_idx=face_idx)

#                     # u (field-wise) for the face
#                     NF = length(face_nodes)
#                     gUf = Vector{Int}(undef, dim*NF)
#                     local_mech_dofs_fieldwise!(gUf, face_nodes, dim)
#                     @simd for i in 1:length(gUf)
#                         Fu[gUf[i]] += fu_e[i]
#                     end
#                     # φ (local indices = node ids)
#                     @inbounds for k in 1:NF
#                         Fϕ[face_nodes[k]] += fp_e[k]
#                     end
#                 end
#             end
#         end
#     end

#     # === Trim triplets to used length ===
#     Kuu = sparse(@view Iuu[1:pKuu-1], @view Juu[1:pKuu-1], @view Vuu[1:pKuu-1], Nu, Nϕ + Nu - Nϕ)  # Nu×Nu
#     Kuu = sparse(@view Iuu[1:pKuu-1], @view Juu[1:pKuu-1], @view Vuu[1:pKuu-1], Nu, Nu)

#     Kϕu = sparse(@view Ipu[1:pKpu-1], @view Jpu[1:pKpu-1], @view Vpu[1:pKpu-1], Nϕ, Nu)
#     Kϕϕ = sparse(@view Ipp[1:pKpp-1], @view Jpp[1:pKpp-1], @view Vpp[1:pKpp-1], Nϕ, Nϕ)
#     Muu = compute_mass ? sparse(@view IM[1:pM-1], @view JM[1:pM-1], @view VM[1:pM-1], Nu, Nu) : spzeros(Nu, Nu)

#     return (Kuu, Kϕϕ, Kϕu, Muu, Fu, Fϕ)
# end

# =============================================
# Blocs multiphysiques (πézo) — extract/rebuild
# =============================================

# tailles des blocs
# block_dims_piezo(nnode::Int, dim::Int) = (Nu = nnode*dim, Nϕ = nnode)

# # split RHS monolithique [u; φ]
# function split_rhs_piezo(F::AbstractVector{T}, nnode::Int, dim::Int) where {T}
#     Nu, Nϕ = block_dims_piezo(nnode, dim)
#     @assert length(F) == Nu + Nϕ "split_rhs_piezo: taille RHS incohérente."
#     Fu  = @view F[1:Nu]
#     Fϕ  = @view F[Nu+1:end]
#     return Fu, Fϕ
# end

# split K monolithique [u; φ] -> (Kuu, Kϕϕ, Kϕu)
# function split_blocks_piezo(K::SparseMatrixCSC{T,Int}, nnode::Int, dim::Int) where {T}
#     Nu, Nϕ = block_dims_piezo(nnode, dim)
#     @assert size(K,1) == size(K,2) == Nu+Nϕ "split_blocks_piezo: taille K incohérente."
#     Kuu = K[1:Nu,        1:Nu       ]
#     Kϕu = K[Nu+1:end,    1:Nu       ]
#     Kϕϕ = K[Nu+1:end,    Nu+1:end   ]
#     return Kuu, Kϕϕ, Kϕu
# end

# # variantes denses (si besoin)
# function split_blocks_piezo(K::AbstractMatrix{T}, nnode::Int, dim::Int) where {T}
#     Nu, Nϕ = block_dims_piezo(nnode, dim)
#     @assert size(K,1) == size(K,2) == Nu+Nϕ
#     Kuu = K[1:Nu,        1:Nu       ]
#     Kϕu = K[Nu+1:end,    1:Nu       ]
#     Kϕϕ = K[Nu+1:end,    Nu+1:end   ]
#     return Kuu, Kϕϕ, Kϕu
# end

# helpers internes pour composer K sparse à partir des blocs
# function append_block!(I::Vector{Int}, J::Vector{Int}, V::Vector{T},
#                         p::Int, K::SparseMatrixCSC{T,Int}, roff::Int, coff::Int) where {T}
#     rows, cols, vals = findnz(K)
#     n = length(vals)
#     @inbounds @simd for k in 1:n
#         I[p] = rows[k] + roff
#         J[p] = cols[k] + coff
#         V[p] = vals[k]
#         p += 1
#     end
#     return p
# end

# function append_transpose_block!(I::Vector{Int}, J::Vector{Int}, V::Vector{T},
#                                   p::Int, K::SparseMatrixCSC{T,Int}, roff::Int, coff::Int, sgn::T) where {T}
#     rows, cols, vals = findnz(K)
#     n = length(vals)
#     @inbounds @simd for k in 1:n
#         I[p] = cols[k] + roff
#         J[p] = rows[k] + coff
#         V[p] = sgn * vals[k]
#         p += 1
#     end
#     return p
# end

# build monolithique [u; φ] à partir des blocs (sparse)
# sign_convention = :yvonnet  => Kuφ = -Kϕu'
#                  = :symmetric => Kuφ = +Kϕu'
# function assemble_monolithic_from_blocks(Kuu::SparseMatrixCSC{T,Int},
#                                         Kϕϕ::SparseMatrixCSC{T,Int},
#                                         Kϕu::SparseMatrixCSC{T,Int};
#                                         sign_convention::Symbol = :yvonnet) where {T}
#     Nu = size(Kuu,1);  @assert size(Kuu,2) == Nu
#     Nϕ = size(Kϕϕ,1);  @assert size(Kϕϕ,2) == Nϕ
#     @assert size(Kϕu,1) == Nϕ && size(Kϕu,2) == Nu

#     nnz_total = nnz(Kuu) + nnz(Kϕϕ) + 2*nnz(Kϕu)
#     I = Vector{Int}(undef, nnz_total)
#     J = Vector{Int}(undef, nnz_total)
#     V = Vector{T}(undef, nnz_total)

#     p = 1
#     p = append_block!(I,J,V,p, Kuu, 0,   0)
#     p = append_block!(I,J,V,p, Kϕu, Nu,  0)  # bloc bas-gauche
#     sgn = sign_convention === :yvonnet ? -one(T) : one(T)
#     p = append_transpose_block!(I,J,V,p, Kϕu, 0,   Nu, sgn) # bloc haut-droit
#     p = append_block!(I,J,V,p, Kϕϕ, Nu,  Nu)
#     return sparse(I,J,V, Nu+Nϕ, Nu+Nϕ)
# end

# # build RHS monolithique [u; φ] depuis (Fu, Fϕ)
# function assemble_rhs_from_blocks(Fu::AbstractVector{T}, Fϕ::AbstractVector{T}) where {T}
#     return vcat(Fu, Fϕ)
# end

# # check rapide de consistance (optionnel)
# function check_block_shapes(Kuu, Kϕϕ, Kϕu, nnode::Int, dim::Int)
#     Nu, Nϕ = block_dims_piezo(nnode, dim)
#     @assert size(Kuu,1) == size(Kuu,2) == Nu
#     @assert size(Kϕϕ,1) == size(Kϕϕ,2) == Nϕ
#     @assert size(Kϕu,1) == Nϕ && size(Kϕu,2) == Nu
#     return true
# end

# ─────────────────────────────────────────────────────────────
