# =====================================================================
# Bi-helical WFE (Stage 3+4) — full solver, validated on the cylinder.
#
# Unit cell of a CYLINDER is the image of a curvilinear box (xi1,xi2,r)
# under the bi-helical map (Eq. 7): no boolean needed. The two periodic
# directions are screw symmetries: face Gamma+alpha is Gamma-alpha rotated
# about z by dtheta_alpha = (2pi/l_alpha) dl_alpha. Hence the Bloch BC is
#   U+alpha = lambda_alpha * Rz(dtheta_alpha) * U-alpha          (Eq. 16)
# with the corner dof carrying lambda1*lambda2*Rz1*Rz2 (Eq. 17).
# The reduced eigenproblem is  R*(K - w^2 M) R Utilde = 0        (Eq. 18).
# =====================================================================
using LinearAlgebra, SparseArrays, Printf
using ArnoldiMethod
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
include(joinpath(@__DIR__, "wfem_bihelical.jl"))
using .BiHelical

# =============================================================================
# 1. STRUCTURED BI-HELICAL CYLINDER MESH
# =============================================================================

function bihelical_cyl_mesh(sys::BiHelicalSystem, a::Float64; n1, n2, nr, rmin=0.0)
    dl1, dl2 = cell_lengths(sys)
    xi1s = collect(range(-dl1/2, dl1/2; length=n1+1))
    xi2s = collect(range(-dl2/2, dl2/2; length=n2+1))
    rs   = collect(range(rmin, a; length=nr+1))
    nid = Array{Int}(undef, n1+1, n2+1, nr+1)
    nodes = zeros((n1+1)*(n2+1)*(nr+1), 3)
    cnt = 0
    for k in 1:nr+1, j in 1:n2+1, i in 1:n1+1
        x,y,z = om_cartesian(sys, xi1s[i], xi2s[j], rs[k])
        cnt += 1; nid[i,j,k]=cnt
        nodes[cnt,1]=x; nodes[cnt,2]=y; nodes[cnt,3]=z
    end
    elems = Matrix{Int}(undef, n1*n2*nr, 8)
    e=0
    for k in 1:nr, j in 1:n2, i in 1:n1
        e+=1
        elems[e,:] .= (nid[i,j,k], nid[i+1,j,k], nid[i+1,j+1,k], nid[i,j+1,k],
                       nid[i,j,k+1], nid[i+1,j,k+1], nid[i+1,j+1,k+1], nid[i,j+1,k+1])
    end
    return (nodes=nodes, elems=elems, nid=nid, dims=(n1,n2,nr),
            dl1=dl1, dl2=dl2, xi1s=xi1s, xi2s=xi2s, rs=rs)
end

# =============================================================================
# 2. BI-PERIODIC BLOCH REDUCTION
# =============================================================================

# Build reduction matrix R (3N x 3Nind) for propagation factors lambda1,lambda2.
# Master independent nodes: interior (i in 2..n1, j in 2..n2), face1 (i=1,j in 2..n2),
# face2 (j=1,i in 2..n1), corner (i=1,j=1) -- all k. Plus nodes are slaved.
function build_R(sys::BiHelicalSystem, mesh, lam1, lam2)
    n1,n2,nr = mesh.dims
    nid = mesh.nid
    N = size(mesh.nodes,1)
    dth1 = (2pi/sys.l1)*mesh.dl1
    dth2 = (2pi/sys.l2)*mesh.dl2
    R1m = Rz(dth1); R2m = Rz(dth2)

    # assign each node a "master node" + 3x3 transform T (U_node = T * U_master)
    masterof = zeros(Int, N)
    Tof = [Matrix{ComplexF64}(I,3,3) for _ in 1:N]
    # first, label masters (identity to themselves)
    is_master = falses(N)
    for k in 1:nr+1, j in 1:n2+1, i in 1:n1+1
        nd = nid[i,j,k]
        ii = i; jj = j
        # determine master (i,j) by folding +face onto -face
        mi = (i == n1+1) ? 1 : i
        mj = (j == n2+1) ? 1 : j
        mnode = nid[mi,mj,k]
        masterof[nd] = mnode
        T = Matrix{ComplexF64}(I,3,3)
        if i == n1+1; T = lam1 .* (R1m * T); end
        if j == n2+1; T = lam2 .* (R2m * T); end
        Tof[nd] = T
        is_master[nd] = (i != n1+1) && (j != n2+1)
    end
    # enumerate independent dofs (masters only)
    mcols = zeros(Int, N)   # master node -> column index (node-based)
    nind = 0
    for nd in 1:N
        if is_master[nd]
            nind += 1; mcols[nd] = nind
        end
    end
    # assemble sparse R: dof (3*(nd-1)+a) , a=1..3
    I_=Int[]; J_=Int[]; V=ComplexF64[]
    for nd in 1:N
        m = masterof[nd]; T = Tof[nd]; col0 = 3*(mcols[m]-1)
        rb = 3*(nd-1)
        for a in 1:3, b in 1:3
            if T[a,b] != 0
                push!(I_, rb+a); push!(J_, col0+b); push!(V, T[a,b])
            end
        end
    end
    R = sparse(I_, J_, V, 3N, 3*nind)
    return R
end

# =============================================================================
# 3. HEX8 FE ASSEMBLY
# =============================================================================

function assemble_cyl(mesh; E, nu, rho)
    mat = ElasticMaterial(3; E=E, ν=nu, ρ=rho)
    geom = precompute_geometric_data(:Hex8, 2, 3, mesh.elems, mesh.nodes, mat)
    asm = assemble_KMF(mesh.elems, mesh.nodes, mat, 3, geom; compute_mass=:consistent)
    return sparse(asm.K), sparse(asm.M)
end

# =============================================================================
# 4. REDUCED SHIFT-INVERT EIGENSOLVER
# =============================================================================

# Shift-invert operator (Kr - sigma Mr)^{-1} Mr.
struct SI{TF}
    F::TF; Mr::SparseMatrixCSC{ComplexF64,Int}; tmp::Vector{ComplexF64}
end
Base.size(s::SI) = size(s.Mr); Base.size(s::SI,i)=size(s.Mr,i); Base.eltype(::SI)=ComplexF64
function LinearAlgebra.mul!(y::AbstractVector, s::SI, x::AbstractVector)
    mul!(s.tmp, s.Mr, x); ldiv!(y, s.F, s.tmp); y
end

# solve reduced eigenproblem at (lambda1,lambda2) -> lowest omega (sparse shift-invert)
function solve_bihelical(sys, K, M, mesh, lam1, lam2; nev=16, sigma=1.0e-4)
    R = build_R(sys, mesh, lam1, lam2)
    Kr = R' * K * R; Mr = R' * M * R
    Kr = (Kr + Kr')/2; Mr = ComplexF64.((Mr + Mr')/2)
    n = size(Kr,1)
    F = lu(Kr - sigma .* Mr)
    op = SI(F, Mr, Vector{ComplexF64}(undef,n))
    decomp,_ = partialschur(op; nev=min(nev,n-2), tol=1e-10, which=:LM)
    theta,_ = partialeigen(decomp)
    w2 = real.(sigma .+ 1.0 ./ theta)
    return sort([sqrt(v) for v in w2 if v > 1e-3])
end
