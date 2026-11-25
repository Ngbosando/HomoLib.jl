# =====================================================================
# Bi-helical reduced cell for the 19-wire spiral strand, n2 = 0 series
# (paper Fig. 7b). The reduced cell = core + ONE layer-1 wire + ONE
# layer-2 wire, meshed as a STRUCTURED (xi1,xi2,r) grid mapped to Cartesian
# by the bi-helical map; only hexes whose centroid lies inside a wire are
# kept. Wire interpenetration (delta) makes core/layer1/layer2 share grid
# nodes at contacts (no boolean / no welding). Periodic faces xi_alpha =
# +/- dl_alpha/2 use the validated screw BC  U+a = lambda_a Rz(dtheta_a) U-a.
# =====================================================================
using LinearAlgebra, SparseArrays, Printf
using ArnoldiMethod
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
include(joinpath(@__DIR__, "wfem_bihelical.jl"))
using .BiHelical
include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))

# =============================================================================
# 1. WIRE MEMBERSHIP AND REDUCED-CELL MESH
# =============================================================================

wrap(a) = atan(sin(a), cos(a))   # wrap angle to (-pi,pi]

# distance (perp, approx) from physical point to the phase-0 helix of a layer
function dist_to_helix(x, y, z, R, L)
    r = hypot(x, y); th = atan(y, x)
    a = 2pi * z / L
    return hypot(r - R, R * wrap(th - a))
end

# membership: returns 0=core,1=layer1,2=layer2, or -1 (void)
function wire_member(x, y, z, r0, r1, r2, R1, R2, L1, L2)
    hypot(x, y) <= r0 && return 0
    dist_to_helix(x, y, z, R1, L1) <= r1 && return 1
    dist_to_helix(x, y, z, R2, L2) <= r2 && return 2
    return -1
end

function spiral_reduced_mesh(sys::BiHelicalSystem; r0, r1, r2,
                             n1, n2, nr)
    dl1, dl2 = cell_lengths(sys)
    R1 = sys.layer1.R; R2 = sys.layer2.R; L1 = sys.L1; L2 = sys.L2
    rmax = R2 + r2
    xi1s = collect(range(-dl1/2, dl1/2; length=n1+1))
    xi2s = collect(range(-dl2/2, dl2/2; length=n2+1))
    rs   = collect(range(0.0, rmax; length=nr+1))
    nid = fill(0, n1+1, n2+1, nr+1)        # grid -> global kept node id (0 if unused)
    coords = NTuple{3,Float64}[]
    gridijk = NTuple{3,Int}[]
    # provisional full-grid physical coords
    P = Array{NTuple{3,Float64}}(undef, n1+1, n2+1, nr+1)
    for k in 1:nr+1, j in 1:n2+1, i in 1:n1+1
        P[i,j,k] = om_cartesian(sys, xi1s[i], xi2s[j], rs[k])
    end
    hexes = NTuple{8,Int}[]; hexmat = Int[]
    function getnode!(i,j,k)
        if nid[i,j,k] == 0
            push!(coords, P[i,j,k]); push!(gridijk, (i,j,k)); nid[i,j,k] = length(coords)
        end
        return nid[i,j,k]
    end
    for k in 1:nr, j in 1:n2, i in 1:n1
        # centroid of the 8 corners
        cs = ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
        cx=0.0;cy=0.0;cz=0.0
        for (di,dj,dk) in cs
            p=P[i+di,j+dj,k+dk]; cx+=p[1];cy+=p[2];cz+=p[3]
        end
        cx/=8;cy/=8;cz/=8
        m = wire_member(cx,cy,cz, r0,r1,r2, R1,R2, L1,L2)
        m == -1 && continue
        nodes8 = ntuple(v->begin di,dj,dk=cs[v]; getnode!(i+di,j+dj,k+dk) end, 8)
        push!(hexes, nodes8); push!(hexmat, m)
    end
    return (coords=coords, hexes=hexes, hexmat=hexmat, gridijk=gridijk,
            nid=nid, dims=(n1,n2,nr), dl1=dl1, dl2=dl2)
end

# =============================================================================
# 2. CONNECTIVITY AND HEX8 FE ASSEMBLY
# =============================================================================

# Connectivity check.
function ncomp(hexes, nn)
    adj=[Int[] for _ in 1:nn]
    for h in hexes, a in 1:8, b in 1:8
        a!=b && push!(adj[h[a]], h[b])
    end
    seen=falses(nn); comp=0
    for s in 1:nn
        seen[s] && continue
        comp+=1; st=[s]; seen[s]=true
        while !isempty(st); v=pop!(st); for w in adj[v]; if !seen[w]; seen[w]=true; push!(st,w); end; end; end
    end
    return comp
end

function assemble_spiral(m; E, nu, rho)
    N=length(m.coords); X=zeros(N,3)
    for n in 1:N; X[n,1]=m.coords[n][1]; X[n,2]=m.coords[n][2]; X[n,3]=m.coords[n][3]; end
    el=Matrix{Int}(undef,length(m.hexes),8)
    for e in eachindex(m.hexes); el[e,:].=collect(m.hexes[e]); end
    mat=ElasticMaterial(3;E=E,ν=nu,ρ=rho)
    geom=precompute_geometric_data(:Hex8,2,3,el,X,mat)
    asm=assemble_KMF(el,X,mat,3,geom;compute_mass=:consistent)
    return sparse(asm.K), sparse(asm.M)
end

# =============================================================================
# 3. BI-PERIODIC BLOCH REDUCTION
# =============================================================================

# Reduction R for the kept grid: face xi1=+dl1/2 (i=n1+1) -> i=1 via lam1 Rz(dth1);
# face xi2=+dl2/2 (j=n2+1) -> j=1 via lam2 Rz(dth2); corner lam1 lam2.
function build_R_spiral(sys, m, lam1, lam2)
    n1,n2,nr = m.dims; nid=m.nid; N=length(m.coords)
    dth1=(2pi/sys.l1)*m.dl1; dth2=(2pi/sys.l2)*m.dl2
    R1m=Rz(dth1); R2m=Rz(dth2)
    masterof=collect(1:N); Tof=[Matrix{ComplexF64}(I,3,3) for _ in 1:N]
    is_master=trues(N)
    for nd in 1:N
        (i,j,k)=m.gridijk[nd]
        mi = i==n1+1 ? 1 : i
        mj = j==n2+1 ? 1 : j
        if mi==i && mj==j; continue; end
        mnode = nid[mi,mj,k]
        if mnode==0
            # master not kept (voxelization edge mismatch): leave as own master (free)
            continue
        end
        T=Matrix{ComplexF64}(I,3,3)
        if i==n1+1; T = lam1 .* (R1m*T); end
        if j==n2+1; T = lam2 .* (R2m*T); end
        masterof[nd]=mnode; Tof[nd]=T; is_master[nd]=false
    end
    mcol=zeros(Int,N); nind=0
    for nd in 1:N; if is_master[nd]; nind+=1; mcol[nd]=nind; end; end
    I_=Int[];J_=Int[];V=ComplexF64[]
    for nd in 1:N
        mr=masterof[nd]; T=Tof[nd]; col0=3*(mcol[mr]-1); rb=3*(nd-1)
        for a in 1:3,b in 1:3
            T[a,b]!=0 && (push!(I_,rb+a);push!(J_,col0+b);push!(V,T[a,b]))
        end
    end
    return sparse(I_,J_,V,3N,3*nind)
end

# =============================================================================
# 4. SHIFT-INVERT SOLVER AND ENERGY VELOCITY
# =============================================================================

struct SIs{TF}; F::TF; Mr::SparseMatrixCSC{ComplexF64,Int}; tmp::Vector{ComplexF64}; end
Base.size(s::SIs)=size(s.Mr);Base.size(s::SIs,i)=size(s.Mr,i);Base.eltype(::SIs)=ComplexF64
LinearAlgebra.mul!(y,s::SIs,x)=(mul!(s.tmp,s.Mr,x);ldiv!(y,s.F,s.tmp);y)

# +face dof lists (global dofs of nodes with grid i=n1+1 -> face1; j=n2+1 -> face2)
function face_dofs(m)
    n1,n2,nr=m.dims
    f1=Int[]; f2=Int[]
    for nd in eachindex(m.gridijk)
        (i,j,k)=m.gridijk[nd]
        if i==n1+1; append!(f1, (3nd-2,3nd-1,3nd)); end
        if j==n2+1; append!(f2, (3nd-2,3nd-1,3nd)); end
    end
    return f1, f2
end

# axial energy velocity ve_z/cs for a mode (Sec 3.1): vez=(L1/l1)ve1+(L2/l2)ve2
function mode_vez(sys, K, M, U, omega, dl1, dl2, f1, f2)
    Du = K*U .- (omega^2).*(M*U)          # F = (K - w^2 M) U  (reaction forces)
    E = 0.25*real(dot(U, K*U)) + 0.25*omega^2*real(dot(U, M*U))
    E > 0 || return NaN
    Pi1 = 0.5*real(im*omega*sum(conj(Du[d])*U[d] for d in f1; init=0.0+0im))
    Pi2 = 0.5*real(im*omega*sum(conj(Du[d])*U[d] for d in f2; init=0.0+0im))
    ve1 = Pi1*dl1/E; ve2 = Pi2*dl2/E
    return (sys.L1/sys.l1)*ve1 + (sys.L2/sys.l2)*ve2
end

function solve_spiral(sys,K,M,m,lam1,lam2; nev=20, sigma=1e-4)
    R=build_R_spiral(sys,m,lam1,lam2)
    Kr=R'*K*R; Mr=R'*M*R; Kr=(Kr+Kr')/2; Mr=ComplexF64.((Mr+Mr')/2)
    n=size(Kr,1); F=lu(Kr-sigma.*Mr); op=SIs(F,Mr,Vector{ComplexF64}(undef,n))
    d,_=partialschur(op;nev=min(nev,n-2),tol=1e-9,which=:LM); th,X=partialeigen(d)
    w2=real.(sigma .+ 1.0 ./ th)
    out=Tuple{Float64,Vector{ComplexF64}}[]
    for q in eachindex(w2)
        w2[q]>1e-3 || continue
        push!(out, (sqrt(w2[q]), R*X[:,q]))   # (omega, full Cartesian mode)
    end
    sort!(out, by=x->x[1])
    return out
end

# =============================================================================
# 5. N2-ZERO DISPERSION SWEEP
# =============================================================================

# Sweep k2, k1 from Eq.14 (n2=0); return (Omega, ve/cs).
function n2_zero_dispersion(sys, K, M, m; r0, E, nu, rho, Omega_max=1.0, nk=24, nev=24)
    cs=shear_velocity(;E=E,nu=nu,rho=rho)
    dl1,dl2=cell_lengths(sys); N1=sys.layer1.N; N2=sys.layer2.N
    f1,f2=face_dofs(m)
    Om=Float64[]; Ve=Float64[]
    for k2 in range(1e-3, pi/abs(dl2)*0.98; length=nk)
        k1 = (dl2*N1/(dl1*N2))*k2                 # Eq. 14, n2=0
        kz,_ = kz_ktheta(sys, k1, k2)             # Eq. 12
        abs(kz) > 1e-9 || continue
        modes = try
            solve_spiral(sys,K,M,m, cis(k1*dl1), cis(k2*dl2); nev=nev)
        catch err
            @warn "n2=0 solve failed at k2=$k2" exception=err
            Tuple{Float64,Vector{ComplexF64}}[]
        end
        for (w,U) in modes
            Omega = w*r0/cs
            Omega <= Omega_max || continue
            vez = mode_vez(sys, K, M, U, w, dl1, dl2, f1, f2) / cs
            isfinite(vez) || continue
            push!(Om, Omega); push!(Ve, vez)
        end
    end
    return Om, Ve
end

# =============================================================================
# 6. STANDALONE MESH DIAGNOSTIC
# =============================================================================

if abspath(PROGRAM_FILE) == @__FILE__
    r0=1.0; r1=0.5; r2=0.5; delta=0.04
    R1=(r0+r1)-delta; R2=(R1+r1+r2)-delta
    phi1=deg2rad(35.0); phi2=-atan((6/12)*(R2/R1)*tan(phi1))
    sys=BiHelicalSystem(LayerHelix(R1,phi1,6), LayerHelix(R2,phi2,12))
    m=spiral_reduced_mesh(sys; r0=r0,r1=r1,r2=r2, n1=10,n2=18,nr=20)
    nc=count(==(0),m.hexmat); n1c=count(==(1),m.hexmat); n2c=count(==(2),m.hexmat)
    @printf("reduced cell: nodes=%d hexes=%d (core=%d layer1=%d layer2=%d) comps=%d\n",
            length(m.coords), length(m.hexes), nc,n1c,n2c, ncomp(m.hexes,length(m.coords)))
    @printf("dl1=%.4f dl2=%.4f phi2=%.2f deg\n", m.dl1, m.dl2, rad2deg(phi2))
end
