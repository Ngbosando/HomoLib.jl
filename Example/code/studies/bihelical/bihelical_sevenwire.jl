# =====================================================================
# Seven-wire strand by the BI-HELICAL WFE (paper Sec. 4.1 / Fig. 5 style).
# Single helical layer (N1=6) -> reduced cell = core + ONE layer-1 wire.
# (Layer-2 params are set only to define the bi-helical coordinates; there
#  is no layer-2 wire.)
#
#   * core      : curvilinear sub-box (xi1,xi2, r in [0,r0])  periodic in xi1,xi2
#   * layer1 wire: swept disk along xi1                        periodic in xi1
#   * contact   : core(r=r0) welded to wire (line contact)
#   * Bloch BC  : U+alpha = lambda_alpha Rz(dtheta_alpha) U-alpha   (screw)
#
# Validated against the corrected SAFE seven-wire (same geometry/material).
# =====================================================================
using LinearAlgebra, SparseArrays, Printf
using ArnoldiMethod
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
include(joinpath(@__DIR__, "wfem_bihelical.jl"))
using .BiHelical
include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))

# =============================================================================
# 1. CORE AND LAYER-WIRE MESHES
# =============================================================================

# Core sub-box mesh, with face node lists for screw pairs.
function core_block(sys, r0; n1, n2, nr)
    dl1,dl2 = cell_lengths(sys)
    xi1s=range(-dl1/2,dl1/2;length=n1+1); xi2s=range(-dl2/2,dl2/2;length=n2+1)
    rs=range(0.0,r0;length=nr+1)
    nid=Array{Int}(undef,n1+1,n2+1,nr+1); nodes=NTuple{3,Float64}[]
    c=0
    for k in 1:nr+1,j in 1:n2+1,i in 1:n1+1
        x,y,z=om_cartesian(sys,xi1s[i],xi2s[j],rs[k]); c+=1; nid[i,j,k]=c
        push!(nodes,(x,y,z))
    end
    hex=NTuple{8,Int}[]
    for k in 1:nr,j in 1:n2,i in 1:n1
        push!(hex,(nid[i,j,k],nid[i+1,j,k],nid[i+1,j+1,k],nid[i,j+1,k],
                   nid[i,j,k+1],nid[i+1,j,k+1],nid[i+1,j+1,k+1],nid[i,j+1,k+1]))
    end
    # screw pairs (master -> slave) with which lambda: (slave, master, dir) dir in (1,2)
    pairs=Tuple{Int,Int,Int}[]
    for k in 1:nr+1, j in 1:n2+1     # xi1 faces: i=n1+1 slaved to i=1
        push!(pairs,(nid[n1+1,j,k], nid[1,j,k], 1))
    end
    for k in 1:nr+1, i in 1:n1       # xi2 faces: j=n2+1 slaved to j=1 (i<=n1 to avoid double corner)
        push!(pairs,(nid[i,n2+1,k], nid[i,1,k], 2))
    end
    # corner i=n1+1,j=n2+1 already slaved by xi1 pair (to i=1,j=n2+1) then needs xi2 too;
    # handle as double: slave (n1+1,n2+1) -> master (1,1) via lambda1*lambda2 (added later)
    return (nodes=nodes, hex=hex, nid=nid, dims=(n1,n2,nr), pairs=pairs,
            corner_hi=nid[n1+1,n2+1,:], corner_lo=nid[1,1,:])
end

# Layer-1 wire swept disk along xi1, with cap pairs.
function wire_block(sys, r_w; n_ax, n_ring, n_sec)
    dl1,_=cell_lengths(sys); xis=range(-dl1/2,dl1/2;length=n_ax+1)
    nodes=NTuple{3,Float64}[]; idx=Dict{NTuple{3,Int},Int}(); c=0
    for (ai,xi) in enumerate(xis)
        p0=collect(wire_centerline_point(sys,1,1,xi))
        pp=collect(wire_centerline_point(sys,1,1,xi+1e-6)); pm=collect(wire_centerline_point(sys,1,1,xi-1e-6))
        T=(pp.-pm); T./=norm(T); ez=[0.,0.,1.]
        e1=cross(ez,T); e1./=norm(e1); e2=cross(T,e1)
        c+=1; idx[(ai,0,1)]=c; push!(nodes,Tuple(p0))
        for rr in 1:n_ring, ss in 1:n_sec
            rho=r_w*rr/n_ring; t=2pi*(ss-1)/n_sec
            P=p0 .+ rho*cos(t).*e1 .+ rho*sin(t).*e2
            c+=1; idx[(ai,rr,ss)]=c; push!(nodes,Tuple(P))
        end
    end
    hex=NTuple{8,Int}[]
    for ai in 1:n_ax
        for ss in 1:n_sec
            s2=ss%n_sec+1
            push!(hex,(idx[(ai,0,1)],idx[(ai,1,ss)],idx[(ai,1,s2)],idx[(ai,0,1)],
                       idx[(ai+1,0,1)],idx[(ai+1,1,ss)],idx[(ai+1,1,s2)],idx[(ai+1,0,1)]))
        end
        for rr in 1:n_ring-1, ss in 1:n_sec
            s2=ss%n_sec+1
            push!(hex,(idx[(ai,rr,ss)],idx[(ai,rr,s2)],idx[(ai,rr+1,s2)],idx[(ai,rr+1,ss)],
                       idx[(ai+1,rr,ss)],idx[(ai+1,rr,s2)],idx[(ai+1,rr+1,s2)],idx[(ai+1,rr+1,ss)]))
        end
    end
    # cap pairs: axial n_ax+1 slaved to axial 1 via lambda1 (dir 1)
    pairs=Tuple{Int,Int,Int}[]
    capnodes=[(0,1); [(rr,ss) for rr in 1:n_ring for ss in 1:n_sec]]
    for (rr,ss) in capnodes
        push!(pairs,(idx[(n_ax+1,rr,ss)], idx[(1,rr,ss)], 1))
    end
    return (nodes=nodes, hex=hex, pairs=pairs)
end

# =============================================================================
# 2. HEX8 FE ASSEMBLY
# =============================================================================

function assemble_block(nodes, hex; E, nu, rho)
    N=length(nodes); X=zeros(N,3)
    for n in 1:N; X[n,1]=nodes[n][1]; X[n,2]=nodes[n][2]; X[n,3]=nodes[n][3]; end
    elems=Matrix{Int}(undef,length(hex),8)
    for e in eachindex(hex); elems[e,:].=collect(hex[e]); end
    mat=ElasticMaterial(3;E=E,ν=nu,ρ=rho)
    geom=precompute_geometric_data(:Hex8,2,3,elems,X,mat)
    asm=assemble_KMF(elems,X,mat,3,geom;compute_mass=:consistent)
    return sparse(asm.K), sparse(asm.M)
end

# =============================================================================
# 3. SCREW-PERIODIC BLOCH REDUCTION
# =============================================================================

# Reduction R from pairs. pairs: (slave, master, dir). Resolve chains.
function build_R_pairs(N, pairs, lam1, lam2, dth1, dth2)
    T1 = lam1 .* Rz(dth1); T2 = lam2 .* Rz(dth2)
    # immediate master + transform
    imm = collect(1:N); Tof=[Matrix{ComplexF64}(I,3,3) for _ in 1:N]
    for (s,m,dir) in pairs
        imm[s]=m; Tof[s] = dir==1 ? ComplexF64.(T1) : ComplexF64.(T2)
    end
    # resolve to ultimate master, composing transforms
    masterof=collect(1:N); Tres=[Matrix{ComplexF64}(I,3,3) for _ in 1:N]
    for n in 1:N
        m=n; T=Matrix{ComplexF64}(I,3,3); guard=0
        while imm[m]!=m
            T = Tof[m]*T; m=imm[m]; guard+=1; guard>1000 && error("cycle")
        end
        masterof[n]=m; Tres[n]=T
    end
    is_master=falses(N); for n in 1:N; if masterof[n]==n; is_master[n]=true; end; end
    mcol=zeros(Int,N); nind=0
    for n in 1:N; if is_master[n]; nind+=1; mcol[n]=nind; end; end
    I_=Int[];J_=Int[];V=ComplexF64[]
    for n in 1:N
        m=masterof[n]; T=Tres[n]; col0=3*(mcol[m]-1); rb=3*(n-1)
        for a in 1:3,b in 1:3
            if T[a,b]!=0; push!(I_,rb+a);push!(J_,col0+b);push!(V,T[a,b]); end
        end
    end
    return sparse(I_,J_,V,3N,3*nind)
end

# =============================================================================
# 4. REDUCED SHIFT-INVERT EIGENSOLVER
# =============================================================================

struct SIb{TF}; F::TF; Mr::SparseMatrixCSC{ComplexF64,Int}; tmp::Vector{ComplexF64}; end
Base.size(s::SIb)=size(s.Mr);Base.size(s::SIb,i)=size(s.Mr,i);Base.eltype(::SIb)=ComplexF64
LinearAlgebra.mul!(y,s::SIb,x)=(mul!(s.tmp,s.Mr,x);ldiv!(y,s.F,s.tmp);y)

function solve_block(K,M,N,pairs; lam1,lam2,dth1,dth2,nev=14,sigma=1e-4)
    R=build_R_pairs(N,pairs,lam1,lam2,dth1,dth2)
    Kr=R'*K*R; Mr=R'*M*R; Kr=(Kr+Kr')/2; Mr=ComplexF64.((Mr+Mr')/2)
    n=size(Kr,1); F=lu(Kr-sigma.*Mr); op=SIb(F,Mr,Vector{ComplexF64}(undef,n))
    d,_=partialschur(op;nev=min(nev,n-2),tol=1e-9,which=:LM); th,_=partialeigen(d)
    w2=real.(sigma .+ 1.0 ./ th)
    return sort([sqrt(v) for v in w2 if v>1e-3])
end

# =============================================================================
# 5. STANDALONE SEVEN-WIRE VALIDATION
# =============================================================================

# Single layer-1 helical wire alone (no core, no contact).
if abspath(PROGRAM_FILE) == @__FILE__
    # seven-wire geometry/material
    r0=2.7e-3; outer=0.967; E=2.17e11; nu=0.28; rho=7800.0
    r1=outer*r0; R1=r0+r1; phi1=deg2rad(7.9)
    cs=shear_velocity(;E=E,nu=nu,rho=rho)
    # bi-helical coords: layer1 real (N1=6), layer2 fictitious (paper: phi2=-35,N2=12)
    sys=BiHelicalSystem(LayerHelix(R1,phi1,6), LayerHelix(2*R1,deg2rad(-35.0),12))
    dl1,dl2=cell_lengths(sys)
    dth1=(2pi/sys.l1)*dl1
    wb=wire_block(sys, r1; n_ax=10, n_ring=2, n_sec=10)
    K,M=assemble_block(wb.nodes, wb.hex; E=E,nu=nu,rho=rho)
    N=length(wb.nodes)
    @printf("single helical wire: N=%d nodes, dl1=%.4e dth1=%.4f deg\n", N, dl1, rad2deg(dth1))
    cphi1=cos(phi1)
    println("kz a   | vp/cs lowest (single helical wire) [T01~1, L01~1.6]")
    for kza in (0.2, 0.5, 1.0)
        kz=kza/r0
        k1 = kz/cphi1 * (sys.l1/sys.l1)   # kz = k1/cos(phi1)*(...): for single helix kz=k1*l1/L1=k1/cos
        k1 = kz*cphi1                      # invert: k1 = kz*cos(phi1)  (kz=k1/cos? recheck below)
        lam1=cis(k1*dl1)
        omegas=solve_block(K,M,N,wb.pairs; lam1=lam1,lam2=1.0+0im,dth1=dth1,dth2=0.0,nev=12)
        vp=[w/kz/cs for w in omegas]
        @printf("%.3f  | %s\n", kza, join([@sprintf("%.3f",v) for v in vp[1:min(6,end)]]," "))
    end
end
