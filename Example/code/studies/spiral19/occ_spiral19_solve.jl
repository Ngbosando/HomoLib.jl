# =====================================================================
# 19-wire spiral strand, TRANSLATIONAL special case L2=2L1 (paper Sec 4.2,
# Fig 7 reference). OCC boolean-fused mesh (shared contact nodes) + conforming
# periodic Z-faces (setPeriodic) + Bloch-Z (pure translation) WFE.
#
# STATUS / KNOWN BLOCKER:
#   * The OCC boolean FUSE of the 19 helical wires works and gives ONE
#     connected volume (contacts become shared nodes) -- this part is solid.
#   * BUT gmsh setPeriodic FAILS: the OCC fuse does NOT preserve the
#     translational symmetry of the surface PARTITION between the z=0 and
#     z=dz faces (the central core+layer1 region comes out with a different
#     number of bounding curves at each end, e.g. 36 vs 32 / 30 vs 27).
#     Both "fuse-then-cut" and "cut-then-fuse" reproduce the asymmetry.
#   * Consequence: conforming periodic Z-faces cannot be obtained from the
#     boolean cell directly. A symmetry-preserving / structured periodic mesh
#     is required (paper Sec 3.2 handled this with dedicated care).
#   * The bi-helical WFE machinery itself is validated separately on the
#     cylinder (bihelical_wfe.jl) and the single helical wire
#     (bihelical_sevenwire.jl); only this conforming multi-wire periodic mesh
#     remains. run_spiral19() below will error at setPeriodic until fixed.
# =====================================================================
using LinearAlgebra, SparseArrays, Printf
import Gmsh: gmsh
import CairoMakie
const CC = CairoMakie
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
using PeriodicStructures
include(joinpath(@__DIR__, "..", "cable7", "wfem_cable7_twisted.jl"))
include(joinpath(@__DIR__, "..", "..", "mesh", "spiral19_mesh.jl"))
# include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))

# 1. OCC PERIODIC MESH

function mesh_spiral19(; r0=2.7e-3, ratio=0.5, delta_over_r0=0.04, phi1_deg=35.0,
                       N1=6, N2=12, h_over_r0=0.22, margin_frac=0.4)
    g = spiral19_geometry(; r0=r0, r_ratio=ratio,
                          delta_over_r0=delta_over_r0,
                          phi1_deg=phi1_deg, N1=N1, N2=N2)
    dz = g.dz
    h = h_over_r0 * g.r0
    margin = margin_frac * dz
    R2 = g.R2
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0); gmsh.model.add("spiral19"); occ=gmsh.model.occ
        zlo=-margin; zhi=dz+margin
        addw(R,rw,phi,th0)=begin
            L=2pi*R/tan(phi); zs=range(zlo,zhi;length=70)
            pts=[occ.addPoint(R*cos(2pi*z/L+th0),R*sin(2pi*z/L+th0),z,h) for z in zs]
            wire=occ.addWire([occ.addSpline(pts)]); a0=2pi*zlo/L+th0
            Tg=[-R*sin(a0)*(2pi/L),R*cos(a0)*(2pi/L),1.0]; Tg./=sqrt(sum(Tg.^2))
            d=occ.addDisk(R*cos(a0),R*sin(a0),zlo,rw,rw,-1,Tg); occ.addPipe([(2,d)],wire)[1][2]
        end
        vols=[(3,occ.addCylinder(0,0,zlo,0,0,zhi-zlo,g.r0))]
        for w in spiral19_layer_wires(g, 1)
            push!(vols, (3, addw(w.helix_radius, w.radius, w.phi, w.theta)))
        end
        for w in spiral19_layer_wires(g, 2)
            push!(vols, (3, addw(w.helix_radius, w.radius, w.phi, w.theta)))
        end
        occ.synchronize()
        fused,_=occ.fuse([vols[1]],vols[2:end]); occ.synchronize()
        box=occ.addBox(-3R2,-3R2,0.0,6R2,6R2,dz); occ.intersect(fused,[(3,box)]); occ.synchronize()
        # pair z=0 (back) and z=dz (front) surfaces by (x,y) centroid; setPeriodic
        backs=Tuple{Int,Float64,Float64}[]; fronts=Tuple{Int,Float64,Float64}[]
        for (d,t) in gmsh.model.getEntities(2)
            bb=gmsh.model.getBoundingBox(d,t); zc=(bb[3]+bb[6])/2; xc=(bb[1]+bb[4])/2; yc=(bb[2]+bb[5])/2
            if abs(zc)<1e-4*r0; push!(backs,(t,xc,yc))
            elseif abs(zc-dz)<1e-4*r0; push!(fronts,(t,xc,yc)); end
        end
        tr=[1.0,0,0,0, 0,1.0,0,0, 0,0,1.0,dz, 0,0,0,1.0]
        for (ft,fx,fy) in fronts
            bi=argmin([hypot(fx-bx,fy-by) for (_,bx,by) in backs])
            gmsh.model.mesh.setPeriodic(2,[ft],[backs[bi][1]],tr)
        end
        gmsh.option.setNumber("Mesh.MeshSizeMin",h); gmsh.option.setNumber("Mesh.MeshSizeMax",h)
        gmsh.model.mesh.generate(3)
        # nodes
        ntags,ncoords,_=gmsh.model.mesh.getNodes(); nmax=Int(maximum(ntags))
        remap=zeros(Int,nmax); coords=zeros(length(ntags),3)
        for i in eachindex(ntags); remap[Int(ntags[i])]=i; coords[i,:]=ncoords[3i-2:3i]; end
        # tets (type 4)
        etypes,_,enodes=gmsh.model.mesh.getElements(3); conn=Matrix{Int}(undef,0,4)
        for (k,et) in enumerate(etypes); if et==4
            raw=enodes[k]; ne=length(raw)÷4; conn=Matrix{Int}(undef,ne,4)
            for e in 1:ne,j in 1:4; conn[e,j]=remap[Int(raw[4(e-1)+j])]; end
        end; end
        # periodic node pairs (front -> back master)
        frontset=Int[]; backset=Int[]
        for (ft,_,_) in fronts
            ns,nm,_=gmsh.model.mesh.getPeriodicNodes(2,ft)
            for q in eachindex(ns); push!(frontset,remap[Int(ns[q])]); push!(backset,remap[Int(nm[q])]); end
        end
        # dedupe keeping correspondence
        seen=Dict{Int,Int}(); fB=Int[]; bB=Int[]
        for q in eachindex(frontset)
            f=frontset[q]; if !haskey(seen,f); seen[f]=backset[q]; push!(fB,f); push!(bB,backset[q]); end
        end
        onface=falses(size(coords,1)); for n in fB; onface[n]=true; end; for n in bB; onface[n]=true; end
        ind_I=[n for n in 1:size(coords,1) if !onface[n]]
        @printf("[spiral19 mesh] nodes=%d tets=%d BACK/FRONT=%d/%d I=%d dz=%.5g\n",
                size(coords,1),size(conn,1),length(bB),length(fB),length(ind_I),dz)
        return (coords=coords, conn=conn, ind_BACK=bB, ind_FRONT=fB, ind_I=ind_I,
                a=g.r0, L=dz, phi2=g.phi2, geometry=g)
    finally gmsh.finalize() end
end

# 2. TETRAHEDRAL WFEM CELL

# build WFEM cell (Tet4, identity/translational Bloch) from the mesh
function cell_from_tet(m; E=2.17e11, nu=0.28, rho=7800.0)
    mat=ElasticMaterial(3;E=E,ν=nu,ρ=rho)
    geom=precompute_geometric_data(:Tet4,2,3,m.conn,m.coords,mat)
    asm=assemble_KMF(m.conn,m.coords,mat,3,geom;compute_mass=:consistent)
    K=sparse(asm.K); M=sparse(asm.M)
    dpn=3; expand(idx)=vcat([(dpn*(n-1)+1):(dpn*n) for n in idx]...)
    dL=expand(m.ind_BACK); dR=expand(m.ind_FRONT); dI=expand(m.ind_I)
    nL=length(dL);nR=length(dR);nI=length(dI); perm=vcat(dL,dR,dI)
    K=K[perm,perm]; M=M[perm,perm]   # identity transform (pure translation)
    nl=collect(1:nL);nr=collect(nL+1:nL+nR);ni=collect(nL+nR+1:nL+nR+nI); master=vcat(nl,nr)
    cs=shear_velocity(;E=E,nu=nu,rho=rho); cl=long_velocity(;E=E,nu=nu,rho=rho)
    KMM=K[master,master];MMM=M[master,master]
    KMI=nI==0 ? spzeros(length(master),0) : K[master,ni]; KIM=nI==0 ? spzeros(0,length(master)) : K[ni,master]
    KII=nI==0 ? spzeros(0,0) : K[ni,ni]; MMI=nI==0 ? spzeros(length(master),0) : M[master,ni]
    MIM=nI==0 ? spzeros(0,length(master)) : M[ni,master]; MII=nI==0 ? spzeros(0,0) : M[ni,ni]
    return (K=K,M=M,dofL=nl,dofR=nr,dofI=ni,master=master,KMM=KMM,MMM=MMM,KMI=KMI,KIM=KIM,
            KII=KII,MMI=MMI,MIM=MIM,MII=MII,KII_factor=(nI==0 ? nothing : factorize(KII)),
            nodes=m.coords,elements=m.conn,ind_BACK=m.ind_BACK,ind_FRONT=m.ind_FRONT,ind_I=m.ind_I,
            params=(a=m.a,L=m.L,twist_angle=0.0,E=E,nu=nu,rho=rho,cs=cs,cl=cl,
                    n_left=nL,n_right=nR,n_internal=nI))
end

# 3. DISPERSION DRIVER

function run_spiral19(; h_over_r0=0.22, Omega_max=1.0, n_freq=18, nfixed=60, nev=120)
    m=mesh_spiral19(; h_over_r0=h_over_r0)
    cell=cell_from_tet(m)
    @printf("[spiral19] ndof=%d, phi2=%.2f deg\n", 3size(m.coords,1), rad2deg(m.phi2))
    red=reduce_twisted7_cell(cell; reduction=:gbms, Omega_max=Omega_max, nfixed=nfixed,
            fmax_factor=4.0, n_bar=3.0, initial_lcc_modes=200, max_lcc_modes=500, verbose=false)
    disp=PeriodicStructures.compute_dispersion(red.cell; Omega_min=0.02, Omega_max=Omega_max, n_freq=n_freq,
            method=:alvaro_sparse, nev=nev, vg_method=:energy, partial_solver=:auto,
            tol_unit=5e-2, attn_max=1e-3)
    fig=CC.Figure(size=(640,460))
    ax=CC.Axis(fig[1,1];xlabel="ω r₀/cₛ",ylabel="vₑ/cₛ",title="Spiral 19 fils translationnel (Fig.7 réf.)",limits=(0,Omega_max,0,1.8))
    CC.scatter!(ax,disp.Omega,disp.vg;color=(:black,0.5),markersize=5)
    CC.save(joinpath(@__DIR__,"figure","fig7","spiral19_translational.png"),fig)
    println("Saved ", joinpath(@__DIR__, "figure", "fig7", "spiral19_translational.png"),
            " ; points=", length(disp.Omega))
    return (cell=cell, disp=disp)
end

# 4. STANDALONE ENTRY POINT

if abspath(PROGRAM_FILE)==@__FILE__
    run_spiral19()
end
 run_spiral19()