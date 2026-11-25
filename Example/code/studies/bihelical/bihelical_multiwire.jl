# =====================================================================
# Bi-helical multi-wire unit cell meshing (Stage: multi-wire).
# Three structured sub-domains inside one bi-helical cell:
#   * core  : curvilinear sub-box (xi1,xi2, r in [0,r0])      -> periodic in xi1 AND xi2
#   * layer1 wire : disk (radius r1) swept along xi1          -> periodic in xi1 (end caps)
#   * layer2 wire : disk (radius r2) swept along xi2          -> periodic in xi2 (end caps)
# Each wire cross-section is built in its Serret-Frenet frame (circular),
# then mapped to Cartesian, so opposite end caps match by the screw rotation.
# This file: geometry + mesh assembly of node sets; visual check first.
# =====================================================================
using LinearAlgebra, Printf
include(joinpath(@__DIR__, "wfem_bihelical.jl"))
using .BiHelical

# =============================================================================
# 1. CORE HEX8 SUBDOMAIN
# =============================================================================

# Core sub-box mesh: (xi1,xi2,r in [0,r0]).
function mesh_core(sys, r0; n1, n2, nr)
    dl1,dl2 = cell_lengths(sys)
    xi1s=range(-dl1/2,dl1/2;length=n1+1); xi2s=range(-dl2/2,dl2/2;length=n2+1)
    rs=range(0.0,r0;length=nr+1)
    nid=Array{Int}(undef,n1+1,n2+1,nr+1); coords=NTuple{3,Float64}[]; xinfo=NTuple{3,Float64}[]
    c=0
    for k in 1:nr+1, j in 1:n2+1, i in 1:n1+1
        x,y,z=om_cartesian(sys,xi1s[i],xi2s[j],rs[k]); c+=1; nid[i,j,k]=c
        push!(coords,(x,y,z)); push!(xinfo,(xi1s[i],xi2s[j],rs[k]))
    end
    hex=NTuple{8,Int}[]
    for k in 1:nr,j in 1:n2,i in 1:n1
        push!(hex,(nid[i,j,k],nid[i+1,j,k],nid[i+1,j+1,k],nid[i,j+1,k],
                   nid[i,j,k+1],nid[i+1,j,k+1],nid[i+1,j+1,k+1],nid[i,j+1,k+1]))
    end
    return (coords=coords,hex=hex,xinfo=xinfo,kind=:core)
end

# =============================================================================
# 2. SWEPT-WIRE FRAME AND MESH
# =============================================================================

# Serret-Frenet frame of layer-alpha wire i at parameter xi (finite-diff tangent)
function wire_frame(sys, alpha, i, xi; h=1e-6)
    p0=collect(wire_centerline_point(sys,alpha,i,xi))
    pp=collect(wire_centerline_point(sys,alpha,i,xi+h))
    pm=collect(wire_centerline_point(sys,alpha,i,xi-h))
    T=(pp.-pm); T./=norm(T)
    # normal ~ toward axis (radial component of -d2R/dxi2), use projection
    ez=[0.0,0.0,1.0]
    e1=cross(ez,T); n1=norm(e1); e1 = n1>1e-9 ? e1./n1 : [1.0,0,0]
    e2=cross(T,e1)
    return p0, e1, e2   # cross-section spanned by e1,e2 (perp to T)
end

# --- layer-alpha wire i mesh: polar disk (radius r_w) swept along xi_alpha ---
function mesh_layer_wire(sys, alpha, i, r_w; n_ax, n_ring, n_sec)
    dl1,dl2=cell_lengths(sys); dl = alpha==1 ? dl1 : dl2
    xis=range(-dl/2,dl/2;length=n_ax+1)
    # cross-section polar grid (center + rings*sectors)
    coords=NTuple{3,Float64}[]; xinfo=NTuple{3,Float64}[]
    # node id by (axial a, ring rr (0=center), sector ss)
    idx=Dict{NTuple{3,Int},Int}(); c=0
    for (ai,xi) in enumerate(xis)
        p0,e1,e2=wire_frame(sys,alpha,i,xi)
        # center
        c+=1; idx[(ai,0,1)]=c; push!(coords,Tuple(p0)); push!(xinfo,(alpha==1 ? xi : 0.0, alpha==2 ? xi : 0.0, 0.0))
        for rr in 1:n_ring
            rho=r_w*rr/n_ring
            for ss in 1:n_sec
                t=2pi*(ss-1)/n_sec
                P=p0 .+ rho*cos(t).*e1 .+ rho*sin(t).*e2
                c+=1; idx[(ai,rr,ss)]=c; push!(coords,Tuple(P)); push!(xinfo,(alpha==1 ? xi : 0.0, alpha==2 ? xi : 0.0, rho))
            end
        end
    end
    # hex elements: sweep between axial layers; cross-section quads (ring+sector), center fan
    hex=NTuple{8,Int}[]
    for ai in 1:n_ax
        # inner ring (center to ring1): wedge -> degenerate hex (center repeated)
        for ss in 1:n_sec
            s2 = ss%n_sec+1
            cc=(ai,0,1); cc2=(ai+1,0,1)
            push!(hex,(idx[cc],idx[(ai,1,ss)],idx[(ai,1,s2)],idx[cc],
                       idx[cc2],idx[(ai+1,1,ss)],idx[(ai+1,1,s2)],idx[cc2]))
        end
        for rr in 1:n_ring-1, ss in 1:n_sec
            s2=ss%n_sec+1
            push!(hex,(idx[(ai,rr,ss)],idx[(ai,rr,s2)],idx[(ai,rr+1,s2)],idx[(ai,rr+1,ss)],
                       idx[(ai+1,rr,ss)],idx[(ai+1,rr,s2)],idx[(ai+1,rr+1,s2)],idx[(ai+1,rr+1,ss)]))
        end
    end
    return (coords=coords,hex=hex,xinfo=xinfo,kind=(:layer,alpha,i))
end

# =============================================================================
# 3. STANDALONE GEOMETRY VISUALIZATION
# =============================================================================

if abspath(PROGRAM_FILE) == @__FILE__
    import CairoMakie; const CV=CairoMakie
    r0=1.0; r1=0.5; r2=0.5; delta=0.04
    R1=(r0+r1)-delta; R2=(R1+r1+r2)-delta
    phi1=deg2rad(35.0); phi2=-atan(R2*tan(phi1)/(2*R1))
    sys=BiHelicalSystem(LayerHelix(R1,phi1,6),LayerHelix(R2,phi2,12))
    core=mesh_core(sys,r0;n1=3,n2=3,nr=4)
    w1=mesh_layer_wire(sys,1,1,r1;n_ax=8,n_ring=2,n_sec=8)
    w2=mesh_layer_wire(sys,2,1,r2;n_ax=8,n_ring=2,n_sec=8)
    fig=CV.Figure(size=(820,720))
    ax=CV.Axis3(fig[1,1];title="Cellule bi-hélicoïdale multi-fils : cœur + couche1 + couche2")
    for (m,col) in ((core,(:gray,0.5)),(w1,(:black,0.7)),(w2,(:green,0.7)))
        X=[c[1] for c in m.coords];Y=[c[2] for c in m.coords];Z=[c[3] for c in m.coords]
        CV.scatter!(ax,X,Y,Z;color=col,markersize=5)
    end
    CV.save(joinpath(@__DIR__,"figure","fig7","bihelical_multiwire_cell.png"),fig)
    @printf("core nodes=%d w1 nodes=%d w2 nodes=%d ; saved bihelical_multiwire_cell.png\n",
            length(core.coords),length(w1.coords),length(w2.coords))
end
