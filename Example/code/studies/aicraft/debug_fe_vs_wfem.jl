# Validation : assemblage WFE-DSM vs FE COMPLET sur le meme maillage, a quelques
# frequences. Avec cond_tol=1e6 (voir fuselage_wfem_assembly.jl), l'ecart attendu
# est ~1e-6 sur tous les DOF d'interface. Avec le seuil par defaut (1e3), le
# garde-fou cut-on de periodic_dsm nudge ω de +0.3% a chaque frequence (cond(Phiq)
# ~1e4 en permanence pour cette cellule coque) -> ecart ~1e-1 pres des resonances.
using LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "fuselage_cell.jl"))
using PeriodicStructures
using PeriodicStructures: periodic_dsm

# =============================================================================
# 1. MATERIAL PARAMETERS AND VALIDATION MESH
# =============================================================================

const E=70e9; const NU=0.3; const RHO=2700.0; const ETA=0.01; const R=2.0; const Hh=0.035

fr = article_aircraft_fuselage_gmsh(""; radius=R, pitch=0.4, head_length=4.0,
        p1_substructures=30, p4_substructures=4, p2_substructures=10,
        circumferential_divisions=32, doors=true, write_mesh=false, show_gui=false)
NODES=fr.nodes; ELEMS=fr.elements; PG=fr.physical_nodes; nn=size(NODES,1)
rad(n)=sqrt(NODES[n,2]^2+NODES[n,3]^2); gk(n)=(round(Int,NODES[n,2]*1e5),round(Int,NODES[n,3]*1e5))
vd6(ns)=vcat([[6(n-1)+dd for dd in 1:6] for n in ns]...)

# =============================================================================
# 2. COMPLETE FE REFERENCE
# =============================================================================

# FE complet avec la meme regle d'epaisseur que fuselage_frf_FE.jl.
function th_global(e)
    en=ELEMS[e,:]
    sum(NODES[en,1])/4 <= 4.0+1e-9 && return 0.001
    rs=[rad(n) for n in en]
    maximum(rs)-minimum(rs)>0.02 || return 0.001
    sk=en[[abs(r-R)<Hh/2 for r in rs]]; isempty(sk) && return 0.001
    (maximum(NODES[sk,1])-minimum(NODES[sk,1]))>1e-6 ? 0.002 : 0.005
end
Kg,Mg = assemble_shell(ELEMS,NODES,[th_global(e) for e in eachindex(1:size(ELEMS,1))],E,NU,RHO)
@printf("[chk] FE complet %d DOF\n", size(Kg,1))

# =============================================================================
# 3. PERIODIC WFE CELL AND INTERFACES
# =============================================================================

# Cellule WFE et interfaces identiques a fuselage_wfem_assembly.jl.
c = build_fuselage_cell(; E=E, ν=NU, ρ=RHO); cn=c.nodes
cyzk(n)=(round(Int,cn[n,2]*1e5),round(Int,cn[n,3]*1e5))
fmapC=Dict(cyzk(n)=>n for n in c.ind_FRONT); backC=collect(c.ind_BACK); frontC=[fmapC[cyzk(n)] for n in backC]
dL=vd6(backC); dR=vd6(frontC); dI=vd6(c.ind_I); nLc=length(dL); nIc=length(dI); permC=vcat(dL,dR,dI)
Kc=((1+im*ETA).*ComplexF64.(Matrix(c.K)))[permC,permC]; Mc=ComplexF64.(Matrix(c.M))[permC,permC]
mst=1:2nLc; dii=2nLc+1:2nLc+nIc
cell=(dofL=collect(1:nLc),dofR=collect(nLc+1:2nLc),dofI=collect(dii),KMM=Kc[mst,mst],MMM=Mc[mst,mst],
      KMI=Kc[mst,dii],KIM=Kc[dii,mst],KII=Kc[dii,dii],MMI=Mc[mst,dii],MIM=Mc[dii,mst],MII=Mc[dii,dii],
      KII_factor=factorize(Kc[dii,dii]),params=(L=0.4,))
RSHELL = Diagonal(repeat(ComplexF64[-1, 1, 1, 1, -1, -1], length(backC)))

Ia=PG["INTERFACE_P3_P1"]; Ib=PG["INTERFACE_P1_P4"]; Ic=PG["INTERFACE_P4_P2"]; Id=PG["LOADED_RIGHT_END"]
imap(g) = Dict(gk(n)=>n for n in g)
order_like(cellnodes, g) = (M=imap(g); [M[cyzk(n)] for n in cellnodes])
IaN=order_like(backC,Ia); IbN=order_like(frontC,Ib)
IcN=order_like(backC,Ic); IdN=order_like(frontC,Id)

# =============================================================================
# 4. FE JUNCTIONS AND SCHUR CONDENSATION
# =============================================================================

function junction_KM(xlo,xhi,nose)
    cent=[sum(NODES[ELEMS[e,:],1])/4 for e in eachindex(1:size(ELEMS,1))]
    rows=[e for e in eachindex(cent) if xlo-1e-6<=cent[e]<=xhi+1e-6]
    subel=ELEMS[rows,:]; used=sort(unique(vec(subel))); g2l=Dict(g=>i for (i,g) in enumerate(used))
    lel=[g2l[subel[i,j]] for i in eachindex(1:size(subel,1)), j in eachindex(1:size(subel,2))]
    function th(e)
        nose && return 0.001
        en=subel[e,:]; rs=[rad(n) for n in en]
        maximum(rs)-minimum(rs)>0.02 || return 0.001
        sk=en[[abs(r-R)<Hh/2 for r in rs]]; isempty(sk) && return 0.001
        (maximum(NODES[sk,1])-minimum(NODES[sk,1]))>1e-6 ? 0.002 : 0.005
    end
    K,M=assemble_shell(lel,NODES[used,:],[th(e) for e in eachindex(1:size(subel,1))],E,NU,RHO)
    return K,M,g2l
end
KP3,MP3,g2l3=junction_KM(0.0,4.0,true); KP4,MP4,g2l4=junction_KM(16.0,17.6,false)
IaSkin=[n for n in IaN if abs(rad(n)-R)<Hh/2]
function jschur(K,M,g2l,ifaceN,ω)
    ret=vd6([g2l[g] for g in ifaceN]); D=(1+im*ETA).*ComplexF64.(K).-ω^2 .*ComplexF64.(M)
    intd=setdiff(eachindex(1:size(D,1)),ret)
    return Matrix(D[ret,ret]).-Matrix(D[ret,intd])*(lu(D[intd,intd])\Matrix(D[intd,ret]))
end

# =============================================================================
# 5. LOAD AND GLOBAL WFE-DSM ASSEMBLY
# =============================================================================

skId=[n for n in Id if abs(rad(n)-R)<Hh/2]; topn=skId[argmax(NODES[skId,2])]; botn=skId[argmin(NODES[skId,2])]
freeN=unique(vcat(IaN,IbN,IcN,IdN)); freeD=vd6(freeN)
Fpinch=zeros(ComplexF64,6nn); Fpinch[6(topn-1)+2]=1.0; Fpinch[6(botn-1)+2]=-1.0
obs1=6(topn-1)+2

function global_D(ω; condtol)
    Is=Int[];Js=Int[];Vs=ComplexF64[]
    function add!(D,gd)
        for a in eachindex(gd), b in eachindex(gd)
            push!(Is, gd[a])
            push!(Js, gd[b])
            push!(Vs, D[a,b])
        end
    end
    add!(periodic_dsm(cell,ω,30;symmetry=RSHELL,cond_tol=condtol), vcat(vd6(IaN),vd6(IbN)))
    add!(periodic_dsm(cell,ω,10;symmetry=RSHELL,cond_tol=condtol), vcat(vd6(IcN),vd6(IdN)))
    add!(jschur(KP3,MP3,g2l3,IaSkin,ω), vd6(IaSkin))
    add!(jschur(KP4,MP4,g2l4,vcat(Ib,Ic),ω), vd6(vcat(Ib,Ic)))
    return sparse(Is,Js,Vs,6nn,6nn)
end

# =============================================================================
# 6. FE VERSUS WFE COMPARISON
# =============================================================================

for f in (30.0, 60.0, 100.0, 140.0)
    ω=2π*f
    qfe=lu((1+im*ETA).*ComplexF64.(Kg).-ω^2 .*ComplexF64.(Mg))\Fpinch
    qw=zeros(ComplexF64,6nn); qw[freeD].=lu(global_D(ω;condtol=1e6)[freeD,freeD])\Fpinch[freeD]
    rel=norm(qw[freeD].-qfe[freeD])/norm(qfe[freeD])
    @printf("f=%6.1f Hz | uy(top) FE=% .4e%+.4eim  WFE=% .4e%+.4eim | rel iface=%.3e\n",
            f, real(qfe[obs1]), imag(qfe[obs1]), real(qw[obs1]), imag(qw[obs1]), rel)
end
