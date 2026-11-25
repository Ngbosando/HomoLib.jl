# FRF COMPLETE du fuselage (Fig.12) sur la geometrie CORRIGEE. Assemblage coaxial :
#   P3 (nez, peau) + P4 (portes) -> FE Schur condense ; P1(30)+P2(10) -> WFE-DSM.
# Free-free, charge ±F uy au bord droit, obs norme vitesse anneau, 20-200 Hz.
using LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "fuselage_cell.jl"))
using PeriodicStructures
using PeriodicStructures: periodic_dsm

# =============================================================================
# 1. MATERIAL PARAMETERS AND COMPLETE AIRCRAFT MESH
# =============================================================================

const E=70e9; const NU=0.3; const RHO=2700.0; const ETA=0.01; const R=2.0; const Hh=0.035

# include(joinpath(@__DIR__, "..", "..", "mesh", "article_aircraft_fuselage.jl"))
fr = article_aircraft_fuselage_gmsh(""; radius=R, pitch=0.4, head_length=4.0,
        p1_substructures=30, p4_substructures=4, p2_substructures=10,
        circumferential_divisions=32, doors=true,
        write_mesh=false, show_gui=true)
NODES=fr.nodes; ELEMS=fr.elements; PG=fr.physical_nodes
@printf("[asm] maillage %d noeuds\n", size(NODES,1))
rad(n)=sqrt(NODES[n,2]^2+NODES[n,3]^2); gk(n)=(round(Int,NODES[n,2]*1e5),round(Int,NODES[n,3]*1e5))
vd6(ns)=vcat([[6(n-1)+dd for dd in 1:6] for n in ns]...)
gnode = Dict(gk(n)=>n for n in 1:size(NODES,1))

# =============================================================================
# 2. PERIODIC WFE CELL
# =============================================================================

# Cellule WFE avec interieur = cadre milieu.
c = build_fuselage_cell(; E=E, ν=NU, ρ=RHO); cn=c.nodes
cyzk(n)=(round(Int,cn[n,2]*1e5),round(Int,cn[n,3]*1e5))
fmapC=Dict(cyzk(n)=>n for n in c.ind_FRONT); backC=collect(c.ind_BACK); frontC=[fmapC[cyzk(n)] for n in backC]
dL=vd6(backC); dR=vd6(frontC); dI=vd6(c.ind_I); nLc=length(dL); nIc=length(dI); permC=vcat(dL,dR,dI)
Kc=((1+im*ETA).*ComplexF64.(Matrix(c.K)))[permC,permC]; Mc=ComplexF64.(Matrix(c.M))[permC,permC]
mst=1:2nLc; dii=2nLc+1:2nLc+nIc
cell=(dofL=collect(1:nLc),dofR=collect(nLc+1:2nLc),dofI=collect(dii),KMM=Kc[mst,mst],MMM=Mc[mst,mst],
      KMI=Kc[mst,dii],KIM=Kc[dii,mst],KII=Kc[dii,dii],MMI=Mc[mst,dii],MIM=Mc[dii,mst],MII=Mc[dii,dii],
      KII_factor=factorize(Kc[dii,dii]),params=(L=0.4,))
@printf("[asm] cellule WFE nL=%d interieur=%d\n", nLc, nIc)

# Reflexion gauche-droite pour une coque 6 ddl/noeud propageant selon x.
# Translations: ux change de signe. Rotations (pseudo-vecteurs): theta_x reste,
# theta_y/theta_z changent de signe.
const RSHELL = Diagonal(repeat(ComplexF64[-1, 1, 1, 1, -1, -1], length(backC)))

# =============================================================================
# 3. GLOBAL INTERFACES AND CELL ORDERING
# =============================================================================

# Interfaces (noeuds globaux), apparies a l'ordre cellule par (y,z).
Ia=PG["INTERFACE_P3_P1"]; Ib=PG["INTERFACE_P1_P4"]; Ic=PG["INTERFACE_P4_P2"]; Id=PG["LOADED_RIGHT_END"]
imap(g) = Dict(gk(n)=>n for n in g)
order_like(cellnodes, g) = (M=imap(g); [M[cyzk(n)] for n in cellnodes])   # noeuds globaux dans l'ordre cellule
IaN=order_like(backC,Ia); IbN=order_like(frontC,Ib)          # P1 : BACK->Ia, FRONT->Ib
IcN=order_like(backC,Ic); IdN=order_like(frontC,Id)          # P2 : BACK->Ic, FRONT->Id

# =============================================================================
# 4. FE JUNCTIONS AND SCHUR CONDENSATION
# =============================================================================

# Jonctions FE : extraire region x -> coque -> Schur.
function junction_KM(xlo,xhi,nose)
    cent=[sum(NODES[ELEMS[e,:],1])/4 for e in axes(ELEMS,1)]
    rows=[e for e in axes(ELEMS,1) if xlo-1e-6<=cent[e]<=xhi+1e-6]
    subel=ELEMS[rows,:]; used=sort(unique(vec(subel))); g2l=Dict(g=>i for (i,g) in enumerate(used))
    lel=[g2l[subel[i,j]] for i in axes(subel,1), j in axes(subel,2)]
    function th(e)
        nose && return 0.001
        en=subel[e,:]; rs=[rad(n) for n in en]
        maximum(rs)-minimum(rs)>0.02 || return 0.001
        sk=en[[abs(r-R)<Hh/2 for r in rs]]; isempty(sk) && return 0.001
        (maximum(NODES[sk,1])-minimum(NODES[sk,1]))>1e-6 ? 0.002 : 0.005
    end
    K,M=assemble_shell(lel,NODES[used,:],[th(e) for e in 1:size(subel,1)],E,NU,RHO)
    return K,M,g2l
end
KP3,MP3,g2l3=junction_KM(0.0,4.0,true); KP4,MP4,g2l4=junction_KM(16.0,17.6,false)
IaSkin=[n for n in IaN if abs(rad(n)-R)<Hh/2]                 # nez ne touche que la peau
@printf("[asm] P3 nez %d noeuds, P4 portes %d noeuds\n", size(KP3,1)÷6, size(KP4,1)÷6)
function jschur(K,M,g2l,ifaceN,ω)
    ret=vd6([g2l[g] for g in ifaceN]); D=(1+im*ETA).*ComplexF64.(K).-ω^2 .*ComplexF64.(M)
    intd=setdiff(1:size(D,1),ret)
    return Matrix(D[ret,ret]).-Matrix(D[ret,intd])*(lu(D[intd,intd])\Matrix(D[intd,ret]))
end

# =============================================================================
# 5. LOAD, OBSERVATIONS, AND EXPOSED RINGS
# =============================================================================

# Charge (these Silva 2015, Fig. 4.8) : deux forces verticales opposees sur la
# generatrice HAUTE, decalees axialement -> couple (excite tous les ordres n, y
# compris flexion n=1 ; une pince haut/bas du meme anneau n'excite que n pairs).
# F = +1 N uy en haut de l'anneau x=19.2 (dans P2) ; -1 N uy en haut du bord droit
# x=21.6. Observables : uy aux deux noeuds excites. L'anneau x=19.2 est expose en
# scindant P2 en deux troncons WFE (4 + 6 cellules).
ring(x)=[n for n in 1:size(NODES,1) if abs(NODES[n,1]-x)<1e-6 && (abs(rad(n)-R)<Hh/2 || abs(rad(n)-(R-Hh))<Hh/2)]
Ie=ring(19.2); IeN=order_like(backC,Ie)
skin_top(g)=(cand=[n for n in g if abs(rad(n)-R)<Hh/2]; cand[argmax(NODES[cand,2])])
topE=skin_top(Ie); topD=skin_top(Id)
freeN=unique(vcat(IaN,IbN,IcN,IeN,IdN)); freeD=vd6(freeN); nfree=length(freeD)
pos=Dict(d=>i for (i,d) in enumerate(freeD))
Fc=zeros(ComplexF64,6*size(NODES,1)); Fc[6(topE-1)+2]=1.0; Fc[6(topD-1)+2]=-1.0
obsE=6(topE-1)+2; obsD=6(topD-1)+2
@printf("[asm] couple ±1N uy : noeuds %d (x=19.2, haut) / %d (x=21.6, haut) | %d DOF libres\n",
        topE, topD, nfree)

# =============================================================================
# 6. COUPLED WFE-DSM AND FE DYNAMIC MATRIX
# =============================================================================

# cond(Phiq)~1e4 a TOUTES les frequences pour cette cellule coque (nombreux modes
# evanescents d'ordre eleve) : le seuil par defaut (1e3) du garde-fou cut-on de
# periodic_dsm declencherait les 5 nudges a chaque appel (5x plus lent) et
# renverrait la DSM evaluee a ω(1+3e-3) -> resonances des troncons decalees de
# 0.3% par rapport aux jonctions. Avec 1e6 : nudge seulement aux vraies
# degenerescences ; verifie = FE complet meme maillage a ~1e-6 pres (20-200 Hz).
const CONDTOL = 1e6
Dff=zeros(ComplexF64,nfree,nfree)
function global_Dff!(ω)                             # assemblage dense direct (leger en memoire)
    fill!(Dff,0)
    add!(D,gd)=(li=[pos[g] for g in gd];
        for a in eachindex(li), b in eachindex(li)
            Dff[li[a],li[b]] += D[a,b]
        end)
    add!(periodic_dsm(cell,ω,30;symmetry=RSHELL,cond_tol=CONDTOL), vcat(vd6(IaN),vd6(IbN)))  # P1
    add!(periodic_dsm(cell,ω,4;symmetry=RSHELL,cond_tol=CONDTOL), vcat(vd6(IcN),vd6(IeN)))   # P2a 17.6->19.2
    add!(periodic_dsm(cell,ω,6;symmetry=RSHELL,cond_tol=CONDTOL), vcat(vd6(IeN),vd6(IdN)))   # P2b 19.2->21.6
    add!(jschur(KP3,MP3,g2l3,IaSkin,ω), vd6(IaSkin))                           # nez
    add!(jschur(KP4,MP4,g2l4,vcat(Ib,Ic),ω), vd6(vcat(Ib,Ic)))                # portes
    return Dff
end

# =============================================================================
# 7. COMPLETE FRF SWEEP AND NUMERICAL EXPORT
# =============================================================================

const FUS_WFEM_DF = 0.5                            # article : 0.2 Hz (pics eta*f ~0.2-2 Hz)
freqs = collect(20.0:FUS_WFEM_DF:200.0)
vp=fill(NaN,length(freqs)); vb=fill(NaN,length(freqs)); t0=time()
iE=pos[obsE]; iD=pos[obsD]; Ff=Fc[freeD]
figd=joinpath(@__DIR__,"figure","fig12")
digpath=joinpath(@__DIR__,"figure","digitized","aircraft_figure12_digitized.csv")
mkpath(figd)
open(joinpath(figd,"fuselage_frf_full.csv"),"w") do io
    println(io,"frequency_Hz,uy_x19.2_dB,uy_x21.6_dB"); flush(io)
    for (i,f) in enumerate(freqs)
        ω=2π*f
        q=lu!(global_Dff!(ω))\Ff
        vp[i]=20*log10(ω*abs(q[iE])); vb[i]=20*log10(ω*abs(q[iD]))   # uy aux 2 noeuds excites
        println(io,f,",",vp[i],",",vb[i]); flush(io)                 # ecriture incrementale
        i%20==0 && @printf("   f=%.1f (%d/%d) %.0fs\n",f,i,length(freqs),time()-t0)
    end
end
@printf("[asm] %d freqs %.0fs | uy(19.2) %.1f..%.1f | uy(21.6) %.1f..%.1f dB\n",
        length(freqs),time()-t0,minimum(vp),maximum(vp),minimum(vb),maximum(vb))

# =============================================================================
# 8. DIGITIZED-REFERENCE PNG
# =============================================================================

const FUS_WFEM_SAVE_PLOT = true
if FUS_WFEM_SAVE_PLOT
    using CairoMakie; af=Float64[];av=Float64[]
    for ln in Iterators.drop(eachline(digpath),1)
        p=split(ln,","); (length(p)>=4 && !isempty(p[3]) && !isempty(p[4]))||continue
        push!(af,parse(Float64,p[3]));push!(av,parse(Float64,p[4])) end
    o=sortperm(af); fig=Figure(size=(950,500),fontsize=14)
    ax=Axis(fig[1,1];xlabel="Frequency [Hz]",ylabel="Velocity y [dB]",
            title="Fuselage Fig.12a — WFE-DSM, couple vertical haut x=19.2/x=21.6")
    lines!(ax,af[o],av[o];color=:black,label="FE article (digitise)")
    lines!(ax,freqs,vp;color=(:dodgerblue,0.9),linewidth=1.4,label="WFE-DSM uy excite x=19.2")
    lines!(ax,freqs,vb;color=(:orangered,0.8),linewidth=1.2,label="WFE-DSM uy excite x=21.6")
    axislegend(ax;position=:rb);xlims!(ax,20,200);save(joinpath(figd,"fuselage_frf_full.png"),fig);println("-> fig")
end
