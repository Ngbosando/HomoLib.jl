# Cas ISMA 2014 (Silva-Mencik-Arruda, isma2014_0653, Fig. 5a) : fuselage SANS portes.
# Tete parabolique (C1, Schur FE) + P1 (30 cellules) + P2 (10 cellules) en WFE-DSM.
# "Vertical harmonic point forces acting in opposite directions are applied on the
# interface between the long and the short cylindrical shells" -> pince ±1 N uy en
# haut/bas de l'anneau x=16 m ; observation uy au noeud excite. Bande 10-200 Hz.
# Reference : figure/digitized/isma_figure5a_digitized.csv (courbe FE extraite du PDF vectoriel).
using LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "fuselage_cell.jl"))
using PeriodicStructures
using PeriodicStructures: periodic_dsm

# =============================================================================
# 1. MATERIAL PARAMETERS AND COMPLETE ISMA MESH
# =============================================================================

const E=70e9; const NU=0.3; const RHO=2700.0; const ETA=0.01; const R=2.0; const Hh=0.035

# 40 cellules identiques : p4=1 cellule sans porte sert uniquement a creer le groupe
# physique INTERFACE_P1_P4 a x=16 m (l'anneau charge), p2=9 -> bord droit a x=20 m.
fr = article_aircraft_fuselage_gmsh(""; radius=R, pitch=0.4, head_length=4.0,
        p1_substructures=30, p4_substructures=1, p2_substructures=9,
        circumferential_divisions=32, doors=false, door_length=0.2,   # inutilise (doors=false)
        write_mesh=false, show_gui=true)
NODES=fr.nodes; ELEMS=fr.elements; PG=fr.physical_nodes; nn=size(NODES,1)
@printf("[isma] maillage %d noeuds = %d DOF (article : 30150)\n", nn, 6nn)
rad(n)=sqrt(NODES[n,2]^2+NODES[n,3]^2); gk(n)=(round(Int,NODES[n,2]*1e5),round(Int,NODES[n,3]*1e5))
vd6(ns)=vcat([[6(n-1)+dd for dd in 1:6] for n in ns]...)

# =============================================================================
# 2. PERIODIC WFE CELL
# =============================================================================

# Raidisseurs ISMA : cadres 50 mm / stringers 20 mm ("thicknesses of 50 mm and 20 mm").
# NB: structure DIFFERENTE du cas IJNME (5/2 mm) — les deux papiers decrivent deux
# fuselages distincts. Les epaisseurs sont explicites ci-dessous.
const TSTR = 0.020
const TFRAME = 0.050
c = build_fuselage_cell(; E=E, ν=NU, ρ=RHO, t_str=TSTR, t_frame=TFRAME); cn=c.nodes
@printf("[isma] raidisseurs : stringers t=%g m, cadres t=%g m\n", TSTR, TFRAME)
cyzk(n)=(round(Int,cn[n,2]*1e5),round(Int,cn[n,3]*1e5))
fmapC=Dict(cyzk(n)=>n for n in c.ind_FRONT); backC=collect(c.ind_BACK); frontC=[fmapC[cyzk(n)] for n in backC]
dL=vd6(backC); dR=vd6(frontC); dI=vd6(c.ind_I); nLc=length(dL); nIc=length(dI); permC=vcat(dL,dR,dI)
Kc=((1+im*ETA).*ComplexF64.(Matrix(c.K)))[permC,permC]; Mc=ComplexF64.(Matrix(c.M))[permC,permC]
mst=1:2nLc; dii=2nLc+1:2nLc+nIc
cell=(dofL=collect(1:nLc),dofR=collect(nLc+1:2nLc),dofI=collect(dii),KMM=Kc[mst,mst],MMM=Mc[mst,mst],
      KMI=Kc[mst,dii],KIM=Kc[dii,mst],KII=Kc[dii,dii],MMI=Mc[mst,dii],MIM=Mc[dii,mst],MII=Mc[dii,dii],
      KII_factor=factorize(Kc[dii,dii]),params=(L=0.4,))
RSHELL = Diagonal(repeat(ComplexF64[-1, 1, 1, 1, -1, -1], length(backC)))
@printf("[isma] cellule nL=%d interieur=%d (article : 288/384)\n", nLc, nIc)

# =============================================================================
# 3. GLOBAL INTERFACES AND CELL ORDERING
# =============================================================================

# Interfaces : Ia (tete/P1, x=4), Ib (P1/P2, x=16, chargee), Id (bord droit, x=20).
Ia=PG["INTERFACE_P3_P1"]; Ib=PG["INTERFACE_P1_P4"]; Id=PG["LOADED_RIGHT_END"]
imap(g) = Dict(gk(n)=>n for n in g)
order_like(cellnodes, g) = (M=imap(g); [M[cyzk(n)] for n in cellnodes])
IaN=order_like(backC,Ia); IbNr=order_like(frontC,Ib)   # P1 : BACK->Ia, FRONT->Ib
IbNl=order_like(backC,Ib); IdN=order_like(frontC,Id)   # P2 : BACK->Ib, FRONT->Id

# =============================================================================
# 4. FE HEAD AND SCHUR CONDENSATION
# =============================================================================

# Tete : Schur FE sur l'anneau peau de Ia.
function junction_KM(xlo,xhi)
    cent=[sum(NODES[ELEMS[e,:],1])/4 for e in eachindex(ELEMS)]
    rows=[e for e in eachindex(ELEMS) if xlo-1e-6<=cent[e]<=xhi+1e-6]
    subel=ELEMS[rows,:]; used=sort(unique(vec(subel))); g2l=Dict(g=>i for (i,g) in enumerate(used))
    lel=[g2l[subel[i,j]] for i in axes(subel,1), j in axes(subel,2)]
    K,M=assemble_shell(lel,NODES[used,:],fill(0.001,size(subel,1)),E,NU,RHO)
    return K,M,g2l
end
KP3,MP3,g2l3=junction_KM(0.0,4.0)
IaSkin=[n for n in IaN if abs(rad(n)-R)<Hh/2]
@printf("[isma] tete %d noeuds = %d DOF (article : 3174)\n", size(KP3,1)÷6, size(KP3,1))
function jschur(K,M,g2l,ifaceN,ω)
    ret=vd6([g2l[g] for g in ifaceN]); D=(1+im*ETA).*ComplexF64.(K).-ω^2 .*ComplexF64.(M)
    intd=setdiff(1:size(D,1),ret)
    return Matrix(D[ret,ret]).-Matrix(D[ret,intd])*(lu(D[intd,intd])\Matrix(D[intd,ret]))
end

# =============================================================================
# 5. LOAD, OBSERVATION, AND EXPOSED RINGS
# =============================================================================

# Charge : deux forces verticales opposees, decalees d'une cellule, cote haut
# (lecture Fig. 3 ISMA / Fig. 9 IJNME ; une pince symetrique haut/bas du meme anneau
# n'excite que les ordres circonferentiels pairs -> spectre trop clairseme, verifie).
# Pour exposer l'anneau x=16.4, P2 est assemble en deux troncons WFE (1 + 9 cellules).
Ic=PG["INTERFACE_P4_P2"]                             # x=16.4 (p4 = 1 cellule sans porte)
IcN=order_like(backC,Ic)
skin_at(g,ysgn)=(cand=[n for n in g if abs(rad(n)-R)<Hh/2]; cand[argmax(ysgn .* NODES[cand,2])])
topn=skin_at(Ib,1); topn2=skin_at(Ic,1)
F=zeros(ComplexF64,6nn); F[6(topn-1)+2]=-1.0; F[6(topn2-1)+2]=1.0   # couple haut x16 / haut x16.4
obs=6(topn-1)+2
freeN=unique(vcat(IaN,IbNl,IcN,IdN)); freeD=vd6(freeN); nfree=length(freeD)
pos=Dict(d=>i for (i,d) in enumerate(freeD))
@printf("[isma] couple ±1N uy noeuds %d (x=16.0) / %d (x=16.4) | obs uy noeud %d | %d DOF libres\n",
        topn, topn2, topn, nfree)

# =============================================================================
# 6. COUPLED WFE-DSM AND FE DYNAMIC MATRIX
# =============================================================================

const CONDTOL = 1e6   # cf. fuselage_wfem_assembly.jl : cond(Phiq)~1e4 nominal pour cette cellule
Dff=zeros(ComplexF64,nfree,nfree)
function global_Dff!(ω)                               # assemblage dense direct (leger en memoire)
    fill!(Dff,0)
    add!(D,gd)=(li=[pos[g] for g in gd];
        for b in eachindex(li), a in eachindex(li); Dff[li[a],li[b]]+=D[a,b]; end)
    add!(periodic_dsm(cell,ω,30;symmetry=RSHELL,cond_tol=CONDTOL), vcat(vd6(IaN),vd6(IbNr)))  # P1
    add!(periodic_dsm(cell,ω,1;symmetry=RSHELL,cond_tol=CONDTOL), vcat(vd6(IbNl),vd6(IcN)))   # P2a
    add!(periodic_dsm(cell,ω,9;symmetry=RSHELL,cond_tol=CONDTOL), vcat(vd6(IcN),vd6(IdN)))    # P2b
    add!(jschur(KP3,MP3,g2l3,IaSkin,ω), vd6(IaSkin))                                          # tete
    return Dff
end

# =============================================================================
# 7. COMPLETE FRF SWEEP AND NUMERICAL EXPORT
# =============================================================================

const ISMA_DF = 0.5                                  # article : 0.2 Hz
freqs = collect(10.0:ISMA_DF:200.0)
vel=fill(NaN,length(freqs)); t0=time(); iobs=pos[obs]; Ff=F[freeD]
figd=joinpath(@__DIR__,"figure","fig5")
digpath=joinpath(@__DIR__,"figure","digitized","isma_figure5a_digitized.csv")
mkpath(figd)
open(joinpath(figd,"isma_fuselage_frf_WFEM.csv"),"w") do io
    println(io,"frequency_Hz,velocity_dB"); flush(io)
    for (i,f) in enumerate(freqs)
        ω=2π*f
        q=lu!(global_Dff!(ω))\Ff
        vel[i]=20*log10(ω*abs(q[iobs]))
        println(io,f,",",vel[i]); flush(io)           # ecriture incrementale (disque/OOM)
        i%20==0 && @printf("   f=%.1f (%d/%d) %.0fs\n",f,i,length(freqs),time()-t0)
    end
end
@printf("[isma] %d freqs %.0fs | uy excite %.1f .. %.1f dB\n",
        length(freqs),time()-t0,minimum(vel),maximum(vel))
println("[isma] -> ", joinpath(figd, "isma_fuselage_frf_WFEM.csv"))

# =============================================================================
# 8. DIGITIZED-REFERENCE PNG
# =============================================================================

const ISMA_SAVE_PLOT = true
if ISMA_SAVE_PLOT
    using CairoMakie; af=Float64[];av=Float64[]
    for ln in Iterators.drop(eachline(digpath),1)
        p=split(ln,","); (length(p)>=3 && !isempty(p[2]) && !isempty(p[3]))||continue
        push!(af,parse(Float64,p[2]));push!(av,parse(Float64,p[3])) end
    o=sortperm(af); fig=Figure(size=(950,500),fontsize=14)
    ax=Axis(fig[1,1];xlabel="Frequency [Hz]",ylabel="Velocity [dB]",
            title="Fuselage sans portes — couple vertical interface P1/P2")
    lines!(ax,af[o],av[o];color=:black,label="FE article (digitise)")
    lines!(ax,freqs,vel;color=(:dodgerblue,0.9),linewidth=1.4,label="WFE-DSM HomoLib")
    axislegend(ax;position=:rb); xlims!(ax,10,200)
    out=joinpath(figd,"isma_fuselage_frf_WFEM.png"); save(out,fig); println("[isma] figure: ",out)
end
