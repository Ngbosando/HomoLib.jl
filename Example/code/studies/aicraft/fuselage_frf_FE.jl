# FRF de reference FE du fuselage 3D (Silva-Mencik-Arruda 2015, §6.2, Fig. 12a).
# FE COMPLET sur le meme maillage que l'assemblage WFE (fuselage_wfem_assembly.jl) :
# coque MITC4 partout, free-free, charge pince ±1 N uy (haut/bas du bord droit),
# observation uy au noeud excite (article). D(ω) = (1+iη)K - ω²M, LU creuse par
# frequence. -> figure/fig12/fuselage_frf_FE.csv (superposition dans l'assemblage WFE).
using LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "..", "..", "mesh", "shell_mitc4.jl"))
include(joinpath(@__DIR__, "..", "..", "mesh", "article_aircraft_fuselage.jl"))

# =============================================================================
# 1. MATERIAL PARAMETERS AND COMPLETE FE MESH
# =============================================================================

const E=70e9; const NU=0.3; const RHO=2700.0; const ETA=0.01; const R=2.0; const Hh=0.035

fr = article_aircraft_fuselage_gmsh(""; radius=R, pitch=0.4, head_length=4.0,
        p1_substructures=30, p4_substructures=4, p2_substructures=10,
        circumferential_divisions=32, doors=true, write_mesh=false, show_gui=false)
NODES=fr.nodes; ELEMS=fr.elements; PG=fr.physical_nodes; nn=size(NODES,1)
rad(n)=sqrt(NODES[n,2]^2+NODES[n,3]^2)
@printf("[fe] maillage %d noeuds, %d elems, %d DOF\n", nn, size(ELEMS,1), 6nn)

# =============================================================================
# 2. SHELL THICKNESS AND FE ASSEMBLY
# =============================================================================

# Epaisseur par element : nez (x<=4) peau 1 mm ; sinon peau/raidisseur axial/cadre.
function th_global(e)
    en=ELEMS[e,:]
    sum(NODES[en,1])/4 <= 4.0+1e-9 && return 0.001                 # nez parabolique
    rs=[rad(n) for n in en]
    maximum(rs)-minimum(rs)>0.02 || return 0.001                   # peau
    sk=en[[abs(r-R)<Hh/2 for r in rs]]; isempty(sk) && return 0.001
    (maximum(NODES[sk,1])-minimum(NODES[sk,1]))>1e-6 ? 0.002 : 0.005  # axial / cadre
end
K,M = assemble_shell(ELEMS,NODES,[th_global(e) for e in 1:size(ELEMS,1)],E,NU,RHO)

# =============================================================================
# 3. ARTICLE LOAD AND OBSERVATION
# =============================================================================

# Charge article : deux forces verticales opposees au bord droit (peau), obs uy excite.
Id=PG["LOADED_RIGHT_END"]; skId=[n for n in Id if abs(rad(n)-R)<Hh/2]
topn=skId[argmax(NODES[skId,2])]; botn=skId[argmin(NODES[skId,2])]
F=zeros(ComplexF64,6nn); F[6(topn-1)+2]=1.0; F[6(botn-1)+2]=-1.0
obs=6(topn-1)+2
@printf("[fe] pince ±1N uy : noeuds %d (y=%.2f) / %d (y=%.2f), obs uy noeud %d\n",
        topn, NODES[topn,2], botn, NODES[botn,2], topn)

# =============================================================================
# 4. COMPLETE FE FREQUENCY SWEEP
# =============================================================================

const FUS_FE_DF = 0.5
freqs=collect(20.0:FUS_FE_DF:200.0)
vel=fill(NaN,length(freqs)); t0=time()
Kc=ComplexF64.(K); Mc=ComplexF64.(M)
for (i,f) in enumerate(freqs)
    ω=2π*f
    q=lu((1+im*ETA).*Kc.-ω^2 .*Mc)\F
    vel[i]=20*log10(ω*abs(q[obs]))
    i%20==0 && @printf("   f=%.1f Hz (%d/%d) %.0fs\n",f,i,length(freqs),time()-t0)
end
@printf("[fe] %d freqs %.0fs | uy excite %.1f .. %.1f dB\n",
        length(freqs),time()-t0,minimum(vel),maximum(vel))

# =============================================================================
# 5. NUMERICAL RESULT EXPORT
# =============================================================================

figd=joinpath(@__DIR__,"figure","fig12")
digpath=joinpath(@__DIR__,"figure","digitized","aircraft_figure12_digitized.csv")
mkpath(figd)
open(joinpath(figd,"fuselage_frf_FE.csv"),"w") do io
    println(io,"frequency_Hz,velocity_dB")
    for (f,v) in zip(freqs,vel); println(io,f,",",v); end
end
println("[fe] -> ", joinpath(figd, "fuselage_frf_FE.csv"))

# =============================================================================
# 6. DIGITIZED-REFERENCE PNG
# =============================================================================

const FUS_FE_SAVE_PLOT = true
if FUS_FE_SAVE_PLOT
    using CairoMakie; af=Float64[];av=Float64[]
    for ln in Iterators.drop(eachline(digpath),1)
        p=split(ln,","); (length(p)>=4 && !isempty(p[3]) && !isempty(p[4]))||continue
        push!(af,parse(Float64,p[3]));push!(av,parse(Float64,p[4])) end
    o=sortperm(af); fig=Figure(size=(950,500),fontsize=14)
    ax=Axis(fig[1,1];xlabel="Frequency [Hz]",ylabel="Velocity y [dB]",
            title="Fuselage Fig. 12a — FE HomoLib (meme maillage) vs FE article (digitise)")
    lines!(ax,af[o],av[o];color=:black,label="FE article (digitise)")
    lines!(ax,freqs,vel;color=(:red,0.8),label="FE HomoLib")
    axislegend(ax;position=:rb); xlims!(ax,20,200)
    out=joinpath(figd,"fuselage_frf_FE.png"); save(out,fig); println("[fe] figure: ",out)
end
