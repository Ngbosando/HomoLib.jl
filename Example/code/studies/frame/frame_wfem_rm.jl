# FRF du frame 2D par MODELE REDUIT (WFE-RM, Silva-Mencik) : GBMS/L-CC reduit
# l'interface des bandes (nL=42 -> m), la DSM de bande est bâtie sur l'interface
# REDUITE (coords modales, invariantes par rotation), et les coudes FE sont PROJETES
# sur la meme base reduite (tournee). Assemblage en coords modales -> systeme plein
# rang (contrairement a la troncature de modes seule). A superposer au digitalise.
using HomoLib, LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "..", "..", "mesh", "article_2d_frame.jl"))
using PeriodicStructures
using PeriodicStructures: periodic_dsm, lcc_reduce_cell

# =============================================================================
# 1. MATERIAL AND REDUCTION PARAMETERS
# =============================================================================

const E = 2.1e11; const NU = 0.3; const RHO = 7850.0; const ETA = 0.01; const THK = 0.001
const FMAX = 20000.0                                             # L-CC : > bande d'analyse
mat = ElasticMaterial(2; E = E, ν = NU, ρ = RHO, stress = true)
vdofs(ns) = vcat([[2i - 1, 2i] for i in ns]...)
mkcell(K, M) = (nn = size(K, 1) ÷ 2; (dofL = collect(1:nn), dofR = collect(nn+1:2nn), dofI = Int[],
    KMM = K, MMM = M, KMI = zeros(ComplexF64, 2nn, 0), KIM = zeros(ComplexF64, 0, 2nn),
    KII = zeros(ComplexF64, 0, 0), MMI = zeros(ComplexF64, 2nn, 0), MIM = zeros(ComplexF64, 0, 2nn),
    MII = zeros(ComplexF64, 0, 0), KII_factor = nothing, params = (L = 0.01,)))

# =============================================================================
# 2. COMPLETE FRAME MESH AND REDUCED BAND CELL
# =============================================================================

fr = article_2d_frame_gmsh(; n_p1 = 200, n_p2 = 150, n_p3 = 200, n_arc = 52, show_gui = false)
nodes, elements, pg = fr.nodes, fr.elements, fr.physical_nodes
nn = size(nodes, 1)

# Cellule de bande : assemblage non amorti pour la base L-CC, puis reduction.
sub = frame_substructure("", delta = 0.01, width = 0.4, n_width = 20, n_length = 1,
                         element_family = :Quad, element_order = 1)
geomc = precompute_geometric_data(:Quad4, 2, 2, sub.elements, sub.nodes, mat)
asmc = assemble_KMF(sub.elements, sub.nodes, mat, 2, geomc; compute_mass = :consistent)
dL = vdofs(sub.ind_BACK); dR = vdofs(sub.ind_FRONT); nL = length(dL); perm = vcat(dL, dR)
Kr = Float64.(Matrix(asmc.K))[perm, perm]; Mr = Float64.(Matrix(asmc.M))[perm, perm]
yloc = sort(sub.nodes[sub.ind_BACK, 2])
rc = (K = sparse(Kr), M = sparse(Mr), dofL = collect(1:nL), dofR = collect(nL+1:2nL), dofI = Int[],
      master = collect(1:2nL), KMM = sparse(Kr), MMM = sparse(Mr), KMI = spzeros(2nL,0),
      KIM = spzeros(0,2nL), KII = spzeros(0,0), MMI = spzeros(2nL,0), MIM = spzeros(0,2nL),
      MII = spzeros(0,0), KII_factor = nothing, params = (L = 0.01,))
# n_bar/mac_threshold releves vs les defauts (1.5 / 0.6) : ceux-ci ne gardaient
# que 18 modes d'interface sur 42, insuffisant pour reproduire les pics de la FRF
# (ecart median ~1.9 dB, pics faux). Avec n_bar=3, mac=0.9 on garde m=36 modes
# -> ecart median 0.15 dB / p90 0.78 dB vs FE (cf. frame_wfem_assembly a 0.07 dB).
red = lcc_reduce_cell(rc; fmax = FMAX, n_bar = 3.0, mac_threshold = 0.9)
Psi = Float64.(red.Psi_LR); m = size(Psi, 2)                 # base d'interface 42 x m
redcell = mkcell((1 + im*ETA) .* ComplexF64.(Matrix(red.cell.KMM)), ComplexF64.(Matrix(red.cell.MMM)))
@printf("[rm] interface reduite : nL=%d -> m=%d (fmax=%.0f Hz, ratio %.2f)\n", nL, m, FMAX, m/nL)

# =============================================================================
# 3. GLOBAL INTERFACES AND REDUCED BASES
# =============================================================================

# Lookup global et listes de noeuds d'extremite des bandes (ordre cellule).
ckey(x, y) = (round(Int, x*1e5), round(Int, y*1e5))
gnode = Dict(ckey(nodes[i,1], nodes[i,2]) => i for i in 1:nn)
getg(p) = get(() -> error("pas de noeud en $p"), gnode, ckey(p[1], p[2]))
band_nodes(Rr, t, Lband) = ([getg(Rr*[0.0, yk] .+ t) for yk in yloc],
                            [getg(Rr*[Lband, yk] .+ t) for yk in yloc])
R90 = [0.0 -1.0; 1.0 0.0]; R0 = [1.0 0.0; 0.0 1.0]
P1L, P1R = band_nodes(R90, [0.4, 0.0], 2.0)   # clamp , Ia
P2L, P2R = band_nodes(R0,  [0.6, 2.2], 1.5)   # Ib , Ic
P3L, P3R = band_nodes(R90, [2.7, 0.0], 2.0)   # load , Id

# interface -> (noeuds globaux ordre cellule, rotation de la bande connectee)
ifc = Dict(:clamp => (P1L, R90), :Ia => (P1R, R90), :Ib => (P2L, R0),
           :Ic => (P2R, R0), :Id => (P3R, R90), :load => (P3L, R90))
blkrot(Rθ) = (T = zeros(2length(yloc), 2length(yloc)); for i in 1:length(yloc); T[2i-1:2i, 2i-1:2i] .= Rθ; end; T)
Psig = Dict(k => ComplexF64.(blkrot(v[2]) * Psi) for (k, v) in ifc)   # base reduite globale 42 x m

# =============================================================================
# 4. FE ELBOWS AND REDUCED SCHUR PROJECTION
# =============================================================================

cent = [vec(sum(@view(nodes[elements[e,:],:]); dims=1)) ./ size(elements,2) for e in axes(elements, 1)]
inrect(c,x0,x1,y0,y1) = x0-1e-6 <= c[1] <= x1+1e-6 && y0-1e-6 <= c[2] <= y1+1e-6
isband(c) = inrect(c,0,0.4,0,2.0) || inrect(c,0.6,2.1,2.2,2.6) || inrect(c,2.3,2.7,0,2.0)
p4rows = [e for e in 1:size(elements,1) if !isband(cent[e]) && cent[e][1] < 1.05]
p5rows = [e for e in 1:size(elements,1) if !isband(cent[e]) && cent[e][1] > 1.05]
function junction_KM(rows)
    subel = elements[rows, :]; used = sort(unique(vec(subel)))
    g2l = Dict(g => i for (i, g) in enumerate(used))
    lel = [g2l[subel[i,j]] for i in axes(subel,1), j in axes(subel,2)]
    geom = precompute_geometric_data(:Quad4, 2, 2, lel, nodes[used,:], mat)
    asm = assemble_KMF(lel, nodes[used,:], mat, 2, geom; compute_mass = :consistent)
    return asm.K, asm.M, g2l
end
KP4, MP4, g2l4 = junction_KM(p4rows)
KP5, MP5, g2l5 = junction_KM(p5rows)
# DOF retenus (ordre cellule de l'interface) + base reduite empilee pour la projection
jret(g2l, nA, nB) = (vcat(vdofs([g2l[g] for g in nA]), vdofs([g2l[g] for g in nB])))
P4ret = jret(g2l4, ifc[:Ia][1], ifc[:Ib][1]); P4Psi = [Psig[:Ia] zeros(ComplexF64,nL,m); zeros(ComplexF64,nL,m) Psig[:Ib]]
P5ret = jret(g2l5, ifc[:Ic][1], ifc[:Id][1]); P5Psi = [Psig[:Ic] zeros(ComplexF64,nL,m); zeros(ComplexF64,nL,m) Psig[:Id]]
function junction_red(K, M, ret, Pblk, ω)              # Schur physique -> projete (2m x 2m)
    D = (1 + im*ETA) .* ComplexF64.(K) .- ω^2 .* ComplexF64.(M)
    intd = setdiff(1:size(D,1), ret)
    Dbb = Matrix(D[ret,ret]) .- Matrix(D[ret,intd]) * (lu(D[intd,intd]) \ Matrix(D[intd,ret]))
    return Pblk' * Dbb * Pblk
end

# =============================================================================
# 5. REDUCED GLOBAL ASSEMBLY, LOAD, AND OBSERVATION
# =============================================================================

# Six blocs d'interface x m ; clamp elimine.
inames = [:clamp, :Ia, :Ib, :Ic, :Id, :load]
rng = Dict(inames[k] => ((k-1)*m+1):(k*m) for k in 1:6)
idx(names) = vcat([collect(rng[nm]) for nm in names]...)
freeR = idx([:Ia, :Ib, :Ic, :Id, :load])
loadnodes = ifc[:load][1]; obsnode = loadnodes[argmax(nodes[loadnodes, 1])]
obspos = findfirst(==(obsnode), loadnodes)
Fphys = ComplexF64[k % 2 == 1 ? 100.0 : 50.0 for k in 1:2length(yloc)]   # Fx=100,Fy=50 / noeud
Fload = Psig[:load]' * Fphys
@printf("[rm] %d DOF reduits libres (vs 210 physiques) | obs noeud %d\n", length(freeR), obsnode)

function global_Dred(ω)
    G = zeros(ComplexF64, 6m, 6m)
    addb!(D, names) = (ii = idx(names); G[ii, ii] .+= D)
    addb!(chain_dsm(redcell, ω, 200), [:clamp, :Ia])   # P1  (cascade exacte, cf. assembly)
    addb!(chain_dsm(redcell, ω, 150), [:Ib, :Ic])      # P2
    addb!(chain_dsm(redcell, ω, 200), [:load, :Id])    # P3
    addb!(junction_red(KP4, MP4, P4ret, P4Psi, ω), [:Ia, :Ib])
    addb!(junction_red(KP5, MP5, P5ret, P5Psi, ω), [:Ic, :Id])
    return G
end

# =============================================================================
# 6. COMPLETE REDUCED FRF SWEEP AND EXPORT
# =============================================================================

const FRAME_RM_DF = 50.0
freqs = collect(110:FRAME_RM_DF:10000.0); vel_db = fill(NaN, length(freqs))
Fr = zeros(ComplexF64, 6m); Fr[rng[:load]] .= Fload
t0 = time()
for (i, f) in enumerate(freqs)
    ω = 2π * f
    Gff = THK .* global_Dred(ω)[freeR, freeR]
    qf = Gff \ Fr[freeR]
    qg = zeros(ComplexF64, 6m); qg[freeR] .= qf
    qload = Psig[:load] * qg[rng[:load]]          # reconstruction physique de l'interface chargee
    vel_db[i] = 20 * log10(abs(ω * qload[2*obspos]))
    i % 25 == 0 && @printf("   f=%.0f Hz (%d/%d) %.0fs\n", f, i, length(freqs), time()-t0)
end
@printf("[rm] %d freqs, %.1fs | vitesse %.1f .. %.1f dB\n",
        length(freqs), time()-t0, minimum(vel_db), maximum(vel_db))

figdir = joinpath(@__DIR__, "figure", "fig6")
mkpath(figdir)
open(joinpath(figdir, "frame_frf_WFEM_RM.csv"), "w") do io
    println(io, "frequency_Hz,velocity_dB")
    for (f, v) in zip(freqs, vel_db); println(io, f, ",", v); end
end
println("[rm] -> ", joinpath(figdir, "frame_frf_WFEM_RM.csv"))

# =============================================================================
# 7. FULL-WFE COMPARISON PNG
# =============================================================================

const FRAME_RM_SAVE_PLOT = true
if FRAME_RM_SAVE_PLOT
    using CairoMakie
    rd(p) = (d = [parse.(Float64, split(l, ",")) for l in Iterators.drop(eachline(p), 1)]; (getindex.(d,1), getindex.(d,2)))
    dgf = Float64[]; dgd = Float64[]
    for ln in eachline(joinpath(@__DIR__, "figure", "digitized", "frame_figure6_digitized.csv"))
        p = split(ln, ','); (length(p) >= 4 && p[1] == "6a_FRF_2D_frame" && p[2] == "FE_solution_black") || continue
        (isempty(p[3]) || isempty(p[4])) && continue
        push!(dgf, parse(Float64, p[3])); push!(dgd, parse(Float64, p[4]))
    end
    o = sortperm(dgf); dgf = dgf[o]; dgd = dgd[o]
    fig = Figure(size = (950, 520), fontsize = 14)
    ax = Axis(fig[1,1]; xlabel = "Frequency [Hz]", ylabel = "Velocity y [dB]",
              title = "Frame 2D Fig. 6a — WFE-RM (GBMS, m=$m) vs digitise")
    lines!(ax, dgf, dgd; color = :black, label = "FE article (digitise)")
    if isfile(joinpath(figdir, "frame_frf_WFEM.csv"))
        ff, fd = rd(joinpath(figdir, "frame_frf_WFEM.csv"))
        lines!(ax, ff, fd; color = (:dodgerblue, 0.6), label = "WFE-DSM (full)")
    end
    lines!(ax, freqs, vel_db; color = (:crimson, 0.9), linestyle = :dashdot, linewidth = 1.6, label = "WFE-RM (m=$m)")
    axislegend(ax; position = :rb); xlims!(ax, 0, 10000); ylims!(ax, -45, 25)
    save(joinpath(figdir, "frame_frf_WFEM_RM.png"), fig)
    println("[rm] figure: ", joinpath(figdir, "frame_frf_WFEM_RM.png"))
end
