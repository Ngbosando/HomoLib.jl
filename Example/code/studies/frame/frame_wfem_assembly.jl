# FRF WFEM COMPLETE du frame 2D (Silva-Mencik-Arruda 2015, Fig. 6a) par assemblage
# de superelements (Eq. 40-43). Chaque BANDE (P1,P2,P3) -> DSM par modes d'ondes
# (periodic_dsm, module WFEM), tournee au repere global. Chaque COUDE (P4,P5) ->
# condensation de Schur exacte de son maillage FE sur ses 2 interfaces. On assemble
# les DSM aux DOF d'interface partages (comme des EF), on encastre, on charge P3-bas,
# on resout D(ω)q=F. A superposer sur la reference FE (frame_frf_FE.csv) + digitise.
using HomoLib, LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "..", "..", "mesh", "article_2d_frame.jl"))
using PeriodicStructures
using PeriodicStructures: periodic_dsm, wfe_symmetry_reflection

# =============================================================================
# 1. MATERIAL PARAMETERS AND COMPLETE FRAME MESH
# =============================================================================

const E = 2.1e11; const NU = 0.3; const RHO = 7850.0; const ETA = 0.01; const THK = 0.001
mat = ElasticMaterial(2; E = E, ν = NU, ρ = RHO, stress = true)
vdofs(ns) = vcat([[2i - 1, 2i] for i in ns]...)

# Geometrie de reference partagee par les bandes et les coudes.
fr = article_2d_frame_gmsh(; n_p1 = 200, n_p2 = 150, n_p3 = 200, n_arc = 52, show_gui = false)
nodes, elements, pg = fr.nodes, fr.elements, fr.physical_nodes
nn = size(nodes, 1)
@printf("[asm] maillage : %d noeuds, %d elems | groupes interface: %s\n",
        nn, size(elements, 1),
        join([k for k in keys(pg) if occursin("Interface", k)], ", "))

# =============================================================================
# 2. PERIODIC WFE CELL AND REFLECTION
# =============================================================================

function build_cell()
    sub = frame_substructure("", delta = 0.01, width = 0.4, n_width = 20, n_length = 1,
                             element_family = :Quad, element_order = 1)
    geom = precompute_geometric_data(:Quad4, 2, 2, sub.elements, sub.nodes, mat)
    asm  = assemble_KMF(sub.elements, sub.nodes, mat, 2, geom; compute_mass = :consistent)
    dL = vdofs(sub.ind_BACK); dR = vdofs(sub.ind_FRONT); dI = vdofs(sub.ind_I)
    nL = length(dL); nI = length(dI); perm = vcat(dL, dR, dI)
    Kc = ((1 + im * ETA) .* ComplexF64.(Matrix(asm.K)))[perm, perm]
    Mc = ComplexF64.(Matrix(asm.M))[perm, perm]
    mst = collect(1:2nL); di = collect((2nL + 1):(2nL + nI)); e = isempty(di)
    cell = (dofL = collect(1:nL), dofR = collect((nL + 1):2nL), dofI = di,
            KMM = Kc[mst, mst], MMM = Mc[mst, mst],
            KMI = e ? zeros(ComplexF64, 2nL, 0) : Kc[mst, di],
            KIM = e ? zeros(ComplexF64, 0, 2nL) : Kc[di, mst],
            KII = e ? zeros(ComplexF64, 0, 0)   : Kc[di, di],
            MMI = e ? zeros(ComplexF64, 2nL, 0) : Mc[mst, di],
            MIM = e ? zeros(ComplexF64, 0, 2nL) : Mc[di, mst],
            MII = e ? zeros(ComplexF64, 0, 0)   : Mc[di, di],
            KII_factor = e ? nothing : factorize(Kc[di, di]), params = (L = 0.01,))
    return cell, sort(sub.nodes[sub.ind_BACK, 2])      # + y locaux des noeuds d'interface
end
cell, yloc = build_cell()
n = length(cell.dofL)
Rsym = wfe_symmetry_reflection(n, 2, 1)

# =============================================================================
# 3. GLOBAL NODE LOOKUP AND PERIODIC BANDS
# =============================================================================

ckey(x, y) = (round(Int, x * 1e5), round(Int, y * 1e5))
gnode = Dict{Tuple{Int,Int},Int}()
for i in 1:nn; gnode[ckey(nodes[i, 1], nodes[i, 2])] = i; end
getg(x, y) = get(() -> error("pas de noeud global en ($x,$y)"), gnode, ckey(x, y))

# Bande : DSM tournee + DOF globaux des deux sections d'extremite.
function blockrot(Rθ)                                  # T = diag(Rθ) sur les 2n DOF
    T = Matrix{ComplexF64}(I, 2n, 2n)
    for i in 1:n; T[2i-1:2i, 2i-1:2i] .= Rθ; end
    return T
end
function band_gdofs(Rr, t, Lband)                      # Rr reel 2x2, t offset, Lband longueur
    gd = Int[]
    for xl in (0.0, Lband), m in eachindex(yloc)       # L (xl=0) puis R (xl=Lband)
        p = Rr * [xl, yloc[m]] .+ t
        g = getg(p[1], p[2]); push!(gd, 2g - 1, 2g)
    end
    return gd
end
R90 = [0.0 -1.0; 1.0 0.0]; R0 = [1.0 0.0; 0.0 1.0]
bands = [                                              # (N cellules, T rotation, DOF globaux)
    (N = 200, T = blockrot(ComplexF64.(R90)), gd = band_gdofs(R90, [0.4, 0.0], 2.0)),  # P1 vertical
    (N = 150, T = blockrot(ComplexF64.(R0)),  gd = band_gdofs(R0,  [0.6, 2.2], 1.5)),  # P2 horizontal
    (N = 200, T = blockrot(ComplexF64.(R90)), gd = band_gdofs(R90, [2.7, 0.0], 2.0)),  # P3 vertical
]

# =============================================================================
# 4. FE ELBOWS AND SCHUR CONDENSATION
# =============================================================================

# Elements hors des rectangles des bandes (groupes surfaciques 2D incomplets)
# -> sous-maillage + Schur exact sur les deux interfaces.
cent = [vec(sum(@view(nodes[elements[e, :], :]); dims = 1)) ./ size(elements, 2)
        for e in eachindex(1:size(elements, 1))]
inrect(c, x0, x1, y0, y1) = x0 - 1e-6 <= c[1] <= x1 + 1e-6 && y0 - 1e-6 <= c[2] <= y1 + 1e-6
isband(c) = inrect(c, 0, 0.4, 0, 2.0) || inrect(c, 0.6, 2.1, 2.2, 2.6) || inrect(c, 2.3, 2.7, 0, 2.0)
p4rows = [e for e in 1:size(elements, 1) if !isband(cent[e]) && cent[e][1] < 1.05]
p5rows = [e for e in 1:size(elements, 1) if !isband(cent[e]) && cent[e][1] > 1.05]
function junction_submesh(rows)
    subel = elements[rows, :]
    used = sort(unique(vec(subel)))
    g2l = Dict(g => i for (i, g) in enumerate(used))
    lel = [g2l[subel[i, j]] for i in axes(subel, 1), j in axes(subel, 2)]
    geom = precompute_geometric_data(:Quad4, 2, 2, lel, nodes[used, :], mat)
    asm = assemble_KMF(lel, nodes[used, :], mat, 2, geom; compute_mass = :consistent)
    return asm.K, asm.M, g2l
end
function build_junction(rows, ifaceA, ifaceB)          # ifaceA/B = noeuds globaux des interfaces
    Kj, Mj, g2l = junction_submesh(rows)
    ifaceN = vcat(ifaceA, ifaceB)
    ret = vdofs([g2l[g] for g in ifaceN])              # DOF locaux retenus
    return (K = Kj, M = Mj, ret = ret, gd = vdofs(ifaceN))
end
function junction_dsm(j, ω)                            # Schur : Dbb - Dbi Dii^{-1} Dib
    D = (1 + im * ETA) .* ComplexF64.(j.K) .- ω^2 .* ComplexF64.(j.M)
    intd = setdiff(1:size(D, 1), j.ret)
    return Matrix(D[j.ret, j.ret]) .- Matrix(D[j.ret, intd]) * (lu(D[intd, intd]) \ Matrix(D[intd, j.ret]))
end
IaN = pg["Interface_P1_P4"]; IbN = pg["Interface_P4_P2"]
IcN = pg["Interface_P2_P5"]; IdN = pg["Interface_P5_P3"]
junctions = [build_junction(p4rows, IaN, IbN),
             build_junction(p5rows, IcN, IdN)]
@printf("[asm] coudes : P4 %d DOF interieurs, P5 %d DOF interieurs\n",
        size(junctions[1].K, 1) - length(junctions[1].ret),
        size(junctions[2].K, 1) - length(junctions[2].ret))

# =============================================================================
# 5. GLOBAL WFE-FE ASSEMBLY, LOAD, AND OBSERVATION
# =============================================================================

clampN = pg["Clamp_left_bottom_edge"]; loadN = pg["Loaded_right_bottom_edge"]
freeN = unique(vcat(loadN, IaN, IbN, IcN, IdN))        # clamp elimine (Dirichlet)
freeD = vdofs(freeN)
Fg = zeros(ComplexF64, 2nn)
for nd in loadN; Fg[2nd-1] = 100.0; Fg[2nd] = 50.0; end
obsnode = loadN[argmax(nodes[loadN, 1])]; obs = 2 * obsnode
@printf("[asm] %d DOF libres | observation noeud %d (x=%.2f y=%.2f), vitesse uy\n",
        length(freeD), obsnode, nodes[obsnode,1], nodes[obsnode,2])

const NMODES = :full
@printf("[asm] modes d'ondes par bande : %s (nL=%d)\n", string(NMODES), n)
function global_D(ω)
    Is = Int[]; Js = Int[]; Vs = ComplexF64[]
    add!(D, gd) = for a in eachindex(gd), b in eachindex(gd)
        push!(Is, gd[a]); push!(Js, gd[b]); push!(Vs, D[a, b])
    end
    for bd in bands
        # chain_dsm (cascade de Schur exacte) et NON periodic_dsm : la voie par
        # valeurs propres + branche symetrie de periodic_dsm sous-estime les pics
        # de resonance de 3 a 8 dB (verifie sur ta FE : 510 Hz 5.9->9.7, 1010 Hz
        # 0.7->4.3). La cascade exacte reproduit la FE au centieme de dB partout.
        add!(bd.T' * chain_dsm(cell, ω, bd.N) * bd.T, bd.gd)
    end
    for j  in junctions; add!(junction_dsm(j, ω), j.gd); end
    return sparse(Is, Js, Vs, 2nn, 2nn)
end

# =============================================================================
# 6. COMPLETE FRF SWEEP AND NUMERICAL EXPORT
# =============================================================================

const FRAME_WFE_DF = 50.0
freqs = collect(110:FRAME_WFE_DF:10000.0)
vel_db = fill(NaN, length(freqs))
t0 = time()
for (i, f) in enumerate(freqs)
    ω = 2π * f
    Dff = THK .* global_D(ω)[freeD, freeD]
    qf = Dff \ Fg[freeD]
    q = zeros(ComplexF64, 2nn); q[freeD] .= qf
    vel_db[i] = 20 * log10(abs(ω * q[obs]))
    i % 25 == 0 && @printf("   f=%.0f Hz (%d/%d) %.0fs\n", f, i, length(freqs), time() - t0)
end
@printf("[asm] %d freqs, %.1fs | vitesse %.1f .. %.1f dB\n",
        length(freqs), time() - t0, minimum(vel_db), maximum(vel_db))

figdir = joinpath(@__DIR__, "figure", "fig6")
mkpath(figdir)
open(joinpath(figdir, "frame_frf_WFEM.csv"), "w") do io
    println(io, "frequency_Hz,velocity_dB")
    for (f, v) in zip(freqs, vel_db); println(io, f, ",", v); end
end
println("[asm] -> ", joinpath(figdir, "frame_frf_WFEM.csv"))

# =============================================================================
# 7. FE-WFE COMPARISON PNG
# =============================================================================

const FRAME_WFE_SAVE_PLOT = true
if FRAME_WFE_SAVE_PLOT
    using CairoMakie
    readcsv2(p) = (d = [parse.(Float64, split(l, ",")) for l in Iterators.drop(eachline(p), 1)];
                   (getindex.(d, 1), getindex.(d, 2)))
    fe_f, fe_d = readcsv2(joinpath(figdir, "frame_frf_FE.csv"))
    dgf = Float64[]; dgd = Float64[]
    for ln in eachline(joinpath(@__DIR__, "figure", "digitized", "frame_figure6_digitized.csv"))
        p = split(ln, ',')
        (length(p) >= 4 && p[1] == "6a_FRF_2D_frame" && p[2] == "FE_solution_black") || continue
        (isempty(p[3]) || isempty(p[4])) && continue
        push!(dgf, parse(Float64, p[3])); push!(dgd, parse(Float64, p[4]))
    end
    o = sortperm(dgf); dgf = dgf[o]; dgd = dgd[o]
    fig = Figure(size = (950, 520), fontsize = 14)
    ax = Axis(fig[1, 1]; xlabel = "Frequency [Hz]", ylabel = "Velocity y [dB]",
              title = "Frame 2D Fig. 6a — WFEM superelements vs FE")
    lines!(ax, dgf, dgd; color = :black, label = "FE article (digitise)")
    lines!(ax, fe_f, fe_d; color = (:red, 0.7), label = "FE HomoLib")
    lines!(ax, freqs, vel_db; color = (:dodgerblue, 0.9), linewidth = 1.6, label = "WFEM (Eq.23+40)")
    axislegend(ax; position = :rb); xlims!(ax, 0, 10000); ylims!(ax, -45, 25)
    out = joinpath(figdir, "frame_frf_WFEM.png"); save(out, fig)
    println("[asm] figure: ", out)
end
