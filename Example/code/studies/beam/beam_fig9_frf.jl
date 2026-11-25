# Fig.9 (Gavilan Rojas et al. 2024) - reponse forcee (FRF) du beam, 100% HomoLib.
#
#   Maillage  : HomoLib.plaque (rectangle Tri6, plane stress)   <-- fonction HomoLib
#   Assemblage: assemble_KMF (K, M consistante)
#   CL + solve: DirichletBC + solve! (generalise au complexe)
#
# CL de l'article (DEPLACEMENT, pas force) : a gauche, deplacement vertical
# uniforme uy=A AVEC ux=0 (extremite entrainee encastree horizontalement) ;
# encastrement a droite. Amortissement hysteretique eta -> raideur dynamique
# complexe D(w) = K(1+i*eta) - w^2 M.
# Observable : point unique a x=0.49*L (= "milieu" de l'article, mais a un noeud
# LEGEREMENT decale de L/2). A EXACTEMENT L/2 les modes antisymetriques ont un
# noeud et disparaissent ; le tout petit decalage (~3 mm) les fait apparaitre en
# notch+pic, comme dans la Fig.9. x/L=0.49 trouve par ajustement a la courbe
# digitalisee (misfit log-RMS 0.094, cf _fig9_obsfit).
using HomoLib
using LinearAlgebra, SparseArrays, Printf, CairoMakie
include(joinpath(@__DIR__, "..", "..", "FRF", "frf.jl"))   # fem_frf, wfem_frf (+ module WFEM)

# =============================================================================
# 1. ARTICLE PARAMETERS
# =============================================================================

const L   = 0.300         # longueur [m]
const T   = 0.010         # epaisseur [m]
const E   = 210.0e9
const NU  = 0.3
const RHO = 7850.0
const ETA = 0.002
const A   = 1.0e-5        # deplacement vertical impose [m]
# Problem Parameters
const LT1 = 101  # noeuds-coins sur la longueur
const LT2 = 5    # noeuds-coins sur l'epaisseur
const NFREQ = 3000
const FMAX  = 5.0e4
const OBS_X = 0.49 * L  # x d'observation (≈ mi-portee)
const FIGS  = joinpath(@__DIR__, "figure", "fig9")

# =============================================================================
# 2. COMPLETE FEM MESH AND ASSEMBLY
# =============================================================================

# Maillage : fonction plaque de HomoLib (Tri6 = ordre 2, :triangle).
nodes, elems, border = plaque(L, T, 0.01, LT1, LT2, "beam_fig9", 2, :triangle)
ndof = 2 * size(nodes, 1)
left_nodes  = unique(vec(border[:left]))
right_nodes = unique(vec(border[:right]))
@printf("[fig9] plaque Tri6 lt1=%d lt2=%d -> %d noeuds, %d DOF | gauche=%d droite=%d\n",
        LT1, LT2, size(nodes, 1), ndof, length(left_nodes), length(right_nodes))

# --- Assemblage (HomoLib) ---
mat  = ElasticMaterial(2; E = E, ν = NU, ρ = RHO, stress = true)
geom = precompute_geometric_data(:Tri6, 4, 2, elems, nodes, mat)
asm  = assemble_KMF(elems, nodes, mat, 2, geom; compute_mass = :consistent)
K = sparse(ComplexF64.(asm.K))
M = sparse(ComplexF64.(asm.M))
@printf("[fig9] masse totale bloc_xx=%.5f (attendu rho*L*T=%.5f)\n",
        real(sum(M[1:2:end, 1:2:end])), RHO * L * T)

# =============================================================================
# 3. ARTICLE BOUNDARY CONDITIONS AND OBSERVATION
# =============================================================================

# ux=0 et uy=A a gauche, encastrement a droite.
bc_left  = DirichletBC(left_nodes,  [true, true], [0.0, A],  2)
bc_right = DirichletBC(right_nodes, [true, true], [0.0, 0.0], 2)
bcs = [bc_left, bc_right]

# --- Section d'observation HORS-CENTRE (x=L/4) ---
obs_node = argmin((nodes[:, 1] .- OBS_X) .^ 2 .+ (nodes[:, 2] .- T / 2) .^ 2)
obs_dofs = [2obs_node - 1, 2obs_node]
@printf("[fig9] point observation (%.4f, %.4f) m, noeud %d\n",
        nodes[obs_node, 1], nodes[obs_node, 2], obs_node)

# --- Verification CL a basse frequence ---
let
    D0 = K .* (1 + im * ETA)
    U0 = solve!(D0, zeros(ComplexF64, ndof), zeros(ComplexF64, ndof), bcs)
    uyL = U0[2 .* left_nodes]
    uxL = U0[2 .* left_nodes .- 1]
    uR  = U0[vcat([[2n - 1, 2n] for n in right_nodes]...)]
    @printf("[fig9] check f~0 : uy gauche=[%.2e,%.2e] (att %.1e) | ux gauche max=%.1e (att 0) | droite max|u|=%.1e\n",
            minimum(abs.(uyL)), maximum(abs.(uyL)), A, maximum(abs.(uxL)), maximum(abs.(uR)))
end

# =============================================================================
# 4. COMPLETE FEM FREQUENCY SWEEP
# =============================================================================

freqs = collect(range(0.0, FMAX; length = NFREQ))
t0 = time()
frf = fem_frf(K, M, bcs, obs_dofs, freqs; eta = ETA)
@printf("[fig9] sweep FEM %d freqs en %.0fs\n", NFREQ, time() - t0)

# =============================================================================
# 5. WFEM CELL AND FORCED RESPONSE
# =============================================================================

# Reponse par expansion d'ondes sur une cellule (meme maillage que
# le beam, meme CL, MEME point d'observation) -> doit recouvrir la FEM.
# Le beam = NCELLS cellules identiques de longueur DCELL = L/NCELLS.
const NCELLS = LT1 - 1            # 100 cellules (LT1=101 noeuds-coins)
const DCELL  = L / NCELLS         # longueur de cellule = 3 mm
const KOBS   = round(Int, OBS_X / DCELL)   # cellule d'observation (meme x que la FEM)

cnodes, celems, cborder = plaque(DCELL, T, 0.01, 2, LT2, "wfem_cell", 2, :triangle)
cgeom = precompute_geometric_data(:Tri6, 4, 2, celems, cnodes, mat)
casm  = assemble_KMF(celems, cnodes, mat, 2, cgeom; compute_mass = :consistent)
cK = casm.K; cM = casm.M
cln = sort(unique(vec(cborder[:left])),  by = n -> cnodes[n, 2])
crn = sort(unique(vec(cborder[:right])), by = n -> cnodes[n, 2])
cdofL = vcat([[2n - 1, 2n] for n in cln]...); cdofR = vcat([[2n - 1, 2n] for n in crn]...)
callb = Set(vcat(cdofL, cdofR)); cdofI = [i for i in 1:size(cK, 1) if !(i in callb)]
cnL = length(cdofL); cperm = vcat(cdofL, cdofR, cdofI)
cKp = cK[cperm, cperm]; cMp = cM[cperm, cperm]
cL = 1:cnL; cR = cnL+1:2cnL; cI = 2cnL+1:length(cperm); cmst = 1:2cnL
sdamp = ComplexF64(1, ETA)
wcell = (dofL = collect(cL), dofR = collect(cR), dofI = collect(cI),
    KMM = sdamp .* ComplexF64.(cKp[cmst, cmst]), MMM = Matrix(cMp[cmst, cmst]),
    KMI = sdamp .* ComplexF64.(cKp[cmst, cI]),   MMI = Matrix(cMp[cmst, cI]),
    KIM = sdamp .* ComplexF64.(cKp[cI, cmst]),   MIM = Matrix(cMp[cI, cmst]),
    KII = sdamp .* ComplexF64.(cKp[cI, cI]),     MII = Matrix(cMp[cI, cI]),
    n_interface = cnL, params = (L = DCELL, a = DCELL, cs = sqrt(E / (2RHO * (1 + NU)))))
cyL = [cnodes[n, 2] for n in cln]; cpobs = argmin(abs.(cyL .- T / 2))
cobs_idx = [2cpobs - 1, 2cpobs]
cdL = zeros(ComplexF64, cnL); cdL[2:2:end] .= A      # ux=0, uy=A a gauche
@printf("[wfem] cellule d=%.4f m, nL=%d | obs cellule k=%d (x=%.4f m, =FEM)\n",
        DCELL, cnL, KOBS, KOBS * DCELL)

tw = time()
frf_wfem = wfem_frf(wcell, freqs, cdL, NCELLS, KOBS, cobs_idx; nev = 2cnL)
@printf("[wfem] sweep en %.0fs ; pts valides=%d/%d\n", time() - tw, count(isfinite, frf_wfem), NFREQ)

# =============================================================================
# 6. FEM-WFEM EXPORT AND PNG
# =============================================================================

mkpath(FIGS)
csv = joinpath(FIGS, "beam_fig9_frf.csv")
open(csv, "w") do io
    println(io, "f_Hz,u_fem_m,u_wfem_m,drive_m")
    for i in eachindex(freqs)
        @printf(io, "%.9e,%.9e,%.9e,%.9e\n", freqs[i], frf[i], frf_wfem[i], A)
    end
end

fig = Figure(size = (900, 480), fontsize = 14)
ax = Axis(fig[1, 1]; xlabel = "Frequency [kHz]", ylabel = "Displacement [m]",
          yscale = log10, title = "Beam Fig.9 - FEM vs WFEM (meme point d'observation)")
mfem = isfinite.(frf) .& (frf .> 0)
lines!(ax, freqs[mfem] ./ 1e3, frf[mfem]; color = :deepskyblue3, linewidth = 2.2, label = "FEM (HomoLib)")
mwf = isfinite.(frf_wfem) .& (frf_wfem .> 0)
lines!(ax, freqs[mwf] ./ 1e3, frf_wfem[mwf]; color = :purple3, linewidth = 1.1,
       linestyle = :dash, label = "WFEM (η, expansion d'ondes)")
axislegend(ax; position = :rb)
xlims!(ax, 0, FMAX / 1e3); ylims!(ax, 1e-8, 1e-2)
png = joinpath(FIGS, "beam_fig9_frf.png")
save(png, fig)
println("[fig9] ecrit ", png, " et ", csv)
