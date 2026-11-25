# Frame 2D (Silva-Mencik-Arruda 2015, §6.1) — assemblage M, K, F.
# ETAPE 2 : on s'arrete aux matrices, rien de plus. Maillage gmsh (deja verifie :
# geometrie/connectivite OK), puis K, M ET F obtenus PAR HOMOLIB (assemble_KMF).
# La charge (Fx=100, Fy=50 N) est passee en PointForces ; HomoLib remplit F.
using HomoLib, LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "..", "..", "mesh", "article_2d_frame.jl"))

# =============================================================================
# 1. MATERIAL PARAMETERS
# =============================================================================

const E = 2.1e11; const NU = 0.3; const RHO = 7850.0   # acier ; eta (=0.01) s'applique au solve

# =============================================================================
# 2. REFERENCE GMSH MESH
# =============================================================================

# Groupes physiques definis dans article_2d_frame_gmsh.
#   width = r_o - r_i = 0.4 m (article) -> anneau de coude conforme : r_i=0.2, r_o=0.6.
#   (le r_o=0.4 du papier est incoherent avec width=0.4 ; valide par les resonances digitisees.)
fr = article_2d_frame_gmsh(; n_p1 = 200, n_p2=150,n_p3 =200, n_arc=52,
                         show_gui=false)
nodes, elements, pg = fr.nodes, fr.elements, fr.physical_nodes
nn = size(nodes, 1)
@printf("[frame] maillage : %d noeuds, %d elems (%s), %d DOF\n",
        nn, size(elements, 1), fr.element_type, 2nn)

# =============================================================================
# 3. ARTICLE NODAL LOAD
# =============================================================================

# Groupe physique "Loaded_right_bottom_edge" (bas de P3), charge nodale
# Fx=100, Fy=50 N par noeud (article §6.1).
loadnodes = pg["Loaded_right_bottom_edge"]
nl = length(loadnodes)
PF = Dict(n => [100.0, 50.0] for n in loadnodes)   # noeud => [Fx, Fy] par noeud
@printf("[frame] charge : groupe Loaded_right_bottom_edge, %d noeuds y∈[%.2f,%.2f] x∈[%.2f,%.2f] | Fx=100 Fy=50 N/noeud\n",
        nl, minimum(nodes[loadnodes, 2]), maximum(nodes[loadnodes, 2]),
        minimum(nodes[loadnodes, 1]), maximum(nodes[loadnodes, 1]))

# =============================================================================
# 4. HOMOLIB FE ASSEMBLY
# =============================================================================

mat  = ElasticMaterial(2; E = E, ν = NU, ρ = RHO, stress = true)   # plane stress
geom = precompute_geometric_data(fr.element_type, 2, 2, elements, nodes, mat)
asm  = assemble_KMF(elements, nodes, mat, 2, geom;
                    compute_mass = :consistent, PointForces = PF)
K, M, F = asm.K, asm.M, asm.F

# =============================================================================
# 5. MATRIX VALIDATION DIAGNOSTICS
# =============================================================================

@printf("[frame] K : %dx%d nnz=%d | asym rel ||K-Kᵀ||/||K||=%.1e (symetrique a la machine)\n",
        size(K, 1), size(K, 2), nnz(K), norm(K - permutedims(K)) / norm(K))
@printf("[frame] M : %dx%d nnz=%d | asym rel ||M-Mᵀ||/||M||=%.1e\n",
        size(M, 1), size(M, 2), nnz(M), norm(M - permutedims(M)) / norm(M))
# mode rigide : K doit annuler une translation d'ensemble
u_rigide = zeros(size(K, 1)); u_rigide[1:2:end] .= 1.0
@printf("[frame] K * (translation rigide x) : ||Ku||/||K||=%.1e (doit ~0)\n",
        norm(K * u_rigide) / norm(K))
# masse totale = rho * aire (epaisseur unite) : valide geometrie + masse coherente
aire = (0.2 * 2.0) * 2 + 0.2 * 1.5 + 2 * (pi / 4 * (0.4^2 - 0.2^2))
@printf("[frame] masse totale = %.2f kg vs rho*aire = %.2f kg\n", sum(M[1:2:end, 1:2:end]), RHO * aire)
@printf("[frame] F : longueur=%d, non-nuls=%d | somme Fx=%.1f Fy=%.1f N (attendu %d / %d)\n",
        length(F), count(!iszero, F), sum(F[1:2:end]), sum(F[2:2:end]), 100 * nl, 50 * nl)
