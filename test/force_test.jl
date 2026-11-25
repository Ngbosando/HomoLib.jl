# =============================================================================
#  force_test.jl - Tests de convergence d'énergie (Zienkiewicz & Taylor, 2005)
#
#  Référence :
#    O.C. Zienkiewicz, R.L. Taylor, J.Z. Zhu
#    "The Finite Element Method: Its Basis and Fundamentals", 7th ed.
#    Chapter 2, Examples 2.3 et 2.4, Problems 2.17
#
#  ─────────────────────────────────────────────────────────────────────────
#  EXEMPLE 2.3 - Poutre en cisaillement terminal (Table 2.1, p. 43)
#  ─────────────────────────────────────────────────────────────────────────
#  Géométrie : [0,L]×[-c,c],  L=100, c=10 (h=2c=20), t=1
#  Matériau  : E=1000, ν=0.25, plane stress
#  Charge    : P=80 - tractions de Timoshenko/Goodier
#
#    σx  = -3P·x·y / (2c³)
#    τxy = -3P/(4c) · [1-(y/c)²]
#
#  Tractions bord gauche  (x=0) : tx=0,  ty=-τxy  =  3P/(4c)·[1-(y/c)²]
#  Tractions bord droit   (x=L) : tx=σx, ty= τxy
#
#  CL (Zienkiewicz, p.41) :
#    u(L,0) = v(L,0) = 0   →  nœud central du bord droit : ux=uy=0
#    u(L,±c) = 0            →  coins du bord droit        : ux=0
#
#  Énergie exacte :
#    W* = Ũᵀ·K·Ũ = 3296.0
#    (« energy here is work done which is twice the stored elastic strain
#      energy », p.42 - soit W* = 2·U_strain)
#
#  Valeurs tabulées Table 2.1 :
#    Tri3 (nodes/elmts/energy) :
#      55/80/2438.020814633 → 189/320/3027.225730752 →
#      697/1280/3223.959303515 → 2673/5120/3277.628191064
#    Quad4 (elmts/energy) :
#      40/2984.863896144 → 160/3212.088124234 →
#      640/3274.561666674 → 2560/3290.607667261
#
#  ─────────────────────────────────────────────────────────────────────────
#  PATCH TEST - état de contrainte uniforme (Problem 2.17, p. 50)
#  ─────────────────────────────────────────────────────────────────────────
#  E = 2·10⁵, ν=0.3, σx=2 uniforme → déplacement linéaire exact
#  Un bon élément doit reproduire exactement un état polynomial de degré 1.
#
#  ─────────────────────────────────────────────────────────────────────────
#  AUTRES TESTS
#  ─────────────────────────────────────────────────────────────────────────
#  • Symétrie et semi-définie positivité de K avant CL
#  • Équilibre global : résidu nul (traction uniforme → solution exacte)
#  • Convergence O(h²) pour Quad4, O(h) pour Tri3 (Fig. 2.9)
# =============================================================================

using Test
using LinearAlgebra, SparseArrays

using HomoLib:
    ElasticMaterial,
    precompute_geometric_data,
    assemble_KMF,
    solve!, DirichletBC,
    force_computation,
    get_dofs_per_node

# =============================================================================
# Générateurs de maillages cartésiens
# =============================================================================

"Grille Quad4 nx×ny sur [0,Lx]×[0,Ly]."
function mesh_rect_quad4(nx::Int, ny::Int; Lx=1.0, Ly=1.0)
    dx = Lx / nx;  dy = Ly / ny
    nodes = Matrix{Float64}(undef, (nx+1)*(ny+1), 2)
    k = 1
    for j in 0:ny, i in 0:nx
        nodes[k, 1] = i*dx;  nodes[k, 2] = j*dy;  k += 1
    end
    conn = Matrix{Int}(undef, nx*ny, 4)
    e = 1
    for j in 1:ny, i in 1:nx
        n1 = (j-1)*(nx+1) + i
        conn[e, :] = [n1, n1+1, n1+(nx+1)+1, n1+(nx+1)];  e += 1
    end
    return nodes, conn
end

"Grille Tri3 nx×ny sur [0,Lx]×[0,Ly] (diagonale ↗)."
function mesh_rect_tri3(nx::Int, ny::Int; Lx=1.0, Ly=1.0)
    dx = Lx / nx;  dy = Ly / ny
    nodes = Matrix{Float64}(undef, (nx+1)*(ny+1), 2)
    k = 1
    for j in 0:ny, i in 0:nx
        nodes[k, 1] = i*dx;  nodes[k, 2] = j*dy;  k += 1
    end
    conn = Matrix{Int}(undef, 2*nx*ny, 3)
    e = 1
    for j in 1:ny, i in 1:nx
        n1 = (j-1)*(nx+1) + i
        n2, n3, n4 = n1+1, n1+(nx+1), n1+(nx+1)+1
        conn[e,   :] = [n1, n2, n4];  e += 1
        conn[e,   :] = [n1, n4, n3];  e += 1
    end
    return nodes, conn
end

"Arêtes de bord Lin2 (dictionnaire :left/:right/:bottom/:top)."
function boundary_edges(nodes::Matrix{Float64})
    xmin, xmax = minimum(nodes[:,1]), maximum(nodes[:,1])
    ymin, ymax = minimum(nodes[:,2]), maximum(nodes[:,2])

    left   = sort(findall(nodes[:,1] .≈ xmin); by=n->nodes[n,2])
    right  = sort(findall(nodes[:,1] .≈ xmax); by=n->nodes[n,2])
    bottom = sort(findall(nodes[:,2] .≈ ymin); by=n->nodes[n,1])
    top    = sort(findall(nodes[:,2] .≈ ymax); by=n->nodes[n,1])

    lin2(v) = Matrix{Int}(hcat([[v[i], v[i+1]] for i in 1:length(v)-1]...)')
    return Dict(:left=>lin2(left), :right=>lin2(right),
                :bottom=>lin2(bottom), :top=>lin2(top))
end

# =============================================================================
# EXEMPLE 2.3 - paramètres exacts Zienkiewicz (p. 41)
# =============================================================================
const BEAM_c = 10.0
const BEAM_L = 100.0
const BEAM_P = 80.0
const BEAM_E = 1000.0
const BEAM_ν = 0.25
const BEAM_I = 2.0 * BEAM_c^3 / 3.0    # I = 2tc³/3 = 666.67 (t=1)

# W* = Ũᵀ·K·Ũ = 2 × U_strain → 3296 (Tableau 2.1)
const BEAM_W_EXACT = 3296.0

# Tractions bord gauche x=0 : cisaillement pur (Zienkiewicz p.41)
#   tx = 0,  ty = −τxy = +3P/(4c)·[1−(y/c)²]
traction_left(::Float64, y::Float64) =
    [0.0, 3*BEAM_P / (4*BEAM_c) * (1.0 - (y/BEAM_c)^2)]

# Tractions bord droit x=L : flexion + cisaillement
#   tx = σx = −3P·L·y/(2c³),  ty = τxy = −3P/(4c)·[1−(y/c)²]
traction_right(::Float64, y::Float64) = [
    -3*BEAM_P * BEAM_L * y / (2*BEAM_c^3),
    -3*BEAM_P / (4*BEAM_c) * (1.0 - (y/BEAM_c)^2)
]

"""
    compute_timoshenko_energy(nx, ny, element) → W

Calcule W = Ũᵀ·K·Ũ pour la poutre de Timoshenko (Ex. 2.3).
Converge **par valeurs croissantes** vers BEAM_W_EXACT = 3296.
"""
function compute_timoshenko_energy(nx::Int, ny::Int, element::Symbol)

    # Maillage [0,L]×[0,2c], translater y → y−c pour centrer en 0
    if element === :quad4
        nodes_raw, conn = mesh_rect_quad4(nx, ny; Lx=BEAM_L, Ly=2*BEAM_c)
        el_sym, int_ord, el_face = :Quad4, 2, :Lin2
    elseif element === :tri3
        nodes_raw, conn = mesh_rect_tri3(nx, ny; Lx=BEAM_L, Ly=2*BEAM_c)
        el_sym, int_ord, el_face = :Tri3, 1, :Lin2
    else
        error("element doit être :quad4 ou :tri3")
    end
    nodes = copy(nodes_raw);  nodes[:, 2] .-= BEAM_c

    mat  = ElasticMaterial(2; E=BEAM_E, ν=BEAM_ν, stress=true)
    geom = precompute_geometric_data(el_sym, int_ord, 2, conn, nodes, mat)
    ed   = boundary_edges(nodes)

    NodalForces = Dict(
        :left  => (fᵥ=nothing, fₜ=force_computation(traction_left)),
        :right => (fᵥ=nothing, fₜ=force_computation(traction_right)),
    )
    BoundaryFace = Dict(
        :left  => (element_border=ed[:left],  element_type=el_face,
                   dim=2, nodes=nodes, int_order=int_ord),
        :right => (element_border=ed[:right], element_type=el_face,
                   dim=2, nodes=nodes, int_order=int_ord),
    )

    res    = assemble_KMF(conn, nodes, mat, 2, geom;
                          NodalForces=NodalForces, BoundaryFace=BoundaryFace)
    K_orig = res.K
    K = copy(K_orig);  F = copy(res.F)

    # ── CL exactes Zienkiewicz (p. 41) ──────────────────────────────────
    #  u(L, 0) = v(L, 0) = 0  →  nœud central bord droit : ux=uy=0
    #  u(L,±c) = 0            →  coins bord droit : ux=0
    right_nodes  = findall(nodes[:,1] .≈ BEAM_L)
    center_right = right_nodes[argmin(abs.(nodes[right_nodes, 2]))]
    top_right    = right_nodes[argmax(nodes[right_nodes, 2])]
    bot_right    = right_nodes[argmin(nodes[right_nodes, 2])]

    dpn  = get_dofs_per_node(mat)
    bc1  = DirichletBC([center_right],          trues(2),       [0.0, 0.0], dpn)
    bc2  = DirichletBC([top_right, bot_right], [true, false],   [0.0, 0.0], dpn)

    U = solve!(K, F, zeros(size(K,1)), [bc1, bc2])

    # W = Ũᵀ·K·Ũ = 2·U_strain  (convention Zienkiewicz, p. 42)
    return dot(U, K_orig * U)
end

# =============================================================================
# PATCH TEST élastique - Problem 2.17 (p. 50)
# =============================================================================

"""
    patch_test_elastic() → (err_ux, err_uy)

Patch test de Zienkiewicz : traction uniforme σx=2 sur [0,2]×[0,2].
Vérifie que Quad4 reproduit la solution linéaire exacte à la précision machine.
E = 2·10⁵, ν = 0.3 - Problem 2.17 du livre.
"""
function patch_test_elastic()
    nodes, conn = mesh_rect_quad4(4, 4; Lx=2.0, Ly=2.0)
    E = 2e5;  ν = 0.3;  σ_app = 2.0

    mat  = ElasticMaterial(2; E=E, ν=ν, stress=true)
    geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
    ed   = boundary_edges(nodes)

    NodalForces = Dict(
        :right => (fᵥ=nothing, fₜ=force_computation((x,y) -> [σ_app, 0.0])),
    )
    BoundaryFace = Dict(
        :right => (element_border=ed[:right], element_type=:Lin2,
                   dim=2, nodes=nodes, int_order=2),
    )

    res = assemble_KMF(conn, nodes, mat, 2, geom;
                       NodalForces=NodalForces, BoundaryFace=BoundaryFace)
    K = copy(res.K);  F = copy(res.F)

    dpn  = get_dofs_per_node(mat)

    left_nodes = findall(nodes[:,1] .≈ 0.0)
    bot_left   = left_nodes[argmin(nodes[left_nodes, 2])]
    bc1 = DirichletBC(left_nodes, [true, false], [0.0, 0.0], dpn)   # ux=0 à gauche
    bc2 = DirichletBC([bot_left], [false, true],  [0.0, 0.0], dpn)   # uy=0 en bas-gauche

    U = solve!(K, F, zeros(size(K,1)), [bc1, bc2])

    ux_exact = σ_app .* nodes[:,1] ./ E
    uy_exact = -ν * σ_app .* nodes[:,2] ./ E

    return maximum(abs.(U[1:2:end] .- ux_exact)),
           maximum(abs.(U[2:2:end] .- uy_exact))
end

# =============================================================================
# Taux de convergence (Fig. 2.9) - estimation de l'ordre p
# =============================================================================

"""
    estimate_convergence_order(element; meshes) → p

Estime l'ordre de convergence p depuis η_E ≈ C·hᵖ.
Le livre prédit p≈2 pour Quad4 et p≈1 pour Tri3 (Fig. 2.9).
"""
function estimate_convergence_order(element::Symbol;
        meshes=[(10,4),(20,8),(40,16),(80,32)])
    # h proportionnel à L/nx (largeur dominante)
    h_vals = [BEAM_L / nx for (nx, _) in meshes]
    W_vals = [compute_timoshenko_energy(nx, ny, element) for (nx,ny) in meshes]
    η_vals = abs.(BEAM_W_EXACT .- W_vals) ./ BEAM_W_EXACT

    # Régression log-log sur les deux derniers points (asymptotique)
    log_h = log.(h_vals[end-1:end])
    log_η = log.(η_vals[end-1:end])
    p = (log_η[2] - log_η[1]) / (log_h[2] - log_h[1])
    return p
end

# =============================================================================
# Utilitaire interne pour appliquer les CL sans exporter de symboles privés
# =============================================================================
function _apply_dirichlet!(K, f, bc::DirichletBC, dpn)
    for node in bc.nodes
        for d in 1:dpn
            bc.dof_mask[d] || continue
            g = (node-1)*dpn + d
            for j in axes(K,2); K[g,j] = 0.0; end
            K[g,g] = 1.0
            f[g]   = 0.0
        end
    end
end

# =============================================================================
# ─────────────────────────────────────────────────────────────────────────────
# TESTS
# ─────────────────────────────────────────────────────────────────────────────
# =============================================================================

@testset "Zienkiewicz & Taylor - FEM Verification (7th ed.)" begin

    # ─────────────────────────────────────────────────────────────────────
    # 1. EXEMPLE 2.3 - CONVERGENCE MONOTONE (Table 2.1)
    #    Propriété variationnelle Rayleigh-Ritz : W_h ↗ W* par valeurs
    #    croissantes (sous-estimation stricte jusqu'à la convergence).
    # ─────────────────────────────────────────────────────────────────────

    @testset "Ex 2.3 - Convergence monotone Quad4" begin
        # Maillages correspondant à Table 2.1 Quad4 : 40, 160, 640 éléments
        # → (10,4), (20,8), (40,16)
        sizes  = [(10,4), (20,8), (40,16)]
        W_vals = [compute_timoshenko_energy(nx,ny,:quad4) for (nx,ny) in sizes]

        # Convergence croissante (propriété variationnelle Ritz)
        @test all(diff(W_vals) .> 0)
        # Sous-estimation stricte (borne inférieure)
        @test all(W_vals .< BEAM_W_EXACT)
        # Valeurs tabulées Table 2.1b (±0.5%)
        @test isapprox(W_vals[1], 2984.863896144; rtol=0.005)
        @test isapprox(W_vals[2], 3212.088124234; rtol=0.005)
        @test isapprox(W_vals[3], 3274.561666674; rtol=0.005)
    end

    @testset "Ex 2.3 - Convergence monotone Tri3" begin
        # Maillages correspondant à Table 2.1 Tri3 : 80, 320, 1280 éléments
        # → (10,4), (20,8), (40,16) avec 2 Tri3 par Quad4
        sizes  = [(10,4), (20,8), (40,16)]
        W_vals = [compute_timoshenko_energy(nx,ny,:tri3) for (nx,ny) in sizes]

        @test all(diff(W_vals) .> 0)
        @test all(W_vals .< BEAM_W_EXACT)
        # Les valeurs exactes dépendent de la triangulation (uniforme ↗ ici vs alternée
        # dans le livre) - on vérifie seulement l'ordre de grandeur et la convergence.
        # Table 2.1a indique 2438 (80 élems) et 3027 (320 élems) pour triangulation alternée.
        # Notre triangulation uniforme converge plus vite : valeurs entre les deux.
        @test W_vals[1] > 2400.0     # doit dépasser la borne basse Tri3
        @test W_vals[2] > 2900.0     # progression significative
        @test W_vals[3] > 3100.0     # approche W* à moins de 5.8%
    end

    # ─────────────────────────────────────────────────────────────────────
    # 2. EXEMPLE 2.3 - PRÉCISION AU MAILLAGE FIN
    #    Vérifie les valeurs tabulées dans Table 2.1.
    # ─────────────────────────────────────────────────────────────────────

    @testset "Ex 2.3 - Précision Quad4 640 éléments (Table 2.1b)" begin
        # (40,16) → 640 élems → Table 2.1b : 3274.561666674 → erreur 0.65%
        W = compute_timoshenko_energy(40, 16, :quad4)
        @test isapprox(W, 3274.561666674; rtol=0.005)
        @test W < BEAM_W_EXACT
    end

    @testset "Ex 2.3 - Précision Tri3 1280 éléments (Table 2.1a)" begin
        # (40,16) → 1280 élems Tri3 → Table 2.1a : 3223.959303515 → erreur 2.2%
        W = compute_timoshenko_energy(40, 16, :tri3)
        @test isapprox(W, 3223.959303515; rtol=0.005)
        @test W < BEAM_W_EXACT
    end

    # ─────────────────────────────────────────────────────────────────────
    # 3. EXEMPLE 2.3 - TAUX DE CONVERGENCE (Fig. 2.9)
    #    η_E ≈ C·h^p avec p≈2 pour Quad4 et p≈1 pour Tri3
    # ─────────────────────────────────────────────────────────────────────

    @testset "Ex 2.3 - Ordre de convergence Quad4 ≈ 2 (Fig. 2.9)" begin
        p = estimate_convergence_order(:quad4; meshes=[(10,4),(20,8),(40,16),(80,32)])
        # Ordre théorique = 2 pour éléments bilinéaires Q1
        @test 1.5 ≤ p ≤ 2.5
    end

    @testset "Ex 2.3 - Ordre de convergence Tri3 ≈ 1 (Fig. 2.9)" begin
        p = estimate_convergence_order(:tri3; meshes=[(10,4),(20,8),(40,16),(80,32)])
        # Ordre théorique = 1 pour Tri3 (contrainte constante par élément).
        # Avec une triangulation uniforme (vs alternée du livre), la convergence
        # peut être super-linéaire sur certains maillages réguliers (super-convergence).
        # On vérifie que la convergence est au moins linéaire.
        @test p ≥ 0.8
    end

    # ─────────────────────────────────────────────────────────────────────
    # 4. EXEMPLE 2.3 - QUAD4 CONVERGE PLUS VITE (Fig. 2.9)
    #    La constante C est plus petite pour Quad4 grâce au terme xy
    # ─────────────────────────────────────────────────────────────────────

    @testset "Ex 2.3 - Quad4 plus précis que Tri3 (même résolution)" begin
        W_q = compute_timoshenko_energy(20, 8, :quad4)   # 160 élems
        W_t = compute_timoshenko_energy(20, 8, :tri3)    # 320 élems
        err_q = abs(BEAM_W_EXACT - W_q) / BEAM_W_EXACT
        err_t = abs(BEAM_W_EXACT - W_t) / BEAM_W_EXACT
        @test err_q < err_t
    end

    # ─────────────────────────────────────────────────────────────────────
    # 5. PATCH TEST ÉLASTIQUE - Problem 2.17 (p. 50)
    #    σx=2 uniforme → solution linéaire exacte à la précision machine
    # ─────────────────────────────────────────────────────────────────────

    @testset "Patch test - traction uniforme σx=2 (Problem 2.17)" begin
        err_ux, err_uy = patch_test_elastic()
        @test err_ux < 1e-10   # Quad4 passe le patch test exactement
        @test err_uy < 1e-10
    end

    # ─────────────────────────────────────────────────────────────────────
    # 6. PROPRIÉTÉS DE K - symétrie et semi-définie positivité
    # ─────────────────────────────────────────────────────────────────────

    @testset "Matrice K - symétrie" begin
        nodes, conn = mesh_rect_quad4(4, 4; Lx=1.0, Ly=1.0)
        mat  = ElasticMaterial(2; E=1000.0, ν=0.3, stress=true)
        geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
        K    = assemble_KMF(conn, nodes, mat, 2, geom).K
        @test isapprox(Matrix(K), Matrix(K'); atol=1e-12)
    end

    @testset "Matrice K - valeurs propres ≥ 0 (semi-définie positive)" begin
        nodes, conn = mesh_rect_quad4(3, 3; Lx=1.0, Ly=1.0)
        mat  = ElasticMaterial(2; E=500.0, ν=0.25, stress=false)
        geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
        K    = assemble_KMF(conn, nodes, mat, 2, geom).K
        λ    = eigvals(Symmetric(Matrix(K)))
        @test all(λ .≥ -1e-8)   # modes rigides → λ ≈ 0, reste > 0
    end

    @testset "Matrice K Tri3 - symétrie" begin
        nodes, conn = mesh_rect_tri3(4, 4; Lx=1.0, Ly=1.0)
        mat  = ElasticMaterial(2; E=1000.0, ν=0.3, stress=true)
        geom = precompute_geometric_data(:Tri3, 1, 2, conn, nodes, mat)
        K    = assemble_KMF(conn, nodes, mat, 2, geom).K
        @test isapprox(Matrix(K), Matrix(K'); atol=1e-12)
    end

    # ─────────────────────────────────────────────────────────────────────
    # 7. ÉQUILIBRE GLOBAL - traction uniforme → solution exacte
    #    Vérifie que l'assemblage des forces + la résolution produisent
    #    la solution analytique pour un état de déformation homogène.
    # ─────────────────────────────────────────────────────────────────────

    @testset "Traction uniforme Quad4 - solution exacte (Plan stress)" begin
        nodes, conn = mesh_rect_quad4(6, 3; Lx=2.0, Ly=1.0)
        E = 1000.0;  ν = 0.3;  σ = 5.0
        mat  = ElasticMaterial(2; E=E, ν=ν, stress=true)
        geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
        ed   = boundary_edges(nodes)

        NodalForces = Dict(
            :right => (fᵥ=nothing, fₜ=force_computation((x,y)->[σ, 0.0])),
        )
        BoundaryFace = Dict(
            :right => (element_border=ed[:right], element_type=:Lin2,
                       dim=2, nodes=nodes, int_order=2),
        )
        res = assemble_KMF(conn, nodes, mat, 2, geom;
                           NodalForces=NodalForces, BoundaryFace=BoundaryFace)
        K = copy(res.K);  F = copy(res.F)

        dpn  = get_dofs_per_node(mat)
        left = findall(nodes[:,1] .≈ 0.0)
        bl   = left[argmin(nodes[left,2])]
        bc1  = DirichletBC(left, [true, false], [0.0, 0.0], dpn)
        bc2  = DirichletBC([bl],  [false, true], [0.0, 0.0], dpn)

        U = solve!(K, F, zeros(size(K,1)), [bc1, bc2])

        @test isapprox(U[1:2:end], σ .* nodes[:,1] ./ E;        atol=1e-10)
        @test isapprox(U[2:2:end], -ν * σ .* nodes[:,2] ./ E;   atol=1e-10)
    end

    @testset "Traction uniforme Tri3 - solution exacte (Plane strain)" begin
        nodes, conn = mesh_rect_tri3(6, 3; Lx=2.0, Ly=1.0)
        E = 800.0;  ν = 0.2;  σ = 3.0
        mat  = ElasticMaterial(2; E=E, ν=ν, stress=false)  # plane strain
        geom = precompute_geometric_data(:Tri3, 1, 2, conn, nodes, mat)
        ed   = boundary_edges(nodes)

        NodalForces = Dict(
            :right => (fᵥ=nothing, fₜ=force_computation((x,y)->[σ, 0.0])),
        )
        BoundaryFace = Dict(
            :right => (element_border=ed[:right], element_type=:Lin2,
                       dim=2, nodes=nodes, int_order=1),
        )
        res = assemble_KMF(conn, nodes, mat, 2, geom;
                           NodalForces=NodalForces, BoundaryFace=BoundaryFace)
        K = copy(res.K);  F = copy(res.F)

        dpn  = get_dofs_per_node(mat)
        left = findall(nodes[:,1] .≈ 0.0)
        bl   = left[argmin(nodes[left,2])]
        bc1  = DirichletBC(left, [true, false], [0.0, 0.0], dpn)
        bc2  = DirichletBC([bl],  [false, true], [0.0, 0.0], dpn)

        U = solve!(K, F, zeros(size(K,1)), [bc1, bc2])

        # En plane strain : εx = (σx - ν·σy - ν·σz)/E = σx(1-ν²)/E
        # ux = εx·x = σ·(1-ν²)/E · x   (σy=σz=0 ici)
        ux_exact = σ * (1 - ν^2) / E .* nodes[:,1]
        uy_exact = -ν * (1 + ν) * σ / E .* nodes[:,2]
        @test isapprox(U[1:2:end], ux_exact; atol=1e-10)
        @test isapprox(U[2:2:end], uy_exact; atol=1e-10)
    end

    # ─────────────────────────────────────────────────────────────────────
    # 8. COHÉRENCE ÉNERGÉTIQUE
    #    W = Ũᵀ·K·Ũ > 0 pour tout chargement non trivial
    #    W augmente strictement avec le raffinement (propriété Ritz)
    # ─────────────────────────────────────────────────────────────────────

    @testset "Énergie positive et croissante avec raffinement" begin
        W1 = compute_timoshenko_energy(10, 4, :quad4)
        W2 = compute_timoshenko_energy(20, 8, :quad4)
        W3 = compute_timoshenko_energy(40, 16, :quad4)
        @test W1 > 0.0
        @test W1 < W2 < W3 < BEAM_W_EXACT
    end

    # ─────────────────────────────────────────────────────────────────────
    # 9. INDÉPENDANCE AU MATÉRIAU - scaling de E
    #    W ∝ 1/E pour charge donnée : doubler E divise W par 2
    # ─────────────────────────────────────────────────────────────────────

    @testset "Scaling W ∝ 1/E (cohérence matériau)" begin
        # Même problème avec deux valeurs de E différentes
        # NB : BEAM_E est une constante → on crée un problème scalé
        nodes, conn = mesh_rect_quad4(6, 3; Lx=2.0, Ly=1.0)
        ed = boundary_edges(nodes)

        function energy_for_E(E_val)
            mat  = ElasticMaterial(2; E=E_val, ν=0.25, stress=true)
            geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
            NF = Dict(:right => (fᵥ=nothing, fₜ=force_computation((x,y)->[1.0,0.0])))
            BF = Dict(:right => (element_border=ed[:right], element_type=:Lin2,
                                 dim=2, nodes=nodes, int_order=2))
            res = assemble_KMF(conn, nodes, mat, 2, geom; NodalForces=NF, BoundaryFace=BF)
            K = copy(res.K);  F = copy(res.F)
            dpn  = get_dofs_per_node(mat)
            left = findall(nodes[:,1] .≈ 0.0)
            bl   = left[argmin(nodes[left,2])]
            bc1  = DirichletBC(left, [true, false], [0.0, 0.0], dpn)
            bc2  = DirichletBC([bl],  [false, true], [0.0, 0.0], dpn)
            U = solve!(K, F, zeros(size(K,1)), [bc1, bc2])
            return dot(U, res.K * U)
        end

        W1 = energy_for_E(1000.0)
        W2 = energy_for_E(2000.0)
        # W ∝ 1/E : doubler E → W divisé par 2
        @test isapprox(W1 / W2, 2.0; rtol=1e-10)
    end

end  # @testset principal