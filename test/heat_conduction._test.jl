# =============================================================================
#  heat_conduction_test.jl — Tests de conduction de chaleur
#
#  Références :
#    Zienkiewicz & Taylor, "The Finite Element Method" 7th ed.
#    • Section 3.5 / Exemple 7.6 (p.242-244) : chaleur transiente
#    • Exemple 3.6  (p.66)  : conduction stationnaire 2D
#
#  ─────────────────────────────────────────────────────────────────────────
#  EXEMPLE 3.6 — Conduction stationnaire 2D
#  Domaine [0,1]², source Q=0, CL Dirichlet :
#    φ(x=0) = 0,  φ(x=1) = sin(πy)
#  Solution exacte : φ(x,y) = sinh(πx)/sinh(π) · sin(πy)
#  ─────────────────────────────────────────────────────────────────────────
#
#  ─────────────────────────────────────────────────────────────────────────
#  EXEMPLE 7.6 — Conduction transiente (Section 7.5.2, p.242)
#  Prisme carré L×L, Q = Q₀·e^(-αt), φ=0 aux bords, φ(t=0)=0
#  Paramètres : L=c=Q₀=α=1,  k = 0.75/π²
#  Méthode : θ-schéma (θ=0.5, Crank-Nicolson), maillage 20×20 Quad4 (1/4)
#  Solution de référence : série de Fourier (Eq. 3.57-3.59)
#    φ(x,y,t) = Σ_{m,n=1,3,5,...} N_mn(x,y) · φ̃_mn(t)
#    φ̃_mn(t) = A_mn · (e^(-αt) - e^(-K_mn/C_mn · t))
#  Variable normalisée : ỹ = (π²c/16Q₀) · φ(0,0,t)
#  Valeurs tabulées (M=N=3) : pic ≈ 0.261 à t ≈ 0.89
#  ─────────────────────────────────────────────────────────────────────────

using Test
using LinearAlgebra, SparseArrays

using HomoLib:
    ThermalMaterial,
    precompute_geometric_data,
    assemble_KMF,
    solve!, DirichletBC,
    get_dofs_per_node

# =============================================================================
# Maillages
# =============================================================================

function mesh_quad4(nx, ny; Lx=1.0, Ly=1.0)
    dx = Lx/nx; dy = Ly/ny
    nodes = Matrix{Float64}(undef, (nx+1)*(ny+1), 2)
    k = 1
    for j in 0:ny, i in 0:nx
        nodes[k,1] = i*dx; nodes[k,2] = j*dy; k += 1
    end
    conn = Matrix{Int}(undef, nx*ny, 4)
    e = 1
    for j in 1:ny, i in 1:nx
        n1 = (j-1)*(nx+1) + i
        conn[e,:] = [n1, n1+1, n1+(nx+1)+1, n1+(nx+1)]; e += 1
    end
    return nodes, conn
end

function mesh_tri3(nx, ny; Lx=1.0, Ly=1.0)
    dx = Lx/nx; dy = Ly/ny
    nodes = Matrix{Float64}(undef, (nx+1)*(ny+1), 2)
    k = 1
    for j in 0:ny, i in 0:nx
        nodes[k,1] = i*dx; nodes[k,2] = j*dy; k += 1
    end
    conn = Matrix{Int}(undef, 2*nx*ny, 3)
    e = 1
    for j in 1:ny, i in 1:nx
        n1 = (j-1)*(nx+1) + i
        conn[e,  :] = [n1, n1+1, n1+(nx+1)+1]; e += 1
        conn[e,  :] = [n1, n1+(nx+1)+1, n1+(nx+1)]; e += 1
    end
    return nodes, conn
end

# =============================================================================
# Solution analytique — Série de Fourier (Eq. 3.57-3.59)
# Paramètres : L=c=Q₀=α=1,  k = 0.75/π²
# =============================================================================

"""
    fourier_phi_center(t; M_max=9)

Température exacte au centre du prisme (x=y=0) à l'instant t,
calculée par la série de Fourier tronquée à M_max termes impairs.
Voir Zienkiewicz Eq. (3.57)-(3.59).
"""
function fourier_phi_center(t::Float64; M_max::Int=9)
    L = 1.0; c = 1.0; Q₀ = 1.0; α = 1.0; k = 0.75/π^2
    φ = 0.0
    for m in 1:2:M_max
        for n in 1:2:M_max
            K_mn = π^2 * k * (m^2 + n^2) / 4
            C_mn = L^2 * c / 4
            f_mn0 = 4Q₀ * L^2 / (m*n*π^2) * (-1)^((m+3)÷2) * (-1)^((n+3)÷2)
            denom = K_mn - α * C_mn
            A_mn  = abs(denom) < 1e-14 ? (-f_mn0*t*exp(-α*t)/C_mn) : f_mn0/denom
            # N_mn(0,0) = cos(0)*cos(0) = 1
            φ += A_mn * (exp(-α*t) - exp(-K_mn/C_mn * t))
        end
    end
    return φ
end

"""Variable normalisée : ỹ = (π²c/16Q₀) · φ"""
normalize_phi(φ) = (π^2 / 16.0) * φ   # c=Q₀=1

# =============================================================================
# Solveur thermique transitoire — θ-schéma
# K·T + C·dT/dt + f = 0
# θ-scheme : (C/Δt + θK)·T_{n+1} = (C/Δt - (1-θ)K)·T_n - θ·f_{n+1} - (1-θ)·f_n
# =============================================================================

"""
    assemble_thermal_mass(conn, nodes, mat, geom, dim) → C

Assemble la matrice de capacité thermique C_ab = ∫ N_a·c·N_b dΩ.
"""
function assemble_thermal_mass(conn, nodes, geom, c_val::Float64)
    n_nodes = size(nodes, 1)
    n_elem, NN = size(conn)
    I_idx = Int[]; J_idx = Int[]; V_vals = Float64[]
    for e in 1:n_elem
        jac_data = geom.jacobian_transformation_data
        shp_data  = geom.shape_function_data
        NGP = size(shp_data.N, 1)   # nombre de points de Gauss
        Ke = zeros(NN, NN)
        for q in 1:NGP
            detJ, _, _ = jac_data[q, e]
            N = shp_data.N[q]
            w = shp_data.weights[q]
            Ke .+= w * detJ * c_val .* (N * N')
        end
        for i in 1:NN, j in 1:NN
            push!(I_idx, conn[e,i]); push!(J_idx, conn[e,j]); push!(V_vals, Ke[i,j])
        end
    end
    return sparse(I_idx, J_idx, V_vals, n_nodes, n_nodes)
end

"""
    transient_phi_center(n_steps, dt; n=20, θ=0.5) → Vector{Float64}

Résout le problème transitoire de l'Exemple 7.6 sur un quart de domaine [0,L/2]²
(symétrie) avec maillage n×n Quad4 et pas de temps dt sur n_steps pas.
Retourne la température au nœud central à chaque pas de temps.
"""
function transient_phi_center(n_steps::Int, dt::Float64;
                               n::Int=20, θ::Float64=0.5)
    L = 1.0; c = 1.0; Q₀ = 1.0; α = 1.0; k_val = 0.75/π^2

    # Maillage sur [0, L/2]×[0, L/2] avec symétrie
    nodes, conn = mesh_quad4(n, n; Lx=L/2, Ly=L/2)
    mat  = ThermalMaterial(2; k=k_val)
    geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)

    n_dofs = size(nodes, 1)
    dpn    = get_dofs_per_node(mat)  # = 1

    # Matrice de rigidité (stationnaire)
    res_stat = assemble_KMF(conn, nodes, mat, 2, geom)
    K = res_stat.K   # conductivité

    # Matrice de capacité C_ab = ∫ N_a·c·N_b dΩ
    C = assemble_thermal_mass(conn, nodes, geom, c)

    # CL : φ=0 sur tous les bords externes
    # Sur [0,L/2]×[0,L/2] : bords x=L/2 et y=L/2 ont φ=0 (condition Dirichlet)
    # Bords x=0 et y=0 sont des axes de symétrie → flux nul (Neumann naturel)
    right_nodes  = findall(nodes[:,1] .≈ L/2)
    top_nodes    = findall(nodes[:,2] .≈ L/2)
    bnd_nodes    = unique(vcat(right_nodes, top_nodes))

    # Nœud central = nœud à (0,0)
    center_node  = findfirst(r -> r[1] ≈ 0.0 && r[2] ≈ 0.0, eachrow(nodes))

    # Fonction de source à l'instant t : f(t) = ∫ N·Q(t) dΩ
    # f(t) = Q₀·e^(-αt) · f_const   avec f_const = ∫N dΩ assemblé
    # On peut assembler f_const une fois
    function source_vector(t_val::Float64)
        # Re-assembler avec Q = Q₀·e^(-αt) en utilisant force_computation serait idéal,
        # mais ici on utilise la structure de l'assembleur.
        # On exploite que f est linéaire en Q : f(t) = exp(-α*t) * f_0
        # Assemblons f_0 = ∫ N·Q₀ dΩ directement
        n_e, NN_e = size(conn)
        f_out = zeros(n_dofs)
        for e in 1:n_e
            jac_data = geom.jacobian_transformation_data
            shp_data  = geom.shape_function_data
            NGP = size(shp_data.N, 1)
            fe = zeros(NN_e)
            for q in 1:NGP
                detJ, _, _ = jac_data[q, e]
                N = shp_data.N[q]
                w = shp_data.weights[q]
                fe .+= w * detJ * Q₀ .* N
            end
            f_out[conn[e,:]] .+= fe
        end
        return exp(-α * t_val) .* f_out
    end

    # Schéma de Crank-Nicolson (θ=0.5) :
    # ODE : C·dT/dt + K·T + f = 0  →  C·dT/dt = -K·T - f
    # Discrétisation θ-scheme :
    # (C/dt + θK)·T_{n+1} = (C/dt - (1-θ)K)·T_n - θ·f_{n+1} - (1-θ)·f_n
    # Note : f est le vecteur de source (positif = chaleur ajoutée),
    # il passe au RHS avec un signe + car C·dT/dt = -K·T - f
    T = zeros(n_dofs)
    phi_center = zeros(n_steps + 1)
    phi_center[1] = T[center_node]

    A_mat = C/dt .+ θ .* K

    for step in 1:n_steps
        t_n   = (step-1) * dt
        t_np1 = step * dt
        f_n   = source_vector(t_n)
        f_np1 = source_vector(t_np1)

        # RHS : (C/dt - (1-θ)K)·T_n  +  θ·f_{n+1} + (1-θ)·f_n
        # Convention : K·T + C·dT/dt = f  (f = source thermique positive)
        rhs = (C/dt .- (1-θ) .* K) * T .+ θ .* f_np1 .+ (1-θ) .* f_n

        # Appliquer les CL Dirichlet φ=0 sur les bords
        A_bc = copy(A_mat)
        for nd in bnd_nodes
            A_bc[nd,:] .= 0.0
            A_bc[:,nd] .= 0.0
            A_bc[nd,nd] = 1.0
            rhs[nd] = 0.0
        end

        T = A_bc \ rhs
        phi_center[step+1] = T[center_node]
    end

    return phi_center
end

# =============================================================================
# TESTS
# =============================================================================

@testset "Conduction de chaleur — Tests Zienkiewicz" begin

    # ─────────────────────────────────────────────────────────────────────────
    # 1. CONDUCTION STATIONNAIRE — Patch test thermique
    #    Gradient uniforme ∂T/∂x = 1 → T = x (solution exacte pour tout maillage)
    # ─────────────────────────────────────────────────────────────────────────

    @testset "Stationnaire — patch test gradient uniforme (Quad4)" begin
        nodes, conn = mesh_quad4(6, 4; Lx=2.0, Ly=1.0)
        mat  = ThermalMaterial(2; k=1.0)
        geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
        res  = assemble_KMF(conn, nodes, mat, 2, geom)
        K = copy(res.K); F = copy(res.F)
        dpn = get_dofs_per_node(mat)

        # CL : T=0 à gauche, T=2 à droite
        left  = findall(nodes[:,1] .≈ 0.0)
        right = findall(nodes[:,1] .≈ 2.0)
        bc1 = DirichletBC(left,  trues(1), [0.0], 1)
        bc2 = DirichletBC(right, trues(1), [2.0], 1)
        T = solve!(K, F, zeros(size(K,1)), [bc1, bc2])

        @test isapprox(T, nodes[:,1]; atol=1e-10)
    end

    @testset "Stationnaire — patch test gradient uniforme (Tri3)" begin
        nodes, conn = mesh_tri3(6, 4; Lx=2.0, Ly=1.0)
        mat  = ThermalMaterial(2; k=1.0)
        geom = precompute_geometric_data(:Tri3, 1, 2, conn, nodes, mat)
        res  = assemble_KMF(conn, nodes, mat, 2, geom)
        K = copy(res.K); F = copy(res.F)
        dpn = get_dofs_per_node(mat)

        left  = findall(nodes[:,1] .≈ 0.0)
        right = findall(nodes[:,1] .≈ 2.0)
        bc1 = DirichletBC(left,  trues(1), [0.0], 1)
        bc2 = DirichletBC(right, trues(1), [2.0], 1)
        T = solve!(K, F, zeros(size(K,1)), [bc1, bc2])

        @test isapprox(T, nodes[:,1]; atol=1e-10)
    end

    # ─────────────────────────────────────────────────────────────────────────
    # 2. CONDUCTION STATIONNAIRE — Solution sin/cos (Exemple 3.6)
    #    T(x,y) = sinh(πx)/sinh(π) · sin(πy)
    #    → convergence O(h²) pour Quad4
    # ─────────────────────────────────────────────────────────────────────────

    @testset "Stationnaire — solution sinh·sin (convergence Quad4)" begin
        T_exact(x,y) = sinh(π*x)/sinh(π) * sin(π*y)

        function err_sinh(n)
            nodes, conn = mesh_quad4(n, n)
            mat  = ThermalMaterial(2; k=1.0)
            geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
            res  = assemble_KMF(conn, nodes, mat, 2, geom)
            K = Matrix(res.K);  F = zeros(size(K,1))
            N = size(K,1)

            # Identifier tous les noeuds Dirichlet et leurs valeurs
            left   = findall(nodes[:,1] .≈ 0.0)
            bottom = findall(nodes[:,2] .≈ 0.0)
            top    = findall(nodes[:,2] .≈ 1.0)
            right  = findall(nodes[:,1] .≈ 1.0)

            dirichlet = Dict{Int,Float64}()
            for nd in left;   dirichlet[nd] = 0.0 end
            for nd in bottom; dirichlet[nd] = 0.0 end
            for nd in top;    dirichlet[nd] = 0.0 end
            for nd in right;  dirichlet[nd] = T_exact(nodes[nd,1], nodes[nd,2]) end

            dir_set = Set(keys(dirichlet))
            free    = [i for i in 1:N if i ∉ dir_set]

            # Étape 1 : pour chaque DOF Dirichlet, soustraire K[i,nd]*val
            # sur les noeuds libres SEULEMENT (évite les interactions entre Dirichlet)
            for (nd, val) in dirichlet
                val == 0.0 && continue   # optimisation : rien à soustraire
                for i in free
                    F[i] -= K[i, nd] * val
                end
                F[nd] = val
            end
            # Imposer les valeurs Dirichlet manquantes (val==0)
            for (nd, val) in dirichlet
                if val == 0.0; F[nd] = 0.0 end
            end

            # Étape 2 : zérer lignes et colonnes Dirichlet
            for nd in keys(dirichlet)
                K[nd, :] .= 0.0
                K[:, nd] .= 0.0
                K[nd, nd] = 1.0
            end

            T = K \ F
            T_ref = [T_exact(nodes[i,1], nodes[i,2]) for i in 1:N]
            return maximum(abs.(T .- T_ref))
        end

        e1 = err_sinh(8)
        e2 = err_sinh(16)
        e3 = err_sinh(32)

        @test e1 < 5e-3      # < 0.5% pour n=8 (erreur O(h²) avec h=1/8)
        @test e2 < e1        # convergence croissante
        @test e3 < e2
        # Ordre de convergence ≥ 1
        p = log(e1/e2) / log(2)
        @test p ≥ 1.0
    end

    # ─────────────────────────────────────────────────────────────────────────
    # 3. CONDUCTION TRANSITOIRE — Solution de Fourier (Exemple 7.6, p.242)
    #    Paramètres : L=c=Q₀=α=1, k=0.75/π²
    #    Méthode : Crank-Nicolson (θ=0.5), maillage 20×20 Quad4, Δt=0.01
    #    Référence : Fig 7.9 — température normalisée au centre
    # ─────────────────────────────────────────────────────────────────────────

    @testset "Transitoire — Exemple 7.6 Zienkiewicz (Fig 7.9)" begin
        # Résoudre jusqu'à t=4 avec Δt=0.01 (400 pas)
        dt = 0.01; n_steps = 400
        phi = transient_phi_center(n_steps, dt; n=20, θ=0.5)

        # Pas de temps correspondant aux instants de référence
        t_vals = [0.5, 1.0, 1.5, 2.0, 3.0]
        # Valeurs analytiques (série de Fourier M=N=9)
        phi_ref = [fourier_phi_center(t; M_max=9) for t in t_vals]

        for (t, φ_ref) in zip(t_vals, phi_ref)
            step = round(Int, t/dt)
            φ_fem = phi[step+1]
            ỹ_fem = normalize_phi(φ_fem)
            ỹ_ref = normalize_phi(φ_ref)
            # Tolérance : 5% (maillage 20×20, Δt=0.01, Crank-Nicolson)
            @test isapprox(ỹ_fem, ỹ_ref; rtol=0.05)
        end
    end

    @testset "Transitoire — condition initiale φ(t=0)=0" begin
        phi = transient_phi_center(10, 0.01; n=10, θ=0.5)
        @test phi[1] ≈ 0.0
    end

    @testset "Transitoire — température ≥ 0 pour tout t (source positive)" begin
        phi = transient_phi_center(100, 0.01; n=10, θ=0.5)
        @test all(phi .≥ -1e-10)
    end

    @testset "Transitoire — pic normalisé ≈ 0.26 (Fig 7.9)" begin
        dt = 0.01; n_steps = 200
        phi = transient_phi_center(n_steps, dt; n=20, θ=0.5)
        phi_norm = normalize_phi.(phi)
        peak = maximum(phi_norm)

        # Fig 7.9 montre un pic normalisé (π²c/16Q₀)·φ_max ≈ 0.26
        @test 0.22 ≤ peak ≤ 0.30
    end

    @testset "Transitoire — décroissance après le pic" begin
        dt = 0.01; n_steps = 400
        phi = transient_phi_center(n_steps, dt; n=20, θ=0.5)
        phi_norm = normalize_phi.(phi)

        # Trouver le pas du pic
        peak_step = argmax(phi_norm)

        # Après le pic, la solution doit décroître monotoniquement
        tail = phi_norm[peak_step:end]
        @test all(diff(tail) .≤ 1e-6)
    end

    # ─────────────────────────────────────────────────────────────────────────
    # 4. PROPRIÉTÉS DE LA MATRICE K THERMIQUE
    # ─────────────────────────────────────────────────────────────────────────

    @testset "Matrice K thermique — symétrie et semi-définie positive" begin
        nodes, conn = mesh_quad4(5, 5)
        mat  = ThermalMaterial(2; k=2.5)
        geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
        K    = assemble_KMF(conn, nodes, mat, 2, geom).K

        @test isapprox(Matrix(K), Matrix(K'); atol=1e-12)
        λ = eigvals(Symmetric(Matrix(K)))
        @test all(λ .≥ -1e-10)
    end

    @testset "Matrice K thermique — scaling ∝ k" begin
        nodes, conn = mesh_quad4(4, 4)
        function K_for(k_val)
            mat  = ThermalMaterial(2; k=k_val)
            geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
            return assemble_KMF(conn, nodes, mat, 2, geom).K
        end
        K1 = K_for(1.0); K2 = K_for(3.0)
        @test isapprox(Matrix(K2), 3.0 .* Matrix(K1); rtol=1e-12)
    end

    # ─────────────────────────────────────────────────────────────────────────
    # 5. CONDUCTION ANISOTROPE — vérification que k tensoriel ≠ k scalaire
    # ─────────────────────────────────────────────────────────────────────────

    @testset "Conduction anisotrope — k tensoriel" begin
        # k_xx=2, k_yy=1, k_xy=0 → tenseur anisotrope
        nodes, conn = mesh_quad4(6, 6; Lx=1.0, Ly=1.0)
        k_tensor = [2.0 0.0; 0.0 1.0]
        # Pour un tenseur, utiliser κ= (pas k= qui attend un scalaire)
        mat  = ThermalMaterial(2; κ=k_tensor)
        geom = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat)
        K    = assemble_KMF(conn, nodes, mat, 2, geom).K

        # La matrice K avec k anisotrope doit être ≠ à celle avec k scalaire k=1
        mat_iso = ThermalMaterial(2; k=1.0)
        geom_iso = precompute_geometric_data(:Quad4, 2, 2, conn, nodes, mat_iso)
        K_iso = assemble_KMF(conn, nodes, mat_iso, 2, geom_iso).K

        @test !isapprox(Matrix(K), Matrix(K_iso); atol=1e-6)
        # K anisotrope doit aussi être symétrique
        @test isapprox(Matrix(K), Matrix(K'); atol=1e-12)
    end

end  # @testset principal 