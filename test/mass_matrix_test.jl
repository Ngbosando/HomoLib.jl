using Test
using HomoLib: ElasticMaterial, ThermalMaterial, PiezoelectricMaterial,
               precompute_geometric_data, assemble_KMF
using LinearAlgebra, SparseArrays

# ─── Elastic tests ──────────────────────────────────────────────

@testset "Mass matrix — Elastic Tri3 consistent" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1, 2, 3], 1, 3)
    dim = 2
    ρ = 7800.0
    mat = ElasticMaterial(dim; E=210.0, ν=0.3, ρ=ρ)
    geom = precompute_geometric_data(:Tri3, 2, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:consistent)
    M = Matrix(result.M)

    area = 0.5
    total_mass = ρ * area

    # Symmetric
    @test isapprox(M, M'; atol=1e-12)

    # Rigid body translation test: e_d' * M * e_d = ρ*A
    for d in 1:dim
        e_d = zeros(dim * 3)
        for i in 1:3; e_d[(i-1)*dim + d] = 1.0; end
        @test isapprox(dot(e_d, M * e_d), total_mass; rtol=1e-12)
    end

    # Consistent mass for Tri3: M_ii = ρ*A/6, M_ij = ρ*A/12 per DOF direction
    mii = ρ * area / 6
    mij = ρ * area / 12
    for α in 1:dim
        for i in 1:3, j in 1:3
            row = (i-1)*dim + α
            col = (j-1)*dim + α
            expected = i == j ? mii : mij
            @test isapprox(M[row, col], expected; rtol=1e-12)
        end
    end
end

@testset "Mass matrix — Elastic Tri3 lumped" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1, 2, 3], 1, 3)
    dim = 2
    ρ = 7800.0
    mat = ElasticMaterial(dim; E=210.0, ν=0.3, ρ=ρ)
    geom = precompute_geometric_data(:Tri3, 2, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:lumped)
    M = Matrix(result.M)

    area = 0.5
    total_mass = ρ * area

    # Lumped: diagonal only
    for i in 1:size(M,1), j in 1:size(M,2)
        if i != j
            @test isapprox(M[i,j], 0.0; atol=1e-14)
        end
    end

    # Sum of diagonal = D × total_mass
    @test isapprox(sum(diag(M)), dim * total_mass; rtol=1e-12)

    # Each node gets ρ*A/3 per DOF direction
    m_node = ρ * area / 3
    for i in 1:size(M,1)
        @test isapprox(M[i,i], m_node; rtol=1e-12)
    end
end

# ─── Thermal tests ──────────────────────────────────────────────

@testset "Mass matrix — Thermal Tri3 consistent" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1, 2, 3], 1, 3)
    dim = 2
    ρ = 2700.0; c = 900.0
    mat = ThermalMaterial(dim; k=237.0, ρ=ρ, c=c)
    geom = precompute_geometric_data(:Tri3, 2, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:consistent)
    C = Matrix(result.M)

    area = 0.5
    ρc_A = ρ * c * area

    # Symmetric
    @test isapprox(C, C'; atol=1e-10)

    # 1' * C * 1 = ρ*c*A
    @test isapprox(dot(ones(3), C * ones(3)), ρc_A; rtol=1e-12)

    # Consistent: C_ii = ρ*c*A/6, C_ij = ρ*c*A/12
    cii = ρc_A / 6
    cij = ρc_A / 12
    for i in 1:3, j in 1:3
        expected = i == j ? cii : cij
        @test isapprox(C[i, j], expected; rtol=1e-12)
    end
end

@testset "Mass matrix — Thermal Tri3 lumped" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1, 2, 3], 1, 3)
    dim = 2
    ρ = 2700.0; c = 900.0
    mat = ThermalMaterial(dim; k=237.0, ρ=ρ, c=c)
    geom = precompute_geometric_data(:Tri3, 2, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:lumped)
    C = Matrix(result.M)

    area = 0.5
    ρc_A = ρ * c * area
    c_node = ρc_A / 3

    for i in 1:3, j in 1:3
        if i == j
            @test isapprox(C[i,j], c_node; rtol=1e-12)
        else
            @test isapprox(C[i,j], 0.0; atol=1e-10)
        end
    end
end

# ─── Higher-order & Quad tests ──────────────────────────────────

@testset "Mass matrix — Elastic Quad4 consistent" begin
    coords = [-1.0 -1.0; 1.0 -1.0; 1.0 1.0; -1.0 1.0]
    conn = reshape([1, 2, 3, 4], 1, 4)
    dim = 2
    ρ = 1000.0
    mat = ElasticMaterial(dim; E=100.0, ν=0.25, ρ=ρ)
    geom = precompute_geometric_data(:Quad4, 2, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:consistent)
    M = Matrix(result.M)

    area = 4.0
    total_mass = ρ * area

    @test isapprox(M, M'; atol=1e-12)

    # Rigid body translation
    for d in 1:dim
        e_d = zeros(dim * 4)
        for i in 1:4; e_d[(i-1)*dim + d] = 1.0; end
        @test isapprox(dot(e_d, M * e_d), total_mass; rtol=1e-12)
    end

    # Positive semi-definite
    @test all(eigvals(Symmetric(M)) .>= -1e-12)
end

@testset "Mass matrix — Elastic Tri6 consistent" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0;
              0.5 0.0; 0.5 0.5; 0.0 0.5]
    conn = reshape([1, 2, 3, 4, 5, 6], 1, 6)
    dim = 2
    ρ = 5000.0
    mat = ElasticMaterial(dim; E=70.0, ν=0.33, ρ=ρ)
    geom = precompute_geometric_data(:Tri6, 4, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:consistent)
    M = Matrix(result.M)

    area = 0.5
    total_mass = ρ * area

    @test isapprox(M, M'; atol=1e-12)

    # Rigid body translation
    for d in 1:dim
        e_d = zeros(dim * 6)
        for i in 1:6; e_d[(i-1)*dim + d] = 1.0; end
        @test isapprox(dot(e_d, M * e_d), total_mass; rtol=1e-8)
    end

    @test all(eigvals(Symmetric(M)) .>= -1e-12)
end

# ─── Pri6 (linear prism) ────────────────────────────────────────

@testset "Mass matrix — Elastic Pri6 consistent" begin
    # Reference prism: triangle (ξ,η) with L1=1-ξ-η, ζ∈[-1,1]
    # Volume = area_tri * 2 = 0.5 * 2 = 1
    coords = [0.0 0.0 -1.0;
              1.0 0.0 -1.0;
              0.0 1.0 -1.0;
              0.0 0.0  1.0;
              1.0 0.0  1.0;
              0.0 1.0  1.0]
    conn = reshape([1, 2, 3, 4, 5, 6], 1, 6)
    dim = 3
    ρ = 7800.0
    mat = ElasticMaterial(dim; E=2.1e11, ν=0.3, ρ=ρ)
    geom = precompute_geometric_data(:Pri6, 2, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:consistent)
    M = Matrix(result.M)
    K = Matrix(result.K)

    V = 1.0
    total_mass = ρ * V

    @test isapprox(M, M'; atol=1e-8)
    @test isapprox(K, K'; rtol=1e-10)

    # Rigid body translation → total mass in each direction
    for d in 1:dim
        e_d = zeros(dim * 6)
        for i in 1:6; e_d[(i-1)*dim + d] = 1.0; end
        @test isapprox(dot(e_d, M * e_d), total_mass; rtol=1e-10)
        # Rigid translations must be in kernel of K
        @test isapprox(norm(K * e_d), 0.0; atol=1e-4 * norm(K))
    end

    # Positive semi-definite
    @test all(eigvals(Symmetric(M)) .>= -1e-8)
    λK = eigvals(Symmetric(K))
    @test all(λK .>= -1e-4 * maximum(abs.(λK)))

    # K should have 6 zero eigenvalues (rigid body modes in 3D)
    n_zero = count(λ -> abs(λ) <= 1e-4 * maximum(abs.(λK)), λK)
    @test n_zero == 6
end

@testset "Mass matrix — Elastic Pri6 lumped" begin
    coords = [0.0 0.0 -1.0;
              1.0 0.0 -1.0;
              0.0 1.0 -1.0;
              0.0 0.0  1.0;
              1.0 0.0  1.0;
              0.0 1.0  1.0]
    conn = reshape([1, 2, 3, 4, 5, 6], 1, 6)
    dim = 3
    ρ = 1000.0
    mat = ElasticMaterial(dim; E=1.0e9, ν=0.3, ρ=ρ)
    geom = precompute_geometric_data(:Pri6, 2, dim, conn, coords, mat)

    result = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:lumped)
    M = Matrix(result.M)

    V = 1.0
    total_mass = ρ * V

    for i in 1:size(M,1), j in 1:size(M,2)
        i == j || @test isapprox(M[i,j], 0.0; atol=1e-10)
    end
    @test isapprox(sum(diag(M)), dim * total_mass; rtol=1e-10)
end

# ─── Backward compat & multi-element ────────────────────────────

@testset "Mass matrix — backward compatibility (Bool)" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1, 2, 3], 1, 3)
    dim = 2
    mat = ElasticMaterial(dim; E=210.0, ν=0.3, ρ=7800.0)
    geom = precompute_geometric_data(:Tri3, 2, dim, conn, coords, mat)

    result_bool = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=true)
    result_sym  = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:consistent)
    @test isapprox(Matrix(result_bool.M), Matrix(result_sym.M); atol=1e-14)

    result_none = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=false)
    @test nnz(result_none.M) == 0
end

@testset "Mass matrix — multi-element Tri3" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0]
    conn = [1 2 3; 2 4 3]
    dim = 2
    ρ = 1.0
    mat = ElasticMaterial(dim; E=1.0, ν=0.0, ρ=ρ)
    geom = precompute_geometric_data(:Tri3, 2, dim, conn, coords, mat)

    result_c = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:consistent)
    result_l = assemble_KMF(conn, coords, mat, dim, geom; compute_mass=:lumped)
    Mc = Matrix(result_c.M)
    Ml = Matrix(result_l.M)

    total_area = 1.0
    total_mass = ρ * total_area
    n = size(Mc, 1)

    # Rigid body translation: same total mass for both
    for d in 1:dim
        e_d = zeros(n)
        for i in 1:4; e_d[(i-1)*dim + d] = 1.0; end
        @test isapprox(dot(e_d, Mc * e_d), total_mass; rtol=1e-12)
        @test isapprox(dot(e_d, Ml * e_d), total_mass; rtol=1e-12)
    end

    # Consistent: symmetric
    @test isapprox(Mc, Mc'; atol=1e-12)

    # Lumped: off-diagonal = 0
    for i in 1:n, j in 1:n
        if i != j
            @test isapprox(Ml[i,j], 0.0; atol=1e-14)
        end
    end
end
