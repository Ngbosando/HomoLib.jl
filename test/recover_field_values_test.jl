using Test
using HomoLib: recover_field_values, ThermalMaterial, PiezoelectricMaterial, ElasticMaterial,
               precompute_geometric_data, get_node_wise_permutation
using Statistics, LinearAlgebra
@testset "Recover Field Values Thermal" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1,2,3], 1, 3)
    element_type = :Tri3
    order = 1
    dim = 2
    mat = ThermalMaterial(2, k=1.5)
    # Precompute data
    Geometric_Data = precompute_geometric_data(
        element_type, 1, dim,
        conn, coords, mat
    );
    a = 2.0
    b = 3.0
    Tvec = [0.0, a, b]
    Uresult = (T = Tvec,)

    recovered = recover_field_values(mat,conn, coords, Uresult,
                                     Geometric_Data)

    expected_grad = [a, b]
    expected_flux = -1.5 .* expected_grad

    for i in 1:3
        @test isapprox(recovered.grad_temp[i,1], expected_grad[1]; atol=1e-12)
        @test isapprox(recovered.grad_temp[i,2], expected_grad[2]; atol=1e-12)
        @test isapprox(recovered.flux[i,1], expected_flux[1]; atol=1e-12)
        @test isapprox(recovered.flux[i,2], expected_flux[2]; atol=1e-12)
    end
end


@testset "Recover Field Values Piezoelectric" begin
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1,2,3], 1, 3)
    element_type = :Tri3
    order = 1
    dim = 2

    e_tensor = [0.2 0.1 0.0;
                -0.1 0.3 0.0]
    ϵ_tensor = Matrix{Float64}(I, 2, 2)
    E=1.0 
    ν=0.0
    E_mod = E / (1 - ν^2)
    C_piezo = E_mod * [1.0 ν 0.0;
                    ν 1.0 0.0;
                    0.0 0.0 (1 - ν)/2]

    mat = PiezoelectricMaterial(2, C=C_piezo, ε=ϵ_tensor, e=e_tensor)
                       
    # Precompute data
    Geometric_Data = precompute_geometric_data(
        element_type, order, dim,
        conn, coords, mat
    );                

    α = 1e-3
    β = 2e-3
    c = 0.5
    d = -0.1
    Uvec = [0.0, 0.0, α, 0.0, 0.0, β]
    ϕvec = [0.0, c, d]
    Uϕ = vcat(Uvec, ϕvec)
    nn = div(length(Uϕ),3)
    perm = get_node_wise_permutation(mat, nn)

    Uresult = (U = Uϕ[perm], ϕ = Uϕ[perm])

    recovered = recover_field_values(mat,conn, coords, Uresult,
                                     Geometric_Data)
    ε_expected = [α, β, 0.0]
    # E = -∇φ = -G·φ_e, with G the gradient operator and φ_e = [0, c, d]
    # G·φ_e = [∂φ/∂x, ∂φ/∂y] = [c, d] for linear Tri3
    # So E = -[c, d]
    E_expected = -[c, d]
    σ_expected = mat.tensors[1] * ε_expected - transpose(e_tensor) * E_expected
    D_expected = e_tensor * ε_expected + ϵ_tensor * E_expected

    for i in 1:3
        @test isapprox(recovered.strain[i,1], ε_expected[1]; atol=1e-12)
        @test isapprox(recovered.strain[i,2], ε_expected[2]; atol=1e-12)
        @test isapprox(recovered.strain[i,3], ε_expected[3]; atol=1e-12)

        @test isapprox(recovered.stress[i,1], σ_expected[1]; atol=1e-12)
        @test isapprox(recovered.stress[i,2], σ_expected[2]; atol=1e-12)
        @test isapprox(recovered.stress[i,3], σ_expected[3]; atol=1e-12)

        @test isapprox(recovered.elec_field[i,1], E_expected[1]; atol=1e-12)
        @test isapprox(recovered.elec_field[i,2], E_expected[2]; atol=1e-12)

        @test isapprox(recovered.elec_disp[i,1], D_expected[1]; atol=1e-12)
        @test isapprox(recovered.elec_disp[i,2], D_expected[2]; atol=1e-12)
    end
end


# ─── Elastic recovery tests ──────────────────────────────────

@testset "Recover Field Values Elastic — Tri3 uniform strain" begin
    # Single Tri3 element, linear displacement → uniform strain
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1, 2, 3], 1, 3)
    dim = 2

    E_val = 210.0;  ν_val = 0.3
    mat = ElasticMaterial(dim; E=E_val, ν=ν_val)  # plane strain
    C = mat.C

    geom = precompute_geometric_data(:Tri3, 1, dim, conn, coords, mat)

    # Displacement: u(x,y) = [α*x + β*y, γ*x + δ*y]
    # → ε₁₁ = α, ε₂₂ = δ, γ₁₂ = β + γ  (engineering shear)
    α, β, γ, δ = 1e-3, 0.5e-3, -0.2e-3, 2e-3

    # Node displacements: node 1=(0,0), node 2=(1,0), node 3=(0,1)
    # u = [u1x, u1y, u2x, u2y, u3x, u3y]
    Uvec = [0.0, 0.0,   # node 1
            α,   γ,      # node 2: (α*1, γ*1)
            β,   δ]      # node 3: (β*1, δ*1)

    Uresult = (U = Uvec,)
    recovered = recover_field_values(mat, conn, coords, Uresult, geom)

    ε_expected = [α, δ, β + γ]  # [ε₁₁, ε₂₂, γ₁₂]
    σ_expected = C * ε_expected

    for i in 1:3
        @test isapprox(recovered.strain[i, 1], ε_expected[1]; atol=1e-12)
        @test isapprox(recovered.strain[i, 2], ε_expected[2]; atol=1e-12)
        @test isapprox(recovered.strain[i, 3], ε_expected[3]; atol=1e-12)

        @test isapprox(recovered.stress[i, 1], σ_expected[1]; atol=1e-10)
        @test isapprox(recovered.stress[i, 2], σ_expected[2]; atol=1e-10)
        @test isapprox(recovered.stress[i, 3], σ_expected[3]; atol=1e-10)
    end
end

@testset "Recover Field Values Elastic — Tri6 uniform strain" begin
    # Single Tri6 element with consistent quadratic nodes
    #   3
    #   |\
    #   6  5
    #   |    \
    #   1--4--2
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0;
              0.5 0.0; 0.5 0.5; 0.0 0.5]
    conn = reshape([1, 2, 3, 4, 5, 6], 1, 6)
    dim = 2

    E_val = 100.0;  ν_val = 0.25
    mat = ElasticMaterial(dim; E=E_val, ν=ν_val)
    C = mat.C

    geom = precompute_geometric_data(:Tri6, 2, dim, conn, coords, mat)

    # Uniform strain: linear displacement field
    α, δ = 3e-3, -1e-3   # ε₁₁ = α, ε₂₂ = δ, γ₁₂ = 0
    # u(x,y) = [α*x, δ*y]
    Uvec = Float64[]
    for i in 1:6
        x, y = coords[i, :]
        push!(Uvec, α * x, δ * y)
    end

    Uresult = (U = Uvec,)
    recovered = recover_field_values(mat, conn, coords, Uresult, geom)

    ε_expected = [α, δ, 0.0]
    σ_expected = C * ε_expected

    for i in 1:6
        @test isapprox(recovered.strain[i, 1], ε_expected[1]; atol=1e-12)
        @test isapprox(recovered.strain[i, 2], ε_expected[2]; atol=1e-12)
        @test isapprox(recovered.strain[i, 3], ε_expected[3]; atol=1e-12)

        @test isapprox(recovered.stress[i, 1], σ_expected[1]; atol=1e-10)
        @test isapprox(recovered.stress[i, 2], σ_expected[2]; atol=1e-10)
        @test isapprox(recovered.stress[i, 3], σ_expected[3]; atol=1e-10)
    end
end

@testset "Recover Field Values Elastic — Quad4 pure shear" begin
    # Single Quad4 [-1,1]×[-1,1], pure shear
    coords = [-1.0 -1.0; 1.0 -1.0; 1.0 1.0; -1.0 1.0]
    conn = reshape([1, 2, 3, 4], 1, 4)
    dim = 2

    E_val = 200.0;  ν_val = 0.3
    mat = ElasticMaterial(dim; E=E_val, ν=ν_val)
    C = mat.C

    geom = precompute_geometric_data(:Quad4, 2, dim, conn, coords, mat)

    # Pure shear: u(x,y) = [γ/2 * y, γ/2 * x]
    # → ε₁₁ = 0, ε₂₂ = 0, γ₁₂ = γ
    γ_val = 1e-3
    Uvec = Float64[]
    for i in 1:4
        x, y = coords[i, :]
        push!(Uvec, γ_val / 2 * y, γ_val / 2 * x)
    end

    Uresult = (U = Uvec,)
    recovered = recover_field_values(mat, conn, coords, Uresult, geom)

    ε_expected = [0.0, 0.0, γ_val]
    σ_expected = C * ε_expected

    for i in 1:4
        @test isapprox(recovered.strain[i, 1], ε_expected[1]; atol=1e-12)
        @test isapprox(recovered.strain[i, 2], ε_expected[2]; atol=1e-12)
        @test isapprox(recovered.strain[i, 3], ε_expected[3]; atol=1e-12)

        @test isapprox(recovered.stress[i, 1], σ_expected[1]; atol=1e-10)
        @test isapprox(recovered.stress[i, 2], σ_expected[2]; atol=1e-10)
        @test isapprox(recovered.stress[i, 3], σ_expected[3]; atol=1e-10)
    end
end

@testset "Recover Field Values Elastic — multi-element averaging" begin
    # 2-element Tri3 mesh: shared nodes must average correctly
    #   3---4
    #   |\ |
    #   | \|
    #   1---2
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0]
    conn = [1 2 3; 2 4 3]
    dim = 2

    E_val = 100.0;  ν_val = 0.0   # ν=0 → decoupled, simple to verify
    mat = ElasticMaterial(dim; E=E_val, ν=ν_val)
    C = mat.C

    geom = precompute_geometric_data(:Tri3, 1, dim, conn, coords, mat)

    # Uniform uniaxial strain: u = [ε₀*x, 0]
    ε₀ = 5e-3
    Uvec = Float64[]
    for i in 1:4
        x, y = coords[i, :]
        push!(Uvec, ε₀ * x, 0.0)
    end

    Uresult = (U = Uvec,)
    recovered = recover_field_values(mat, conn, coords, Uresult, geom)

    ε_expected = [ε₀, 0.0, 0.0]
    σ_expected = C * ε_expected

    # All nodes (including shared interior edge) should give same result
    for i in 1:4
        @test isapprox(recovered.strain[i, 1], ε_expected[1]; atol=1e-12)
        @test isapprox(recovered.strain[i, 2], ε_expected[2]; atol=1e-12)
        @test isapprox(recovered.strain[i, 3], ε_expected[3]; atol=1e-12)

        @test isapprox(recovered.stress[i, 1], σ_expected[1]; atol=1e-10)
        @test isapprox(recovered.stress[i, 2], σ_expected[2]; atol=1e-10)
        @test isapprox(recovered.stress[i, 3], σ_expected[3]; atol=1e-10)
    end
end

@testset "Recover Field Values Elastic — plane stress" begin
    # Verify plane stress formulation
    coords = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    conn = reshape([1, 2, 3], 1, 3)
    dim = 2

    E_val = 210.0;  ν_val = 0.3
    mat = ElasticMaterial(dim; E=E_val, ν=ν_val, stress=true)
    C = mat.C

    geom = precompute_geometric_data(:Tri3, 1, dim, conn, coords, mat)

    # Biaxial tension
    ε₁₁, ε₂₂ = 1e-3, 2e-3
    Uvec = [0.0, 0.0, ε₁₁, 0.0, 0.0, ε₂₂]

    Uresult = (U = Uvec,)
    recovered = recover_field_values(mat, conn, coords, Uresult, geom)

    ε_expected = [ε₁₁, ε₂₂, 0.0]
    σ_expected = C * ε_expected

    # Plane stress: σ₃₃ = 0, σ₁₁ and σ₂₂ are coupled by ν
    E_mod = E_val / (1 - ν_val^2)
    σ₁₁_analytical = E_mod * (ε₁₁ + ν_val * ε₂₂)
    σ₂₂_analytical = E_mod * (ν_val * ε₁₁ + ε₂₂)

    for i in 1:3
        @test isapprox(recovered.stress[i, 1], σ₁₁_analytical; atol=1e-10)
        @test isapprox(recovered.stress[i, 2], σ₂₂_analytical; atol=1e-10)
        @test isapprox(recovered.stress[i, 3], 0.0; atol=1e-10)
    end
end