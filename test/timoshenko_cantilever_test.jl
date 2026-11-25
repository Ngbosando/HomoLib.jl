using HomoLib:
    BeamMaterial3D,
    precompute_geometric_data,
    assemble_KMF,
    DirichletBC,
    solve!

using Test
using LinearAlgebra
using SparseArrays


# ==============================================================================
# Helpers
# ==============================================================================

"""
    timoshenko_cantilever_solution(; kwargs...)

Assemble and solve a straight 3D Timoshenko cantilever beam aligned with the
global x axis and loaded by a nodal force `P` in the global y direction.

Local beam frame:
- e₁ = global x;
- e₂ = global y;
- e₃ = global z.

The transverse displacement `uy` therefore activates:
- shear strain γ₂, with stiffness G As₂;
- bending curvature κ₃, with stiffness E I₃.

A one-point integration rule is intentionally used for the two-node beam. For
this linear Timoshenko interpolation, reduced integration prevents shear
locking, while the constant axial, bending and torsion terms remain integrated
exactly.
"""
function timoshenko_cantilever_solution(;
        number_of_elements::Int,
        L::Float64,
        P::Float64,
        E::Float64,
        ν::Float64,
        A::Float64,
        κ2::Float64,
        κ3::Float64,
        I2::Float64,
        I3::Float64,
        J::Float64,
        ρ::Float64 = 0.0)

    number_of_elements >= 1 ||
        error("number_of_elements must be positive.")

    G = E / (2 * (1 + ν))

    material = BeamMaterial3D(
        E = E,
        ν = ν,
        ρ = ρ,
        A = A,
        κ2 = κ2,
        κ3 = κ3,
        I2 = I2,
        I3 = I3,
        J = J,
    )

    number_of_nodes = number_of_elements + 1
    element_length = L / number_of_elements

    nodes = zeros(Float64, number_of_nodes, 3)

    @inbounds for node in 1:number_of_nodes
        nodes[node, 1] = (node - 1) * element_length
    end

    connectivity = Matrix{Int}(
        undef,
        number_of_elements,
        2,
    )

    @inbounds for element in 1:number_of_elements
        connectivity[element, 1] = element
        connectivity[element, 2] = element + 1
    end

    # Reduced integration for the linear Timoshenko element.
    integration_order = 1

    geometric_data = precompute_geometric_data(
        :Lin2,
        integration_order,
        3,
        connectivity,
        nodes,
        material;
        beam_orientation = [0.0, 1.0, 0.0],
    )

    tip_load = [
        0.0,  # Fx
        P,    # Fy
        0.0,  # Fz
        0.0,  # Mx
        0.0,  # My
        0.0,  # Mz
    ]

    assembled = assemble_KMF(
        connectivity,
        nodes,
        material,
        3,
        geometric_data;
        compute_mass = false,
        PointForces = Dict(
            number_of_nodes => tip_load,
        ),
    )

    clamp = DirichletBC(
        [1],
        trues(6),
        zeros(6),
        6,
    )

    displacement = solve!(
        assembled.K,
        assembled.F,
        zeros(6 * number_of_nodes),
        [clamp],
    )

    tip_offset = 6 * (number_of_nodes - 1)

    tip_uy = displacement[tip_offset + 2]
    tip_theta_z = displacement[tip_offset + 6]

    reactions = assembled.K * displacement - assembled.F

    expected_bending_deflection =
        P * L^3 / (3 * E * I3)

    expected_shear_deflection =
        P * L / (κ2 * A * G)

    expected_tip_deflection =
        expected_bending_deflection +
        expected_shear_deflection

    expected_tip_rotation =
        P * L^2 / (2 * E * I3)

    return (
        displacement = displacement,
        reactions = reactions,
        stiffness = assembled.K,
        force = assembled.F,
        material = material,
        nodes = nodes,
        connectivity = connectivity,
        tip_uy = tip_uy,
        tip_theta_z = tip_theta_z,
        expected_bending_deflection = expected_bending_deflection,
        expected_shear_deflection = expected_shear_deflection,
        expected_tip_deflection = expected_tip_deflection,
        expected_tip_rotation = expected_tip_rotation,
        G = G,
    )
end


# ==============================================================================
# Tests
# ==============================================================================

@testset "Timoshenko Cantilever Beam Tests" begin

    # Dimensionless but mechanically consistent data.
    E = 1000.0
    ν = 0.25
    G = E / (2 * (1 + ν))

    L = 2.0
    P = 3.0

    A = 0.12
    κ2 = 5 / 6
    κ3 = 5 / 6

    I2 = 1.0e-3
    I3 = 2.0e-3
    J = 8.0e-4

    analytical_bending =
        P * L^3 / (3 * E * I3)

    analytical_shear =
        P * L / (κ2 * A * G)

    analytical_total =
        analytical_bending +
        analytical_shear

    analytical_rotation =
        P * L^2 / (2 * E * I3)


    # --------------------------------------------------------------------------
    # 1. Analytical reference values
    # --------------------------------------------------------------------------
    @testset "Analytical reference" begin
        @test G ≈ 400.0
        @test analytical_bending ≈ 4.0
        @test analytical_shear ≈ 0.15
        @test analytical_total ≈ 4.15
        @test analytical_rotation ≈ 3.0
    end


    # --------------------------------------------------------------------------
    # 2. Global matrix and boundary-condition compatibility
    # --------------------------------------------------------------------------
    @testset "Assembly and solver compatibility" begin
        result = timoshenko_cantilever_solution(
            number_of_elements = 8,
            L = L,
            P = P,
            E = E,
            ν = ν,
            A = A,
            κ2 = κ2,
            κ3 = κ3,
            I2 = I2,
            I3 = I3,
            J = J,
        )

        number_of_nodes = 9
        number_of_dofs = 6 * number_of_nodes

        @test size(result.stiffness) ==
              (number_of_dofs, number_of_dofs)

        @test length(result.force) == number_of_dofs
        @test length(result.displacement) == number_of_dofs

        @test issymmetric(result.stiffness)

        # Six clamped DOFs at node 1.
        @test result.displacement[1:6] ≈
              zeros(6) atol = 1.0e-12

        # The point load is applied on the global y DOF of the last node.
        tip_y_dof = 6 * (number_of_nodes - 1) + 2

        @test result.force[tip_y_dof] ≈ P
        @test count(!iszero, result.force) == 1
    end


    # --------------------------------------------------------------------------
    # 3. Convergence toward the Timoshenko tip-deflection formula
    # --------------------------------------------------------------------------
    @testset "Tip-deflection convergence" begin
        element_counts = [2, 4, 8, 16, 32]
        errors = Float64[]
        numerical_deflections = Float64[]

        for number_of_elements in element_counts
            result = timoshenko_cantilever_solution(
                number_of_elements = number_of_elements,
                L = L,
                P = P,
                E = E,
                ν = ν,
                A = A,
                κ2 = κ2,
                κ3 = κ3,
                I2 = I2,
                I3 = I3,
                J = J,
            )

            push!(
                numerical_deflections,
                result.tip_uy,
            )

            push!(
                errors,
                abs(
                    result.tip_uy -
                    analytical_total,
                ),
            )
        end

        # The reduced-integration Lin2 solution converges monotonically.
        @test all(diff(numerical_deflections) .> 0.0)
        @test all(diff(errors) .< 0.0)

        # Quadratic error reduction under uniform mesh refinement.
        for i in 2:length(errors)
            @test errors[i] <
                  0.30 * errors[i - 1]
        end

        # Final 32-element result:
        # exact reduced-integration Lin2 error is approximately O(h²).
        @test numerical_deflections[end] ≈
              analytical_total rtol = 3.0e-4
    end


    # --------------------------------------------------------------------------
    # 4. Tip deflection and section rotation
    # --------------------------------------------------------------------------
    @testset "Tip displacement and rotation" begin
        result = timoshenko_cantilever_solution(
            number_of_elements = 32,
            L = L,
            P = P,
            E = E,
            ν = ν,
            A = A,
            κ2 = κ2,
            κ3 = κ3,
            I2 = I2,
            I3 = I3,
            J = J,
        )

        @test result.expected_bending_deflection ≈
              analytical_bending

        @test result.expected_shear_deflection ≈
              analytical_shear

        @test result.expected_tip_deflection ≈
              analytical_total

        @test result.expected_tip_rotation ≈
              analytical_rotation

        @test result.tip_uy ≈
              analytical_total rtol = 3.0e-4

        @test result.tip_theta_z ≈
              analytical_rotation rtol = 1.0e-11
    end


    # --------------------------------------------------------------------------
    # 5. Clamp reactions
    # --------------------------------------------------------------------------
    @testset "Clamp reactions" begin
        result = timoshenko_cantilever_solution(
            number_of_elements = 16,
            L = L,
            P = P,
            E = E,
            ν = ν,
            A = A,
            κ2 = κ2,
            κ3 = κ3,
            I2 = I2,
            I3 = I3,
            J = J,
        )

        clamp_reactions = result.reactions[1:6]

        # Global force equilibrium.
        @test clamp_reactions[2] ≈
              -P atol = 1.0e-10

        # Global moment equilibrium about the clamped end.
        @test clamp_reactions[6] ≈
              -P * L atol = 1.0e-9

        # Unloaded reaction components.
        @test clamp_reactions[[1, 3, 4, 5]] ≈
              zeros(4) atol = 1.0e-10
    end


    # --------------------------------------------------------------------------
    # 6. Shear term is actually present
    # --------------------------------------------------------------------------
    @testset "Shear contribution" begin
        result = timoshenko_cantilever_solution(
            number_of_elements = 32,
            L = L,
            P = P,
            E = E,
            ν = ν,
            A = A,
            κ2 = κ2,
            κ3 = κ3,
            I2 = I2,
            I3 = I3,
            J = J,
        )

        euler_bernoulli_deflection =
            P * L^3 / (3 * E * I3)

        @test analytical_shear > 0.0

        @test result.tip_uy >
              euler_bernoulli_deflection

        @test result.tip_uy -
              euler_bernoulli_deflection ≈
              analytical_shear rtol = 7.0e-3
    end
end
