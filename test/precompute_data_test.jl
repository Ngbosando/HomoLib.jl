using HomoLib:
    ElasticMaterial,
    PiezoelectricMaterial,
    BeamMaterial3D,
    precompute_geometric_data,
    compute_shape_function_data,
    compute_element_jacobian_data,
    compute_differential_operator_matrices,
    element_reference_dimension,
    get_dofs_per_node,
    BIndexable,
    BAtElem

using Test
using LinearAlgebra
using StaticArrays


# ==============================================================================
# Test helpers
# ==============================================================================

function create_test_material(type::Symbol)
    if type === :elastic
        return ElasticMaterial(
            2;
            E = 1.0,
            ν = 0.0,
            ρ = 1.0,
        )

    elseif type === :piezoelectric
        C = Matrix{Float64}(I, 4, 4)
        ε = Matrix{Float64}(I, 3, 3)
        e = ones(3, 4)

        return PiezoelectricMaterial(
            2;
            symmetry = :out_of_plane,
            C = C,
            ε = ε,
            e = e,
            ρ = 1.0,
            out_of_plane = true,
        )

    elseif type === :beam
        return BeamMaterial3D(
            E = 210.0e9,
            ν = 0.30,
            ρ = 7850.0,
            A = 1.0e-2,
            As2 = 8.0e-3,
            As3 = 7.5e-3,
            I2 = 1.0e-5,
            I3 = 2.0e-5,
            J = 1.5e-5,
            Ip = 3.0e-5,
        )
    end

    error("Test material type not recognized: $type")
end


function quad4_test_data()
    nodes = [
        0.0  0.0
        1.0  0.0
        1.0  1.0
        0.0  1.0
    ]

    connectivity = reshape([1, 2, 3, 4], 1, 4)

    element_type = :Quad4
    int_order = 2
    spatial_dim = 2
    reference_dim = 2

    shape_data = compute_shape_function_data(
        element_type,
        int_order,
        reference_dim,
        size(connectivity, 2),
    )

    jac_data = compute_element_jacobian_data(
        connectivity,
        nodes,
        shape_data,
        Val(spatial_dim),
    )

    (
        nodes = nodes,
        connectivity = connectivity,
        element_type = element_type,
        int_order = int_order,
        spatial_dim = spatial_dim,
        reference_dim = reference_dim,
        shape_data = shape_data,
        jac_data = jac_data,
    )
end


function lin2_beam_test_data(; length = 2.0)
    nodes = [
        0.0          0.0  0.0
        Float64(length) 0.0  0.0
    ]

    connectivity = reshape([1, 2], 1, 2)

    element_type = :Lin2
    int_order = 2
    spatial_dim = 3
    reference_dim = 1

    material = create_test_material(:beam)

    geom = precompute_geometric_data(
        element_type,
        int_order,
        spatial_dim,
        connectivity,
        nodes,
        material;
        beam_orientation = [0.0, 1.0, 0.0],
    )

    (
        nodes = nodes,
        connectivity = connectivity,
        element_type = element_type,
        int_order = int_order,
        spatial_dim = spatial_dim,
        reference_dim = reference_dim,
        material = material,
        geom = geom,
    )
end


function beam_translation_vector(
        translation::NTuple{3,Float64},
        number_of_nodes::Int)

    q = zeros(6 * number_of_nodes)

    for node in 1:number_of_nodes
        offset = 6 * (node - 1)

        q[offset + 1] = translation[1]
        q[offset + 2] = translation[2]
        q[offset + 3] = translation[3]
    end

    q
end


# ==============================================================================
# Tests
# ==============================================================================

@testset "Precompute Data Tests" begin

    # --------------------------------------------------------------------------
    # 1. Element reference dimensions
    # --------------------------------------------------------------------------
    @testset "Element reference dimensions" begin
        @test element_reference_dimension(:Lin2) == 1
        @test element_reference_dimension(:Lin3) == 1
        @test element_reference_dimension(:Lin6) == 1

        @test element_reference_dimension(:Tri3) == 2
        @test element_reference_dimension(:Tri6) == 2
        @test element_reference_dimension(:Quad4) == 2
        @test element_reference_dimension(:Quad9) == 2

        @test element_reference_dimension(:Tet4) == 3
        @test element_reference_dimension(:Tet10) == 3
        @test element_reference_dimension(:Hex8) == 3
        @test element_reference_dimension(:Hex27) == 3
        @test element_reference_dimension(:Wedge6) == 3

       
            
    end


    # --------------------------------------------------------------------------
    # 2. Shape-function data
    # --------------------------------------------------------------------------
    @testset "Shape-function data" begin
        quad = quad4_test_data()
        shape_data = quad.shape_data

        @test length(shape_data.N) == length(shape_data.weights)
        @test length(shape_data.∇N_ξ) == length(shape_data.weights)
        @test length(shape_data.∇N_η) == length(shape_data.weights)
        @test isempty(shape_data.∇N_ζ)

        for qp in eachindex(shape_data.weights)
            @test sum(shape_data.N[qp]) ≈ 1.0 atol = 1.0e-14
            @test sum(shape_data.∇N_ξ[qp]) ≈ 0.0 atol = 1.0e-14
            @test sum(shape_data.∇N_η[qp]) ≈ 0.0 atol = 1.0e-14
        end

        line_shape = compute_shape_function_data(
            :Lin2,
            2,
            1,
            2,
        )

        @test length(line_shape.N) == length(line_shape.weights)
        @test length(line_shape.∇N_ξ) == length(line_shape.weights)
        @test isempty(line_shape.∇N_η)
        @test isempty(line_shape.∇N_ζ)

        for qp in eachindex(line_shape.weights)
            @test sum(line_shape.N[qp]) ≈ 1.0 atol = 1.0e-14
            @test sum(line_shape.∇N_ξ[qp]) ≈ 0.0 atol = 1.0e-14
        end

        # The same request must be served from the cache.
        line_shape_cached = compute_shape_function_data(
            :Lin2,
            2,
            1,
            2,
        )

        @test line_shape_cached === line_shape
    end


    # --------------------------------------------------------------------------
    # 3. Standard square Jacobian
    # --------------------------------------------------------------------------
    @testset "Square continuum Jacobian" begin
        quad = quad4_test_data()
        jac_data = quad.jac_data

        @test size(jac_data, 2) == 1
        @test size(jac_data, 1) == length(quad.shape_data.weights)

        for qp in axes(jac_data, 1)
            measure, inverse_map, J = jac_data[qp, 1]

            @test size(J) == (2, 2)
            @test size(inverse_map) == (2, 2)

            @test measure ≈ 0.25 atol = 1.0e-14
            @test J ≈ @SMatrix [0.5 0.0; 0.0 0.5]
            @test inverse_map ≈ @SMatrix [2.0 0.0; 0.0 2.0]

            @test inverse_map * J ≈
                  Matrix{Float64}(I, 2, 2)
        end
    end


    # --------------------------------------------------------------------------
    # 4. Embedded line Jacobian: reference dimension 1, spatial dimension 3
    # --------------------------------------------------------------------------
    @testset "Embedded Lin2 Jacobian in 3D" begin
        L = 2.0

        nodes = [
            0.0  0.0  0.0
            L    0.0  0.0
        ]

        connectivity = reshape([1, 2], 1, 2)

        shape_data = compute_shape_function_data(
            :Lin2,
            2,
            1,
            2,
        )

        jac_data = compute_element_jacobian_data(
            connectivity,
            nodes,
            shape_data,
            Val(3),
        )

        for qp in axes(jac_data, 1)
            measure, inverse_map, J = jac_data[qp, 1]

            @test size(J) == (3, 1)
            @test size(inverse_map) == (1, 3)

            # For a Lin2 on [-1,1], dx/dξ = L/2.
            @test measure ≈ L / 2 atol = 1.0e-14

            @test J ≈ SMatrix{3,1,Float64}(
                L / 2,
                0.0,
                0.0,
            )

            @test inverse_map ≈ SMatrix{1,3,Float64}(
                2 / L,
                0.0,
                0.0,
            )

            @test inverse_map * J ≈
                  SMatrix{1,1,Float64}(1.0)
        end
    end


    # --------------------------------------------------------------------------
    # 5. BIndexable and BAtElem interface
    # --------------------------------------------------------------------------
    @testset "Operator storage interface" begin
        quad = quad4_test_data()
        material = create_test_material(:elastic)

        B_storage = compute_differential_operator_matrices(
            material,
            quad.shape_data,
            quad.jac_data,
        )

        @test B_storage isa BIndexable
        @test length(B_storage) == 1
        @test size(B_storage) == (1,)

        B_elem = B_storage[1]

        @test B_elem isa BAtElem
        @test B_elem.voigt_gradient_operator !== nothing
        @test B_elem.vector_gradient_operator === nothing
        @test B_elem.scalar_interpolation_operator === nothing
        @test B_elem.beam_strain_operator === nothing
        @test B_elem.beam_interpolation_operator === nothing
        @test B_elem.local_frame_data === nothing
        @test B_elem.mass_template !== nothing

        @test size(B_elem.voigt_gradient_operator) == (
            3,
            8,
            length(quad.shape_data.weights),
        )

        @test size(B_elem.mass_template) == (4, 4)
    end


    # --------------------------------------------------------------------------
    # 6. Continuum rigid-body-motion non-regression
    # --------------------------------------------------------------------------
    @testset "Rigid Body Motion Test (Elastic Quad4)" begin
        quad = quad4_test_data()
        material = create_test_material(:elastic)

        B_storage = compute_differential_operator_matrices(
            material,
            quad.shape_data,
            quad.jac_data,
        )

        B_elem = B_storage[1]

        # Pure translation in the x direction.
        u_translation_x = [
            1.0, 0.0,
            1.0, 0.0,
            1.0, 0.0,
            1.0, 0.0,
        ]

        for qp in eachindex(quad.shape_data.weights)
            B_voigt =
                B_elem.voigt_gradient_operator[:, :, qp]

            strain = B_voigt * u_translation_x

            @test strain ≈ zeros(3) atol = 1.0e-12
        end

        # Pure translation in the y direction.
        u_translation_y = [
            0.0, 1.0,
            0.0, 1.0,
            0.0, 1.0,
            0.0, 1.0,
        ]

        for qp in eachindex(quad.shape_data.weights)
            B_voigt =
                B_elem.voigt_gradient_operator[:, :, qp]

            strain = B_voigt * u_translation_y

            @test strain ≈ zeros(3) atol = 1.0e-12
        end

        # Infinitesimal rigid rotation around z.
        θ = 0.01
        u_rotation = zeros(8)

        for i in 1:4
            x = quad.nodes[i, 1]
            y = quad.nodes[i, 2]

            u_rotation[2i - 1] = -θ * y
            u_rotation[2i] = θ * x
        end

        for qp in eachindex(quad.shape_data.weights)
            B_voigt =
                B_elem.voigt_gradient_operator[:, :, qp]

            strain = B_voigt * u_rotation

            @test strain ≈ zeros(3) atol = 1.0e-12
        end
    end


    # --------------------------------------------------------------------------
    # 7. Consistent scalar mass template non-regression
    # --------------------------------------------------------------------------
    @testset "Consistent mass templates" begin
        quad = quad4_test_data()
        material = create_test_material(:elastic)

        B_storage = compute_differential_operator_matrices(
            material,
            quad.shape_data,
            quad.jac_data,
        )

        NNT = B_storage[1].mass_template

        @test issymmetric(NNT)
        @test all(NNT .>= 0.0)

        # Partition of unity gives Σij ∫NiNj dΩ = area.
        @test sum(NNT) ≈ 1.0 atol = 1.0e-12

        beam = lin2_beam_test_data(length = 2.0)
        beam_NNT =
            beam.geom.differential_operator_matrices[1].mass_template

        @test issymmetric(beam_NNT)
        @test all(beam_NNT .>= 0.0)
        @test sum(beam_NNT) ≈ 2.0 atol = 1.0e-12
    end


    # --------------------------------------------------------------------------
    # 8. Piezoelectric operator allocation
    # --------------------------------------------------------------------------
    @testset "Piezoelectric differential operators" begin
        quad = quad4_test_data()
        material = create_test_material(:piezoelectric)

        B_storage = compute_differential_operator_matrices(
            material,
            quad.shape_data,
            quad.jac_data,
        )

        B_elem = B_storage[1]

        @test B_elem.voigt_gradient_operator !== nothing
        @test B_elem.vector_gradient_operator !== nothing

        @test size(B_elem.voigt_gradient_operator) == (
            4,
            8,
            length(quad.shape_data.weights),
        )

        @test size(B_elem.vector_gradient_operator) == (
            3,
            4,
            length(quad.shape_data.weights),
        )

        @test B_elem.beam_strain_operator === nothing
    end


    # --------------------------------------------------------------------------
    # 9. Beam operator allocation and local frame
    # --------------------------------------------------------------------------
    @testset "Beam operators and local frame" begin
        beam = lin2_beam_test_data(length = 2.0)

        B_storage =
            beam.geom.differential_operator_matrices

        @test B_storage isa BIndexable
        @test length(B_storage) == 1

        B_elem = B_storage[1]

        @test B_elem.voigt_gradient_operator === nothing
        @test B_elem.vector_gradient_operator === nothing
        @test B_elem.scalar_interpolation_operator === nothing

        @test B_elem.beam_strain_operator !== nothing
        @test B_elem.beam_interpolation_operator !== nothing
        @test B_elem.local_frame_data !== nothing

        number_of_qp =
            length(beam.geom.shape_function_data.weights)

        @test size(B_elem.beam_strain_operator) ==
              (6, 12, number_of_qp)

        @test size(B_elem.beam_interpolation_operator) ==
              (6, 12, number_of_qp)

        @test size(B_elem.local_frame_data) ==
              (3, 3, number_of_qp)

        expected_frame = Matrix{Float64}(I, 3, 3)

        for qp in 1:number_of_qp
            R = B_elem.local_frame_data[:, :, qp]

            @test R ≈ expected_frame atol = 1.0e-12
            @test transpose(R) * R ≈
                  expected_frame atol = 1.0e-12

            @test det(R) ≈ 1.0 atol = 1.0e-12
        end
    end


    # --------------------------------------------------------------------------
    # 10. Beam rigid translations
    # --------------------------------------------------------------------------
    @testset "Beam rigid translations" begin
        beam = lin2_beam_test_data(length = 2.0)
        B_elem =
            beam.geom.differential_operator_matrices[1]

        translations = (
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
            (1.5, -2.0, 0.75),
        )

        for translation in translations
            q = beam_translation_vector(
                translation,
                2,
            )

            for qp in eachindex(
                    beam.geom.shape_function_data.weights)

                B =
                    B_elem.beam_strain_operator[:, :, qp]

                strain = B * q

                @test strain ≈ zeros(6) atol = 1.0e-12
            end
        end
    end


    # --------------------------------------------------------------------------
    # 11. Beam infinitesimal rigid rotations
    # --------------------------------------------------------------------------
    @testset "Beam rigid rotations" begin
        L = 2.0
        beam = lin2_beam_test_data(length = L)

        B_elem =
            beam.geom.differential_operator_matrices[1]

        # Rigid rotation around global z:
        # u = ω × x and nodal θ = ω.
        ωz = 0.01

        qz = [
            0.0, 0.0, 0.0, 0.0, 0.0, ωz,
            0.0, ωz * L, 0.0, 0.0, 0.0, ωz,
        ]

        # Rigid rotation around global y:
        # u = ω × x gives uz = -ωy*x.
        ωy = 0.015

        qy = [
            0.0, 0.0, 0.0, 0.0, ωy, 0.0,
            0.0, 0.0, -ωy * L, 0.0, ωy, 0.0,
        ]

        # Constant rotation around the beam axis.
        ωx = 0.02

        qx = [
            0.0, 0.0, 0.0, ωx, 0.0, 0.0,
            0.0, 0.0, 0.0, ωx, 0.0, 0.0,
        ]

        for q in (qx, qy, qz)
            for qp in eachindex(
                    beam.geom.shape_function_data.weights)

                B =
                    B_elem.beam_strain_operator[:, :, qp]

                strain = B * q

                @test strain ≈ zeros(6) atol = 1.0e-11
            end
        end
    end


    # --------------------------------------------------------------------------
    # 12. Beam constant generalized strains
    # --------------------------------------------------------------------------
    @testset "Beam constant axial strain and torsion" begin
        L = 2.0
        beam = lin2_beam_test_data(length = L)

        B_elem =
            beam.geom.differential_operator_matrices[1]

        Δu = 4.0e-3

        q_axial = [
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            Δu, 0.0, 0.0, 0.0, 0.0, 0.0,
        ]

        Δθ = 6.0e-3

        q_torsion = [
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, Δθ, 0.0, 0.0,
        ]

        expected_axial = [
            Δu / L,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        ]

        expected_torsion = [
            0.0,
            0.0,
            0.0,
            Δθ / L,
            0.0,
            0.0,
        ]

        for qp in eachindex(
                beam.geom.shape_function_data.weights)

            B =
                B_elem.beam_strain_operator[:, :, qp]

            @test B * q_axial ≈
                  expected_axial atol = 1.0e-12

            @test B * q_torsion ≈
                  expected_torsion atol = 1.0e-12
        end
    end


    # --------------------------------------------------------------------------
    # 13. Beam generalized-velocity interpolation
    # --------------------------------------------------------------------------
    @testset "Beam interpolation operator" begin
        beam = lin2_beam_test_data(length = 2.0)

        B_elem =
            beam.geom.differential_operator_matrices[1]

        q_translation =
            beam_translation_vector(
                (2.0, -3.0, 4.0),
                2,
            )

        q_rotation = [
            0.0, 0.0, 0.0, 1.0, 2.0, 3.0,
            0.0, 0.0, 0.0, 1.0, 2.0, 3.0,
        ]

        expected_translation = [
            2.0,
            -3.0,
            4.0,
            0.0,
            0.0,
            0.0,
        ]

        expected_rotation = [
            0.0,
            0.0,
            0.0,
            1.0,
            2.0,
            3.0,
        ]

        for qp in eachindex(
                beam.geom.shape_function_data.weights)

            H =
                B_elem.beam_interpolation_operator[:, :, qp]

            @test H * q_translation ≈
                  expected_translation atol = 1.0e-12

            @test H * q_rotation ≈
                  expected_rotation atol = 1.0e-12
        end
    end


    # --------------------------------------------------------------------------
    # 14. Orientation handling
    # --------------------------------------------------------------------------
    @testset "Beam orientation handling" begin
        material = create_test_material(:beam)

        nodes = [
            0.0  0.0  0.0
            1.0  0.0  0.0
        ]

        connectivity = reshape([1, 2], 1, 2)

        # A direction parallel to the tangent must trigger the deterministic
        # fallback without producing a singular frame.
        geom_parallel = precompute_geometric_data(
            :Lin2,
            2,
            3,
            connectivity,
            nodes,
            material;
            beam_orientation = [1.0, 0.0, 0.0],
        )

        frames =
            geom_parallel.differential_operator_matrices[1].
            local_frame_data

        for qp in axes(frames, 3)
            R = frames[:, :, qp]

            @test transpose(R) * R ≈
                  Matrix{Float64}(I, 3, 3) atol = 1.0e-12

            @test det(R) ≈ 1.0 atol = 1.0e-12
        end

        # Per-element matrix form.
        orientation_per_element = reshape(
            [0.0, 0.0, 1.0],
            1,
            3,
        )

        geom_matrix = precompute_geometric_data(
            :Lin2,
            2,
            3,
            connectivity,
            nodes,
            material;
            beam_orientation = orientation_per_element,
        )

        @test geom_matrix.differential_operator_matrices[1].
              local_frame_data !== nothing

        # Callable form.
        orientation_function =
            (element, qp, position, tangent) ->
                [0.0, 1.0, 0.0]

        geom_function = precompute_geometric_data(
            :Lin2,
            2,
            3,
            connectivity,
            nodes,
            material;
            beam_orientation = orientation_function,
        )

        @test geom_function.differential_operator_matrices[1].
              local_frame_data !== nothing
    end

end
