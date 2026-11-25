using HomoLib: ElasticMaterial,ThermalMaterial,PiezoelectricMaterial,PoroelasticMaterial,StokesMaterial,
                get_dofs_per_node,get_dofs_per_node
using Test
using LinearAlgebra


@testset "Material Definitions Tests" begin
    # 1. Elastic Material Tests
    @testset "Elastic Materials" begin
        # 1D isotropic elastic
        mat_1d = ElasticMaterial(1, E=200e9, ν=0.3, ρ=2700)
        @test length(mat_1d.tensors) == 1
        @test mat_1d.B_types == [:strain]
        @test get_dofs_per_node(mat_1d) == 1
        @test mat_1d.mass_properties[:ρ] ≈ 2700

        # 2D isotropic elastic (plane strain)
        mat_2d = ElasticMaterial(2, E=70e9, ν=0.33, ρ=2700)
        @test length(mat_2d.tensors) == 1
        @test size(mat_2d.tensors[1]) == (3, 3)
        @test get_dofs_per_node(mat_2d) == 2

        # 2D out-of-plane elastic
        mat_2d_oop = ElasticMaterial(2, symmetry=:out_of_plane, E=70e9, ν=0.33, ρ=2700)
        @test size(mat_2d_oop.tensors[1]) == (4, 4)

        # 3D isotropic elastic
        mat_3d = ElasticMaterial(3, E=200e9, ν=0.3, ρ=7800)
        @test length(mat_3d.tensors) == 1
        @test size(mat_3d.tensors[1]) == (6, 6)
        @test get_dofs_per_node(mat_3d) == 3

        # Orthotropic elastic
        C_ortho = [200e9 50e9 0; 50e9 100e9 0; 0 0 30e9]
        mat_ortho = ElasticMaterial(2, symmetry=:orthotropic, C=C_ortho, ρ=2700)
        @test mat_ortho.tensors[1] ≈ C_ortho
    end

    # 2. Thermal Material Tests
    @testset "Thermal Materials" begin
        # 1D isotropic thermal
        mat_1d = ThermalMaterial(1, k=50.0, ρ=2000, c=900)
        @test length(mat_1d.tensors) == 1
        @test mat_1d.B_types == [:temperature_gradient]
        @test get_dofs_per_node(mat_1d) == 1
        @test mat_1d.mass_properties[:ρ] ≈ 2000
        @test mat_1d.mass_properties[:c] ≈ 900

        # 2D isotropic thermal
        mat_2d = ThermalMaterial(2, k=45.0, ρ=2000, c=900)
        @test length(mat_2d.tensors) == 1
        @test size(mat_2d.tensors[1]) == (2, 2)
        @test get_dofs_per_node(mat_2d) == 1

        # 2D anisotropic thermal
        κ_ortho = [60.0 0; 0 30.0]
        mat_2d_aniso = ThermalMaterial(2, symmetry=:orthotropic, κ=κ_ortho, ρ=2000, c=900)
        @test mat_2d_aniso.tensors[1] ≈ κ_ortho

        # 3D isotropic thermal
        mat_3d = ThermalMaterial(3, k=50.0, ρ=2000, c=900)
        @test length(mat_3d.tensors) == 1
        @test size(mat_3d.tensors[1]) == (3, 3)
    end

    # 3. Piezoelectric Material Tests
    @testset "Piezoelectric Materials" begin
        # 2D piezoelectric
        C_piezo = [120e9 75e9 0; 75e9 110e9 0; 0 0 20e9]
        ε_piezo = [1.3e-8 0; 0 1.1e-8]
        e_piezo = [0 0 -0.59; -0.61 0 0]
        
        mat_2d = PiezoelectricMaterial(2, C=C_piezo, ε=ε_piezo, e=e_piezo, ρ=7600)
        @test length(mat_2d.tensors) == 3
        @test mat_2d.B_types == [:strain, :electric_field]
        @test get_dofs_per_node(mat_2d) == 3  # 2 displacement + 1 electric
        @test mat_2d.tensors[1] ≈ C_piezo
        @test mat_2d.tensors[2] ≈ ε_piezo
        @test mat_2d.tensors[3] ≈ e_piezo

        # 3D piezoelectric
        C_3d = [166e9 77e9 78e9 0 0 0;
                77e9 166e9 78e9 0 0 0;
                78e9 78e9 162e9 0 0 0;
                0 0 0 43e9 0 0;
                0 0 0 0 43e9 0;
                0 0 0 0 0 44.5e9]
        ε_3d = [1.53e-8 0 0; 0 1.53e-8 0; 0 0 1.5e-8]
        e_3d = [0 0 0 0 12.0 0;
                0 0 0 12.0 0 0;
                -4.1 -4.1 14.1 0 0 0]
        
        mat_3d = PiezoelectricMaterial(3, C=C_3d, ε=ε_3d, e=e_3d, ρ=7500)
        @test get_dofs_per_node(mat_3d) == 4  # 3 displacement + 1 electric
    end

    # 4. Poroelastic Material Tests
    @testset "Poroelastic Materials" begin
        # 2D poroelastic
        mat_2d = PoroelasticMaterial(2, E=50e9, ν=0.25, α_p=0.7, ρs=2000, ρf=1000)
        @test length(mat_2d.tensors) == 1  # Only C tensor
        @test mat_2d.B_types == [:strain]  # Pressure handled separately
        @test get_dofs_per_node(mat_2d) == 2  # 2 displacement 
        @test mat_2d.α_p ≈ 0.7
        @test mat_2d.mass_properties[:ρs] ≈ 2000
        @test mat_2d.mass_properties[:ρf] ≈ 1000

        # 3D poroelastic
        mat_3d = PoroelasticMaterial(3, E=50e9, ν=0.25, α_p=0.7, ρs=2000, ρf=1000)
        @test get_dofs_per_node(mat_3d) == 3  # 3 displacement, pressure handled separately
    end

    # 5. Stokes Material Tests
    @testset "Stokes Materials" begin
        # 2D Stokes
        mat_2d = StokesMaterial(2, μ=1e-3, ρ=1000)
        @test length(mat_2d.tensors) == 0  # No tensors stored
        @test mat_2d.B_types == [:velocity_gradient, :pressure]
        @test get_dofs_per_node(mat_2d) == 3  # 2 velocity + 1 pressure
        @test mat_2d.μ ≈ 1e-3
        @test mat_2d.mass_properties[:ρ] ≈ 1000

        # 3D Stokes
        mat_3d = StokesMaterial(3, μ=1e-3, ρ=1000)
        @test get_dofs_per_node(mat_3d) == 4  # 3 velocity + 1 pressure
    end

    # 6. Custom Properties Tests
    @testset "Custom Properties" begin
        # Elastic with custom properties
        mat = ElasticMaterial(2, E=200e9, ν=0.3, ρ=2700)
        mat.properties[:yield_stress] = 250e6
        mat.properties[:thermal_expansion] = 2.5e-6
        
        @test mat.properties[:yield_stress] ≈ 250e6
        @test mat.properties[:thermal_expansion] ≈ 2.5e-6

        # Thermal with custom properties
        mat_thermal = ThermalMaterial(2, k=45.0, ρ=2000, c=900)
        mat_thermal.properties[:melting_point] = 1600.0
        @test mat_thermal.properties[:melting_point] ≈ 1600.0
    end

    # 7. Type and Physics Tests
    @testset "Type and Physics" begin
        mat_elastic = ElasticMaterial(2, E=200e9, ν=0.3, ρ=2700)
        mat_thermal = ThermalMaterial(2, k=45.0, ρ=2000, c=900)
        mat_piezo = PiezoelectricMaterial(2, C=ones(3,3), ε=ones(2,2), e=ones(2,3), ρ=2700)
        
        @test mat_elastic.type == [:elastic]
        @test mat_thermal.type == [:thermal]
        @test mat_piezo.type == [:elastic, :electric]
    end

    @testset "BeamMaterial3D Tests" begin

    # -------------------------------------------------------------------------
    # 1. Standard isotropic generalized beam law
    # -------------------------------------------------------------------------
    @testset "Isotropic beam constructor" begin
        E = 210.0e9
        ν = 0.30
        ρ = 7850.0

        A = 1.20e-2
        As2 = 9.60e-3
        As3 = 8.40e-3

        I2 = 8.00e-6
        I3 = 2.40e-5
        J = 1.50e-5
        Ip = 3.20e-5

        G = E / (2 * (1 + ν))

        mat = BeamMaterial3D(
            E = E,
            ν = ν,
            ρ = ρ,
            A = A,
            As2 = As2,
            As3 = As3,
            I2 = I2,
            I3 = I3,
            J = J,
            Ip = Ip,
        )

        C_expected = Diagonal([
            E * A,
            G * As2,
            G * As3,
            G * J,
            E * I2,
            E * I3,
        ]) |> Matrix

        M_expected = Diagonal([
            ρ * A,
            ρ * A,
            ρ * A,
            ρ * Ip,
            ρ * I2,
            ρ * I3,
        ]) |> Matrix

        @test mat.dim == 3
        @test mat.symmetry == :isotropic

        @test mat.type == [:beam]
        @test mat.B_types == [:beam_strain]

        @test get_dofs_per_node(mat) == 6
        @test get_nstr(mat) == 6

        @test length(mat.tensors) == 2
        @test size(mat.C) == (6, 6)
        @test size(mat.M) == (6, 6)

        @test mat.C ≈ C_expected
        @test mat.M ≈ M_expected

        @test issymmetric(mat.C)
        @test issymmetric(mat.M)

        @test mat.mass_properties[:ρ] ≈ ρ

        @test mat.properties[:construction] == :isotropic_section
        @test mat.properties[:spatial_dim] == 3
        @test mat.properties[:topological_dim] == 1
        @test mat.properties[:dofs_per_node] == 6

        @test mat.properties[:E] ≈ E
        @test mat.properties[:ν] ≈ ν
        @test mat.properties[:G] ≈ G
        @test mat.properties[:ρ] ≈ ρ

        @test mat.properties[:A] ≈ A
        @test mat.properties[:As2] ≈ As2
        @test mat.properties[:As3] ≈ As3
        @test mat.properties[:I2] ≈ I2
        @test mat.properties[:I3] ≈ I3
        @test mat.properties[:J] ≈ J
        @test mat.properties[:Ip] ≈ Ip

        @test mat.properties[:dof_order] == (
            :u1,
            :u2,
            :u3,
            :theta1,
            :theta2,
            :theta3,
        )

        @test mat.properties[:strain_order] == (
            :epsilon1,
            :gamma2,
            :gamma3,
            :kappa1,
            :kappa2,
            :kappa3,
        )
    end


    # -------------------------------------------------------------------------
    # 2. Effective shear areas generated from shear correction factors
    # -------------------------------------------------------------------------
    @testset "Shear correction factors" begin
        E = 70.0e9
        ν = 0.33
        ρ = 2700.0

        A = 4.00e-3
        κ2 = 5 / 6
        κ3 = 0.72

        I2 = 2.00e-6
        I3 = 5.00e-6
        J = 3.00e-6

        G = E / (2 * (1 + ν))

        mat = BeamMaterial3D(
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

        @test mat.properties[:As2] ≈ κ2 * A
        @test mat.properties[:As3] ≈ κ3 * A

        @test mat.properties[:κ2] ≈ κ2
        @test mat.properties[:κ3] ≈ κ3

        @test mat.C[2, 2] ≈ G * κ2 * A
        @test mat.C[3, 3] ≈ G * κ3 * A

        # Ip defaults to I2 + I3.
        @test mat.properties[:Ip] ≈ I2 + I3
        @test mat.M[4, 4] ≈ ρ * (I2 + I3)
    end


    # -------------------------------------------------------------------------
    # 3. Constructor using E and G instead of E and ν
    # -------------------------------------------------------------------------
    @testset "Independent shear modulus input" begin
        E = 150.0e9
        G = 58.0e9
        ρ = 4500.0

        mat = BeamMaterial3D(
            E = E,
            G = G,
            ρ = ρ,
            A = 7.0e-3,
            As2 = 5.5e-3,
            As3 = 5.0e-3,
            I2 = 4.0e-6,
            I3 = 7.0e-6,
            J = 6.0e-6,
        )

        @test mat.properties[:E] ≈ E
        @test mat.properties[:G] ≈ G
        @test !haskey(mat.properties, :ν)

        @test mat.C[1, 1] ≈ E * 7.0e-3
        @test mat.C[2, 2] ≈ G * 5.5e-3
        @test mat.C[3, 3] ≈ G * 5.0e-3
        @test mat.C[4, 4] ≈ G * 6.0e-6
    end


    # -------------------------------------------------------------------------
    # 4. Direct generalized matrices: anisotropy and coupling
    # -------------------------------------------------------------------------
    @testset "Direct generalized matrices" begin
        C = [
            1.00e9  2.00e7  0.00     0.00     0.00     1.00e6
            2.00e7  8.00e8  0.00     0.00     2.00e6  0.00
            0.00     0.00    7.00e8  3.00e6  0.00     0.00
            0.00     0.00    3.00e6  4.00e5  0.00     0.00
            0.00     2.00e6  0.00     0.00     5.00e5  1.00e4
            1.00e6  0.00    0.00     0.00     1.00e4  6.00e5
        ]

        M = [
            12.0  0.2   0.0   0.0    0.0    0.0
            0.2   11.0  0.0   0.0    0.0    0.0
            0.0   0.0   10.0  0.0    0.0    0.0
            0.0   0.0   0.0   0.080  0.0    0.0
            0.0   0.0   0.0   0.0    0.060  0.002
            0.0   0.0   0.0   0.0    0.002  0.090
        ]

        mat = BeamMaterial3D(
            C = C,
            M = M,
            ρ = 1600.0,
        )

        @test mat.symmetry == :general
        @test mat.C ≈ C
        @test mat.M ≈ M

        @test mat.tensors[1] ≈ C
        @test mat.tensors[2] ≈ M

        @test mat.properties[:construction] == :direct
        @test mat.properties[:spatial_dim] == 3
        @test mat.properties[:topological_dim] == 1

        @test get_dofs_per_node(mat) == 6
        @test get_nstr(mat) == 6
        @test mat.mass_properties[:ρ] ≈ 1600.0
    end


    # -------------------------------------------------------------------------
    # 5. Direct stiffness with omitted generalized inertia
    # -------------------------------------------------------------------------
    @testset "Direct stiffness with zero default inertia" begin
        C = Diagonal([
            1.0e8,
            2.0e8,
            3.0e8,
            4.0e5,
            5.0e5,
            6.0e5,
        ]) |> Matrix

        mat = BeamMaterial3D(
            C = C,
            ρ = 0.0,
            symmetry = :orthotropic,
        )

        @test mat.symmetry == :orthotropic
        @test mat.C ≈ C
        @test mat.M == zeros(6, 6)
    end


    # -------------------------------------------------------------------------
    # 6. User-defined properties
    # -------------------------------------------------------------------------
    @testset "Custom properties" begin
        custom = Dict{Symbol,Any}(
            :name => "generic beam law",
            :reference_temperature => 293.15,
            :user_tag => :validation,
        )

        mat = BeamMaterial3D(
            E = 200.0e9,
            ν = 0.30,
            ρ = 7800.0,
            A = 1.0e-2,
            I2 = 1.0e-5,
            I3 = 2.0e-5,
            J = 1.5e-5,
            props = custom,
        )

        @test mat.properties[:name] == "generic beam law"
        @test mat.properties[:reference_temperature] ≈ 293.15
        @test mat.properties[:user_tag] == :validation

        # The input dictionary is copied, not retained by reference.
        custom[:name] = "modified externally"
        @test mat.properties[:name] == "generic beam law"

        # Properties remain user-extensible, consistently with other materials.
        mat.properties[:failure_index] = 0.42
        @test mat.properties[:failure_index] ≈ 0.42
    end


    # -------------------------------------------------------------------------
    # 7. Display must be defined and must not throw
    # -------------------------------------------------------------------------
    @testset "Display" begin
        mat = BeamMaterial3D(
            E = 210.0e9,
            ν = 0.30,
            ρ = 7850.0,
            A = 8.0e-3,
            I2 = 3.0e-6,
            I3 = 6.0e-6,
            J = 4.0e-6,
        )

        text = sprint(show, mat)

        @test occursin("Material physics: beam", text)
        @test occursin("Dimension: 3D", text)
        @test occursin("Element topology: line", text)
        @test occursin("DOFs per node: 6", text)
        @test occursin("Generalized strain components: 6", text)
    end


    # -------------------------------------------------------------------------
    # 8. Invalid direct generalized matrices
    # -------------------------------------------------------------------------
    @testset "Direct-constructor validation errors" begin
        C6 = Matrix{Float64}(I, 6, 6)
        M6 = Matrix{Float64}(I, 6, 6)

        @test_throws ErrorException BeamMaterial3D(
            C = Matrix{Float64}(I, 5, 5),
        )

        @test_throws ErrorException BeamMaterial3D(
            C = C6,
            M = Matrix{Float64}(I, 5, 5),
        )

        C_nonsymmetric = copy(C6)
        C_nonsymmetric[1, 2] = 0.25

        @test_throws ErrorException BeamMaterial3D(
            C = C_nonsymmetric,
            M = M6,
        )

        M_nonsymmetric = copy(M6)
        M_nonsymmetric[2, 1] = 0.50

        @test_throws ErrorException BeamMaterial3D(
            C = C6,
            M = M_nonsymmetric,
        )

        @test_throws ErrorException BeamMaterial3D(
            C = C6,
            M = M6,
            ρ = -1.0,
        )
    end


    # -------------------------------------------------------------------------
    # 9. Invalid isotropic-section input
    # -------------------------------------------------------------------------
    @testset "Isotropic-constructor validation errors" begin
        valid = (
            E = 210.0e9,
            ν = 0.30,
            ρ = 7850.0,
            A = 1.0e-2,
            I2 = 1.0e-5,
            I3 = 2.0e-5,
            J = 1.5e-5,
        )

        @test_throws ErrorException BeamMaterial3D()

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            I2 = valid.I2,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = -valid.E,
            ν = valid.ν,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = -valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            I2 = -valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            I2 = valid.I2,
            I3 = -valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = -valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            κ2 = 0.0,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            κ3 = -0.1,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            As2 = 0.0,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            As3 = -1.0,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
            Ip = 0.0,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            ρ = -1.0,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = 0.60,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        inconsistent_G = valid.E / (2 * (1 + valid.ν)) * 1.10

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            ν = valid.ν,
            G = inconsistent_G,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )

        @test_throws ErrorException BeamMaterial3D(
            E = valid.E,
            G = -1.0,
            A = valid.A,
            I2 = valid.I2,
            I3 = valid.I3,
            J = valid.J,
        )
    end


    # -------------------------------------------------------------------------
    # 10. General invariants over several valid materials
    # -------------------------------------------------------------------------
    @testset "General beam-material invariants" begin
        materials = [
            BeamMaterial3D(
                E = 210.0e9,
                ν = 0.30,
                ρ = 7850.0,
                A = 1.0e-2,
                I2 = 1.0e-5,
                I3 = 2.0e-5,
                J = 1.5e-5,
            ),

            BeamMaterial3D(
                E = 70.0e9,
                G = 26.0e9,
                ρ = 2700.0,
                A = 5.0e-3,
                As2 = 4.0e-3,
                As3 = 3.8e-3,
                I2 = 2.0e-6,
                I3 = 4.0e-6,
                J = 3.0e-6,
            ),

            BeamMaterial3D(
                C = Diagonal(fill(1.0e6, 6)) |> Matrix,
                M = Diagonal(fill(2.0, 6)) |> Matrix,
                ρ = 1000.0,
            ),
        ]

        for mat in materials
            @test mat.dim == 3
            @test mat.type == [:beam]
            @test mat.B_types == [:beam_strain]

            @test get_dofs_per_node(mat) == 6
            @test get_nstr(mat) == 6

            @test size(mat.C) == (6, 6)
            @test size(mat.M) == (6, 6)

            @test issymmetric(mat.C)
            @test issymmetric(mat.M)

            @test all(isfinite, mat.C)
            @test all(isfinite, mat.M)
            @test mat.ρ >= 0.0
        end
    end
end
end