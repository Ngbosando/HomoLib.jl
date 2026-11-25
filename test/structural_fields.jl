using Test, LinearAlgebra, SparseArrays, Random
BLAS.set_num_threads(4)
include(joinpath(@__DIR__, "..", "Example", "code", "studies", "structural_fields.jl"))
using .StructuralFields
include(joinpath(@__DIR__, "..", "Example", "code", "studies", "aicraft", "aas_stiffened_cylinder_fields.jl"))
include(joinpath(@__DIR__, "..", "Example", "code", "studies", "aicraft", "fuselage_fields_gbms.jl"))
include(joinpath(@__DIR__, "..", "Example", "code", "studies", "bladed_disk", "bladed_disk_fig15_fields.jl"))

@testset "Real reconstruction retains complex modal pairs" begin
    vectors = ComplexF64[1 1 0; im -im 0; 0 0 im]
    mass = Diagonal([2.0, 3.0, 4.0])
    basis = FuselageFieldsGBMS.real_internal_basis(vectors, mass)
    @test size(basis) == (3, 3)
    @test basis' * mass * basis ≈ Matrix{Float64}(I, 3, 3)
end

@testset "CSC products retain indexed coefficients" begin
    A = SparseMatrixCSC(2, 2, [1, 3, 5], [2, 1, 2, 1], [2.0, 3.0, 4.0, 2.0])
    expected = [3.0 2.0; 2.0 4.0]
    sort_sparse_rows!(A)
    @test Matrix(A) == expected
    @test diag(A) == [3.0, 4.0]
    @test A \ [1.0, 2.0] ≈ expected \ [1.0, 2.0]
end

@testset "Modal multiplicity, rigid filtering, mass normalization" begin
    spectrum = vcat(zeros(6), repeat((2pi .* [2.0, 3.0, 4.0]).^2; inner = 2), (2pi .* (5.0:20.0)).^2)
    K = spdiagm(spectrum)
    M = spdiagm(ones(length(spectrum)))
    modes = elastic_modes(K, M; blocksize = length(spectrum), maxiter = 5)
    @test modes.rigid_count == 6
    @test modes.frequencies ≈ [2, 2, 3, 3, 4, 4]
    @test maximum(modes.residual) < 1e-6
    @test modes.orthogonality < 1e-10
    R = Matrix{Float64}(I, length(spectrum), 3)
    F = zeros(length(spectrum)); F[7] = 1
    mass = mass_participation(M, modes, F, R)
    @test maximum(abs, mass.percentages) < 1e-12
    @test sum(mass.load_percent) ≈ 100.0
    measured = frequency_sweep(K, M, F, F, [0.5, 1.0, 1.5]; eta = 0.01)
    expected = [inv((1+0.01im)*spectrum[7] - (2pi*f)^2) for f in measured.frequencies]
    @test measured.response ≈ expected
end

@testset "Stress recovery and complex harmonic peak" begin
    @test stress_peak(ComplexF64[3,0,0,0,0,0]) ≈ 3
    @test stress_peak(ComplexF64[0,0,0,2im,0,0]) ≈ sqrt(12)
    s = ComplexF64[2+im, -1+2im, 1-im, 3+im, -2im, 1]
    sampled = maximum(stress_peak(real.(s * cis(t))) for t in range(0, 2pi; length = 10001))
    @test stress_peak(s) ≈ sampled rtol = 1e-7
    nodes = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1]
    u = vec(transpose(nodes .* [0.001 -0.0003 -0.0003]))
    stress = tet_stresses(nodes, reshape([1,2,3,4], 1, 4), u; E = 2e11, nu = 0.3)
    @test stress.tensor[1, 1] ≈ 2e8
    @test maximum(abs, stress.tensor[1, 2:6]) < 1e-6
    @test stress.equivalent[1] ≈ 2e8
    api = AASCylinderFields.AASStiffenedCylinder
    X = [0.0 0 0; 2 0 0; 2 1 0; 0 1 0]
    q = zeros(6, 4)
    q[1, :] = 0.001 .* X[:, 1]
    q[2, :] = -0.0003 .* X[:, 2]
    A, _, S = api.shell_constitutive(2e11, 0.3, 0.01)
    material = (A = A, layers = [(zlo=-0.005, zhi=0.005, C=A/0.01)], shear_C=S/0.01)
    result = shell_stresses(api, X, reshape([1,2,3,4], 1, 4), vec(q), [material])
    @test result.equivalent[1] ≈ 2e8 rtol=1e-10
    @test size(result.tensor) == (1, 6)
end

@testset "Field export on a physical coarse cylinder" begin
    api = AASCylinderFields.AASStiffenedCylinder
    params = api.aas_parameters(; circumferential_divisions=16, stringer_count=4)
    params = merge(params, (article = merge(params.article, (cells = 3, pitch = 1.4,)),))
    output = joinpath(@__DIR__, "output", "structural_fields", "cylinder")
    result = AASCylinderFields.main(; params, output, stress_frequency_hz=100.0,
                                    modal_options=(blocksize=36, tolerance=1e-5))
    @test length(result.modes.frequencies) == 6
    @test result.modes.rigid_count == 6
    @test first(result.modes.frequencies) > 1.0
    @test all(isfinite, result.stress.equivalent)
    @test maximum(result.stress.equivalent) > 0
    @test all(isfinite, result.beam_stress)
    @test isfile(joinpath(output, "first_six_elastic_modes.png"))
    @test isfile(joinpath(output, "modal_mass_table.png"))
    @test isfile(joinpath(output, "harmonic_stress.vtu"))
    @test isfile(joinpath(output, "stiffeners_stress.png"))
end
