# Comparison of the seven-wire beam-spring model in two formulations:
#   1. SAFE: direct k -> omega solution from beam_spring_7wire.jl
#   2. WFEM: the same 42-DOF beam-spring model discretized over one axial cell
#   3. FE-WFEM-GBMS: the reduced three-dimensional finite-element cable model
#
# The relative-error plot follows Appendix G of Kondylidis et al. (2026):
# err_i = max(abs((ve_i - ve_j) / ve_j), abs((omega_i - omega_j) / omega_j)),
# where j is the closest FE counterpart of point i.

using CairoMakie
using DelimitedFiles
using KrylovKit
using LaTeXStrings
using LinearAlgebra
using Printf
using Random
using SparseArrays
using Statistics

const GBMS_CACHE_VERSION = 4   # bumped: GBMS now comes from run_twisted_highomega_probe + dispersion_points
const GBMS_CACHE_SEED = 20260728
# GBMS L-CC modes matching the validated run_twisted_highomega_probe call
# (Pri6, n_layers=3, cable_thickness=1e-4, nfixed=200, nev=120).
const GBMS_INITIAL_LCC_MODES = 140
const GBMS_MAX_LCC_MODES = 240

isdefined(@__MODULE__, :StrandParams) ||
    include(joinpath(@__DIR__, "beam_spring_7wire.jl"))
# Reuse the existing, validated WFEM twisted-cable code: run_twisted_highomega_probe
# (wfem_cable7_twisted_probe.jl). It is built on wfem_cable7_base + wfem_cable7_twisted,
# so those load as its dependencies. Nothing is reimplemented here.
if !isdefined(@__MODULE__, :run_twisted_highomega_probe)
    isdefined(@__MODULE__, :build_cable7_cell) ||
        include(joinpath(@__DIR__, "wfem_cable7_base.jl"))
    isdefined(@__MODULE__, :dispersion_points) ||
        include(joinpath(@__DIR__, "..", "..", "dispersion", "dispersion_plots.jl"))
    isdefined(@__MODULE__, :run_twisted_validation) ||
        include(joinpath(@__DIR__, "wfem_cable7_twisted.jl"))
    include(joinpath(@__DIR__, "wfem_cable7_twisted_probe.jl"))
end

# 1. BEAM-SPRING WFEM CELL

    function real_beam_matrix(A, name::AbstractString)
        scale = max(norm(A), eps(Float64))
        relative_imaginary_part = norm(imag.(A)) / scale
        relative_imaginary_part <= 1.0e-13 ||
            error("$name has a non-negligible imaginary part: $relative_imaginary_part")
        return Matrix{Float64}(real.(A))
    end

    """
        axial_linear_cell_matrix(A0, A1, A2, L)

    Integrate a quadratic SAFE operator

        A(k) = A0 + im*k*A1 + k^2*A2

    over a two-node linear axial cell. PeriodicStructures uses
    `lambda = exp(-im*k*L)`, hence the first-gradient bilinear matrix is
    `C = -A1/2`.
    """
    function axial_linear_cell_matrix(A0, A1, A2, L::Real)
        L > 0 || error("The beam-spring WFEM cell length must be positive.")
        n = size(A0, 1)
        size(A0) == (n, n) || error("A0 must be square.")
        size(A1) == (n, n) || error("A1 and A0 must have the same size.")
        size(A2) == (n, n) || error("A2 and A0 must have the same size.")

        A0r = real_beam_matrix(A0, "A0")
        A1r = real_beam_matrix(A1, "A1")
        A2r = real_beam_matrix(A2, "A2")
        first_gradient = -0.5 .* A1r
        cell_matrix = zeros(Float64, 2 * n, 2 * n)
        derivative = (-1 / L, 1 / L)
        jacobian = L / 2

        for xi in (-inv(sqrt(3.0)), inv(sqrt(3.0)))
            shape = ((1 - xi) / 2, (1 + xi) / 2)
            for left_node in 1:2, right_node in 1:2
                rows = (left_node - 1) * n + 1:left_node * n
                cols = (right_node - 1) * n + 1:right_node * n
                block =
                    shape[left_node] * shape[right_node] .* A0r .+
                    shape[left_node] * derivative[right_node] .* first_gradient .+
                    derivative[left_node] * shape[right_node] .* transpose(first_gradient) .+
                    derivative[left_node] * derivative[right_node] .* A2r
                cell_matrix[rows, cols] .+= jacobian .* block
            end
        end

        symmetry_error =
            norm(cell_matrix - transpose(cell_matrix)) / max(norm(cell_matrix), eps(Float64))
        symmetry_error <= 1.0e-12 ||
            error("The assembled axial cell matrix is not symmetric: $symmetry_error")
        return sparse(0.5 .* (cell_matrix .+ transpose(cell_matrix)))
    end

    function build_beam_spring_wfem_cell(;
            params::StrandParams = StrandParams(),
            contact_half_width::Real = 3.6e-5,
            farfield::Bool = true,
            cell_length::Real = 1.0e-4)
        model = assemble_strand_contact(params;
                                        a = Float64(contact_half_width),
                                        farfield = farfield)
        K = axial_linear_cell_matrix(model.K0, model.K1, model.K2, cell_length)
        M = axial_linear_cell_matrix(model.M0, model.M1, model.M2, cell_length)

        n_boundary = size(model.K0, 1)
        n_boundary == 42 ||
            error("The seven-wire beam-spring model must contain 42 section DOFs.")
        dofL = collect(1:n_boundary)
        dofR = collect(n_boundary + 1:2 * n_boundary)
        dofI = Int[]
        master = vcat(dofL, dofR)
        empty_BI = spzeros(Float64, 2 * n_boundary, 0)
        empty_IB = spzeros(Float64, 0, 2 * n_boundary)
        empty_II = spzeros(Float64, 0, 0)

        cell_params = (
            a = params.R0,
            L = Float64(cell_length),
            cs = cs_of(params),
            E = params.E,
            nu = params.nu,
            rho = params.rho,
            n_left = n_boundary,
            n_right = n_boundary,
            n_internal = 0,
        )

        return (
            K = K,
            M = M,
            dofL = dofL,
            dofR = dofR,
            dofI = dofI,
            master = master,
            KMM = K,
            MMM = M,
            KMI = empty_BI,
            KIM = empty_IB,
            KII = empty_II,
            MMI = empty_BI,
            MIM = empty_IB,
            MII = empty_II,
            KII_factor = nothing,
            params = cell_params,
            beam_model = model,
            strand_params = params,
            contact_half_width = Float64(contact_half_width),
            farfield = farfield,
        )
    end

    function beam_wfem_direct_dispersion(cell, normalized_wavenumbers)
        n = length(cell.dofL)
        identity_boundary = Matrix{ComplexF64}(I, n, n)
        omega = fill(NaN, length(normalized_wavenumbers), n)
        velocity = fill(NaN, length(normalized_wavenumbers), n)

        for (index, kR0) in enumerate(normalized_wavenumbers)
            k = kR0 / cell.params.a
            multiplier = exp(-im * k * cell.params.L)
            bloch = vcat(identity_boundary, multiplier .* identity_boundary)
            bloch_derivative =
                vcat(zeros(ComplexF64, n, n),
                    (-im * cell.params.L * multiplier) .* identity_boundary)
            Kk = Hermitian(bloch' * cell.K * bloch)
            Mk = Hermitian(bloch' * cell.M * bloch)
            dKdk = bloch_derivative' * cell.K * bloch +
                bloch' * cell.K * bloch_derivative
            dMdk = bloch_derivative' * cell.M * bloch +
                bloch' * cell.M * bloch_derivative
            decomposition = eigen(Kk, Mk)
            eigenvalues = real.(decomposition.values)
            for mode in eachindex(eigenvalues)
                eigenvalue = eigenvalues[mode]
                eigenvalue > 0 || continue
                angular_frequency = sqrt(eigenvalue)
                eigenvector = decomposition.vectors[:, mode]
                modal_mass = real(dot(eigenvector, Mk * eigenvector))
                omega[index, mode] = angular_frequency
                velocity[index, mode] =
                    real(dot(eigenvector,
                            (dKdk - eigenvalue .* dMdk) * eigenvector)) /
                    (2 * angular_frequency * modal_mass)
            end
        end

        return (
            normalized_wavenumber = collect(Float64, normalized_wavenumbers),
            omega = omega,
            ve = velocity,
        )
    end

    function validate_beam_spring_wfem(;
            params::StrandParams = StrandParams(),
            contact_half_width::Real = 3.6e-5,
            farfield::Bool = true,
            cell_length::Real = 1.0e-4,
            normalized_wavenumbers = (0.05, 0.50, 1.00, 1.50, 2.00),
            relative_tolerance::Real = 5.0e-3,
            verbose::Bool = true)
        cell_timed = @timed build_beam_spring_wfem_cell(
            params = params,
            contact_half_width = contact_half_width,
            farfield = farfield,
            cell_length = cell_length,
        )
        cell = cell_timed.value
        ks = collect(normalized_wavenumbers) ./ params.R0
        safe = contact_dispersion(params, ks;
                                a = contact_half_width,
                                farfield = farfield)
        wfem = beam_wfem_direct_dispersion(cell, normalized_wavenumbers)
        safe_Omega = safe.omega .* (params.R0 / cs_of(params))
        wfem_Omega = wfem.omega .* (params.R0 / cs_of(params))

        relative_errors = Float64[]
        absolute_errors = Float64[]
        for index in axes(safe_Omega, 1), mode in axes(safe_Omega, 2)
            reference = safe_Omega[index, mode]
            candidate = wfem_Omega[index, mode]
            isfinite(reference) && isfinite(candidate) && reference >= 0.02 || continue
            push!(relative_errors, abs(candidate - reference) / reference)
            push!(absolute_errors, abs(candidate - reference))
        end
        isempty(relative_errors) &&
            error("The SAFE/WFEM validation did not find comparable modes.")

        result = (
            cell = cell,
            cell_setup_time = cell_timed.time,
            safe = safe,
            wfem = wfem,
            rms_relative_error = sqrt(mean(abs2, relative_errors)),
            maximum_relative_error = maximum(relative_errors),
            maximum_absolute_Omega_error = maximum(absolute_errors),
        )
        if verbose
            println("[Beam-spring SAFE/WFEM preflight]")
            @printf("    section DOF = %d | WFEM boundary DOF = %d + %d | L/R0 = %.6g\n",
                    42, length(cell.dofL), length(cell.dofR),
                    cell.params.L / cell.params.a)
            @printf("    RMS relative frequency error = %.3e\n",
                    result.rms_relative_error)
            @printf("    max relative frequency error = %.3e\n",
                    result.maximum_relative_error)
        end
        result.maximum_relative_error <= relative_tolerance ||
            error("The beam-spring WFEM cell does not reproduce the SAFE model.")
        return result
    end

# 2. COMMON DISPERSION CLOUDS

    function filtered_cloud(name::AbstractString, Omega, kR0, velocity;
                            Omega_min::Real,
                            Omega_max::Real,
                            kR0_max::Real,
                            velocity_min::Real,
                            velocity_max::Real)
        cloud_Omega = Float64[]
        cloud_kR0 = Float64[]
        cloud_velocity = Float64[]
        for index in eachindex(Omega, kR0, velocity)
            om = Float64(Omega[index])
            kr = Float64(kR0[index])
            ve = Float64(velocity[index])
            isfinite(om) && isfinite(kr) && isfinite(ve) || continue
            Omega_min <= om <= Omega_max || continue
            0.0 <= kr <= kR0_max || continue
            velocity_min <= ve <= velocity_max || continue
            push!(cloud_Omega, om)
            push!(cloud_kR0, kr)
            push!(cloud_velocity, ve)
        end
        return (
            name = String(name),
            Omega = cloud_Omega,
            kR0 = cloud_kR0,
            velocity = cloud_velocity,
        )
    end

    function safe_beam_cloud(;
            params::StrandParams,
            contact_half_width::Real,
            farfield::Bool,
            normalized_wavenumbers,
            Omega_min::Real,
            Omega_max::Real,
            kR0_max::Real,
            velocity_min::Real,
            velocity_max::Real)
        ks = normalized_wavenumbers ./ params.R0
        timed = @timed contact_dispersion(params, ks;
                                        a = contact_half_width,
                                        farfield = farfield)
        dispersion = timed.value
        cs = cs_of(params)
        Omega_matrix = dispersion.omega .* (params.R0 / cs)
        velocity_matrix = dispersion.ve ./ cs
        Omega = vec(Omega_matrix)
        kR0 = repeat(collect(normalized_wavenumbers), outer = size(dispersion.omega, 2))
        velocity = vec(velocity_matrix)
        cloud = filtered_cloud("Beam-spring SAFE", Omega, kR0, velocity;
                            Omega_min = Omega_min,
                            Omega_max = Omega_max,
                            kR0_max = kR0_max,
                            velocity_min = velocity_min,
                            velocity_max = velocity_max)
        curves = NamedTuple[]
        for mode in axes(Omega_matrix, 2)
            mode_Omega = collect(@view Omega_matrix[:, mode])
            mode_kR0 = collect(normalized_wavenumbers)
            mode_velocity = collect(@view velocity_matrix[:, mode])
            for index in eachindex(mode_Omega)
                valid = isfinite(mode_Omega[index]) &&
                        isfinite(mode_velocity[index]) &&
                        Omega_min <= mode_Omega[index] <= Omega_max &&
                        0.0 <= mode_kR0[index] <= kR0_max &&
                        velocity_min <= mode_velocity[index] <= velocity_max
                valid && continue
                mode_Omega[index] = NaN
                mode_kR0[index] = NaN
                mode_velocity[index] = NaN
            end
            push!(curves, (
                Omega = mode_Omega,
                kR0 = mode_kR0,
                velocity = mode_velocity,
            ))
        end
        return (
            cloud = cloud,
            curves = curves,
            dispersion = dispersion,
            elapsed = timed.time,
            bytes = timed.bytes,
        )
    end

    function bloch_cell_pencil(cell, k::Real)
        nL = length(cell.dofL)
        nR = length(cell.dofR)
        nI = length(cell.dofI)
        nL == nR ||
            error("Direct Bloch dispersion requires equal left/right boundaries.")

        multiplier = exp(-im * k * cell.params.L)
        reduced_dof = nL + nI
        rows = vcat(cell.dofL, cell.dofR, cell.dofI)
        cols = vcat(collect(1:nL),
                    collect(1:nL),
                    collect((nL + 1):(nL + nI)))
        values = vcat(ones(ComplexF64, nL),
                    fill(multiplier, nR),
                    ones(ComplexF64, nI))
        bloch = sparse(rows, cols, values, size(cell.K, 1), reduced_dof)
        bloch_derivative = sparse(
            cell.dofR,
            collect(1:nR),
            fill(-im * cell.params.L * multiplier, nR),
            size(cell.K, 1),
            reduced_dof,
        )

        Kk = bloch' * (cell.K * bloch)
        Mk = bloch' * (cell.M * bloch)
        dKdk = bloch_derivative' * (cell.K * bloch) +
            bloch' * (cell.K * bloch_derivative)
        dMdk = bloch_derivative' * (cell.M * bloch) +
            bloch' * (cell.M * bloch_derivative)
        return (
            K = 0.5 .* (Kk .+ Kk'),
            M = 0.5 .* (Mk .+ Mk'),
            dKdk = 0.5 .* (dKdk .+ dKdk'),
            dMdk = 0.5 .* (dMdk .+ dMdk'),
        )
    end

    function direct_cell_dispersion(cell, normalized_wavenumbers;
                                    nev::Int,
                                    dense_limit::Int = 180,
                                    verbose::Bool = false)
        reduced_dof = length(cell.dofL) + length(cell.dofI)
        reduced_dof >= 3 ||
            error("The Bloch-reduced cell must contain at least three DOFs.")
        retained_modes = min(nev, reduced_dof)
        omega = fill(NaN, length(normalized_wavenumbers), retained_modes)
        velocity = fill(NaN, length(normalized_wavenumbers), retained_modes)
        initial_vector = ComplexF64[
            sin(index) + im * cos(sqrt(2.0) * index)
            for index in 1:reduced_dof
        ]
        normalize!(initial_vector)
        progress_step = max(1, cld(length(normalized_wavenumbers), 10))

        for (wavenumber_index, kR0) in enumerate(normalized_wavenumbers)
            k = kR0 / cell.params.a
            pencil = bloch_cell_pencil(cell, k)
            values, vectors = if reduced_dof <= dense_limit
                decomposition = eigen(
                    Hermitian(Matrix(pencil.K)),
                    Hermitian(Matrix(pencil.M)),
                )
                real.(decomposition.values), decomposition.vectors
            else
                requested_modes = min(reduced_dof - 2, retained_modes + 4)
                diagonal_scale =
                    sum(abs, diag(pencil.K)) / size(pencil.K, 1)
                shift = -1.0e-10 * max(diagonal_scale, 1.0)
                operator_scale =
                    opnorm(pencil.K, 1) /
                    max(opnorm(pencil.M, 1), eps(Float64))
                shifted_factor =
                    factorize(pencil.K .- shift .* pencil.M)
                shift_invert(vector) =
                    operator_scale .* (
                        shifted_factor \ (pencil.M * vector)
                    )
                inverse_values, raw_vectors, _ = KrylovKit.eigsolve(
                    shift_invert,
                    initial_vector,
                    requested_modes,
                    :LM;
                    tol = 1.0e-9,
                    maxiter = 3000,
                    krylovdim = min(
                        reduced_dof,
                        max(20, requested_modes + 8),
                    ),
                )
                raw_values = ComplexF64[
                    iszero(value) ?
                    ComplexF64(Inf) :
                    shift + operator_scale / value
                    for value in inverse_values
                ]
                real.(raw_values), reduce(hcat, raw_vectors)
            end

            mode = 0
            for eigen_index in sortperm(values)
                eigenvalue = values[eigen_index]
                isfinite(eigenvalue) && eigenvalue > 0 || continue
                mode += 1
                mode > retained_modes && break
                angular_frequency = sqrt(eigenvalue)
                eigenvector = vectors[:, eigen_index]
                modal_mass = real(dot(eigenvector, pencil.M * eigenvector))
                derivative_action =
                    pencil.dKdk * eigenvector -
                    eigenvalue .* (pencil.dMdk * eigenvector)
                omega[wavenumber_index, mode] = angular_frequency
                velocity[wavenumber_index, mode] =
                    real(dot(eigenvector, derivative_action)) /
                    (2 * angular_frequency * modal_mass)
            end

            if verbose &&
            (wavenumber_index == 1 ||
                wavenumber_index % progress_step == 0 ||
                wavenumber_index == length(normalized_wavenumbers))
                @printf("      FE-WFEM-GBMS k sweep %d/%d | kR0=%.5f\n",
                        wavenumber_index,
                        length(normalized_wavenumbers),
                        kR0)
            end
        end

        return (
            normalized_wavenumber = collect(Float64, normalized_wavenumbers),
            omega = omega,
            ve = velocity,
        )
    end

    function normalized_dispersion_result(name::AbstractString,
                                        normalized_wavenumbers,
                                        Omega_matrix,
                                        velocity_matrix;
                                        a::Real,
                                        cs::Real,
                                        Omega_min::Real,
                                        Omega_max::Real,
                                        kR0_max::Real,
                                        velocity_min::Real,
                                        velocity_max::Real,
                                        elapsed::Real,
                                        bytes::Integer)
        n_wavenumbers = length(normalized_wavenumbers)
        size(Omega_matrix, 1) == n_wavenumbers ||
            error("The normalized frequency matrix and wavenumber grid are inconsistent.")
        size(velocity_matrix) == size(Omega_matrix) ||
            error("The normalized frequency and velocity matrices are inconsistent.")

        wavenumbers = collect(Float64, normalized_wavenumbers)
        frequencies = Matrix{Float64}(Omega_matrix)
        velocities = Matrix{Float64}(velocity_matrix)
        dispersion = (
            normalized_wavenumber = wavenumbers,
            omega = frequencies .* (Float64(cs) / Float64(a)),
            ve = velocities .* Float64(cs),
        )
        cloud = filtered_cloud(
            name,
            vec(frequencies),
            repeat(wavenumbers, outer = size(frequencies, 2)),
            vec(velocities);
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
        )
        curves = NamedTuple[]
        for mode in axes(frequencies, 2)
            mode_Omega = collect(@view frequencies[:, mode])
            mode_kR0 = copy(wavenumbers)
            mode_velocity = collect(@view velocities[:, mode])
            for index in eachindex(mode_Omega)
                valid = isfinite(mode_Omega[index]) &&
                        isfinite(mode_velocity[index]) &&
                        Omega_min <= mode_Omega[index] <= Omega_max &&
                        0.0 <= mode_kR0[index] <= kR0_max &&
                        velocity_min <= mode_velocity[index] <= velocity_max
                valid && continue
                mode_Omega[index] = NaN
                mode_kR0[index] = NaN
                mode_velocity[index] = NaN
            end
            push!(curves, (
                Omega = mode_Omega,
                kR0 = mode_kR0,
                velocity = mode_velocity,
            ))
        end
        return (
            cloud = cloud,
            curves = curves,
            dispersion = dispersion,
            Omega_matrix = frequencies,
            velocity_matrix = velocities,
            elapsed = Float64(elapsed),
            bytes = Int(bytes),
        )
    end

    function direct_wfem_result(name::AbstractString,
                                cell,
                                normalized_wavenumbers;
                                nev::Int,
                                Omega_min::Real,
                                Omega_max::Real,
                                kR0_max::Real,
                                velocity_min::Real,
                                velocity_max::Real,
                                verbose::Bool = false)
        timed = @timed direct_cell_dispersion(
            cell,
            normalized_wavenumbers;
            nev = nev,
            verbose = verbose,
        )
        dispersion = timed.value
        return normalized_dispersion_result(
            name,
            normalized_wavenumbers,
            dispersion.omega .* (cell.params.a / cell.params.cs),
            dispersion.ve ./ cell.params.cs;
            a = cell.params.a,
            cs = cell.params.cs,
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
            elapsed = timed.time,
            bytes = timed.bytes,
        )
    end

    function solve_beam_spring_wfem(cell, normalized_wavenumbers;
                                    Omega_min::Real,
                                    Omega_max::Real,
                                    kR0_max::Real = 2.0,
                                    velocity_min::Real = 0.0,
                                    velocity_max::Real = 1.7)
        timed = @timed beam_wfem_direct_dispersion(cell, normalized_wavenumbers)
        dispersion = timed.value
        Omega_matrix = dispersion.omega .* (cell.params.a / cell.params.cs)
        velocity_matrix = dispersion.ve ./ cell.params.cs
        Omega = vec(Omega_matrix)
        kR0 = repeat(collect(normalized_wavenumbers),
                    outer = size(Omega_matrix, 2))
        velocity = vec(velocity_matrix)
        cloud = filtered_cloud("Beam-spring WFEM", Omega, kR0, velocity;
                            Omega_min = Omega_min,
                            Omega_max = Omega_max,
                            kR0_max = kR0_max,
                            velocity_min = velocity_min,
                            velocity_max = velocity_max)
        curves = [
            (
                Omega = collect(@view Omega_matrix[:, mode]),
                kR0 = collect(normalized_wavenumbers),
                velocity = collect(@view velocity_matrix[:, mode]),
            )
            for mode in axes(Omega_matrix, 2)
        ]
        return (
            cloud = cloud,
            curves = curves,
            dispersion = dispersion,
            elapsed = timed.time,
            bytes = timed.bytes,
        )
    end

    function inverse_wfem_rows(dispersion, frequency_grid)
        frequencies = collect(Float64, frequency_grid)
        branch_counts = zeros(Int, length(frequencies))
        rows = NamedTuple[]
        for point_index in eachindex(
            dispersion.Omega,
            dispersion.vp,
            dispersion.vg,
        )
            Omega = Float64(dispersion.Omega[point_index])
            frequency_index = argmin(abs.(frequencies .- Omega))
            isapprox(
                frequencies[frequency_index],
                Omega;
                rtol = 1.0e-12,
                atol = 1.0e-14,
            ) || error("WFEM returned a point outside the requested frequency grid.")
            branch_counts[frequency_index] += 1
            branch = branch_counts[frequency_index]

            phase_velocity = Float64(dispersion.vp[point_index])
            energy_velocity = Float64(dispersion.vg[point_index])
            isfinite(phase_velocity) && isfinite(energy_velocity) ||
                continue
            phase_velocity > eps(Float64) || continue
            kR0 = Omega / phase_velocity
            isfinite(kR0) || continue
            push!(rows, (
                frequency_index = frequency_index,
                branch = branch,
                Omega = Omega,
                kR0 = kR0,
                phase_velocity = phase_velocity,
                energy_velocity = energy_velocity,
            ))
        end
        isempty(rows) && error("The inverse WFEM sweep returned no finite point.")
        return rows
    end

    function inverse_wfem_result_from_rows(name::AbstractString,
                                        rows,
                                        frequency_grid;
                                        Omega_min::Real,
                                        Omega_max::Real,
                                        kR0_max::Real,
                                        velocity_min::Real,
                                        velocity_max::Real,
                                        elapsed::Real,
                                        bytes::Integer)
        frequencies = collect(Float64, frequency_grid)
        n_branches = maximum(row.branch for row in rows)
        Omega_matrix = fill(NaN, length(frequencies), n_branches)
        kR0_matrix = fill(NaN, length(frequencies), n_branches)
        velocity_matrix = fill(NaN, length(frequencies), n_branches)
        phase_velocity_matrix = fill(NaN, length(frequencies), n_branches)

        for row in rows
            1 <= row.frequency_index <= length(frequencies) ||
                error("Invalid frequency index in inverse WFEM data.")
            1 <= row.branch <= n_branches ||
                error("Invalid branch index in inverse WFEM data.")
            isfinite(Omega_matrix[row.frequency_index, row.branch]) &&
                error("Duplicate inverse WFEM point.")
            Omega_matrix[row.frequency_index, row.branch] = row.Omega
            kR0_matrix[row.frequency_index, row.branch] = row.kR0
            velocity_matrix[row.frequency_index, row.branch] =
                row.energy_velocity
            phase_velocity_matrix[row.frequency_index, row.branch] =
                row.phase_velocity
        end

        cloud = filtered_cloud(
            name,
            [row.Omega for row in rows],
            [row.kR0 for row in rows],
            [row.energy_velocity for row in rows];
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
        )
        curves = NamedTuple[]
        for branch in axes(Omega_matrix, 2)
            branch_Omega = collect(@view Omega_matrix[:, branch])
            branch_kR0 = collect(@view kR0_matrix[:, branch])
            branch_velocity = collect(@view velocity_matrix[:, branch])
            for index in eachindex(branch_Omega)
                valid = isfinite(branch_Omega[index]) &&
                        isfinite(branch_kR0[index]) &&
                        isfinite(branch_velocity[index]) &&
                        Omega_min <= branch_Omega[index] <= Omega_max &&
                        0.0 <= branch_kR0[index] <= kR0_max &&
                        velocity_min <= branch_velocity[index] <= velocity_max
                valid && continue
                branch_Omega[index] = NaN
                branch_kR0[index] = NaN
                branch_velocity[index] = NaN
            end
            push!(curves, (
                Omega = branch_Omega,
                kR0 = branch_kR0,
                velocity = branch_velocity,
            ))
        end

        return (
            cloud = cloud,
            curves = curves,
            dispersion = (
                Omega = [row.Omega for row in rows],
                vp = [row.phase_velocity for row in rows],
                vg = [row.energy_velocity for row in rows],
            ),
            rows = collect(rows),
            frequency_grid = frequencies,
            Omega_matrix = Omega_matrix,
            kR0_matrix = kR0_matrix,
            phase_velocity_matrix = phase_velocity_matrix,
            velocity_matrix = velocity_matrix,
            elapsed = Float64(elapsed),
            bytes = Int(bytes),
        )
    end

    function inverse_wfem_result(name::AbstractString,
                                cell,
                                frequency_grid;
                                nev::Int,
                                Omega_min::Real,
                                Omega_max::Real,
                                kR0_max::Real,
                                velocity_min::Real,
                                velocity_max::Real,
                                verbose::Bool = false)
        frequencies = collect(Float64, frequency_grid)
        timed = @timed compute_twisted7_dispersion(
            cell;
            Omega_min = first(frequencies),
            Omega_max = last(frequencies),
            n_freq = length(frequencies),
            method = :alvaro_sparse,
            nev = nev,
            partial_solver = :auto,
            vg_method = :energy,
            tol_unit = 5.0e-2,
            attn_max = 1.0e-3,
            kL_min = 1.0e-8,
            tol = 1.0e-8,
            restarts = 120,
            progress = verbose,
        )
        rows = inverse_wfem_rows(timed.value, frequencies)
        return inverse_wfem_result_from_rows(
            name,
            rows,
            frequencies;
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
            elapsed = timed.time,
            bytes = timed.bytes,
        )
    end

    function gbms_cache_metadata_path(cache_path::AbstractString)
        stem, _ = splitext(String(cache_path))
        return stem * "_metadata.csv"
    end

    function gbms_cache_spec(;
            element_type::Symbol,
            n_layers::Int,
            cable_thickness::Real,
            nfixed::Int,
            nev::Int,
            n_frequencies::Int,
            Omega_min::Real,
            Omega_max::Real)
        return (
            cache_version = GBMS_CACHE_VERSION,
            formulation = "wfem_omega_to_k",
            method = "alvaro_sparse",
            partial_solver = "auto",
            velocity_method = "energy",
            element_type = String(element_type),
            n_layers = n_layers,
            cable_thickness = Float64(cable_thickness),
            nfixed = nfixed,
            nev = nev,
            n_frequencies = n_frequencies,
            Omega_min = Float64(Omega_min),
            Omega_max = Float64(Omega_max),
            tol_unit = 5.0e-2,
            attenuation_max = 1.0e-3,
            kL_min = 1.0e-8,
            solver_tolerance = 1.0e-8,
            solver_restarts = 80,
            contact_nodes = 13,
            fmax_factor = 2.0,
            n_bar = 3.5,
            mac_threshold = 0.6,
            initial_lcc_modes = GBMS_INITIAL_LCC_MODES,
            max_lcc_modes = GBMS_MAX_LCC_MODES,
            lcc_eig_tol = 1.0e-8,
            lcc_restarts = 200,
            random_seed = GBMS_CACHE_SEED,
        )
    end

    function write_gbms_cache_metadata(path::AbstractString, metadata)
        open(path, "w") do io
            println(io, "key,value")
            for (key, value) in pairs(metadata)
                println(io, key, ",", value)
            end
        end
        return path
    end

    function read_gbms_cache_metadata(path::AbstractString)
        rows = readdlm(path, ',', Any; skipstart = 1)
        ndims(rows) == 2 && size(rows, 2) == 2 ||
            error("Invalid GBMS cache metadata: $path")
        metadata = Dict{String, Any}()
        for row in axes(rows, 1)
            metadata[String(rows[row, 1])] = rows[row, 2]
        end
        return metadata
    end

    function cache_metadata_mismatch(metadata, expected)
        for (key, expected_value) in pairs(expected)
            name = String(key)
            haskey(metadata, name) ||
                return "missing metadata field '$name'"
            cached_value = metadata[name]
            matches = if expected_value isa AbstractString
                String(cached_value) == expected_value
            elseif expected_value isa Integer
                cached_value isa Real &&
                    isinteger(cached_value) &&
                    Int(cached_value) == expected_value
            elseif expected_value isa Real
                cached_value isa Real &&
                    isapprox(
                        Float64(cached_value),
                        Float64(expected_value);
                        rtol = 1.0e-12,
                        atol = 1.0e-14,
                    )
            else
                cached_value == expected_value
            end
            matches ||
                return "metadata field '$name' is $cached_value instead of $expected_value"
        end
        return nothing
    end

    function save_fe_wfem_gbms_cache(cache_path::AbstractString,
                                    wfem_result,
                                    metadata)
        rows = wfem_result.rows
        isempty(rows) && error("Cannot cache an empty FE-WFEM-GBMS result.")

        cache_file = String(cache_path)
        metadata_file = gbms_cache_metadata_path(cache_file)
        mkpath(dirname(cache_file))
        cache_temporary = cache_file * ".tmp"
        metadata_temporary = metadata_file * ".tmp"

        open(cache_temporary, "w") do io
            println(
                io,
                "frequency_index,branch,Omega,kR0,phase_velocity_over_cs,energy_velocity_over_cs",
            )
            for row in rows
                @printf(
                    io,
                    "%d,%d,%.17g,%.17g,%.17g,%.17g\n",
                    row.frequency_index,
                    row.branch,
                    row.Omega,
                    row.kR0,
                    row.phase_velocity,
                    row.energy_velocity,
                )
            end
        end
        write_gbms_cache_metadata(metadata_temporary, metadata)
        mv(cache_temporary, cache_file; force = true)
        mv(metadata_temporary, metadata_file; force = true)
        return (
            data = cache_file,
            metadata = metadata_file,
        )
    end

    function load_fe_wfem_gbms_cache(cache_path::AbstractString,
                                    expected,
                                    frequency_grid;
                                    Omega_min::Real,
                                    Omega_max::Real,
                                    kR0_max::Real,
                                    velocity_min::Real,
                                    velocity_max::Real)
        load_start = time()
        cache_file = String(cache_path)
        metadata_file = gbms_cache_metadata_path(cache_file)
        metadata = read_gbms_cache_metadata(metadata_file)
        mismatch = cache_metadata_mismatch(metadata, expected)
        mismatch === nothing ||
            error("The FE-WFEM-GBMS CSV cache is incompatible: $mismatch.")

        rows = readdlm(cache_file, ',', Float64; skipstart = 1)
        ndims(rows) == 2 && size(rows, 2) == 6 ||
            error("Invalid FE-WFEM-GBMS cache data: $cache_file")
        size(rows, 1) == Int(metadata["n_points"]) ||
            error("The FE-WFEM-GBMS cache has an incomplete point set.")

        frequencies = collect(Float64, frequency_grid)
        cached_rows = NamedTuple[]
        populated = Set{Tuple{Int, Int}}()
        for row_index in axes(rows, 1)
            frequency_index = Int(rows[row_index, 1])
            branch = Int(rows[row_index, 2])
            1 <= frequency_index <= length(frequencies) ||
                error("Invalid frequency index $frequency_index in $cache_file.")
            branch >= 1 ||
                error("Invalid branch index $branch in $cache_file.")
            point_index = (frequency_index, branch)
            point_index in populated &&
                error("Duplicate point $point_index in $cache_file.")
            push!(populated, point_index)

            Omega = rows[row_index, 3]
            isapprox(
                frequencies[frequency_index],
                Omega;
                rtol = 1.0e-12,
                atol = 1.0e-14,
            ) || error("The FE-WFEM-GBMS cache uses a different frequency grid.")
            push!(cached_rows, (
                frequency_index = frequency_index,
                branch = branch,
                Omega = Omega,
                kR0 = rows[row_index, 4],
                phase_velocity = rows[row_index, 5],
                energy_velocity = rows[row_index, 6],
            ))
        end

        wfem_result = inverse_wfem_result_from_rows(
            "FE-WFEM reduced GBMS",
            cached_rows,
            frequencies;
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
            elapsed = Float64(metadata["dispersion_time"]),
            bytes = Int(metadata["dispersion_bytes"]),
        )
        return (
            wfem_result = wfem_result,
            metadata = metadata,
            load_time = time() - load_start,
            data_path = cache_file,
            metadata_path = metadata_file,
        )
    end

    # Build inverse-WFEM rows from the dispersion_points of run_twisted_highomega_probe
    # (same extraction as the probe's own plot; no reimplementation).
    function gbms_rows_from_points(points, frequency_grid)
        frequencies = collect(Float64, frequency_grid)
        rows = NamedTuple[]
        for point in points
            Omega = Float64(point.Omega)
            frequency_index = argmin(abs.(frequencies .- Omega))
            phase_velocity = Float64(point.vp_over_cs)
            energy_velocity = Float64(point.ve_over_cs)
            isfinite(phase_velocity) && isfinite(energy_velocity) || continue
            phase_velocity > eps(Float64) || continue
            push!(rows, (
                frequency_index = frequency_index,
                branch = Int(point.branch),
                Omega = frequencies[frequency_index],
                kR0 = Omega / phase_velocity,
                phase_velocity = phase_velocity,
                energy_velocity = energy_velocity,
            ))
        end
        return rows
    end

    function solve_fe_wfem_gbms(;
            n_frequencies::Int,
            Omega_min::Real,
            Omega_max::Real,
            element_type::Symbol = :Pri6,
            n_layers::Int = 3,
            cable_thickness::Real = 1.0e-4,
            nfixed::Int = 200,
            nev::Int = 120,
            show_gui::Bool = false,
            verbose::Bool = true,
            kR0_max::Real = 2.0,
            velocity_min::Real = 0.0,
            velocity_max::Real = 1.7,
            cache_path::Union{Nothing, AbstractString} = nothing,
            rebuild_cache::Bool = false)
        reference = treyssede2016_fig5_reference()
        contact_reference = treyssede2016_contact_summary()
        total_start = time()
        frequency_grid =
            collect(range(Float64(Omega_min), Float64(Omega_max);
                        length = n_frequencies))
        cache_specification = gbms_cache_spec(
            element_type = element_type,
            n_layers = n_layers,
            cable_thickness = cable_thickness,
            nfixed = nfixed,
            nev = nev,
            n_frequencies = n_frequencies,
            Omega_min = Omega_min,
            Omega_max = Omega_max,
        )

        if cache_path !== nothing
            cache_file = String(cache_path)
            metadata_file = gbms_cache_metadata_path(cache_file)
            cache_exists = isfile(cache_file)
            metadata_exists = isfile(metadata_file)
            if !rebuild_cache && cache_exists && metadata_exists
                cached = load_fe_wfem_gbms_cache(
                    cache_file,
                    cache_specification,
                    frequency_grid;
                    Omega_min = Omega_min,
                    Omega_max = Omega_max,
                    kR0_max = kR0_max,
                    velocity_min = velocity_min,
                    velocity_max = velocity_max,
                )
                wfem_result = cached.wfem_result
                metadata = cached.metadata
                verbose && @printf(
                    "      loaded FE-WFEM-GBMS reference from CSV in %.3f s (original computation %.3f s)\n",
                    cached.load_time,
                    Float64(metadata["total_time"]),
                )
                return (
                    cloud = wfem_result.cloud,
                    curves = wfem_result.curves,
                    dispersion = wfem_result.dispersion,
                    reduced_cell = nothing,
                    reference = reference,
                    contact_reference = contact_reference,
                    full_cell_dof = Int(metadata["full_cell_dof"]),
                    full_master_dof = Int(metadata["full_master_dof"]),
                    full_internal_dof = Int(metadata["full_internal_dof"]),
                    reduced_cell_dof = Int(metadata["reduced_cell_dof"]),
                    reduction = (
                        setup_time = Float64(metadata["reduction_setup_time"]),
                        nfixed = Int(metadata["reduction_nfixed"]),
                        fmax = Float64(metadata["reduction_fmax"]),
                    ),
                    timings = (
                        assembly = Float64(metadata["assembly_time"]),
                        reduction = Float64(metadata["reduction_time"]),
                        dispersion = Float64(metadata["dispersion_time"]),
                        total = Float64(metadata["total_time"]),
                    ),
                    elapsed = Float64(metadata["total_time"]),
                    bytes = Int(metadata["total_bytes"]),
                    cache = (
                        loaded = true,
                        data = cached.data_path,
                        metadata = cached.metadata_path,
                        load_time = cached.load_time,
                    ),
                )
            elseif !rebuild_cache && cache_exists != metadata_exists
                error(
                    "The FE-WFEM-GBMS cache is incomplete. " *
                    "Set rebuild_gbms_cache=true to replace it.",
                )
            elseif rebuild_cache && (cache_exists || metadata_exists)
                verbose &&
                    println("      rebuilding the FE-WFEM-GBMS CSV cache by explicit request ...")
            else
                verbose &&
                    println("      no FE-WFEM-GBMS CSV cache found; this reference will be computed once ...")
            end
        end

        verbose && println("      running the validated run_twisted_highomega_probe (reusing existing code, no reimplementation) ...")
        probe_timed = @timed run_twisted_highomega_probe(
            element_type = :Pri6,
            n_layers = 3,
            reduction = :gbms,
            cable_thickness = 1e-4,
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            n_freq = 200,
            nfixed = 200,
            nev = 120,
            show_gui = show_gui,
            save_fig = true,
        )
        probe = probe_timed.value
        full_cell_dof = size(probe.full_cell.K, 1)
        full_master_dof = length(probe.full_cell.master)
        full_internal_dof = length(probe.full_cell.dofI)
        reduced_cell = probe.reduction.cell
        reduced_cell_dof = size(reduced_cell.K, 1)
        reduction_metadata = (
            setup_time = probe.reduction.setup_time,
            nfixed = probe.reduction.nfixed,
            fmax = probe.reduction.fmax,
        )
        reduction_time = probe.reduction.setup_time
        build_time = 0.0
        build_bytes = 0
        reduction_bytes = 0

        verbose && @printf(
            "      FE cell %d DOF -> GBMS %d DOF; extracting dispersion via dispersion_points ...\n",
            full_cell_dof, reduced_cell_dof,
        )
        points = dispersion_points(probe.dispersion; ve_min = velocity_min, ve_max = velocity_max)
        rows = gbms_rows_from_points(points, frequency_grid)
        isempty(rows) &&
            error("run_twisted_highomega_probe returned no finite dispersion point.")
        wfem_result = inverse_wfem_result_from_rows(
            "FE-WFEM reduced GBMS",
            rows,
            frequency_grid;
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
            elapsed = probe_timed.time,
            bytes = probe_timed.bytes,
        )
        dispersion_time = max(probe_timed.time - reduction_time, 0.0)
        dispersion_bytes = probe_timed.bytes
        total_time = time() - total_start
        total_bytes = build_bytes + reduction_bytes + dispersion_bytes
        cache_files = if cache_path === nothing
            (
                loaded = false,
                data = nothing,
                metadata = nothing,
                load_time = 0.0,
            )
        else
            cache_metadata = merge(
                cache_specification,
                (
                    n_points = length(wfem_result.rows),
                    max_branch = maximum(row.branch for row in wfem_result.rows),
                    a = Float64(reduced_cell.params.a),
                    cs = Float64(reduced_cell.params.cs),
                    retained_boundary_dof = length(reduced_cell.dofL),
                    full_cell_dof = full_cell_dof,
                    full_master_dof = full_master_dof,
                    full_internal_dof = full_internal_dof,
                    reduced_cell_dof = reduced_cell_dof,
                    reduction_setup_time = Float64(reduction_metadata.setup_time),
                    reduction_nfixed = reduction_metadata.nfixed,
                    reduction_fmax = Float64(reduction_metadata.fmax),
                    assembly_time = build_time,
                    reduction_time = reduction_time,
                    dispersion_time = dispersion_time,
                    total_time = total_time,
                    assembly_bytes = build_bytes,
                    reduction_bytes = reduction_bytes,
                    dispersion_bytes = dispersion_bytes,
                    total_bytes = total_bytes,
                ),
            )
            files = save_fe_wfem_gbms_cache(
                String(cache_path),
                wfem_result,
                cache_metadata,
            )
            verbose && println("      saved reusable FE-WFEM-GBMS reference: ", files.data)
            (
                loaded = false,
                data = files.data,
                metadata = files.metadata,
                load_time = 0.0,
            )
        end
        reduced_cell = nothing
        GC.gc()
        return (
            cloud = wfem_result.cloud,
            curves = wfem_result.curves,
            dispersion = wfem_result.dispersion,
            reduced_cell = nothing,
            reference = reference,
            contact_reference = contact_reference,
            full_cell_dof = full_cell_dof,
            full_master_dof = full_master_dof,
            full_internal_dof = full_internal_dof,
            reduced_cell_dof = reduced_cell_dof,
            reduction = reduction_metadata,
            timings = (
                assembly = build_time,
                reduction = reduction_time,
                dispersion = dispersion_time,
                total = total_time,
            ),
            elapsed = total_time,
            bytes = total_bytes,
            cache = cache_files,
        )
    end

# 3. APPENDIX-G RELATIVE ERROR

    function reference_curve_segments(curves)
        omega_1 = Float64[]
        omega_2 = Float64[]
        velocity_1 = Float64[]
        velocity_2 = Float64[]
        kR0_1 = Float64[]
        kR0_2 = Float64[]

        for curve in curves
            for index in eachindex(curve.Omega)
                point = (curve.Omega[index],
                        curve.velocity[index],
                        curve.kR0[index])
                all(isfinite, point) || continue
                push!(omega_1, point[1])
                push!(omega_2, point[1])
                push!(velocity_1, point[2])
                push!(velocity_2, point[2])
                push!(kR0_1, point[3])
                push!(kR0_2, point[3])

                index == lastindex(curve.Omega) && continue
                next_point = (curve.Omega[index + 1],
                            curve.velocity[index + 1],
                            curve.kR0[index + 1])
                all(isfinite, next_point) || continue
                push!(omega_1, point[1])
                push!(omega_2, next_point[1])
                push!(velocity_1, point[2])
                push!(velocity_2, next_point[2])
                push!(kR0_1, point[3])
                push!(kR0_2, next_point[3])
            end
        end
        isempty(omega_1) && error("The FE-WFEM-GBMS reference has no finite branch.")
        return (; omega_1, omega_2, velocity_1, velocity_2, kR0_1, kR0_2)
    end

    function appendix_g_error(candidate, reference_curves;
                            omega_floor::Real = 0.02,
                            velocity_floor::Real = 0.05,
                            wavenumber_floor::Real = 0.05,
                            wavenumber_weight::Real = 0.0)
        isempty(candidate.Omega) && error("The candidate cloud is empty.")
        segments = reference_curve_segments(reference_curves)
        errors = fill(NaN, length(candidate.Omega))
        counterparts = fill(0, length(candidate.Omega))
        matched_Omega = fill(NaN, length(candidate.Omega))
        matched_velocity = fill(NaN, length(candidate.Omega))
        matched_kR0 = fill(NaN, length(candidate.Omega))

        # Appendix G defines i on the proposed model and j on the FE reference.
        # Projecting i onto continuous FE branch segments removes the artificial
        # error caused by the different SAFE-k and WFEM-frequency sampling grids.
        # The Appendix-G metric only compares omega and energy velocity; k is kept
        # as an optional tie-breaker and is disabled by default.
        for candidate_index in eachindex(candidate.Omega)
            omega_i = candidate.Omega[candidate_index]
            velocity_i = candidate.velocity[candidate_index]
            kR0_i = candidate.kR0[candidate_index]
            omega_scale = max(abs(omega_i), omega_floor)
            velocity_scale = max(abs(velocity_i), velocity_floor)
            wavenumber_scale = max(abs(kR0_i), wavenumber_floor)

            best_score = Inf
            best_error = Inf
            best_segment = 0
            best_omega = NaN
            best_velocity = NaN
            best_kR0 = NaN

            for segment in eachindex(segments.omega_1)
                a_omega = (segments.omega_1[segment] - omega_i) / omega_scale
                a_velocity =
                    (segments.velocity_1[segment] - velocity_i) / velocity_scale
                a_kR0 = wavenumber_weight *
                        (segments.kR0_1[segment] - kR0_i) / wavenumber_scale
                b_omega =
                    (segments.omega_2[segment] - segments.omega_1[segment]) /
                    omega_scale
                b_velocity =
                    (segments.velocity_2[segment] -
                    segments.velocity_1[segment]) / velocity_scale
                b_kR0 = wavenumber_weight *
                        (segments.kR0_2[segment] - segments.kR0_1[segment]) /
                        wavenumber_scale
                denominator = b_omega^2 + b_velocity^2 + b_kR0^2
                interpolation = denominator > eps(Float64) ?
                                clamp(-(a_omega * b_omega +
                                        a_velocity * b_velocity +
                                        a_kR0 * b_kR0) / denominator, 0.0, 1.0) :
                                0.0

                omega_j = segments.omega_1[segment] +
                        interpolation *
                        (segments.omega_2[segment] -
                        segments.omega_1[segment])
                velocity_j = segments.velocity_1[segment] +
                            interpolation *
                            (segments.velocity_2[segment] -
                            segments.velocity_1[segment])
                kR0_j = segments.kR0_1[segment] +
                        interpolation *
                        (segments.kR0_2[segment] -
                        segments.kR0_1[segment])
                omega_error =
                    abs(omega_i - omega_j) / max(abs(omega_j), omega_floor)
                velocity_error =
                    abs(velocity_i - velocity_j) /
                    max(abs(velocity_j), velocity_floor)
                wavenumber_error =
                    abs(kR0_i - kR0_j) / max(abs(kR0_j), wavenumber_floor)
                score = omega_error^2 + velocity_error^2 +
                        (wavenumber_weight * wavenumber_error)^2

                if score < best_score
                    best_score = score
                    best_error = max(omega_error, velocity_error)
                    best_segment = segment
                    best_omega = omega_j
                    best_velocity = velocity_j
                    best_kR0 = kR0_j
                end
            end

            errors[candidate_index] = best_error
            counterparts[candidate_index] = best_segment
            matched_Omega[candidate_index] = best_omega
            matched_velocity[candidate_index] = best_velocity
            matched_kR0[candidate_index] = best_kR0
        end

        return (
            error = errors,
            counterpart = counterparts,
            cloud = candidate,
            reference = (
                Omega = matched_Omega,
                kR0 = matched_kR0,
                velocity = matched_velocity,
            ),
        )
    end

    function error_summary(values)
        finite_values = filter(isfinite, values)
        isempty(finite_values) &&
            return (median = NaN, p95 = NaN, maximum = NaN)
        return (
            median = median(finite_values),
            p95 = quantile(finite_values, 0.95),
            maximum = maximum(finite_values),
        )
    end

# 4. FIGURES

    function draw_cloud!(axis, cloud, color;
                        marker = :circle,
                        markersize::Real = 3.0,
                        alpha::Real = 0.75,
                        coordinates::Symbol)
        x = coordinates === :dispersion ? cloud.kR0 : cloud.Omega
        y = coordinates === :dispersion ? cloud.Omega : cloud.velocity
        return scatter!(axis, x, y;
                        color = (color, alpha),
                        marker = marker,
                        markersize = markersize,
                        label = cloud.name)
    end

    function plot_cloud_comparison(clouds;
                                coordinates::Symbol,
                                savepath::AbstractString,
                                Omega_max::Real,
                                kR0_max::Real,
                                velocity_max::Real)
        coordinates in (:dispersion, :velocity) ||
            error("coordinates must be :dispersion or :velocity.")
        title = coordinates === :dispersion ?
                "Seven-wire dispersion: SAFE, beam WFEM and FE-WFEM-GBMS" :
                "Seven-wire energy velocity: SAFE, beam WFEM and FE-WFEM-GBMS"
        xlabel = coordinates === :dispersion ? L"kR_0" : L"\Omega = \omega R_0/c_s"
        ylabel = coordinates === :dispersion ? L"\Omega = \omega R_0/c_s" : L"v_e/c_s"
        colors = (:dodgerblue3, :darkorange2, :gray25)
        markers = (:circle, :cross, :utriangle)

        figure = Figure(size = (1450, 1080), fontsize = 14)
        overlay = Axis(figure[1, 1:3], xlabel = xlabel, ylabel = ylabel, title = title)
        for index in eachindex(clouds)
            draw_cloud!(overlay, clouds[index], colors[index];
                        marker = markers[index],
                        markersize = index == 3 ? 4.0 : 2.8,
                        alpha = index == 3 ? 0.45 : 0.72,
                        coordinates = coordinates)
        end
        Legend(
            figure[2, 1:3],
            overlay;
            orientation = :horizontal,
            framevisible = false,
            tellheight = true,
        )

        individual_axes = Axis[]
        for index in eachindex(clouds)
            axis = Axis(figure[3, index],
                        xlabel = xlabel,
                        ylabel = index == 1 ? ylabel : "",
                        title = clouds[index].name)
            draw_cloud!(axis, clouds[index], colors[index];
                        marker = markers[index],
                        markersize = 3.0,
                        alpha = 0.82,
                        coordinates = coordinates)
            push!(individual_axes, axis)
        end

        all_axes = vcat([overlay], individual_axes)
        for axis in all_axes
            if coordinates === :dispersion
                xlims!(axis, 0.0, kR0_max)
                ylims!(axis, 0.0, Omega_max)
            else
                xlims!(axis, 0.0, Omega_max)
                ylims!(axis, 0.0, velocity_max)
            end
        end
        linkxaxes!(individual_axes...)
        linkyaxes!(individual_axes...)
        rowgap!(figure.layout, 20)
        mkpath(dirname(savepath))
        save(savepath, figure)
        println("saved ", savepath)
        return figure
    end

    function plot_appendix_g_errors(clouds, errors;
                                    savepath::AbstractString,
                                    Omega_max::Real,
                                    velocity_max::Real,
                                    color_max_percent::Real = 20.0)
        length(clouds) == 2 ||
            error("The Appendix-G figure expects SAFE and Beam-spring WFEM only.")
        figure = Figure(size = (1100, 500), fontsize = 14)
        plots = Any[]
        axes = Axis[]
        for index in eachindex(clouds)
            axis = Axis(
                figure[1, index],
                xlabel = L"\Omega = \omega R_0/c_s",
                ylabel = index == 1 ? L"v_e/c_s" : "",
                title = clouds[index].name,
            )
            values = 100 .* errors[index]
            plot = scatter!(
                axis,
                clouds[index].Omega,
                clouds[index].velocity;
                color = values,
                colorrange = (0.0, color_max_percent),
                colormap = :turbo,
                markersize = 3.2,
            )
            xlims!(axis, 0.0, Omega_max)
            ylims!(axis, 0.0, velocity_max)
            push!(plots, plot)
            push!(axes, axis)
        end
        linkxaxes!(axes...)
        linkyaxes!(axes...)
        Colorbar(figure[1, 3], plots[1];
                label = "Relative error (%)")
        Label(figure[0, 1:2],
            "Relative error against the FE-WFEM reduced GBMS reference";
            fontsize = 18)
        mkpath(dirname(savepath))
        save(savepath, figure)
        println("saved ", savepath)
        return figure
    end

    function comparison_timing_rows(safe, beam_wfem, fe_wfem;
                                    beam_setup_time::Real)
        fe_setup = fe_wfem.timings.assembly + fe_wfem.timings.reduction
        return (
            (
                name = "Beam-spring SAFE",
                setup = 0.0,
                dispersion = safe.elapsed,
                total = safe.elapsed,
            ),
            (
                name = "Beam-spring WFEM",
                setup = Float64(beam_setup_time),
                dispersion = beam_wfem.elapsed,
                total = Float64(beam_setup_time) + beam_wfem.elapsed,
            ),
            (
                name = "FE-WFEM-GBMS",
                setup = fe_setup,
                dispersion = fe_wfem.timings.dispersion,
                total = fe_wfem.timings.total,
            ),
        )
    end

    function plot_computation_times(rows; savepath::AbstractString)
        totals = [row.total for row in rows]
        positive_times = filter(>(0.0), totals)
        isempty(positive_times) && error("No positive computation time is available.")
        lower = max(minimum(positive_times) / 3, 1.0e-4)
        upper = maximum(positive_times) * 2
        tick_exponents = floor(Int, log10(lower)):ceil(Int, log10(upper))
        tick_values = 10.0 .^ collect(tick_exponents)
        tick_labels = [
            value >= 1.0 ? @sprintf("%.0f", value) : @sprintf("%.4g", value)
            for value in tick_values
        ]

        figure = Figure(size = (1050, 600), fontsize = 14)
        axis = Axis(
            figure[1, 1],
            xticks = (1:length(rows), [row.name for row in rows]),
            ylabel = "Computation time [s]",
            title = "Seven-wire dispersion computation time",
            yscale = log10,
            yticks = (tick_values, tick_labels),
        )
        colors = (:dodgerblue3, :darkorange2, :gray25)
        for index in eachindex(rows)
            lines!(axis, [index, index], [lower, totals[index]];
                color = colors[index], linewidth = 8)
            scatter!(axis, [index], [totals[index]];
                    color = colors[index], markersize = 16)
            text!(axis, index, totals[index];
                text = @sprintf("%.3g s", totals[index]),
                align = (:center, :bottom),
                offset = (0, 9))
        end
        xlims!(axis, 0.55, length(rows) + 0.45)
        ylims!(axis, lower, upper)

        table = GridLayout()
        figure[2, 1] = table
        headers = ("Method", "Setup [s]", "Dispersion [s]", "Total [s]")
        for column in eachindex(headers)
            Label(table[1, column], headers[column];
                fontsize = 14,
                font = :bold,
                halign = column == 1 ? :left : :right)
        end
        for (index, row) in enumerate(rows)
            values = (
                row.name,
                @sprintf("%.3f", row.setup),
                @sprintf("%.3f", row.dispersion),
                @sprintf("%.3f", row.total),
            )
            for column in eachindex(values)
                Label(table[index + 1, column], values[column];
                    fontsize = 14,
                    halign = column == 1 ? :left : :right)
            end
        end
        mkpath(dirname(savepath))
        save(savepath, figure)
        println("saved ", savepath)
        return figure
    end

# 5. COMPLETE COMPARISON

    function print_three_method_summary(safe, beam_wfem, fe_wfem, errors;
                                        beam_setup_time::Real)
        timing_rows = comparison_timing_rows(
            safe,
            beam_wfem,
            fe_wfem;
            beam_setup_time = beam_setup_time,
        )
        println("\n[Seven-wire three-method comparison]")
        @printf("    %-28s %10s %12s %14s %12s\n",
                "Method", "points", "setup [s]", "dispersion [s]", "total [s]")
        point_counts = (
            length(safe.cloud.Omega),
            length(beam_wfem.cloud.Omega),
            length(fe_wfem.cloud.Omega),
        )
        for index in eachindex(timing_rows)
            row = timing_rows[index]
            @printf("    %-28s %10d %12.3f %14.3f %12.3f\n",
                    row.name, point_counts[index],
                    row.setup, row.dispersion, row.total)
        end

        println("\n    Appendix-G error against FE-WFEM reduced GBMS")
        @printf("    %-28s %12s %12s %12s\n",
                "Method", "median [%]", "p95 [%]", "max [%]")
        for index in eachindex(errors)
            summary = error_summary(errors[index])
            @printf("    %-28s %12.3f %12.3f %12.3f\n",
                    (safe.cloud, beam_wfem.cloud)[index].name,
                    100 * summary.median,
                    100 * summary.p95,
                    100 * summary.maximum)
        end

        @printf("\n    Beam-spring SAFE section DOF : %d\n", 42)
        @printf("    Beam-spring WFEM cell DOF    : %d (%d + %d boundaries)\n",
                size(beam_wfem.cell.K, 1),
                length(beam_wfem.cell.dofL),
                length(beam_wfem.cell.dofR))
        @printf("    FE cell assembled, not solved: %d DOF\n", fe_wfem.full_cell_dof)
        @printf("    FE-WFEM-GBMS solved DOF      : %d\n", fe_wfem.reduced_cell_dof)
        @printf("    FE GBMS setup time           : %.3f s\n",
                fe_wfem.reduction.setup_time)
        if fe_wfem.cache.loaded
            @printf("    GBMS CSV cache load time     : %.3f s\n",
                    fe_wfem.cache.load_time)
        else
            println("    GBMS CSV cache saved         : ", fe_wfem.cache.data)
        end
        return nothing
    end

    function run_beam_spring_wfem_fe_comparison(;
            params::StrandParams = StrandParams(),
            contact_half_width::Real = 3.6e-5,
            farfield::Bool = true,
            cable_thickness::Real = 1.0e-4,
            Omega_min::Real = 1.0e-6,
            Omega_max::Real = 2.0,
            n_freq::Int = 200,
            n_k::Int = 200,
            kR0_max::Real = 2.0,
            velocity_min::Real = 0.0,
            velocity_max::Real = 2.0,
            element_type::Symbol = :Pri6,
            n_layers::Int = 3,
            nfixed::Int = 200,
            nev::Int = 120,
            show_mesh_gui::Bool = false,
            show_figures::Bool = true,
            save_figures::Bool = true,
            verbose::Bool = true,
            output_directory::AbstractString =
                joinpath(@__DIR__, "figure", "beam_spring_wfem_fe"),
            gbms_cache_path::Union{Nothing, AbstractString} =
                joinpath(output_directory, "fe_wfem_gbms_reference.csv"),
            rebuild_gbms_cache::Bool = false)
        Omega_min < Omega_max || error("Omega_min must be lower than Omega_max.")
        n_freq >= 3 || error("At least three frequency samples are required.")
        n_k >= 3 || error("At least three wavenumber samples are required.")

        preflight = validate_beam_spring_wfem(
            params = params,
            contact_half_width = contact_half_width,
            farfield = farfield,
            cell_length = cable_thickness,
            verbose = verbose,
        )
        cell = preflight.cell
        normalized_wavenumbers =
            collect(range(1.0e-5, kR0_max; length = n_k))

        verbose && println("\n[1/3] Beam-spring SAFE")
        safe = safe_beam_cloud(
            params = params,
            contact_half_width = contact_half_width,
            farfield = farfield,
            normalized_wavenumbers = normalized_wavenumbers,
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
        )

        verbose && println("[2/3] Beam-spring WFEM (alvaro omega->k)")
        beam_frequency_grid =
            collect(range(Float64(Omega_min), Float64(Omega_max); length = n_freq))
        beam_wfem_result = inverse_wfem_result(
            "Beam-spring WFEM",
            cell,
            beam_frequency_grid;
            nev = min(nev, 2 * length(cell.dofL) - 2),
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
            verbose = verbose,
        )
        beam_wfem = merge(beam_wfem_result, (cell = cell,))

        verbose && println("[3/3] FE-WFEM reduced GBMS (no full FE dispersion)")
        fe_wfem = solve_fe_wfem_gbms(
            n_frequencies = n_freq,
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            element_type = element_type,
            n_layers = n_layers,
            cable_thickness = cable_thickness,
            nfixed = nfixed,
            nev = nev,
            show_gui = show_mesh_gui,
            verbose = verbose,
            kR0_max = kR0_max,
            velocity_min = velocity_min,
            velocity_max = velocity_max,
            cache_path = gbms_cache_path,
            rebuild_cache = rebuild_gbms_cache,
        )

        safe_match = appendix_g_error(safe.cloud, fe_wfem.curves)
        beam_wfem_match = appendix_g_error(beam_wfem.cloud, fe_wfem.curves)
        safe_error = safe_match.error
        beam_wfem_error = beam_wfem_match.error
        errors = (safe_error, beam_wfem_error)
        error_clouds = (safe_match.cloud, beam_wfem_match.cloud)
        clouds = (safe.cloud, beam_wfem.cloud, fe_wfem.cloud)
        timing_rows = comparison_timing_rows(
            safe,
            beam_wfem,
            fe_wfem;
            beam_setup_time = preflight.cell_setup_time,
        )

        figures = if save_figures || show_figures
            dispersion_path =
                joinpath(output_directory, "beam_spring_wfem_fe_dispersion.png")
            velocity_path =
                joinpath(output_directory, "beam_spring_wfem_fe_energy_velocity.png")
            error_path =
                joinpath(output_directory, "beam_spring_wfem_fe_relative_error.png")
            timing_path =
                joinpath(output_directory, "beam_spring_wfem_fe_computation_time.png")
            dispersion_figure = plot_cloud_comparison(
                clouds;
                coordinates = :dispersion,
                savepath = dispersion_path,
                Omega_max = Omega_max,
                kR0_max = kR0_max,
                velocity_max = velocity_max,
            )
            velocity_figure = plot_cloud_comparison(
                clouds;
                coordinates = :velocity,
                savepath = velocity_path,
                Omega_max = Omega_max,
                kR0_max = kR0_max,
                velocity_max = velocity_max,
            )
            error_figure = plot_appendix_g_errors(
                error_clouds,
                errors;
                savepath = error_path,
                Omega_max = Omega_max,
                velocity_max = velocity_max,
            )
            timing_figure = plot_computation_times(
                timing_rows;
                savepath = timing_path,
            )
            show_figures && display(dispersion_figure)
            show_figures && display(velocity_figure)
            show_figures && display(error_figure)
            show_figures && display(timing_figure)
            (
                dispersion = dispersion_figure,
                velocity = velocity_figure,
                relative_error = error_figure,
                computation_time = timing_figure,
            )
        else
            nothing
        end

        print_three_method_summary(
            safe,
            beam_wfem,
            fe_wfem,
            errors;
            beam_setup_time = preflight.cell_setup_time,
        )
        return (
            preflight = preflight,
            safe = safe,
            beam_wfem = beam_wfem,
            fe_wfem_gbms = fe_wfem,
            errors = (
                safe = safe_error,
                beam_wfem = beam_wfem_error,
            ),
            error_matches = (
                safe = safe_match,
                beam_wfem = beam_wfem_match,
            ),
            timings = timing_rows,
            figures = figures,
        )
    end

if abspath(PROGRAM_FILE) == @__FILE__
    comparison = run_beam_spring_wfem_fe_comparison()
end
 comparison = run_beam_spring_wfem_fe_comparison()