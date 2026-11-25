using LinearAlgebra
using SparseArrays
using Printf
using Serialization
using CairoMakie

isdefined(@__MODULE__, :AASStiffenedCylinder) ||
    include(joinpath(@__DIR__, "aas_stiffened_cylinder.jl"))
using .AASStiffenedCylinder

# =============================================================================
# 1. FULL FE MOBILITY
# =============================================================================

const AAS_FE_CHECKPOINT_VERSION = 1

function aas_elapsed_string(seconds::Real)
    total_seconds = max(round(Int, seconds), 0)
    hours, remainder = divrem(total_seconds, 3600)
    minutes, seconds_left = divrem(remainder, 60)
    return hours > 0 ?
           @sprintf("%dh %02dm %02ds", hours, minutes, seconds_left) :
           @sprintf("%dm %02ds", minutes, seconds_left)
end

function aas_solve_umfpack_frequency(stiffness, mass, omega_squared, force)
    dynamic_stiffness = stiffness - omega_squared .* mass
    factorization = lu(dynamic_stiffness)
    solution = factorization \ force

    finalize(factorization.numeric)
    finalize(factorization.symbolic)
    return solution
end

function aas_write_fe_checkpoint(path, model, frequency_hz, eta, completed,
                                 displacement, mobility_db, solve_time,
                                 total_time)
    state = (
        version = AAS_FE_CHECKPOINT_VERSION,
        params = model.params,
        matrix_size = size(model.K),
        matrix_nnz = (nnz(model.K), nnz(model.M)),
        eta = Float64(eta),
        frequency_hz = copy(frequency_hz),
        completed = completed,
        displacement = copy(@view displacement[1:completed]),
        mobility_db = copy(@view mobility_db[1:completed]),
        solve_time = copy(@view solve_time[1:completed]),
        total_time = total_time,
    )
    mkpath(dirname(path))
    temporary_path = path * ".tmp"
    serialize(temporary_path, state)
    mv(temporary_path, path; force = true)
    return nothing
end

function aas_read_fe_checkpoint(path, model, frequency_hz, eta)
    state = deserialize(path)
    state.version == AAS_FE_CHECKPOINT_VERSION ||
        error("The FE checkpoint version is incompatible")
    state.params == model.params ||
        error("The FE checkpoint belongs to different model parameters")
    state.matrix_size == size(model.K) ||
        error("The FE checkpoint belongs to a different matrix size")
    state.matrix_nnz == (nnz(model.K), nnz(model.M)) ||
        error("The FE checkpoint belongs to a different matrix pattern")
    state.eta == Float64(eta) ||
        error("The FE checkpoint uses a different damping factor")
    state.frequency_hz == frequency_hz ||
        error("The FE checkpoint uses a different frequency vector")
    0 <= state.completed <= length(frequency_hz) ||
        error("The FE checkpoint has an invalid completion index")
    return state
end

function solve_aas_fe_frf(model, loadcase, frequencies;
                          eta::Real = model.params.assumptions.eta,
                          progress_every::Integer = 25,
                          checkpoint = nothing,
                          checkpoint_every::Integer = 1,
                          gc_every::Integer = 5)
    model.K === nothing && error("The complete FE model must be assembled")
    frequency_hz = Float64.(collect(frequencies))
    isempty(frequency_hz) && error("The frequency vector is empty")
    all(>(0), frequency_hz) || error("All frequencies must be positive")
    checkpoint !== nothing && checkpoint_every < 1 &&
        error("checkpoint_every must be positive when checkpointing is enabled")

    mobility_db = Vector{Float64}(undef, length(frequency_hz))
    displacement = Vector{ComplexF64}(undef, length(frequency_hz))
    solve_time = Vector{Float64}(undef, length(frequency_hz))
    completed = 0
    accumulated_time = 0.0
    completed_time = 0.0

    if checkpoint !== nothing && isfile(checkpoint)
        state = aas_read_fe_checkpoint(checkpoint, model, frequency_hz, eta)
        completed = state.completed
        accumulated_time = state.total_time
        completed_time = accumulated_time
        copyto!(displacement, 1, state.displacement, 1, completed)
        copyto!(mobility_db, 1, state.mobility_db, 1, completed)
        copyto!(solve_time, 1, state.solve_time, 1, completed)
        @printf("[AAS FE] checkpoint resumed at %d/%d | accumulated %s\n",
                completed, length(frequency_hz),
                aas_elapsed_string(accumulated_time))
    end

    @printf("[AAS FE] complete sweep | %d frequencies | %.3f to %.3f Hz\n",
            length(frequency_hz), first(frequency_hz), last(frequency_hz))
    if completed == length(frequency_hz)
        println("[AAS FE] complete response loaded from checkpoint")
        return (
            frequency_hz = frequency_hz,
            displacement = displacement,
            mobility_db = mobility_db,
            solve_time = solve_time,
            total_time = accumulated_time,
        )
    end

    run_start = time()
    size(model.K, 1) <= typemax(Int32) ||
        error("The FE matrix is too large for Int32 sparse indices")
    nnz(model.K) <= typemax(Int32) && nnz(model.M) <= typemax(Int32) ||
        error("The FE matrix pattern is too large for Int32 sparse indices")
    stiffness = SparseMatrixCSC{ComplexF64, Int32}(model.K)
    stiffness.nzval .*= 1 + im * Float64(eta)
    mass = SparseMatrixCSC{ComplexF64, Int32}(model.M)
    force = loadcase.force
    println("[AAS FE] UMFPACK sparse indices: Int32")

    for index in (completed + 1):length(frequency_hz)
        frequency = frequency_hz[index]
        omega = 2pi * frequency
        start = time()
        solution = aas_solve_umfpack_frequency(
            stiffness,
            mass,
            omega^2,
            force,
        )
        solve_time[index] = time() - start
        displacement[index] = aas_observed_radial_displacement(solution, loadcase)
        mobility_db[index] = aas_mobility_db(displacement[index], frequency)

        elapsed = accumulated_time + time() - run_start
        completed_time = elapsed
        if checkpoint !== nothing &&
           (index == length(frequency_hz) || index % checkpoint_every == 0)
            aas_write_fe_checkpoint(
                checkpoint,
                model,
                frequency_hz,
                eta,
                index,
                displacement,
                mobility_db,
                solve_time,
                elapsed,
            )
        end

        gc_every > 0 && index % gc_every == 0 && GC.gc(false)

        if index == completed + 1 || index == length(frequency_hz) ||
           (progress_every > 0 && index % progress_every == 0)
            estimate_start = max(completed + 1, index - 19)
            recent_solve_time = @view solve_time[estimate_start:index]
            remaining = sum(recent_solve_time) / length(recent_solve_time) *
                        (length(frequency_hz) - index)
            @printf("[AAS FE] %d/%d | f=%8.3f Hz | mobility=%8.3f dB | step %.2f s | elapsed %s | ETA %s\n",
                    index, length(frequency_hz), frequency, mobility_db[index],
                    solve_time[index], aas_elapsed_string(elapsed),
                    aas_elapsed_string(remaining))
            flush(stdout)
        end
    end

    return (
        frequency_hz = frequency_hz,
        displacement = displacement,
        mobility_db = mobility_db,
        solve_time = solve_time,
        total_time = completed_time,
    )
end

# =============================================================================
# 2. FIGURE 8 OUTPUT
# =============================================================================

function save_aas_fe_frf(result;
                         output = joinpath(@__DIR__, "figure", "fig8",
                                           "aas_stiffened_cylinder_fe_frf.png"))
    figure = Figure(size = (1400, 850), backgroundcolor = :white)
    axis = Axis(figure[1, 1],
                xlabel = "Frequency [Hz]",
                ylabel = "Mobility [dB re 1 m/s/N]",
                title = "Stiffened cylinder — FE mobility",
                xscale = log10,
                limits = ((10.0, 1000.0), nothing))
    lines!(axis, result.frequency_hz, result.mobility_db,
           color = :firebrick, linewidth = 2.0, label = "FE - present model")
    axislegend(axis; position = :rt)
    mkpath(dirname(output))
    save(output, figure)
    return output
end

# =============================================================================
# 3. ENTRY POINT
# =============================================================================

function main(; frequencies = collect(10.0:1.0:1000.0),
              params = aas_parameters(),
              checkpoint = joinpath(
                  @__DIR__, "figure", "fig8",
                  "aas_stiffened_cylinder_fe_checkpoint.jls"),
              output = joinpath(@__DIR__, "figure", "fig8",
                                "aas_stiffened_cylinder_fe_frf.png"))
    @printf("[AAS FE] assembling the complete %d-cell model\n", params.article.cells)
    assembly_start = time()
    model = aas_build_full_model(; params = params, assemble = true)
    assembly_time = time() - assembly_start
    loadcase = aas_load_and_observation(model)
    summary = aas_model_summary(aas_build_cell(; params = params, assemble = false))
    @printf("[AAS FE] nodes=%d DoF=%d | assembly %.2f s\n",
            summary.full_nodes, summary.full_dof, assembly_time)

    result = solve_aas_fe_frf(
        model,
        loadcase,
        frequencies;
        checkpoint = checkpoint,
    )
    output = save_aas_fe_frf(result; output = output)
    @printf("[AAS FE] FRF %.2f s | mean solve %.3f s | output: %s\n",
            result.total_time, sum(result.solve_time) / length(result.solve_time), output)
    return (model = model, loadcase = loadcase, result = result,
            assembly_time = assembly_time, figure = output)
end

if abspath(PROGRAM_FILE) == @__FILE__
    Base.invokelatest(main)
end
