using LinearAlgebra
using SparseArrays
using Printf
using CairoMakie

isdefined(@__MODULE__, :solve_aas_fe_frf) ||
    include(joinpath(@__DIR__, "aas_stiffened_cylinder_fe_frf.jl"))

# =============================================================================
# 1. CYCLIC BLOCH REDUCTION OF THE COMPLETE FE MODEL
# =============================================================================

function rotation_about_x(angle)
    c = cos(angle)
    s = sin(angle)
    return [1.0 0.0 0.0; 0.0 c -s; 0.0 s c]
end

function cyclic_reduction_matrix(sector, harmonic::Integer)
    dof_left = AASStiffenedCylinder.aas_node_dofs(sector.ind_BACK)
    dof_right = AASStiffenedCylinder.aas_node_dofs(sector.ind_FRONT)
    dof_interior = AASStiffenedCylinder.aas_node_dofs(sector.ind_I)
    nboundary = length(dof_left)
    nreduced = nboundary + length(dof_interior)
    phase = cis(2pi * harmonic / sector.sector_count)
    rotation = rotation_about_x(sector.sector_angle)

    rows = Int[]
    columns = Int[]
    values = ComplexF64[]

    for index in eachindex(dof_left)
        push!(rows, dof_left[index])
        push!(columns, index)
        push!(values, 1.0 + 0.0im)
    end

    for pair in eachindex(sector.ind_BACK)
        row_base = 6 * (sector.ind_FRONT[pair] - 1)
        column_base = 6 * (pair - 1)
        for block in (0, 3), i in 1:3, j in 1:3
            value = phase * rotation[i, j]
            if value != 0.0
                push!(rows, row_base + block + i)
                push!(columns, column_base + block + j)
                push!(values, value)
            end
        end
    end

    for index in eachindex(dof_interior)
        push!(rows, dof_interior[index])
        push!(columns, nboundary + index)
        push!(values, 1.0 + 0.0im)
    end

    return sparse(rows, columns, values, size(sector.K, 1), nreduced)
end

function sector_force_and_observation(sector)
    params = sector.params
    article = params.article
    angular_nodes = sector.angular_nodes
    center = sector.center_angular_index
    node_id(ring) = ring * angular_nodes + center + 1
    force = zeros(ComplexF64, size(sector.K, 1))

    for (ring, weight) in AASStiffenedCylinder.aas_axial_interpolation(
            sector.x_positions, article.force_x)
        node = node_id(ring)
        force[6(node - 1) + 2] += params.assumptions.force_per_point * weight
    end

    observation = zeros(ComplexF64, size(sector.K, 1))
    for (ring, weight) in AASStiffenedCylinder.aas_axial_interpolation(
            sector.x_positions, article.observation_x)
        node = node_id(ring)
        observation[6(node - 1) + 2] += weight
    end
    return force, observation
end

function canonical_sparse_matrix(matrix)
    rows, columns, values = findnz(matrix)
    return sparse(rows, columns, values, size(matrix, 1), size(matrix, 2))
end

function build_cyclic_contexts(sector)
    force, observation = sector_force_and_observation(sector)
    sector.sector_count % 4 == 0 ||
        error("The four-force cyclic reference requires a sector count divisible by four")
    quarter = div(sector.sector_count, 4)
    loaded_sectors = (0, quarter, 2quarter, 3quarter)
    active_harmonics = [
        harmonic for harmonic in 0:(sector.sector_count - 1)
        if abs(sum(cis(-2pi * harmonic * sector_index / sector.sector_count)
                   for sector_index in loaded_sectors)) > 1e-10
    ]

    contexts = NamedTuple[]
    for harmonic in active_harmonics
        reduction = cyclic_reduction_matrix(sector, harmonic)
        load_factor = sum(cis(-2pi * harmonic * sector_index / sector.sector_count)
                          for sector_index in loaded_sectors) / sector.sector_count
        push!(contexts, (
            harmonic = harmonic,
            K = canonical_sparse_matrix(adjoint(reduction) * sector.K * reduction),
            M = canonical_sparse_matrix(adjoint(reduction) * sector.M * reduction),
            force = adjoint(reduction) * force .* load_factor,
            observation = transpose(reduction) * observation,
        ))
    end
    return contexts
end

# =============================================================================
# 2. CYCLIC FE FRF
# =============================================================================

function solve_aas_cyclic_frf(contexts, frequencies;
                              eta::Real = 0.01,
                              progress_every::Integer = 25)
    frequency_hz = Float64.(collect(frequencies))
    displacement = zeros(ComplexF64, length(frequency_hz))
    mobility_db = zeros(Float64, length(frequency_hz))
    solve_time = zeros(Float64, length(frequency_hz))
    start_total = time()

    for (index, frequency) in enumerate(frequency_hz)
        omega = 2pi * frequency
        start = time()
        response = 0.0 + 0.0im
        for context in contexts
            dynamic_stiffness = (1 + im * Float64(eta)) .* context.K -
                                omega^2 .* context.M
            solution = dynamic_stiffness \ context.force
            response += sum(context.observation .* solution)
        end
        solve_time[index] = time() - start
        displacement[index] = response
        mobility_db[index] = aas_mobility_db(response, frequency)

        if index == 1 || index == length(frequency_hz) ||
           (progress_every > 0 && index % progress_every == 0)
            @printf("[AAS cyclic FE] %d/%d | f=%8.3f Hz | mobility=%8.3f dB | %.2f s\n",
                    index, length(frequency_hz), frequency, mobility_db[index],
                    solve_time[index])
        end
    end

    return (
        frequency_hz = frequency_hz,
        displacement = displacement,
        mobility_db = mobility_db,
        solve_time = solve_time,
        total_time = time() - start_total,
        harmonics = [context.harmonic for context in contexts],
    )
end

# =============================================================================
# 3. FIGURE 8 AND OPTIONAL FULL-FE VALIDATION
# =============================================================================

function save_aas_cyclic_frf(cyclic_result;
                             full_result = nothing,
                             output = joinpath(@__DIR__, "figure", "fig8",
                                               "aas_stiffened_cylinder_cyclic_fe_frf.png"))
    rows = full_result === nothing ? 1 : 2
    figure = Figure(size = (1400, rows == 1 ? 850 : 1050), backgroundcolor = :white)
    axis = Axis(figure[1, 1],
                xlabel = "Frequency [Hz]",
                ylabel = "Mobility [dB re 1 m/s/N]",
                title = "Stiffened cylinder — cyclic mobility",
                xscale = log10,
                limits = ((10.0, 1000.0), nothing))
    if full_result !== nothing
        lines!(axis, full_result.frequency_hz, full_result.mobility_db,
               color = :black, linewidth = 2.5, label = "Full FE")
    end
    lines!(axis, cyclic_result.frequency_hz, cyclic_result.mobility_db,
           color = :dodgerblue3, linewidth = 2.0, linestyle = :dash,
           label = "Cyclic FE")
    axislegend(axis; position = :rt)

    if full_result !== nothing
        relative_error = abs.(cyclic_result.displacement .- full_result.displacement) ./
                         max.(abs.(full_result.displacement), eps(Float64))
        error_axis = Axis(figure[2, 1],
                          xlabel = "Frequency [Hz]",
                          ylabel = "Relative error",
                          xscale = log10,
                          yscale = log10,
                          limits = ((10.0, 1000.0), nothing))
        lines!(error_axis, cyclic_result.frequency_hz,
               max.(relative_error, eps(Float64)), color = :firebrick, linewidth = 1.8)
    end

    mkpath(dirname(output))
    save(output, figure)
    return output
end

# =============================================================================
# 4. ENTRY POINT
# =============================================================================

function main_cyclic(; frequencies = collect(10.0:1.0:1000.0),
                     params = aas_parameters(),
                     validate_full::Bool = false,
                     output = joinpath(@__DIR__, "figure", "fig8",
                                       "aas_stiffened_cylinder_cyclic_fe_frf.png"))
    sector_start = time()
    sector = aas_build_cyclic_sector(; params = params, assemble = true)
    contexts = build_cyclic_contexts(sector)
    setup_time = time() - sector_start
    @printf("[AAS cyclic FE] sector nodes=%d DoF=%d | reduced DoF=%d | harmonics=%s | setup %.2f s\n",
            size(sector.nodes, 1), size(sector.K, 1), size(first(contexts).K, 1),
            join([context.harmonic for context in contexts], ","), setup_time)

    cyclic_result = solve_aas_cyclic_frf(contexts, frequencies;
                                         eta = params.assumptions.eta)
    full_result = nothing
    if validate_full
        full_model = aas_build_full_model(; params = params, assemble = true)
        loadcase = aas_load_and_observation(full_model)
        full_result = solve_aas_fe_frf(full_model, loadcase, frequencies;
                                       eta = params.assumptions.eta)
        relative_error = abs.(cyclic_result.displacement .- full_result.displacement) ./
                         max.(abs.(full_result.displacement), eps(Float64))
        @printf("[AAS cyclic FE] validation relL2=%.3e | max=%.3e\n",
                norm(cyclic_result.displacement - full_result.displacement) /
                norm(full_result.displacement), maximum(relative_error))
    end

    figure = save_aas_cyclic_frf(cyclic_result;
                                 full_result = full_result,
                                 output = output)
    @printf("[AAS cyclic FE] FRF %.2f s | mean %.3f s/frequency | output: %s\n",
            cyclic_result.total_time,
            sum(cyclic_result.solve_time) / length(cyclic_result.solve_time), figure)
    return (sector = sector, contexts = contexts, cyclic = cyclic_result,
            full = full_result, setup_time = setup_time, figure = figure)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_cyclic()
end
