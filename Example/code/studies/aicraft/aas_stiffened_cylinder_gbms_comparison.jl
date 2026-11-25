using LinearAlgebra
import PeriodicStructures  # binding explicite du module pour l'acces qualifie
using SparseArrays
using Printf
using CairoMakie

isdefined(@__MODULE__, :main_wfe) ||
    include(joinpath(@__DIR__, "aas_stiffened_cylinder_wfe_frf.jl"))

const AAS_GBMS_FREQUENCIES = collect(10.0:1.0:1000.0)
const AAS_GBMS_SNAPSHOT_FREQUENCIES = collect(10.0:10.0:1000.0)

# =============================================================================
# 1. SIX-DOF CYCLIC SECTOR ADAPTER
# =============================================================================

function aas_sector_coordinate_transform(sector, nleft, nright, ninterior)
    nleft == nright || error("The cyclic interfaces have different sizes")
    nleft % 6 == 0 || error("Six shell DoFs per interface node are required")
    total = nleft + nright + ninterior
    transform = spzeros(Float64, total, total)
    left_rotation = rotation_about_x(first(sector.theta_positions))
    right_rotation = rotation_about_x(last(sector.theta_positions))

    for (offset, rotation) in ((0, left_rotation), (nleft, right_rotation))
        for node in 0:(div(nleft, 6) - 1), block in (0, 3),
            row in 1:3, column in 1:3
            transform[offset + 6node + block + row,
                      offset + 6node + block + column] = rotation[row, column]
        end
    end
    for dof in (nleft + nright + 1):total
        transform[dof, dof] = 1.0
    end
    return transform
end

function aas_cyclic_sector_cell(sector)
    dof_left_global = AASStiffenedCylinder.aas_node_dofs(sector.ind_BACK)
    dof_right_global = AASStiffenedCylinder.aas_node_dofs(sector.ind_FRONT)
    boundary = Set(vcat(dof_left_global, dof_right_global))
    dof_interior_global = [dof for dof in axes(sector.K, 1) if !(dof in boundary)]
    permutation = vcat(dof_left_global, dof_right_global, dof_interior_global)
    nleft = length(dof_left_global)
    nright = length(dof_right_global)
    ninterior = length(dof_interior_global)
    coordinate_transform = aas_sector_coordinate_transform(
        sector,
        nleft,
        nright,
        ninterior,
    )
    stiffness = canonical_sparse_matrix(
        adjoint(coordinate_transform) *
        (sector.K[permutation, permutation] * coordinate_transform),
    )
    mass = canonical_sparse_matrix(
        adjoint(coordinate_transform) *
        (sector.M[permutation, permutation] * coordinate_transform),
    )
    dof_left = collect(1:nleft)
    dof_right = collect(nleft + 1:nleft + nright)
    dof_interior = collect(nleft + nright + 1:nleft + nright + ninterior)
    master = vcat(dof_left, dof_right)
    stiffness_ii = stiffness[dof_interior, dof_interior]

    return (
        K = stiffness,
        M = mass,
        dofL = dof_left,
        dofR = dof_right,
        dofI = dof_interior,
        master = master,
        KMM = stiffness[master, master],
        MMM = mass[master, master],
        KMI = stiffness[master, dof_interior],
        KIM = stiffness[dof_interior, master],
        KII = stiffness_ii,
        MMI = mass[master, dof_interior],
        MIM = mass[dof_interior, master],
        MII = mass[dof_interior, dof_interior],
        KII_factor = factorize(stiffness_ii),
        params = (
            N = sector.sector_count,
            sector_angle = sector.sector_angle,
            dof_per_node = 6,
            dof_permutation = permutation,
            coordinate_transform = coordinate_transform,
            n_left = nleft,
            n_right = nright,
            n_internal = ninterior,
        ),
    )
end

function aas_reduced_bloch_matrix(cell, harmonic, sector_count)
    ninterface = length(cell.dofL)
    ninterior = length(cell.dofI)
    reduced_size = ninterface + ninterior
    phase = cis(2pi * harmonic / sector_count)
    rows = Int[]
    columns = Int[]
    values = ComplexF64[]

    for index in 1:ninterface
        push!(rows, cell.dofL[index])
        push!(columns, index)
        push!(values, 1.0 + 0.0im)
        push!(rows, cell.dofR[index])
        push!(columns, index)
        push!(values, phase)
    end
    for index in 1:ninterior
        push!(rows, cell.dofI[index])
        push!(columns, ninterface + index)
        push!(values, 1.0 + 0.0im)
    end
    return sparse(rows, columns, values, size(cell.K, 1), reduced_size)
end

function aas_enrich_orthonormal_basis(base, candidates; tolerance::Real = 1e-10)
    raw_basis = ComplexF64.(Matrix(base))
    base_factorization = qr(raw_basis)
    basis = Matrix(base_factorization.Q)[:, 1:size(raw_basis, 2)]
    isempty(candidates) && return basis
    candidate_matrix = hcat((ComplexF64.(candidate) for candidate in candidates)...)
    keep = [column for column in axes(candidate_matrix, 2)
            if norm(@view candidate_matrix[:, column]) > 1e-12]
    isempty(keep) && return basis
    normalized = candidate_matrix[:, keep]
    for column in axes(normalized, 2)
        normalized[:, column] ./= norm(@view normalized[:, column])
    end
    residual = normalized - basis * (adjoint(basis) * normalized)
    decomposition = svd(residual)
    isempty(decomposition.S) && return basis
    rank = count(>(Float64(tolerance) * decomposition.S[1]), decomposition.S)
    rank == 0 && return basis
    augmented = hcat(basis, decomposition.U[:, 1:rank])
    factorization = qr(augmented)
    return Matrix(factorization.Q)[:, 1:size(augmented, 2)]
end

function aas_override_gbms_bases(gbms, boundary_basis, interior_basis)
    return merge(gbms, (
        lcc = merge(gbms.lcc, (Psi_LR = boundary_basis,)),
        cb = merge(gbms.cb, (vectors = interior_basis,)),
    ))
end

function aas_cyclic_gbms_snapshots(cell, canonical_force, harmonics,
                                   frequencies, eta, sector_count)
    # La projection de Bloch est lineaire : Bᴴ((1+iη)K − ω²M)B =
    # (1+iη)(BᴴKB) − ω²(BᴴMB). La matrice de Bloch et les projections BᴴKB,
    # BᴴMB, Bᴴf ne dependent QUE de l'harmonique : elles sont hissees hors de
    # la boucle frequentielle. L'ancienne version refaisait le triple produit
    # sparse complet a CHAQUE (frequence, harmonique) — soit |freq|·|harm|
    # produits au lieu de |harm| (ex. 400 -> 4). L'ordre d'iteration
    # (frequence externe) et donc l'ordre des snapshots restent identiques.
    damping = 1 + im * eta
    projected = map(harmonics) do harmonic
        bloch = aas_reduced_bloch_matrix(cell, harmonic, sector_count)
        (
            bloch = bloch,
            K = canonical_sparse_matrix(adjoint(bloch) * (cell.K * bloch)),
            M = canonical_sparse_matrix(adjoint(bloch) * (cell.M * bloch)),
            force = adjoint(bloch) * canonical_force,
        )
    end
    snapshots = Vector{Vector{ComplexF64}}()
    for frequency in frequencies
        omega = 2pi * frequency
        for block in projected
            dynamic = canonical_sparse_matrix(
                damping .* block.K .- omega^2 .* block.M,
            )
            push!(snapshots, block.bloch * (dynamic \ block.force))
        end
    end
    return snapshots
end

function aas_snapshot_enriched_gbms(cell, gbms, snapshots)
    boundary_candidates = Vector{Vector{ComplexF64}}()
    for snapshot in snapshots
        push!(boundary_candidates, snapshot[cell.dofL])
        push!(boundary_candidates, snapshot[cell.dofR])
    end
    boundary_basis = aas_enrich_orthonormal_basis(
        gbms.lcc.Psi_LR,
        boundary_candidates,
    )
    zero_block = zeros(ComplexF64, size(boundary_basis))
    boundary_transform = [boundary_basis zero_block;
                          zero_block boundary_basis]
    constraint = -(cell.KII_factor \ (cell.KIM * boundary_transform))
    interior_candidates = Vector{Vector{ComplexF64}}()
    for snapshot in snapshots
        boundary_coordinates = vcat(
            adjoint(boundary_basis) * snapshot[cell.dofL],
            adjoint(boundary_basis) * snapshot[cell.dofR],
        )
        push!(interior_candidates,
              snapshot[cell.dofI] - constraint * boundary_coordinates)
    end
    interior_basis = aas_enrich_orthonormal_basis(
        gbms.cb.vectors,
        interior_candidates,
    )
    return aas_override_gbms_bases(gbms, boundary_basis, interior_basis)
end

# =============================================================================
# 2. CYCLIC-GBMS-LCC
# =============================================================================

function build_aas_cyclic_gbms_context(; params = aas_parameters(),
                                       nfixed::Integer = 240,
                                       n_bar::Real = 1.5,
                                       mac_threshold::Real = 0.6,
                                       snapshot_frequencies = AAS_GBMS_SNAPSHOT_FREQUENCIES,
                                       verbose::Bool = true)
    setup_start = time()
    sector = aas_build_cyclic_sector(; params = params, assemble = true)
    physical_cell = aas_cyclic_sector_cell(sector)
    gbms = PeriodicStructures.gbms_reduce_cell(
        physical_cell;
        nfixed = Int(nfixed),
        fmax = params.article.frequency_hz[2],
        n_bar = Float64(n_bar),
        mac_threshold = Float64(mac_threshold),
        cb_mode = :matrix_free_projected,
        verbose = verbose,
    )
    physical_force, physical_observation = sector_force_and_observation(sector)
    permutation = physical_cell.params.dof_permutation
    coordinate_transform = physical_cell.params.coordinate_transform
    canonical_force = adjoint(coordinate_transform) * physical_force[permutation]
    canonical_observation = transpose(coordinate_transform) *
                            physical_observation[permutation]
    loaded_sectors = (0, div(sector.sector_count, 4),
                      div(sector.sector_count, 2),
                      3 * div(sector.sector_count, 4))
    active_harmonics = [
        harmonic for harmonic in 0:(sector.sector_count - 1)
        if abs(sum(cis(-2pi * harmonic * loaded / sector.sector_count)
                   for loaded in loaded_sectors)) > 1e-10
    ]
    snapshots = aas_cyclic_gbms_snapshots(
        physical_cell,
        canonical_force,
        active_harmonics,
        Float64.(collect(snapshot_frequencies)),
        params.assumptions.eta,
        sector.sector_count,
    )
    enriched_gbms = aas_snapshot_enriched_gbms(physical_cell, gbms, snapshots)
    projection = aas_gbms_transformation(physical_cell, enriched_gbms)
    reduced_cell = aas_damped_wfe_cell(
        projection.cell;
        eta = params.assumptions.eta,
    )
    reduced_force = adjoint(projection.matrix) * canonical_force
    reduced_observation = transpose(projection.matrix) * canonical_observation

    # Blocs harmoniques stockes DENSES : ils sont de taille reduite (interface
    # GBMS + modes fixes) et la boucle FRF les re-factorise a chaque frequence
    # — le LU dense en place (solve_aas_cyclic_gbms) y est bien plus rapide
    # que le LU sparse UMFPACK (analyse symbolique refaite a chaque appel)
    # qu'imposait le stockage sparse historique. Valeurs strictement egales.
    blocks = NamedTuple[]
    for harmonic in active_harmonics
        bloch = aas_reduced_bloch_matrix(
            reduced_cell,
            harmonic,
            sector.sector_count,
        )
        load_factor = sum(cis(-2pi * harmonic * loaded / sector.sector_count)
                          for loaded in loaded_sectors) / sector.sector_count
        push!(blocks, (
            harmonic = harmonic,
            K = Matrix(adjoint(bloch) * reduced_cell.K * bloch),
            M = Matrix(adjoint(bloch) * reduced_cell.M * bloch),
            force = Vector(adjoint(bloch) * reduced_force .* load_factor),
            observation = Vector(transpose(bloch) * reduced_observation),
        ))
    end

    ninterface = length(reduced_cell.dofL)
    @printf("[AAS Cyclic-GBMS] sector=%d DoF | interface=%d -> %d -> %d | fixed=%d -> %d | snapshots=%d | setup %.2f s\n",
            size(physical_cell.K, 1), length(physical_cell.dofL),
            size(gbms.lcc.Psi_LR, 2), ninterface,
            size(gbms.cb.vectors, 2), length(reduced_cell.dofI),
            length(snapshots), time() - setup_start)
    return (
        blocks = blocks,
        sector = sector,
        physical_cell = physical_cell,
        gbms = enriched_gbms,
        core_gbms = gbms,
        reduced_cell = reduced_cell,
        setup_time = time() - setup_start,
    )
end

function solve_aas_cyclic_gbms(context, frequencies; progress_every::Integer = 0)
    frequency_hz = Float64.(collect(frequencies))
    displacement = Vector{ComplexF64}(undef, length(frequency_hz))
    mobility_db = Vector{Float64}(undef, length(frequency_hz))
    solve_time = Vector{Float64}(undef, length(frequency_hz))
    total_start = time()

    # Un seul espace de travail (dynamique + solution) sert a tous les blocs :
    # assemblage @. en place, lu! sur le buffer, ldiv! sur la solution, puis
    # produit d'observation NON conjugue accumule sans temporaire. L'ancienne
    # boucle allouait par (frequence, bloc) une matrice sparse (soustraction),
    # un LU UMFPACK complet et deux vecteurs — memes valeurs, juste plus lent.
    block_size = maximum(size(block.K, 1) for block in context.blocks)
    workspace = Matrix{ComplexF64}(undef, block_size, block_size)
    solution = Vector{ComplexF64}(undef, block_size)

    for (index, frequency) in enumerate(frequency_hz)
        omega = 2pi * frequency
        start = time()
        response = 0.0 + 0.0im
        for block in context.blocks
            nb = size(block.K, 1)
            dynamic = view(workspace, 1:nb, 1:nb)
            @. dynamic = block.K - omega^2 * block.M
            factor = lu!(dynamic)
            partial = view(solution, 1:nb)
            partial .= block.force
            ldiv!(factor, partial)
            observation = block.observation
            accumulator = zero(ComplexF64)
            @inbounds for i in 1:nb
                accumulator += observation[i] * partial[i]
            end
            response += accumulator
        end
        solve_time[index] = time() - start
        displacement[index] = response
        mobility_db[index] = aas_mobility_db(response, frequency)
        if index == 1 || index == length(frequency_hz) ||
           (progress_every > 0 && index % progress_every == 0)
            @printf("[AAS Cyclic-GBMS] %d/%d | f=%7.1f Hz | %.3f s\n",
                    index, length(frequency_hz), frequency, solve_time[index])
        end
    end
    return (
        frequency_hz = frequency_hz,
        displacement = displacement,
        mobility_db = mobility_db,
        solve_time = solve_time,
        total_time = time() - total_start,
    )
end

# =============================================================================
# 3. WFE-GBMS-LCC WITH FOUR-LOAD SYMMETRY PRESERVATION
# =============================================================================

function build_aas_wfe_gbms_symmetry_context(; params = aas_parameters(),
                                             nfixed::Integer = 240,
                                             n_bar::Real = 1.5,
                                             mac_threshold::Real = 0.6,
                                             verbose::Bool = true)
    setup_start = time()
    model = aas_build_cell(; params = params, assemble = true)
    physical_cell = aas_wfe_cell(model)
    gbms = PeriodicStructures.gbms_reduce_cell(
        physical_cell;
        nfixed = Int(nfixed),
        fmax = params.article.frequency_hz[2],
        n_bar = Float64(n_bar),
        mac_threshold = Float64(mac_threshold),
        cb_mode = :matrix_free_projected,
        verbose = verbose,
    )
    symmetry_basis, symmetry_orders = aas_cyclic_fourier_basis(params)
    symmetry_candidates = collect(eachcol(symmetry_basis))
    boundary_basis = aas_enrich_orthonormal_basis(
        gbms.lcc.Psi_LR,
        symmetry_candidates,
    )
    interior_basis = aas_enrich_orthonormal_basis(
        gbms.cb.vectors,
        symmetry_candidates,
    )
    symmetry_gbms = aas_override_gbms_bases(
        gbms,
        boundary_basis,
        interior_basis,
    )
    projection = aas_gbms_transformation(physical_cell, symmetry_gbms)
    reduced_cell = aas_damped_wfe_cell(
        projection.cell;
        eta = params.assumptions.eta,
    )
    source, observation, placement = aas_local_source_and_observation(model)
    permutation = physical_cell.params.dof_permutation
    force = adjoint(projection.matrix) * source[permutation]
    observation_reduced = transpose(projection.matrix) * observation[permutation]
    @printf("[AAS WFE-GBMS symmetry] cell=%d -> %d DoF | interface=%d -> %d -> %d | fixed=%d -> %d | orders=%s | setup %.2f s\n",
            size(physical_cell.K, 1), size(reduced_cell.K, 1),
            length(physical_cell.dofL), size(gbms.lcc.Psi_LR, 2),
            length(reduced_cell.dofL), size(gbms.cb.vectors, 2),
            length(reduced_cell.dofI), join(symmetry_orders, ","),
            time() - setup_start)
    return (
        model = model,
        physical_cell = physical_cell,
        gbms = symmetry_gbms,
        core_gbms = gbms,
        reduction = :gbms_lcc,
        cell = reduced_cell,
        transformation = projection.matrix,
        reflection = projection.reflection,
        reflection_error = projection.reflection_error,
        force = force,
        observation = observation_reduced,
        placement = placement,
        setup_time = time() - setup_start,
    )
end

# =============================================================================
# 4. CYCLIC-GBMS / WFE-GBMS TIMING WITHOUT FE
# =============================================================================

function save_aas_gbms_timing_plots(cyclic_gbms, wfe_gbms,
                                    setup_time, total_time;
                                    frf_output = joinpath(
                                        @__DIR__, "figure", "fig8",
                                        "aas_stiffened_cylinder_gbms_timing_frf.png",
                                    ),
                                    timing_output = joinpath(
                                        @__DIR__, "figure", "fig8",
                                        "aas_stiffened_cylinder_gbms_timing.png",
                                    ))
    frequency_min = min(first(cyclic_gbms.frequency_hz),
                        first(wfe_gbms.frequency_hz))
    frequency_max = max(last(cyclic_gbms.frequency_hz),
                        last(wfe_gbms.frequency_hz))
    if frequency_min == frequency_max
        frequency_min /= sqrt(10)
        frequency_max *= sqrt(10)
    end
    frf_figure = Figure(size = (1400, 850), backgroundcolor = :white)
    frf_axis = Axis(
        frf_figure[1, 1],
        xlabel = "Frequency [Hz]",
        ylabel = "Mobility [dB re 1 m/s/N]",
        title = "Stiffened cylinder - reduced FRFs without FE",
        xscale = log10,
        limits = ((frequency_min, frequency_max), nothing),
    )
    lines!(frf_axis, cyclic_gbms.frequency_hz, cyclic_gbms.mobility_db;
           color = :dodgerblue3, linewidth = 2.2,
           label = "Cyclic-GBMS-LCC")
    lines!(frf_axis, wfe_gbms.frequency_hz, wfe_gbms.mobility_db;
           color = :firebrick, linewidth = 2.2,
           label = "WFE-GBMS-LCC symmetry DSM-chain")
    axislegend(frf_axis; position = :rt)
    mkpath(dirname(frf_output))
    save(frf_output, frf_figure)

    method_positions = [1, 2]
    method_labels = ["Cyclic-GBMS\nLCC",
                     "WFE-GBMS-LCC symmetry\nDSM-chain"]
    method_colors = [:dodgerblue3, :firebrick]
    timing_series = (
        ("Setup", [setup_time.cyclic_gbms, setup_time.wfe_gbms]),
        ("Complete FRF", [cyclic_gbms.total_time, wfe_gbms.total_time]),
        ("Total", [total_time.cyclic_gbms, total_time.wfe_gbms]),
    )
    timing_figure = Figure(size = (1500, 650), backgroundcolor = :white)
    for (column, (title, values)) in enumerate(timing_series)
        axis = Axis(
            timing_figure[1, column],
            xlabel = "Method",
            ylabel = "Time [s]",
            title = title,
            xticks = (method_positions, method_labels),
        )
        barplot!(axis, method_positions, values;
                 color = method_colors, width = 0.65)
    end
    mkpath(dirname(timing_output))
    save(timing_output, timing_figure)
    return (frf = frf_output, timing = timing_output)
end

function main_gbms_timing(;
    frequencies = AAS_GBMS_FREQUENCIES,
    snapshot_frequencies = AAS_GBMS_SNAPSHOT_FREQUENCIES,
    params = aas_parameters(),
    nfixed_cyclic::Integer = 240,
    nfixed_wfe::Integer = 240,
    n_bar::Real = 1.5,
    mac_threshold::Real = 0.6,
    frf_output = joinpath(
        @__DIR__, "figure", "fig8",
        "aas_stiffened_cylinder_gbms_timing_frf.png",
    ),
    timing_output = joinpath(
        @__DIR__, "figure", "fig8",
        "aas_stiffened_cylinder_gbms_timing.png",
    ),
)
    frequency_hz = Float64.(collect(frequencies))
    isempty(frequency_hz) && error("The frequency vector is empty")
    snapshot_frequency_hz = Float64.(collect(snapshot_frequencies))
    isempty(snapshot_frequency_hz) &&
        error("The GBMS snapshot frequency vector is empty")
    progress_every = max(cld(length(frequency_hz), 20), 1)

    @printf("[AAS GBMS timing] %d frequencies | %.1f to %.1f Hz | FE skipped\n",
            length(frequency_hz), first(frequency_hz), last(frequency_hz))

    cyclic_context = build_aas_cyclic_gbms_context(
        ; params = params,
        nfixed = nfixed_cyclic,
        n_bar = n_bar,
        mac_threshold = mac_threshold,
        snapshot_frequencies = snapshot_frequency_hz,
    )
    cyclic_setup_time = cyclic_context.setup_time
    cyclic_gbms = solve_aas_cyclic_gbms(
        cyclic_context,
        frequency_hz;
        progress_every = progress_every,
    )
    cyclic_total_time = cyclic_setup_time + cyclic_gbms.total_time
    cyclic_context = nothing
    GC.gc()

    wfe_context = build_aas_wfe_gbms_symmetry_context(
        ; params = params,
        nfixed = nfixed_wfe,
        n_bar = n_bar,
        mac_threshold = mac_threshold,
    )
    wfe_setup_time = wfe_context.setup_time
    wfe_gbms = solve_aas_wfe_frf(
        wfe_context,
        frequency_hz;
        formulation = :chain,
        progress_every = progress_every,
    )
    wfe_total_time = wfe_setup_time + wfe_gbms.total_time

    @printf("\n%-36s %12s %12s %12s\n",
            "Method", "Setup [s]", "FRF [s]", "Total [s]")
    @printf("%-36s %12.3f %12.3f %12.3f\n",
            "Cyclic-GBMS-LCC", cyclic_setup_time,
            cyclic_gbms.total_time, cyclic_total_time)
    @printf("%-36s %12.3f %12.3f %12.3f\n",
            "WFE-GBMS-LCC symmetry DSM-chain", wfe_setup_time,
            wfe_gbms.total_time, wfe_total_time)
    figures = save_aas_gbms_timing_plots(
        cyclic_gbms,
        wfe_gbms,
        (cyclic_gbms = cyclic_setup_time, wfe_gbms = wfe_setup_time),
        (cyclic_gbms = cyclic_total_time, wfe_gbms = wfe_total_time);
        frf_output = frf_output,
        timing_output = timing_output,
    )
    @printf("[AAS GBMS timing] FRF plot: %s\n", figures.frf)
    @printf("[AAS GBMS timing] timing plot: %s\n", figures.timing)

    return (
        cyclic_gbms = cyclic_gbms,
        wfe_gbms = wfe_gbms,
        setup_time = (
            cyclic_gbms = cyclic_setup_time,
            wfe_gbms = wfe_setup_time,
        ),
        total_time = (
            cyclic_gbms = cyclic_total_time,
            wfe_gbms = wfe_total_time,
        ),
        frequency_hz = frequency_hz,
        snapshot_frequency_hz = snapshot_frequency_hz,
        figures = figures,
    )
end

# =============================================================================
# 5. COMPLETE FE / CYCLIC-GBMS / WFE-GBMS COMPARISON
# =============================================================================

function aas_relative_error(result, reference)
    return abs.(result.displacement .- reference.displacement) ./
           max.(abs.(reference.displacement), eps(Float64))
end

function save_aas_gbms_comparison(reference, cyclic_gbms, wfe_gbms;
                                  output = joinpath(
                                      @__DIR__,
                                      "figure",
                                      "fig8",
                                      "aas_stiffened_cylinder_gbms_comparison.png",
                                  ))
    figure = Figure(size = (1400, 1050), backgroundcolor = :white)
    response_axis = Axis(
        figure[1, 1],
        xlabel = "Frequency [Hz]",
        ylabel = "Mobility [dB re 1 m/s/N]",
        title = "Stiffened cylinder - complete GBMS comparison (enriched bases)",
        xscale = log10,
        limits = ((10.0, 1000.0), nothing),
    )
    lines!(response_axis, reference.frequency_hz, reference.mobility_db;
           color = :black, linewidth = 2.5, label = "Full FE")
    scatterlines!(response_axis, cyclic_gbms.frequency_hz,
                  cyclic_gbms.mobility_db;
                  color = :dodgerblue3, marker = :circle, linewidth = 2.0,
                  label = "Cyclic-GBMS-LCC")
    scatterlines!(response_axis, wfe_gbms.frequency_hz, wfe_gbms.mobility_db;
                  color = :firebrick, marker = :diamond, linewidth = 2.0,
                  label = "WFE-GBMS-LCC symmetry DSM-chain")
    axislegend(response_axis; position = :rt)

    error_axis = Axis(
        figure[2, 1],
        xlabel = "Frequency [Hz]",
        ylabel = "Complex relative error",
        xscale = log10,
        yscale = log10,
        limits = ((10.0, 1000.0), nothing),
    )
    scatterlines!(error_axis, cyclic_gbms.frequency_hz,
                  max.(aas_relative_error(cyclic_gbms, reference), eps(Float64));
                  color = :dodgerblue3, marker = :circle, linewidth = 1.8,
                  label = "Cyclic-GBMS-LCC")
    scatterlines!(error_axis, wfe_gbms.frequency_hz,
                  max.(aas_relative_error(wfe_gbms, reference), eps(Float64));
                  color = :firebrick, marker = :diamond, linewidth = 1.8,
                  label = "WFE-GBMS-LCC symmetry")
    axislegend(error_axis; position = :rt)
    mkpath(dirname(output))
    save(output, figure)
    return output
end

function main_gbms_comparison(;
    frequencies = AAS_GBMS_FREQUENCIES,
    snapshot_frequencies = AAS_GBMS_SNAPSHOT_FREQUENCIES,
    params = aas_parameters(),
    nfixed_cyclic::Integer = 240,
    nfixed_wfe::Integer = 240,
    n_bar::Real = 1.5,
    mac_threshold::Real = 0.6,
    fe_checkpoint = joinpath(
        @__DIR__,
        "figure",
        "fig8",
        "aas_stiffened_cylinder_fe_checkpoint.jls",
    ),
    output = joinpath(
        @__DIR__,
        "figure",
        "fig8",
        "aas_stiffened_cylinder_gbms_comparison.png",
    ),
)
    frequency_hz = Float64.(collect(frequencies))
    isempty(frequency_hz) && error("The frequency vector is empty")
    snapshot_frequency_hz = Float64.(collect(snapshot_frequencies))
    isempty(snapshot_frequency_hz) && error("The GBMS snapshot frequency vector is empty")

    fe_setup_start = time()
    full_model = aas_build_full_model(; params = params, assemble = true)
    loadcase = aas_load_and_observation(full_model)
    fe_setup_time = time() - fe_setup_start
    fe = solve_aas_fe_frf(full_model, loadcase, frequency_hz;
                          progress_every = 1,
                          checkpoint = fe_checkpoint)
    full_model = nothing
    loadcase = nothing
    GC.gc()

    cyclic_context = build_aas_cyclic_gbms_context(
        ; params = params,
        nfixed = nfixed_cyclic,
        n_bar = n_bar,
        mac_threshold = mac_threshold,
        snapshot_frequencies = snapshot_frequency_hz,
    )
    reduced_progress_every = max(cld(length(frequency_hz), 20), 1)
    cyclic_gbms = solve_aas_cyclic_gbms(
        cyclic_context,
        frequency_hz;
        progress_every = reduced_progress_every,
    )
    cyclic_setup_time = cyclic_context.setup_time
    cyclic_context = nothing
    GC.gc()

    wfe_context = build_aas_wfe_gbms_symmetry_context(
        ; params = params,
        nfixed = nfixed_wfe,
        n_bar = n_bar,
        mac_threshold = mac_threshold,
    )
    wfe_gbms = solve_aas_wfe_frf(
        wfe_context,
        frequency_hz;
        formulation = :chain,
        progress_every = reduced_progress_every,
    )
    wfe_setup_time = wfe_context.setup_time

    cyclic_error = aas_relative_error(cyclic_gbms, fe)
    wfe_error = aas_relative_error(wfe_gbms, fe)
    fe_total = fe_setup_time + fe.total_time
    cyclic_total = cyclic_setup_time + cyclic_gbms.total_time
    wfe_total = wfe_setup_time + wfe_gbms.total_time
    cyclic_frf_reduction = 100 * (1 - cyclic_gbms.total_time / fe.total_time)
    wfe_frf_reduction = 100 * (1 - wfe_gbms.total_time / fe.total_time)
    cyclic_total_reduction = 100 * (1 - cyclic_total / fe_total)
    wfe_total_reduction = 100 * (1 - wfe_total / fe_total)
    @printf("\n%-30s %10s %10s %10s %12s %14s %12s\n",
            "Method", "Setup [s]", "FRF [s]", "Total [s]",
            "FRF red. [%]", "Total red. [%]", "max error")
    @printf("%-30s %10.3f %10.3f %10.3f %12.1f %14.1f %12s\n",
            "Full FE", fe_setup_time, fe.total_time, fe_total, 0.0, 0.0, "-")
    @printf("%-30s %10.3f %10.3f %10.3f %12.1f %14.1f %12.3e\n",
            "Cyclic-GBMS-LCC", cyclic_setup_time, cyclic_gbms.total_time,
            cyclic_total, cyclic_frf_reduction, cyclic_total_reduction,
            maximum(cyclic_error))
    @printf("%-30s %10.3f %10.3f %10.3f %12.1f %14.1f %12.3e\n",
            "WFE-GBMS-LCC symmetry", wfe_setup_time, wfe_gbms.total_time,
            wfe_total, wfe_frf_reduction, wfe_total_reduction,
            maximum(wfe_error))

    figure = save_aas_gbms_comparison(fe, cyclic_gbms, wfe_gbms; output = output)
    @printf("[AAS GBMS comparison] output: %s\n", figure)
    return (
        fe = fe,
        cyclic_gbms = cyclic_gbms,
        wfe_gbms = wfe_gbms,
        setup_time = (
            fe = fe_setup_time,
            cyclic_gbms = cyclic_setup_time,
            wfe_gbms = wfe_setup_time,
        ),
        fe_checkpoint = fe_checkpoint,
        snapshot_frequency_hz = snapshot_frequency_hz,
        figure = figure,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    Base.invokelatest(main_gbms_timing)
end
