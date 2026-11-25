using LinearAlgebra
using SparseArrays
using Printf
using CairoMakie

isdefined(@__MODULE__, :main_cyclic) ||
    include(joinpath(@__DIR__, "aas_stiffened_cylinder_cyclic_frf.jl"))
using PeriodicStructures

# =============================================================================
# 1. GBMS-LCC REDUCTION OF THE AXIAL WFE CELL
# =============================================================================

function aas_physical_wfe_reflection(cell)
    nleft = length(cell.dofL)
    nleft % 6 == 0 || error("The WFE interface must contain six DoFs per node")
    return Diagonal(repeat(
        ComplexF64[-1, 1, 1, 1, -1, -1],
        div(nleft, 6),
    ))
end

function aas_gbms_transformation(cell, gbms;
                                 symmetry_complete::Bool = false,
                                 symmetry_tolerance::Real = 1e-10)
    psi_core = ComplexF64.(Matrix(gbms.lcc.Psi_LR))
    phi = ComplexF64.(Matrix(gbms.cb.vectors))
    reflection = aas_physical_wfe_reflection(cell)
    psi = if symmetry_complete
        symmetry_candidates = hcat(psi_core, reflection * psi_core)
        decomposition = svd(symmetry_candidates)
        cutoff = Float64(symmetry_tolerance) * maximum(decomposition.S)
        retained = findall(>(cutoff), decomposition.S)
        isempty(retained) &&
            error("Symmetry completion removed the complete LCC basis")
        decomposition.U[:, retained]
    else
        psi_core
    end

    nleft = length(cell.dofL)
    ninterface = size(psi, 2)
    nfixed = size(phi, 2)

    zeros_lr = zeros(eltype(psi), nleft, ninterface)
    boundary_basis = [psi zeros_lr; zeros_lr psi]
    constraint_basis = -(cell.KII_factor \ (cell.KIM * boundary_basis))
    transformation = [boundary_basis zeros(eltype(phi), 2nleft, nfixed);
                      constraint_basis phi]

    stiffness_projection = adjoint(transformation) * (cell.K * transformation)
    mass_projection = adjoint(transformation) * (cell.M * transformation)
    stiffness_hermitian_error = norm(stiffness_projection -
                                     adjoint(stiffness_projection)) /
                                max(norm(stiffness_projection), eps(Float64))
    mass_hermitian_error = norm(mass_projection - adjoint(mass_projection)) /
                           max(norm(mass_projection), eps(Float64))
    stiffness = sparse(0.5 .* (stiffness_projection + adjoint(stiffness_projection)))
    mass = sparse(0.5 .* (mass_projection + adjoint(mass_projection)))

    dof_left = collect(1:ninterface)
    dof_right = collect(ninterface + 1:2ninterface)
    master = vcat(dof_left, dof_right)
    dof_interior = collect(2ninterface + 1:2ninterface + nfixed)
    parameters = merge(gbms.cell.params, (
        n_left = ninterface,
        n_right = ninterface,
        ndof = size(stiffness, 1),
        lcc_n_lcc_core = size(psi_core, 2),
        lcc_n_lcc = ninterface,
        lcc_boundary_reduction_ratio = ninterface / nleft,
        lcc_symmetry_completed = symmetry_complete,
    ))
    reduced_cell = (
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
        KII = stiffness[dof_interior, dof_interior],
        MMI = mass[master, dof_interior],
        MIM = mass[dof_interior, master],
        MII = mass[dof_interior, dof_interior],
        KII_factor = factorize(stiffness[dof_interior, dof_interior]),
        params = parameters,
    )

    reduced_reflection = adjoint(psi) * reflection * psi
    reflection_error = norm(reflection * psi - psi * reduced_reflection) /
                       max(norm(psi), eps(Float64))

    return (
        matrix = transformation,
        boundary_basis = psi,
        cell = reduced_cell,
        reflection = reduced_reflection,
        reflection_error = reflection_error,
        core_interface_dof = size(psi_core, 2),
        stiffness_hermitian_error = stiffness_hermitian_error,
        mass_hermitian_error = mass_hermitian_error,
    )
end

function build_aas_wfe_context(; params = aas_parameters(),
                               nfixed::Integer = 240,
                               fmax::Real = params.article.frequency_hz[2],
                               n_bar::Real = 1.5,
                               mac_threshold::Real = 0.6,
                               symmetry_complete::Bool = false,
                               verbose::Bool = true)
    setup_start = time()
    model = aas_build_cell(; params = params, assemble = true)
    cell = aas_wfe_cell(model)
    gbms = PeriodicStructures.gbms_reduce_cell(
        cell;
        nfixed = Int(nfixed),
        fmax = Float64(fmax),
        n_bar = Float64(n_bar),
        mac_threshold = Float64(mac_threshold),
        cb_mode = :matrix_free_projected,
        verbose = verbose,
    )
    transformation = aas_gbms_transformation(
        cell,
        gbms;
        symmetry_complete = symmetry_complete,
    )
    reduced_cell = aas_damped_wfe_cell(
        transformation.cell;
        eta = params.assumptions.eta,
    )

    source, observation, placement = aas_local_source_and_observation(model)
    permutation = cell.params.dof_permutation
    force_reduced = adjoint(transformation.matrix) * source[permutation]
    observation_reduced = transpose(transformation.matrix) * observation[permutation]

    ninterface = length(reduced_cell.dofL)
    ninterior = length(reduced_cell.dofI)
    fixed_max_hz = isempty(gbms.cb.values) ? 0.0 :
                   sqrt(maximum(max.(real.(gbms.cb.values), 0.0))) / (2pi)
    @printf("[AAS WFE] physical cell=%d DoF | LCC core=%d | used=%d | fixed=%d (%.1f Hz) | setup %.2f s\n",
            size(cell.K, 1), transformation.core_interface_dof,
            ninterface, ninterior, fixed_max_hz, time() - setup_start)
    @printf("[AAS WFE] Hermitian residuals K=%.3e M=%.3e | reflection=%.3e\n",
            transformation.stiffness_hermitian_error,
            transformation.mass_hermitian_error,
            transformation.reflection_error)

    return (
        model = model,
        physical_cell = cell,
        gbms = gbms,
        reduction = :gbms_lcc,
        cell = reduced_cell,
        transformation = transformation.matrix,
        reflection = transformation.reflection,
        reflection_error = transformation.reflection_error,
        force = force_reduced,
        observation = observation_reduced,
        placement = placement,
        setup_time = time() - setup_start,
    )
end

function build_aas_exact_wfe_context(; params = aas_parameters())
    setup_start = time()
    model = aas_build_cell(; params = params, assemble = true)
    physical_cell = aas_wfe_cell(model)
    cell = aas_damped_wfe_cell(
        physical_cell;
        eta = params.assumptions.eta,
    )
    source, observation, placement = aas_local_source_and_observation(model)
    permutation = physical_cell.params.dof_permutation
    reflection = aas_physical_wfe_reflection(physical_cell)
    return (
        model = model,
        physical_cell = physical_cell,
        gbms = nothing,
        reduction = :none,
        cell = cell,
        transformation = nothing,
        reflection = reflection,
        reflection_error = 0.0,
        force = source[permutation],
        observation = observation[permutation],
        placement = placement,
        setup_time = time() - setup_start,
    )
end

function aas_cyclic_fourier_basis(params)
    ntheta = params.assumptions.circumferential_divisions
    sector_count = params.assumptions.stringer_count
    ntheta % sector_count == 0 ||
        error("The circumferential mesh is not compatible with the stringer sectors")
    sector_count % 4 == 0 ||
        error("The four-force load requires a sector count divisible by four")
    local_nodes = div(ntheta, sector_count)
    loaded_sectors = (0, div(sector_count, 4), div(sector_count, 2),
                      3div(sector_count, 4))
    active_harmonics = [
        harmonic for harmonic in 0:(sector_count - 1)
        if abs(sum(cis(-2pi * harmonic * sector / sector_count)
                   for sector in loaded_sectors)) > 1e-10
    ]
    dof_per_harmonic = 6 * local_nodes
    basis = zeros(ComplexF64, 6ntheta,
                  dof_per_harmonic * length(active_harmonics))
    sector_angle = 2pi / sector_count

    for (harmonic_index, harmonic) in enumerate(active_harmonics)
        column_offset = (harmonic_index - 1) * dof_per_harmonic
        for sector in 0:(sector_count - 1)
            phase = cis(2pi * harmonic * sector / sector_count) /
                    sqrt(sector_count)
            rotation = rotation_about_x(sector * sector_angle)
            for local_node in 0:(local_nodes - 1)
                node = sector * local_nodes + local_node
                row_offset = 6node
                local_offset = column_offset + 6local_node
                for block in (0, 3), row in 1:3, column in 1:3
                    basis[row_offset + block + row,
                          local_offset + block + column] =
                        phase * rotation[row, column]
                end
            end
        end
    end
    return basis, active_harmonics
end

function build_aas_cyclic_wfe_context(; params = aas_parameters())
    setup_start = time()
    model = aas_build_cell(; params = params, assemble = true)
    physical_cell = aas_wfe_cell(model)
    boundary_basis, active_harmonics = aas_cyclic_fourier_basis(params)
    nphysical_boundary = length(physical_cell.dofL)
    ninterface = size(boundary_basis, 2)
    ninterior = ninterface
    zero_block = zeros(ComplexF64, nphysical_boundary, ninterface)
    transformation = [boundary_basis zero_block zero_block;
                      zero_block boundary_basis zero_block;
                      zero_block zero_block boundary_basis]
    stiffness_action = physical_cell.K * transformation
    mass_action = physical_cell.M * transformation
    stiffness_projection = adjoint(transformation) * stiffness_action
    mass_projection = adjoint(transformation) * mass_action
    stiffness_invariance = norm(stiffness_action -
                                transformation * stiffness_projection) /
                           max(norm(stiffness_action), eps(Float64))
    mass_invariance = norm(mass_action - transformation * mass_projection) /
                      max(norm(mass_action), eps(Float64))
    stiffness = sparse(0.5 .* (stiffness_projection +
                               adjoint(stiffness_projection)))
    mass = sparse(0.5 .* (mass_projection + adjoint(mass_projection)))
    dof_left = collect(1:ninterface)
    dof_right = collect(ninterface + 1:2ninterface)
    master = vcat(dof_left, dof_right)
    dof_interior = collect(2ninterface + 1:2ninterface + ninterior)
    reduced_cell = (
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
        KII = stiffness[dof_interior, dof_interior],
        MMI = mass[master, dof_interior],
        MIM = mass[dof_interior, master],
        MII = mass[dof_interior, dof_interior],
        KII_factor = factorize(stiffness[dof_interior, dof_interior]),
        params = merge(physical_cell.params, (
            n_left = ninterface,
            n_right = ninterface,
            n_internal = ninterior,
            ndof = size(stiffness, 1),
            reduction = :cyclic_fourier,
            active_harmonics = Tuple(active_harmonics),
        )),
    )
    cell = aas_damped_wfe_cell(
        reduced_cell;
        eta = params.assumptions.eta,
    )
    source, observation, placement = aas_local_source_and_observation(model)
    permutation = physical_cell.params.dof_permutation
    force = adjoint(transformation) * source[permutation]
    observation_reduced = transpose(transformation) * observation[permutation]
    @printf("[AAS cyclic-WFE] active harmonics=%s | ring DoF=%d -> %d | cell DoF=%d | setup %.2f s\n",
            join(active_harmonics, ","), nphysical_boundary, ninterface,
            size(cell.K, 1), time() - setup_start)
    @printf("[AAS cyclic-WFE] invariant-subspace residuals K=%.3e M=%.3e\n",
            stiffness_invariance, mass_invariance)
    return (
        model = model,
        physical_cell = physical_cell,
        gbms = nothing,
        reduction = :cyclic_fourier,
        cell = cell,
        transformation = transformation,
        reflection = nothing,
        reflection_error = Inf,
        force = force,
        observation = observation_reduced,
        placement = placement,
        active_harmonics = active_harmonics,
        setup_time = time() - setup_start,
    )
end

# =============================================================================
# 2. SOURCE AND OBSERVATION INSIDE THEIR RETAINED CELLS
# =============================================================================

function aas_local_source_and_observation(model)
    params = model.params
    article = params.article
    assumed = params.assumptions
    ntheta = assumed.circumferential_divisions
    pitch = article.pitch
    source_cell = floor(Int, article.force_x / pitch) + 1
    observation_cell = floor(Int, article.observation_x / pitch) + 1
    source_x = article.force_x - (source_cell - 1) * pitch
    observation_x = article.observation_x - (observation_cell - 1) * pitch
    node_id(ring, circumferential) = ring * ntheta + mod(circumferential, ntheta) + 1

    source = zeros(ComplexF64, size(model.K, 1))
    for angle_deg in assumed.force_angles_deg
        circumferential = mod(round(Int, angle_deg * ntheta / 360), ntheta)
        theta = 2pi * circumferential / ntheta
        radial = (0.0, cos(theta), sin(theta))
        for (ring, weight) in AASStiffenedCylinder.aas_axial_interpolation(
                model.x_positions, source_x)
            node = node_id(ring, circumferential)
            for component in 1:3
                source[6(node - 1) + component] +=
                    assumed.force_per_point * weight * radial[component]
            end
        end
    end

    observation = zeros(ComplexF64, size(model.K, 1))
    observation_angle = assumed.observation_angle_deg
    observation_index = mod(round(Int, observation_angle * ntheta / 360), ntheta)
    observation_theta = 2pi * observation_index / ntheta
    observation_radial = (0.0, cos(observation_theta), sin(observation_theta))
    for (ring, weight) in AASStiffenedCylinder.aas_axial_interpolation(
            model.x_positions, observation_x)
        node = node_id(ring, observation_index)
        for component in 1:3
            observation[6(node - 1) + component] +=
                weight * observation_radial[component]
        end
    end

    return source, observation, (
        left_cells = source_cell - 1,
        middle_cells = observation_cell - source_cell - 1,
        right_cells = article.cells - observation_cell,
        source_cell = source_cell,
        observation_cell = observation_cell,
        source_local_x = source_x,
        observation_local_x = observation_x,
    )
end

# =============================================================================
# 3. FINITE WFE STRUCTURE WITH FREE ENDS
# =============================================================================

function aas_chains_from_single_cell(single_cell_dsm, cell_counts, ninterface)
    all(>=(1), cell_counts) || error("A DSM segment must contain at least one cell")
    powers = [Matrix(single_cell_dsm)]
    represented_cells = 1
    while represented_cells < maximum(cell_counts)
        push!(powers, PeriodicStructures.combine_dsm(last(powers), last(powers), ninterface))
        represented_cells <<= 1
    end

    return map(cell_counts) do cell_count
        accumulator = nothing
        remaining = Int(cell_count)
        power_index = 1
        while remaining > 0
            if isodd(remaining)
                accumulator = accumulator === nothing ? powers[power_index] :
                              PeriodicStructures.combine_dsm(accumulator,
                                               powers[power_index],
                                               ninterface)
            end
            remaining >>= 1
            power_index += 1
        end
        accumulator
    end
end

function aas_segment_dsms(context, omega, formulation::Symbol,
                          single_cell_dsm = nothing)
    counts = (
        context.placement.left_cells,
        context.placement.middle_cells,
        context.placement.right_cells,
    )
    if formulation === :chain
        single = single_cell_dsm === nothing ?
                 Matrix(PeriodicStructures.reduced_dynamic_matrix(context.cell, omega)) :
                 single_cell_dsm
        return aas_chains_from_single_cell(
            single,
            counts,
            length(context.cell.dofL),
        )
    elseif formulation === :transfer
        context.reflection !== nothing && context.reflection_error <= 1e-8 || error(
            "DSM-transfer requires symmetry_complete=true for this truncated LCC basis",
        )
        return map(count -> PeriodicStructures.periodic_dsm(
                       context.cell, omega, count;
                       symmetry = context.reflection,
                       nmodes = :full,
                   ), counts)
    end
    error("Unknown WFE DSM formulation: $formulation")
end

function aas_free_left_impedance(segment, ninterface)
    left_left = segment[1:ninterface, 1:ninterface]
    left_right = segment[1:ninterface, ninterface + 1:2ninterface]
    right_left = segment[ninterface + 1:2ninterface, 1:ninterface]
    right_right = segment[ninterface + 1:2ninterface,
                          ninterface + 1:2ninterface]
    return right_right - right_left * (lu(left_left) \ left_right)
end

function aas_free_right_impedance(segment, ninterface)
    left_left = segment[1:ninterface, 1:ninterface]
    left_right = segment[1:ninterface, ninterface + 1:2ninterface]
    right_left = segment[ninterface + 1:2ninterface, 1:ninterface]
    right_right = segment[ninterface + 1:2ninterface,
                          ninterface + 1:2ninterface]
    return left_left - left_right * (lu(right_right) \ right_left)
end

"""
    aas_condensation_cache(context) -> cache | nothing

Copies DENSES des blocs de cellule + espaces de travail pre-alloues pour la
condensation interieure repetee a chaque frequence (voie chaine WFE). La
version historique refaisait a chaque frequence des soustractions SPARSES
allouantes suivies de densifications ; ici l'assemblage est un simple @. en
place sur des buffers reutilises — memes valeurs, zero allocation de matrices
dans la boucle. Reserve aux cellules REDUITES (GBMS) : sur la cellule physique
complete (reduction === :none) densifier KII serait prohibitif -> nothing.
"""
function aas_condensation_cache(context)
    context.reduction === :none && return nothing
    cell = context.cell
    boundary = cell.master
    interior = cell.dofI
    isempty(interior) && return nothing
    nb = length(boundary)
    ni = length(interior)
    return (
        KMM = Matrix{ComplexF64}(cell.KMM), MMM = Matrix{ComplexF64}(cell.MMM),
        KMI = Matrix{ComplexF64}(cell.KMI), MMI = Matrix{ComplexF64}(cell.MMI),
        KIM = Matrix{ComplexF64}(cell.KIM), MIM = Matrix{ComplexF64}(cell.MIM),
        KII = Matrix{ComplexF64}(cell.KII), MII = Matrix{ComplexF64}(cell.MII),
        boundary_force = Vector{ComplexF64}(context.force[boundary]),
        boundary_observation = Vector{ComplexF64}(context.observation[boundary]),
        interior_force = Vector{ComplexF64}(context.force[interior]),
        interior_observation = Vector{ComplexF64}(context.observation[interior]),
        work_boundary = Matrix{ComplexF64}(undef, nb, nb),
        work_to_interior = Matrix{ComplexF64}(undef, nb, ni),
        work_from_interior = Matrix{ComplexF64}(undef, ni, nb),
        work_interior = Matrix{ComplexF64}(undef, ni, ni),
        work_interior_rhs = Vector{ComplexF64}(undef, ni),
        condensed_force = Vector{ComplexF64}(undef, nb),
        condensed_observation = Vector{ComplexF64}(undef, nb),
    )
end

function aas_condensed_cell_operators(context, omega; cache = nothing)
    cell = context.cell
    boundary = cell.master
    interior = cell.dofI

    if cache !== nothing
        # Chemin dense en place : identique operation par operation au chemin
        # historique (condensation de Schur de l'interieur), buffers reutilises.
        # NOTE : le NamedTuple retourne ALIASE les buffers du cache — valide car
        # chaque frequence est entierement traitee avant la suivante.
        c = cache
        @. c.work_boundary = c.KMM - omega^2 * c.MMM
        @. c.work_to_interior = c.KMI - omega^2 * c.MMI
        @. c.work_from_interior = c.KIM - omega^2 * c.MIM
        @. c.work_interior = c.KII - omega^2 * c.MII
        interior_factor = lu!(c.work_interior)
        ldiv!(interior_factor, c.work_from_interior)   # devient la contrainte
        mul!(c.work_boundary, c.work_to_interior, c.work_from_interior,
             -one(ComplexF64), one(ComplexF64))
        c.work_interior_rhs .= c.interior_force
        ldiv!(interior_factor, c.work_interior_rhs)
        c.condensed_force .= c.boundary_force
        mul!(c.condensed_force, c.work_to_interior, c.work_interior_rhs,
             -one(ComplexF64), one(ComplexF64))
        c.condensed_observation .= c.boundary_observation
        mul!(c.condensed_observation, transpose(c.work_from_interior),
             c.interior_observation, -one(ComplexF64), one(ComplexF64))
        return (
            dynamic = c.work_boundary,
            force = c.condensed_force,
            observation = c.condensed_observation,
        )
    end

    dynamic_boundary = Matrix(cell.KMM - omega^2 .* cell.MMM)
    boundary_force = context.force[boundary]
    boundary_observation = context.observation[boundary]

    isempty(interior) && return (
        dynamic = dynamic_boundary,
        force = boundary_force,
        observation = boundary_observation,
    )

    coupling_to_interior = Matrix(cell.KMI - omega^2 .* cell.MMI)
    coupling_from_interior = Matrix(cell.KIM - omega^2 .* cell.MIM)
    dynamic_interior = Matrix(cell.KII - omega^2 .* cell.MII)
    interior_factor = lu(dynamic_interior)
    interior_constraint = interior_factor \ coupling_from_interior
    condensed_dynamic = dynamic_boundary -
                        coupling_to_interior * interior_constraint
    condensed_force = boundary_force - coupling_to_interior *
                      (interior_factor \ context.force[interior])
    condensed_observation = boundary_observation -
                            transpose(interior_constraint) *
                            context.observation[interior]
    return (
        dynamic = condensed_dynamic,
        force = condensed_force,
        observation = condensed_observation,
    )
end

function aas_block_tridiagonal_solve(diagonal, upper, lower, right_hand_side)
    block_count = length(diagonal)
    block_count == length(right_hand_side) || error("Incompatible block system")
    length(upper) == block_count - 1 || error("Invalid upper block count")
    length(lower) == block_count - 1 || error("Invalid lower block count")

    upper_factors = Vector{Matrix{ComplexF64}}(undef, block_count - 1)
    solutions = Vector{Vector{ComplexF64}}(undef, block_count)
    factor = lu(diagonal[1])
    upper_factors[1] = factor \ upper[1]
    solutions[1] = factor \ right_hand_side[1]

    for block in 2:(block_count - 1)
        reduced_diagonal = diagonal[block] - lower[block - 1] *
                           upper_factors[block - 1]
        reduced_rhs = right_hand_side[block] - lower[block - 1] *
                      solutions[block - 1]
        factor = lu(reduced_diagonal)
        upper_factors[block] = factor \ upper[block]
        solutions[block] = factor \ reduced_rhs
    end

    reduced_diagonal = diagonal[end] - lower[end] * upper_factors[end]
    reduced_rhs = right_hand_side[end] - lower[end] * solutions[end - 1]
    solutions[end] = lu(reduced_diagonal) \ reduced_rhs
    for block in (block_count - 1):-1:1
        solutions[block] .-= upper_factors[block] * solutions[block + 1]
    end
    return solutions
end

function aas_assembled_wfe_response(context, frequency_hz)
    omega = 2pi * frequency_hz
    cell = context.cell
    boundary = cell.master
    interior = cell.dofI
    ninterface = length(cell.dofL)
    cell_count = context.model.params.article.cells
    dynamic_cell = Matrix(cell.K - omega^2 .* cell.M)
    boundary_dynamic = dynamic_cell[boundary, boundary]

    if isempty(interior)
        condensed_cell = boundary_dynamic
        boundary_force = context.force[boundary]
        boundary_observation = context.observation[boundary]
    else
        coupling_to_interior = dynamic_cell[boundary, interior]
        coupling_from_interior = dynamic_cell[interior, boundary]
        interior_factor = lu(dynamic_cell[interior, interior])
        interior_constraint = interior_factor \ coupling_from_interior
        condensed_cell = boundary_dynamic -
                         coupling_to_interior * interior_constraint
        boundary_force = context.force[boundary] - coupling_to_interior *
                         (interior_factor \ context.force[interior])
        boundary_observation = context.observation[boundary] -
                               transpose(interior_constraint) *
                               context.observation[interior]
    end

    left_left = condensed_cell[1:ninterface, 1:ninterface]
    left_right = condensed_cell[1:ninterface, ninterface + 1:2ninterface]
    right_left = condensed_cell[ninterface + 1:2ninterface, 1:ninterface]
    right_right = condensed_cell[ninterface + 1:2ninterface,
                                 ninterface + 1:2ninterface]
    interface_count = cell_count + 1
    diagonal = Vector{Matrix{ComplexF64}}(undef, interface_count)
    diagonal[1] = copy(left_left)
    for interface in 2:(interface_count - 1)
        diagonal[interface] = right_right + left_left
    end
    diagonal[end] = copy(right_right)
    upper = [copy(left_right) for _ in 1:cell_count]
    lower = [copy(right_left) for _ in 1:cell_count]
    right_hand_side = [zeros(ComplexF64, ninterface)
                       for _ in 1:interface_count]

    source_cell = context.placement.source_cell
    right_hand_side[source_cell] .+= boundary_force[1:ninterface]
    right_hand_side[source_cell + 1] .+=
        boundary_force[ninterface + 1:2ninterface]
    interface_solution = aas_block_tridiagonal_solve(
        diagonal,
        upper,
        lower,
        right_hand_side,
    )

    observation_cell = context.placement.observation_cell
    observation_boundary_solution = vcat(
        interface_solution[observation_cell],
        interface_solution[observation_cell + 1],
    )
    return sum(boundary_observation .* observation_boundary_solution)
end

function aas_wfe_response(context, frequency_hz, formulation::Symbol;
                          cache = nothing)
    formulation === :assembled &&
        return aas_assembled_wfe_response(context, frequency_hz)
    omega = 2pi * frequency_hz
    ninterface = length(context.cell.dofL)
    condensed = aas_condensed_cell_operators(context, omega; cache = cache)
    left_dsm, middle_dsm, right_dsm =
        aas_segment_dsms(context, omega, formulation, condensed.dynamic)

    single = condensed.dynamic
    left_left = @view single[1:ninterface, 1:ninterface]
    left_right = @view single[1:ninterface, ninterface + 1:2ninterface]
    right_left = @view single[ninterface + 1:2ninterface, 1:ninterface]
    right_right = @view single[ninterface + 1:2ninterface,
                               ninterface + 1:2ninterface]
    middle_left_left = @view middle_dsm[1:ninterface, 1:ninterface]
    middle_left_right = @view middle_dsm[1:ninterface,
                                        ninterface + 1:2ninterface]
    middle_right_left = @view middle_dsm[ninterface + 1:2ninterface,
                                        1:ninterface]
    middle_right_right = @view middle_dsm[ninterface + 1:2ninterface,
                                         ninterface + 1:2ninterface]

    diagonal = [
        Matrix(left_left + aas_free_left_impedance(left_dsm, ninterface)),
        Matrix(right_right + middle_left_left),
        Matrix(middle_right_right + left_left),
        Matrix(right_right + aas_free_right_impedance(right_dsm, ninterface)),
    ]
    upper = [Matrix(left_right), Matrix(middle_left_right), Matrix(left_right)]
    lower = [Matrix(right_left), Matrix(middle_right_left), Matrix(right_left)]
    right_hand_side = [zeros(ComplexF64, ninterface) for _ in 1:4]
    right_hand_side[1] .+= @view condensed.force[1:ninterface]
    right_hand_side[2] .+= @view condensed.force[ninterface + 1:2ninterface]
    interface_solution = aas_block_tridiagonal_solve(
        diagonal,
        upper,
        lower,
        right_hand_side,
    )

    observation_left = @view condensed.observation[1:ninterface]
    observation_right = @view condensed.observation[ninterface + 1:2ninterface]
    return sum(observation_left .* interface_solution[3]) +
           sum(observation_right .* interface_solution[4])
end

function solve_aas_wfe_frf(context, frequencies;
                           formulation::Symbol = :chain,
                           progress_every::Integer = 25)
    frequency_hz = Float64.(collect(frequencies))
    displacement = Vector{ComplexF64}(undef, length(frequency_hz))
    mobility_db = Vector{Float64}(undef, length(frequency_hz))
    solve_time = Vector{Float64}(undef, length(frequency_hz))
    total_start = time()
    formulation !== :assembled &&
        @printf("[AAS WFE %s] final solve: 4 blocks x %d interface DoF\n",
                String(formulation), length(context.cell.dofL))

    # Cache de condensation construit UNE fois (copies denses + buffers) :
    # nothing sur la cellule physique complete -> chemin historique inchange.
    condensation_cache = aas_condensation_cache(context)
    for (index, frequency) in enumerate(frequency_hz)
        start = time()
        displacement[index] = aas_wfe_response(context, frequency, formulation;
                                               cache = condensation_cache)
        solve_time[index] = time() - start
        mobility_db[index] = aas_mobility_db(displacement[index], frequency)
        if index == 1 || index == length(frequency_hz) ||
           (progress_every > 0 && index % progress_every == 0)
            @printf("[AAS WFE %s] %d/%d | f=%8.3f Hz | mobility=%8.3f dB | %.3f s\n",
                    String(formulation), index, length(frequency_hz), frequency,
                    mobility_db[index], solve_time[index])
        end
    end

    return (
        reduction = context.reduction,
        formulation = formulation,
        frequency_hz = frequency_hz,
        displacement = displacement,
        mobility_db = mobility_db,
        solve_time = solve_time,
        total_time = time() - total_start,
    )
end

# =============================================================================
# 4. COMPARISON WITH THE EXACT CYCLIC FE REFERENCE
# =============================================================================

function save_aas_wfe_comparison(reference, results;
                                 output = joinpath(@__DIR__, "figure", "fig8",
                                                   "aas_stiffened_cylinder_wfe_comparison.png"))
    figure = Figure(size = (1400, 1050), backgroundcolor = :white)
    response_axis = Axis(
        figure[1, 1],
        xlabel = "Frequency [Hz]",
        ylabel = "Mobility [dB re 1 m/s/N]",
        title = "Stiffened cylinder",
        xscale = log10,
        limits = ((10.0, 1000.0), nothing),
    )
    lines!(response_axis, reference.frequency_hz, reference.mobility_db;
           color = :black, linewidth = 2.4, label = "Cyclic FE - exact reference")
    colors = (:dodgerblue3, :firebrick)
    styles = (:dash, :dot)
    for (index, result) in enumerate(results)
        method_name = result.reduction === :cyclic_fourier ? "Cyclic-WFE" :
                      result.reduction === :gbms_lcc ? "WFE-GBMS-LCC" : "WFE"
        lines!(response_axis, result.frequency_hz, result.mobility_db;
               color = colors[index], linewidth = 2.0, linestyle = styles[index],
               label = "$method_name DSM-$(result.formulation)")
    end
    axislegend(response_axis; position = :rt)

    error_axis = Axis(
        figure[2, 1],
        xlabel = "Frequency [Hz]",
        ylabel = "Complex relative error",
        xscale = log10,
        yscale = log10,
        limits = ((10.0, 1000.0), nothing),
    )
    for (index, result) in enumerate(results)
        relative_error = abs.(result.displacement .- reference.displacement) ./
                         max.(abs.(reference.displacement), eps(Float64))
        lines!(error_axis, result.frequency_hz,
               max.(relative_error, eps(Float64));
               color = colors[index], linewidth = 1.8,
               label = "DSM-$(result.formulation)")
    end
    axislegend(error_axis; position = :rt)

    mkpath(dirname(output))
    save(output, figure)
    return output
end

# =============================================================================
# 5. ENTRY POINT
# =============================================================================

function main_wfe(; frequencies = collect(10.0:1.0:1000.0),
                  params = aas_parameters(),
                  formulations = (:chain,),
                  reduction::Symbol = :cyclic_fourier,
                  nfixed::Integer = 240,
                  n_bar::Real = 1.5,
                  mac_threshold::Real = 0.6,
                  symmetry_complete::Bool = false,
                  output = joinpath(@__DIR__, "figure", "fig8",
                                    "aas_stiffened_cylinder_wfe_comparison.png"))
    sector_start = time()
    sector = aas_build_cyclic_sector(; params = params, assemble = true)
    cyclic_contexts = build_cyclic_contexts(sector)
    cyclic_setup_time = time() - sector_start
    reference = solve_aas_cyclic_frf(
        cyclic_contexts,
        frequencies;
        eta = params.assumptions.eta,
    )

    context = if reduction === :cyclic_fourier
        build_aas_cyclic_wfe_context(; params = params)
    elseif reduction === :none
        build_aas_exact_wfe_context(; params = params)
    elseif reduction === :gbms_lcc
        build_aas_wfe_context(
            ; params = params,
            nfixed = nfixed,
            n_bar = n_bar,
            mac_threshold = mac_threshold,
            symmetry_complete = symmetry_complete,
        )
    else
        error("Unknown WFE reduction: $reduction")
    end
    results = [
        solve_aas_wfe_frf(context, frequencies; formulation = formulation)
        for formulation in formulations
    ]

    for result in results
        relative_l2 = norm(result.displacement - reference.displacement) /
                      norm(reference.displacement)
        maximum_error = maximum(
            abs.(result.displacement .- reference.displacement) ./
            max.(abs.(reference.displacement), eps(Float64)),
        )
        reduction = 100 * (1 - result.total_time / reference.total_time)
        @printf("[AAS WFE %s] relL2=%.3e | max=%.3e | FRF %.2f s | reduction vs cyclic FE %.1f %%\n",
                String(result.formulation), relative_l2, maximum_error,
                result.total_time, reduction)
    end

    figure = save_aas_wfe_comparison(reference, results; output = output)
    @printf("[AAS WFE] cyclic setup %.2f s | cyclic FRF %.2f s | output: %s\n",
            cyclic_setup_time, reference.total_time, figure)
    return (
        reference = reference,
        wfe = results,
        context = context,
        cyclic_setup_time = cyclic_setup_time,
        figure = figure,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_wfe()
end
