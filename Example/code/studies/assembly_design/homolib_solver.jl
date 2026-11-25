struct AssemblyStaticResult
    displacement::Vector{Float64}
    von_mises::Vector{Float64}
    max_displacement::Float64
    pulley_displacement::Float64
    max_von_mises::Float64
    shaft_mass::Float64
    reaction_a::NTuple{3, Float64}
    reaction_b::NTuple{3, Float64}
    reaction::NTuple{3, Float64}
    misalignment_a::Float64
    misalignment_b::Float64
    support_constraint_error::Float64
    assembly_time::Float64
    solve_time::Float64
    vtk_path::String
end

"""
The assembled system, shaft plus the two housings it stands on.

The mesh covers the shaft alone. Each housing enters as one lumped degree of
freedom per transverse direction, carrying the mass the CAD generator actually
produced, tied to its bearing seat by the bearing stiffness and to the ground by
the housing and plate stiffness in series. Statically this reproduces the single
spring it replaces, since the two stiffnesses in series are what the spring was;
dynamically it adds the housing resonance, which a massless spring cannot show
and which sits close enough to the shaft modes to matter.
"""
struct AssemblyFiniteElementSystem
    stiffness::SparseMatrixCSC{Float64, Int}
    mass::SparseMatrixCSC{Float64, Int}
    force::Vector{Float64}
    constraints::SparseMatrixCSC{Float64, Int}
    support_stiffness_a::NamedTuple
    support_stiffness_b::NamedTuple
    shaft_dof_count::Int
    housing_dofs::Vector{Int}
    housing_ground_stiffness::Vector{Float64}
    housing_mass::Vector{Float64}
    shaft_mass::Float64
    pulley_mass::Float64
    assembly_time::Float64
end

struct AssemblyFRFResult
    frequencies::Vector{Float64}
    receptance::Vector{Float64}
    transfer_receptance::Vector{Float64}
    force_transmissibility::Vector{Float64}
    natural_frequencies::Vector{Float64}
    driving_rms::Float64
    transfer_rms::Float64
    transmissibility_rms::Float64
    transmissibility_band_peak::Float64
    transmissibility_static_error::Float64
    harmonic_frequencies::Vector{Float64}
    harmonic_transfer::Vector{Float64}
    harmonic_transmissibility::Vector{Float64}
    separation_margin::Float64
    speed_ceiling_rpm::Float64
    ceiling_order::String
    ceiling_mode::Int
    excited_modes::Vector{Int}
    unbalance_amplitude::Float64
    comparison_band::Tuple{Float64, Float64}
    loss_factor::Float64
    modal_constraint_error::Float64
    modal_residual::Float64
    eigensolve_time::Float64
    response_time::Float64
end

"""
Static response to the belt pull and its torque, solved as a saddle point system
so the two remaining Lagrange constraints are enforced exactly rather than
penalised.

Returns the field, the stresses, the deflection where the belt acts, the force
each housing pushes into the frame, and the angular misalignment of both seats.
The reaction is read from the grounded spring under each housing, not from the
bearing, since the housing has its own motion; their sum must cancel the applied
load, and the balance is checked here rather than trusted.

Side effect: writes the field to a VTK file for viewing. Raises on a non-finite
solution or a force balance worse than five parts in a million.
"""
function solve_shaft_static(candidate::AssemblyCandidate, mesh::AssemblyMesh,
                            output_dir::AbstractString, finite_element_data)
    system_data = finite_element_data.system
    stiffness = system_data.stiffness
    force = system_data.force
    constraints = system_data.constraints
    ndof = size(stiffness, 1)
    constraint_count = size(constraints, 1)
    saddle_matrix = [
        stiffness constraints'
        constraints spzeros(constraint_count, constraint_count)
    ]
    solution = Float64[]
    solve_time = @elapsed solution = saddle_matrix \ vcat(
        force, zeros(constraint_count),
    )
    displacement = solution[1:ndof]
    all(isfinite, displacement) || error("HomoLib static solution contains NaN or Inf.")
    support_constraint_error = maximum(abs, constraints * displacement)
    # The last degrees of freedom belong to the housings, not to the mesh.
    shaft_displacement = displacement[1:system_data.shaft_dof_count]

    recovered = recover_field_values(
        finite_element_data.material,
        mesh.elements,
        mesh.nodes,
        (U = shaft_displacement,),
        finite_element_data.geometric_data,
    )
    von_mises = von_mises_stress(Matrix{Float64}(recovered.stress))
    nodal_displacement = reshape(shaft_displacement, 3, :)
    displacement_magnitude = vec(sqrt.(sum(nodal_displacement .^ 2, dims = 1)))
    load = candidate.pulley.radial_force
    load_norm = norm(collect(load))
    load_direction = collect(load) ./ load_norm
    pulley_nodes = mesh.groups[:pulley_load]
    pulley_vector = vec(mean(nodal_displacement[:, pulley_nodes], dims = 2))

    # What reaches the frame is the force in the grounded spring under each
    # housing, not the bearing force: the housing now has its own motion.
    housing_reaction(offset) = ntuple(3) do component
        component == 1 && return 0.0
        # Components are 2 and 3, the housing entries run 1 to 4 in pairs.
        index = offset + component - 2
        return -system_data.housing_ground_stiffness[index] *
               displacement[system_data.housing_dofs[index]]
    end
    reaction_a = housing_reaction(1)
    reaction_b = housing_reaction(3)
    reaction = ntuple(component -> reaction_a[component] + reaction_b[component], 3)
    force_balance = norm(collect(reaction) .+ collect(load)) / load_norm
    force_balance < 5.0e-6 ||
        error("Static reaction imbalance is $(force_balance); expected less than 5e-6.")

    misalignment_a = section_misalignment(
        candidate, mesh, displacement, mesh.groups[:bearing_a],
    )
    misalignment_b = section_misalignment(
        candidate, mesh, displacement, mesh.groups[:bearing_b],
    )

    vtk_stem = joinpath(output_dir, candidate.id * "_static")
    vtk_path = write_static_vtk(vtk_stem, mesh, shaft_displacement, von_mises)
    return AssemblyStaticResult(
        displacement,
        von_mises,
        maximum(displacement_magnitude),
        dot(pulley_vector, load_direction),
        maximum(von_mises),
        system_data.shaft_mass,
        reaction_a,
        reaction_b,
        reaction,
        misalignment_a,
        misalignment_b,
        support_constraint_error,
        system_data.assembly_time,
        solve_time,
        vtk_path,
    )
end

"""
Thermoelastic load vector for a uniform temperature rise. HomoLib has no
thermoelastic material, but it exposes the Voigt gradient operators and the
jacobians, so the eigenstrain force `int B' C alpha dT m dV` is assembled here
from the same quantities the stiffness is built with.
"""
function thermal_load_vector(candidate::AssemblyCandidate, mesh::AssemblyMesh,
                             finite_element_data, temperature_rise::Float64,
                             ndof::Int)
    material = finite_element_data.material
    data = finite_element_data.geometric_data
    shape = data.shape_function_data
    jacobians = data.jacobian_transformation_data
    operators = data.differential_operator_matrices
    dilatation = candidate.thermal_expansion * temperature_rise
    voigt = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0]
    stress = material.C * (dilatation .* voigt)

    force = zeros(ndof)
    for element in axes(mesh.elements, 1)
        gradient = operators[element].voigt_gradient_operator
        element_nodes = @view mesh.elements[element, :]
        local_force = zeros(3length(element_nodes))
        for point in axes(gradient, 3)
            determinant = abs(jacobians[point, element][1])
            local_force .+= (transpose(@view gradient[:, :, point]) * stress) .*
                            (determinant * shape.weights[point])
        end
        for (local_index, node) in enumerate(element_nodes), component in 1:3
            force[3(node - 1) + component] +=
                local_force[3(local_index - 1) + component]
        end
    end
    return force, stress
end

"""
Two thermal cases. The design case keeps the floating bearing free, so a uniform
rise must leave the shaft unstressed. The diagnostic case locks both bearings
axially, which is the mistake the fixed-floating arrangement exists to avoid.
"""
function solve_thermal_cases(candidate::AssemblyCandidate, mesh::AssemblyMesh,
                             finite_element_data, temperature_rise::Float64)
    system_data = finite_element_data.system
    stiffness = system_data.stiffness
    ndof = size(stiffness, 1)
    load, thermal_stress = thermal_load_vector(
        candidate, mesh, finite_element_data, temperature_rise, ndof,
    )

    function solve_with(constraints)
        count = size(constraints, 1)
        saddle = [stiffness constraints'; constraints spzeros(count, count)]
        solution = saddle \ vcat(load, zeros(count))
        displacement = solution[1:ndof]
        # The housing degrees of freedom sit past the mesh, so the field the
        # stress recovery sees has to stop at the shaft.
        shaft_displacement = displacement[1:system_data.shaft_dof_count]
        recovered = recover_field_values(
            finite_element_data.material,
            mesh.elements,
            mesh.nodes,
            (U = shaft_displacement,),
            finite_element_data.geometric_data,
        )
        # The recovered field is C:B u; the thermal part has to come off it.
        mechanical = Matrix{Float64}(recovered.stress)
        for row in axes(mechanical, 1), column in 1:6
            mechanical[row, column] -= thermal_stress[column]
        end
        return displacement, maximum(von_mises_stress(mechanical))
    end

    free_displacement, free_stress = solve_with(system_data.constraints)

    # Diagnostic: add the axial constraint on the floating seat as well.
    floating_nodes = candidate.locating_bearing === :A ?
        mesh.groups[:bearing_b] : mesh.groups[:bearing_a]
    rows = Int[]; columns = Int[]; values = Float64[]
    add_section_translation_constraint!(rows, columns, values, 1, floating_nodes, 1)
    blocked_constraints = vcat(
        system_data.constraints,
        sparse(rows, columns, values, 1, ndof),
    )
    _, blocked_stress = solve_with(blocked_constraints)

    locating_nodes = candidate.locating_bearing === :A ?
        mesh.groups[:bearing_a] : mesh.groups[:bearing_b]
    growth = abs(
        seat_mean_displacement(free_displacement, floating_nodes, 1) -
        seat_mean_displacement(free_displacement, locating_nodes, 1)
    )
    return (
        temperature_rise = temperature_rise,
        free_stress = free_stress,
        blocked_stress = blocked_stress,
        growth = growth,
    )
end

"""
Natural frequencies and mass normalised mode shapes of the constrained assembly.

The constraints are eliminated rather than penalised: a null space basis is built
from a pivoted QR of the constraint matrix, the problem is reduced onto it, and
the modes are mapped back. That keeps the reduced problem symmetric positive
definite, which a penalty would not, and avoids choosing a penalty stiffness that
pollutes the spectrum.

Shift and invert through a Cholesky factor, scaled by the operator norm so the
Krylov iteration works on numbers of order one. Complex eigenvalues or complex
shapes are treated as failures rather than rounded, since on a symmetric problem
they mean the reduction went wrong. Raises if fewer than six positive modes come
back.
"""
function constrained_modes(system_data::AssemblyFiniteElementSystem;
                           mode_count::Int = 12)
    stiffness = system_data.stiffness
    mass = system_data.mass
    constraints = system_data.constraints
    ndof = size(stiffness, 1)
    constraint_count = size(constraints, 1)
    mode_count >= 6 || error("At least six modes are required for the assembly FRF.")
    mode_count < ndof - constraint_count || error("Too many modes were requested.")

    pivoted_qr = qr(Matrix(constraints), ColumnNorm())
    pivot_dofs = sort(pivoted_qr.p[1:constraint_count])
    free_dofs = setdiff(collect(1:ndof), pivot_dofs)
    pivot_block = Matrix(constraints[:, pivot_dofs])
    rank(pivot_block) == constraint_count ||
        error("The bearing constraints do not define six independent pivot DOFs.")
    pivot_coefficients = -(pivot_block \ Matrix(constraints[:, free_dofs]))
    transform_rows = copy(free_dofs)
    transform_columns = collect(eachindex(free_dofs))
    transform_values = ones(length(free_dofs))
    for pivot_index in eachindex(pivot_dofs), free_index in eachindex(free_dofs)
        coefficient = pivot_coefficients[pivot_index, free_index]
        abs(coefficient) > 1.0e-14 || continue
        push!(transform_rows, pivot_dofs[pivot_index])
        push!(transform_columns, free_index)
        push!(transform_values, coefficient)
    end
    nullspace_transform = sparse(
        transform_rows,
        transform_columns,
        transform_values,
        ndof,
        length(free_dofs),
    )
    reduced_stiffness = sparse(transpose(nullspace_transform) * stiffness *
                               nullspace_transform)
    reduced_mass = sparse(transpose(nullspace_transform) * mass * nullspace_transform)
    factorization = cholesky(Symmetric(reduced_stiffness))
    operator_scale = opnorm(reduced_stiffness, 1) /
                     max(opnorm(reduced_mass, 1), eps())
    constraint_gram = Matrix(constraints * constraints')
    project_constraint_nullspace(vector) =
        vector - constraints' * (constraint_gram \ (constraints * vector))
    initial_vector = randn(MersenneTwister(20260814), length(free_dofs))
    inverse_operator(vector) = begin
        return operator_scale .* (factorization \ (reduced_mass * vector))
    end

    inverse_values = ComplexF64[]
    raw_vectors = Vector{Vector{ComplexF64}}()
    eigensolve_time = @elapsed begin
        values, vectors, _ = KrylovKit.eigsolve(
            inverse_operator,
            initial_vector,
            mode_count,
            :LM;
            tol = 1.0e-9,
            maxiter = 2500,
            krylovdim = min(ndof, max(36, 2mode_count + 12)),
        )
        inverse_values = ComplexF64.(values)
        raw_vectors = [ComplexF64.(vector) for vector in vectors]
    end

    eigenpairs = Tuple{Float64, Vector{Float64}}[]
    for (inverse_value, raw_vector) in zip(inverse_values, raw_vectors)
        abs(imag(inverse_value)) <= 1.0e-7max(abs(real(inverse_value)), 1.0) ||
            error("The constrained eigensolver returned a complex structural mode.")
        real(inverse_value) > 0.0 || continue
        eigenvalue = operator_scale / real(inverse_value)
        imaginary_ratio = norm(imag.(raw_vector)) / max(norm(real.(raw_vector)), eps())
        imaginary_ratio <= 1.0e-6 ||
            error("The constrained eigensolver returned a complex mode shape.")
        reduced_mode = Vector{Float64}(real.(raw_vector))
        mode = nullspace_transform * reduced_mode
        mode ./= sqrt(dot(mode, mass * mode))
        push!(eigenpairs, (eigenvalue, mode))
    end
    sort!(eigenpairs; by = first)
    length(eigenpairs) >= 6 || error("Fewer than six positive modes were recovered.")
    eigenpairs = eigenpairs[1:min(mode_count, length(eigenpairs))]
    eigenvalues = first.(eigenpairs)
    modes = reduce(hcat, last.(eigenpairs))
    frequencies = sqrt.(eigenvalues) ./ (2pi)
    modal_constraint_error = maximum(abs, constraints * modes)

    modal_residual = 0.0
    for mode_index in axes(modes, 2)
        mode = modes[:, mode_index]
        eigenvalue = eigenvalues[mode_index]
        residual = stiffness * mode - eigenvalue * (mass * mode)
        projected_residual = project_constraint_nullspace(residual)
        scale = max(norm(stiffness * mode), eigenvalue * norm(mass * mode), eps())
        modal_residual = max(modal_residual, norm(projected_residual) / scale)
    end
    return (
        eigenvalues = eigenvalues,
        frequencies = frequencies,
        modes = modes,
        constraint_error = modal_constraint_error,
        residual = modal_residual,
        elapsed = eigensolve_time,
    )
end

"""
Vibration transfer of the assembly, all read from one modal basis.

Three quantities are produced from the same modes, because the belt force leaves
the pulley by two different roads. `receptance` is the driving point at the
pulley, that is how much the assembly gives way where the belt pulls.
`transfer_receptance` follows the shaft to its output end, which is what a
coupling or a tool bolted there would feel. `force_transmissibility` follows the
other road, through the bearings into the housings and the base, and that is the
dominant one here since the supports carry most of the compliance.

The modal sum is corrected by mode acceleration, `u = u_static + sum phi p (1/D -
1/lambda)`: the static solution is already available, so the correction costs
nothing and it removes the error of truncating to twelve modes. It also makes the
transmitted force equal the applied force at zero frequency, which is the
validation reported as `transmissibility_static_error`.
"""
function solve_shaft_frf(candidate::AssemblyCandidate, mesh::AssemblyMesh,
                         system_data::AssemblyFiniteElementSystem,
                         static_displacement::Vector{Float64};
                         mode_count::Int = 12,
                         displayed_modes::Int = 6,
                         sample_count::Int = 1200,
                         loss_factor::Float64 = 0.01,
                         harmonic_count::Int = 4,
                         comparison_band::Tuple{Float64, Float64} = (1.0, 2500.0),
                         participation_threshold::Float64 = 0.05,
                         separation_factor::Float64 = 1.15)
    modes = constrained_modes(system_data; mode_count = mode_count)
    displayed_modes <= length(modes.frequencies) ||
        error("The FRF requires at least $displayed_modes natural frequencies.")
    sample_count >= 100 || error("The FRF requires at least 100 frequency samples.")
    0.0 < loss_factor < 1.0 || error("The structural loss factor must lie in (0, 1).")
    length(static_displacement) == size(system_data.stiffness, 1) ||
        error("The static displacement does not match the assembled system.")

    first_frequency = modes.frequencies[1]
    last_displayed_frequency = modes.frequencies[displayed_modes]
    minimum_frequency = max(1.0, 0.02first_frequency)
    maximum_frequency = 1.15last_displayed_frequency
    frequencies = collect(range(minimum_frequency, maximum_frequency; length = sample_count))
    load_norm = norm(collect(candidate.pulley.radial_force))
    unit_load = system_data.force ./ load_norm
    unit_static = static_displacement ./ load_norm
    participation = transpose(modes.modes) * unit_load
    ndof = size(system_data.stiffness, 1)

    # Output of the shaft: the mean transverse motion of the free end face.
    output_vectors = [
        seat_spring_vector(mesh.groups[:output_end], component, ndof)
        for component in (2, 3)
    ]
    # Road to the frame: each seat spring pushes its own force into its housing.
    support_terms = NamedTuple[]
    for (index, dof) in pairs(system_data.housing_dofs)
        push!(support_terms, (
            # The four housing degrees of freedom alternate horizontal, vertical.
            component = isodd(index) ? 2 : 3,
            stiffness = system_data.housing_ground_stiffness[index],
            vector = sparsevec([dof], [1.0], ndof),
        ))
    end

    output_modal = [transpose(modes.modes) * vector for vector in output_vectors]
    output_static = [dot(vector, unit_static) for vector in output_vectors]
    support_modal = [transpose(modes.modes) * term.vector for term in support_terms]
    support_static = [dot(term.vector, unit_static) for term in support_terms]

    """Three responses on a given frequency grid, from the same modal basis."""
    evaluate_response(grid) = begin
        count = length(grid)
        driving_values = Vector{Float64}(undef, count)
        transfer_values = Vector{Float64}(undef, count)
        transmissibility_values = Vector{Float64}(undef, count)
        modal_gain = Vector{ComplexF64}(undef, length(modes.eigenvalues))
        for (index, frequency) in pairs(grid)
            omega_squared = (2pi * frequency)^2
            for mode_index in eachindex(modes.eigenvalues)
                eigenvalue = modes.eigenvalues[mode_index]
                denominator = eigenvalue - omega_squared + im * loss_factor * eigenvalue
                # Mode acceleration: the static part is exact, the modal sum only
                # carries what the dynamics add to it.
                modal_gain[mode_index] = participation[mode_index] *
                                         (inv(denominator) - inv(eigenvalue))
            end
            driving_values[index] = abs(
                dot(participation, modal_gain) + dot(unit_load, unit_static)
            )
            transfer_squared = 0.0
            for (axis, modal_row) in pairs(output_modal)
                transfer_squared += abs2(
                    output_static[axis] + dot(modal_row, modal_gain)
                )
            end
            transfer_values[index] = sqrt(transfer_squared)
            force_y = zero(ComplexF64)
            force_z = zero(ComplexF64)
            for (term_index, term) in pairs(support_terms)
                seat = support_static[term_index] +
                       dot(support_modal[term_index], modal_gain)
                contribution = term.stiffness * seat
                term.component == 2 ? (force_y += contribution) :
                                      (force_z += contribution)
            end
            transmissibility_values[index] = hypot(abs(force_y), abs(force_z))
        end
        return driving_values, transfer_values, transmissibility_values
    end

    response_time = @elapsed begin
        receptance, transfer_receptance, force_transmissibility =
            evaluate_response(frequencies)
    end
    all(isfinite, receptance) || error("The modal FRF contains NaN or Inf.")
    all(isfinite, transfer_receptance) || error("The transfer FRF contains NaN or Inf.")
    all(isfinite, force_transmissibility) ||
        error("The force transmissibility contains NaN or Inf.")

    # Static equilibrium: every bit of the belt force reaches the two housings,
    # so the transmissibility has to start at one.
    static_error = abs(force_transmissibility[1] - 1.0)

    # The band averages are taken on a band fixed once for the whole study, not
    # on the plotted band: the plotted band follows the modes of each candidate,
    # so averaging on it would compare each structure with a different ruler.
    comparison_band[2] > comparison_band[1] > 0.0 ||
        error("The comparison band must be positive and increasing.")
    comparison_grid = collect(range(
        comparison_band[1], comparison_band[2]; length = sample_count,
    ))
    comparison_driving, comparison_transfer, comparison_transmissibility =
        evaluate_response(comparison_grid)
    band_rms(values) = sqrt(
        sum((values[index]^2 + values[index + 1]^2) / 2 *
            (comparison_grid[index + 1] - comparison_grid[index])
            for index in 1:(length(comparison_grid) - 1)) /
        (comparison_band[2] - comparison_band[1])
    )
    driving_rms = band_rms(comparison_driving)
    transfer_rms = band_rms(comparison_transfer)
    transmissibility_rms = band_rms(comparison_transmissibility)

    rotation_frequency = candidate.pulley.rotational_speed_rpm / 60.0
    harmonic_frequencies = [order * rotation_frequency for order in 1:harmonic_count]
    interpolate(values, frequency) = begin
        frequency <= frequencies[1] && return values[1]
        frequency >= frequencies[end] && return values[end]
        upper = searchsortedfirst(frequencies, frequency)
        lower = upper - 1
        weight = (frequency - frequencies[lower]) /
                 (frequencies[upper] - frequencies[lower])
        return (1 - weight) * values[lower] + weight * values[upper]
    end
    harmonic_transfer = [interpolate(transfer_receptance, frequency)
                         for frequency in harmonic_frequencies]
    harmonic_transmissibility = [interpolate(force_transmissibility, frequency)
                                 for frequency in harmonic_frequencies]
    separation_margin = minimum(
        abs(natural - harmonic) / natural
        for natural in modes.frequencies, harmonic in harmonic_frequencies
    )

    # Speed ceiling: the lowest running speed at which a plausible rotating order
    # reaches a mode the belt load can actually excite. It needs no excitation
    # amplitude and no damping, which is why it is easier to defend than any
    # response level, and it is a speed rather than a yes or no, which is why it
    # separates candidates that a fixed-speed interference check would all pass.
    #
    # Modes that the belt load barely stirs are left out: a crossing that cannot
    # be excited is not a resonance. The threshold is relative to the mode this
    # load drives hardest, so it does not depend on the load scale.
    participation_weight = abs.(participation)
    excitation_floor = participation_threshold * maximum(participation_weight)
    excited_modes = findall(>=(excitation_floor), participation_weight)
    isempty(excited_modes) && error("The belt load excites none of the computed modes.")
    speed_ceiling = Inf
    ceiling_order = ""
    ceiling_mode = 0
    for mode_index in excited_modes, excitation in excitation_orders(candidate)
        excitation.order > 0.0 || continue
        speed = 60.0 * modes.frequencies[mode_index] /
                (excitation.order * separation_factor)
        speed < speed_ceiling || continue
        speed_ceiling = speed
        ceiling_order = excitation.name
        ceiling_mode = mode_index
    end
    isfinite(speed_ceiling) || error("No rotating order produced a speed ceiling.")

    # ISO 1940 G6.3: the residual eccentricity times the running speed is the
    # balance grade, so the unbalance force is the pulley mass times that grade
    # times the running pulsation.
    rotation_pulsation = 2pi * rotation_frequency
    unbalance_force = system_data.pulley_mass * 6.3e-3 * rotation_pulsation
    unbalance_amplitude = interpolate(receptance, rotation_frequency) * unbalance_force

    return AssemblyFRFResult(
        frequencies,
        receptance,
        transfer_receptance,
        force_transmissibility,
        modes.frequencies,
        driving_rms,
        transfer_rms,
        transmissibility_rms,
        maximum(comparison_transmissibility),
        static_error,
        harmonic_frequencies,
        harmonic_transfer,
        harmonic_transmissibility,
        separation_margin,
        speed_ceiling,
        ceiling_order,
        ceiling_mode,
        excited_modes,
        unbalance_amplitude,
        comparison_band,
        loss_factor,
        modes.constraint_error,
        modes.residual,
        modes.elapsed,
        response_time,
    )
end

"""
Add one constraint row tying the mean translation of a section, with equal weights
scaled so the row has unit norm. Mutates the triplet arrays in place. Constraining
the mean rather than each node leaves the section free to deform, which a rigid
tie would prevent and would stiffen the shaft artificially.
"""
function add_section_translation_constraint!(rows, columns, values, row,
                                             nodes, component)
    weight = inv(sqrt(length(nodes)))
    for node in nodes
        push!(rows, row)
        push!(columns, 3(node - 1) + component)
        push!(values, weight)
    end
    return nothing
end

"""
Only two constraints remain once the bearings are springs: the axial location of
the fixed bearing, and the torsional reaction on the output face. Everything
radial is now carried by the support stiffness.
"""
function bearing_constraint_matrix(candidate::AssemblyCandidate, mesh::AssemblyMesh,
                                   ndof::Int)
    rows = Int[]
    columns = Int[]
    values = Float64[]
    locating_nodes = candidate.locating_bearing === :A ?
        mesh.groups[:bearing_a] : mesh.groups[:bearing_b]
    add_section_translation_constraint!(rows, columns, values, 1, locating_nodes, 1)

    gauge_nodes = mesh.groups[:output_end]
    radial_coordinates = [
        (mesh.nodes[node, 2], mesh.nodes[node, 3] - candidate.axis_height)
        for node in gauge_nodes
    ]
    rotation_scale = sqrt(sum(y^2 + z^2 for (y, z) in radial_coordinates))
    rotation_scale > 0.0 || error("The output face cannot define the torsional gauge.")
    mean_y = sum(y for (y, _) in radial_coordinates) / length(radial_coordinates)
    mean_z = sum(z for (_, z) in radial_coordinates) / length(radial_coordinates)
    for (node, (y, z)) in zip(gauge_nodes, radial_coordinates)
        push!(rows, 2)
        push!(columns, 3(node - 1) + 2)
        push!(values, -(z - mean_z) / rotation_scale)
        push!(rows, 2)
        push!(columns, 3(node - 1) + 3)
        push!(values, (y - mean_y) / rotation_scale)
    end
    return sparse(rows, columns, values, 2, ndof)
end

"""
Support spring acting on the mean translation of a bearing seat. The reaction is
then spread evenly over the seat nodes, exactly like the rigid constraint it
replaces, but with the real stiffness of the bearing, the housing and the plate.
"""
function seat_spring_vector(nodes::Vector{Int}, component::Int, ndof::Int)
    weight = inv(length(nodes))
    return sparsevec(
        [3(node - 1) + component for node in nodes],
        fill(weight, length(nodes)),
        ndof,
    )
end

"""Mean displacement of a seat along one axis, the quantity the springs act on."""
function seat_mean_displacement(displacement::Vector{Float64}, nodes::Vector{Int},
                                component::Int)
    return sum(displacement[3(node - 1) + component] for node in nodes) / length(nodes)
end

"""
Equivalent stress from the six Voigt components, node by node. Raises on any other
width, since a silently wrong column count would give plausible numbers.
"""
function von_mises_stress(stress::Matrix{Float64})
    size(stress, 2) == 6 || error("Expected six 3D stress components.")
    values = Vector{Float64}(undef, size(stress, 1))
    for node in axes(stress, 1)
        s11, s22, s33, s23, s13, s12 = stress[node, :]
        values[node] = sqrt(
            0.5 * ((s11 - s22)^2 + (s22 - s33)^2 + (s33 - s11)^2) +
            3.0 * (s23^2 + s13^2 + s12^2),
        )
    end
    return values
end

"""
Total mass read from the assembled matrix as a rigid translation quadratic form,
rather than from the geometry. It therefore measures what was actually assembled,
which is what makes it a check on the mesh and the material and not a restatement
of the input. Only the mesh degrees of freedom are counted, so the housing masses
appended after them are excluded.
"""
function shaft_mass_from_matrix(mass_matrix, node_count::Int)
    rigid_translation = zeros(size(mass_matrix, 1))
    rigid_translation[1:3:(3node_count)] .= 1.0
    return dot(rigid_translation, mass_matrix * rigid_translation)
end

"""
Spread a mass evenly over a set of nodes, in place, as diagonal terms only.

Used for the pulley, which is not meshed: it is heavier than the shaft and sets
the first frequency, so leaving it out would be worse than the rotary inertia this
representation omits.
"""
function add_lumped_mass!(mass_matrix::SparseMatrixCSC{Float64, Int},
                          nodes::Vector{Int}, mass::Float64)
    nodal_mass = mass / length(nodes)
    for node in nodes, component in 1:3
        dof = 3(node - 1) + component
        mass_matrix[dof, dof] += nodal_mass
    end
    return mass_matrix
end

"""
The belt pull and the belt torque as a consistent nodal load on the pulley seat.

The pull is a contact pressure over the half of the seat that faces the load,
fading as the cosine of the angle and directed along the local normal, applied on
the mid hub band only. The torque is a tangential traction over the whole seat.

Both fields are corrected before being returned, and the reason is the keyway: it
removes seat area on one side, so the raw fields carry a resultant they should
not. The transverse residual of the pressure and the net force of the tangential
field are subtracted, then the fields are rescaled to deliver exactly the
requested force and torque. Without that, the torque field alone pushed the shaft
sideways with a seventh of the belt load.

Raises when the seat carries no loaded arc, which means the groups were built on
the wrong region.
"""
function shaft_load_vector(candidate::AssemblyCandidate, mesh::AssemblyMesh,
                           ndof::Int)
    force = zeros(ndof)
    load = collect(candidate.pulley.radial_force)
    load_norm = norm(load)
    load_direction = load ./ load_norm

    # The hub does not pull on the whole circumference: it bears on the shaft
    # over the half turned towards the load, with a contact pressure that fades
    # as the cosine of the angle to the load direction. The traction is normal to
    # the seat, as a contact pressure is. It stays on the mid-hub section: the
    # keyway removes seat area exactly on the loaded side, so spreading the arc
    # over the whole hub length shifts the resultant away from the hub centre.
    seat_nodes = mesh.groups[:pulley_load]
    pressure = Dict{Int, NTuple{2, Float64}}()
    for node in seat_nodes
        y = mesh.nodes[node, 2]
        z = mesh.nodes[node, 3] - candidate.axis_height
        radius = hypot(y, z)
        radius > 0.0 || continue
        normal = (y / radius, z / radius)
        # Outward normal on the loaded side points against the load.
        cosine = -(normal[1] * load_direction[2] + normal[2] * load_direction[3])
        cosine > 0.0 || continue
        pressure[node] = (cosine * normal[1], cosine * normal[2])
    end
    isempty(pressure) && error("The pulley seat carries no loaded contact arc.")
    scale = load_norm / sum(
        value[1] * -load_direction[2] + value[2] * -load_direction[3]
        for value in values(pressure)
    )
    for (node, value) in pressure
        force[3(node - 1) + 2] -= scale * value[1]
        force[3(node - 1) + 3] -= scale * value[2]
    end
    # The keyway breaks the symmetry of the arc, so the transverse residual is
    # removed to keep the resultant exactly along the belt pull.
    transverse = sum(force[3(node - 1) + 2] for node in keys(pressure))
    correction = transverse / length(pressure)
    for node in keys(pressure)
        force[3(node - 1) + 2] -= correction
    end

    # Belt torque, spread over the whole pulley seat as a tangential traction.
    # The seat is not a full circle because of the keyway, so the raw tangential
    # field carries a net force: it is removed, then the field is rescaled to
    # deliver exactly the requested torque.
    torque = belt_torque(candidate.pulley)
    if torque != 0.0
        seat_nodes = mesh.groups[:pulley]
        tangential = Dict{Int, NTuple{2, Float64}}()
        for node in seat_nodes
            y = mesh.nodes[node, 2]
            z = mesh.nodes[node, 3] - candidate.axis_height
            radius = hypot(y, z)
            radius > 0.0 || continue
            tangential[node] = (-z / radius, y / radius)
        end
        isempty(tangential) && error("The pulley seat carries no usable node.")
        mean_y = sum(value[1] for value in values(tangential)) / length(tangential)
        mean_z = sum(value[2] for value in values(tangential)) / length(tangential)
        balanced = Dict(
            node => (value[1] - mean_y, value[2] - mean_z)
            for (node, value) in tangential
        )
        moment = sum(
            mesh.nodes[node, 2] * value[2] -
            (mesh.nodes[node, 3] - candidate.axis_height) * value[1]
            for (node, value) in balanced
        )
        abs(moment) > 0.0 || error("The pulley seat cannot carry a torque.")
        scale = torque / moment
        for (node, value) in balanced
            force[3(node - 1) + 2] += scale * value[1]
            force[3(node - 1) + 3] += scale * value[2]
        end
    end
    return force
end

"""
Mean rotation of a shaft section, recovered from its axial displacements. A ball
bearing only tolerates a small misalignment between its rings, so the seat
rotation is a direct design criterion.
"""
function section_misalignment(candidate::AssemblyCandidate, mesh::AssemblyMesh,
                              displacement::Vector{Float64}, nodes::Vector{Int})
    axial_moment_y = 0.0
    axial_moment_z = 0.0
    inertia_y = 0.0
    inertia_z = 0.0
    for node in nodes
        y = mesh.nodes[node, 2]
        z = mesh.nodes[node, 3] - candidate.axis_height
        axial = displacement[3(node - 1) + 1]
        axial_moment_y -= z * axial
        axial_moment_z += y * axial
        inertia_y += z^2
        inertia_z += y^2
    end
    rotation_y = inertia_y > 0.0 ? axial_moment_y / inertia_y : 0.0
    rotation_z = inertia_z > 0.0 ? axial_moment_z / inertia_z : 0.0
    return hypot(rotation_y, rotation_z)
end

"""
Build the stiffness, mass, load and constraint operators of one candidate.

The mesh gives the shaft; everything else is added to it. The pulley enters as a
lumped mass on its seat, each housing as one degree of freedom per transverse
direction carrying the mass the CAD generator produced, tied to its seat by the
bearing stiffness and to ground by the housing and plate in series. The bearing
stiffness is linearised on the beam theory reaction, since a ball bearing deflects
as the load to the power two thirds and has no single stiffness.

The matrices are therefore four rows wider than the mesh, which every consumer has
to respect: the stress recovery and the field output take the mesh block alone.
Raises on a non-positive housing mass.
"""
function assemble_shaft_system(candidate::AssemblyCandidate, mesh::AssemblyMesh;
                               support_mass_a::Float64,
                               support_mass_b::Float64)
    support_mass_a > 0.0 && support_mass_b > 0.0 ||
        error("Both housing masses must be positive.")
    material = ElasticMaterial(
        3;
        E = candidate.young_modulus,
        ν = candidate.poisson_ratio,
        ρ = candidate.density,
    )
    geometric_data = precompute_geometric_data(
        element_symbol_of(mesh), integration_order_of(mesh), 3,
        mesh.elements, mesh.nodes, material,
    )
    assembled = nothing
    assembly_time = @elapsed assembled = assemble_KMF(
        mesh.elements,
        mesh.nodes,
        material,
        3,
        geometric_data;
        compute_mass = :consistent,
    )
    shaft_dof_count = size(assembled.K, 1)
    # Four degrees of freedom are appended, one per housing and transverse
    # direction, in the order A horizontal, A vertical, B horizontal, B vertical.
    ndof_total = shaft_dof_count + 4
    grow(matrix) = begin
        rows, columns, entries = findnz(sparse(matrix))
        return sparse(rows, columns, entries, ndof_total, ndof_total)
    end
    stiffness = grow(assembled.K)
    structural_mass = grow(assembled.M)

    # The bearing stiffness is linearised on the beam-theory reaction, because a
    # ball bearing deflects as the load to the power two thirds.
    mechanics = analytical_mechanics(candidate)
    support_a = support_stiffness(candidate, mechanics.reaction_a)
    support_b = support_stiffness(candidate, mechanics.reaction_b)
    series(values...) = inv(sum(inv, values))
    housing_dofs = Int[]
    housing_ground_stiffness = Float64[]
    housing_mass = Float64[]
    for (nodes, support, mass) in (
        (mesh.groups[:bearing_a], support_a, support_mass_a),
        (mesh.groups[:bearing_b], support_b, support_mass_b),
    )
        for (component, housing_value) in ((2, support.housing_horizontal),
                                           (3, support.housing_vertical))
            dof = shaft_dof_count + length(housing_dofs) + 1
            ground_value = series(housing_value, support.plate)
            seat = seat_spring_vector(nodes, component, ndof_total)
            housing = sparsevec([dof], [1.0], ndof_total)
            # The bearing acts on the difference between the seat and its
            # housing, the structure grounds the housing. In series at zero
            # frequency this is exactly the single spring it replaces.
            relative = seat - housing
            stiffness = stiffness + support.bearing * (relative * transpose(relative))
            stiffness = stiffness + ground_value * (housing * transpose(housing))
            push!(housing_dofs, dof)
            push!(housing_ground_stiffness, ground_value)
            push!(housing_mass, mass)
        end
    end
    shaft_mass = shaft_mass_from_matrix(structural_mass, size(mesh.nodes, 1))
    pulley_mass_value = pulley_mass(candidate)
    mass_matrix = copy(structural_mass)
    add_lumped_mass!(mass_matrix, mesh.groups[:pulley_load], pulley_mass_value)
    for (dof, mass) in zip(housing_dofs, housing_mass)
        mass_matrix[dof, dof] += mass
    end
    ndof = ndof_total
    return (
        system = AssemblyFiniteElementSystem(
            stiffness,
            mass_matrix,
            shaft_load_vector(candidate, mesh, ndof),
            bearing_constraint_matrix(candidate, mesh, ndof),
            support_a,
            support_b,
            shaft_dof_count,
            housing_dofs,
            housing_ground_stiffness,
            housing_mass,
            shaft_mass,
            pulley_mass_value,
            assembly_time,
        ),
        material = material,
        geometric_data = geometric_data,
    )
end

"""
Write the displacement and stress fields for a viewer, as linear cells even when
the mesh is quadratic: the mid-side nodes stay in the point list unreferenced,
which every reader handles, where a partially quadratic cell is not portable.
Expects a field covering the mesh alone, without the housing degrees of freedom.
"""
function write_static_vtk(path::AbstractString, mesh::AssemblyMesh,
                          displacement::Vector{Float64}, von_mises::Vector{Float64})
    points = permutedims(mesh.nodes)
    # The mid-side nodes stay in the point list but are not referenced: a linear
    # cell per element is enough to view the field.
    corners = corners_of(mesh)
    cells = [MeshCell(VTKCellTypes.VTK_TETRA,
                      [mesh.elements[element, corner] for corner in corners])
             for element in axes(mesh.elements, 1)]
    displacement_field = reshape(displacement, 3, :)
    vtk_grid(path, points, cells) do vtk
        vtk["displacement"] = displacement_field
        vtk["displacement_magnitude"] = vec(sqrt.(sum(displacement_field .^ 2, dims = 1)))
        vtk["von_mises"] = von_mises
    end
    return path * ".vtu"
end
