# Article problem definition shared by the aircraft mesh and FRF drivers.

# =============================================================================
# 1. ARTICLE MODEL DEFINITION
# =============================================================================

function aircraft_fuselage_article_problem()
    return (
        material = (
            E = 7.0e10,
            rho = 2700.0,
            nu = 0.3,
            eta = 0.01,
        ),
        frequency = (
            fmin = 20.0,
            fmax = 200.0,
            df = 0.2,
        ),
        shell = (
            diameter = 4.0,
            radius = 2.0,
            skin_thickness = 0.001,
        ),
        stiffeners = (
            height = 0.035,
            circumferential_thickness = 0.005,
            axial_thickness = 0.002,
            frame_spacing = 0.4,
            stringer_angle_spacing_deg = 11.25,
        ),
        substructure = (
            name = :stiffened_cylindrical_shell_cell,
            length = 0.4,
            boundary_groups = (:BACK, :FRONT),
        ),
        periodic_structures = (
            P1 = (
                cells = 30,
                length = 12.0,
                x_interval = (4.0, 16.0),
                left_interface = :Interface_P3_P1,
                right_interface = :Interface_P1_P4,
            ),
            P2 = (
                cells = 10,
                length = 4.0,
                x_interval = (17.6, 21.6),
                left_interface = :Interface_P4_P2,
                right_boundary = :Loaded_right_end,
            ),
        ),
        junctions = (
            P3 = (
                kind = :parabolic_head_without_stiffeners,
                length = 4.0,
                x_interval = (0.0, 4.0),
                interfaces = (:Interface_P3_P1,),
            ),
            P4 = (
                kind = :door_cylinder_coupling_junction,
                length = 1.6,
                x_interval = (16.0, 17.6),
                interfaces = (:Interface_P1_P4, :Interface_P4_P2),
            ),
        ),
        boundary_conditions = (
            dirichlet = (),
            load = (
                group = :Loaded_right_end,
                type = :two_opposed_vertical_forces,
            ),
            measurement = (
                group = :Loaded_right_end,
                quantity = :velocity,
            ),
        ),
    )
end

# =============================================================================
# 2. ARTICLE LOAD AND OBSERVATION
# =============================================================================

function aircraft_fuselage_opposed_vertical_load(nodes, physical_nodes;
                                                 force::Real = 1.0,
                                                 group::AbstractString = "Loaded_right_end",
                                                 tol::Real = 1e-8)
    candidates = if haskey(physical_nodes, group) && !isempty(physical_nodes[group])
        physical_nodes[group]
    else
        coords_scale = max(1.0, maximum(abs.(nodes)))
        tol_f = max(Float64(tol), 1e-10 * coords_scale)
        x_max = maximum(nodes[:, 1])
        Int64[n for n in 1:size(nodes, 1) if abs(nodes[n, 1] - x_max) <= tol_f]
    end
    isempty(candidates) && error("Physical group $group is empty.")

    top_node = candidates[argmax(nodes[candidates, 2])]
    bottom_node = candidates[argmin(nodes[candidates, 2])]

    force_vector = zeros(ComplexF64, 6 * size(nodes, 1))
    uy(n) = 6 * (n - 1) + 2
    force_vector[uy(top_node)] += Float64(force)
    force_vector[uy(bottom_node)] -= Float64(force)

    return (
        force = force_vector,
        top_node = top_node,
        bottom_node = bottom_node,
        loaded_nodes = (top_node, bottom_node),
        loaded_dofs = (uy(top_node), uy(bottom_node)),
    )
end

# =============================================================================
# 3. BOUNDARY-CONDITION RECORD
# =============================================================================

function aircraft_fuselage_boundary_conditions(nodes, physical_nodes;
                                               force::Real = 1.0,
                                               group::AbstractString = "Loaded_right_end",
                                               tol::Real = 1e-8)
    load = aircraft_fuselage_opposed_vertical_load(nodes, physical_nodes;
                                                   force = force,
                                                   group = group,
                                                   tol = tol)
    return (
        clamp_nodes = Int64[],
        clamp_dofs = Int64[],
        force = load.force,
        load_nodes = collect(load.loaded_nodes),
        load_dofs = collect(load.loaded_dofs),
        obs_nodes = collect(load.loaded_nodes),
        obs_dofs = collect(load.loaded_dofs),
    )
end
