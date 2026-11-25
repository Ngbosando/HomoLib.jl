include(joinpath(@__DIR__, "..", "..", "mesh", "article_aircraft_fuselage.jl"))

# =============================================================================
# 1. JUNCTION NODE-COUNT DIAGNOSTIC
# =============================================================================

rad(nodes, n) = hypot(nodes[n, 2], nodes[n, 3])

function junction_node_counts(fr)
    nodes = fr.nodes
    elements = fr.elements
    centx = [sum(nodes[elements[e, :], 1]) / size(elements, 2) for e in axes(elements, 1)]

    p3rows = [e for e in axes(elements, 1) if -1e-6 <= centx[e] <= 4.0 + 1e-6]
    p4rows = [e for e in axes(elements, 1) if 16.0 - 1e-6 <= centx[e] <= 17.6 + 1e-6]

    p3nodes = sort(unique(vec(elements[p3rows, :])))
    p4nodes = sort(unique(vec(elements[p4rows, :])))

    return length(p3nodes), length(p4nodes)
end

# =============================================================================
# 2. DOOR-GEOMETRY PARAMETER SWEEP
# =============================================================================

for radius in (0.0, 0.08, 0.12, 0.18, 0.24, 0.30)
    for door_length in (1.15, 1.2, 1.25)
        fr = article_aircraft_fuselage_gmsh("";
            head_substructures = 13,
            door_angle_width_deg = 67.5,
            door_length = door_length,
            door_centers_deg = (90.0,),
            door_corner_radius = radius,
            write_mesh = false,
            show_gui = false)
        p3, p4 = junction_node_counts(fr)
        println("radius=", radius,
                " door_length=", door_length,
                " total_nodes=", size(fr.nodes, 1),
                " p3_nodes=", p3,
                " p4_nodes=", p4)
    end
end
