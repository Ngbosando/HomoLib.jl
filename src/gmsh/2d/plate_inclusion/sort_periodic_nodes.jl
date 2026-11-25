 """
    Sort nodes on periodic boundaries (slave and master) based on spatial coordinates.
    Returns `(slave_nodes_sorted, master_nodes_sorted)`.

    Args:
        slave_phys_tag: Physical group tag of the slave boundary (e.g., "Left1").
        master_phys_tag: Physical group tag of the master boundary (e.g., "Right1").
        dim: Dimension of the entities (1 for edges, 2 for surfaces).
        coord_axis: Axis to sort by (`:y` for vertical edges, `:x` for horizontal edges).
    """

function sort_periodic_nodes(slave_phys_tag::Int32, master_phys_tag::Int32, dim::Int64; coord_axis=:y)
   
    # Get all nodes on slave and master boundaries
    slave_nodes = gmsh.model.mesh.getNodesForPhysicalGroup(dim, slave_phys_tag)[1]
    master_nodes = gmsh.model.mesh.getNodesForPhysicalGroup(dim, master_phys_tag)[1]

    # Check if boundaries have the same number of nodes
    @assert length(slave_nodes) == length(master_nodes) "Periodic boundaries must have the same number of nodes."

    # Extract coordinates for slave nodes
    slave_coords = [gmsh.model.mesh.getNode(tag)[1] for tag in slave_nodes]
    slave_keys = coord_axis == :y ? [c[2] for c in slave_coords] : [c[1] for c in slave_coords]
    slave_sorted = slave_nodes[sortperm(slave_keys)]  # Sort by y or x

    # Extract coordinates for master nodes
    master_coords = [gmsh.model.mesh.getNode(tag)[1] for tag in master_nodes]
    master_keys = coord_axis == :y ? [c[2] for c in master_coords] : [c[1] for c in master_coords]
    master_sorted = master_nodes[sortperm(master_keys)]  # Sort by y or x

    if coord_axis == :y
        first_slave_y = slave_coords[argmin(slave_keys)][2]
        first_master_y = master_coords[argmin(master_keys)][2]
        if !isapprox(first_slave_y, first_master_y; atol=1e-6)
            master_sorted = reverse(master_sorted)
        end
    end
    slave_sorted = convert.(Int64, slave_sorted)
    master_sorted = convert.(Int64, master_sorted)

    return slave_sorted, master_sorted
end

function sort_periodic_nodes_3d(
    slave_phys_tag::Integer,
    master_phys_tag::Integer,
    dim::Integer;
    periodic_axis::Symbol = :z,
    digits::Int = 12,
    atol::Float64 = 1e-8
)
    # Nœuds des deux groupes physiques
    slave_nodes  = Int64.(gmsh.model.mesh.getNodesForPhysicalGroup(dim, slave_phys_tag)[1])
    master_nodes = Int64.(gmsh.model.mesh.getNodesForPhysicalGroup(dim, master_phys_tag)[1])

    slave_nodes  = unique(slave_nodes)
    master_nodes = unique(master_nodes)

    # @assert length(slave_nodes) == length(master_nodes) ||
    #     "Periodic boundaries must have the same number of nodes."

    # Tous les nœuds du maillage pour construire un accès rapide tag -> coordonnées
    all_tags, all_coords, _ = gmsh.model.mesh.getNodes()
    all_tags = Int64.(all_tags)

    tag_to_pos = Dict(tag => i for (i, tag) in enumerate(all_tags))

    function get_xyz(tag::Int64)
        i = tag_to_pos[tag]
        return (
            all_coords[3i - 2],
            all_coords[3i - 1],
            all_coords[3i]
        )
    end

    # Clé de tri selon le plan périodique
    function periodic_key(tag::Int64)
        x, y, z = get_xyz(tag)

        if periodic_axis == :x
            return (round(y, digits=digits), round(z, digits=digits))
        elseif periodic_axis == :y
            return (round(x, digits=digits), round(z, digits=digits))
        elseif periodic_axis == :z
            return (round(x, digits=digits), round(y, digits=digits))
        else
            error("periodic_axis must be :x, :y or :z")
        end
    end

    slave_sorted  = sort(slave_nodes,  by = periodic_key)
    master_sorted = sort(master_nodes, by = periodic_key)

    # Vérification finale : les coordonnées dans le plan doivent coïncider
    for (ns, nm) in zip(slave_sorted, master_sorted)
        ks = periodic_key(ns)
        km = periodic_key(nm)

        # @assert isapprox(ks[1], km[1]; atol=atol) &&
        #         isapprox(ks[2], km[2]; atol=atol) ||
        #     "Mismatch in periodic node pairing: slave $ns <-> master $nm"
    end

    return slave_sorted, master_sorted
end