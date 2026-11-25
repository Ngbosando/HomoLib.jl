# gmsh/2d/plate_inclusion/node_processing.jl — Connectivité, groupes physiques, noeuds périodiques et de bord
# (fusion de 5 fichiers, sans modification)

# ---------- ex modify_connectivity.jl ----------
"""
    reshape_elements(elements, element_type, element_order)

    Reshape element connectivity array into proper matrix format.

    # Arguments
    - "elements": Flat array of node connectivity
    - "element_type": Element type symbol (e.g., :Tri3, :Quad4)
    - "element_order": Polynomial order of elements

    # Returns
    Matrix with shape (n_elements, nodes_per_element)

    # Notes
    - Validates element family and order
    - Checks for proper array length
    - Uses element configuration dictionary
""" function reshape_elements(elements, element_type, element_order)
    family = get_element_family(element_type)
    n_nodes = get_node_count(family, element_order)
    check_element_length(elements, n_nodes)

    elements_matrix = reshape(elements, n_nodes, :)
  
    return permutedims(elements_matrix, (2, 1))
end

function get_element_family(element_type)
    family_match = match(r"^[A-Za-z]+", string(element_type))
    isnothing(family_match) && error("Invalid element type: $element_type")
    return Symbol(family_match.match)
end

function get_node_count(family, order)
    config = get_element_config(family)
    haskey(config, order) || error("Unsupported order $order for $family elements")
    return config[order] 
end

function check_element_length(elements, n_nodes)
    if length(elements) % n_nodes != 0
        error("Element list length $(length(elements)) is not divisible by $n_nodes")
    end
end

function get_element_config(family)
    element_configs = Dict(
        :Lin => Dict(1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6),
        :Tri => Dict(1 => 3, 2 => 6, 3 => 10, 4 => 15, 5 => 21),
        :Quad => Dict(1 => 4, 2 => 9, 3 => 16, 4 => 25, 5 => 36),
        :Tet => Dict(1 => 4, 2 => 10, 3 => 20, 4 => 35, 5 => 56),
        :Hex => Dict(1 => 8, 2 => 27, 3 => 64, 4 => 125, 5 => 216),
        :Pri => Dict(1 => 6, 2 => 18, 3 => 40, 4 => 75, 5 => 126),
        :Pyramid => Dict(1 => 5, 2 => 13, 3 => 30, 4 => 55, 5 => 91)
    )
    haskey(element_configs, family) || error("Unsupported element family: $family")
    return element_configs[family]
end

# ---------- ex assign_PhysicalGroups.jl ----------
"""
    assign_physical_groups()

    Assign physical groups to elements in GMSH model.

    # Returns
    Tuple containing:
    - "ConnectElemPhase": Physical tag for each element
    - "PhysicalGroups": List of all physical groups

    # Notes
    - Queries GMSH for physical group assignments
    - Returns sorted element-phase pairs
""" function assign_physical_groups()
    PhysicalGroups = gmsh.model.getPhysicalGroups(2)
    element_phys_pairs::Vector{Tuple{Int64, Int64}} = Tuple{Int64, Int64}[]
    for (dim, phys_tag) in PhysicalGroups
        entity_tags = gmsh.model.getEntitiesForPhysicalGroup(dim, phys_tag)
        for entity_tag in entity_tags
            elem_types, elem_tag_arrays = gmsh.model.mesh.getElements(dim, entity_tag)
            for (elem_type, elem_tags) in zip(elem_types, elem_tag_arrays)
                elem_tags = convert.(Int64, elem_tags)
                for elem in elem_tags
                    push!(element_phys_pairs, (elem, phys_tag))
                end
            end
        end
    end
    # Sort the element-physical tag pairs by element ID
    sort!(element_phys_pairs, by = x -> x[1])
    # Extract physical tags in the sorted order
    ConnectElemPhase = Int64[pair[2] for pair in element_phys_pairs]
    return ConnectElemPhase, PhysicalGroups
end



# ---------- ex sort_periodic_nodes.jl ----------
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

# ---------- ex filter_and_sort_nodes.jl ----------
"""
    filter_and_sort_nodes(node_tag, nodes_x, nodes_y, elements)

Filter and sort nodes based on their node_tags and elementsivity.

# Arguments
- `node_tag::Array{Int64}`: Array of node node_tags.
- `nodes_x::Array{Float64}`: Array of x-coordinates of nodes.
- `nodes_y::Array{Float64}`: Array of y-coordinates of nodes.
- `elements::Array{Int64, 2}`: elementsivity matrix.

# Returns
- `Array{Float64, 2}`: Sorted array of nodes with their coordinates.
"""
function filter_and_sort_nodes(node_tag, nodes_x, nodes_y, elements)
    u_node_tag = unique(vec(elements))  
    node_tag = convert.(Int64, node_tag)
    node_tag = hcat(node_tag, nodes_x, nodes_y)
    node_tag = filter(row -> row[1] in u_node_tag, eachrow(node_tag))
    node_tag = stack(node_tag)'
    sorted_indices = sortperm(node_tag[:, 1])
    nodes = node_tag[sorted_indices, :]
    return nodes[:, 2:end]
end

function filter_and_sort_nodes_3d(node_tag, nodes_x, nodes_y, nodes_z, elements)
    u_node_tag = unique(vec(elements))
    node_tag = convert.(Int64, node_tag)

    node_tag = hcat(node_tag, nodes_x, nodes_y, nodes_z)
    node_tag = filter(row -> row[1] in u_node_tag, eachrow(node_tag))
    node_tag = stack(node_tag)'
    
    sorted_indices = sortperm(node_tag[:, 1])
    nodes = node_tag[sorted_indices, :]

    return nodes[:, 2:end]
end

function get_surface_nodes_from_physical_group(phys_tag::Int)
    entity_tags = gmsh.model.getEntitiesForPhysicalGroup(2, phys_tag)

    all_nodes = Int[]
    for surf in entity_tags
        tags, _, _ = gmsh.model.mesh.getNodes(2, surf, true, false)
        append!(all_nodes, Int.(tags))
    end

    return unique(all_nodes)
end

# ---------- ex extract_border_nodes_from_elements.jl ----------
"""
    extract_border_nodes_from_elements(dim::Int; tol=1e-6, box_size=(1.0,1.0,1.0), inclusion_borders)

    Extract border nodes from mesh elements.

    # Arguments
    - "dim": Dimension of elements (2 for 2D)

    # Keyword Arguments
    - "tol": Tolerance for boundary detection
    - "box_size": Domain dimensions (Lx, Ly, Lz)
    - "inclusion_borders": List of inclusion boundary curves

    # Returns
    Dictionary mapping boundary names to element connectivity matrices

    # Notes
    - Identifies elements on plate boundaries by centroid position
    - Handles inclusion boundaries separately
    - Returns dictionary with :left, :right, :bottom, :top and inclusion boundaries
"""
function extract_border_nodes_from_elements(dim::Int; tol=1e-6, box_size=(1.0,1.0,1.0), inclusion_borders)
    # Prepare dict: side name => Vector of element connectivity vectors
    sides = Dict{Symbol, Matrix{Int}}()
    # Plate boundaries: collect element connectivity whose centroids lie on borders
    elemTypes, elemTags, nodeTags = gmsh.model.mesh.getElements(dim)
    Lx, Ly, Lz = box_size
    for side in (:left, :right, :bottom, :top)
        sides[side] = Array{Int,2}(undef, 0, 0)
    end
    # Identify typical connectivity size by first element
    if !isempty(elemTypes)
        n0 = gmsh.model.mesh.getElementProperties(elemTypes[1])[4]
        # initialize with zero rows, n0 columns
        for side in keys(sides)
            sides[side] = Array{Int,2}(undef, 0, n0)
        end
    end
    # Loop through elements
    for (etype, etags, nids) in zip(elemTypes, elemTags, nodeTags)
        n_per = gmsh.model.mesh.getElementProperties(etype)[4]
        for (i, tag) in enumerate(etags)
            conn = nids[(i-1)*n_per+1 : i*n_per]
            # centroid
            coords = [gmsh.model.mesh.getNode(n)[1] for n in conn]
            mx = mean(p[1] for p in coords)
            my = mean(p[2] for p in coords)
            # test each plate side
            if abs(mx - 0.0) < tol
                sides[:left] = vcat(sides[:left], reshape(conn, 1, n_per))
            elseif abs(mx - Lx) < tol
                sides[:right] = vcat(sides[:right], reshape(conn, 1, n_per))
            end
            if abs(my - 0.0) < tol
                sides[:bottom] = vcat(sides[:bottom], reshape(conn, 1, n_per))
            elseif abs(my - Ly) < tol
                sides[:top] = vcat(sides[:top], reshape(conn, 1, n_per))
            end
        end
    end
    # Inclusion borders: each arc defines curve elements (1D) connectivity
    if inclusion_borders !==nothing
        for (i, arcs) in enumerate(inclusion_borders)
            key = Symbol("inclusion_$(i)")
            # determine element size for curves: first arc
            if !isempty(arcs)
                # assume all curves same etype
                etypes, etags, nodeTags1 = gmsh.model.mesh.getElements(1, arcs[1])
                n_per_curve = gmsh.model.mesh.getElementProperties(etypes[1])[4]
                sides[key] = Array{Int,2}(undef, 0, n_per_curve)
            else
                sides[key] = zeros(Int, 0, 0)
            end
            for arc in arcs
                etypes, etags, nodeTags1 = gmsh.model.mesh.getElements(1, arc)
                for (etype, etags2, nids2) in zip(etypes, etags, nodeTags1)
                    n_per = gmsh.model.mesh.getElementProperties(etype)[4]
                    for j in 1:length(etags2)
                        conn = nids2[(j-1)*n_per+1 : j*n_per]
                        sides[key] = vcat(sides[key], reshape(conn, 1, n_per))
                    end
                end
            end
        end
    end
    return sides
end
