# ==============================================================================
# mesh/cable_7_lattice.jl
# ==============================================================================
# Géométrie et maillage 1D du câble 7 brins.
#
# Le type d'élément est transmis par `element_type` et n'est pas limité ici à
# une liste Lin2-Lin5. Le fichier accepte tout élément de ligne connu à la fois
# par HomoLib et par le dictionnaire Gmsh partagé dans `gmsh_extract.jl`.
#
# Aucun matériau, contact, assemblage ou solveur n'est défini dans ce fichier.
# ==============================================================================

using Gmsh: gmsh
using LinearAlgebra
using Printf

import HomoLib: get_element_family, get_node_count

const CABLE7_LATTICE_MESH_VERSION = "2026-08-02-generic-line-elements"

isdefined(@__MODULE__, :GMSH_ELEM_CODE) ||
    include(joinpath(@__DIR__, "gmsh_extract.jl"))

Base.@kwdef struct Cable7LatticeParameters
    central_radius::Float64 = 2.7e-3
    outer_radius_ratio::Float64 = 0.967
    lay_angle_deg::Float64 = 7.9
    cell_length::Float64 = 1.0e-4
    cell_twist_deg::Float64 = 0.149701
    helix_geometry_points::Int = 9
    element_type::Symbol = :Lin3
    n_elements_per_wire::Int = 1
    msh_version::Float64 = 4.1
end

function line_element_node_count(element_type::Symbol)
    get_element_family(element_type) === :Lin ||
        error("$element_type n'est pas un élément de ligne HomoLib.")
    name = String(element_type)
    startswith(name, "Lin") || error("Nom d'élément de ligne invalide: $element_type.")
    node_count = tryparse(Int, name[4:end])
    node_count === nothing && error("Impossible de déduire le nombre de nœuds de $element_type.")
    node_count >= 2 || error("$element_type doit posséder au moins deux nœuds.")
    return node_count
end

function line_element_order(element_type::Symbol)
    node_count = line_element_node_count(element_type)
    order = node_count - 1
    get_node_count(:Lin, order) == node_count ||
        error("$element_type n'est pas cohérent avec l'ordre polynomial $order dans HomoLib.")
    haskey(GMSH_ELEM_CODE, element_type) ||
        error("Aucun code Gmsh n'est enregistré pour $element_type dans gmsh_extract.jl.")
    return order
end

function validate_7_cable_parameters(p::Cable7LatticeParameters)
    p.central_radius > 0.0 || error("central_radius doit être positif.")
    p.outer_radius_ratio > 0.0 || error("outer_radius_ratio doit être positif.")
    0.0 < p.lay_angle_deg < 90.0 || error("lay_angle_deg doit appartenir à (0, 90).")
    p.cell_length > 0.0 || error("cell_length doit être positif.")
    isfinite(p.cell_twist_deg) || error("cell_twist_deg doit être fini.")
    abs(p.cell_twist_deg) > 100.0 * eps(Float64) ||
        error("Le cas parallèle n'appartient pas à cette étude.")
    p.helix_geometry_points >= 3 || error("helix_geometry_points doit être au moins égal à 3.")
    isodd(p.helix_geometry_points) || error("helix_geometry_points doit être impair.")
    p.n_elements_per_wire >= 1 || error("n_elements_per_wire doit être au moins égal à 1.")
    line_element_order(p.element_type)
    return nothing
end

function cable7_lattice_dimensions(p::Cable7LatticeParameters)
    outer_radius = p.outer_radius_ratio * p.central_radius
    centerline_radius = p.central_radius + outer_radius
    reference_lay_angle = deg2rad(p.lay_angle_deg)
    reference_pitch = 2.0 * pi * centerline_radius / tan(reference_lay_angle)
    twist = deg2rad(p.cell_twist_deg)
    effective_pitch = 2.0 * pi * p.cell_length / twist
    effective_lay_angle = atan(centerline_radius * twist / p.cell_length)
    helical_centerline_length = hypot(p.cell_length, centerline_radius * twist)
    return (; outer_radius, centerline_radius, reference_lay_angle, reference_pitch,
            reference_cell_twist = 2.0 * pi * p.cell_length / reference_pitch,
            effective_lay_angle, pitch = effective_pitch, twist,
            helical_centerline_length, cell_length = p.cell_length)
end

function add_named_group(dimension::Integer, entity_tags, name::AbstractString)
    tags = unique(Int.(collect(entity_tags)))
    isempty(tags) && return nothing
    physical_tag = gmsh.model.addPhysicalGroup(Int(dimension), tags)
    gmsh.model.setPhysicalName(Int(dimension), physical_tag, String(name))
    return physical_tag
end

function helix_position(radius::Real, beta0::Real, twist::Real, z::Real, length::Real)
    beta = Float64(beta0) + Float64(z) * Float64(twist) / Float64(length)
    return (Float64(radius) * cos(beta), Float64(radius) * sin(beta), Float64(z))
end

function rotation_about_z(angle::Real)
    c = cos(Float64(angle))
    s = sin(Float64(angle))
    return [c -s 0.0; s c 0.0; 0.0 0.0 1.0]
end

function generalized_rotation(rotation::AbstractMatrix{<:Real})
    size(rotation) == (3, 3) || error("La rotation doit être de taille 3×3.")
    transformation = zeros(Float64, 6, 6)
    transformation[1:3, 1:3] .= rotation
    transformation[4:6, 4:6] .= rotation
    return transformation
end

function mesh_node_of_point(geometric_point::Integer)
    node_tags, _, _ = gmsh.model.mesh.getNodes(0, Int(geometric_point))
    length(node_tags) == 1 ||
        error("Le point géométrique $geometric_point doit porter un seul nœud; reçu $(length(node_tags)).")
    return Int(node_tags[1])
end

function element_connectivity_on_curve(curve_tag::Integer, expected_elements::Integer,
                                       element_type::Symbol)
    order = line_element_order(element_type)
    node_count = line_element_node_count(element_type)
    element_code = GMSH_ELEM_CODE[element_type]
    types, tags_by_type, nodes_by_type = gmsh.model.mesh.getElements(1, Int(curve_tag))
    index = findfirst(==(element_code), types)
    index === nothing &&
        error("La courbe $curve_tag ne contient aucun $element_type. Codes disponibles: $(collect(types)).")

    element_tags = Int.(tags_by_type[index])
    length(element_tags) == expected_elements ||
        error("La courbe $curve_tag doit contenir $expected_elements élément(s) $element_type; reçu $(length(element_tags)).")

    connectivity = reshape_elements(nodes_by_type[index], element_type, order)
    size(connectivity) == (expected_elements, node_count) ||
        error("Connectivité $(size(connectivity)) reçue; taille attendue ($expected_elements, $node_count).")

    element_name, dimension, gmsh_order, number_of_nodes, _, primary_nodes =
        gmsh.model.mesh.getElementProperties(element_code)
    dimension == 1 || error("$element_name n'est pas un élément de ligne.")
    gmsh_order == order || error("Ordre Gmsh $gmsh_order reçu; ordre $order attendu.")
    number_of_nodes == node_count || error("$number_of_nodes nœuds reçus; $node_count attendus.")
    primary_nodes == 2 || error("Un élément de ligne doit posséder deux nœuds primaires.")

    return (; element_type, element_code, element_name = String(element_name),
            element_order = order, nodes_per_element = node_count,
            element_tags, connectivity = Matrix{Int}(connectivity))
end

function orient_line_element!(connectivity::Matrix{Int}, row::Int, xyz, nodes_per_element::Int)
    xyz[connectivity[row, 1]][3] <= xyz[connectivity[row, 2]][3] && return nothing
    old_nodes = copy(connectivity[row, :])
    connectivity[row, 1] = old_nodes[2]
    connectivity[row, 2] = old_nodes[1]
    nodes_per_element > 2 && (connectivity[row, 3:end] .= reverse(old_nodes[3:end]))
    return nothing
end

function extract_cable7_line_mesh(wire_curves::Vector{Int}, back_points::Vector{Int},
                                  front_points::Vector{Int}, dimensions,
                                  number_of_elements_per_wire::Integer,
                                  element_type::Symbol)
    length(wire_curves) == 7 || error("Sept courbes de fil sont requises.")
    length(back_points) == 7 || error("Sept points BACK sont requis.")
    length(front_points) == 7 || error("Sept points FRONT sont requis.")

    element_order = line_element_order(element_type)
    nodes_per_element = line_element_node_count(element_type)
    total_elements = 7 * number_of_elements_per_wire
    raw_connectivity = Matrix{Int}(undef, total_elements, nodes_per_element)
    element_tags = Vector{Int}(undef, total_elements)
    element_wire_ids = Vector{Int}(undef, total_elements)
    wire_element_ranges = Vector{UnitRange{Int}}(undef, 7)
    element_code = 0
    element_name = ""

    first_row = 1
    for wire_index in 1:7
        data = element_connectivity_on_curve(wire_curves[wire_index],
                                             number_of_elements_per_wire,
                                             element_type)
        rows = first_row:first_row + number_of_elements_per_wire - 1
        raw_connectivity[rows, :] .= data.connectivity
        element_tags[rows] .= data.element_tags
        element_wire_ids[rows] .= wire_index - 1
        wire_element_ranges[wire_index] = rows
        element_code = data.element_code
        element_name = data.element_name
        first_row = last(rows) + 1
    end

    raw_node_tags, raw_coordinates, _ = gmsh.model.mesh.getNodes()
    raw_node_tags = Int.(raw_node_tags)
    raw_model_node_count = length(raw_node_tags)
    xyz = Dict{Int,NTuple{3,Float64}}()
    for (index, tag) in enumerate(raw_node_tags)
        xyz[tag] = (Float64(raw_coordinates[3index - 2]),
                    Float64(raw_coordinates[3index - 1]),
                    Float64(raw_coordinates[3index]))
    end

    for wire_index in 1:7
        rows = wire_element_ranges[wire_index]
        row_vector = collect(rows)
        element_sort = sortperm(row_vector; by = row ->
            0.5 * (xyz[raw_connectivity[row, 1]][3] + xyz[raw_connectivity[row, 2]][3]))
        sorted_rows = row_vector[element_sort]
        raw_connectivity[rows, :] .= copy(raw_connectivity[sorted_rows, :])
        element_tags[rows] .= copy(element_tags[sorted_rows])
        for row in rows
            orient_line_element!(raw_connectivity, row, xyz, nodes_per_element)
        end
    end

    used_tags = sort!(unique(vec(raw_connectivity)))
    expected_nodes = 7 * (element_order * number_of_elements_per_wire + 1)
    length(used_tags) == expected_nodes ||
        error("Le maillage compact contient $(length(used_tags)) nœuds; $expected_nodes attendus.")

    tag_to_local = Dict(tag => index for (index, tag) in enumerate(used_tags))
    nodes = Matrix{Float64}(undef, length(used_tags), 3)
    for (index, tag) in enumerate(used_tags)
        nodes[index, :] .= xyz[tag]
    end

    connectivity = reshape([tag_to_local[Int(tag)] for tag in vec(raw_connectivity)],
                           size(raw_connectivity))
    back_nodes = [tag_to_local[tag] for tag in mesh_node_of_point.(back_points)]
    front_nodes = [tag_to_local[tag] for tag in mesh_node_of_point.(front_points)]
    boundary = Set(vcat(back_nodes, front_nodes))
    internal_nodes = [node for node in axes(nodes, 1) if !(node in boundary)]

    beam_orientation = Matrix{Float64}(undef, total_elements, 3)
    for element in axes(connectivity, 1)
        wire_id = element_wire_ids[element]
        if wire_id == 0
            beam_orientation[element, :] .= (0.0, 1.0, 0.0)
        else
            zmid = 0.5 * (nodes[connectivity[element, 1], 3] +
                          nodes[connectivity[element, 2], 3])
            beta = (wire_id - 1) * pi / 3.0 +
                   zmid * dimensions.twist / dimensions.cell_length
            beam_orientation[element, :] .= (-cos(beta), -sin(beta), 0.0)
        end
    end

    rotation_front_to_back = rotation_about_z(-dimensions.twist)
    return (; nodes, node_tags = used_tags, connectivity, raw_model_node_count,
            raw_connectivity, element_tags, element_type, element_code,
            element_name, element_order, nodes_per_element,
            number_of_elements_per_wire, element_wire_ids, wire_element_ranges,
            wire_ids = collect(0:6), central_elements = collect(wire_element_ranges[1]),
            outer_elements = vcat([collect(wire_element_ranges[wire]) for wire in 2:7]...),
            back_nodes, front_nodes, internal_nodes, beam_orientation,
            periodic_pairs = collect(zip(back_nodes, front_nodes)),
            rotation_front_to_back,
            periodic_dof_rotation = generalized_rotation(rotation_front_to_back))
end

function validate_7_cable_lattice(cell; parameters::Cable7LatticeParameters, dimensions)
    require(condition, message) = condition || error("Maillage câble 7 brins invalide: " * message)
    nodes = cell.nodes
    connectivity = cell.connectivity
    order = line_element_order(parameters.element_type)
    nodes_per_element = line_element_node_count(parameters.element_type)
    elements_per_wire = parameters.n_elements_per_wire
    expected_elements = 7 * elements_per_wire
    expected_nodes = 7 * (order * elements_per_wire + 1)
    expected_internal = 7 * (order * elements_per_wire - 1)

    require(size(connectivity) == (expected_elements, nodes_per_element),
            "taille de connectivité incorrecte $(size(connectivity)).")
    require(size(nodes, 1) == expected_nodes,
            "$expected_nodes nœuds attendus; reçu $(size(nodes, 1)).")
    require(length(unique(vec(connectivity))) == expected_nodes,
            "les fils doivent rester disjoints avant l'assemblage du contact.")
    require(length(cell.back_nodes) == 7 && length(cell.front_nodes) == 7,
            "sept nœuds BACK et sept nœuds FRONT sont requis.")
    require(length(cell.internal_nodes) == expected_internal,
            "$expected_internal nœuds internes attendus; reçu $(length(cell.internal_nodes)).")

    for wire_index in 1:7
        rows = cell.wire_element_ranges[wire_index]
        require(length(rows) == elements_per_wire,
                "nombre d'éléments incorrect sur le fil $(wire_index - 1).")
        wire_nodes = sort!(unique(vec(connectivity[rows, :])); by = node -> nodes[node, 3])
        require(length(wire_nodes) == order * elements_per_wire + 1,
                "nombre de nœuds incorrect sur le fil $(wire_index - 1).")
        require(wire_nodes[1] == cell.back_nodes[wire_index],
                "mauvais nœud BACK sur le fil $(wire_index - 1).")
        require(wire_nodes[end] == cell.front_nodes[wire_index],
                "mauvais nœud FRONT sur le fil $(wire_index - 1).")
        require(abs(nodes[wire_nodes[1], 3]) <= 1.0e-13,
                "BACK n'est pas sur z=0 pour le fil $(wire_index - 1).")
        require(abs(nodes[wire_nodes[end], 3] - parameters.cell_length) <= 1.0e-12,
                "FRONT n'est pas sur z=L pour le fil $(wire_index - 1).")
    end

    rotation = cell.rotation_front_to_back
    require(norm(rotation * transpose(rotation) - Diagonal(ones(3)), Inf) <= 1.0e-12,
            "la rotation périodique n'est pas orthogonale.")
    require(abs(det(rotation) - 1.0) <= 1.0e-12,
            "le déterminant de la rotation périodique n'est pas égal à +1.")
    for wire in 1:7
        back = nodes[cell.back_nodes[wire], :]
        front = nodes[cell.front_nodes[wire], :]
        require(norm((rotation * front)[1:2] - back[1:2], Inf) <= 2.0e-10,
                "la correspondance périodique échoue pour le fil $(wire - 1).")
    end
    return true
end

function build_7_cable_lattice(; parameters::Cable7LatticeParameters = Cable7LatticeParameters(),
                               output_path::AbstractString = "cable7_line_cell.msh",
                               write_mesh::Bool = true, show_gui::Bool = false,
                               run_validation::Bool = true, terminal::Integer = 1)
    validate_7_cable_parameters(parameters)
    dimensions = cable7_lattice_dimensions(parameters)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", Int(terminal))
    gmsh.option.setNumber("Mesh.MshFileVersion", parameters.msh_version)
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)
    gmsh.model.add("CABLE7_LINE_WFEM_CELL")
    @printf("[cable7 mesh] version = %s\n", CABLE7_LATTICE_MESH_VERSION)

    geo = gmsh.model.geo
    central_back = geo.addPoint(0.0, 0.0, 0.0)
    central_front = geo.addPoint(0.0, 0.0, parameters.cell_length)
    central_curve = geo.addLine(central_back, central_front)

    outer_curves = Int[]
    outer_back = Int[]
    outer_front = Int[]
    for outer_wire in 1:6
        beta0 = (outer_wire - 1) * pi / 3.0
        geometric_points = Int[]
        for geometric_index in 0:parameters.helix_geometry_points-1
            fraction = geometric_index / (parameters.helix_geometry_points - 1)
            z = fraction * parameters.cell_length
            xyz = helix_position(dimensions.centerline_radius, beta0,
                                 dimensions.twist, z, parameters.cell_length)
            push!(geometric_points, geo.addPoint(xyz...))
        end
        push!(outer_back, first(geometric_points))
        push!(outer_front, last(geometric_points))
        push!(outer_curves, geo.addSpline(geometric_points))
    end

    wire_curves = vcat([central_curve], outer_curves)
    back_points = vcat([central_back], outer_back)
    front_points = vcat([central_front], outer_front)
    geo.synchronize()

    for curve in wire_curves
        gmsh.model.mesh.setTransfiniteCurve(curve, parameters.n_elements_per_wire + 1)
    end

    add_named_group(1, [central_curve], "CENTRAL_WIRE")
    add_named_group(1, outer_curves, "OUTER_WIRES")
    add_named_group(1, wire_curves, "ALL_WIRES")
    for outer_wire in 1:6
        add_named_group(1, [outer_curves[outer_wire]], "OUTER_WIRE_$outer_wire")
    end
    add_named_group(0, back_points, "BACK_NODES")
    add_named_group(0, front_points, "FRONT_NODES")

    gmsh.model.mesh.generate(1)
    element_order = line_element_order(parameters.element_type)
    gmsh.model.mesh.setOrder(element_order)
    element_order > 1 && gmsh.model.mesh.optimize("HighOrder")

    cell = extract_cable7_line_mesh(wire_curves, back_points, front_points,
                                    dimensions, parameters.n_elements_per_wire,
                                    parameters.element_type)
    run_validation && validate_7_cable_lattice(cell; parameters, dimensions)

    if write_mesh
        mkpath(dirname(abspath(String(output_path))))
        gmsh.write(String(output_path))
    end

    @printf("\n[Cable7 %s Gmsh cell]\n", String(parameters.element_type))
    @printf("  ordre polynomial          = %d\n", element_order)
    @printf("  rayons central/périph.    = %.9e / %.9e m\n",
            parameters.central_radius, dimensions.outer_radius)
    @printf("  rayon hélicoïdal          = %.9e m\n", dimensions.centerline_radius)
    @printf("  angle d'hélice            = %.6f deg\n", rad2deg(dimensions.effective_lay_angle))
    @printf("  pas / longueur cellule    = %.9e / %.9e m\n",
            dimensions.pitch, parameters.cell_length)
    @printf("  rotation cellule          = %.9e rad (%.6f deg)\n",
            dimensions.twist, rad2deg(dimensions.twist))
    @printf("  éléments par fil          = %d\n", parameters.n_elements_per_wire)
    @printf("  éléments / nœuds totaux   = %d / %d\n",
            size(cell.connectivity, 1), size(cell.nodes, 1))
    @printf("  nœuds frontière / internes= %d / %d\n",
            length(cell.back_nodes) + length(cell.front_nodes),
            length(cell.internal_nodes))

    if show_gui
        gmsh.option.setNumber("Geometry.Points", 1)
        gmsh.option.setNumber("Geometry.Curves", 1)
        gmsh.fltk.run()
    end

    result = (; parameters, dimensions, mesh = cell,
              geometric = (; wire_curves, central_curve, outer_curves,
                            back_points, front_points))
    gmsh.finalize()
    return result
end
