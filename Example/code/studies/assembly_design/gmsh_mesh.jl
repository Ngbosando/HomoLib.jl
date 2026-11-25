include(joinpath(@__DIR__, "..", "..", "mesh", "gmsh_extract.jl"))

# Element order is a run-time choice. Tet10 is the reference: the shaft is
# bending dominated and carries a keyway, which a constant-strain Tet4 cannot
# represent, and it runs about 6 % softer. Tet4 stays available for a broad
# sweep, where the cost per candidate matters more than the last percent.
const TET_ELEMENT = Dict(1 => :Tet4, 2 => :Tet10)
const TET_INTEGRATION_ORDER = Dict(1 => 2, 2 => 3)
# Corner nodes of the HomoLib lexicographic ordering, to write a linear VTK cell.
const TET_CORNERS = Dict(1 => (1, 2, 3, 4), 2 => (1, 3, 6, 10))

struct AssemblyMesh
    nodes::Matrix{Float64}
    elements::Matrix{Int}
    groups::Dict{Symbol, Vector{Int}}
    element_order::Int
    msh_path::String
    elapsed::Float64
end

"""HomoLib element name matching the order the mesh was generated at."""
element_symbol_of(mesh::AssemblyMesh) = TET_ELEMENT[mesh.element_order]

"""Quadrature order that integrates that element exactly."""
integration_order_of(mesh::AssemblyMesh) = TET_INTEGRATION_ORDER[mesh.element_order]

"""
Local indices of the four corner nodes, for writing a linear cell out of a mesh
that may be quadratic. The mid-side nodes stay in the file but go unreferenced,
which is what a viewer expects rather than a broken cell.
"""
corners_of(mesh::AssemblyMesh) = TET_CORNERS[mesh.element_order]

"""
Surfaces of the imported solid that run along a given axial interval, found by
bounding box rather than by tag, because STEP numbering is not stable between two
candidates of the grammar.

A surface is kept when it overlaps the interval over more than three quarters of
its length and is itself no shorter than that, which selects the cylindrical seat
and rejects the end faces and the fillets that touch it. Returns an empty vector
when nothing matches, which the caller turns into an error.
"""
function axial_surface_entities(interval::Tuple{Float64, Float64})
    x0, x1 = interval
    length_x = x1 - x0
    entities = Int[]
    for (dim, tag) in gmsh.model.getEntities(2)
        bounds = gmsh.model.getBoundingBox(dim, tag)
        overlap = min(bounds[4], x1) - max(bounds[1], x0)
        span = bounds[4] - bounds[1]
        overlap > 0.75length_x && span > 0.75length_x && push!(entities, tag)
    end
    return unique(entities)
end

"""
Tag a set of entities so the mesh carries named regions. Raises rather than write
an empty group: a seat that selected no surface would silently produce a mesh
with no boundary to load, and the error is far cheaper found here.
"""
function add_named_physical_group(dim::Int, entities::AbstractVector{<:Integer}, name::String)
    isempty(entities) && error("No Gmsh entities found for physical group $name.")
    tag = gmsh.model.addPhysicalGroup(dim, Int.(entities))
    gmsh.model.setPhysicalName(dim, tag, name)
    return tag
end

"""
Read back what Gmsh just meshed as a dense node table and a connectivity table.

Gmsh hands out sparse, unordered node tags; they are renumbered here into one
contiguous block so the matrices can go straight into the assembler. The
connectivity comes from the shared extractor, which already permutes the columns
from the Gmsh convention to the HomoLib lexicographic one, a permutation that is
not optional: a quadratic tetrahedron read in the Gmsh order assembles a stable
but wrong element.
"""
function compact_tet_mesh(element_order::Int)
    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    tags = Int.(node_tags)
    order = sortperm(tags)
    nodes = Matrix{Float64}(undef, length(tags), 3)
    tag_to_index = Dict{Int, Int}()
    for (index, source_index) in enumerate(order)
        tag = tags[source_index]
        tag_to_index[tag] = index
        nodes[index, 1] = coordinates[3source_index - 2]
        nodes[index, 2] = coordinates[3source_index - 1]
        nodes[index, 3] = coordinates[3source_index]
    end

    # Columns already reordered from gmsh to the HomoLib lexicographic ordering.
    raw = extract_volume_elements(TET_ELEMENT[element_order], element_order)
    elements = Matrix{Int}(undef, size(raw, 1), size(raw, 2))
    for element in axes(raw, 1), local_node in axes(raw, 2)
        elements[element, local_node] = tag_to_index[raw[element, local_node]]
    end
    return nodes, elements
end

"""
Nodes lying on a cylindrical seat, selected geometrically rather than from the
mesh groups, because the loads and the springs act on a surface of revolution
that no single Gmsh entity covers once the solid is split by fillets.

Tolerances follow the element size, so the selection does not depend on how fine
the mesh is; the radial one is also floored, so a very coarse mesh still catches
the seat. Raises when nothing is on the seat, since a silent empty group would
give a load vector of zero and a static solve that looks converged.
"""
function cylindrical_nodes(nodes::Matrix{Float64}, interval::Tuple{Float64, Float64},
                           radius::Float64, axis_height::Float64,
                           mesh_size::Float64)
    x0, x1 = interval
    radial_tolerance = max(0.45mesh_size, 2.0e-4)
    axial_tolerance = 0.15mesh_size
    selected = Int[]
    for node in axes(nodes, 1)
        x, y, z = nodes[node, :]
        radial_position = hypot(y, z - axis_height)
        if x >= x0 - axial_tolerance && x <= x1 + axial_tolerance &&
           abs(radial_position - radius) <= radial_tolerance
            push!(selected, node)
        end
    end
    isempty(selected) && error("No mesh nodes found on interval $interval at radius $radius.")
    return selected
end

"""
Narrow band of a seat around one section, used to apply the belt pull over the
middle of the hub instead of over its whole length.

The band is the closest ring of nodes plus a third of an element, so it holds one
or two rings whatever the mesh size. Keeping the load central matters: spread over
the full hub it shifts the axial centroid of the pressure and the two bearing
reactions no longer split as beam theory says they should.
"""
function central_section_nodes(nodes::Matrix{Float64}, surface_nodes::Vector{Int},
                               center::Float64, mesh_size::Float64)
    distances = [abs(nodes[node, 1] - center) for node in surface_nodes]
    minimum_distance = minimum(distances)
    band = minimum_distance + 0.35mesh_size
    selected = [
        node for (node, distance) in zip(surface_nodes, distances)
        if distance <= band
    ]
    length(selected) >= 3 || error("Too few nodes were found on the pulley load section.")
    return selected
end

"""
Nodes of the shaft end that faces the driven machine. The belt torque enters at
the pulley and has to leave the shaft somewhere: this face carries the coupling,
so it is where the torsional reaction is applied.
"""
function end_face_nodes(nodes::Matrix{Float64}, x_end::Float64, mesh_size::Float64)
    tolerance = 0.30mesh_size
    selected = [node for node in axes(nodes, 1)
                if abs(nodes[node, 1] - x_end) <= tolerance]
    length(selected) >= 3 || error("Too few nodes on the shaft output face.")
    return selected
end

"""
Mesh the shaft solid and return it with the node groups the analysis needs.

Only the shaft is meshed; the housings enter the model later as stiffness and
mass. The STEP file is imported in metres, meshed at the candidate size with
curvature refinement, written to disk beside the other artefacts, then read back
renumbered. The named groups are rebuilt geometrically afterwards rather than
taken from the physical groups, because the load and spring regions are surfaces
of revolution that the imported topology splits.

Side effects: writes the `.msh` file, and initialises and finalises the global
Gmsh session, so no other Gmsh work may run concurrently in this process. Raises
if the STEP file is missing, if the import produces no entity, or if any group
comes out too small to carry a load.
"""
function mesh_shaft(candidate::AssemblyCandidate, shaft_step::AbstractString,
                    output_dir::AbstractString; element_order::Int = 2)
    haskey(TET_ELEMENT, element_order) ||
        error("The shaft mesh supports element order 1 or 2, not $element_order.")
    isfile(shaft_step) || error("Shaft STEP file does not exist: $shaft_step")
    ranges = shaft_ranges(candidate)
    msh_path = joinpath(output_dir, candidate.id * "_shaft.msh")

    # Every exit finalises. Gmsh keeps one global session, so a model that
    # fails to mesh is still loaded when the next candidate calls initialize,
    # which is then a no-op on the broken session: the mesh comes back empty
    # and every candidate after the first failure is rejected for an element
    # type its own geometry has. One bad shaft cost a whole slice of 200.
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setString("Geometry.OCCTargetUnit", "M")
        gmsh.option.setNumber("Mesh.ElementOrder", element_order)
        gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)
        gmsh.option.setNumber("Mesh.MeshSizeMin", 0.70candidate.mesh_size)
        gmsh.option.setNumber("Mesh.MeshSizeMax", candidate.mesh_size)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 18)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)
        gmsh.model.add(candidate.id * "_shaft")
        imported = gmsh.model.occ.importShapes(abspath(shaft_step), true, "step")
        isempty(imported) && error("Gmsh imported no entities from $shaft_step.")
        gmsh.model.occ.synchronize()

        volumes = [tag for (dim, tag) in gmsh.model.getEntities(3) if dim == 3]
        add_named_physical_group(3, volumes, "SHAFT")
        add_named_physical_group(2, axial_surface_entities(ranges.bearing_a), "BEARING_A_SEAT")
        add_named_physical_group(2, axial_surface_entities(ranges.pulley), "PULLEY_INTERFACE")
        add_named_physical_group(2, axial_surface_entities(ranges.bearing_b), "BEARING_B_SEAT")

        elapsed = @elapsed gmsh.model.mesh.generate(3)
        gmsh.write(msh_path)
        nodes, elements = compact_tet_mesh(element_order)
        bearing_radius = candidate.bearing_diameter / 2
        pulley_radius = candidate.pulley.bore / 2
        pulley_nodes = cylindrical_nodes(
            nodes, ranges.pulley, pulley_radius, candidate.axis_height, candidate.mesh_size,
        )
        pulley_center = sum(ranges.pulley) / 2
        output_x = candidate.retention_side === :right ?
            ranges.shaft[1] : ranges.shaft[2]
        groups = Dict(
            :output_end => end_face_nodes(nodes, output_x, candidate.mesh_size),
            :bearing_a => cylindrical_nodes(
                nodes, ranges.bearing_a, bearing_radius, candidate.axis_height, candidate.mesh_size,
            ),
            :pulley => pulley_nodes,
            :pulley_load => central_section_nodes(
                nodes, pulley_nodes, pulley_center, candidate.mesh_size,
            ),
            :bearing_b => cylindrical_nodes(
                nodes, ranges.bearing_b, bearing_radius, candidate.axis_height, candidate.mesh_size,
            ),
        )
        return AssemblyMesh(nodes, elements, groups, element_order,
                            msh_path, elapsed)
    finally
        gmsh.finalize()
    end
end
