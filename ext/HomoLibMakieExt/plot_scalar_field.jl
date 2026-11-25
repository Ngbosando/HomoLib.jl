# Tracés de champs scalaires et de squelette de maillage
# (extrait de src/plots/2d/plot_champ_scalaire.jl, sans modification)

"""
    plot_champ_scalaire(nodes, elements, field, element_type; title="", label="Field")

Plot a scalar field on a mesh using Makie. Automatically handles element subdivision
and face type detection based on element type prefix (Tri* or Quad*).

# Arguments
- `nodes::Matrix`: Node coordinates
- `elements::Matrix`: Element connectivity
- `field::Vector`: Scalar field values
- `element_type::Symbol`: Element type (Tri3, Tri6, Quad4, Quad36, etc.)
- `title::String`: Plot title (optional)
- `label::String`: Colorbar label (optional, default: "Field")
"""
function plot_champ_scalaire(nodes, elements, field, element_type; title::String="", label::String="Field")
    subdivided_elements = subdivide_element(elements, element_type)

    # Create geometry objects
    points = [Point2f(row...) for row in eachrow(nodes)]

    is_tri = startswith(string(element_type), "Tri")
    face_type = is_tri ? TriangleFace : QuadFace
    faces = [face_type(element...) for element in eachrow(subdivided_elements)]

    # Create and plot mesh
    mesh_obj = GeometryBasics.Mesh(points, faces)
    fig, ax, plt = mesh(mesh_obj, color = field, colormap = :jet)
    Colorbar(fig[1, 2], plt, label = label)

    if !isempty(title)
        ax.title = title
    end

    return fig
end

function plot_skelleton(nodes, elements,  elemPhase , element_type)
    subdivided_elements = subdivide_element(elements, element_type)
    matrix_tag = most_frequent_phase(elemPhase)
    
    Ne = size(elements,1)
    field = [elemPhase[i] == matrix_tag ? :blue : :red for i in 1:Ne]
    is_tri = startswith(string(element_type), "Tri")
    face_type = is_tri ? TriangleFace : QuadFace

    # Makie colore par sommet : chaque sous-face reçoit ses propres sommets,
    # tous de la couleur de son élément (sous-faces d'un élément consécutives).
    n_sub = length(subdivided_elements) ÷ Ne
    points = Point2f[]
    colors = Symbol[]
    faces = face_type[]
    for (j, sub) in enumerate(subdivided_elements)
        c = field[(j - 1) ÷ n_sub + 1]
        first_vertex = length(points) + 1
        for n in sub
            push!(points, Point2f(nodes[n, 1], nodes[n, 2]))
            push!(colors, c)
        end
        push!(faces, face_type(first_vertex:length(points)...))
    end

    # Create and plot mesh
    mesh_obj = GeometryBasics.Mesh(points, faces)
    fig, ax, plt = mesh(mesh_obj, color = colors)

    
    return fig
end
