"Label tetrahedral volumes joined through triangular faces, not just edges."
function tetra_volume_components(elements)
    size(elements, 2) == 4 || error("Tet4 connectivity is required.")
    parent = collect(axes(elements, 1))
    function root(i)
        while parent[i] != i
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        return i
    end
    owners = Dict{NTuple{3,Int},Int}()
    for (i, cell) in enumerate(eachrow(elements)), omit in 1:4
        face = Tuple(sort([cell[j] for j in 1:4 if j != omit]))
        if haskey(owners, face)
            parent[root(i)] = root(owners[face])
        else
            owners[face] = i
        end
    end
    roots = root.(eachindex(parent))
    identifiers = Dict(r => i for (i, r) in enumerate(unique(roots)))
    return [identifiers[r] for r in roots]
end

function check_tetra_volume_connection(elements; name="sector")
    labels = tetra_volume_components(elements)
    isempty(labels) && error("$name: the tetrahedral mesh is empty.")
    maximum(labels) == 1 || error("$name: $(maximum(labels)) tetrahedral volumes are not connected " *
        "through faces. A point/edge contact is not a bonded blade-foot connection. " *
        "Check the geometry before computing elastic modes; no stiffness was added automatically.")
    return nothing
end
