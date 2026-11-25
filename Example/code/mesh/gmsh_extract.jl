# Shared gmsh -> Julia mesh-extraction helpers (one copy for tri_cable.jl and
# spiral19_mesh.jl).
#
# `get_element_family` and `get_node_count` already exist in HomoLib
# (src/Gmsh/.../modify_connectivity.jl) with identical logic, so we reuse them
# via `import` (they are not exported, but `import M: name` reaches non-exported
# names). HomoLib also has a `reshape_elements`, but it does NOT coerce the
# connectivity to `Int`; the WFEM extraction/partitioning here relies on Int
# element matrices, so we keep an Int-coercing `reshape_elements` below.

import Gmsh: gmsh
import HomoLib: get_element_family, get_node_count

# gmsh element-type integer codes (per the .msh format) keyed by HomoLib symbol.
const GMSH_ELEM_CODE = Dict(
    :Lin2   => 1,  :Lin3   => 8,   :Lin4   => 26,  :Lin5   => 27,  :Lin6   => 28,
    :Tri3   => 2,  :Tri6   => 9,   :Tri10  => 21,  :Tri15  => 23,  :Tri21  => 25,
    :Quad4  => 3,  :Quad8  => 16,  :Quad9  => 10,  :Quad16 => 36,  :Quad25 => 37, :Quad36 => 38,
    :Tet4   => 4,  :Tet10  => 11,  :Tet20  => 29,  :Tet35  => 30,  :Tet56  => 31,
    :Hex8   => 5,  :Hex20  => 17,  :Hex27  => 12,  :Hex64  => 92,  :Hex125 => 93, :Hex216 => 94,
    :Pri6   => 6,  :Pri18  => 13,  :Pri40  => 90,  :Pri75  => 91,  :Pri126 => 106,
    :Pyr5   => 7,  :Pyr14  => 14,  :Pyr30  => 118, :Pyr55  => 119, :Pyr91  => 120,
)

"Element symbol from family + order, e.g. element_symbol(:Tet, 2) -> :Tet10."
element_symbol(family::Symbol, order::Int) =
    Symbol(string(family), get_node_count(family, order))

"Reshape a flat gmsh connectivity vector into an (n_elem x nodes_per_elem)
Int matrix in HomoLib node ordering."
function reshape_elements(elements, element_type::Symbol, element_order::Int)
    n_nodes = get_node_count(get_element_family(element_type), element_order)
    length(elements) % n_nodes == 0 ||
        error("Element list length $(length(elements)) is not divisible by $n_nodes")
    return permutedims(reshape(Int.(elements), n_nodes, :), (2, 1))
end

"""
    gmsh_to_homolib_permutation(element_type, order) -> Vector{Int} or nothing

Column permutation taking gmsh's node ordering to HomoLib's lexicographic
barycentric ordering (the `_tet_nodes` loop in src/Shapes functions/
Tet_shapes.jl). gmsh orders higher-order nodes vertices-first then per-edge,
which does NOT match — assembling raw gmsh connectivity with HomoLib's TetN
shape functions scrambles the parametric map and yields a stable but ~4–9 %
too-soft element (caught via the L(0,1) tube speed: 4834 vs the exact 5055
m/s). HomoLib's own mesh builders (src/Gmsh/3D/simple_struct/*) apply this
same reorder; this extractor must too. Computed by geometric matching of
gmsh's reference node locations (`getElementProperties`) against the
lexicographic reference points. Returns `nothing` for families/orders where
the conventions already coincide (linear elements; only vertices).
"""
function gmsh_to_homolib_permutation(element_type::Symbol, order::Int)
    get_element_family(element_type) === :Tet && order >= 2 || return nothing
    elem_code = GMSH_ELEM_CODE[element_type]
    _, _, _, num_nodes, node_locs, _ = gmsh.model.mesh.getElementProperties(elem_code)
    gpts = [(node_locs[3i-2], node_locs[3i-1], node_locs[3i]) for i in 1:num_nodes]

    # HomoLib lexicographic reference points: nodes (a,b,c,d)=(l,k,j,i) with
    # x=λ2=b/P, y=λ3=c/P, z=λ4=d/P (reference tet (0,0,0),(1,0,0),(0,1,0),(0,0,1)).
    P = order
    ref = NTuple{3, Float64}[]
    for i in 0:P, j in 0:(P - i), k in 0:(P - i - j)
        push!(ref, (k / P, j / P, i / P))
    end
    length(ref) == num_nodes ||
        error("Tet node-count mismatch: lexicographic $(length(ref)) vs gmsh $num_nodes.")

    perm = zeros(Int, num_nodes)
    used = falses(num_nodes)
    for (i, r) in enumerate(ref)
        best = 0; bestd = Inf
        for j in 1:num_nodes
            used[j] && continue
            d = (gpts[j][1] - r[1])^2 + (gpts[j][2] - r[2])^2 + (gpts[j][3] - r[3])^2
            d < bestd && (bestd = d; best = j)
        end
        bestd < 1e-12 || error("No gmsh node matches lexicographic point $r (d²=$bestd).")
        perm[i] = best; used[best] = true
    end
    return perm
end

"Read 3D volume elements of `element_type` from the current gmsh model into an
(n_elem x nodes_per_elem) connectivity matrix in HomoLib node ordering."
function extract_volume_elements(element_type::Symbol, element_order::Integer)
    haskey(GMSH_ELEM_CODE, element_type) ||
        error("Unsupported element_type=$element_type. Known: $(keys(GMSH_ELEM_CODE)).")
    elem_code = GMSH_ELEM_CODE[element_type]
    types, _, conn = gmsh.model.mesh.getElements(3, -1)
    idx = findfirst(==(elem_code), types)
    isnothing(idx) &&
        error("Element $element_type (gmsh code $elem_code) not found. Available codes: $(collect(types)).")
    elements = reshape_elements(conn[idx], element_type, Int(element_order))
    perm = gmsh_to_homolib_permutation(element_type, Int(element_order))
    perm === nothing || (elements = elements[:, perm])
    return elements
end
