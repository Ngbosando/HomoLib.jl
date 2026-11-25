# Degenerated elements and serendipity interpolation

`Quad8`, `Hex20` and `Pri15` are native HomoLib elements. Their node ordering
matches Gmsh element types 16, 17 and 18. Existing complete elements (`Quad9`,
`Hex27`, `Pri18`) and the historical tensor ordering of `Hex8` are unchanged.

Repeated node IDs in an ANSYS-style quadrilateral/hexahedral record describe
a different element topology. Normalize that record **before** geometric
precomputation, rather than integrating a singular parent element.

```julia
using HomoLib

# SOLID186 wedge: 20 slots, 15 distinct global node IDs.
slots = [1,2,3,3,4,5,6,6,7,10,3,8,13,15,6,14,9,11,12,12]
native = normalize_degenerate_connectivity(:Hex20, slots; ordering=:ansys)
@assert native.element_type == :Pri15
@assert native.connectivity == collect(1:15)

# Reverse conversion for an exporter:
slots_again = expand_degenerate_connectivity(:Hex20, :Pri15,
                                            native.connectivity;
                                            ordering=:ansys)
```

Supported collapses:

| Parent | Native target |
|---|---|
| Quad4 | Tri3 |
| Quad8 | Tri6 |
| Hex8 | Pri6, Tet4, Pyr5 |
| Hex20 | Pri15, Tet10 |

Intact parent rows are supported as well. `ordering` can be `:ansys`, `:gmsh`
or `:native` and describes the **input slots**, not the output. Output always
uses native HomoLib ordering, including its barycentric lattice ordering
for Tet10. `source_positions` maps each native node to its first input slot.

Quadratic pyramid collapse (`Hex20 → Pyr13`), dropped midside nodes, missing
node IDs and unsupported folded faces raise `ArgumentError`. Different node
IDs at coincident coordinates are never merged: they can represent contacts.
This API does not infer topology from geometric tolerances.

For mixed parent records, use:

```julia
blocks = normalize_degenerate_mesh(:Hex20, connectivity; ordering=:ansys)
for block in blocks
    # block.element_type, block.connectivity, block.source_rows
end

assembled = assemble_degenerate_KMF(:Hex20, connectivity, nodes, material, 3;
    ordering=:ansys, int_order=5, compute_mass=:consistent, chunk_size=256)
K, M, F = assembled.K, assembled.M, assembled.F
```

`assembled.blocks` retains original element row IDs. Global node numbering is
unchanged. The wrapper precomputes each actual element type and checks positive
Jacobians. It assembles bounded chunks and combines sparse matrices in a binary
tree. Apply boundary and point loads afterwards; the wrapper deliberately does
not reinterpret parent-face load numbering for a different topology.

Direct calls to `precompute_geometric_data(:Hex20, ...)` with repeated IDs are
rejected with a normalization instruction. Ordinary valid connectivity keeps
the existing precomputation/assembly interface.

The Pri15 degree-five triangle rule uses full-precision coefficients. Other
orders use a positive Duffy-product rule. The existing Pri6/Pri18 quadratures
are not replaced. Pyr5 uses the rational pyramid reference interpolation on
`|x|,|y| ≤ 1-z`, `0 ≤ z ≤ 1`; apex values are defined, and apex gradients use
the centre-line limit. No integration point lies at that singular apex.

The focused regression suite is `test/degenerated_elements_test.jl`: it checks
nodal values, automatic-differentiation gradients, Gmsh interpolation, quadrature
moments, affine strain energy, mass, rigid modes, mixed assembly, invalid records
and the 24 proper rotations of a collapsed quadratic hex-to-wedge record.

References: [Gmsh element/node conventions](https://gmsh.info/doc/texinfo/),
[ANSYS SOLID186 degenerated shapes](https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_elem/Hlp_E_SOLID186.html).
