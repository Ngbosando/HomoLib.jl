# Acoustic pressure assembly and conforming FSI

HomoLib assembles the geometric operators of linear pressure acoustics:

```math
H=\int_\Omega \nabla N^T\nabla N\,dV,\qquad
M_a=\int_\Omega N^TN\,dV,\qquad
R=\int_{\Gamma_r}N^TN\,dS,\qquad
B=\int_{\Gamma_{FSI}}N_u^T n N_p\,dS.
```

Density, sound speed, frequency and boundary conditions are explicit inputs
to the coupled model, not hidden in these geometric operators. The convention
is `exp(im*omega*t)` and the FSI normal points **out of the solid**.
Consequently the physical equations are

```math
[(1+i\eta)K-\omega^2M_s]u+Bp=f,\qquad
\rho\omega^2B^Tu+[H-\omega^2M_a/c^2+i\omega R/c]p=0.
```

## Reusable precomputation

```julia
using HomoLib

# Connectivity follows Gmsh ordering, especially for Tet10.
prisms = precompute_acoustic_volume(:Pri15, prism_connectivity, xyz;
    integration_degree=7)
tetrahedra = precompute_acoustic_volume(:Tet10, tet_connectivity, xyz;
    integration_degree=7)
operators = assemble_acoustic((prisms, tetrahedra); chunk_size=1024)

# Reuse geometry and reference integrals when material/frequency changes.
again = assemble_acoustic((prisms, tetrahedra))
```

The input coordinate and connectivity arrays must remain unchanged while a
precomputation is reused. After changing a mesh, construct a new object.
All hybrid blocks use the same global coordinates and node numbering.
Empty connectivity blocks are supported if at least one volume block is nonempty.
Repeated-node parent elements must first be normalized with HomoLib's
degenerate-element utilities; these operators use distinct physical node ids.

`geometry=:auto` checks each element against an affine mapping. For a straight
prism or tetrahedron, one compact inverse Jacobian and determinant are stored.
The reference mass and gradient-product tensors then give the matrices without
repeating Gauss-point inversions. General curved/warped elements use the
isoparametric quadrature path. `geometry=:quadrature` explicitly selects that
path for diagnostics. Full gradients for all elements and Gauss points are
never materialized, avoiding a large precomputation on machines with little RAM.

The reference tables are cached by element type and quadrature degree.
Gmsh is needed only when constructing those tables; assembly needs no Gmsh
session. An existing session is preserved. Tables/precomputation arrays should
be treated as read-only. Coordinates are in the user's consistent unit system.

Supported volumes: `:Tet4`, `:Tet10`, `:Pri6`, `:Pri15`, `:Pri18`.
Supported boundary interpolation: `:Tri3`, `:Tri6`, `:Quad4`, `:Quad8`, `:Quad9`.
The acoustic Tet10 ordering is Gmsh's ordering, which differs from the
historical barycentric Tet10 ordering used by the structural API.

## Boundary and FSI operators

```julia
faces = precompute_acoustic_surface(:Quad8, face_connectivity, common_xyz)
robin = assemble_acoustic_boundary(faces;
    node_map=common_to_pressure, n_dofs=pressure_node_count)

fsi = assemble_fsi(faces;
    solid_node_map=common_to_solver_solid,
    pressure_node_map=common_to_pressure,
    solid_dof_map=physical_solid_dof_to_free,
    solid_dofs=n_free_displacements,
    pressure_dofs=pressure_node_count)
```

Use only actual radiation faces for `robin`, and actual wet solid faces for
`fsi`. Face orientation determines the FSI normal. The package does not infer
physical groups, symmetries, fluid volumes or study-specific boundary conditions.
For mixed Tri6/Quad8 faces, pass a tuple of their precomputations.

`solid_node_map` maps face-coordinate node ids to solver solid node ids.
`solid_dof_map[3*node-3+component]` gives a free displacement row, or zero for
a constrained component. `pressure_node_map` gives pressure column ids.
This explicit transport prevents assuming that a mesh exporter preserves ids.
`match_mesh_nodes(common_solid_xyz, solver_xyz; tolerance=1e-9)` builds a
coordinate bijection and rejects missing, ambiguous or duplicate matches.

Returned metadata includes integrated area, oriented flux and face count.
The same `fsi.B` and its **transpose** must be used in the two coupled equations.
There is no penalty, nearest-face projection or hidden contact model.

`AcousticVolumeWorkspace` and `AcousticSurfaceWorkspace` expose in-place local
kernels (`acoustic_element_matrices!`, `acoustic_face_integral!`) for other
assembly strategies. Workspaces are mutable: give each concurrent task its
own workspace. The standard assembler uses bounded chunks and balanced sparse
matrix merging.

## Coordinate stretching

For a PML, `assemble_acoustic(data; stretching=x -> stretch_factors(x))`
accepts three nonzero complex coordinate stretches. H/M include those factors;
H0/M0 remain unstretched and real for pressure-mode construction. The matrices
are transpose-symmetric, not Hermitian. The PML profile and outer boundary
constraints remain the caller's responsibility. Homogeneous Robin acoustics
uses `stretching=nothing` and keeps H0/H and M0/M as shared arrays.

## Coupled reduction and harmonic response

The algebraic coupled pencil, QZ/LU preparation and response solve live in
**PeriodicStructures**, which accepts FE matrices without depending on HomoLib.
Study parameters, mesh labels and on-disk cache validity remain in the study.
The move into packages does not by itself accelerate a function: reference
reuse, compact geometry, concrete types and bounded workspaces provide the
runtime improvements; precompilation mainly reduces repeated compilation.

Reference: [Julia performance tips](https://docs.julialang.org/en/v1/manual/performance-tips/) for type stability, function barriers and preallocation.
