[![Build Status](https://github.com/Ngbosando/HomoLib.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/Ngbosando/HomoLib.jl/actions/workflows/CI.yml?query=branch%3Amain)
# HomoLib

Finite element library for computational homogenization of heterogeneous
materials in Julia (elasticity, thermal, piezoelectric, poroelastic, Stokes
flow and acoustics).

## Installation

HomoLib is not registered in the General registry; install it from GitHub:

```julia
pkg> add https://github.com/Ngbosando/HomoLib.jl
```

Julia 1.11 or later is required.

## Usage

Effective stiffness of a 2D representative volume element (RVE) with circular
inclusions, under periodic boundary conditions:

```julia
using HomoLib

# Mesh: unit cell, 30 % inclusions, 6-node triangles
ind_G, ind_D, ind_B, ind_H, _, elements, Nx, Ny, type_elem, _, _ =
    generate_transfinite_plate_with_inclusions(
        1.0, 1.0, 0.3, "RVE.msh", :circle, 1, :Tri6, 2, 10, 10;
        voids=false, show_gui=false, rdn=false, to_rotate=false)
nodes = hcat(Nx, Ny)

# Materials (phase 1 = matrix, phase 2 = inclusion)
matrix     = ElasticMaterial(2; E=1.0,  ν=0.3)
inclusion  = ElasticMaterial(2; E=10.0, ν=0.3)
materials  = [matrix, inclusion]

# Geometry, assembly
geom = precompute_geometric_data(:Tri6, 2, 2, elements, nodes, matrix)
K    = assemble_KMF(elements, nodes, materials, 2, type_elem, geom).K

# Three unit macroscopic strains with periodic boundary conditions
pairs = (vcat(ind_G, ind_B), vcat(ind_D, ind_H))   # (master, slave) nodes
F, U0 = zeros(size(K, 1)), zeros(size(K, 1))
U = Tuple(solve!(K, F, U0, [PeriodicHomogenizationBC(E, pairs, nodes, 2, [true, true])])
          for E in ([1.0 0.0; 0.0 0.0], [0.0 0.0; 0.0 1.0], [0.0 0.5; 0.5 0.0]))

# Effective stiffness tensor (Voigt notation)
eff, _ = compute_effective_property(materials, elements, type_elem, (U=U,), 2, geom)
eff.C
```

Plotting functions (`plot_champ_scalaire`, `plot_structure_with_centroids`,
`visualize_periodic_pairs`, …) are provided by a package extension and become
available once CairoMakie is loaded:

```julia
using HomoLib, CairoMakie
ux = U[1][1:2:end]          # x-displacement of the first load case
fig = plot_champ_scalaire(nodes, elements, ux, :Tri6; label="u_x")
```

## Examples

The examples have their own environment; run them from the repository root with

```
julia --project=examples examples/kirsch_problem.jl
```

* [Statistical analysis of composite materials with convergence studies.](https://github.com/Ngbosando/HomoLib.jl/blob/main/examples/sensitivity_analysis.md)
* [SIMP method for cantilever beam optimization (based on Sigmund's 99-line code).](https://github.com/Ngbosando/HomoLib.jl/blob/main/examples/topology_optimization_guide.md)
* [Validation of stress analysis (Kirsch solution for a perforated plate) and poroelastic homogenization with comparison to analytical estimates](https://github.com/Ngbosando/HomoLib.jl/blob/main/examples/stress_homogenization_example.md)

## Features

- Mesh generation with Gmsh: 2D plates and RVEs with inclusions or voids, 3D cubes
- Lagrange and serendipity elements (Tri, Quad, Tet, Hex, Pri), Gauss quadrature
- Materials: elastic, thermal, piezoelectric, poroelastic, Stokes, 3D beams
- Dirichlet, periodic and homogenization boundary conditions
- Effective properties (stiffness, conductivity, piezoelectric and poroelastic tensors)
- Field recovery (stress, strain, flux)
- Unilateral contact through spectral strain decomposition
- Linear acoustics and conforming fluid–structure coupling ([docs](docs/src/acoustics.md))
- Voigt, Reuss and Hashin–Shtrikman bounds (`theorical_bound`)
- SIMP topology optimization (see examples)
- Optional plotting with CairoMakie (package extension)

## Degenerated elements

Native quadratic serendipity elements `Quad8`, `Hex20`, `Pri15`, and repeated-node
connectivity normalization/assembly are documented in
[Degenerated elements](docs/src/degenerated_elements.md).
