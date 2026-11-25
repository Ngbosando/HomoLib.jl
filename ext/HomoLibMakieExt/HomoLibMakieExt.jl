"""
    HomoLibMakieExt

Fonctions de tracé de HomoLib. Cette extension est chargée automatiquement
dès que `CairoMakie` est importé en plus de `HomoLib` :

```julia
using HomoLib, CairoMakie
fig = plot_champ_scalaire(nodes, elements, field, :Tri6)
```
"""
module HomoLibMakieExt

using HomoLib
using CairoMakie
using Statistics: mean

import HomoLib: plot_champ_scalaire, plot_skelleton,
                plot_structure_with_centroids, visualize_periodic_pairs
using HomoLib: subdivide_element

# GeometryBasics n'est plus une dépendance de HomoLib : on utilise celui de Makie.
const GeometryBasics = CairoMakie.Makie.GeometryBasics
using .GeometryBasics: TriangleFace, QuadFace

include("plot_scalar_field.jl")
include("plot_structure_with_centroids.jl")
include("visualize_periodic_pairs.jl")

end # module
