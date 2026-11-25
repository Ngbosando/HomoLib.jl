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

"""
    most_frequent_phase(elemPhase)

Phase la plus représentée (la matrice), équivalent de
`findmax(StatsBase.countmap(elemPhase))[2]` sans dépendre de StatsBase.
"""
function most_frequent_phase(elemPhase)
    counts = Dict{eltype(elemPhase),Int}()
    for p in elemPhase
        counts[p] = get(counts, p, 0) + 1
    end
    return findmax(counts)[2]
end

include("plot_scalar_field.jl")
include("plot_structure_with_centroids.jl")
include("visualize_periodic_pairs.jl")

end # module
