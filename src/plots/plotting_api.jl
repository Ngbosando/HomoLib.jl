# plots/plotting_api.jl — fonctions de tracé déclarées sans méthode.
#
# Leurs méthodes sont définies dans l'extension `ext/HomoLibMakieExt`, chargée
# automatiquement après `using CairoMakie`. Sans CairoMakie, HomoLib se charge
# sans Makie et ces fonctions n'ont aucune méthode.

function plot_champ_scalaire end
function plot_skelleton end
function plot_structure_with_centroids end
function visualize_periodic_pairs end
