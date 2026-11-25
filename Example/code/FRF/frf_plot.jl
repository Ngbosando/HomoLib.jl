# Tracé d'une FRF (séparé de frf.jl pour garder l'outil de calcul sans CairoMakie).
using CairoMakie

"""
    frf_figure(xs, resp; savepath, xlabel, ylabel, title, label) -> Figure

Tracé log-y de la magnitude FRF `resp` vs `xs` (points finis et > 0 uniquement),
enregistré dans `savepath` (PNG). Renvoie la figure.
"""
function frf_figure(xs, resp; savepath::AbstractString,
                    xlabel::AbstractString = "Ω = ω a / cs",
                    ylabel::AbstractString = "‖u‖ [m]",
                    title::AbstractString = "FRF",
                    label::AbstractString = "WFEM")
    fig = Figure(size = (900, 480), fontsize = 14)
    ax = Axis(fig[1, 1]; xlabel = xlabel, ylabel = ylabel, yscale = log10, title = title)
    m = isfinite.(resp) .& (resp .> 0)
    if any(m)
        lines!(ax, xs[m], resp[m]; color = :purple3, linewidth = 1.8, label = label)
        axislegend(ax; position = :rt)
    end
    mkpath(dirname(savepath))
    save(savepath, fig)
    return fig
end
