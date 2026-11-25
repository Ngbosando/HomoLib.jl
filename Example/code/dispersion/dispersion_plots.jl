# Shared dispersion post-processing: windowed point selection, per-frequency
# summaries, and the common scatter plots (Omega vs vp/cs and ve/cs).
#
# These operate on a WFEM `disp` object with vector fields `Omega`, `vp`, `vg`
# (energy/group velocity), and optionally the tracked matrices `vg_mat`/`vp_mat`.
# The study scripts (cable7, spiral19, ...) delegate their plot/selection
# helpers here instead of each carrying its own copy.
#
# NOTE: the SAFE dispersion (disp.Omega[:,j], disp.ka, disp.ve[:,j]) has a
# different layout and is plotted by its own helper.

using CairoMakie
using Printf

dispersion_accept(vg, vp, ve_min, ve_max, vp_min, vp_max) =
    isfinite(vg) && ve_min <= vg <= ve_max &&
    (isnan(vp) || vp_min <= vp <= vp_max)

"""
    dispersion_points(disp; ve_min, ve_max, vp_min, vp_max, max_modes_per_frequency)

Return the finite dispersion points inside the velocity window, ranked per
frequency. Handles both the tracked layout (`vg_mat`/`vp_mat`) and the plain
vector layout (`vg`/`vp`). Each row is
`(branch, Omega, vp_over_cs, ve_over_cs)`.
"""
function dispersion_points(disp;
                           ve_min::Real = 0.0,
                           ve_max::Real = Inf,
                           vp_min::Real = -Inf,
                           vp_max::Real = Inf,
                           max_modes_per_frequency::Union{Nothing,Int} = nothing)
    rows = NamedTuple[]
    Omegas = sort(unique(disp.Omega))
    use_mat = hasproperty(disp, :vg_mat)

    for Omega in Omegas
        rank = 0
        if use_mat
            idx = findfirst(==(Omega), disp.Omega)
            isnothing(idx) && continue
            for j in axes(disp.vg_mat, 2)
                vg = disp.vg_mat[idx, j]
                vp = hasproperty(disp, :vp_mat) ? disp.vp_mat[idx, j] : NaN
                dispersion_accept(vg, vp, ve_min, ve_max, vp_min, vp_max) || continue
                rank += 1
                max_modes_per_frequency !== nothing && rank > max_modes_per_frequency && break
                push!(rows, (branch = rank, Omega = Omega,
                             vp_over_cs = vp, ve_over_cs = vg))
            end
        else
            for i in eachindex(disp.Omega)
                disp.Omega[i] == Omega || continue
                vg = disp.vg[i]
                vp = hasproperty(disp, :vp) ? disp.vp[i] : NaN
                dispersion_accept(vg, vp, ve_min, ve_max, vp_min, vp_max) || continue
                rank += 1
                max_modes_per_frequency !== nothing && rank > max_modes_per_frequency && break
                push!(rows, (branch = rank, Omega = Omega,
                             vp_over_cs = vp, ve_over_cs = vg))
            end
        end
    end
    return rows
end

"Finite velocities at a given Omega (handles vg_mat or vg), as (vp, ve) vectors."
function dispersion_finite_at(disp, Omega)
    if hasproperty(disp, :vg_mat)
        idx = findfirst(==(Omega), disp.Omega)
        isnothing(idx) && return (Float64[], Float64[])
        ve = [disp.vg_mat[idx, j] for j in axes(disp.vg_mat, 2)
              if isfinite(disp.vg_mat[idx, j])]
        vp = hasproperty(disp, :vp_mat) ?
             [disp.vp_mat[idx, j] for j in axes(disp.vp_mat, 2)
              if isfinite(disp.vp_mat[idx, j])] : Float64[]
        return (vp, ve)
    else
        ve = [disp.vg[i] for i in eachindex(disp.Omega)
              if disp.Omega[i] == Omega && isfinite(disp.vg[i])]
        vp = hasproperty(disp, :vp) ?
             [disp.vp[i] for i in eachindex(disp.Omega)
              if disp.Omega[i] == Omega && isfinite(disp.vp[i])] : Float64[]
        return (vp, ve)
    end
end

"""
    print_dispersion_summary(disp; label, show_vp=true)

Print a per-frequency table of finite-point counts and min/max energy velocity
(and min phase velocity when `show_vp`).
"""
function print_dispersion_summary(disp; label::AbstractString = "dispersion",
                                  show_vp::Bool = true)
    Omegas = sort(unique(disp.Omega))
    println("[$label] finite points")
    if show_vp
        @printf("    %-12s  %-12s  %-12s  %-12s  %-12s\n",
                "Omega", "nfinite", "min vp/cs", "min ve/cs", "max ve/cs")
    else
        @printf("    %-12s  %-12s  %-12s  %-12s\n",
                "Omega", "nfinite", "min ve/cs", "max ve/cs")
    end
    for Omega in Omegas
        vp, ve = dispersion_finite_at(disp, Omega)
        minve = isempty(ve) ? NaN : minimum(ve)
        maxve = isempty(ve) ? NaN : maximum(ve)
        if show_vp
            @printf("    %-12.5f  %-12d  %-12.5f  %-12.5f  %-12.5f\n",
                    Omega, length(ve), isempty(vp) ? NaN : minimum(vp), minve, maxve)
        else
            @printf("    %-12.5f  %-12d  %-12.5f  %-12.5f\n",
                    Omega, length(ve), minve, maxve)
        end
    end
    return nothing
end

"""
    plot_energy_velocity(disp; savepath, title, ...) -> Figure

Single-panel scatter of energy velocity ve/cs vs Omega, using the windowed
`dispersion_points` selection.
"""
function plot_energy_velocity(disp;
                              savepath = nothing,
                              title::AbstractString = "Energy velocity dispersion",
                              xlabel::AbstractString = L"\Omega = \omega\, r_0 / c_s",
                              ylabel::AbstractString = L"v_e / c_s",
                              ve_min::Real = 0.0,
                              ve_max::Real = 1.8,
                              max_modes_per_frequency::Union{Nothing,Int} = nothing,
                              color = (:black, 0.45),
                              markersize::Real = 5,
                              figsize = (760, 460))
    fig = CairoMakie.Figure(size = figsize, fontsize = 14)
    ax = CairoMakie.Axis(fig[1, 1]; xlabel = xlabel, ylabel = ylabel, title = title)

    points = dispersion_points(disp; ve_min = ve_min, ve_max = ve_max,
                               max_modes_per_frequency = max_modes_per_frequency)
    if !isempty(points)
        CairoMakie.scatter!(ax, [p.Omega for p in points],
                            [p.ve_over_cs for p in points];
                            color = color, markersize = markersize)
    else
        @warn "plot_energy_velocity: no finite points in the velocity window."
    end

    !isempty(disp.Omega) && CairoMakie.xlims!(ax, minimum(disp.Omega), maximum(disp.Omega))
    CairoMakie.ylims!(ax, ve_min, ve_max)
    if savepath !== nothing
        CairoMakie.save(savepath, fig)
        println("    saved figure : ", savepath)
    end
    return fig
end

"""
    plot_phase_and_energy_velocity(disp; savepath, title, ...) -> Figure

Two-panel scatter: phase velocity vp/cs (left) and energy velocity ve/cs (right)
vs Omega, both filtered to `[vmin, vmax]`.
"""
function plot_phase_and_energy_velocity(disp;
                                        savepath = nothing,
                                        title::AbstractString = "dispersion",
                                        xlabel::AbstractString = L"\Omega = \omega\, a / c_s",
                                        vmin::Real = 0.0,
                                        vmax::Real = 2.0,
                                        color = (:black, 0.45),
                                        markersize::Real = 5,
                                        figsize = (900, 420))
    fig = CairoMakie.Figure(size = figsize, fontsize = 13)
    ax1 = CairoMakie.Axis(fig[1, 1]; xlabel = xlabel, ylabel = L"v_p / c_s",
                          title = "Phase velocity")
    ax2 = CairoMakie.Axis(fig[1, 2]; xlabel = xlabel, ylabel = L"v_e / c_s",
                          title = "Energy velocity")

    idx_vp = findall(i -> isfinite(disp.vp[i]) && vmin <= disp.vp[i] <= vmax,
                     eachindex(disp.Omega))
    idx_ve = findall(i -> isfinite(disp.vg[i]) && vmin <= disp.vg[i] <= vmax,
                     eachindex(disp.Omega))

    CairoMakie.scatter!(ax1, disp.Omega[idx_vp], disp.vp[idx_vp];
                        color = color, markersize = markersize)
    CairoMakie.scatter!(ax2, disp.Omega[idx_ve], disp.vg[idx_ve];
                        color = color, markersize = markersize)
    CairoMakie.ylims!(ax1, vmin, vmax)
    CairoMakie.ylims!(ax2, vmin, vmax)
    if !isempty(disp.Omega)
        xhi = maximum(disp.Omega)
        xlo = min(0.0, minimum(disp.Omega))
        CairoMakie.xlims!(ax1, xlo, xhi)
        CairoMakie.xlims!(ax2, xlo, xhi)
    end
    CairoMakie.Label(fig[0, :], title; fontsize = 17, font = :bold)
    if savepath !== nothing
        CairoMakie.save(savepath, fig)
        println("    saved figure : ", savepath)
    end
    return fig
end
