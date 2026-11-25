using Printf
using CairoMakie

include(joinpath(@__DIR__, "pemfc_part2.jl"))
using .PEMFCPart2

const FIGURE_COLORS = (:black, :red3, :royalblue3, :darkorchid3, :brown3)
const FIGURE_MARKERS = (:rect, :circle, :utriangle, :dtriangle, :diamond)

function part2_results(p = part2_parameters())
    counts = p.cell_counts
    table_cases = temperature_cases()
    plotted_cases = figure9_temperature_cases()

    stacks = [stack_model(n, p) for n in counts]
    thermal_table = [[thermal_response(n, case, p) for n in counts]
                     for case in table_cases]
    thermal_figure9 = [[thermal_response(n, case, p) for n in counts]
                       for case in plotted_cases]
    bounds = [[torque_bounds(n, case, p) for n in counts]
              for case in table_cases]
    no_thermal_bounds = [torque_bounds(n, table_cases[1], p;
                                       include_thermal = false) for n in counts]

    envelope_lower = [maximum(bounds[c][i].lower for c in eachindex(bounds))
                      for i in eachindex(counts)]
    envelope_upper = [minimum(bounds[c][i].upper for c in eachindex(bounds))
                      for i in eachindex(counts)]

    torque = collect(range(0.29, 7.0; length = 181))
    performance = [gdl_performance(value, 20, p) for value in torque]

    washer_stiffness = vcat(0.0, collect(range(0.01e6, 3.6e6; length = 180)))
    washer_response = [thermal_response(20, table_cases[4], p;
                                        washer_stiffness = stiffness)
                       for stiffness in washer_stiffness]

    return (
        parameters = p,
        counts = counts,
        table_cases = table_cases,
        plotted_cases = plotted_cases,
        stacks = stacks,
        thermal_table = thermal_table,
        thermal_figure9 = thermal_figure9,
        bounds = bounds,
        no_thermal_bounds = no_thermal_bounds,
        envelope_lower = envelope_lower,
        envelope_upper = envelope_upper,
        torque = torque,
        performance = performance,
        washer_stiffness = washer_stiffness,
        washer_response = washer_response,
    )
end

function validate_part2(results)
    published_internal = [2.30, 1.20, 0.62, 0.41, 0.31, 0.25]
    published_external = [2.90, 1.57, 0.83, 0.56, 0.42, 0.34]
    computed_internal = [stack.internal / 1.0e5 for stack in results.stacks]
    computed_external = [stack.external / 1.0e5 for stack in results.stacks]

    maximum(abs.(computed_internal .- published_internal)) < 0.025 ||
        error("Fig. 8 internal-stack stiffness does not reproduce the article")
    maximum(abs.(computed_external .- published_external)) < 0.015 ||
        error("Fig. 8 external-stack stiffness does not reproduce the article")

    for family in (results.thermal_table, results.thermal_figure9)
        for series in family, response in series
            abs(response.equilibrium_residual) < 1.0e-9 ||
                error("thermal response violates static equilibrium")
        end
    end

    figure9_targets = (
        (-5.6, -4.4, 1.3),
        (1.8, 1.4, -0.4),
        (-8.7, -4.1, 1.6),
        (-2.5, -1.0, 0.45),
        (5.6, 4.4, -1.3),
    )
    for case_index in eachindex(figure9_targets)
        response = results.thermal_figure9[case_index][1]
        computed = (response.internal, response.external, response.bolt) ./ 1.0e3
        maximum(abs.(computed .- figure9_targets[case_index])) < 0.25 ||
            error("Fig. 9 Case $case_index does not reproduce the published curve")
    end

    all(results.envelope_lower .< results.envelope_upper) ||
        error("Fig. 10 has an empty allowable torque range")
    maximum(abs.(results.envelope_upper .- 6.39)) < 0.08 ||
        error("Fig. 10 upper envelope differs from the article")
    abs(results.envelope_lower[1] - 4.43) < 0.08 ||
        error("Fig. 10 lower envelope at five cells differs from the article")
    abs(results.envelope_lower[end] - 3.06) < 0.08 ||
        error("Fig. 10 lower envelope at 50 cells differs from the article")

    all(diff([value.resistivity for value in results.performance]) .< 0) ||
        error("Fig. 11 contact resistivity is not monotonically decreasing")
    all(diff([value.permeability for value in results.performance]) .< 0) ||
        error("Fig. 11 permeability is not monotonically decreasing")

    no_thermal_lower = [bound.lower for bound in results.no_thermal_bounds]
    no_thermal_upper = [bound.upper for bound in results.no_thermal_bounds]
    maximum(abs.(no_thermal_lower .- 2.19)) < 0.04 ||
        error("Fig. 12 no-thermal lower bound differs from the article")
    minimum(no_thermal_upper) > 10.1 ||
        error("Fig. 12 no-thermal upper bound differs from the article")

    last_response = results.washer_response[end]
    isapprox(last_response.internal / 1.0e3, -3.13; atol = 0.08) ||
        error("Fig. 13 internal asymptote differs from the article")
    isapprox(last_response.external / 1.0e3, -2.03; atol = 0.08) ||
        error("Fig. 13 external asymptote differs from the article")
    isapprox(last_response.bolt / 1.0e3, 0.64; atol = 0.04) ||
        error("Fig. 13 bolt asymptote differs from the article")
    return nothing
end

function article_axis!(axis)
    axis.xgridvisible = false
    axis.ygridvisible = false
    axis.xtickalign = 1
    axis.ytickalign = 1
    axis.xticksize = 8
    axis.yticksize = 8
    return axis
end

function output_path(number)
    directory = joinpath(@__DIR__, "figure", "fig$number")
    mkpath(directory)
    return joinpath(directory, "pemfc_part2_figure$number.png")
end

function plot_figure8(results)
    internal = [stack.internal / 1.0e5 for stack in results.stacks]
    external = [stack.external / 1.0e5 for stack in results.stacks]

    fig = Figure(size = (900, 650), fontsize = 17)
    ax = article_axis!(Axis(fig[1, 1];
        xlabel = "Number of cells",
        ylabel = "Equivalent stiffness [10^8 N/m]",
        limits = ((0, 55), (0, 3.2))))
    lines!(ax, results.counts, internal; color = :black, linewidth = 2.3)
    scatter!(ax, results.counts, internal; color = :white, strokecolor = :black,
             strokewidth = 2, marker = :dtriangle, markersize = 15,
             label = "Internal stack")
    lines!(ax, results.counts, external; color = :royalblue3, linewidth = 2.3)
    scatter!(ax, results.counts, external; color = :white, strokecolor = :royalblue3,
             strokewidth = 2, marker = :circle, markersize = 15,
             label = "External stack")
    axislegend(ax; position = :rt, framevisible = false)
    save(output_path(8), fig; px_per_unit = 2)
    return fig
end

function plot_figure9(results)
    fig = Figure(size = (1180, 1500), fontsize = 15)
    limits = (((-6, 2)), ((-1, 2)), ((-10, 3)), ((-4, 1)), ((-2, 6)))
    axes = Axis[]

    for case_index in 1:5
        row = case_index <= 4 ? (case_index + 1) ÷ 2 : 3
        column = case_index <= 4 ? (isodd(case_index) ? 1 : 2) : 1
        ax = article_axis!(Axis(fig[row, column];
            xlabel = "Number of cells",
            ylabel = "Thermal load [10^3 N]",
            limits = ((0, 55), limits[case_index])))
        push!(axes, ax)
        responses = results.thermal_figure9[case_index]
        values = (
            [response.internal / 1.0e3 for response in responses],
            [response.external / 1.0e3 for response in responses],
            [response.bolt / 1.0e3 for response in responses],
        )
        styles = (
            (:black, :rect, "Internal stack"),
            (:gray20, :dtriangle, "External stack"),
            (:gray35, :utriangle, "Bolt"),
        )
        for index in 1:3
            color, marker, label = styles[index]
            lines!(ax, results.counts, values[index]; color, linewidth = 2)
            scatter!(ax, results.counts, values[index]; marker, color = :white,
                     strokecolor = color, strokewidth = 1.8, markersize = 12,
                     label = label)
        end
        text!(ax, 0.88, 0.80; text = "Case $case_index", space = :relative,
              align = (:right, :center), fontsize = 18, font = :bold,
              color = FIGURE_COLORS[case_index])
    end

    Legend(fig[3, 2], axes[1]; framevisible = false, tellheight = false)
    colsize!(fig.layout, 1, Relative(0.5))
    colsize!(fig.layout, 2, Relative(0.5))
    Label(fig[4, 1:2],
          "Case 3 uses 283 K for the bolt to reproduce Fig. 9; Table 2 prints 298 K.";
          fontsize = 12, color = :gray35)
    save(output_path(9), fig; px_per_unit = 2)
    return fig
end

function plot_figure10(results)
    fig = Figure(size = (1000, 740), fontsize = 16)
    ax = article_axis!(Axis(fig[1, 1];
        xlabel = "Number of cells",
        ylabel = "Tightening torque [N m]",
        limits = ((0, 55), (0, 14))))

    band!(ax, results.counts, results.envelope_lower, results.envelope_upper;
          color = (:gray60, 0.48))
    for case_index in 1:5
        lower = [bound.lower for bound in results.bounds[case_index]]
        upper = [bound.upper for bound in results.bounds[case_index]]
        color = FIGURE_COLORS[case_index]
        marker = FIGURE_MARKERS[case_index]
        lines!(ax, results.counts, lower; color, linewidth = 1.8)
        scatter!(ax, results.counts, lower; marker, color = :white,
                 strokecolor = color, strokewidth = 1.8, markersize = 11,
                 label = "Case $case_index lower")
        lines!(ax, results.counts, upper; color, linewidth = 1.8)
        scatter!(ax, results.counts, upper; marker, color,
                 strokecolor = color, markersize = 11,
                 label = "Case $case_index upper")
    end
    text!(ax, 28, 4.8; text = "Allowable range", align = (:center, :center),
          fontsize = 24, font = :bold, color = :gray25)
    axislegend(ax; position = :rt, nbanks = 2, labelsize = 10,
               framevisible = false)
    save(output_path(10), fig; px_per_unit = 2)
    return fig
end

function plot_figure11(results)
    resistivity = [value.resistivity / 1.0e-8 for value in results.performance]
    permeability = [value.permeability for value in results.performance]
    lower20 = results.envelope_lower[3]
    upper20 = results.envelope_upper[3]

    fig = Figure(size = (1000, 700), fontsize = 16)
    ax_left = article_axis!(Axis(fig[1, 1];
        xlabel = "Tightening torque [N m]",
        ylabel = "Interfacial resistivity [10^-8 Ohm m^2]",
        limits = ((0, 7.1), (5, 50)),
        yticklabelcolor = :purple4,
        ylabelcolor = :purple4))
    ax_right = article_axis!(Axis(fig[1, 1];
        yaxisposition = :right,
        ylabel = "In-plane permeability [m^2]",
        yscale = log10,
        limits = ((0, 7.1), (1.0e-15, 5.0e-11)),
        yticklabelcolor = :royalblue3,
        ylabelcolor = :royalblue3))
    hidexdecorations!(ax_right)
    hidespines!(ax_right, :l, :b, :t)

    vspan!(ax_left, 0, lower20; color = (:orchid, 0.16))
    vspan!(ax_left, upper20, 7.1; color = (:orchid, 0.16))
    lines!(ax_left, results.torque, resistivity; color = :purple4,
           linewidth = 2.3, label = "Interfacial resistivity")
    scatter!(ax_left, results.torque[1:9:end], resistivity[1:9:end];
             color = :white, strokecolor = :purple4, strokewidth = 1.5,
             marker = :utriangle, markersize = 10)
    lines!(ax_right, results.torque, permeability; color = :royalblue3,
           linewidth = 2.3, label = "In-plane permeability")
    scatter!(ax_right, results.torque[1:9:end], permeability[1:9:end];
             color = :white, strokecolor = :royalblue3, strokewidth = 1.5,
             marker = :circle, markersize = 9)
    text!(ax_left, (lower20 + upper20) / 2, 32;
          text = "Allowable range", align = (:center, :center),
          fontsize = 19, font = :bold, color = :deeppink3)
    axislegend(ax_left; position = :rt, framevisible = false)
    axislegend(ax_right; position = :rc, framevisible = false)
    save(output_path(11), fig; px_per_unit = 2)
    return fig
end

function plot_figure12(results)
    no_thermal_lower = [bound.lower for bound in results.no_thermal_bounds]
    no_thermal_upper = [bound.upper for bound in results.no_thermal_bounds]

    fig = Figure(size = (920, 680), fontsize = 16)
    ax = article_axis!(Axis(fig[1, 1];
        xlabel = "Number of cells",
        ylabel = "Allowable tightening torque [N m]",
        limits = ((0, 55), (1, 11))))
    band!(ax, results.counts, no_thermal_lower, no_thermal_upper;
          color = (:gray65, 0.64), label = "Neglecting thermal effects")
    band!(ax, results.counts, results.envelope_lower, results.envelope_upper;
          color = (:white, 0.55))
    lines!(ax, results.counts, results.envelope_lower; color = :red3,
           linewidth = 2.5)
    lines!(ax, results.counts, results.envelope_upper; color = :red3,
           linewidth = 2.5, label = "Considering thermal effects")
    text!(ax, 28, 8.1; text = "Neglecting thermal effects",
          align = (:center, :center), fontsize = 20, font = :bold)
    text!(ax, 29, 4.8; text = "Considering thermal effects",
          align = (:center, :center), fontsize = 18, font = :bold)
    save(output_path(12), fig; px_per_unit = 2)
    return fig
end

function plot_figure13(results)
    stiffness = results.washer_stiffness ./ 1.0e6
    internal = [response.internal / 1.0e3 for response in results.washer_response]
    external = [response.external / 1.0e3 for response in results.washer_response]
    bolt = [response.bolt / 1.0e3 for response in results.washer_response]

    fig = Figure(size = (1080, 670), fontsize = 16)
    ax = article_axis!(Axis(fig[1, 1];
        xlabel = "Equivalent stiffness of washer [10^9 N/m]",
        ylabel = "Thermal load [10^3 N]",
        limits = ((-0.05, 3.65), (-3.5, 1.0))))
    hlines!(ax, [0.0]; color = (:magenta3, 0.5), linestyle = :dash)
    series = (
        (internal, :royalblue3, :rect, "Internal stack"),
        (external, :red3, :circle, "External stack"),
        (bolt, :purple4, :utriangle, "Bolt"),
    )
    for (values, color, marker, label) in series
        lines!(ax, stiffness, values; color, linewidth = 2.3, label)
        scatter!(ax, stiffness[1:10:end], values[1:10:end]; color = :white,
                 strokecolor = color, strokewidth = 1.5, marker,
                 markersize = 9)
    end
    vlines!(ax, [0.25]; color = (:magenta3, 0.55), linestyle = :dot)
    text!(ax, 1.05, 0.42; text = "Tensile load", color = :magenta3,
          fontsize = 16, font = :bold)
    text!(ax, 1.05, -0.35; text = "Compression load", color = :magenta3,
          fontsize = 16, font = :bold)
    Legend(fig[1, 2], ax; framevisible = false)
    colsize!(fig.layout, 1, Relative(0.78))
    colsize!(fig.layout, 2, Relative(0.22))
    save(output_path(13), fig; px_per_unit = 2)
    return fig
end

function print_summary(results, elapsed)
    println("\nPEMFC Part II - Figs. 8-13")
    @printf("%-8s %14s %14s %14s %14s\n",
            "Cells", "k_int [1e8]", "k_ext [1e8]", "T_min [Nm]", "T_max [Nm]")
    println(repeat('-', 70))
    for i in eachindex(results.counts)
        @printf("%-8d %14.5f %14.5f %14.5f %14.5f\n",
                results.counts[i],
                results.stacks[i].internal / 1.0e5,
                results.stacks[i].external / 1.0e5,
                results.envelope_lower[i],
                results.envelope_upper[i])
    end
    @printf("Analytical computation and validation: %.6f s\n", elapsed)
    println("Fig. 9 Case 3 note: plot=283 K bolt; printed Table 2=298 K bolt.")
end

function main()
    start_time = time_ns()
    results = part2_results()
    validate_part2(results)
    elapsed = (time_ns() - start_time) / 1.0e9

    plot_figure8(results)
    plot_figure9(results)
    plot_figure10(results)
    plot_figure11(results)
    plot_figure12(results)
    plot_figure13(results)
    print_summary(results, elapsed)
    for number in 8:13
        println("Figure $number: $(output_path(number))")
    end
    return results
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
