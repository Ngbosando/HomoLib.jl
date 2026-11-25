using Printf
using CairoMakie

include(joinpath(@__DIR__, "pemfc_part1.jl"))
using .PEMFCPart1

const TABLE3_FEA = (
    bpp_base = 0.523325,
    bpp_rib = 0.173950,
    bpp_sealant = 0.466410,
    sealant = 10.945000,
    gdl = 22.455340,
    pem = 4.693180,
    single_cell = 0.839610,
)

const TABLE3_MA_PUBLISHED = (
    bpp_base = 0.523324,
    bpp_rib = 0.173950,
    bpp_sealant = 0.466406,
    sealant = 10.945000,
    gdl = 22.455360,
    pem = 4.693160,
    single_cell = 0.847830,
)

"""
Geometry and elastic data from Fig. 10 and Table 2.

The BPP-base section and length follow directly from Fig. 10: the active
quarter is `24.85^2` mm^2 and the base thickness is the 12.80 mm plate minus
the 1.00 mm rib. The rounded drawing does not fully define the external seal
contour, so its 597 mm^2 effective quarter-area is reconstructed from Eq. (1)
and the published sealant stiffness.
"""
function part1_benchmark_data()
    return (
        E_bpp = 10_000.0,
        E_gdl = 10_000.0,
        E_pem = 190.0,
        E_sealant = 5_500.0,
        bpp_total_thickness = 12.80,
        rib_length = 1.00,
        rib_width = 0.70,
        active_half_width = 24.85,
        gdl_thickness = 0.275,
        pem_thickness = 0.050,
        sealant_thickness = 0.300,
        rib_count = 35,
        sealant_quarter_area = 597.0,
        load_per_bolt = 1_865.0,
        bolts_in_eighth_model = 2,
    )
end

function build_table3_model(data = part1_benchmark_data())
    active_quarter_area = data.active_half_width^2

    components = (
        bpp_base = AxialComponent(:bpp_base;
            young_modulus = data.E_bpp,
            area = active_quarter_area,
            length = data.bpp_total_thickness - data.rib_length),
        bpp_rib = AxialComponent(:bpp_rib;
            young_modulus = data.E_bpp,
            area = data.rib_width * data.active_half_width,
            length = data.rib_length),
        bpp_sealant = AxialComponent(:bpp_sealant;
            young_modulus = data.E_bpp,
            area = data.sealant_quarter_area,
            length = data.bpp_total_thickness),
        sealant = AxialComponent(:sealant;
            young_modulus = data.E_sealant,
            area = data.sealant_quarter_area,
            length = data.sealant_thickness),
        gdl = AxialComponent(:gdl;
            young_modulus = data.E_gdl,
            area = active_quarter_area,
            length = data.gdl_thickness),
        pem = AxialComponent(:pem;
            young_modulus = data.E_pem,
            area = active_quarter_area,
            length = data.pem_thickness / 2),
    )

    k = map(axial_stiffness, components)

    # Full-cell reconstruction used by Eqs. (2)-(6). The Table 3 component
    # values refer to different symmetry fractions, hence the scale factors.
    k_full = (
        bpp_base = 4k.bpp_base,
        bpp_rib = 2k.bpp_rib,
        bpp_sealant = 4k.bpp_sealant,
        sealant = 4k.sealant,
        gdl = 4k.gdl,
        pem = 2k.pem,
    )
    full_cell = single_cell_stiffness(
        k_bpp_base = k_full.bpp_base,
        k_rib_bank = data.rib_count * k_full.bpp_rib,
        k_gdl = k_full.gdl,
        k_pem = k_full.pem,
        k_bpp_sealant = k_full.bpp_sealant,
        k_sealant_layers = [k_full.sealant, k_full.sealant],
    )

    # Independent 1/8 assembly: one half-cell in thickness and one quarter in
    # area. The quarter contains 35/2 equivalent ribs.
    k_half_mea = series_stiffness(k.gdl, k.pem)
    k_half_ribs = (data.rib_count / 2) * k.bpp_rib
    k_half_core = series_stiffness(k_half_ribs, k_half_mea)
    k_half_internal = series_stiffness(k.bpp_base, k_half_core)
    k_half_external = series_stiffness(k.bpp_sealant, k.sealant)
    k_eighth = parallel_stiffness(k_half_internal, k_half_external)

    isapprox(k_eighth, full_cell.total / 2; rtol = 5e-15) ||
        error("the full-cell and 1/8-cell stiffness assemblies are inconsistent")

    return (
        data = data,
        components = components,
        component_stiffness = k,
        full_component_stiffness = k_full,
        full_cell = full_cell,
        eighth_cell = (
            mea = k_half_mea,
            rib_bank = k_half_ribs,
            cell_core = k_half_core,
            internal = k_half_internal,
            external = k_half_external,
            total = k_eighth,
        ),
    )
end

function validate_part1_formulation(model)
    k = model.full_component_stiffness
    cell = model.full_cell

    one_cell_stack = stack_stiffness(
        [k.bpp_base, k.bpp_base],
        [cell.cell_core],
        [k.bpp_sealant, k.bpp_sealant],
        [cell.sealant],
    )
    isapprox(one_cell_stack.total, cell.total; rtol = 5e-15) ||
        error("the stack equations do not recover the one-cell equations")

    k_bolts = 2.0e6
    bolt_displacement = 0.01
    clamping = clamping_response(cell.internal, cell.external, k_bolts, bolt_displacement)
    isapprox(clamping.bolt_load, clamping.clamping_load; rtol = 5e-15) ||
        error("the equal-thickness clamping response violates static equilibrium")

    no_gap = unequal_thickness_response(
        cell.internal, cell.external, k_bolts, 0.0, 1, bolt_displacement)
    isapprox(no_gap.clamping_load, clamping.clamping_load; rtol = 5e-15) ||
        error("the zero-gap response does not recover the equal-thickness response")

    thermal = thermal_equilibrium(
        k_bolts, cell.internal, cell.external, 0.02, 0.03, 0.01)
    residual = thermal.bolt_load + thermal.internal_load + thermal.external_load
    isapprox(residual, 0.0; atol = 1e-9) ||
        error("the thermal response violates static equilibrium")
    return nothing
end

function table3_rows(model)
    scale = 1.0e6
    k = model.component_stiffness
    ma = (
        bpp_base = k.bpp_base / scale,
        bpp_rib = k.bpp_rib / scale,
        bpp_sealant = k.bpp_sealant / scale,
        sealant = k.sealant / scale,
        gdl = k.gdl / scale,
        pem = k.pem / scale,
        single_cell = model.eighth_cell.total / scale,
    )

    definitions = (
        (key = :bpp_base, label = "BPP-base (1/4)", bound = "< 1"),
        (key = :bpp_rib, label = "BPP-rib (1/2)", bound = "< 1"),
        (key = :bpp_sealant, label = "BPP-sealant (1/4)", bound = "< 1"),
        (key = :sealant, label = "Sealant (1/4)", bound = "< 1"),
        (key = :gdl, label = "GDL (1/4)", bound = "< 1"),
        (key = :pem, label = "PEM (1/8)", bound = "< 1"),
        (key = :single_cell, label = "Single cell (1/8)", bound = "< 3"),
    )

    return [(
        key = item.key,
        label = item.label,
        ma = ma[item.key],
        fea = TABLE3_FEA[item.key],
        relative_error = 100abs(ma[item.key] - TABLE3_FEA[item.key]) / TABLE3_FEA[item.key],
        article_bound = item.bound,
    ) for item in definitions]
end

function validate_table3(rows)
    for row in rows
        published = TABLE3_MA_PUBLISHED[row.key]
        isapprox(row.ma, published; rtol = 3.0e-6, atol = 5.0e-7) ||
            error("$(row.label): computed MA $(row.ma) differs from the published value $published")
    end

    rows[end].relative_error < 3 || error("single-cell relative error exceeds the article bound")
    all(row.relative_error < 1 for row in rows[1:end-1]) ||
        error("a basic-component relative error exceeds the article bound")
    return nothing
end

function print_table3(rows, elapsed)
    println("\nPart I - Table 3 reproduction")
    println("Stiffness unit: 10^6 N/mm")
    @printf("%-24s %14s %14s %14s\n", "Component", "MA computed", "FEA article", "Error [%]")
    println(repeat('-', 70))
    for row in rows
        @printf("%-24s %14.6f %14.6f %14.6f\n",
                row.label, row.ma, row.fea, row.relative_error)
    end
    @printf("Analytical solve and validation: %.6f s\n", elapsed)
end

function plot_figure12(rows, output_path, maximum_load)
    by_key = Dict(row.key => row for row in rows)
    loads = collect(range(0.0, maximum_load; length = 41))
    marker_indices = 1:5:length(loads)

    fig = Figure(size = (1320, 660), fontsize = 15)
    ax_left = Axis(fig[1, 1];
        xlabel = "Displacement [um]",
        ylabel = "Clamping load [kN]",
        title = "Single cell and bipolar-plate regions",
        limits = ((0, 25), (0, 4)))
    ax_right = Axis(fig[1, 2];
        xlabel = "Displacement [um]",
        ylabel = "Clamping load [kN]",
        title = "MEA and sealant components",
        limits = ((0, 0.85), (0, 4)))

    all_series = (
        (:bpp_base, "BPP-base", :dodgerblue, :rect),
        (:bpp_rib, "BPP-rib", :black, :cross),
        (:bpp_sealant, "BPP-sealant", :seagreen, :diamond),
        (:sealant, "Sealant", :darkorange, :star5),
        (:gdl, "GDL", :darkcyan, :circle),
        (:pem, "PEM", :purple, :utriangle),
        (:single_cell, "Single cell", :firebrick, :dtriangle),
    )
    right_series = (
        (:sealant, "Sealant", :darkorange, :star5),
        (:gdl, "GDL", :darkcyan, :circle),
        (:pem, "PEM", :purple, :utriangle),
    )

    for (key, label, color, marker) in all_series
        row = by_key[key]
        displacement_ma = 1.0e3 .* loads ./ (row.ma * 1.0e6)
        displacement_fea = 1.0e3 .* loads ./ (row.fea * 1.0e6)
        lines!(ax_left, displacement_ma, loads ./ 1.0e3;
               color = color, linewidth = 2.2, label = label)
        scatter!(ax_left, displacement_fea[marker_indices], loads[marker_indices] ./ 1.0e3;
                 color = color, marker = marker, markersize = 10,
                 strokecolor = :white, strokewidth = 0.6)
    end

    for (key, label, color, marker) in right_series
        row = by_key[key]
        displacement_ma = 1.0e3 .* loads ./ (row.ma * 1.0e6)
        displacement_fea = 1.0e3 .* loads ./ (row.fea * 1.0e6)
        lines!(ax_right, displacement_ma, loads ./ 1.0e3;
               color = color, linewidth = 2.2, label = label)
        scatter!(ax_right, displacement_fea[marker_indices], loads[marker_indices] ./ 1.0e3;
                 color = color, marker = marker, markersize = 10,
                 strokecolor = :white, strokewidth = 0.6)
    end

    axislegend(ax_left; position = :rb, nbanks = 2, labelsize = 11)
    axislegend(ax_right; position = :rb, labelsize = 11)
    Label(fig[0, 1:2], "Lin et al. (2009) Part I - Figure 12 reproduction";
          fontsize = 20, font = :bold)
    Label(fig[2, 1:2], "Solid lines: model analysis (MA) | markers: published FEA";
          fontsize = 13, color = :gray30)

    save(output_path, fig; px_per_unit = 2)
    return fig
end

function plot_table3(rows, output_path)
    nrows = length(rows)
    fig = Figure(size = (1460, 620), fontsize = 15)
    Label(fig[0, 1], "Part I - Table 3: model analysis versus published FEA";
          fontsize = 20, font = :bold)
    ax = Axis(fig[1, 1]; limits = ((0, 1), (0, nrows + 1.35)))
    hidedecorations!(ax)
    hidespines!(ax)

    x = (0.015, 0.39, 0.58, 0.76, 0.92)
    headers = ("Component", "MA\n[10^6 N/mm]", "FEA\n[10^6 N/mm]",
               "Error\n[%]", "Article\nlimit [%]")
    aligns = ((:left, :center), (:center, :center), (:center, :center),
              (:center, :center), (:center, :center))
    header_y = nrows + 0.72

    band!(ax, [0, 1], fill(nrows + 0.28, 2), fill(nrows + 1.18, 2);
          color = (:steelblue, 0.16))
    for i in eachindex(headers)
        text!(ax, x[i], header_y; text = headers[i], align = aligns[i],
              fontsize = 13, font = :bold, justification = :center)
    end

    for (index, row) in enumerate(rows)
        y = nrows - index + 0.72
        if iseven(index)
            band!(ax, [0, 1], fill(y - 0.43, 2), fill(y + 0.43, 2);
                  color = (:gray, 0.07))
        end
        text!(ax, x[1], y; text = row.label, align = (:left, :center))
        text!(ax, x[2], y; text = @sprintf("%.6f", row.ma), align = (:center, :center))
        text!(ax, x[3], y; text = @sprintf("%.6f", row.fea), align = (:center, :center))
        text!(ax, x[4], y; text = @sprintf("%.6f", row.relative_error), align = (:center, :center))
        text!(ax, x[5], y; text = row.article_bound, align = (:center, :center))
        hlines!(ax, [y - 0.45]; color = (:black, 0.18), linewidth = 0.8)
    end

    text!(ax, x[1], 0.08;
          text = "Bracketed fractions denote the symmetry portion used in the article.",
          align = (:left, :bottom), fontsize = 12, color = :gray35)
    save(output_path, fig; px_per_unit = 2)
    return fig
end

function main()
    output_dir = joinpath(@__DIR__, "figure", "fig12")
    mkpath(output_dir)

    start_time = time_ns()
    model = build_table3_model()
    rows = table3_rows(model)
    validate_part1_formulation(model)
    validate_table3(rows)
    elapsed = (time_ns() - start_time) / 1.0e9

    maximum_load = model.data.bolts_in_eighth_model * model.data.load_per_bolt
    figure12_path = joinpath(output_dir, "pemfc_part1_figure12.png")
    table3_path = joinpath(output_dir, "pemfc_part1_table3.png")
    plot_figure12(rows, figure12_path, maximum_load)
    plot_table3(rows, table3_path)
    print_table3(rows, elapsed)

    println("Figure 12: $figure12_path")
    println("Table 3:    $table3_path")
    return (model = model, rows = rows, figure12 = figure12_path, table3 = table3_path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
