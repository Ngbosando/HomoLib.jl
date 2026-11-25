"""
Resolution the candidate figures are written at. They are read as thumbnails in a
web page that holds two copies of every one of them, its own and the explorer's,
so rendering them at full size costs gigabytes to show pictures nobody looks at
pixel by pixel. Three quarters keeps every label legible and takes a third off.
"""
const FIGURE_SCALE = 0.75

"""
Copy the drawing the CAD generator made into the figure directory under the
candidate's own name. Overwrites, and raises when the drawing is absent, which is
how a silently failed CAD run is caught before it reaches the explorer.
"""
function write_geometry_preview(candidate::AssemblyCandidate, freecad_preview::AbstractString,
                                output_dir::AbstractString)
    isfile(freecad_preview) || error("FreeCAD preview not found: $freecad_preview")
    mkpath(output_dir)
    path = joinpath(output_dir, candidate.id * ".svg")
    cp(freecad_preview, path; force = true)
    return path
end

"""
Interference diagram of one structure: where its modes sit against the rotating
orders it can plausibly see, as the speed varies.

The rays are the excitation orders, the shaft ones and the ball passage ones of
the bearing that was chosen; the horizontal lines are the modes the belt load
actually excites, drawn solid, against the ones it barely stirs, drawn faint. A
crossing is a resonance only on a solid line, which is why the participations are
used to sort them. The first crossing above the running speed is the speed
ceiling of the structure, and it is the criterion the study ranks on: it needs no
assumption on how strong the excitation is, nor on how much the assembly damps.
"""
function write_campbell_plot(candidate::AssemblyCandidate, frf::AssemblyFRFResult,
                             output_dir::AbstractString)
    mkpath(output_dir)
    running_speed = candidate.pulley.rotational_speed_rpm
    ceiling_frequency = frf.natural_frequencies[frf.ceiling_mode]
    top_speed = max(1.30frf.speed_ceiling_rpm, 1.6running_speed)
    speeds = collect(range(0.0, top_speed; length = 200))
    figure = Figure(size = (960, 640), fontsize = 19)
    axis = Axis(
        figure[1, 1];
        xlabel = "Shaft speed [rpm]",
        ylabel = "Frequency [Hz]",
        title = candidate.id * " | modes against rotating orders",
        titlesize = 22,
        xlabelsize = 20,
        ylabelsize = 20,
        xticklabelsize = 17,
        yticklabelsize = 17,
        xticks = LinearTicks(6),
        yticks = LinearTicks(6),
        xgridvisible = true,
        ygridvisible = true,
        spinewidth = 1.8,
        xtickwidth = 1.8,
        ytickwidth = 1.8,
    )
    # The window stops just above the mode that sets the ceiling: the higher
    # modes are never reached in the speed range that matters and would only
    # squash the crossing being shown.
    xlims!(axis, 0.0, top_speed)
    ylims!(axis, 0.0, 1.35ceiling_frequency)

    excitations = [excitation for excitation in excitation_orders(candidate)
                   if excitation.order > 0.0]
    order_colors = [:firebrick, :darkorange3, :goldenrod3, :purple3,
                    :teal, :steelblue4, :navy]
    order_plots = []
    for (index, excitation) in pairs(excitations)
        plot = lines!(
            axis, speeds, excitation.order .* speeds ./ 60.0;
            color = order_colors[mod1(index, length(order_colors))],
            linewidth = 2.2,
        )
        push!(order_plots, plot)
    end
    excited_plot = nothing
    quiet_plot = nothing
    for (index, frequency) in pairs(frf.natural_frequencies)
        frequency <= 1.35ceiling_frequency || continue
        excited = index in frf.excited_modes
        plot = hlines!(
            axis, [frequency];
            color = excited ? (:gray15, 0.85) : (:gray55, 0.5),
            linewidth = excited ? 2.2 : 1.4,
            linestyle = excited ? :solid : :dash,
        )
        excited ? (excited_plot = plot) : (quiet_plot = plot)
    end
    running_plot = vlines!(
        axis, [running_speed];
        color = (:seagreen4, 0.9), linewidth = 2.4, linestyle = :dash,
    )
    ceiling_plot = vlines!(
        axis, [frf.speed_ceiling_rpm];
        color = (:red3, 0.9), linewidth = 2.6, linestyle = :dashdot,
    )
    scatter!(
        axis, [frf.speed_ceiling_rpm], [ceiling_frequency];
        color = :red3, markersize = 15, marker = :circle,
    )

    entries = vcat(order_plots, [running_plot, ceiling_plot])
    labels = vcat([excitation.name for excitation in excitations],
                  ["running speed", "speed ceiling"])
    excited_plot === nothing || (entries = vcat(entries, [excited_plot]);
                                 labels = vcat(labels, ["mode, driven"]))
    quiet_plot === nothing || (entries = vcat(entries, [quiet_plot]);
                               labels = vcat(labels, ["mode, weakly driven"]))
    Legend(
        figure[2, 1], entries, labels;
        orientation = :horizontal, nbanks = 2, labelsize = 15,
        framevisible = true, tellwidth = false, tellheight = true,
        padding = (6, 6, 4, 4),
    )
    Label(
        figure[3, 1],
        "ceiling " * string(round(Int, frf.speed_ceiling_rpm)) * " rpm, " *
        string(round(frf.speed_ceiling_rpm / running_speed; digits = 1)) *
        " x running speed, set by " * frf.ceiling_order * " on mode " *
        string(frf.ceiling_mode) * " at " *
        string(round(Int, ceiling_frequency)) * " Hz, 15 % separation margin
" *
        "faint lines: modes the belt load drives at under 5 % of the strongest, " *
        "which still resonate, an order of magnitude lower";
        fontsize = 15,
        color = :gray25,
        halign = :left,
        tellwidth = false,
    )
    rowsize!(figure.layout, 1, Relative(0.76))
    path = joinpath(output_dir, candidate.id * "_campbell.png")
    save(path, figure; px_per_unit = FIGURE_SCALE)
    return path
end

"""
Vibration transfer of one structure, the two roads the belt force can take out of
the pulley. The upper panel is displacement: how much the pulley itself gives way
under the belt pull, and how much of that motion reaches the output end of the
shaft. The lower panel is force: the share of the belt pull that leaves the shaft
through the bearings and enters the housings and the base, which is the road that
matters for what the machine radiates into its frame.

This says how much, once the interference diagram has said when. It is the
secondary criterion of the study, because its level depends on an assumed loss
factor while the speed ceiling does not.
"""
function write_response_plot(candidate::AssemblyCandidate, frf::AssemblyFRFResult,
                             output_dir::AbstractString)
    mkpath(output_dir)
    figure = Figure(size = (900, 760), fontsize = 20)
    axis_style = (
        titlesize = 22,
        xlabelsize = 21,
        ylabelsize = 21,
        xticklabelsize = 18,
        yticklabelsize = 18,
        xticks = LinearTicks(8),
        xgridvisible = true,
        ygridvisible = true,
        spinewidth = 1.8,
        xtickwidth = 1.8,
        ytickwidth = 1.8,
        xticksize = 7,
        yticksize = 7,
    )
    displacement_axis = Axis(
        figure[1, 1];
        ylabel = "Receptance |u/F| [m/N]",
        title = candidate.id * " | vibration transfer, loss factor " *
                string(round(100frf.loss_factor; digits = 1)) * "%",
        yscale = log10,
        axis_style...,
    )
    force_axis = Axis(
        figure[2, 1];
        xlabel = "Frequency [Hz]",
        ylabel = "Transmitted force / belt force",
        yscale = log10,
        axis_style...,
    )
    for axis in (displacement_axis, force_axis)
        vlines!(
            axis,
            frf.natural_frequencies[1:6];
            color = (:gray35, 0.45),
            linewidth = 1.2,
            linestyle = :dash,
        )
        vlines!(
            axis,
            frf.harmonic_frequencies;
            color = (:firebrick, 0.55),
            linewidth = 1.4,
            linestyle = :dot,
        )
    end
    lines!(
        displacement_axis, frf.frequencies, frf.receptance;
        color = :steelblue4, linewidth = 2.6, label = "pulley, driving point",
    )
    lines!(
        displacement_axis, frf.frequencies, frf.transfer_receptance;
        color = :darkorange3, linewidth = 2.6, label = "pulley to shaft output",
    )
    axislegend(displacement_axis; position = :lt, labelsize = 15, framevisible = true)
    lines!(
        force_axis, frf.frequencies, frf.force_transmissibility;
        color = :seagreen4, linewidth = 2.6, label = "into the housings and base",
    )
    hlines!(
        force_axis, [1.0];
        color = (:gray25, 0.7), linewidth = 1.4, linestyle = :dashdot,
        label = "unit transmission",
    )
    axislegend(force_axis; position = :lt, labelsize = 15, framevisible = true)
    Label(
        figure[3, 1],
        "dashed: modes 1-6    dotted: running harmonics 1-4    " *
        "band RMS over 0-" * string(round(Int, frf.comparison_band[2])) *
        " Hz: transfer " *
        string(round(1.0e9frf.transfer_rms; sigdigits = 3)) * " " *
        "um/kN, transmissibility " *
        string(round(frf.transmissibility_rms; sigdigits = 3));
        fontsize = 15,
        color = :gray25,
        halign = :left,
    )
    rowsize!(figure.layout, 1, Relative(0.46))
    rowsize!(figure.layout, 2, Relative(0.46))
    path = joinpath(output_dir, candidate.id * "_frf.png")
    save(path, figure; px_per_unit = FIGURE_SCALE)
    return path
end

"""
Fatigue diagram of one structure: the Haigh plane, where a rotating shaft is
read directly. The rotation makes the bending fully reversed, so the design
point sits on the alternating axis side, while the belt torque is steady and
pushes it right. Both grow with the belt tension, so the operating locus is the
straight line through the origin: where it crosses the Goodman envelope is the
tension that ends the infinite life.
"""
function write_fatigue_plot(candidate::AssemblyCandidate, output_dir::AbstractString;
                            campaign::PrototypeCampaign = PrototypeCampaign())
    mkpath(output_dir)
    fatigue = fatigue_assessment(candidate, campaign)
    diameter = candidate.pulley.bore
    modulus = pi * diameter^3 / 32
    alternating = fatigue.notch_bending * fatigue.bending_moment / modulus
    steady = sqrt(3.0) * fatigue.notch_torsion * fatigue.torque / (2modulus)
    endurance = fatigue.endurance_limit
    ultimate = candidate.ultimate_strength
    yield_strength = candidate.yield_strength

    figure = Figure(size = (900, 640), fontsize = 21)
    axis = Axis(
        figure[1, 1];
        xlabel = "Contrainte moyenne equivalente [MPa]",
        ylabel = "Contrainte alternee equivalente [MPa]",
        title = candidate.id * " | diagramme de Haigh, arbre tournant",
        titlesize = 22,
        xlabelsize = 22,
        ylabelsize = 22,
        xticklabelsize = 19,
        yticklabelsize = 19,
        spinewidth = 1.8,
        xgridvisible = true,
        ygridvisible = true,
    )

    # Goodman envelope and the Langer yield cut-off, in MPa.
    goodman_x = [0.0, 1.0e-6ultimate]
    goodman_y = [1.0e-6endurance, 0.0]
    langer_x = [0.0, 1.0e-6yield_strength]
    langer_y = [1.0e-6yield_strength, 0.0]
    band!(
        axis, goodman_x, [0.0, 0.0], goodman_y;
        color = (:seagreen, 0.13),
    )
    lines!(axis, goodman_x, goodman_y; color = :seagreen4, linewidth = 3,
           label = "Goodman, endurance illimitee")
    lines!(axis, langer_x, langer_y; color = :firebrick, linewidth = 2.4,
           linestyle = :dash, label = "Langer, limite elastique")

    # Operating locus: both stresses grow with the belt tension.
    reserve = fatigue.safety_factor
    locus_x = [0.0, 1.0e-6steady * reserve]
    locus_y = [0.0, 1.0e-6alternating * reserve]
    lines!(axis, locus_x, locus_y; color = :steelblue4, linewidth = 2.4,
           linestyle = :dot, label = "lieu de fonctionnement")
    scatter!(
        axis, [1.0e-6steady], [1.0e-6alternating];
        color = :steelblue4, markersize = 20, marker = :circle,
        label = "point de conception",
    )
    scatter!(
        axis, [locus_x[2]], [locus_y[2]];
        color = :firebrick, markersize = 18, marker = :xcross,
        label = "rupture en fatigue",
    )
    text!(
        axis, 1.0e-6steady, 1.0e-6alternating;
        text = " n = " * string(round(reserve; digits = 1)) * ", soit " *
               string(round(reserve; digits = 1)) * " x la tension nominale",
        align = (:left, :bottom), fontsize = 17, color = :steelblue4,
        offset = (6, 6),
    )
    limits!(axis, 0, 1.05e-6ultimate, 0, 1.15e-6endurance)
    axislegend(axis; position = :rt, labelsize = 15, framevisible = true)
    path = joinpath(output_dir, candidate.id * "_fatigue.png")
    save(path, figure; px_per_unit = FIGURE_SCALE)
    return path
end

"""
Write rows to CSV, taking the header from the first one. Commas inside a value
become semicolons rather than being quoted: the fields here are identifiers,
rule traces and reasons, never prose, and unquoted output stays readable by every
tool that opens it. Raises on an empty list, which would give a headerless file.
"""
function write_dataset_csv(path::AbstractString, rows::AbstractVector{<:NamedTuple})
    isempty(rows) && error("Cannot write an empty assembly-design dataset.")
    headers = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(string.(headers), ','))
        for row in rows
            values = [replace(string(getproperty(row, name)), ',' => ';') for name in headers]
            println(io, join(values, ','))
        end
    end
    return path
end

"""
Append one row, writing the header first if the file is new.

This is what makes a long sweep survivable: the dataset is complete after every
candidate rather than at the end, so an interrupted run loses only the one it was
working on. The header is not checked against an existing file, so appending rows
of a different shape would corrupt it silently.
"""
function append_dataset_row(path::AbstractString, row::NamedTuple)
    headers = propertynames(row)
    new_file = !isfile(path)
    open(path, "a") do io
        new_file && println(io, join(string.(headers), ','))
        values = [replace(string(getproperty(row, name)), ',' => ';') for name in headers]
        println(io, join(values, ','))
    end
    return path
end

"""
Everything known about one solved candidate, flattened into a single row: the
arrangement rules and their numeric codes, the dimensions, the analytical
predictions, the finite element results, the vibration transfers, the thermal
cases, the costs, the figure paths and the timings.

Analytical and computed quantities are both kept, side by side, on purpose: their
difference is a check on both, and a candidate where they diverge is worth looking
at rather than averaging away.
"""
function dataset_row(candidate::AssemblyCandidate, cad, mesh::AssemblyMesh,
                     result::AssemblyStaticResult, frf::AssemblyFRFResult,
                     finite_element_data, geometry_image::AbstractString,
                     response_image::AbstractString, fatigue_image::AbstractString,
                     campbell_image::AbstractString;
                     campaign::PrototypeCampaign = PrototypeCampaign(),
                     thermal_case = nothing)
    ranges = shaft_ranges(candidate)
    concept = assess_concept(candidate, campaign)
    bolts = concept.bolts
    thermal = concept.thermal
    support_a = support_stiffness(candidate, concept.mechanics.reaction_a)
    support_b = support_stiffness(candidate, concept.mechanics.reaction_b)
    total_time = cad.elapsed + mesh.elapsed + result.assembly_time + result.solve_time +
                 frf.eigensolve_time + frf.response_time
    support_a_x = mean(mesh.nodes[mesh.groups[:bearing_a], 1])
    support_b_x = mean(mesh.nodes[mesh.groups[:bearing_b], 1])
    load_x = mean(mesh.nodes[mesh.groups[:pulley_load], 1])
    span = support_b_x - support_a_x
    load_norm = norm(collect(candidate.pulley.radial_force))
    expected_a = load_norm * (support_b_x - load_x) / span
    expected_b = load_norm * (load_x - support_a_x) / span
    radial_reaction_a = hypot(result.reaction_a[2], result.reaction_a[3])
    radial_reaction_b = hypot(result.reaction_b[2], result.reaction_b[3])
    balance_error = 100norm(
        collect(result.reaction) .+ collect(candidate.pulley.radial_force),
    ) / load_norm
    split_error = 100maximum((
        abs(radial_reaction_a - expected_a) / expected_a,
        abs(radial_reaction_b - expected_b) / expected_b,
    ))
    analytical_deflection = concept.mechanics.load_point_deflection
    fe_deflection = abs(result.pulley_displacement)
    deflection_error = 100abs(fe_deflection - analytical_deflection) /
                       analytical_deflection
    dataset_dir = dirname(dirname(abspath(geometry_image)))
    return (
        id = candidate.id,
        bearing_reference = candidate.bearing_reference,
        support_family = candidate.support_family,
        base_family = string(candidate.base_family),
        shaft_architecture = string(candidate.shaft_architecture),
        locating_bearing = string(candidate.locating_bearing),
        stack_layout = string(candidate.stack_layout),
        torque_interface = string(candidate.torque_interface),
        axial_retention = string(candidate.axial_retention),
        support_family_code = SUPPORT_FAMILY_CODES[candidate.support_family],
        base_family_code = BASE_FAMILY_CODES[candidate.base_family],
        shaft_architecture_code = candidate.shaft_architecture === :between_bearings ? 1 : 2,
        locating_bearing_code = candidate.locating_bearing === :A ? 1 : 2,
        stack_layout_code = STACK_LAYOUT_CODES[candidate.stack_layout],
        torque_interface_code = TORQUE_INTERFACE_CODES[candidate.torque_interface],
        axial_retention_code = AXIAL_RETENTION_CODES[candidate.axial_retention],
        bearing_diameter_mm = 1.0e3candidate.bearing_diameter,
        bearing_outer_diameter_mm = 1.0e3candidate.bearing_outer_diameter,
        bearing_width_mm = 1.0e3candidate.bearing_width,
        shaft_length_mm = 1.0e3candidate.shaft_length,
        shaft_bore_mm = 1.0e3candidate.shaft_bore,
        shoulder_diameter_mm = 1.0e3candidate.shoulder_diameter,
        pulley_bore_mm = 1.0e3candidate.pulley.bore,
        pulley_hub_length_mm = 1.0e3candidate.pulley.hub_length,
        pulley_outer_diameter_mm = 1.0e3candidate.pulley.outer_diameter,
        pulley_groove_count = candidate.pulley.groove_count,
        bearing_center_distance_mm = 1.0e3 * (
            sum(ranges.bearing_b) / 2 - sum(ranges.bearing_a) / 2
        ),
        axis_height_mm = 1.0e3candidate.axis_height,
        base_thickness_mm = 1.0e3candidate.base_thickness,
        mesh_size_mm = 1.0e3candidate.mesh_size,
        radial_force_N = load_norm,
        belt_torque_Nm = belt_torque(candidate.pulley),
        bearing_A_reaction_N = radial_reaction_a,
        bearing_B_reaction_N = radial_reaction_b,
        reaction_balance_error_pct = balance_error,
        point_load_reaction_split_error_pct = split_error,
        support_constraint_error_um = 1.0e6result.support_constraint_error,
        bearing_A_misalignment_deg = rad2deg(result.misalignment_a),
        bearing_B_misalignment_deg = rad2deg(result.misalignment_b),
        bolt_tension_N = bolts.tension,
        bolt_shear_N = bolts.shear,
        bolt_nominal_diameter_mm = 1.0e3bolts.nominal_diameter,
        bolt_preload_kN = 1.0e-3bolts.preload,
        bolt_tensile_safety_factor = bolts.tensile_safety_factor,
        bolt_slip_safety_factor = bolts.slip_safety_factor,
        thread_engagement_ratio = bolts.thread_engagement_ratio,
        fatigue_safety_factor = concept.fatigue.safety_factor,
        endurance_limit_MPa = 1.0e-6concept.fatigue.endurance_limit,
        notch_factor_bending = concept.fatigue.notch_bending,
        thermal_growth_um = 1.0e6thermal.growth,
        thermal_growth_margin = thermal.growth_margin_ratio,
        thermal_blocked_force_kN = 1.0e-3thermal.blocked_force,
        thermal_blocked_stress_MPa = 1.0e-6thermal.blocked_stress,
        thermal_blocked_force_N_per_K = thermal.blocked_force_per_kelvin,
        thermal_friction_force_N = thermal.friction_force,
        bearing_clearance_loss_um = 1.0e6thermal.clearance_loss,
        residual_bearing_clearance_um = 1.0e6thermal.residual_clearance,
        fe_thermal_free_stress_MPa = thermal_case === nothing ? 0.0 :
            1.0e-6thermal_case.free_stress,
        fe_thermal_blocked_stress_MPa = thermal_case === nothing ? 0.0 :
            1.0e-6thermal_case.blocked_stress,
        fe_thermal_growth_um = thermal_case === nothing ? 0.0 :
            1.0e6thermal_case.growth,
        shaft_mass_kg = result.shaft_mass,
        pulley_mass_kg = finite_element_data.system.pulley_mass,
        rotating_mass_kg = result.shaft_mass + finite_element_data.system.pulley_mass,
        max_displacement_mm = 1.0e3result.max_displacement,
        pulley_displacement_mm = 1.0e3result.pulley_displacement,
        max_von_mises_MPa = 1.0e-6result.max_von_mises,
        estimated_component_cost = candidate.estimated_component_cost,
        market_cost_EUR = concept.costs.market_cost,
        paid_cost_EUR = concept.costs.paid_cost,
        in_kind_value_EUR = concept.costs.in_kind_value,
        prototype_budget_margin_EUR = concept.costs.prototype_budget_margin,
        monthly_paid_cost_EUR = concept.costs.monthly_paid_cost,
        monthly_budget_margin_EUR = concept.costs.monthly_budget_margin,
        chain_margin_mm = 1.0e3concept.chain.worst_case_margin,
        chain_closure_error_um = 1.0e6concept.chain.closure_error,
        # Written out so the acceptance gate can be re-applied to a dataset
        # rather than trusted from the run that produced it. A sweep resumes from
        # its own CSV, so rows can survive a change of rules they were never
        # judged against, and a gate that reads the file catches that.
        chain_margin_valid = Int(concept.chain.worst_case_margin >= 0.0),
        assembly_sequence_valid = Int(concept.buildability.sequence.valid),
        kinematic_valid = concept.kinematics.valid,
        shaft_spin_free = concept.kinematics.shaft_spin_free,
        thermal_expansion_free = concept.kinematics.thermal_expansion_free,
        analytical_safety_factor = concept.mechanics.safety_factor,
        analytical_deflection_mm = 1.0e3concept.mechanics.load_point_deflection,
        fe_to_analytical_deflection_ratio = fe_deflection / analytical_deflection,
        fe_analytical_deflection_error_pct = deflection_error,
        bearing_life_hours = concept.mechanics.bearing_life_hours,
        radial_stiffness_N_per_m = concept.mechanics.radial_stiffness,
        radial_stiffness_MN_per_m = 1.0e-6concept.mechanics.radial_stiffness,
        shaft_stiffness_MN_per_m = 1.0e-6concept.mechanics.shaft_radial_stiffness,
        bearing_stiffness_MN_per_m = 1.0e-6support_a.bearing,
        housing_stiffness_MN_per_m = 1.0e-6support_a.housing_vertical,
        plate_stiffness_MN_per_m = 1.0e-6support_a.plate,
        support_stiffness_A_MN_per_m = 1.0e-6support_a.vertical,
        support_stiffness_B_MN_per_m = 1.0e-6support_b.vertical,
        fe_assembly_stiffness_MN_per_m = 1.0e-6load_norm / abs(result.pulley_displacement),
        critical_speed_rpm = concept.mechanics.critical_speed_rpm,
        critical_speed_ratio = concept.mechanics.critical_speed_ratio,
        first_natural_frequency_Hz = frf.natural_frequencies[1],
        sixth_natural_frequency_Hz = frf.natural_frequencies[6],
        # Vibration transfer, band averaged over 0 to 1.15 times the sixth mode.
        # The band average is preferred to the peak because the peak is set by
        # the assumed loss factor and the average is not.
        transfer_rms_um_per_kN = 1.0e6 * 1.0e3frf.transfer_rms,
        driving_rms_um_per_kN = 1.0e6 * 1.0e3frf.driving_rms,
        transmissibility_rms = frf.transmissibility_rms,
        transmissibility_peak = frf.transmissibility_band_peak,
        transmissibility_static_error = frf.transmissibility_static_error,
        harmonic_transfer_um_per_kN = 1.0e6 * 1.0e3maximum(frf.harmonic_transfer),
        harmonic_transmissibility = maximum(frf.harmonic_transmissibility),
        resonance_separation_margin = frf.separation_margin,
        # The headline vibration criterion: the speed at which a plausible
        # rotating order first reaches an excitable mode, with a 15 % margin.
        speed_ceiling_rpm = frf.speed_ceiling_rpm,
        speed_ceiling_ratio = frf.speed_ceiling_rpm /
                              candidate.pulley.rotational_speed_rpm,
        speed_ceiling_order = frf.ceiling_order,
        speed_ceiling_mode = frf.ceiling_mode,
        excited_mode_count = length(frf.excited_modes),
        operating_speed_ceiling_rpm = campaign.maximum_operating_speed_rpm,
        speed_ceiling_confirmed = Int(
            frf.speed_ceiling_rpm >= campaign.maximum_operating_speed_rpm
        ),
        unbalance_amplitude_um = 1.0e6frf.unbalance_amplitude,
        frf_loss_factor = frf.loss_factor,
        frf_band_upper_Hz = frf.comparison_band[2],
        modal_constraint_error = frf.modal_constraint_error,
        modal_residual = frf.modal_residual,
        derivation = derivation_trace(candidate),
        complexity_index = concept.manufacturing.complexity_index,
        cad_compatible = concept.cad_compatible,
        mesh_element_type = string(element_symbol_of(mesh)),
        mesh_nodes = size(mesh.nodes, 1),
        mesh_elements = size(mesh.elements, 1),
        cad_time_s = cad.elapsed,
        mesh_time_s = mesh.elapsed,
        homolib_assembly_time_s = result.assembly_time,
        homolib_solve_time_s = result.solve_time,
        homolib_modes_time_s = frf.eigensolve_time,
        homolib_frf_time_s = frf.response_time,
        total_time_s = total_time,
        valid = concept.valid,
        geometry_image = abspath(geometry_image),
        response_image = abspath(response_image),
        fatigue_image = abspath(fatigue_image),
        campbell_image = abspath(campbell_image),
        step_file = abspath(cad.paths.assembly_step),
        vtk_file = abspath(result.vtk_path),
        geometry_image_relative = relpath(geometry_image, dataset_dir),
        response_image_relative = relpath(response_image, dataset_dir),
        fatigue_image_relative = relpath(fatigue_image, dataset_dir),
        campbell_image_relative = relpath(campbell_image, dataset_dir),
        step_file_relative = relpath(cad.paths.assembly_step, dataset_dir),
        vtk_file_relative = relpath(result.vtk_path, dataset_dir),
    )
end

"""
Write the small TOML that says what produced a dataset and when, so a file found
later can be traced back to a version of the study rather than guessed at.
"""
function write_dataset_metadata(path::AbstractString, row_count::Int)
    metadata = Dict(
        "dataset" => Dict(
            "name" => "HomoLib assembly design",
            "created_at" => string(now()),
            "candidate_count" => row_count,
            "cad_generator" => "FreeCADCmd",
            "mesher" => "Gmsh",
            "solver" => "HomoLib",
            "pulley_geometry_included" => true,
            "response" => "collocated radial receptance through the sixth mode",
        ),
    )
    open(path, "w") do io
        TOML.print(io, metadata; sorted = true)
    end
    return path
end
