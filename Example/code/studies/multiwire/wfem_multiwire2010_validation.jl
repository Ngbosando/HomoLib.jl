# 1. DEPENDENCIES

using Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie

include(joinpath(@__DIR__, "..", "cable7", "wfem_single_twisted_wire_probe.jl"))
# include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))

"""
Reference data extracted from Treyssede and Laguerre,
"Investigation of elastic modes propagating in multi-wire helical waveguides",
Journal of Sound and Vibration, 2010.

This file is intentionally only a validation scaffold. It does not modify the
WFEM solvers or the mesh generators.
"""

# 2. ARTICLE REFERENCE AND FIGURE-10 DATA

function multiwire2010_reference(; a_core::Real = 2.7e-3,
                                  outer_radius_ratio::Real = 0.967,
                                  centerline_radius_ratio::Real = 1.967,
                                  lay_angle_deg::Real = 7.9,
                                  E::Real = 2.17e11,
                                  nu::Real = 0.28,
                                  rho::Real = 7800.0)
    a_core = Float64(a_core)
    a_outer = Float64(outer_radius_ratio) * a_core
    R = Float64(centerline_radius_ratio) * a_core
    phi = deg2rad(lay_angle_deg)
    L = 2pi * R / tan(phi)
    cs = shear_velocity(; E = E, nu = nu, rho = rho)
    cl_bar = sqrt(E / rho)

    return (
        source = "Treyssede and Laguerre 2010, Investigation of elastic modes propagating in multi-wire helical waveguides",
        a_core = a_core,
        a_outer = a_outer,
        outer_radius_ratio = Float64(outer_radius_ratio),
        centerline_radius_ratio = Float64(centerline_radius_ratio),
        centerline_radius = R,
        lay_angle_deg = Float64(lay_angle_deg),
        lay_length = L,
        tau = 2pi / L,
        E = Float64(E),
        nu = Float64(nu),
        rho = Float64(rho),
        cs = cs,
        bar_velocity = cl_bar,
        seven_wire_section_dofs = 6975,
        contact_model = "six point stick contacts between core and peripheral wires",
        fig8 = (
            note = "Single-wire benchmark. Black: straight central wire; gray: peripheral helical wire. Left: normalized frequency vs wavenumber. Right: normalized energy velocity vs frequency.",
            target = "The helical L(0,1) energy velocity must strongly decrease at the lowest frequencies.",
        ),
        notch = (
            Omega = 0.35,
            frequency_hz = 0.35 * cs / (2pi * a_core),
            note = "Fig. 9/10 veering notch, reported around 68 kHz.",
        ),
        fig10 = (
            branch1 = (
                p1a = (ka = 0.10, Omega = 0.16, ve_over_cs = 1.56),
                p1b = (ka = 0.31, Omega = 0.35, ve_over_cs = 0.12),
                p1c = (ka = 1.34, Omega = 1.00, ve_over_cs = 0.94),
            ),
            branch2 = (
                p2a = (ka = 0.10, Omega = 0.36, ve_over_cs = 0.00),
                p2b = (ka = 0.20, Omega = 0.37, ve_over_cs = 0.35),
                p2c = (ka = 0.63, Omega = 1.00, ve_over_cs = 1.55),
            ),
        ),
        stages = (
            "1. Fig. 8/13 straight central wire: recover the circular rod L(0,1) velocity.",
            "2. Fig. 8/14 one peripheral helical wire: recover the low-frequency L(0,1) velocity decrease.",
            "3. Seven-wire section only: match the article geometry and the six stick contact points.",
            "4. Seven-wire dispersion: reproduce the Fig. 9 notch and then the Fig. 10 branch identification.",
        ),
    )
end

frequency_from_Omega(Omega::Real, ref = multiwire2010_reference()) =
    Float64(Omega) * ref.cs / (2pi * ref.a_core)

Omega_from_frequency(frequency_hz::Real, ref = multiwire2010_reference()) =
    2pi * Float64(frequency_hz) * ref.a_core / ref.cs

function multiwire2010_fig10_points(ref = multiwire2010_reference())
    rows = NamedTuple[]
    for (branch_name, branch) in pairs(ref.fig10)
        for (point_name, point) in pairs(branch)
            push!(rows, (
                branch = branch_name,
                point = point_name,
                ka = point.ka,
                Omega = point.Omega,
                frequency_hz = frequency_from_Omega(point.Omega, ref),
                ve_over_cs = point.ve_over_cs,
            ))
        end
    end
    return rows
end

function print_multiwire2010_reference(ref = multiwire2010_reference())
    @printf("[Multiwire 2010 reference]\n")
    @printf("    a_core = %.4g m, a_outer/a_core = %.4f, R/a_core = %.4f\n",
            ref.a_core, ref.outer_radius_ratio, ref.centerline_radius_ratio)
    @printf("    lay angle = %.3f deg, lay length = %.6g m, tau = %.6g 1/m\n",
            ref.lay_angle_deg, ref.lay_length, ref.tau)
    @printf("    E = %.4g Pa, nu = %.3f, rho = %.1f kg/m3\n",
            ref.E, ref.nu, ref.rho)
    @printf("    cs = %.3f m/s, bar velocity = %.3f m/s\n",
            ref.cs, ref.bar_velocity)
    @printf("    seven-wire section dofs in paper = %d\n",
            ref.seven_wire_section_dofs)
    @printf("    notch Omega = %.3f -> f = %.3f kHz\n",
            ref.notch.Omega, ref.notch.frequency_hz / 1e3)
    println("    contact model: ", ref.contact_model)

    println("\n[Fig. 8 single-wire target]")
    println("    ", ref.fig8.note)
    println("    ", ref.fig8.target)

    println("\n[Fig. 10 seven-wire branch points - later validation]")
    @printf("    %-8s %-6s %-10s %-10s %-12s %-10s\n",
            "branch", "point", "ka", "Omega", "freq_kHz", "ve/cs")
    for row in multiwire2010_fig10_points(ref)
        @printf("    %-8s %-6s %-10.4f %-10.4f %-12.3f %-10.4f\n",
                String(row.branch), String(row.point), row.ka, row.Omega,
                row.frequency_hz / 1e3, row.ve_over_cs)
    end

    println("\n[Validation order]")
    for stage in ref.stages
        println("    ", stage)
    end
    return ref
end

function nearest_multiwire2010_fig10_errors(points; ref = multiwire2010_reference(),
                                            w_ka::Real = 1.0,
                                            w_Omega::Real = 1.0,
                                            w_ve::Real = 1.0)
    rows = NamedTuple[]
    refs = multiwire2010_fig10_points(ref)

    for target in refs
        best = nothing
        best_score = Inf
        for point in points
            hasproperty(point, :ka) || continue
            hasproperty(point, :Omega) || continue
            hasproperty(point, :ve_over_cs) || continue
            score = (Float64(w_ka) * (point.ka - target.ka))^2 +
                    (Float64(w_Omega) * (point.Omega - target.Omega))^2 +
                    (Float64(w_ve) * (point.ve_over_cs - target.ve_over_cs))^2
            if score < best_score
                best_score = score
                best = point
            end
        end
        push!(rows, (
            target = target,
            nearest = best,
            score = sqrt(best_score),
            dka = best === nothing ? NaN : best.ka - target.ka,
            dOmega = best === nothing ? NaN : best.Omega - target.Omega,
            dve = best === nothing ? NaN : best.ve_over_cs - target.ve_over_cs,
        ))
    end

    return rows
end

# 3. STEP-1 STRAIGHT-WIRE VALIDATION

function ensure_single_wire_probe_loaded!()
    include(joinpath(@__DIR__, "..", "cable7", "wfem_single_twisted_wire_probe.jl"))
    return nothing
end

function print_velocity_validation_rows(rows)
    @printf("    %-8s %-14s %-14s %-14s %-14s %-12s\n",
            "Omega", "ka WFE", "ka ref", "v/cs WFE", "v/cs ref", "rel err")
    for row in rows
        @printf("    %-8.4f %-14.6e %-14.6e %-14.6e %-14.6e %-12.4e\n",
                row.Omega,
                real(row.computed_ka),
                row.reference_ka,
                row.computed_v_over_cs,
                row.reference_v_over_cs,
                row.rel_error)
    end
end

function plot_multiwire2010_step1(result;
                                  savepath = joinpath(@__DIR__, "figure", "step1", "multiwire2010_step1_straight_wire.png"))
    ensure_single_wire_probe_loaded!()

    fig = Figure(size = (760, 460))
    ax = Axis(fig[1, 1],
              title = "Straight central wire (step 1)",
              xlabel = L"\Omega = \omega\, a / c_s",
              ylabel = L"v_{L(0,1)} / c_s")

    xs = [row.Omega for row in result.rows]
    ys = [row.computed_v_over_cs for row in result.rows]
    scatter!(ax, xs, ys, color = :black, markersize = 9,
             label = "WFE selected branch")
    lines!(ax, xs, ys, color = :black)

    refv = result.reference.bar_velocity / result.reference.cs
    hlines!(ax, [refv], color = :tomato, linestyle = :dash,
            label = "bar velocity")
    axislegend(ax, position = :rb)
    save(savepath, fig)
    return fig
end

function run_multiwire2010_step1_straight_wire_validation(;
        Omegas = range(0.02, 0.30; length = 8),
        a::Real = 2.7e-3,
        E::Real = 2.17e11,
        nu::Real = 0.28,
        rho::Real = 7800.0,
        mesh_h::Real = a / 8,
        n_layers::Int = 3,
        straight_cell_length_over_a::Real = 1.0,
        method::Symbol = :alvaro_sparse,
        nev::Int = 80,
        branch_range::UnitRange{Int} = -4:4,
        imag_tol::Real = 5.0e-3,
        save_fig::Bool = true,
        fig_savepath = joinpath(@__DIR__, "figure", "step1", "multiwire2010_step1_straight_wire.png"),
        verbose::Bool = true)

    ensure_single_wire_probe_loaded!()
    ref = multiwire2010_reference(a_core = a, E = E, nu = nu, rho = rho)
    target_v = ref.bar_velocity / ref.cs

    build_cell = getfield(@__MODULE__, :build_treyssede2008_single_wire_cell)
    ka_candidates = getfield(@__MODULE__, :ka_candidates_at_omega)
    nearest_velocity = getfield(@__MODULE__, :nearest_velocity_branch)

    cell = Base.invokelatest(build_cell;
        a = ref.a_core,
        E = ref.E,
        nu = ref.nu,
        rho = ref.rho,
        alpha_deg = 0.0,
        mesh_h = mesh_h,
        n_layers = n_layers,
        straight_cell_length_over_a = straight_cell_length_over_a,
        boundary_transform = :identity)

    rows = NamedTuple[]
    for Omega in Omegas
        omega = Float64(Omega) * ref.cs / ref.a_core
        candidates = Base.invokelatest(ka_candidates, cell, omega;
                                       method = method,
                                       nev = nev,
                                       branch_range = branch_range)
        ka, v, err = Base.invokelatest(nearest_velocity, candidates, Omega, target_v;
                                       imag_tol = imag_tol)
        push!(rows, (
            Omega = Float64(Omega),
            computed_ka = ka,
            reference_ka = Float64(Omega) / target_v,
            computed_v_over_cs = v,
            reference_v_over_cs = target_v,
            abs_error = err,
            rel_error = err / target_v,
        ))
    end

    result = (
        reference = ref,
        cell = cell,
        rows = rows,
        method = method,
        mesh_h = Float64(mesh_h),
        n_layers = n_layers,
    )

    if verbose
        println("[Multiwire 2010 step 1] straight central wire, L(0,1) long-wave check")
        @printf("    a = %.6g m, mesh_h/a = %.5f, layers = %d, method = %s\n",
                ref.a_core, mesh_h / ref.a_core, n_layers, string(method))
        @printf("    nodes/elements = %d/%d, BACK/FRONT/I = %d/%d/%d\n",
                size(cell.nodes, 1), size(cell.elements, 1),
                length(cell.ind_BACK), length(cell.ind_FRONT), length(cell.ind_I))
        @printf("    reference bar velocity = %.3f m/s = %.6f cs\n",
                ref.bar_velocity, target_v)
        print_velocity_validation_rows(rows)
    end

    save_fig && plot_multiwire2010_step1(result; savepath = fig_savepath)
    return result
end

# 4. HELICAL BRANCH EXTRACTION

function real_positive_ka(candidates; imag_tol::Real = 5.0e-3,
                           ka_min::Real = 1.0e-8,
                           ka_max::Real = Inf)
    out = Float64[]
    for ka in candidates
        isfinite(real(ka)) && isfinite(imag(ka)) || continue
        abs(imag(ka)) <= imag_tol || continue
        kr = real(ka)
        ka_min < kr <= ka_max || continue
        push!(out, kr)
    end
    sort!(unique(out))
    return out
end

function finite_difference_velocity(omega, k; scale::Real = 1.0)
    n = length(omega)
    v = fill(NaN, n)
    n == length(k) || return v
    for i in 1:n
        if !isfinite(k[i])
            continue
        elseif i == 1 && n >= 2 && isfinite(k[2]) && k[2] != k[1]
            v[i] = scale * (omega[2] - omega[1]) / (k[2] - k[1])
        elseif i == n && n >= 2 && isfinite(k[n - 1]) && k[n] != k[n - 1]
            v[i] = scale * (omega[n] - omega[n - 1]) / (k[n] - k[n - 1])
        elseif 1 < i < n && isfinite(k[i - 1]) && isfinite(k[i + 1]) &&
               k[i + 1] != k[i - 1]
            v[i] = scale * (omega[i + 1] - omega[i - 1]) / (k[i + 1] - k[i - 1])
        end
    end
    return v
end

function select_helical_compression_branch(ka_sets, Omega_wire, cos_phi, target_v_over_cs)
    n = length(ka_sets)
    selected = fill(NaN, n)
    n == length(Omega_wire) || return selected

    prev_ka = NaN
    prev_Omega = NaN
    for i in n:-1:1
        local_ka = ka_sets[i]
        isempty(local_ka) && continue

        if !isfinite(prev_ka)
            best = first(local_ka)
            best_score = Inf
            for ka in local_ka
                vp_axis = cos_phi * Omega_wire[i] / ka
                score = abs(vp_axis - target_v_over_cs)
                if score < best_score
                    best = ka
                    best_score = score
                end
            end
            selected[i] = best
        else
            predicted = prev_ka * Omega_wire[i] / max(prev_Omega, eps(Float64))
            best = first(local_ka)
            best_score = Inf
            for ka in local_ka
                score = abs(ka - predicted)
                if score < best_score
                    best = ka
                    best_score = score
                end
            end
            selected[i] = best
        end

        prev_ka = selected[i]
        prev_Omega = Omega_wire[i]
    end

    return selected
end

function plot_multiwire2010_step2(result;
                                  savepath = joinpath(@__DIR__, "figure", "step2", "multiwire2010_step2_helical_wire.png"))
    fig = Figure(size = (820, 500))
    ax = Axis(fig[1, 1],
              title = "Single peripheral helical wire (step 2)",
              xlabel = "Frequency (kHz)",
              ylabel = L"v / c_s")

    f = [row.frequency_hz / 1e3 for row in result.rows]
    vp = [row.vp_axis_over_cs for row in result.rows]
    vg = [row.vg_axis_over_cs for row in result.rows]

    lines!(ax, f, vp, color = :gray35, linestyle = :dot,
           label = "selected phase velocity")
    scatter!(ax, f, vp, color = :gray35, markersize = 7)
    lines!(ax, f, vg, color = :black,
           label = "finite-difference group velocity")
    scatter!(ax, f, vg, color = :black, markersize = 8)

    hlines!(ax, [result.reference.bar_velocity / result.reference.cs],
            color = :tomato, linestyle = :dash, label = "bar velocity")
    axislegend(ax, position = :rb)
    save(savepath, fig)
    return fig
end

# 5. TREYSSEDE SECTION MESH AND CELL

function treyssede2010_helical_wire_section_points(; a::Real,
                                                     helix_radius::Real,
                                                     lay_angle_deg::Real,
                                                     theta0::Real = 0.0,
                                                     n_boundary::Int = 96)
    n_boundary >= 16 || error("n_boundary must be >= 16.")
    phi = deg2rad(lay_angle_deg)
    Lturn = 2pi * helix_radius / tan(phi)
    ell = hypot(Lturn, 2pi * helix_radius)
    alpha = 4pi^2 * helix_radius / (ell * Lturn)

    pts = NTuple{2,Float64}[]
    for q in 0:(n_boundary - 1)
        t = 2pi * q / n_boundary
        angle = alpha * a * sin(t) + theta0
        x = (helix_radius + a * cos(t)) * cos(angle) -
            a * (Lturn / ell) * sin(t) * sin(angle)
        y = (helix_radius + a * cos(t)) * sin(angle) +
            a * (Lturn / ell) * sin(t) * cos(angle)
        push!(pts, (x, y))
    end
    return pts, (
        Lz_turn = Lturn,
        arc_turn = ell,
        alpha_section = alpha,
    )
end

function single_wire_gmsh_twist_treyssede2010_section_prism_mesh(; a::Real,
                                                                   helix_radius::Real,
                                                                   alpha_deg::Real,
                                                                   turn_fraction::Real,
                                                                   n_layers::Int,
                                                                   mesh_h::Real,
                                                                   n_boundary::Int = 96,
                                                                   output_file::AbstractString = "")
    n_layers > 0 || error("n_layers must be > 0.")
    0.0 < turn_fraction <= 1.0 || error("turn_fraction must be in (0, 1].")

    section_points, section_geom =
        treyssede2010_helical_wire_section_points(a = a,
                                                   helix_radius = helix_radius,
                                                   lay_angle_deg = alpha_deg,
                                                   n_boundary = n_boundary)
    cell_z = turn_fraction * section_geom.Lz_turn
    twist_angle = 2pi * turn_fraction

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("single_wire_treyssede2010_twisting_section")
        geo = gmsh.model.geo

        point_tags = Int[]
        for (x, y) in section_points
            push!(point_tags, geo.addPoint(x, y, 0.0, mesh_h))
        end
        spline = geo.addSpline(vcat(point_tags, point_tags[1]))
        loop = geo.addCurveLoop([spline])
        back_surf = geo.addPlaneSurface([loop])
        geo.synchronize()

        out = geo.twist(
            [(2, back_surf)],
            0.0, 0.0, 0.0,
            0.0, 0.0, cell_z,
            0.0, 0.0, 1.0,
            twist_angle,
            [n_layers],
            [1.0],
            true,
        )
        front_surf = out[1][2]
        geo.synchronize()

        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(1)

        if !isempty(output_file)
            gmsh.write(output_file)
        end

        elements = extract_volume_elements(:Pri6, 1)
        elements, nodes, ind_BACK, ind_FRONT, ind_I =
            compact_gmsh_single_wire_mesh(elements, back_surf, front_surf,
                                           twist_angle)
        return elements, nodes, ind_BACK, ind_FRONT, ind_I, (
            L = cell_z,
            Lz = cell_z,
            Lz_turn = section_geom.Lz_turn,
            arc_turn = section_geom.arc_turn,
            twist_angle = twist_angle,
            construction = :treyssede2010_twisting_section,
            n_boundary = n_boundary,
            alpha_section = section_geom.alpha_section,
        )
    finally
        gmsh.finalize()
    end
end

function build_multiwire2010_twisting_section_single_wire_cell(;
        a::Real,
        E::Real,
        nu::Real,
        rho::Real,
        helix_radius_ratio::Real,
        alpha_deg::Real,
        turn_fraction::Real = 1 / 6,
        n_layers::Int = 1,
        mesh_h::Real = a / 4,
        n_boundary::Int = 96,
        boundary_transform::Symbol = :screw,
        output_file::AbstractString = "")
    ensure_single_wire_probe_loaded!()
    elements, nodes, ind_BACK, ind_FRONT, ind_I, geom =
        single_wire_gmsh_twist_treyssede2010_section_prism_mesh(
            a = a,
            helix_radius = helix_radius_ratio * a,
            alpha_deg = alpha_deg,
            turn_fraction = turn_fraction,
            n_layers = n_layers,
            mesh_h = mesh_h,
            n_boundary = n_boundary,
            output_file = output_file)

    cell_from_mesh = getfield(@__MODULE__, :cell_from_prism_mesh)
    cell = Base.invokelatest(cell_from_mesh, elements, nodes, ind_BACK, ind_FRONT, ind_I;
                             a = a,
                             L = geom.L,
                             twist_angle = geom.twist_angle,
                             boundary_transform = boundary_transform,
                             E = E,
                             nu = nu,
                             rho = rho)

    return merge(cell, (
        helical = geom,
        section = (triangles = Matrix{Int}(undef, 0, 3),
                   xy = reduce(vcat, ([p[1] p[2]] for p in treyssede2010_helical_wire_section_points(
                       a = a,
                       helix_radius = helix_radius_ratio * a,
                       lay_angle_deg = alpha_deg,
                       n_boundary = n_boundary)[1]))),
    ))
end

# 6. STEP-2 HELICAL-WIRE SCAN

function run_multiwire2010_step2_helical_wire_scan(;
        frequencies_hz = range(40e3, 360e3; length = 9),
        E::Real = 2.17e11,
        nu::Real = 0.28,
        rho::Real = 7800.0,
        mesh_h::Union{Nothing,Real} = nothing,
        n_layers::Int = 1,
        turn_fraction::Real = 1 / 6,
        boundary_transform::Symbol = :screw,
        method::Symbol = :alvaro_sparse,
        nev::Int = 60,
        ka_max::Real = 12.0,
        imag_tol::Real = 5.0e-3,
        construction::Symbol = :twisting_section,
        n_boundary::Int = 96,
        save_fig::Bool = true,
        fig_savepath = joinpath(@__DIR__, "figure", "step2", "multiwire2010_step2_helical_wire.png"),
        verbose::Bool = true)

    ensure_single_wire_probe_loaded!()
    ref = multiwire2010_reference(E = E, nu = nu, rho = rho)
    a = ref.a_outer
    R_over_a = ref.centerline_radius / ref.a_outer
    phi = deg2rad(ref.lay_angle_deg)
    mesh_h_eff = mesh_h === nothing ? a / 4 : Float64(mesh_h)

    build_cell = construction === :twisting_section ?
                 build_multiwire2010_twisting_section_single_wire_cell :
                 construction === :frenet_section ?
                 getfield(@__MODULE__, :build_treyssede2008_gmsh_twist_frenet_section_single_wire_cell) :
                 error("construction must be :twisting_section or :frenet_section.")
    ka_candidates = getfield(@__MODULE__, :ka_candidates_at_omega)
    fig6_branch_range = getfield(@__MODULE__, :fig6_branch_range)

    cell = if construction === :twisting_section
        Base.invokelatest(build_cell;
            a = a,
            E = ref.E,
            nu = ref.nu,
            rho = ref.rho,
            helix_radius_ratio = R_over_a,
            alpha_deg = ref.lay_angle_deg,
            mesh_h = mesh_h_eff,
            n_layers = n_layers,
            turn_fraction = turn_fraction,
            n_boundary = n_boundary,
            boundary_transform = boundary_transform)
    else
        Base.invokelatest(build_cell;
            a = a,
            E = ref.E,
            nu = ref.nu,
            rho = ref.rho,
            helix_radius_ratio = R_over_a,
            alpha_deg = ref.lay_angle_deg,
            mesh_h = mesh_h_eff,
            n_layers = n_layers,
            turn_fraction = turn_fraction,
            boundary_transform = boundary_transform)
    end

    branch_range = Base.invokelatest(fig6_branch_range, cell, ka_max)
    frequencies = Float64.(collect(frequencies_hz))
    omega = 2pi .* frequencies
    Omega_wire = omega .* a ./ ref.cs

    ka_sets = Vector{Vector{Float64}}(undef, length(frequencies))
    for i in eachindex(frequencies)
        candidates = Base.invokelatest(ka_candidates, cell, omega[i];
                                       method = method,
                                       nev = nev,
                                       branch_range = branch_range)
        ka_sets[i] = real_positive_ka(candidates;
                                       imag_tol = imag_tol,
                                       ka_max = ka_max)
    end

    cos_phi = cos(phi)
    target_v = ref.bar_velocity / ref.cs
    selected_ka = select_helical_compression_branch(ka_sets, Omega_wire,
                                                     cos_phi, target_v)
    k_phys_arc = selected_ka ./ a
    vg_axis = finite_difference_velocity(omega, k_phys_arc; scale = cos_phi)

    rows = NamedTuple[]
    for i in eachindex(frequencies)
        vp_axis = isfinite(selected_ka[i]) ? cos_phi * Omega_wire[i] / selected_ka[i] : NaN
        push!(rows, (
            frequency_hz = frequencies[i],
            Omega_wire = Omega_wire[i],
            selected_ka = selected_ka[i],
            vp_axis_over_cs = vp_axis,
            vg_axis_over_cs = vg_axis[i] / ref.cs,
            n_candidates = length(ka_sets[i]),
        ))
    end

    trend_ok = begin
        vals = [row.vg_axis_over_cs for row in rows if isfinite(row.vg_axis_over_cs)]
        length(vals) >= 2 && first(vals) < last(vals)
    end

    result = (
        reference = ref,
        cell = cell,
        rows = rows,
        ka_sets = ka_sets,
        trend_ok = trend_ok,
        method = method,
        mesh_h = mesh_h_eff,
        n_layers = n_layers,
        turn_fraction = Float64(turn_fraction),
        construction = construction,
        branch_range = branch_range,
    )

    if verbose
        println("[Multiwire 2010 step 2] single peripheral helical wire scan")
        @printf("    a_outer = %.6g m, R/a_outer = %.5f, phi = %.3f deg\n",
                a, R_over_a, ref.lay_angle_deg)
        @printf("    construction = %s\n", string(construction))
        @printf("    turn_fraction = %.5f, L/a = %.5f, twist = %.3f deg\n",
                turn_fraction, cell.params.L / cell.params.a,
                rad2deg(cell.params.twist_angle))
        @printf("    mesh_h/a = %.5f, layers = %d, nodes/elements = %d/%d\n",
                mesh_h_eff / a, n_layers, size(cell.nodes, 1), size(cell.elements, 1))
        @printf("    branch_range = %s, method = %s, nev = %d\n",
                string(branch_range), string(method), nev)
        @printf("    expected qualitative trend: low frequency slower than high frequency -> %s\n",
                trend_ok ? "ok" : "not confirmed")
        @printf("    %-10s %-10s %-12s %-12s %-12s %-8s\n",
                "f_kHz", "Omega", "ka", "vp/cs", "vg/cs", "n")
        for row in rows
            @printf("    %-10.3f %-10.4f %-12.5e %-12.5e %-12.5e %-8d\n",
                    row.frequency_hz / 1e3,
                    row.Omega_wire,
                    row.selected_ka,
                    row.vp_axis_over_cs,
                    row.vg_axis_over_cs,
                    row.n_candidates)
        end
    end

    save_fig && plot_multiwire2010_step2(result; savepath = fig_savepath)
    return result
end

# 7. FIGURE-8 SINGLE-WIRE DIAGNOSTIC

function multiwire2010_single_wire_cloud(cell, Omegas_ref, ref;
                                          method::Symbol = :alvaro_sparse,
                                          nev::Int = 48,
                                          ka_max::Real = 6.0,
                                          ka_im_max::Real = 5.0e-3,
                                          vg_max::Real = 3.0,
                                          branch_range = nothing)
    ka_candidates = getfield(@__MODULE__, :ka_candidates_at_omega)
    fig6_branch_range = getfield(@__MODULE__, :fig6_branch_range)
    brange = branch_range === nothing ?
             Base.invokelatest(fig6_branch_range, cell, ka_max * cell.params.a / ref.a_core) :
             branch_range

    Om_pts = Float64[]
    ka_pts = Float64[]
    vg_Om_pts = Float64[]
    vg_pts = Float64[]

    for Omega_ref in Omegas_ref
        omega = Float64(Omega_ref) * ref.cs / ref.a_core
        candidates = Base.invokelatest(ka_candidates, cell, omega;
                                       method = method,
                                       nev = nev,
                                       branch_range = brange)
        for ka_cell in candidates
            isfinite(real(ka_cell)) && isfinite(imag(ka_cell)) || continue
            abs(imag(ka_cell)) <= ka_im_max || continue
            ka_ref = real(ka_cell) * ref.a_core / cell.params.a
            0.0 <= ka_ref <= ka_max || continue
            push!(ka_pts, ka_ref)
            push!(Om_pts, Float64(Omega_ref))
        end

        modes = PeriodicStructures.wfem_modes(cell, omega;
                                formulation = method,
                                nev = nev,
                                partial_solver = :auto)
        for mode in modes
            lambda = ComplexF64(mode.lambda)
            abs(abs(lambda) - 1.0) <= 5.0e-2 || continue
            real(mode.k) > 0 || continue
            vg = PeriodicStructures.energy_group_velocity(mode, cell, omega) / ref.cs
            isfinite(vg) || continue
            0.0 <= vg <= vg_max || continue
            push!(vg_Om_pts, Float64(Omega_ref))
            push!(vg_pts, vg)
        end
    end

    return (
        Omega = Om_pts,
        ka = ka_pts,
        vg_Omega = vg_Om_pts,
        vg = vg_pts,
        branch_range = brange,
    )
end

function plot_multiwire2010_fig8(result;
                                 savepath = joinpath(@__DIR__, "figure", "fig8", "multiwire2010_fig8_single_wires.png"))
    fig = CairoMakie.Figure(size = (1100, 470), fontsize = 13)

    ax1 = CairoMakie.Axis(fig[1, 1],
                          title = "Fig. 8 left - single-wire dispersion",
                          xlabel = L"k\, a",
                          ylabel = L"\Omega = \omega\, a / c_s")
    CairoMakie.scatter!(ax1, result.central.Omega, result.central.ka;
                        color = (:black, 0.70), markersize = 3,
                        label = "central straight wire")
    CairoMakie.scatter!(ax1, result.helical.Omega, result.helical.ka;
                        color = (:gray55, 0.70), markersize = 3,
                        label = "peripheral helical wire")
    CairoMakie.xlims!(ax1, 0, result.settings.ka_max)
    CairoMakie.ylims!(ax1, result.settings.Omega_min, result.settings.Omega_max)
    CairoMakie.axislegend(ax1, position = :rb)

    ax2 = CairoMakie.Axis(fig[1, 2],
                          title = "Fig. 8 right - energy velocity",
                          xlabel = L"\Omega = \omega\, a / c_s",
                          ylabel = L"v_e / c_s")
    CairoMakie.scatter!(ax2, result.central.vg_Omega, result.central.vg;
                        color = (:black, 0.70), markersize = 4,
                        label = "central straight wire")
    CairoMakie.scatter!(ax2, result.helical.vg_Omega, result.helical.vg;
                        color = (:gray55, 0.70), markersize = 4,
                        label = "peripheral helical wire")
    CairoMakie.xlims!(ax2, result.settings.Omega_min, result.settings.Omega_max)
    CairoMakie.ylims!(ax2, 0, result.settings.vg_max)
    CairoMakie.axislegend(ax2, position = :rt)

    CairoMakie.Label(fig[0, :],
                     "Treyssede and Laguerre 2010 Fig. 8 diagnostic",
                     fontsize = 18, font = :bold)
    CairoMakie.save(savepath, fig)
    return fig
end

function run_multiwire2010_fig8_single_wire_diagnostic(;
        Omega_min::Real = 0.02,
        Omega_max::Real = 2.0,
        n_freq::Int = 16,
        E::Real = 2.17e11,
        nu::Real = 0.28,
        rho::Real = 7800.0,
        mesh_h_core::Union{Nothing,Real} = nothing,
        mesh_h_outer::Union{Nothing,Real} = nothing,
        n_layers::Int = 1,
        turn_fraction::Real = 1 / 6,
        helical_construction::Symbol = :twisting_section,
        n_boundary::Int = 72,
        method::Symbol = :alvaro_sparse,
        nev::Int = 48,
        ka_max::Real = 6.0,
        ka_im_max::Real = 5.0e-3,
        vg_max::Real = 3.0,
        save_fig::Bool = true,
        fig_savepath = joinpath(@__DIR__, "figure", "fig8", "multiwire2010_fig8_single_wires.png"),
        verbose::Bool = true)

    ensure_single_wire_probe_loaded!()
    ref = multiwire2010_reference(E = E, nu = nu, rho = rho)
    Omegas = collect(range(Omega_min, Omega_max; length = n_freq))

    core_mesh_h = mesh_h_core === nothing ? ref.a_core / 4 : Float64(mesh_h_core)
    outer_mesh_h = mesh_h_outer === nothing ? ref.a_outer / 4 : Float64(mesh_h_outer)

    central_cell = Base.invokelatest(getfield(@__MODULE__, :build_treyssede2008_single_wire_cell);
        a = ref.a_core,
        E = ref.E,
        nu = ref.nu,
        rho = ref.rho,
        alpha_deg = 0.0,
        mesh_h = core_mesh_h,
        n_layers = n_layers,
        straight_cell_length_over_a = 1.0,
        boundary_transform = :identity)

    R_over_a_outer = ref.centerline_radius / ref.a_outer
    helical_builder = helical_construction === :twisting_section ?
                      build_multiwire2010_twisting_section_single_wire_cell :
                      helical_construction === :frenet_section ?
                      getfield(@__MODULE__, :build_treyssede2008_gmsh_twist_frenet_section_single_wire_cell) :
                      error("helical_construction must be :twisting_section or :frenet_section.")

    helical_cell = if helical_construction === :twisting_section
        Base.invokelatest(helical_builder;
            a = ref.a_outer,
            E = ref.E,
            nu = ref.nu,
            rho = ref.rho,
            helix_radius_ratio = R_over_a_outer,
            alpha_deg = ref.lay_angle_deg,
            mesh_h = outer_mesh_h,
            n_layers = n_layers,
            turn_fraction = turn_fraction,
            n_boundary = n_boundary,
            boundary_transform = :screw)
    else
        Base.invokelatest(helical_builder;
            a = ref.a_outer,
            E = ref.E,
            nu = ref.nu,
            rho = ref.rho,
            helix_radius_ratio = R_over_a_outer,
            alpha_deg = ref.lay_angle_deg,
            mesh_h = outer_mesh_h,
            n_layers = n_layers,
            turn_fraction = turn_fraction,
            boundary_transform = :screw)
    end

    central = multiwire2010_single_wire_cloud(central_cell, Omegas, ref;
                                               method = method,
                                               nev = nev,
                                               ka_max = ka_max,
                                               ka_im_max = ka_im_max,
                                               vg_max = vg_max)
    helical = multiwire2010_single_wire_cloud(helical_cell, Omegas, ref;
                                               method = method,
                                               nev = nev,
                                               ka_max = ka_max,
                                               ka_im_max = ka_im_max,
                                               vg_max = vg_max)

    result = (
        reference = ref,
        central_cell = central_cell,
        helical_cell = helical_cell,
        central = central,
        helical = helical,
        settings = (
            Omega_min = Float64(Omega_min),
            Omega_max = Float64(Omega_max),
            n_freq = n_freq,
            ka_max = Float64(ka_max),
            vg_max = Float64(vg_max),
            helical_construction = helical_construction,
        ),
    )

    if verbose
        println("[Multiwire 2010 Fig. 8 diagnostic] single wires")
        @printf("    central: nodes/elements = %d/%d, mesh_h/a = %.4f\n",
                size(central_cell.nodes, 1), size(central_cell.elements, 1),
                core_mesh_h / ref.a_core)
        @printf("    helical: nodes/elements = %d/%d, mesh_h/a_outer = %.4f, construction = %s\n",
                size(helical_cell.nodes, 1), size(helical_cell.elements, 1),
                outer_mesh_h / ref.a_outer, string(helical_construction))
        @printf("    left points: central=%d, helical=%d\n",
                length(central.ka), length(helical.ka))
        @printf("    right points: central=%d, helical=%d\n",
                length(central.vg), length(helical.vg))
        println("    target: ", ref.fig8.target)
    end

    save_fig && plot_multiwire2010_fig8(result; savepath = fig_savepath)
    return result
end

# 8. FIGURE-3 TWISTED-CYLINDER CELL

function multiwire2010_fig3_twisted_cylinder_mesh(; a::Real,
                                                    tau_a::Real,
                                                    cell_length_over_a::Real,
                                                    n_layers::Int,
                                                    mesh_h::Real)
    n_layers > 0 || error("n_layers must be > 0.")
    L = Float64(cell_length_over_a) * Float64(a)
    twist_angle = Float64(tau_a) * Float64(cell_length_over_a)

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("multiwire2010_fig3_twisted_cylinder")
        geo = gmsh.model.geo

        c = geo.addPoint(0.0, 0.0, 0.0, mesh_h)
        p1 = geo.addPoint(a, 0.0, 0.0, mesh_h)
        p2 = geo.addPoint(0.0, a, 0.0, mesh_h)
        p3 = geo.addPoint(-a, 0.0, 0.0, mesh_h)
        p4 = geo.addPoint(0.0, -a, 0.0, mesh_h)
        arcs = [
            geo.addCircleArc(p1, c, p2),
            geo.addCircleArc(p2, c, p3),
            geo.addCircleArc(p3, c, p4),
            geo.addCircleArc(p4, c, p1),
        ]
        loop = geo.addCurveLoop(arcs)
        back_surf = geo.addPlaneSurface([loop])
        geo.synchronize()

        out = geo.twist(
            [(2, back_surf)],
            0.0, 0.0, 0.0,
            0.0, 0.0, L,
            0.0, 0.0, 1.0,
            twist_angle,
            [n_layers],
            [1.0],
            true,
        )
        front_surf = out[1][2]
        geo.synchronize()

        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(1)

        elements = extract_volume_elements(:Pri6, 1)
        compact = getfield(@__MODULE__, :compact_gmsh_single_wire_mesh)
        elements, nodes, ind_BACK, ind_FRONT, ind_I =
            Base.invokelatest(compact, elements, back_surf, front_surf, twist_angle)

        return elements, nodes, ind_BACK, ind_FRONT, ind_I, (
            L = L,
            twist_angle = twist_angle,
        )
    finally
        gmsh.finalize()
    end
end

function build_multiwire2010_fig3_twisting_candidate_cell(; a::Real = 2.5e-3,
                                                           E::Real = 210.0e9,
                                                           nu::Real = 0.30,
                                                           rho::Real = 7800.0,
                                                           tau_a::Real = 0.5,
                                                           cell_length_over_a::Real = 1.0,
                                                           n_layers::Int = 2,
                                                           mesh_h::Real = a / 6)
    ensure_single_wire_probe_loaded!()
    elements, nodes, ind_BACK, ind_FRONT, ind_I, geom =
        multiwire2010_fig3_twisted_cylinder_mesh(
            a = a,
            tau_a = tau_a,
            cell_length_over_a = cell_length_over_a,
            n_layers = n_layers,
            mesh_h = mesh_h,
        )

    cell_from_mesh = getfield(@__MODULE__, :cell_from_prism_mesh)
    cell = Base.invokelatest(cell_from_mesh, elements, nodes, ind_BACK, ind_FRONT, ind_I;
                             a = a,
                             L = geom.L,
                             twist_angle = geom.twist_angle,
                             boundary_transform = :screw,
                             E = E,
                             nu = nu,
                             rho = rho)
    return merge(cell, (
        fig3 = (
            system = :twisting_candidate,
            tau_a = Float64(tau_a),
            twist_angle = geom.twist_angle,
        ),
    ))
end

# 9. FIGURE-3 MODAL POSTPROCESSING

function multiwire2010_mode_circumferential_order(mode, cell; mmax::Int = 4)
    q = ComplexF64.(mode.qL)
    nb = length(cell.ind_BACK)
    length(q) >= 3nb || return (m = 0, score = 0.0)

    theta = Float64[]
    ur = ComplexF64[]
    ut = ComplexF64[]
    uz = ComplexF64[]
    a = get(cell.params, :a, 1.0)

    for (i, node_id) in enumerate(cell.ind_BACK)
        x = cell.nodes[node_id, 1]
        y = cell.nodes[node_id, 2]
        r = hypot(x, y)
        r > 0.15a || continue
        th = atan(y, x)
        ux = q[3i - 2]
        uy = q[3i - 1]
        push!(theta, th)
        push!(ur, ux * cos(th) + uy * sin(th))
        push!(ut, -ux * sin(th) + uy * cos(th))
        push!(uz, q[3i])
    end

    isempty(theta) && return (m = 0, score = 0.0)

    best_m = 0
    best_score = -Inf
    for m in 0:mmax
        c = exp.(-im .* m .* theta)
        s = abs2(sum(ur .* c)) + abs2(sum(ut .* c)) + abs2(sum(uz .* c))
        if s > best_score
            best_score = s
            best_m = m
        end
    end
    total = sum(abs2, ur) + sum(abs2, ut) + sum(abs2, uz)
    return (m = best_m, score = best_score / max(total, eps(Float64)))
end

function multiwire2010_fig3_modal_cloud(cell, Omegas;
                                         method::Symbol = :alvaro_sparse,
                                         nev::Int = 80,
                                         ka_max::Real = 5.0,
                                         imag_tol::Real = 5.0e-3,
                                         branch_range = nothing,
                                         mmax::Int = 4,
                                         tol::Real = 1.0e-9,
                                         restarts::Int = 120)
    fig6_branch_range = getfield(@__MODULE__, :fig6_branch_range)
    brange = branch_range === nothing ?
             Base.invokelatest(fig6_branch_range, cell, ka_max) :
             branch_range

    ka_pts = Float64[]
    Om_pts = Float64[]
    m_pts = Int[]
    score_pts = Float64[]

    for Omega in Omegas
        omega = Float64(Omega) * cell.params.cs / cell.params.a
        modes = PeriodicStructures.wfem_modes(cell, omega;
                                formulation = method,
                                nev = nev,
                                partial_solver = :auto,
                                tol = tol,
                                restarts = restarts)
        for mode in modes
            lambda = ComplexF64(mode.lambda)
            isfinite(real(lambda)) && isfinite(imag(lambda)) && abs(lambda) > eps(Float64) || continue
            # FORWARD-going only. The T-palindromic QEP gives symplectic pairs
            # (λ, 1/λ) = forward/backward waves with opposite energy flux. Keeping
            # kr>0 *after* branch unfolding wrongly admits the backward partner, which
            # appears as descending branches crossing the physical (rising) ones.
            # Select the forward half by the energy-flux sign carried by each mode
            # (mode.power = ½ω·Im⟨fL,qL⟩); for this cell the forward/rising branches
            # are the negative-flux half (verified on Cartesian and twisting cells).
            # NB: this is only unambiguous when ka_max sits in the 1st Brillouin zone
            # (cell_length_over_a ≲ π/ka_max); otherwise folding scrambles the sign.
            (hasproperty(mode, :power) && real(mode.power) < 0) || continue
            order = multiwire2010_mode_circumferential_order(mode, cell; mmax = mmax)
            base_k = im * log(lambda) / cell.params.L
            for b in brange
                k = base_k + 2pi * b / cell.params.L
                ka = k * cell.params.a
                isfinite(real(ka)) && isfinite(imag(ka)) || continue
                abs(imag(ka)) <= imag_tol || continue
                kr = real(ka)
                0.0 <= kr <= ka_max || continue
                push!(ka_pts, kr)
                push!(Om_pts, Float64(Omega))
                push!(m_pts, order.m)
                push!(score_pts, order.score)
            end
        end
    end

    return (
        ka = ka_pts,
        Omega = Om_pts,
        m = m_pts,
        m_score = score_pts,
        branch_range = brange,
    )
end

function multiwire2010_fig3_mode_shift_cloud(cartesian, tau_a::Real, ka_max::Real)
    ka_pts = Float64[]
    Om_pts = Float64[]
    for (ka, Omega, m) in zip(cartesian.ka, cartesian.Omega, cartesian.m)
        shifts = m == 0 ? (0.0,) : (-Float64(m) * tau_a, Float64(m) * tau_a)
        for sh in shifts
            shifted = ka + sh
            0.0 <= shifted <= ka_max || continue
            push!(ka_pts, shifted)
            push!(Om_pts, Omega)
        end
    end
    return (ka = ka_pts, Omega = Om_pts)
end

function plot_multiwire2010_fig3(result;
                                    savepath = joinpath(@__DIR__, "figure", "fig3", "multiwire2010_fig3_cartesian_vs_twisting_v2.png"))
    fig = CairoMakie.Figure(size = (820, 560), fontsize = 13)
    ax = CairoMakie.Axis(fig[1, 1],
                         xlabel = L"k\, a",
                         ylabel = L"\Omega = \omega\, a / c_s",
                         title = "Multiwire diagnostic (scale 0..5)")

    CairoMakie.scatter!(ax, result.cartesian.ka, result.cartesian.Omega;
                        color = (:black, 0.70), markersize = 4,
                        label = "Cartesian WFEM")
    CairoMakie.scatter!(ax, result.shifted.ka, result.shifted.Omega;
                        color = (:tomato, 0.25), markersize = 3,
                        label = "mode-order shifts")
    CairoMakie.scatter!(ax, result.twisting.ka, result.twisting.Omega;
                        color = (:gray50, 0.70), markersize = 4,
                        label = "twisting candidate")

    CairoMakie.xlims!(ax, 0, 5)
    CairoMakie.ylims!(ax, 0, 5)
    CairoMakie.axislegend(ax, position = :rb)
    CairoMakie.save(savepath, fig)
    return fig
end

# 10. FIGURE-3 DIAGNOSTIC DRIVER

function run_multiwire2010_fig3_cylinder_diagnostic(;
        a::Real = 2.5e-3,
        E::Real = 210.0e9,
        nu::Real = 0.30,
        rho::Real = 7800.0,
        tau_a::Real = 0.5,
        cell_length_over_a::Real = 1.0,
        mesh_h::Real = a / 6,
        n_layers::Int = 2,
        Omega_min::Real = 0.02,
        Omega_max::Real = 5.0,
        n_freq::Int = 28,
        ka_max::Real = 5.0,
        imag_tol::Real = 5.0e-3,
        method::Symbol = :alvaro_sparse,
        nev::Int = 90,
        mmax::Int = 4,
        save_fig::Bool = true,
        fig_savepath = joinpath(@__DIR__, "figure", "fig3", "multiwire2010_fig3_cartesian_vs_twisting_v2.png"),
        verbose::Bool = true)
    ensure_single_wire_probe_loaded!()

    # Keep ka_max inside the 1st Brillouin zone: kL ∈ (-π,π] ⇒ ka ∈ (-πa/L, πa/L],
    # so ka_max ≤ πa/L ⇒ cell_length_over_a ≤ π/ka_max. Beyond it the dispersion
    # folds; the forward/backward (energy-flux sign) separation in
    # multiwire2010_fig3_modal_cloud then breaks and the backward branches leak back
    # in as descending curves crossing the physical ones.
    cell_length_over_a_eff = min(Float64(cell_length_over_a), 0.9 * pi / Float64(ka_max))
    if cell_length_over_a_eff < Float64(cell_length_over_a) - 1e-9
        @warn "fig3: cell_length_over_a=$(cell_length_over_a) folds ka_max=$(ka_max) beyond the 1st Brillouin zone; using $(round(cell_length_over_a_eff, digits=3)) (≈π/ka_max) to keep the forward-mode selection clean."
    end

    cartesian_cell = Base.invokelatest(getfield(@__MODULE__, :build_treyssede2008_single_wire_cell);
        a = a,
        E = E,
        nu = nu,
        rho = rho,
        alpha_deg = 0.0,
        mesh_h = mesh_h,
        n_layers = n_layers,
        straight_cell_length_over_a = cell_length_over_a_eff,
        boundary_transform = :identity)

    twisting_cell = build_multiwire2010_fig3_twisting_candidate_cell(
        a = a,
        E = E,
        nu = nu,
        rho = rho,
        tau_a = tau_a,
        cell_length_over_a = cell_length_over_a_eff,
        n_layers = n_layers,
        mesh_h = mesh_h,
    )

    Omegas = collect(range(Omega_min, Omega_max; length = n_freq))
    cartesian = multiwire2010_fig3_modal_cloud(cartesian_cell, Omegas;
                                                method = method,
                                                nev = nev,
                                                ka_max = ka_max,
                                                imag_tol = imag_tol,
                                                mmax = mmax)
    twisting = multiwire2010_fig3_modal_cloud(twisting_cell, Omegas;
                                               method = method,
                                               nev = nev,
                                               ka_max = ka_max,
                                               imag_tol = imag_tol,
                                               mmax = mmax)
    shifted = multiwire2010_fig3_mode_shift_cloud(cartesian, tau_a, ka_max)

    result = (
        cartesian_cell = cartesian_cell,
        twisting_cell = twisting_cell,
        cartesian = cartesian,
        twisting = twisting,
        shifted = shifted,
        settings = (
            tau_a = Float64(tau_a),
            ka_max = Float64(ka_max),
            Omega_max = Float64(Omega_max),
            mesh_h_over_a = Float64(mesh_h) / Float64(a),
            n_layers = n_layers,
            n_freq = n_freq,
            mmax = mmax,
        ),
    )

    if verbose
        println("[Multiwire 2010 Fig. 3 diagnostic v2] cylinder, scale 0..5")
        @printf("    tau*a = %.4f, axes ka/Omega = [0, %.1f]\n", tau_a, ka_max)
        @printf("    mesh_h/a = %.5f, layers = %d, n_freq = %d\n",
                mesh_h / a, n_layers, n_freq)
        @printf("    Cartesian points = %d, shifted points = %d, twisting points = %d\n",
                length(cartesian.ka), length(shifted.ka), length(twisting.ka))
        save_fig && println("    saved figure : ", fig_savepath)
    end

    save_fig && plot_multiwire2010_fig3(result; savepath = fig_savepath)
    return result
end
