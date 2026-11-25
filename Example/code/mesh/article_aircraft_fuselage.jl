include(joinpath(@__DIR__, "wfe_article_gmsh_helpers.jl"))
using HomoLib
"""
    article_aircraft_fuselage_substructure_gmsh(filename="article_aircraft_fuselage_substructure.msh"; kwargs...)

Generate one periodic cylindrical shell substructure for the aircraft fuselage
benchmark.

Corrected structural interpretation for one periodic cell:

- cell length = `pitch = 0.4 m`
- skin radius = `radius`
- skin thickness = `0.001 m`
- axial flat stiffeners are internal, distributed along the circumference
- default axial stiffener count = 16 for 32 circumferential divisions
- axial stiffeners:
    t = `axial_stiffener_thickness = 0.002 m`
    h = `axial_stiffener_height = 0.035 m`
- one circumferential flat stiffener is internal at the middle of the cell:
    x = pitch / 2 = 0.2 m
    t = `circumferential_stiffener_thickness = 0.005 m`
    h = `circumferential_stiffener_height = 0.035 m`

The returned `ind_BACK`, `ind_FRONT` and `ind_I` sets are sorted for WFE assembly.
"""
function article_aircraft_fuselage_substructure_gmsh(
        filename::AbstractString = "article_aircraft_fuselage_substructure.msh";
        radius::Real = 2.0,
        pitch::Real = 0.4,
        circumferential_divisions::Integer = 32,
        axial_stiffener_count::Integer = 16,
        axial_stiffener_height::Real = 0.035,
        circumferential_stiffener_height::Real = 0.035,
        shell_thickness::Real = 0.001,
        circumferential_stiffener_thickness::Real = 0.005,
        axial_stiffener_thickness::Real = 0.002,
        stiffener_style::Symbol = :web,
        element_order::Integer = 1,
        element_family::Symbol = :Quad,
        write_mesh::Bool = false,
        show_gui::Bool = false)

    # stiffener_style :
    #   :flat -> "flat stiffeners" (these Silva Fig. 4.8) : bandes tangentielles
    #            posees SUR la peau (rayon r), largeur h le long de la surface,
    #            attachees par un bord (l'autre bord est libre, noeuds propres).
    #            Stringer : bord libre a theta_j + h/r ; cadre : bord libre a
    #            x_station + h (comptes de noeuds identiques au style :web).
    #   :web  -> voiles radiaux internes (peau -> r-h), interpretation initiale.
    stiffener_style in (:flat, :web) || error("stiffener_style must be :flat or :web.")

    r = Float64(radius)
    d = Float64(pitch)

    h_axial = Float64(axial_stiffener_height)
    h_circ = Float64(circumferential_stiffener_height)

    r > 0.0 || error("radius must be positive.")
    d > 0.0 || error("pitch must be positive.")
    h_axial > 0.0 || error("axial_stiffener_height must be positive.")
    h_circ > 0.0 || error("circumferential_stiffener_height must be positive.")
    h_axial < r || error("axial_stiffener_height must be smaller than radius.")
    h_circ < r || error("circumferential_stiffener_height must be smaller than radius.")

    ntheta = Int(circumferential_divisions)
    ntheta >= 8 || error("circumferential_divisions must be at least 8.")

    n_stringers = Int(axial_stiffener_count)
    n_stringers > 0 || error("axial_stiffener_count must be positive.")
    n_stringers <= ntheta || error("axial_stiffener_count must be <= circumferential_divisions.")

    element_order_int = Int(element_order)
    element_type = article_gmsh_element_symbol(element_family, element_order_int)

    haskey(ARTICLE_GMSH_ELEM_CODE_2D, element_type) ||
        error("Unsupported shell element type $element_type.")

    # Stringers must lie on existing circumferential grid lines.
    # For ntheta = 32 and n_stringers = 16, this gives:
    # 0, 2, 4, ..., 30.
    stringer_indices = sort(unique([
        mod(round(Int, k * ntheta / n_stringers), ntheta)
        for k in 0:(n_stringers - 1)
    ]))

    length(stringer_indices) == n_stringers ||
        error("axial_stiffener_count creates duplicate angular positions. Choose a smaller count.")

    gmsh.initialize()

    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("article_aircraft_fuselage_substructure")

        geo = gmsh.model.geo

        # Three axial stations:
        #   1 -> BACK, x = 0
        #   2 -> middle frame, x = d/2
        #   3 -> FRONT, x = d
        xs = (0.0, 0.5 * d, d)

        point_cache = Dict{Any, Int}()
        curve_cache = Dict{Any, Int}()
        center_cache = Dict{Int, Int}()

        theta(j) = 2.0 * pi * mod(j, ntheta) / ntheta

        function center_point(i)
            return get!(center_cache, i) do
                geo.addPoint(xs[i], 0.0, 0.0, d)
            end
        end

        function radius_for_level(level)
            if level === :skin
                return r
            elseif level === :axial_tip
                return r - h_axial
            elseif level === :circumferential_tip
                return r - h_circ
            else
                error("Unknown radial level: $level.")
            end
        end

        function point_on_ring(i, j, level)
            jm = mod(j, ntheta)
            key = (i, jm, level)

            return get!(point_cache, key) do
                rr = radius_for_level(level)
                th = theta(jm)

                geo.addPoint(
                    xs[i],
                    rr * cos(th),
                    rr * sin(th),
                    d
                )
            end
        end

        function ring_arc(i, j, level)
            jm = mod(j, ntheta)
            key = (:ring, i, jm, level)

            return get!(curve_cache, key) do
                p0 = point_on_ring(i, jm, level)
                p1 = point_on_ring(i, jm + 1, level)
                c = center_point(i)

                line = geo.addCircleArc(p0, c, p1)
                geo.mesh.setTransfiniteCurve(line, 2)

                line
            end
        end

        function axial_curve(i, j, level)
            jm = mod(j, ntheta)
            key = (:axial, i, jm, level)

            return get!(curve_cache, key) do
                p0 = point_on_ring(i, jm, level)
                p1 = point_on_ring(i + 1, jm, level)

                line = geo.addLine(p0, p1)
                geo.mesh.setTransfiniteCurve(line, 2)

                line
            end
        end

        function axial_radial_curve(i, j)
            jm = mod(j, ntheta)
            key = (:axial_radial, i, jm)

            return get!(curve_cache, key) do
                p0 = point_on_ring(i, jm, :skin)
                p1 = point_on_ring(i, jm, :axial_tip)

                line = geo.addLine(p0, p1)
                geo.mesh.setTransfiniteCurve(line, 2)

                line
            end
        end

        function circumferential_radial_curve(i, j)
            jm = mod(j, ntheta)
            key = (:circumferential_radial, i, jm)

            return get!(curve_cache, key) do
                p0 = point_on_ring(i, jm, :skin)
                p1 = point_on_ring(i, jm, :circumferential_tip)

                line = geo.addLine(p0, p1)
                geo.mesh.setTransfiniteCurve(line, 2)

                line
            end
        end

        # ------------------------------------------------------------------
        # Style :flat — bandes tangentielles sur la peau (rayon r).
        # Stringer : bord libre a l'angle theta_j + dth (dth = h_axial / r).
        # Cadre    : bord libre a x_station + h_circ (anneau complet, rayon r).
        # ------------------------------------------------------------------
        dth_strap = h_axial / r

        function stringer_free_point(i, j)
            jm = mod(j, ntheta)
            return get!(point_cache, (:strfree, i, jm)) do
                th = theta(jm) + dth_strap
                geo.addPoint(xs[i], r * cos(th), r * sin(th), d)
            end
        end

        function stringer_free_axial(i, j)
            jm = mod(j, ntheta)
            return get!(curve_cache, (:strfree_ax, i, jm)) do
                line = geo.addLine(stringer_free_point(i, jm), stringer_free_point(i + 1, jm))
                geo.mesh.setTransfiniteCurve(line, 2)
                line
            end
        end

        function stringer_cross_arc(i, j)
            jm = mod(j, ntheta)
            return get!(curve_cache, (:strcross, i, jm)) do
                c = geo.addCircleArc(point_on_ring(i, jm, :skin), center_point(i),
                                     stringer_free_point(i, jm))
                geo.mesh.setTransfiniteCurve(c, 2)
                c
            end
        end

        frame_center_pt = Ref(0)
        function frame_free_point(j)
            jm = mod(j, ntheta)
            return get!(point_cache, (:frmfree, jm)) do
                th = theta(jm)
                geo.addPoint(xs[2] + h_circ, r * cos(th), r * sin(th), d)
            end
        end

        function frame_free_arc(j)
            jm = mod(j, ntheta)
            return get!(curve_cache, (:frmfree_arc, jm)) do
                if frame_center_pt[] == 0
                    frame_center_pt[] = geo.addPoint(xs[2] + h_circ, 0.0, 0.0, d)
                end
                c = geo.addCircleArc(frame_free_point(jm), frame_center_pt[],
                                     frame_free_point(jm + 1))
                geo.mesh.setTransfiniteCurve(c, 2)
                c
            end
        end

        function frame_link(j)
            jm = mod(j, ntheta)
            return get!(curve_cache, (:frmlink, jm)) do
                line = geo.addLine(point_on_ring(2, jm, :skin), frame_free_point(jm))
                geo.mesh.setTransfiniteCurve(line, 2)
                line
            end
        end

        function add_quad_surface(curves, corners)
            loop = geo.addCurveLoop(curves)
            surf = geo.addSurfaceFilling([loop])

            geo.mesh.setTransfiniteSurface(surf, "Left", corners)

            element_family === :Quad && geo.mesh.setRecombine(2, surf)

            return surf
        end

        skin_surfaces = Int[]
        axial_stiffeners = Int[]
        circumferential_frame = Int[]

        # ---------------------------------------------------------------------
        # Skin panels
        #
        # Two axial bands:
        #   x = 0.0 -> 0.2
        #   x = 0.2 -> 0.4
        # ---------------------------------------------------------------------

        for i in 1:2
            for j in 0:(ntheta - 1)
                c1 = axial_curve(i, j, :skin)
                c2 = ring_arc(i + 1, j, :skin)
                c3 = axial_curve(i, j + 1, :skin)
                c4 = ring_arc(i, j, :skin)

                corners = [
                    point_on_ring(i,     j,     :skin),
                    point_on_ring(i + 1, j,     :skin),
                    point_on_ring(i + 1, j + 1, :skin),
                    point_on_ring(i,     j + 1, :skin),
                ]

                push!(
                    skin_surfaces,
                    add_quad_surface([c1, c2, -c3, -c4], corners)
                )
            end
        end

        # ---------------------------------------------------------------------
        # Internal axial flat stiffeners
        #
        # They are radial flat shell surfaces at selected angular positions.
        # They run along x from BACK to FRONT, split at the middle station.
        #
        # For the default case:
        #   ntheta = 32
        #   axial_stiffener_count = 16
        #   stringers at j = 0, 2, 4, ..., 30.
        # ---------------------------------------------------------------------

        for i in 1:2
            for j in stringer_indices
                if stiffener_style === :flat
                    c1 = axial_curve(i, j, :skin)
                    c2 = stringer_cross_arc(i + 1, j)
                    c3 = stringer_free_axial(i, j)
                    c4 = stringer_cross_arc(i, j)

                    corners = [
                        point_on_ring(i,     j, :skin),
                        point_on_ring(i + 1, j, :skin),
                        stringer_free_point(i + 1, j),
                        stringer_free_point(i,     j),
                    ]
                else
                    c1 = axial_curve(i, j, :skin)
                    c2 = axial_radial_curve(i + 1, j)
                    c3 = axial_curve(i, j, :axial_tip)
                    c4 = axial_radial_curve(i, j)

                    corners = [
                        point_on_ring(i,     j, :skin),
                        point_on_ring(i + 1, j, :skin),
                        point_on_ring(i + 1, j, :axial_tip),
                        point_on_ring(i,     j, :axial_tip),
                    ]
                end

                push!(
                    axial_stiffeners,
                    add_quad_surface([c1, c2, -c3, -c4], corners)
                )
            end
        end

        # ---------------------------------------------------------------------
        # Internal circumferential flat stiffener
        #
        # One frame only, at the middle of the periodic cell:
        #   x = pitch / 2 = 0.2 m
        #
        # It is a radial annular shell surface from r to r - h_circ.
        # ---------------------------------------------------------------------

        middle_station = 2

        for j in 0:(ntheta - 1)
            if stiffener_style === :flat
                c1 = ring_arc(middle_station, j, :skin)
                c2 = frame_link(j + 1)
                c3 = frame_free_arc(j)
                c4 = frame_link(j)

                corners = [
                    point_on_ring(middle_station, j,     :skin),
                    point_on_ring(middle_station, j + 1, :skin),
                    frame_free_point(j + 1),
                    frame_free_point(j),
                ]
            else
                c1 = ring_arc(middle_station, j, :skin)
                c2 = circumferential_radial_curve(middle_station, j + 1)
                c3 = ring_arc(middle_station, j, :circumferential_tip)
                c4 = circumferential_radial_curve(middle_station, j)

                corners = [
                    point_on_ring(middle_station, j,     :skin),
                    point_on_ring(middle_station, j + 1, :skin),
                    point_on_ring(middle_station, j + 1, :circumferential_tip),
                    point_on_ring(middle_station, j,     :circumferential_tip),
                ]
            end

            push!(
                circumferential_frame,
                add_quad_surface([c1, c2, -c3, -c4], corners)
            )
        end

        # ---------------------------------------------------------------------
        # BACK / FRONT interface curves for WFE
        #
        # The interface contains:
        #   - full skin circular boundary
        #   - radial edges of the axial stringers
        #
        # The middle circumferential frame is internal to the cell and is not
        # part of BACK / FRONT.
        # ---------------------------------------------------------------------

        back_station = 1
        front_station = 3

        stringer_edge(i, j) = stiffener_style === :flat ?
                              stringer_cross_arc(i, j) : axial_radial_curve(i, j)

        back_curves = vcat(
            [ring_arc(back_station, j, :skin) for j in 0:(ntheta - 1)],
            [stringer_edge(back_station, j) for j in stringer_indices]
        )

        front_curves = vcat(
            [ring_arc(front_station, j, :skin) for j in 0:(ntheta - 1)],
            [stringer_edge(front_station, j) for j in stringer_indices]
        )

        geo.synchronize()

        # ---------------------------------------------------------------------
        # Physical groups
        # ---------------------------------------------------------------------

        gmsh.model.addPhysicalGroup(2, skin_surfaces, 300)
        gmsh.model.setPhysicalName(2, 300, "SKIN")

        gmsh.model.addPhysicalGroup(2, axial_stiffeners, 310)
        gmsh.model.setPhysicalName(2, 310, "AXIAL_FLAT_STIFFENERS")

        gmsh.model.addPhysicalGroup(2, circumferential_frame, 311)
        gmsh.model.setPhysicalName(2, 311, "CIRCUMFERENTIAL_FLAT_STIFFENER_CENTER")

        gmsh.model.addPhysicalGroup(1, back_curves, 401)
        gmsh.model.setPhysicalName(1, 401, "BACK")

        gmsh.model.addPhysicalGroup(1, front_curves, 402)
        gmsh.model.setPhysicalName(1, 402, "FRONT")

        # Periodicity between FRONT and BACK:
        # x_FRONT = x_BACK + pitch.
        transform = [
            1.0, 0.0, 0.0, d,
            0.0, 1.0, 0.0, 0.0,
            0.0, 0.0, 1.0, 0.0,
            0.0, 0.0, 0.0, 1.0,
        ]

        gmsh.model.mesh.setPeriodic(1, front_curves, back_curves, transform)

        # ---------------------------------------------------------------------
        # Mesh
        # ---------------------------------------------------------------------

        gmsh.option.setNumber("Mesh.ElementOrder", element_order_int)

        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(element_order_int)
        gmsh.model.mesh.removeDuplicateNodes()

        write_mesh && gmsh.write(filename)

        nodes = article_extract_nodes_3d()
        elements = article_extract_surface_elements(element_type, element_order_int)
        physical_nodes = article_physical_node_groups()

        nodes, elements, physical_nodes =
            article_compact_surface_mesh(nodes, elements, physical_nodes)

        ind_BACK, ind_FRONT, ind_I =
            article_wfem_cylindrical_interface_sets(nodes, physical_nodes)

        geometry = (
            radius = r,
            diameter = 2.0 * r,
            pitch = d,
            cell_stations_x = xs,
            circumferential_pitch_deg = 360.0 / ntheta,

            skin_thickness = Float64(shell_thickness),

            axial_stiffener_count = n_stringers,
            axial_stiffener_indices = Tuple(stringer_indices),
            axial_stiffener_angles_deg = Tuple(360.0 .* stringer_indices ./ ntheta),
            axial_stiffener_thickness = Float64(axial_stiffener_thickness),
            axial_stiffener_height = h_axial,
            axial_stiffener_tip_radius = r - h_axial,

            circumferential_stiffener_x = 0.5 * d,
            circumferential_stiffener_thickness = Float64(circumferential_stiffener_thickness),
            circumferential_stiffener_height = h_circ,
            circumferential_stiffener_tip_radius = r - h_circ,

            circumferential_divisions = ntheta,
            stiffener_style = stiffener_style,
            stiffeners_are_internal = true,
            has_skin = true,
            has_axial_flat_stiffeners = true,
            has_center_circumferential_flat_stiffener = true,
        )

        show_gui && gmsh.fltk.run()

        return (
            nodes = nodes,
            elements = elements,
            ind_BACK = ind_BACK,
            ind_FRONT = ind_FRONT,
            ind_I = ind_I,
            physical_nodes = physical_nodes,
            geometry = geometry,
            element_type = element_type,
        )

    finally
        gmsh.finalize()
    end
end


"""
    article_aircraft_fuselage_gmsh(filename="article_aircraft_fuselage.msh"; kwargs...)

Generate the 3D aircraft fuselage shell benchmark from Silva, Mencik and
Arruda using Gmsh.

Corrected structural interpretation:

- P3: rounded nose skin only, without stiffeners
- P1: stiffened cylindrical shell
- P4: short stiffened cylindrical shell with rounded door openings
- P2: stiffened cylindrical shell

For the cylindrical parts:
- axial flat stiffeners are internal
- circumferential flat stiffeners are internal
- axial stiffeners are distributed around the circumference
- one circumferential stiffener is placed at the center of each 0.4 m cell

Default dimensions:
- radius = 2 m
- pitch = 0.4 m
- skin thickness = 0.001 m
- axial stiffener thickness = 0.002 m
- axial stiffener height = 0.035 m
- circumferential stiffener thickness = 0.005 m
- circumferential stiffener height = 0.035 m

Door openings are parametric approximations because the paper figure does
not give all door dimensions explicitly. The rounded door is defined on the
unwrapped cylindrical surface using axial coordinate x and circumferential
arc coordinate s = r * theta.
"""
function article_aircraft_fuselage_gmsh(
    filename::AbstractString = "article_aircraft_fuselage.msh";
    radius::Real = 2.0,
    head_length::Real = 4.0,
    pitch::Real = 0.4,
    p1_substructures::Integer = 30,
    p4_substructures::Integer = 4,
    p2_substructures::Integer = 10,
    head_substructures::Integer = 10,
    circumferential_divisions::Integer = 32,
    axial_stiffener_count::Integer = 16,
    axial_stiffener_height::Real = 0.035,
    circumferential_stiffener_height::Real = 0.035,
    shell_thickness::Real = 0.001,
    circumferential_stiffener_thickness::Real = 0.005,
    axial_stiffener_thickness::Real = 0.002,
    doors::Bool = true,
    door_length::Real = 1.2,
    door_angle_width_deg::Real = 67.5,
    door_centers_deg = (90.0, 270.0),
    door_corner_radius::Real = 0.18,
    head_cap_fraction::Real = 0.30,
    element_order::Integer = 1,
    element_family::Symbol = :Quad,
    write_mesh::Bool = true,
    show_gui::Bool = false)

    r = Float64(radius)
    L_head = Float64(head_length)
    pitch_f = Float64(pitch)

    h_axial = Float64(axial_stiffener_height)
    h_circ = Float64(circumferential_stiffener_height)

    r > 0.0 || error("radius must be positive.")
    L_head > 0.0 || error("head_length must be positive.")
    pitch_f > 0.0 || error("pitch must be positive.")
    h_axial > 0.0 || error("axial_stiffener_height must be positive.")
    h_circ > 0.0 || error("circumferential_stiffener_height must be positive.")
    h_axial < r || error("axial_stiffener_height must be smaller than radius.")
    h_circ < r || error("circumferential_stiffener_height must be smaller than radius.")

    ntheta = Int(circumferential_divisions)
    ntheta >= 8 || error("circumferential_divisions must be at least 8.")
    ntheta % 4 == 0 || error("circumferential_divisions must be divisible by 4.")

    n_head = Int(head_substructures)
    n_p1 = Int(p1_substructures)
    n_p4 = Int(p4_substructures)
    n_p2 = Int(p2_substructures)

    all(>(0), (n_head, n_p1, n_p4, n_p2)) ||
        error("All axial subdivision counts must be positive.")

    n_stringers = Int(axial_stiffener_count)
    n_stringers > 0 || error("axial_stiffener_count must be positive.")
    n_stringers <= ntheta || error("axial_stiffener_count must be <= circumferential_divisions.")

    stringer_indices = sort(unique([
        mod(round(Int, k * ntheta / n_stringers), ntheta)
        for k in 0:(n_stringers - 1)
    ]))

    length(stringer_indices) == n_stringers ||
        error("axial_stiffener_count creates duplicate angular positions. Choose another value.")

    element_order_int = Int(element_order)
    element_type = article_gmsh_element_symbol(element_family, element_order_int)

    haskey(ARTICLE_GMSH_ELEM_CODE_2D, element_type) ||
        error("Unsupported shell element type $element_type.")

    # -------------------------------------------------------------------------
    # Dimensions globales
    # -------------------------------------------------------------------------

    p1_length = n_p1 * pitch_f
    p4_length = n_p4 * pitch_f
    p2_length = n_p2 * pitch_f

    x_head_end = L_head
    x_p1_end = x_head_end + p1_length
    x_p4_end = x_p1_end + p4_length
    x_total = x_p4_end + p2_length

    total_cylinder_cells = n_p1 + n_p4 + n_p2
    half_pitch = 0.5 * pitch_f

    Float64(door_length) < p4_length ||
        error("door_length must be smaller than P4 length.")

    door_centers = [deg2rad(Float64(v)) for v in door_centers_deg]
    door_half_angle = deg2rad(Float64(door_angle_width_deg)) / 2.0
    door_half_arc = r * door_half_angle

    door_x0 = x_p1_end + (p4_length - Float64(door_length)) / 2.0
    door_x1 = x_p1_end + (p4_length + Float64(door_length)) / 2.0
    door_xc = 0.5 * (door_x0 + door_x1)
    door_half_length = 0.5 * Float64(door_length)

    door_rc_raw = Float64(door_corner_radius)
    door_rc_raw >= 0.0 || error("door_corner_radius must be non-negative.")
    door_rc = min(door_rc_raw, 0.95 * door_half_length, 0.95 * door_half_arc)

    door_tol = 1e-10

    function is_in_rounded_door(x, theta)
        doors || return false

        dx = abs(Float64(x) - door_xc)
        dx >= door_half_length - door_tol && return false

        for center in door_centers
            ds = abs(r * article_wrapped_angle_distance(theta, center))
            ds >= door_half_arc - door_tol && continue

            if door_rc <= door_tol
                return true
            end

            qx = max(dx - (door_half_length - door_rc), 0.0)
            qs = max(ds - (door_half_arc - door_rc), 0.0)

            qx^2 + qs^2 < door_rc^2 && return true
        end

        return false
    end

    function part_for_panel(xmid)
        if xmid < x_p1_end - 1e-10
            return :P1
        elseif xmid < x_p4_end - 1e-10
            return :P4
        else
            return :P2
        end
    end

    # -------------------------------------------------------------------------
    # Profil P3 (tête parabolique)
    #
    # Nom conservé pour éviter de casser les appels existants.
    #
    # Méridien parabolique :
    #   x = L_head * (rho / r)^2
    #
    # Dans le plan méridien (x, rho), cela donne une parabole rho = r*sqrt(x/L),
    # i.e. un paraboloïde de révolution : pointe lisse en x = 0 (rho = 0),
    # interface P3/P1 en x = L_head (rho = r). Il n'y a pas de pointe anguleuse.
    # -------------------------------------------------------------------------

    function bezier_profile(rho, L, R)
        x = L * (rho / R)^2
        rr = rho

        return x, rr
    end

    # -------------------------------------------------------------------------
    # Profil méridien de la tête : parabole de la Fig. 9,
    #   x = L_head * (rho / r)^2   (vérifiée identique au profil digitalisé).
    #
    # Aucune dépendance externe : pour un profil différent, il suffit de modifier
    # cette unique fonction (p.ex. renvoyer L_head * f(rho / r) pour un f donné).
    # -------------------------------------------------------------------------

    head_meridian_x(ρ) = bezier_profile(ρ, L_head, r)[1]

    # -------------------------------------------------------------------------
    # Découpage radial de la tête.
    #
    # Un maillage purement polaire fait converger les méridiens vers l'apex :
    # les éléments deviennent minuscules et distordus à la pointe (amas dense).
    # On réserve donc un disque central, de rayon R_cap = head_cap_fraction * r,
    # maillé par un petit O-grid tout-quadrangles (pointe propre, pas de pôle),
    # et on ne met les anneaux concentriques (parallèles + méridiens, look Fig. 9)
    # qu'à l'extérieur, là où les éléments restent raisonnables.
    # -------------------------------------------------------------------------

    (0.0 < Float64(head_cap_fraction) < 0.9) ||
        error("head_cap_fraction must be in (0, 0.9).")

    head_cap_radius_outer = Float64(head_cap_fraction) * r     # R_cap (disque du capot)
    head_cap_radial = clamp(round(Int, Float64(head_cap_fraction) * n_head),
                            1, max(1, n_head - 1))             # divisions radiales du capot
    head_latlong_bands = max(1, n_head - head_cap_radial)      # nb d'anneaux concentriques
    head_core_radius = 0.42 * head_cap_radius_outer            # carré central de l'O-grid

    # Rayons des anneaux concentriques, de la base (rho = r) vers R_cap,
    # répartis à abscisse curviligne ~constante le long du méridien.
    # p3_ring_radii[1] = r ; p3_ring_radii[end] = R_cap.
    p3_ring_radii = let
        nsamp = 600
        ρs = collect(range(0.0, r, length = nsamp))
        s = zeros(Float64, nsamp)
        for k in 2:nsamp
            dρ = ρs[k] - ρs[k - 1]
            dx = head_meridian_x(ρs[k]) - head_meridian_x(ρs[k - 1])
            s[k] = s[k - 1] + sqrt(dx^2 + dρ^2)
        end

        s_at(ρtarget) = begin
            j = searchsortedlast(ρs, clamp(ρtarget, 0.0, r))
            if j < 1
                s[1]
            elseif j >= nsamp
                s[nsamp]
            else
                α = ρs[j + 1] > ρs[j] ? (ρtarget - ρs[j]) / (ρs[j + 1] - ρs[j]) : 0.0
                s[j] + α * (s[j + 1] - s[j])
            end
        end

        s_base = s[end]
        s_cap = s_at(head_cap_radius_outer)

        targets = range(s_base, s_cap, length = head_latlong_bands + 1)
        out = Vector{Float64}(undef, head_latlong_bands + 1)
        for (m, t) in enumerate(targets)
            j = searchsortedlast(s, t)
            if j < 1
                out[m] = ρs[1]
            elseif j >= nsamp
                out[m] = ρs[nsamp]
            else
                α = s[j + 1] > s[j] ? (t - s[j]) / (s[j + 1] - s[j]) : 0.0
                out[m] = ρs[j] + α * (ρs[j + 1] - ρs[j])
            end
        end
        out[1] = r
        out[end] = head_cap_radius_outer
        out
    end

    # -------------------------------------------------------------------------
    # Stations cylindriques uniquement
    #
    # P3 est construit à part comme une tête parabolique.
    # La première station du tableau correspond à l'interface P3/P1.
    # -------------------------------------------------------------------------

    xs = Float64[x_head_end]
    radii = Float64[r]

    for k in 1:(2 * total_cylinder_cells)
        push!(xs, x_head_end + k * half_pitch)
        push!(radii, r)
    end

    first_cylinder_station = 1
    last_station = length(xs)

    frame_station_indices = [
        first_cylinder_station + (2 * m - 1)
        for m in 1:total_cylinder_cells
    ]

    gmsh.initialize()
    gmsh.clear()

    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("article_aircraft_fuselage")

    geo = gmsh.model.geo

    point_cache = Dict{Any, Int}()
    curve_cache = Dict{Any, Int}()
    center_cache = Dict{Int, Int}()

    theta(j) = 2.0 * pi * mod(j, ntheta) / ntheta

    function center_point(i)
        return get!(center_cache, i) do
            geo.addPoint(xs[i], 0.0, 0.0, pitch_f)
        end
    end

    function radius_for_level(i, level)
        if level === :skin
            return radii[i]
        elseif level === :axial_tip
            return r - h_axial
        elseif level === :circumferential_tip
            return r - h_circ
        else
            error("Unknown radial level: $level.")
        end
    end

    function point_on_ring(i, j, level)
        jm = mod(j, ntheta)
        key = (i, jm, level)

        return get!(point_cache, key) do
            rr = radius_for_level(i, level)
            th = theta(jm)

            geo.addPoint(
                xs[i],
                rr * cos(th),
                rr * sin(th),
                pitch_f
            )
        end
    end

    function ring_arc(i, j, level)
        jm = mod(j, ntheta)
        key = (:ring, i, jm, level)

        return get!(curve_cache, key) do
            p0 = point_on_ring(i, jm, level)
            p1 = point_on_ring(i, jm + 1, level)
            c = center_point(i)

            line = geo.addCircleArc(p0, c, p1)
            geo.mesh.setTransfiniteCurve(line, 2)

            line
        end
    end

    function axial_curve(i, j, level)
        jm = mod(j, ntheta)
        key = (:axial, i, jm, level)

        return get!(curve_cache, key) do
            p0 = point_on_ring(i, jm, level)
            p1 = point_on_ring(i + 1, jm, level)

            line = geo.addLine(p0, p1)
            geo.mesh.setTransfiniteCurve(line, 2)

            line
        end
    end

    function axial_radial_curve(i, j)
        jm = mod(j, ntheta)
        key = (:axial_radial, i, jm)

        return get!(curve_cache, key) do
            p0 = point_on_ring(i, jm, :skin)
            p1 = point_on_ring(i, jm, :axial_tip)

            line = geo.addLine(p0, p1)
            geo.mesh.setTransfiniteCurve(line, 2)

            line
        end
    end

    function circumferential_radial_curve(i, j)
        jm = mod(j, ntheta)
        key = (:circumferential_radial, i, jm)

        return get!(curve_cache, key) do
            p0 = point_on_ring(i, jm, :skin)
            p1 = point_on_ring(i, jm, :circumferential_tip)

            line = geo.addLine(p0, p1)
            geo.mesh.setTransfiniteCurve(line, 2)

            line
        end
    end

    function add_quad_surface(curves, corners)
        loop = geo.addCurveLoop(curves)
        surf = geo.addSurfaceFilling([loop])

        geo.mesh.setTransfiniteSurface(surf, "Left", corners)

        element_family === :Quad && geo.mesh.setRecombine(2, surf)

        return surf
    end

    # -------------------------------------------------------------------------
    # P3 : tête, maillage POLAIRE (méridiens + parallèles) comme la Fig. 9.
    #
    #   - de r à R_cap : anneaux circonférentiels concentriques + méridiens
    #     (look Fig. 9), tout-quadrangles ;
    #   - disque central de rayon R_cap : petit O-grid tout-quadrangles qui
    #     referme proprement la pointe, SANS pôle ni triangle ni élément
    #     dégénéré (c'est le dimensionnement de ce capot qui évite l'amas dense
    #     d'éléments minuscules à l'apex).
    #
    # Tous les noeuds de la tête sont ensuite projetés exactement sur le profil
    # head_meridian_x(rho) (étape de projection, section maillage) : la surface
    # suit donc rigoureusement le profil (parabole par défaut, ou table fournie).
    # -------------------------------------------------------------------------

    function add_p3_parabolic_head()
        p3_surfaces = Int[]

        nq = div(ntheta, 4)
        meridian_x = head_meridian_x

        ρ_ring = p3_ring_radii            # [r, ..., R_cap]
        n_lat = head_latlong_bands        # nombre de bandes (anneaux) concentriques
        cap_ring = n_lat + 1              # index (1-based) de l'anneau interne (R_cap)
        cap_radial = head_cap_radial      # divisions radiales des pétales du capot
        rcc = head_core_radius            # rayon du carré central de l'O-grid

        p3_pt = Dict{Any, Int}()
        p3_curve = Dict{Any, Int}()
        p3_center = Dict{Int, Int}()

        function head_center(m)
            m == 1 && return center_point(1)
            return get!(p3_center, m) do
                geo.addPoint(meridian_x(ρ_ring[m]), 0.0, 0.0, pitch_f)
            end
        end

        # Point de l'anneau circonférentiel m (m = 1 -> base, m = cap_ring -> R_cap).
        function hp(m, j)
            jm = mod(j, ntheta)
            m == 1 && return point_on_ring(1, jm, :skin)
            return get!(p3_pt, (:hp, m, jm)) do
                th = 2.0 * pi * jm / ntheta
                rr = ρ_ring[m]
                geo.addPoint(meridian_x(rr), rr * cos(th), rr * sin(th), pitch_f)
            end
        end

        # Arc (parallèle) de l'anneau m, segment j.
        function harc(m, j)
            jm = mod(j, ntheta)
            m == 1 && return ring_arc(1, jm, :skin)
            return get!(p3_curve, (:harc, m, jm)) do
                c = geo.addCircleArc(hp(m, jm), head_center(m), hp(m, jm + 1))
                geo.mesh.setTransfiniteCurve(c, 2)
                c
            end
        end

        # Méridien de l'anneau m vers l'anneau m + 1, à l'angle j.
        function hmer(m, j)
            jm = mod(j, ntheta)
            return get!(p3_curve, (:hmer, m, jm)) do
                c = geo.addLine(hp(m, jm), hp(m + 1, jm))
                geo.mesh.setTransfiniteCurve(c, 2)
                c
            end
        end

        # ---------------------------------------------------------------------
        # Bandes polaires (anneaux concentriques + méridiens), de r à R_cap.
        # Tout-quadrangles.
        # ---------------------------------------------------------------------
        for m in 1:n_lat
            for j in 0:(ntheta - 1)
                c1 = hmer(m, j)
                c2 = harc(m + 1, j)
                c3 = hmer(m, j + 1)
                c4 = harc(m, j)

                loop = geo.addCurveLoop([c1, c2, -c3, -c4])
                surf = geo.addSurfaceFilling([loop])

                geo.mesh.setTransfiniteSurface(surf, "Left", [
                    hp(m,     j),
                    hp(m + 1, j),
                    hp(m + 1, j + 1),
                    hp(m,     j + 1),
                ])
                element_family === :Quad && geo.mesh.setRecombine(2, surf)

                push!(p3_surfaces, surf)
            end
        end

        # ---------------------------------------------------------------------
        # Capot d'apex : O-grid (butterfly) tout-quadrangles refermant le disque
        # central de rayon R_cap sur la pointe. Aucun pôle, aucun triangle,
        # éléments réguliers. Après projection, le centre tombe sur l'apex.
        # ---------------------------------------------------------------------
        function cv(k)
            kk = mod(k, 4)
            return get!(p3_pt, (:cv, kk)) do
                th = kk * pi / 2.0
                geo.addPoint(meridian_x(rcc), rcc * cos(th), rcc * sin(th), pitch_f)
            end
        end

        function cside(k)
            kk = mod(k, 4)
            return get!(p3_curve, (:cside, kk)) do
                k1 = mod(kk + 1, 4)
                th0 = kk * pi / 2.0
                th1 = k1 * pi / 2.0

                y0 = rcc * cos(th0); z0 = rcc * sin(th0)
                y1 = rcc * cos(th1); z1 = rcc * sin(th1)

                pts = Int[]
                for (i, a) in enumerate(range(0.0, 1.0, length = nq + 1))
                    if i == 1
                        push!(pts, cv(kk))
                    elseif i == nq + 1
                        push!(pts, cv(k1))
                    else
                        y = (1.0 - a) * y0 + a * y1
                        z = (1.0 - a) * z0 + a * z1
                        ρ = sqrt(y^2 + z^2)
                        push!(pts, geo.addPoint(meridian_x(ρ), y, z, pitch_f))
                    end
                end

                c = geo.addSpline(pts)
                geo.mesh.setTransfiniteCurve(c, nq + 1)
                c
            end
        end

        function cradial(k)
            kk = mod(k, 4)
            return get!(p3_curve, (:cradial, kk)) do
                c = geo.addLine(cv(kk), hp(cap_ring, kk * nq))
                geo.mesh.setTransfiniteCurve(c, cap_radial + 1)
                c
            end
        end

        function caparc(k)
            kk = mod(k, 4)
            return get!(p3_curve, (:caparc, kk)) do
                c = geo.addCircleArc(
                    hp(cap_ring, kk * nq),
                    head_center(cap_ring),
                    hp(cap_ring, (kk + 1) * nq),
                )
                geo.mesh.setTransfiniteCurve(c, nq + 1)
                c
            end
        end

        core_loop = geo.addCurveLoop([
            cside(0), cside(1), cside(2), cside(3),
        ])
        core_surf = geo.addSurfaceFilling([core_loop])
        geo.mesh.setTransfiniteSurface(core_surf, "Left", [
            cv(0), cv(1), cv(2), cv(3),
        ])
        element_family === :Quad && geo.mesh.setRecombine(2, core_surf)
        push!(p3_surfaces, core_surf)

        for k in 0:3
            loop = geo.addCurveLoop([cradial(k), caparc(k), -cradial(k + 1), -cside(k)])
            surf = geo.addSurfaceFilling([loop])

            geo.mesh.setTransfiniteSurface(surf, "Left", [
                cv(k),
                hp(cap_ring, k * nq),
                hp(cap_ring, (k + 1) * nq),
                cv(k + 1),
            ])
            element_family === :Quad && geo.mesh.setRecombine(2, surf)

            push!(p3_surfaces, surf)
        end

        return p3_surfaces
    end

    skin_surfaces = Dict(
        :P1 => Int[],
        :P2 => Int[],
        :P3 => Int[],
        :P4 => Int[],
    )

    axial_stiffeners = Dict(
        :P1 => Int[],
        :P2 => Int[],
        :P4 => Int[],
    )

    circumferential_frames = Dict(
        :P1 => Int[],
        :P2 => Int[],
        :P4 => Int[],
    )

    append!(skin_surfaces[:P3], add_p3_parabolic_head())

    # -------------------------------------------------------------------------
    # Peau cylindrique P1, P4, P2
    # -------------------------------------------------------------------------

    for i in 1:(last_station - 1)
        xmid = 0.5 * (xs[i] + xs[i + 1])
        part = part_for_panel(xmid)

        for j in 0:(ntheta - 1)
            thmid = 2.0 * pi * (j + 0.5) / ntheta

            part === :P4 && is_in_rounded_door(xmid, thmid) && continue

            c1 = axial_curve(i, j, :skin)
            c2 = ring_arc(i + 1, j, :skin)
            c3 = axial_curve(i, j + 1, :skin)
            c4 = ring_arc(i, j, :skin)

            corners = [
                point_on_ring(i,     j,     :skin),
                point_on_ring(i + 1, j,     :skin),
                point_on_ring(i + 1, j + 1, :skin),
                point_on_ring(i,     j + 1, :skin),
            ]

            push!(
                skin_surfaces[part],
                add_quad_surface([c1, c2, -c3, -c4], corners)
            )
        end
    end

    # -------------------------------------------------------------------------
    # Raidisseurs axiaux internes
    # -------------------------------------------------------------------------

    for i in first_cylinder_station:(last_station - 1)
        xmid = 0.5 * (xs[i] + xs[i + 1])
        part = part_for_panel(xmid)

        for j in stringer_indices
            th = theta(j)

            part === :P4 && is_in_rounded_door(xmid, th) && continue

            c1 = axial_curve(i, j, :skin)
            c2 = axial_radial_curve(i + 1, j)
            c3 = axial_curve(i, j, :axial_tip)
            c4 = axial_radial_curve(i, j)

            corners = [
                point_on_ring(i,     j, :skin),
                point_on_ring(i + 1, j, :skin),
                point_on_ring(i + 1, j, :axial_tip),
                point_on_ring(i,     j, :axial_tip),
            ]

            push!(
                axial_stiffeners[part],
                add_quad_surface([c1, c2, -c3, -c4], corners)
            )
        end
    end

    # -------------------------------------------------------------------------
    # Raidisseurs circonférentiels internes
    # -------------------------------------------------------------------------

    for station in frame_station_indices
        x = xs[station]
        part = part_for_panel(x)

        for j in 0:(ntheta - 1)
            thmid = 2.0 * pi * (j + 0.5) / ntheta

            part === :P4 && is_in_rounded_door(x, thmid) && continue

            c1 = ring_arc(station, j, :skin)
            c2 = circumferential_radial_curve(station, j + 1)
            c3 = ring_arc(station, j, :circumferential_tip)
            c4 = circumferential_radial_curve(station, j)

            corners = [
                point_on_ring(station, j,     :skin),
                point_on_ring(station, j + 1, :skin),
                point_on_ring(station, j + 1, :circumferential_tip),
                point_on_ring(station, j,     :circumferential_tip),
            ]

            push!(
                circumferential_frames[part],
                add_quad_surface([c1, c2, -c3, -c4], corners)
            )
        end
    end

    geo.synchronize()

    # -------------------------------------------------------------------------
    # Groupes physiques
    # -------------------------------------------------------------------------

    used_phys_tags = Set{Int}()

    function add_physical_group_safe(dim, entities, preferred_tag, name)
        isempty(entities) && return nothing

        tag = Int(preferred_tag)

        if tag in used_phys_tags
            tag = 1000
            while tag in used_phys_tags
                tag += 1
            end
        end

        gmsh.model.addPhysicalGroup(dim, entities, tag)
        gmsh.model.setPhysicalName(dim, tag, name)
        push!(used_phys_tags, tag)

        return tag
    end

    function next_physical_tag()
        tag = 1000

        while tag in used_phys_tags
            tag += 1
        end

        push!(used_phys_tags, tag)

        return tag
    end

    all_skin = reduce(vcat, values(skin_surfaces); init = Int[])
    all_axial_stiffeners = reduce(vcat, values(axial_stiffeners); init = Int[])
    all_circumferential_frames = reduce(vcat, values(circumferential_frames); init = Int[])

    add_physical_group_safe(2, all_skin, 300, "SKIN_ALL")
    add_physical_group_safe(2, all_axial_stiffeners, 310, "AXIAL_FLAT_STIFFENERS")
    add_physical_group_safe(2, all_circumferential_frames, 311, "CIRCUMFERENTIAL_FLAT_STIFFENERS")

    for part in (:P3, :P1, :P4, :P2)
        surfaces = skin_surfaces[part]
        isempty(surfaces) && continue

        tag = next_physical_tag()

        gmsh.model.addPhysicalGroup(2, surfaces, tag)

        name = part === :P3 ? "P3_PARABOLIC_HEAD_SKIN" :
            part === :P1 ? "P1_LONG_CYLINDER_SKIN" :
            part === :P4 ? "P4_DOOR_CYLINDER_SKIN" :
                            "P2_SHORT_CYLINDER_SKIN"

        gmsh.model.setPhysicalName(2, tag, name)
    end

    for part in (:P1, :P4, :P2)
        surfaces = axial_stiffeners[part]
        isempty(surfaces) && continue

        tag = next_physical_tag()

        gmsh.model.addPhysicalGroup(2, surfaces, tag)
        gmsh.model.setPhysicalName(2, tag, "$(String(part))_AXIAL_FLAT_STIFFENERS")
    end

    for part in (:P1, :P4, :P2)
        surfaces = circumferential_frames[part]
        isempty(surfaces) && continue

        tag = next_physical_tag()

        gmsh.model.addPhysicalGroup(2, surfaces, tag)
        gmsh.model.setPhysicalName(2, tag, "$(String(part))_CIRCUMFERENTIAL_FLAT_STIFFENERS")
    end

    function add_interface_group(station, tag, name)
        curves = vcat(
            [ring_arc(station, j, :skin) for j in 0:(ntheta - 1)],
            [axial_radial_curve(station, j) for j in stringer_indices]
        )

        add_physical_group_safe(1, curves, tag, name)
    end

    interface_p3_p1 = first_cylinder_station
    interface_p1_p4 = first_cylinder_station + 2 * n_p1
    interface_p4_p2 = first_cylinder_station + 2 * (n_p1 + n_p4)
    loaded_right_end = last_station

    add_interface_group(interface_p3_p1, 401, "INTERFACE_P3_P1")
    add_interface_group(interface_p1_p4, 402, "INTERFACE_P1_P4")
    add_interface_group(interface_p4_p2, 403, "INTERFACE_P4_P2")
    add_interface_group(loaded_right_end, 404, "LOADED_RIGHT_END")

    # -------------------------------------------------------------------------
    # Maillage
    # -------------------------------------------------------------------------

    gmsh.option.setNumber("Mesh.ElementOrder", element_order_int)

    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(element_order_int)

    # -------------------------------------------------------------------------
    # Projection exacte de la tête P3 sur le paraboloïde x = L_head * (rho/r)^2.
    #
    # Le maillage transfini est construit sur une surface géométrique seulement
    # approchée (interpolation de Coons à l'intérieur des blocs). On recale donc
    # chaque noeud de P3 sur le paraboloïde exact, en conservant (y, z) et en
    # recalculant x. Les noeuds du cercle de base (rho = r) restent en
    # x = x_head_end et coïncident avec ceux de P1 : la jonction P3/P1 est donc
    # préservée et le reste du fuselage n'est pas modifié.
    # -------------------------------------------------------------------------

    for s in skin_surfaces[:P3]
        node_tags, node_coords, _ = gmsh.model.mesh.getNodes(2, s, true, false)

        for a in eachindex(node_tags)
            y = node_coords[3 * (a - 1) + 2]
            z = node_coords[3 * (a - 1) + 3]
            ρ = sqrt(y^2 + z^2)
            x_new = head_meridian_x(ρ)

            gmsh.model.mesh.setNode(node_tags[a], [x_new, y, z], Float64[])
        end
    end

    gmsh.model.mesh.removeDuplicateNodes()

    write_mesh && gmsh.write(filename)

    nodes = article_extract_nodes_3d()
    elements = article_extract_surface_elements(element_type, element_order_int)
    physical_nodes = article_physical_node_groups()

    nodes, elements, physical_nodes =
        article_compact_surface_mesh(nodes, elements, physical_nodes)

    geometry = (
        radius = r,
        diameter = 2.0 * r,
        head_length = L_head,
        p1_length = p1_length,
        p4_length = p4_length,
        p2_length = p2_length,
        total_length = x_total,
        pitch = pitch_f,
        half_pitch = half_pitch,
        cell_stations_x = Tuple(xs),
        circumferential_pitch_deg = 360.0 / ntheta,

        skin_thickness = Float64(shell_thickness),

        axial_stiffener_count = n_stringers,
        axial_stiffener_indices = Tuple(stringer_indices),
        axial_stiffener_angles_deg = Tuple(360.0 .* stringer_indices ./ ntheta),
        axial_stiffener_thickness = Float64(axial_stiffener_thickness),
        axial_stiffener_height = h_axial,
        axial_stiffener_tip_radius = r - h_axial,

        circumferential_frame_station_indices = Tuple(frame_station_indices),
        circumferential_frame_x_positions = Tuple(xs[i] for i in frame_station_indices),
        circumferential_stiffener_thickness = Float64(circumferential_stiffener_thickness),
        circumferential_stiffener_height = h_circ,
        circumferential_stiffener_tip_radius = r - h_circ,

        stiffeners_are_internal = true,
        p3_has_stiffeners = false,
        p1_has_stiffeners = true,
        p4_has_stiffeners = true,
        p2_has_stiffeners = true,

        doors = doors,
        door_x_interval = (door_x0, door_x1),
        door_length = Float64(door_length),
        door_angle_width_deg = Float64(door_angle_width_deg),
        door_centers_deg = Tuple(Float64.(collect(door_centers_deg))),
        door_corner_radius = door_rc,

        p1_substructures = n_p1,
        p4_substructures = n_p4,
        p2_substructures = n_p2,
        head_substructures = n_head,
        circumferential_divisions = ntheta,

        p3_profile = :parabolic_head,
        p3_profile_equation = "x = L * (rho / R)^2",
        p3_is_pointed = false,
        p3_core_radius = head_core_radius,
        p3_cap_radius = head_cap_radius_outer,
        p3_cap_fraction = Float64(head_cap_fraction),
        p3_latlong_bands = head_latlong_bands,
        p3_cap_radial_divisions = head_cap_radial,

        interface_station_indices = (
            P3_P1 = interface_p3_p1,
            P1_P4 = interface_p1_p4,
            P4_P2 = interface_p4_p2,
            LOADED_RIGHT_END = loaded_right_end,
        ),
    )

    show_gui && gmsh.fltk.run()

    result = (
        nodes = nodes,
        elements = elements,
        physical_nodes = physical_nodes,
        geometry = geometry,
        element_type = element_type,
    );

    gmsh.finalize()

    return result
end






if abspath(PROGRAM_FILE) == @__FILE__
    article_aircraft_fuselage_gmsh(; show_gui = true)
end
# door_angle_width_deg = 56.25  # 5 rectangles en hauteur
# door_angle_width_deg = 67.5   # 6 rectangles en hauteur
# door_angle_width_deg = 78.75  # 7 rectangles en hauteur
