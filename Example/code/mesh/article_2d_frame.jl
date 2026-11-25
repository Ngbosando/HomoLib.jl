include(joinpath(@__DIR__, "wfe_article_gmsh_helpers.jl"))

"""
    frame_substructure(filename="article_2d_frame_substructure.msh"; kwargs...)

Generate the straight periodic WFE substructure of the 2D frame benchmark.

The default cell is the article cell: length `Delta = 0.01 m`, width `0.2 m`,
with one element along the propagation direction and 20 elements across the
width. The returned `ind_BACK`, `ind_FRONT` and `ind_I` sets can be used to
build a WFE cell; with the default mesh `ind_I` is empty, matching the paper.
"""
function frame_substructure(filename::AbstractString = "article_2d_frame_substructure.msh";
                                            delta::Real = 0.01,
                                            width::Real = 0.2,
                                            n_width::Integer = 20,
                                            n_length::Integer = 1,
                                            element_order::Integer = 1,
                                            element_family::Symbol = :Quad,
                                            write_mesh::Bool = false,
                                            show_gui::Bool = false)
    delta_f = Float64(delta)
    width_f = Float64(width)
    delta_f > 0.0 || error("delta must be positive.")
    width_f > 0.0 || error("width must be positive.")

    nx = Int(n_length)
    ny = Int(n_width)
    nx > 0 || error("n_length must be positive.")
    ny > 0 || error("n_width must be positive.")

    element_order_int = Int(element_order)
    element_type = article_gmsh_element_symbol(element_family, element_order_int)
    face_element_type = article_gmsh_line_element_symbol(element_order_int)
    haskey(ARTICLE_GMSH_ELEM_CODE_2D, element_type) ||
        error("Unsupported 2D element type $element_type.")
    haskey(ARTICLE_GMSH_ELEM_CODE_1D, face_element_type) ||
        error("Unsupported 1D element type $face_element_type.")

    gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("article_2d_frame_substructure")
        geo = gmsh.model.geo

        p1 = geo.addPoint(0.0, 0.0, 0.0, delta_f)
        p2 = geo.addPoint(delta_f, 0.0, 0.0, delta_f)
        p3 = geo.addPoint(delta_f, width_f, 0.0, delta_f)
        p4 = geo.addPoint(0.0, width_f, 0.0, delta_f)

        bottom = geo.addLine(p1, p2)
        front = geo.addLine(p2, p3)
        top = geo.addLine(p3, p4)
        back = geo.addLine(p4, p1)
        loop = geo.addCurveLoop([bottom, front, top, back])
        surface = geo.addPlaneSurface([loop])

        geo.mesh.setTransfiniteCurve(bottom, nx + 1)
        geo.mesh.setTransfiniteCurve(top, nx + 1)
        geo.mesh.setTransfiniteCurve(back, ny + 1)
        geo.mesh.setTransfiniteCurve(front, ny + 1)
        geo.mesh.setTransfiniteSurface(surface, "Left", [p1, p2, p3, p4])
        element_family === :Quad && geo.mesh.setRecombine(2, surface)
        geo.synchronize()

        gmsh.model.addPhysicalGroup(2, [surface], 100)
        gmsh.model.setPhysicalName(2, 100, "SUBSTRUCTURE")
        gmsh.model.addPhysicalGroup(1, [back], 201)
        gmsh.model.setPhysicalName(1, 201, "BACK")
        gmsh.model.addPhysicalGroup(1, [front], 202)
        gmsh.model.setPhysicalName(1, 202, "FRONT")
        gmsh.model.addPhysicalGroup(1, [bottom], 203)
        gmsh.model.setPhysicalName(1, 203, "WIDTH_MINUS")
        gmsh.model.addPhysicalGroup(1, [top], 204)
        gmsh.model.setPhysicalName(1, 204, "WIDTH_PLUS")

        transform = [
            1.0, 0.0, 0.0, delta_f,
            0.0, 1.0, 0.0, 0.0,
            0.0, 0.0, 1.0, 0.0,
            0.0, 0.0, 0.0, 1.0,
        ]
        gmsh.model.mesh.setPeriodic(1, [front], [back], transform)

        gmsh.option.setNumber("Mesh.ElementOrder", element_order_int)
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(element_order_int)
        write_mesh && gmsh.write(filename)

        nodes = article_extract_nodes_2d()
        elements = article_extract_surface_elements(element_type, element_order_int)
        physical_nodes = article_physical_node_groups()
        physical_edges = article_extract_physical_curve_elements(face_element_type)
        nodes, elements, physical_nodes, physical_edges =
            article_compact_surface_mesh(nodes, elements, physical_nodes, physical_edges)
        ind_BACK, ind_FRONT, ind_I =
            article_wfem_interface_sets(nodes, physical_nodes; sort_axis = 2)
        geometry = (
            delta = delta_f,
            width = width_f,
            n_length = nx,
            n_width = ny,
        )

        show_gui && gmsh.fltk.run()
        result = (nodes = nodes,
                  elements = elements,
                  ind_BACK = ind_BACK,
                  ind_FRONT = ind_FRONT,
                  ind_I = ind_I,
                  physical_nodes = physical_nodes,
                  physical_edges = physical_edges,
                  geometry = geometry,
                  element_type = element_type,
                  face_element_type = face_element_type)

        gmsh.finalize()
        return result
end

const article_2d_frame_substructure_gmsh = frame_substructure

"""
    article_2d_frame_gmsh(filename="article_2d_frame.msh"; kwargs...)

Generate the 2D frame benchmark from Silva, Mencik and Arruda using Gmsh.

The model follows Fig. 4 of the paper: three straight periodic strip-like
parts (`P1`, `P2`, `P3`) connected by two quarter-annular junctions (`P4`,
`P5`). The default geometric values are the ones stated around Sec. 6.1:
`L1 = L3 = 2 m`, `L2 = 1.5 m`, `inner_radius = 0.2 m`,
`outer_radius = 0.4 m`, substructure pitch `delta = 0.01 m`, and
20 elements over the strip width. The straight strip width is taken as
`outer_radius - inner_radius`, so that the annular junction interfaces are
conforming.

Returns a named tuple with `nodes`, `elements`, `physical_nodes`,
`physical_edges`, `geometry` and `element_type`.
"""
function article_2d_frame_gmsh(filename::AbstractString = "article_2d_frame.msh";
                               L1::Real = 2.0,
                               L2::Real = 1.5,
                               L3::Real = 2.0,
                               inner_radius::Real = 0.2,
                               outer_radius::Real = 0.4,
                               delta::Real = 0.01,
                               n_width::Integer = 20,
                               n_p1::Union{Nothing, Integer} = nothing,
                               n_p2::Union{Nothing, Integer} = nothing,
                               n_p3::Union{Nothing, Integer} = nothing,
                               n_arc::Union{Nothing, Integer} = nothing,
                               element_order::Integer = 1,
                               element_family::Symbol = :Quad,
                               write_mesh::Bool = false,
                               show_gui::Bool = false)

    r_i = Float64(inner_radius)   # 0.2 : carré local / rayon intérieur
    r_o = Float64(outer_radius)   # 0.4 : largeur AB = DE et rayon extérieur AE
    r_o > r_i > 0.0 || error("Require outer_radius > inner_radius > 0.")

    # Important ici : la largeur de la bande droite vaut AB = DE = 0.4
    # et non r_o - r_i.
    width = r_o

    n1 = n_p1 === nothing ? max(1, round(Int, Float64(L1) / Float64(delta))) : Int(n_p1)
    n2 = n_p2 === nothing ? max(1, round(Int, Float64(L2) / Float64(delta))) : Int(n_p2)
    n3 = n_p3 === nothing ? max(1, round(Int, Float64(L3) / Float64(delta))) : Int(n_p3)

    # On garde le nom n_arc.
    # Il contrôle maintenant le nombre total de divisions sur le bord courbe extérieur AE.
    na = n_arc === nothing ? max(4, round(Int, (pi / 2) * ((r_i + r_o) / 2) / Float64(delta))) : Int(n_arc)

    nw = Int(n_width)
    nw > 0 || error("n_width must be positive.")
    all(>(0), (n1, n2, n3, na)) || error("Transfinite counts must be positive.")
    na >= 4 || error("n_arc must be at least 4 for the custom elbow.")

    element_order_int = Int(element_order)
    element_type = article_gmsh_element_symbol(element_family, element_order_int)
    face_element_type = article_gmsh_line_element_symbol(element_order_int)

    haskey(ARTICLE_GMSH_ELEM_CODE_2D, element_type) ||
        error("Unsupported 2D element type $element_type.")
    haskey(ARTICLE_GMSH_ELEM_CODE_1D, face_element_type) ||
        error("Unsupported 1D element type $face_element_type.")

    gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("article_2d_frame")
        geo = gmsh.model.geo

        function point(x, y)
            return geo.addPoint(Float64(x), Float64(y), 0.0, Float64(delta))
        end

        function add_rect_surface(x0, x1, y0, y1, nx, ny)
            p1 = point(x0, y0)
            p2 = point(x1, y0)
            p3 = point(x1, y1)
            p4 = point(x0, y1)

            l1 = geo.addLine(p1, p2)
            l2 = geo.addLine(p2, p3)
            l3 = geo.addLine(p3, p4)
            l4 = geo.addLine(p4, p1)

            loop = geo.addCurveLoop([l1, l2, l3, l4])
            surf = geo.addPlaneSurface([loop])

            geo.mesh.setTransfiniteCurve(l1, nx + 1)
            geo.mesh.setTransfiniteCurve(l3, nx + 1)
            geo.mesh.setTransfiniteCurve(l2, ny + 1)
            geo.mesh.setTransfiniteCurve(l4, ny + 1)

            geo.mesh.setTransfiniteSurface(surf, "Left", [p1, p2, p3, p4])
            element_family === :Quad && geo.mesh.setRecombine(2, surf)

            return surf, (bottom = l1, right = l2, top = l3, left = l4)
        end

        function add_elbow_surface(cx, cy, theta0, theta1)
            # On garde le nom add_elbow_surface et les arguments theta0/theta1.
            # Ici theta0/theta1 servent uniquement à distinguer P4 et P5,
            # pour éviter de changer les appels existants.
            #
            # P4 : add_elbow_surface(x4c, y4c, pi, pi / 2)
            # P5 : add_elbow_surface(x5c, y5c, pi / 2, 0.0)

            is_right_elbow =
                isapprox(Float64(theta0), pi / 2; atol = 1e-8) &&
                isapprox(Float64(theta1), 0.0; atol = 1e-8)

            w = r_o   # AB = DE = 0.4
            a = r_i   # BC = CD = PB = PD = 0.2

            if !is_right_elbow
                # Coude gauche P4, repère local.
                #
                # A ---- B
                #        |
                #        C
                #        |
                # P ---- D
                #
                # AE = A -> A1 -> arc -> E1 -> E

                A  = (-w, 0.0)
                B  = (0.0, 0.0)
                C  = (a, 0.0)
                D  = (a, a)
                P  = (0.0, a)
                E  = (a, a + w)

                A1 = (-w, a)
                E1 = (0.0, a + w)

            else
                # Coude droit P5 : miroir horizontal du coude gauche.

                A  = (a + w, 0.0)
                B  = (a, 0.0)
                C  = (0.0, 0.0)
                D  = (0.0, a)
                P  = (a, a)
                E  = (0.0, a + w)

                A1 = (a + w, a)
                E1 = (a, a + w)
            end

            pA  = point(cx + A[1],  cy + A[2])
            pB  = point(cx + B[1],  cy + B[2])
            pC  = point(cx + C[1],  cy + C[2])
            pD  = point(cx + D[1],  cy + D[2])
            pP  = point(cx + P[1],  cy + P[2])
            pE  = point(cx + E[1],  cy + E[2])
            pA1 = point(cx + A1[1], cy + A1[2])
            pE1 = point(cx + E1[1], cy + E1[2])

            # Bord interface avec la bande verticale.
            lower_line = geo.addLine(pA, pB)

            # BD inversé : arc intérieur centré en C.
            # C'est ce qui évite le BD concave du mauvais côté.
            inner_arc = geo.addCircleArc(pB, pC, pD)

            # Bord interface avec la bande horizontale.
            upper_line = geo.addLine(pD, pE)

            # AE lisse : droit + arc de cercle + droit.
            # Pas de spline.
            outer_start_line = geo.addLine(pE, pE1)
            outer_arc        = geo.addCircleArc(pE1, pP, pA1)
            outer_end_line   = geo.addLine(pA1, pA)

            loop = geo.addCurveLoop([
                lower_line,
                inner_arc,
                upper_line,
                outer_start_line,
                outer_arc,
                outer_end_line,
            ])

            surf = geo.addPlaneSurface([loop])

            # Nombre de divisions transfinies.
            #
            # lower_line et upper_line sont les deux interfaces de largeur w.
            geo.mesh.setTransfiniteCurve(lower_line, nw + 1)
            geo.mesh.setTransfiniteCurve(upper_line, nw + 1)

            # inner_arc est opposé au bord extérieur AE.
            geo.mesh.setTransfiniteCurve(inner_arc, na + 1)

            # AE est composé de trois morceaux.
            # On répartit na entre :
            # E -> E1, E1 -> A1, A1 -> A
            outer_total_length = 2.0 * a + (pi / 2.0) * w

            n_outer_line = max(1, round(Int, a / outer_total_length * na))
            n_outer_line = min(n_outer_line, max(1, div(na - 1, 2)))

            n_outer_arc = na - 2 * n_outer_line
            n_outer_arc = max(1, n_outer_arc)

            geo.mesh.setTransfiniteCurve(outer_start_line, n_outer_line + 1)
            geo.mesh.setTransfiniteCurve(outer_arc,        n_outer_arc + 1)
            geo.mesh.setTransfiniteCurve(outer_end_line,   n_outer_line + 1)

            # Surface transfinie avec les 4 coins principaux A, B, D, E.
            # A1 et E1 sont seulement des points intermédiaires sur le bord AE.
            geo.mesh.setTransfiniteSurface(surf, "Left", [pA, pB, pD, pE])
            element_family === :Quad && geo.mesh.setRecombine(2, surf)

            if !is_right_elbow
                # Même noms qu'avant pour ne pas changer les groupes physiques :
                # radial_0 = interface P1-P4
                # radial_1 = interface P4-P2
                return surf, (
                    outer = outer_arc,
                    inner = inner_arc,
                    radial_0 = lower_line,
                    radial_1 = upper_line,
                    outer_start = outer_start_line,
                    outer_end = outer_end_line,
                )
            else
                # Pour P5, on garde la logique de tes groupes physiques :
                # radial_0 = interface P2-P5
                # radial_1 = interface P5-P3
                return surf, (
                    outer = outer_arc,
                    inner = inner_arc,
                    radial_0 = upper_line,
                    radial_1 = lower_line,
                    outer_start = outer_start_line,
                    outer_end = outer_end_line,
                )
            end
        end

        # ---------------------------------------------------------------------
        # Placement global du frame
        # ---------------------------------------------------------------------

        x4c = width
        y4c = Float64(L1)

        x_p2_0 = x4c + r_i
        x_p2_1 = x_p2_0 + Float64(L2)

        y_p2_0 = y4c + r_i
        y_p2_1 = y4c + r_i + width

        x5c = x_p2_1
        y5c = y4c

        x_p3_0 = x5c + r_i
        x_p3_1 = x5c + r_i + width

        y_bottom = y4c - Float64(L3)

        p1, p1_lines = add_rect_surface(
            0.0, width,
            0.0, Float64(L1),
            nw, n1
        )

        p4, p4_lines = add_elbow_surface(
            x4c, y4c,
            pi, pi / 2
        )

        p2, p2_lines = add_rect_surface(
            x_p2_0, x_p2_1,
            y_p2_0, y_p2_1,
            n2, nw
        )

        p5, p5_lines = add_elbow_surface(
            x5c, y5c,
            pi / 2, 0.0
        )

        p3, p3_lines = add_rect_surface(
            x_p3_0, x_p3_1,
            y_bottom, y4c,
            nw, n3
        )

        geo.synchronize()

        gmsh.model.addPhysicalGroup(2, [p1], 101)
        gmsh.model.setPhysicalName(2, 101, "P1_vertical_periodic")

        gmsh.model.addPhysicalGroup(2, [p2], 102)
        gmsh.model.setPhysicalName(2, 102, "P2_horizontal_periodic")

        gmsh.model.addPhysicalGroup(2, [p3], 103)
        gmsh.model.setPhysicalName(2, 103, "P3_vertical_periodic")

        gmsh.model.addPhysicalGroup(2, [p4], 104)
        gmsh.model.setPhysicalName(2, 104, "P4_left_junction")

        gmsh.model.addPhysicalGroup(2, [p5], 105)
        gmsh.model.setPhysicalName(2, 105, "P5_right_junction")

        gmsh.model.addPhysicalGroup(2, [p1, p2, p3, p4, p5], 100)
        gmsh.model.setPhysicalName(2, 100, "Frame_domain")

        gmsh.model.addPhysicalGroup(1, [p1_lines.bottom], 201)
        gmsh.model.setPhysicalName(1, 201, "Clamp_left_bottom_edge")

        gmsh.model.addPhysicalGroup(1, [p3_lines.bottom], 202)
        gmsh.model.setPhysicalName(1, 202, "Loaded_right_bottom_edge")

        gmsh.model.addPhysicalGroup(1, [p1_lines.top, p4_lines.radial_0], 211)
        gmsh.model.setPhysicalName(1, 211, "Interface_P1_P4")

        gmsh.model.addPhysicalGroup(1, [p4_lines.radial_1, p2_lines.left], 212)
        gmsh.model.setPhysicalName(1, 212, "Interface_P4_P2")

        gmsh.model.addPhysicalGroup(1, [p2_lines.right, p5_lines.radial_0], 213)
        gmsh.model.setPhysicalName(1, 213, "Interface_P2_P5")

        gmsh.model.addPhysicalGroup(1, [p5_lines.radial_1, p3_lines.top], 214)
        gmsh.model.setPhysicalName(1, 214, "Interface_P5_P3")

        gmsh.option.setNumber("Mesh.ElementOrder", element_order_int)

        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(element_order_int)
        gmsh.model.mesh.removeDuplicateNodes()

        write_mesh && gmsh.write(filename)

        nodes = article_extract_nodes_2d()
        elements = article_extract_surface_elements(element_type, element_order_int)
        physical_nodes = article_physical_node_groups()
        physical_edges = article_extract_physical_curve_elements(face_element_type)

        nodes, elements, physical_nodes, physical_edges =
            article_compact_surface_mesh(nodes, elements, physical_nodes, physical_edges)

        geometry = (
            L1 = Float64(L1),
            L2 = Float64(L2),
            L3 = Float64(L3),
            inner_radius = r_i,
            outer_radius = r_o,
            strip_width = width,
            delta = Float64(delta),
            n_width = nw,
            n_p1 = n1,
            n_p2 = n2,
            n_p3 = n3,
            n_arc = na,
        )

        show_gui && gmsh.fltk.run()

        result = (
            nodes = nodes,
            elements = elements,
            physical_nodes = physical_nodes,
            physical_edges = physical_edges,
            geometry = geometry,
            element_type = element_type,
            face_element_type = face_element_type,
        )

        gmsh.finalize()
        return result
end


# Inspection manuelle du maillage (décommente pour ouvrir la GUI gmsh) :
# frame_substructure(show_gui = true)
