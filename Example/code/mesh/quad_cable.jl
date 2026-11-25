using Gmsh: gmsh
# =============================================================================
# PARAMÈTRES
# =============================================================================

function get_params()
    R1        = 1.0          # Rayon du fil central (mm)
    R2        = 1.0          # Rayon des fils externes (mm)
    alpha_deg = 90.0         # Angle d'hélice en degrés
    m         = 6            # Nombre de fils externes

    r2    = R1 + R2
    alpha = deg2rad(alpha_deg)
    p2    = 2π * r2 * tan(alpha)
    t     = 0.1
    twist_angle = (t / p2) * 2π

    term1       = tan(π/2 - π/m)^2
    term2       = sin(alpha)^2
    contact_lhs = R2 * sqrt(1.0 + term1 / term2)
    contact_rhs = R1 + R2
    contact_ok  = contact_lhs < contact_rhs

    return Dict(
        "r_center"    => R1,
        "r_outer"     => R2,
        "helix_radius"=> r2,
        "alpha_deg"   => alpha_deg,
        "p2"          => p2,
        "t"           => t,
        "twist_angle" => twist_angle,

        "contact_ok"  => contact_ok,
        "contact_lhs" => contact_lhs,
        "contact_rhs" => contact_rhs,

        # Paramètres de maillage
        "n_z_elems"   => 1,
        "n_theta"     => 13,
        "n_radial"    => 7,
        "p_radial"    => 1.5,
        "core_factor" => 0.70,

        "element_order"       => 1,
        "basename"            => "cable7_quad",
        "export_surface_sets" => true,
        "terminal"            => 0,
    )
end

# =============================================================================
# GÉOMÉTRIE
# =============================================================================

function rot2d(cx, cy, x, y, ang)
    dx, dy = x - cx, y - cy
    ca, sa = cos(ang), sin(ang)
    return (cx + ca * dx - sa * dy, cy + sa * dx + ca * dy)
end

function make_strand_ogrid(cx, cy, r, core_factor, lc; rot_ang=0.0)
    geo = gmsh.model.geo
    c   = geo.addPoint(cx, cy, 0.0, lc)

    outer = Int[]
    for ang in [0.0, π/2, π, 3π/2]
        x, y = cx + r * cos(ang), cy + r * sin(ang)
        xr, yr = rot2d(cx, cy, x, y, rot_ang)
        push!(outer, geo.addPoint(xr, yr, 0.0, lc))
    end

    s     = core_factor * r
    inner = Int[]
    for ang in [0.0, π/2, π, 3π/2]
        x, y = cx + s * cos(ang), cy + s * sin(ang)
        xr, yr = rot2d(cx, cy, x, y, rot_ang)
        push!(inner, geo.addPoint(xr, yr, 0.0, lc))
    end

    arcs = [
        geo.addCircleArc(outer[1], c, outer[2]),
        geo.addCircleArc(outer[2], c, outer[3]),
        geo.addCircleArc(outer[3], c, outer[4]),
        geo.addCircleArc(outer[4], c, outer[1]),
    ]

    rad = [
        geo.addLine(outer[1], inner[1]),
        geo.addLine(outer[2], inner[2]),
        geo.addLine(outer[3], inner[3]),
        geo.addLine(outer[4], inner[4]),
    ]

    inn = [
        geo.addLine(inner[1], inner[2]),
        geo.addLine(inner[2], inner[3]),
        geo.addLine(inner[3], inner[4]),
        geo.addLine(inner[4], inner[1]),
    ]

    ring_surfs = Int[]
    for k in 1:4
        k1 = mod1(k + 1, 4)
        cl = geo.addCurveLoop([arcs[k], rad[k1], -inn[k], -rad[k]])
        push!(ring_surfs, geo.addPlaneSurface([cl]))
    end

    clc       = geo.addCurveLoop([inn[1], inn[2], inn[3], inn[4]])
    core_surf = geo.addPlaneSurface([clc])

    return Dict(
        "center"       => c,
        "outer_pts"    => outer,
        "inner_pts"    => inner,
        "arcs"         => arcs,
        "radials"      => rad,
        "inner_edges"  => inn,
        "surfs"        => vcat(ring_surfs, [core_surf]),
    )
end

function apply_transfinite_and_recombine!(strand, n_theta, n_radial, p_radial)
    mesh = gmsh.model.geo.mesh

    for a in strand["arcs"]
        mesh.setTransfiniteCurve(a, n_theta)
    end
    for e in strand["inner_edges"]
        mesh.setTransfiniteCurve(e, n_theta)
    end

    for r in strand["radials"]
        if !isnothing(p_radial) && p_radial != 1.0
            mesh.setTransfiniteCurve(r, n_radial, "Progression", p_radial)
        else
            mesh.setTransfiniteCurve(r, n_radial)
        end
    end

    for s in strand["surfs"]
        mesh.setTransfiniteSurface(s)
        mesh.setRecombine(2, s)
    end
end

# =============================================================================
# MAIN
# =============================================================================

function main()
    p = get_params()

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", p["terminal"])
    gmsh.model.add("cable7_order1")

    gmsh.option.setNumber("Mesh.ElementOrder", p["element_order"])
    gmsh.option.setNumber("Mesh.RecombineAll", 1)

    r_center     = p["r_center"]
    r_outer      = p["r_outer"]
    helix_radius = p["helix_radius"]

    # (cx, cy, r_strand)
    centers_data = [(0.0, 0.0, r_center)]
    for k in 0:5
        ang = k * π / 3.0
        push!(centers_data, (helix_radius * cos(ang), helix_radius * sin(ang), r_outer))
    end

    strands = []
    lc      = 1.0

    for (i, (cx, cy, r_strand)) in enumerate(centers_data)
        if i == 1
            rot_ang = 0.0
        else
            rot_ang = atan(cy, cx) + π
        end

        st = make_strand_ogrid(cx, cy, r_strand, p["core_factor"], lc; rot_ang=rot_ang)
        apply_transfinite_and_recombine!(st, p["n_theta"], p["n_radial"], p["p_radial"])
        push!(strands, st)
    end

    gmsh.model.geo.synchronize()

    zmin_surfs = Int[]
    zmax_surfs = Int[]
    strand_vols = Vector{Vector{Int}}()

    for (i, st) in enumerate(strands)
        vols_i = Int[]
        for s in st["surfs"]
            push!(zmin_surfs, s)

            if i == 1
                out = gmsh.model.geo.extrude(
                    [(2, s)],
                    0.0, 0.0, p["t"],
                    [p["n_z_elems"]],
                    [1.0],
                    true,
                )
            else
                out = gmsh.model.geo.twist(
                    [(2, s)],
                    0.0, 0.0, 0.0,
                    0.0, 0.0, p["t"],
                    0.0, 0.0, 1.0,
                    p["twist_angle"],
                    [p["n_z_elems"]],
                    [1.0],
                    true,
                )
            end

            push!(zmax_surfs, out[1][2])   # out[1] = (dim, tag) de la face top
            push!(vols_i,     out[2][2])   # out[2] = (dim, tag) du volume
        end
        push!(strand_vols, vols_i)
    end

    gmsh.model.geo.synchronize()

    # Groupes physiques 3D
    for (i, vols_i) in enumerate(strand_vols)
        pg   = gmsh.model.addPhysicalGroup(3, vols_i)
        name = i == 1 ? "CORE" : "OUTER_STRAND_$(i-1)"
        gmsh.model.setPhysicalName(3, pg, name)
    end

    # Groupes physiques 2D (faces)
    if p["export_surface_sets"]
        pg1 = gmsh.model.addPhysicalGroup(2, zmin_surfs)
        gmsh.model.setPhysicalName(2, pg1, "ZMIN")
        pg2 = gmsh.model.addPhysicalGroup(2, zmax_surfs)
        gmsh.model.setPhysicalName(2, pg2, "ZMAX")
    end

    # Génération du maillage
    gmsh.model.mesh.generate(3)

    gmsh.option.setNumber("Mesh.SaveGroupsOfElements", 1)
    gmsh.option.setNumber("Mesh.SaveGroupsOfNodes",   1)
    gmsh.option.setNumber("Mesh.SaveAll",             1)

    gmsh.write(p["basename"] * ".inp")

    
    gmsh.fltk.run()
    

    gmsh.finalize()
end

main()