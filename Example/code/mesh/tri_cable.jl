using Gmsh: gmsh
using Printf: @printf

# Shared gmsh extraction helpers: GMSH_ELEM_CODE, element_symbol,
# reshape_elements, extract_volume_elements (+ HomoLib get_element_family/get_node_count).
include(joinpath(@__DIR__, "gmsh_extract.jl"))

# =============================================================================
# PARAMÈTRES
# =============================================================================

function get_params(alpha_deg::Union{Nothing,Real} = nothing,
    R1::Real = 2.5e-3, R2::Real = 2.5e-3, n_z_elems::Integer = 1,
    mesh_contact_h::Real = R1 / 200.0, mesh_h::Real = R1 / 8.0,
    element_order::Integer = 1, show_gui::Bool = false)
    R1        = R1
    R2        = R2
    alpha_deg = alpha_deg === nothing ? 0.0 : Float64(alpha_deg)
    m         = 6

    r2    = R1 + R2
    alpha = deg2rad(alpha_deg)
    abs(cos(alpha)) > 1e-10 ||
        error("alpha_deg = 90 is singular with the current convention.")
    parallel_case = abs(alpha) <= 1e-14
    p2    = parallel_case ? Inf : 2π * r2 / tan(alpha)
    t     = isfinite(p2) ? p2 / m : 1e-4
    twist_angle = isfinite(p2) ? (t / p2) * 2π : 0.0

    contact_lhs = if parallel_case
        R2
    else
        term1 = tan(π/2 - π/m)^2
        term2 = sin(alpha)^2
        R2 * sqrt(1.0 + term1 / term2)
    end
    contact_rhs = R1 + R2
    contact_ok  = contact_lhs < contact_rhs
    contact_dist_min = 1.0 * mesh_contact_h
    contact_dist_max = 4.0 * mesh_contact_h

    p = Dict(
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
        "n_z_elems"   => n_z_elems,
        "n_theta"     => 13,
        "n_radial"    => 7,
        "p_radial"    => 1.5,
        "core_factor" => 0.70,
        "use_transfinite" => false,
        "recombine" => false,
        "contact_tol"      => 1.0e-6,
        "mesh_h"           => mesh_h,
        "mesh_contact_h"   => mesh_contact_h,
        "contact_dist_min" => contact_dist_min,
        "contact_dist_max" => contact_dist_max,
        "field_sampling"   => 100,
        "element_order"       => element_order,
        "basename"            => "cable7_contact",
        "export_surface_sets" => true,
        "show_gui"            => show_gui,
        "terminal"            => 0,
    )
    return update_contact_refinement_params!(p)
end

# =============================================================================
# GÉOMÉTRIE
# =============================================================================

function update_contact_refinement_params!(p)
    half_width = get(p, "contact_half_width", 0.0)
    has_contact_width = half_width > 0.0
    p["use_contact_refinement_field"] = has_contact_width

    r_min = min(get(p,"r_center",1.0), get(p,"r_outer",1.0))

    if has_contact_width
        p["contact_dist_min"] = 0.0
        # DistMax = max entre half_width et 30% du rayon
        # pour garantir la couverture même si la courbe est légèrement décalée
        p["contact_dist_max"] = max(half_width, r_min * 0.3)
    else
        p["contact_dist_min"] = 0.0
        p["contact_dist_max"] = r_min * 0.3
    end

    return p
end

function contact_nodes_for_width(p)
    contact_nodes = get(p, "contact_nodes", nothing)
    if contact_nodes !== nothing
        return max(1, Int(contact_nodes))
    end

    half_width = get(p, "contact_half_width", 0.0)
    half_width > 0.0 || return 1

    h = max(1.0e-12, get(p, "mesh_contact_h", half_width))
    n = ceil(Int, 2.0 * half_width / h) + 1
    return iseven(n) ? n + 1 : n
end

function rot2d(cx, cy, x, y, ang)
    dx, dy = x - cx, y - cy
    ca, sa = cos(ang), sin(ang)
    return (cx + ca * dx - sa * dy, cy + sa * dx + ca * dy)
end

function make_strand_ogrid(cx, cy, r, core_factor, lc;
                           rot_ang=0.0,
                           outer_angles=(0.0, pi/2, pi, 3pi/2),
                           outer_point_tags=nothing)
    geo = gmsh.model.geo
    c   = geo.addPoint(cx, cy, 0.0, lc)

    outer = Int[]
    if outer_point_tags !== nothing && length(outer_point_tags) != length(outer_angles)
        error("outer_point_tags and outer_angles must have the same length")
    end

    for (i, ang) in enumerate(outer_angles)
        # Toujours calculer la position exacte sur le cercle
        x_exact = cx + r * cos(ang)
        y_exact = cy + r * sin(ang)
        xr, yr = rot2d(cx, cy, x_exact, y_exact, rot_ang)
        tag = outer_point_tags === nothing ? 0 : outer_point_tags[i]
        push!(outer, tag == 0 ? geo.addPoint(xr, yr, 0.0, lc) : tag)
    end

    s     = core_factor * r
    inner = Int[]
    for ang in outer_angles
        x, y = cx + s * cos(ang), cy + s * sin(ang)
        xr, yr = rot2d(cx, cy, x, y, rot_ang)
        push!(inner, geo.addPoint(xr, yr, 0.0, lc))
    end

    n = length(outer)
    arcs = Int[]
    rad  = Int[]
    inn  = Int[]

    for k in 1:n
        k1 = mod1(k + 1, n)
        push!(arcs, geo.addCircleArc(outer[k], c, outer[k1]))
        push!(rad, geo.addLine(outer[k], inner[k]))
        push!(inn, geo.addLine(inner[k], inner[k1]))
    end

    ring_surfs = Int[]
    for k in 1:n
        k1 = mod1(k + 1, n)
        cl = geo.addCurveLoop([arcs[k], rad[k1], -inn[k], -rad[k]])
        push!(ring_surfs, geo.addPlaneSurface([cl]))
    end

    clc       = geo.addCurveLoop(inn)
    core_surf = geo.addPlaneSurface([clc])

    return Dict(
        "center"       => c,
        "outer_pts"    => outer,
        "inner_pts"    => inner,
        "arcs"         => arcs,
        "radials"      => rad,
        "inner_edges"  => inn,
        "ring_surfs"   => ring_surfs,
        "surfs"        => vcat(ring_surfs, [core_surf]),
        "n_arcs"       => n,
    )
end

function contact_arc_indices(shifted, n_arcs)
    step = 2pi / n_arcs
    q = shifted / step
    k = round(Int, q)
    if abs(q - k) <= 1e-10
        return unique((mod1(k, n_arcs), mod1(k + 1, n_arcs)))
    end
    return (mod1(Int(floor(q)) + 1, n_arcs),)
end

#  CORRECTIF : ne plus injecter de points de contact dans la géométrie
# Les fils restent toujours des cercles parfaits avec 4 points de base
function strand_outer_geometry_from_contact_markers(markers, centers_data, strand_id;
                                                    base_angles = (0.0, pi/2, pi, 3pi/2),
                                                    angle_tol = 1.0e-10)
    return (
        angles     = base_angles,
        point_tags = zeros(Int, length(base_angles)),
    )
end

function central_contact_patch_geometry(p, centers_data, contact_pairs, contact_points)
    half_width = 1.25 * p["contact_dist_max"] / p["r_center"]
    half_width = clamp(half_width, deg2rad(2.0), deg2rad(10.0))

    items = Vector{Tuple{Float64,Int}}()
    for (k, (i, j)) in enumerate(contact_pairs)
        i == 1 || continue
        xi, yi, _ = centers_data[i]
        xj, yj, _ = centers_data[j]
        theta = mod(atan(yj - yi, xj - xi), 2pi)
        push!(items, (mod(theta - half_width, 2pi), 0))
        push!(items, (theta, contact_points[k]))
        push!(items, (mod(theta + half_width, 2pi), 0))
    end

    sort!(items, by = first)
    return Tuple(first.(items)), Int[last(item) for item in items]
end

function apply_transfinite_and_recombine!(strand, n_theta, n_radial, p_radial;
                                          use_transfinite=true,
                                          recombine=false)
    mesh = gmsh.model.geo.mesh

    if recombine
        for s in strand["surfs"]
            mesh.setRecombine(2, s)
        end
    end

    use_transfinite || return nothing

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
    end

    return nothing
end

function build_centers_data(p)
    centers_data = [(0.0, 0.0, p["r_center"])]
    for k in 0:5
        ang = k * pi / 3.0
        push!(centers_data, (
            p["helix_radius"] * cos(ang),
            p["helix_radius"] * sin(ang),
            p["r_outer"],
        ))
    end
    return centers_data
end

function apply_cable_geometry_overrides!(p;
                                         r_center::Union{Nothing,Real} = nothing,
                                         r_outer::Union{Nothing,Real} = nothing,
                                         helix_radius::Union{Nothing,Real} = nothing)
    changed_radius = false

    if r_center !== nothing
        r_center > 0 || error("r_center must be > 0.")
        p["r_center"] = Float64(r_center)
        changed_radius = true
    end
    if r_outer !== nothing
        r_outer > 0 || error("r_outer must be > 0.")
        p["r_outer"] = Float64(r_outer)
        changed_radius = true
    end
    if helix_radius !== nothing
        helix_radius > 0 || error("helix_radius must be > 0.")
        p["helix_radius"] = Float64(helix_radius)
    elseif changed_radius
        p["helix_radius"] = p["r_center"] + p["r_outer"]
    end

    if changed_radius || helix_radius !== nothing
        rmesh = min(p["r_center"], p["r_outer"])
        p["mesh_h"] = rmesh / 4.0
        p["mesh_contact_h"] = rmesh / 25.0
        p["contact_dist_min"] = p["mesh_contact_h"]
        p["contact_dist_max"] = 4.0 * p["mesh_contact_h"]
    end

    return p
end

function build_contact_pairs(centers_data, tol)
    pairs = Tuple{Int,Int}[]
    for i in eachindex(centers_data)
        xi, yi, ri = centers_data[i]
        for j in (i + 1):length(centers_data)
            xj, yj, rj = centers_data[j]
            d = hypot(xj - xi, yj - yi)
            if abs(d - (ri + rj)) <= tol
                push!(pairs, (i, j))
            end
        end
    end
    return pairs
end

function add_contact_seed_points(centers_data, contact_pairs, lc)
    geo = gmsh.model.geo
    pts = Int[]

    for (i, j) in contact_pairs
        xi, yi, ri = centers_data[i]
        xj, yj, _ = centers_data[j]
        dx, dy = xj - xi, yj - yi
        d = hypot(dx, dy)
        x = xi + ri * dx / d
        y = yi + ri * dy / d
        push!(pts, geo.addPoint(x, y, 0.0, lc))
    end

    return pts
end

#  CORRECTIF : points de contact placés exactement sur l'arc de cercle
function add_contact_seed_markers(centers_data, contact_pairs, p)
    geo = gmsh.model.geo
    half_width = get(p, "contact_half_width", 0.0)
    n_contact = contact_nodes_for_width(p)
    lc = half_width > 0 && n_contact > 1 ? p["mesh_contact_h"] : p["mesh_h"]

    sweep_points = Int[]
    shared_points = Int[]
    embed_specs = Tuple{Int,Int,Float64,Float64}[]

    if half_width <= 0 || n_contact <= 1
        pts = add_contact_seed_points(centers_data, contact_pairs, lc)
        append!(sweep_points, pts)
        append!(shared_points, pts)
        for (pt, (i, j)) in zip(pts, contact_pairs)
            xi, yi, ri = centers_data[i]
            xj, yj, _  = centers_data[j]
            dx, dy = xj - xi, yj - yi
            d = hypot(dx, dy)
            x = xi + ri * dx / d
            y = yi + ri * dy / d
            push!(embed_specs, (i, pt, x, y))
            push!(embed_specs, (j, pt, x, y))
        end
        return (
            sweep_points  = sweep_points,
            shared_points = shared_points,
            embed_specs   = embed_specs,
        )
    end

    for (i, j) in contact_pairs
        xi, yi, ri = centers_data[i]
        xj, yj, rj = centers_data[j]
        dx = xj - xi
        dy = yj - yi
        d  = hypot(dx, dy)
        nx = dx / d
        ny = dy / d

        # Angle nominal de contact et demi-angle sur arc cylindrique
        theta_i0  = atan(ny, nx)
        theta_j0  = atan(-ny, -nx)
        half_ang_i = asin(clamp(half_width / ri, 0.0, 1.0))
        half_ang_j = asin(clamp(half_width / rj, 0.0, 1.0))

        for q in 0:(n_contact - 1)
            frac = n_contact == 1 ? 0.5 : q / (n_contact - 1)

            # Point exactement sur l'arc du fil i
            ang_i = theta_i0 - half_ang_i + 2 * half_ang_i * frac
            pi_x  = xi + ri * cos(ang_i)
            pi_y  = yi + ri * sin(ang_i)
            pti   = geo.addPoint(pi_x, pi_y, 0.0, lc)
            push!(sweep_points, pti)
            push!(embed_specs, (i, pti, pi_x, pi_y))

            # Point exactement sur l'arc du fil j (sens inverse)
            ang_j = theta_j0 + half_ang_j - 2 * half_ang_j * frac
            pj_x  = xj + rj * cos(ang_j)
            pj_y  = yj + rj * sin(ang_j)
            ptj   = geo.addPoint(pj_x, pj_y, 0.0, lc)
            push!(sweep_points, ptj)
            push!(embed_specs, (j, ptj, pj_x, pj_y))
        end
    end

    return (
        sweep_points  = sweep_points,
        shared_points = shared_points,
        embed_specs   = embed_specs,
    )
end

function add_contact_semicircle_markers(centers_data, contact_pairs, p)
    radius = get(p, "contact_half_width", 0.0)
    radius > 0 || return Int[]

    geo = gmsh.model.geo
    lc = p["mesh_contact_h"]
    n_arc = max(5, contact_nodes_for_width(p))
    points = Int[]

    for (i, j) in contact_pairs
        xi, yi, ri = centers_data[i]
        xj, yj, rj = centers_data[j]
        dx = xj - xi
        dy = yj - yi
        d = hypot(dx, dy)
        nx = dx / d
        ny = dy / d
        tx = -ny
        ty = nx

        ri_arc = min(radius, 0.95 * ri)
        pi0 = (xi + ri * nx, yi + ri * ny)
        for q in 0:(n_arc - 1)
            beta = -pi / 2 + pi * q / (n_arc - 1)
            x = pi0[1] - ri_arc * cos(beta) * nx + ri_arc * sin(beta) * tx
            y = pi0[2] - ri_arc * cos(beta) * ny + ri_arc * sin(beta) * ty
            push!(points, geo.addPoint(x, y, 0.0, lc))
        end

        rj_arc = min(radius, 0.95 * rj)
        pj0 = (xj - rj * nx, yj - rj * ny)
        for q in 0:(n_arc - 1)
            beta = -pi / 2 + pi * q / (n_arc - 1)
            x = pj0[1] + rj_arc * cos(beta) * nx + rj_arc * sin(beta) * tx
            y = pj0[2] + rj_arc * cos(beta) * ny + rj_arc * sin(beta) * ty
            push!(points, geo.addPoint(x, y, 0.0, lc))
        end
    end

    return points
end

#  CORRECTIF : embed dans les surfaces 2D APRÈS generate(2)
#    NE PAS appeler cette fonction avant generate(2)
function embed_contact_points_in_strand_arcs!(strands, centers_data,
                                              contact_pairs, contact_points)
    # Cette fonction est conservée pour compatibilité mais ne fait plus rien :
    # l'embed est désormais géré par embed_contact_seed_markers! après generate(2)
    return nothing
end

#  CORRECTIF : embed dans surfaces 2D uniquement (appelé APRÈS generate(2))
function embed_contact_seed_markers!(strands, centers_data,
                                     contact_pairs, markers)
    isempty(markers.embed_specs) && return nothing

    surf_to_pts = Dict{Int, Vector{Int}}()

    for (s, pt, x, y) in markers.embed_specs
        cx, cy, _ = centers_data[s]
        rot_ang   = s == 1 ? 0.0 : atan(cy, cx) + pi
        theta     = atan(y - cy, x - cx)
        shifted   = mod(theta - rot_ang, 2pi)
        n_arcs    = strands[s]["n_arcs"]
        step      = 2pi / n_arcs
        k         = mod1(Int(floor(shifted / step)) + 1, n_arcs)
        surf_tag  = strands[s]["ring_surfs"][k]
        push!(get!(surf_to_pts, surf_tag, Int[]), pt)
    end

    for (surf_tag, pts) in surf_to_pts
        gmsh.model.mesh.embed(0, unique(pts), 2, surf_tag)
    end

    return nothing
end

function sweep_contact_markers(contact_points, p)
    geo = gmsh.model.geo
    contact_curves = Int[]

    for pt in contact_points
        if abs(p["twist_angle"]) <= 1e-14
            out = geo.extrude(
                [(0, pt)],
                0.0, 0.0, p["t"],
                [p["n_z_elems"]],
                [1.0],
                false,
            )
        else
            out = geo.twist(
                [(0, pt)],
                0.0, 0.0, 0.0,
                0.0, 0.0, p["t"],
                0.0, 0.0, 1.0,
                p["twist_angle"],
                [p["n_z_elems"]],
                [1.0],
                false,
            )
        end

        append!(contact_curves, tag for (dim, tag) in out if dim == 1)
    end

    return contact_curves
end

function contact_field_sampling(p)
    h = max(1.0e-12, get(p, "mesh_contact_h", 1.0e-6))
    rmax = get(p, "helix_radius", 0.0) + max(get(p, "r_center", 0.0),
                                             get(p, "r_outer", 0.0))
    curve_length = hypot(get(p, "t", 0.0), rmax * abs(get(p, "twist_angle", 0.0)))
    return max(get(p, "field_sampling", 100), ceil(Int, 2.0 * curve_length / h))
end

function set_contact_refinement_field!(p, contact_curves)
    isempty(contact_curves) && return nothing
    get(p, "use_contact_refinement_field", false) || return nothing

    # Un seul champ Distance sur TOUTES les courbes de contact
    f_dist = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_dist, "CurvesList", contact_curves)
    gmsh.model.mesh.field.setNumber(f_dist, "Sampling", contact_field_sampling(p))

    # Threshold avec des distances généreuses pour couvrir tous les contacts
    r_min = min(p["r_center"], p["r_outer"])
    dist_min = get(p, "contact_dist_min", 0.0)
    dist_max = max(get(p, "contact_dist_max", 0.0), r_min * 0.3)

    f_thr = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f_thr, "InField",  f_dist)
    gmsh.model.mesh.field.setNumber(f_thr, "SizeMin",  p["mesh_contact_h"])
    gmsh.model.mesh.field.setNumber(f_thr, "SizeMax",  p["mesh_h"])
    gmsh.model.mesh.field.setNumber(f_thr, "DistMin",  dist_min)
    gmsh.model.mesh.field.setNumber(f_thr, "DistMax",  dist_max)

    gmsh.model.mesh.field.setAsBackgroundMesh(f_thr)
    return f_thr
end

function set_contact_point_refinement_field!(p, contact_points)
    isempty(contact_points) && return nothing
    get(p, "use_contact_refinement_field", false) || return nothing

    f_dist = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_dist, "PointsList", contact_points)
    gmsh.model.mesh.field.setNumber(f_dist, "Sampling", contact_field_sampling(p))

    f_thr = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f_thr, "InField", f_dist)
    gmsh.model.mesh.field.setNumber(f_thr, "SizeMin", p["mesh_contact_h"])
    gmsh.model.mesh.field.setNumber(f_thr, "SizeMax", p["mesh_h"])
    gmsh.model.mesh.field.setNumber(f_thr, "DistMin", p["contact_dist_min"])
    gmsh.model.mesh.field.setNumber(f_thr, "DistMax", p["contact_dist_max"])

    gmsh.model.mesh.field.setAsBackgroundMesh(f_thr)
    return f_thr
end

# =============================================================================
# EXTRACTION WFEM
# (GMSH_ELEM_CODE, element_symbol, get_element_family, get_node_count,
#  reshape_elements, extract_volume_elements are shared in gmsh_extract.jl)
# =============================================================================

function get_phys_tag_by_name(dim::Int, target_name::String)
    for (d, tag) in gmsh.model.getPhysicalGroups(dim)
        if d == dim && gmsh.model.getPhysicalName(dim, tag) == target_name
            return tag
        end
    end
    error("Physical group '$target_name' (dim=$dim) introuvable")
end

function sorted_section_nodes(ids, nodes_by_tag, p; front::Bool=false, digits::Int=12)
    twist = front ? -p["twist_angle"] : 0.0
    c = cos(twist)
    s = sin(twist)

    return sort(Int.(ids), by = tag -> begin
        x, y, z = nodes_by_tag[tag]
        if front
            xr = c * x - s * y
            yr = s * x + c * y
        else
            xr = x
            yr = y
        end
        (round(xr, digits=digits), round(yr, digits=digits), round(z, digits=digits))
    end)
end

function detect_volume_element_type(element_order::Int)
    types, _, _ = gmsh.model.mesh.getElements(3, -1)
    candidates = if element_order == 1
        (:Pri6, :Hex8, :Tet4, :Pyr5)
    elseif element_order == 2
        (:Pri18, :Hex27, :Tet10, :Pyr14)
    else
        error("Automatic volume element detection is only defined for order 1 or 2")
    end

    for element_type in candidates
        if GMSH_ELEM_CODE[element_type] in types
            return element_type
        end
    end

    error("No supported volume element found. Available Gmsh codes: $(collect(types))")
end

function sorted_paired_section_nodes(back_surfs, front_surfs, nodes_by_tag, p; digits::Int = 12)
    length(back_surfs) == length(front_surfs) ||
        error("BACK/FRONT surface lists must have the same length")

    ind_BACK = Int[]
    ind_FRONT = Int[]
    seen_BACK = Set{Int}()
    seen_FRONT = Set{Int}()

    for (sb, sf) in zip(back_surfs, front_surfs)
        raw_back = surface_mesh_nodes(sb)
        raw_front = surface_mesh_nodes(sf)

        back_sorted = sorted_section_nodes(raw_back, nodes_by_tag, p; front=false, digits=digits)
        front_sorted = sorted_section_nodes(raw_front, nodes_by_tag, p; front=true, digits=digits)

        for (nb, nf) in zip(back_sorted, front_sorted)
            if !(nb in seen_BACK) && !(nf in seen_FRONT)
                push!(ind_BACK, nb)
                push!(ind_FRONT, nf)
                push!(seen_BACK, nb)
                push!(seen_FRONT, nf)
            end
        end
    end

    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK et FRONT n'ont pas le meme nombre de noeuds")

    return ind_BACK, ind_FRONT
end

function surface_mesh_nodes(surface_tag::Int)
    nodes = Int.(gmsh.model.mesh.getNodes(2, surface_tag, true, false)[1])
    isempty(nodes) || return nodes

    types, _, conn = gmsh.model.mesh.getElements(2, surface_tag)
    isempty(types) && return Int[]

    all_nodes = Int[]
    for c in conn
        append!(all_nodes, Int.(c))
    end
    return sort(unique(all_nodes))
end

function contact_weld_capture_tolerance(p)
    axial_step = get(p, "t", 1.0) / max(1, get(p, "n_z_elems", 1))
    width_factor = get(p, "contact_half_width", 0.0) > 0 ? 0.45 : 0.25
    return max(1.0e-12,
               min(width_factor * get(p, "mesh_contact_h", 1.0e-6),
                   0.40 * axial_step))
end

function contact_weld_target_specs(p)
    centers_data = build_centers_data(p)
    contact_pairs = build_contact_pairs(centers_data, p["contact_tol"])
    nz = max(1, get(p, "n_z_elems", 1))
    half_width = get(p, "contact_half_width", 0.0)
    n_contact = contact_nodes_for_width(p)
    specs = NamedTuple[]

    for layer in 0:nz
        frac = layer / nz
        theta = frac * get(p, "twist_angle", 0.0)
        c = cos(theta)
        s = sin(theta)
        z = frac * p["t"]

        for (i, j) in contact_pairs
            xi, yi, ri = centers_data[i]
            xj, yj, _ = centers_data[j]
            dx = xj - xi
            dy = yj - yi
            d = hypot(dx, dy)
            nx = dx / d
            ny = dy / d
            tx = -ny
            ty = nx
            if half_width > 0 && n_contact > 1
                _, _, rj = centers_data[j]
                x_chord = (d^2 + ri^2 - rj^2) / (2d)
                xc = xi + x_chord * nx
                yc = yi + x_chord * ny
                for q in 0:(n_contact - 1)
                    s_contact = -half_width + 2 * half_width * q / (n_contact - 1)
                    x0 = xc + s_contact * tx
                    y0 = yc + s_contact * ty
                    si = sqrt(max(0.0, ri^2 - s_contact^2))
                    sj = sqrt(max(0.0, rj^2 - s_contact^2))
                    xi0 = xi + si * nx + s_contact * tx
                    yi0 = yi + si * ny + s_contact * ty
                    xj0 = xj - sj * nx + s_contact * tx
                    yj0 = yj - sj * ny + s_contact * ty
                    push!(specs, (
                        pair = (i, j),
                        layer = layer,
                        q = q,
                        s_contact = s_contact,
                        xyz = (c * x0 - s * y0, s * x0 + c * y0, z),
                        side_xyz = (
                            (c * xi0 - s * yi0, s * xi0 + c * yi0, z),
                            (c * xj0 - s * yj0, s * xj0 + c * yj0, z),
                        ),
                    ))
                end
            else
                x0 = xi + ri * nx
                y0 = yi + ri * ny
                push!(specs, (
                    pair = (i, j),
                    layer = layer,
                    q = 0,
                    s_contact = 0.0,
                    xyz = (c * x0 - s * y0, s * x0 + c * y0, z),
                    side_xyz = (
                        (c * x0 - s * y0, s * x0 + c * y0, z),
                        (c * x0 - s * y0, s * x0 + c * y0, z),
                    ),
                ))
            end
        end
    end

    return specs
end

contact_weld_targets(p) = [spec.xyz for spec in contact_weld_target_specs(p)]

function nearest_tag_to_xyz(used::Vector{Int}, xyz_of_tag, target)
    best = Inf
    best_tag = 0
    tx, ty, tz = target
    for tag in used
        x, y, z = xyz_of_tag(tag)
        d2 = (x - tx)^2 + (y - ty)^2 + (z - tz)^2
        if d2 < best
            best = d2
            best_tag = tag
        end
    end
    return best_tag, sqrt(best)
end

function nearest_tag_to_xyz(used::Vector{Int}, xyz_of_tag, target, keep)
    best = Inf
    best_tag = 0
    tx, ty, tz = target
    for tag in used
        keep(tag) || continue
        x, y, z = xyz_of_tag(tag)
        d2 = (x - tx)^2 + (y - ty)^2 + (z - tz)^2
        if d2 < best
            best = d2
            best_tag = tag
        end
    end
    return best_tag, sqrt(best)
end

function node_strand_membership(strand_vols)
    owners = Dict{Int,Set{Int}}()
    for (sid, vols) in enumerate(strand_vols)
        for vol in vols
            _, _, conns = gmsh.model.mesh.getElements(3, vol)
            for conn in conns
                for tag in Int.(conn)
                    push!(get!(owners, tag, Set{Int}()), sid)
                end
            end
        end
    end
    return owners
end

function audit_contact_weld_targets(used::Vector{Int}, xyz_of_tag, p;
                                    owner_sets = nothing,
                                    max_print::Int = 20)
    capture_tol = contact_weld_capture_tolerance(p)
    capture2 = capture_tol^2
    rows = NamedTuple[]

    for spec in contact_weld_target_specs(p)
        tx, ty, tz = spec.xyz
        near = Int[]
        for tag in used
            x, y, z = xyz_of_tag(tag)
            d2 = (x - tx)^2 + (y - ty)^2 + (z - tz)^2
            d2 <= capture2 && push!(near, tag)
        end

        i, j = spec.pair
        if owner_sets === nothing
            tag1, d1 = nearest_tag_to_xyz(used, xyz_of_tag, spec.side_xyz[1])
            tag2, d2 = nearest_tag_to_xyz(used, xyz_of_tag, spec.side_xyz[2])
        else
            tag1, d1 = nearest_tag_to_xyz(used, xyz_of_tag, spec.side_xyz[1],
                                          tag -> i in get(owner_sets, tag, Set{Int}()))
            tag2, d2 = nearest_tag_to_xyz(used, xyz_of_tag, spec.side_xyz[2],
                                          tag -> j in get(owner_sets, tag, Set{Int}()))
        end

        matched = copy(near)
        d1 <= capture_tol && push!(matched, tag1)
        d2 <= capture_tol && push!(matched, tag2)
        unique_matched = unique(matched)
        owners = Set{Int}()
        if owner_sets !== nothing
            for tag in unique_matched
                union!(owners, get(owner_sets, tag, Set{Int}()))
            end
        end
        connected = owner_sets === nothing ?
                    length(unique_matched) >= 2 :
                    (i in owners && j in owners)
        push!(rows, merge(spec, (
            count = length(unique_matched),
            near = unique_matched,
            nearest_tag = tag1,
            nearest_distance = d1,
            side_tags = (tag1, tag2),
            side_distances = (d1, d2),
            owners = owners,
            connected = connected,
        )))
    end

    counts = Dict{Int,Int}()
    for row in rows
        counts[row.count] = get(counts, row.count, 0) + 1
    end

    expected_targets = length(rows)
    expected_welds = expected_targets
    effective_welds = sum(max(row.count - 1, 0) for row in rows)
    bad = [row for row in rows if !row.connected]

    println("[contact weld audit]")
    println("    targets          : ", expected_targets)
    println("    expected welds   : ", expected_welds)
    println("    effective welds  : ", effective_welds)
    println("    capture tol      : ", capture_tol)
    println("    count histogram  : ", sort(collect(counts); by = first))
    println("    connected targets: ", count(row -> row.connected, rows))
    println("    bad targets      : ", length(bad))

    for row in bad[1:min(end, max_print)]
        @printf("    pair=%s layer=%d q=%d count=%d d=(%.4e, %.4e) tags=(%d,%d) owners=%s xyz=(%.6g, %.6g, %.6g)\n",
                string(row.pair), row.layer, row.q, row.count,
                row.side_distances[1], row.side_distances[2],
                row.side_tags[1], row.side_tags[2],
                string(sort(collect(row.owners))),
                row.xyz[1], row.xyz[2], row.xyz[3])
    end

    return (
        rows = rows,
        histogram = counts,
        expected_targets = expected_targets,
        expected_welds = expected_welds,
        effective_welds = effective_welds,
        bad = bad,
        capture_tol = capture_tol,
    )
end

function contact_weld_mapping(used::Vector{Int}, xyz_of_tag, p; owner_sets = nothing)
    parent = Dict(tag => tag for tag in used)
    rank = Dict(tag => 0 for tag in used)

    function find_root(tag)
        root = tag
        while parent[root] != root
            root = parent[root]
        end
        while parent[tag] != tag
            next_tag = parent[tag]
            parent[tag] = root
            tag = next_tag
        end
        return root
    end

    function union_tags!(a, b)
        ra = find_root(a)
        rb = find_root(b)
        ra == rb && return nothing
        if rank[ra] < rank[rb]
            parent[ra] = rb
        elseif rank[ra] > rank[rb]
            parent[rb] = ra
        else
            parent[rb] = ra
            rank[ra] += 1
        end
        return nothing
    end

    capture_tol = contact_weld_capture_tolerance(p)
    capture2 = capture_tol^2
    for spec in contact_weld_target_specs(p)
        if owner_sets === nothing
            near = Int[]
            tx, ty, tz = spec.xyz
            for tag in used
                x, y, z = xyz_of_tag(tag)
                d2 = (x - tx)^2 + (y - ty)^2 + (z - tz)^2
                d2 <= capture2 && push!(near, tag)
            end
            length(near) < 2 && continue
            first_tag = near[1]
            for tag in near[2:end]
                union_tags!(first_tag, tag)
            end
        else
            i, j = spec.pair
            tag1, d1 = nearest_tag_to_xyz(used, xyz_of_tag, spec.side_xyz[1],
                                          tag -> i in get(owner_sets, tag, Set{Int}()))
            tag2, d2 = nearest_tag_to_xyz(used, xyz_of_tag, spec.side_xyz[2],
                                          tag -> j in get(owner_sets, tag, Set{Int}()))
            (d1 <= capture_tol && d2 <= capture_tol) || continue
            tag1 != tag2 && union_tags!(tag1, tag2)
        end
    end

    groups = Dict{Int,Vector{Int}}()
    for tag in used
        root = find_root(tag)
        push!(get!(groups, root, Int[]), tag)
    end

    tag_to_new = Dict{Int,Int}()
    new_xyz = Vector{NTuple{3,Float64}}()
    for root in sort(collect(keys(groups)))
        tags = groups[root]
        sx = sy = sz = 0.0
        for tag in tags
            x, y, z = xyz_of_tag(tag)
            sx += x
            sy += y
            sz += z
        end
        n = length(tags)
        push!(new_xyz, (sx / n, sy / n, sz / n))
        idx = length(new_xyz)
        for tag in tags
            tag_to_new[tag] = idx
        end
    end

    n_welded = length(used) - length(new_xyz)
    return tag_to_new, new_xyz, n_welded, capture_tol
end

function compact_return_data(elements, p; back_surfs = nothing, front_surfs = nothing,
                             strand_vols = nothing,
                             audit_contact_welds::Bool = false)
    node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
    node_tags = Int.(node_tags)

    nodes_by_tag = Dict{Int,NTuple{3,Float64}}()
    for (i, tag) in enumerate(node_tags)
        nodes_by_tag[tag] = (
            raw_nodes[3i - 2],
            raw_nodes[3i - 1],
            raw_nodes[3i],
        )
    end

    raw_back, raw_front = if isnothing(back_surfs) || isnothing(front_surfs)
        back_phys = get_phys_tag_by_name(2, "BACK")
        front_phys = get_phys_tag_by_name(2, "FRONT")
        (
            sorted_section_nodes(Int.(gmsh.model.mesh.getNodesForPhysicalGroup(2, back_phys)[1]),
                                 nodes_by_tag, p; front=false),
            sorted_section_nodes(Int.(gmsh.model.mesh.getNodesForPhysicalGroup(2, front_phys)[1]),
                                 nodes_by_tag, p; front=true),
        )
    else
        sorted_paired_section_nodes(back_surfs, front_surfs, nodes_by_tag, p)
    end

    used = sort(unique(vec(elements)))
    owner_sets = strand_vols === nothing ? nothing : node_strand_membership(strand_vols)
    audit_contact_welds &&
        audit_contact_weld_targets(used, tag -> nodes_by_tag[tag], p;
                                   owner_sets = owner_sets)

    tag_to_new, new_xyz, n_welded, weld_tol =
        contact_weld_mapping(used, tag -> nodes_by_tag[tag], p;
                             owner_sets = owner_sets)
    n_unique = length(new_xyz)
    n_welded > 0 && @info "compact_return_data : welded $n_welded contact nodes (tol = $weld_tol)"

    compact_elements = reshape([tag_to_new[Int(tag)] for tag in vec(elements)], size(elements))
    nodes_xyz = zeros(Float64, n_unique, 3)
    for i in 1:n_unique
        nodes_xyz[i, 1] = new_xyz[i][1]
        nodes_xyz[i, 2] = new_xyz[i][2]
        nodes_xyz[i, 3] = new_xyz[i][3]
    end

    ind_BACK  = Int[]
    ind_FRONT = Int[]
    seen_B    = Set{Int}()
    seen_F    = Set{Int}()
    for (nb, nf) in zip(raw_back, raw_front)
        haskey(tag_to_new, nb) && haskey(tag_to_new, nf) || continue
        b = tag_to_new[nb]
        f = tag_to_new[nf]
        if !(b in seen_B) && !(f in seen_F)
            push!(ind_BACK, b);  push!(seen_B, b)
            push!(ind_FRONT, f); push!(seen_F, f)
        end
    end

    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK et FRONT n'ont pas le meme nombre de noeuds apres soudure")

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = Int[i for i in 1:n_unique if !(i in boundary)]

    return compact_elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function build_cable7_2d_section_model!(p)
    centers_data  = build_centers_data(p)
    contact_pairs = build_contact_pairs(centers_data, p["contact_tol"])

    strands         = []
    contact_markers = add_contact_seed_markers(centers_data, contact_pairs, p)
    contact_arc_points = add_contact_semicircle_markers(centers_data, contact_pairs, p)
    recombine_2d    = get(p, "recombine_2d", p["recombine"])

    for (i, (cx, cy, r_strand)) in enumerate(centers_data)
        rot_ang = i == 1 ? 0.0 : atan(cy, cx) + pi
        st = make_strand_ogrid(cx, cy, r_strand, p["core_factor"], p["mesh_h"];
                               rot_ang          = rot_ang,
                               outer_angles     = (0.0, pi/2, pi, 3pi/2),
                               outer_point_tags = nothing)
        apply_transfinite_and_recombine!(
            st, p["n_theta"], p["n_radial"], p["p_radial"];
            use_transfinite = p["use_transfinite"],
            recombine       = recombine_2d,
        )
        push!(strands, st)
    end

    gmsh.model.geo.synchronize()

    contact_refinement_points = vcat(contact_markers.sweep_points, contact_arc_points)
    set_contact_point_refinement_field!(p, contact_refinement_points)

    return (
        strands        = strands,
        contact_points = contact_markers.sweep_points,
        contact_arc_points = contact_arc_points,
        contact_pairs  = contact_pairs,
        contact_markers = contact_markers,
    )
end

function strand_id_by_node_tag(strands)
    owner = Dict{Int,Int}()
    for (sid, st) in enumerate(strands)
        for surf in st["surfs"]
            tags, _, _ = gmsh.model.mesh.getNodes(2, surf, true, false)
            for tag in Int.(tags)
                owner[tag] = sid
            end
        end
    end
    return owner
end

function extract_2d_triangles(element_order::Int)
    tri_type = element_symbol(:Tri, element_order)
    elem_code = GMSH_ELEM_CODE[tri_type]
    types, _, conn = gmsh.model.mesh.getElements(2, -1)
    idx = findfirst(==(elem_code), types)
    if isnothing(idx)
        error("Element $tri_type (Gmsh code $elem_code) not found.")
    end
    return reshape_elements(conn[idx], tri_type, element_order)
end

function extract_2d_quads(element_order::Int)
    quad_type = element_symbol(:Quad, element_order)
    elem_code = GMSH_ELEM_CODE[quad_type]
    types, _, conn = gmsh.model.mesh.getElements(2, -1)
    idx = findfirst(==(elem_code), types)
    if isnothing(idx)
        error("Element $quad_type (Gmsh code $elem_code) not found.")
    end
    return reshape_elements(conn[idx], quad_type, element_order)
end

function orientation_fixed_triangles(triangles, xy_by_tag)
    fixed = copy(triangles)
    for e in axes(fixed, 1)
        a, b, c = fixed[e, 1], fixed[e, 2], fixed[e, 3]
        xa, ya = xy_by_tag[a]
        xb, yb = xy_by_tag[b]
        xc, yc = xy_by_tag[c]
        area2 = (xb - xa) * (yc - ya) - (xc - xa) * (yb - ya)
        if area2 < 0.0
            fixed[e, 2], fixed[e, 3] = fixed[e, 3], fixed[e, 2]
        end
    end
    return fixed
end

function orientation_fixed_quads(quads, xy_by_tag)
    fixed = copy(quads)
    for e in axes(fixed, 1)
        q = fixed[e, :]
        area2 = 0.0
        for i in 1:4
            j = i == 4 ? 1 : i + 1
            xi, yi = xy_by_tag[q[i]]
            xj, yj = xy_by_tag[q[j]]
            area2 += xi * yj - xj * yi
        end
        if area2 < 0.0
            fixed[e, 2], fixed[e, 4] = fixed[e, 4], fixed[e, 2]
        end
    end
    return fixed
end

function sorted_base_nodes(base_ids, base_xy; digits::Int = 12)
    return sort(base_ids, by = i -> begin
        x, y = base_xy[i]
        (round(x, digits=digits), round(y, digits=digits))
    end)
end

function write_prism_inp(path, elements, nodes_xyz)
    isempty(path) && return nothing
    open(path, "w") do io
        println(io, "*Heading")
        println(io, " cable7 swept prism mesh")
        println(io, "*NODE")
        for i in axes(nodes_xyz, 1)
            println(io, i, ", ", nodes_xyz[i, 1], ", ", nodes_xyz[i, 2], ", ", nodes_xyz[i, 3])
        end
        println(io, "*ELEMENT, type=C3D6, ELSET=EALL")
        for e in axes(elements, 1)
            println(io, e, ", ", join(elements[e, :], ", "))
        end
    end
    return nothing
end

function write_tet4_inp(path, elements, nodes_xyz)
    isempty(path) && return nothing
    open(path, "w") do io
        println(io, "*Heading")
        println(io, " cable7 tetrahedral mesh")
        println(io, "*NODE")
        for i in axes(nodes_xyz, 1)
            println(io, i, ", ", nodes_xyz[i, 1], ", ", nodes_xyz[i, 2], ", ", nodes_xyz[i, 3])
        end
        println(io, "*ELEMENT, type=C3D4, ELSET=EALL")
        for e in axes(elements, 1)
            println(io, e, ", ", join(elements[e, :], ", "))
        end
    end
    return nothing
end

function write_hex8_inp(path, elements, nodes_xyz)
    isempty(path) && return nothing
    open(path, "w") do io
        println(io, "*Heading")
        println(io, " cable7 hexahedral mesh")
        println(io, "*NODE")
        for i in axes(nodes_xyz, 1)
            println(io, i, ", ", nodes_xyz[i, 1], ", ", nodes_xyz[i, 2], ", ", nodes_xyz[i, 3])
        end
        println(io, "*ELEMENT, type=C3D8, ELSET=EALL")
        for e in axes(elements, 1)
            println(io, e, ", ", join(elements[e, :], ", "))
        end
    end
    return nothing
end

function compact_manual_mesh(elements, nodes_xyz, raw_back, raw_front, p)
    used = sort(unique(vec(elements)))
    old_to_new, new_xyz, n_welded, weld_tol =
        contact_weld_mapping(used, i -> (nodes_xyz[i, 1], nodes_xyz[i, 2], nodes_xyz[i, 3]), p)
    n_welded > 0 && @info "compact_manual_mesh : welded $n_welded contact nodes (tol = $weld_tol)"

    compact_elements = reshape([old_to_new[Int(tag)] for tag in vec(elements)], size(elements))
    compact_nodes = zeros(Float64, length(new_xyz), 3)
    for i in eachindex(new_xyz)
        compact_nodes[i, 1] = new_xyz[i][1]
        compact_nodes[i, 2] = new_xyz[i][2]
        compact_nodes[i, 3] = new_xyz[i][3]
    end

    ind_BACK = Int[]
    ind_FRONT = Int[]
    seen_B = Set{Int}()
    seen_F = Set{Int}()
    for (nb, nf) in zip(raw_back, raw_front)
        haskey(old_to_new, nb) && haskey(old_to_new, nf) || continue
        b = old_to_new[nb]
        f = old_to_new[nf]
        if !(b in seen_B) && !(f in seen_F)
            push!(ind_BACK, b); push!(seen_B, b)
            push!(ind_FRONT, f); push!(seen_F, f)
        end
    end

    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK et FRONT n'ont pas le meme nombre de noeuds apres soudure")

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = Int[i for i in axes(compact_nodes, 1) if !(i in boundary)]

    return compact_elements, compact_nodes, ind_BACK, ind_FRONT, ind_I
end

function swept_layer_nodes(base_tags, xy_by_tag, p)
    nz = p["n_z_elems"]
    nb = length(base_tags)
    nodes = zeros(Float64, (nz + 1) * nb, 3)
    for layer in 0:nz
        frac = layer / max(1, nz)
        theta = frac * p["twist_angle"]
        c = cos(theta)
        s = sin(theta)
        z = frac * p["t"]
        for (i, tag) in enumerate(base_tags)
            x, y = xy_by_tag[tag]
            row = layer * nb + i
            nodes[row, 1] = c * x - s * y
            nodes[row, 2] = s * x + c * y
            nodes[row, 3] = z
        end
    end
    return nodes
end

function sweep_triangles_to_prisms(triangles, base_tags, p)
    tag_to_base = Dict(tag => i for (i, tag) in enumerate(base_tags))
    nb = length(base_tags)
    nz = p["n_z_elems"]
    prisms = Matrix{Int}(undef, nz * size(triangles, 1), 6)
    r = 1
    for layer in 0:(nz - 1)
        lo = layer * nb
        hi = (layer + 1) * nb
        for e in axes(triangles, 1)
            a = tag_to_base[triangles[e, 1]]
            b = tag_to_base[triangles[e, 2]]
            c = tag_to_base[triangles[e, 3]]
            prisms[r, :] .= (lo + a, lo + b, lo + c, hi + a, hi + b, hi + c)
            r += 1
        end
    end
    return prisms
end

function sweep_quads_to_hexes(quads, base_tags, p)
    tag_to_base = Dict(tag => i for (i, tag) in enumerate(base_tags))
    nb = length(base_tags)
    nz = p["n_z_elems"]
    hexes = Matrix{Int}(undef, nz * size(quads, 1), 8)
    r = 1
    for layer in 0:(nz - 1)
        lo = layer * nb
        hi = (layer + 1) * nb
        for e in axes(quads, 1)
            a = tag_to_base[quads[e, 1]]
            b = tag_to_base[quads[e, 2]]
            c = tag_to_base[quads[e, 3]]
            d = tag_to_base[quads[e, 4]]
            hexes[r, :] .= (lo + a, lo + b, lo + c, lo + d,
                            hi + a, hi + b, hi + c, hi + d)
            r += 1
        end
    end
    return hexes
end

function generate_swept_section_mesh(output_file, family::Symbol, p)
    p["n_z_elems"] > 0 || error("n_layers must be > 0")
    family == :Tet &&
        error("Tet4 must be generated by Gmsh 3D tetra meshing.")

    model_data = build_cable7_2d_section_model!(p)
    gmsh.model.mesh.generate(2)

    # Embed des points de contact APRÈS generate(2)
    embed_contact_seed_markers!(model_data.strands, build_centers_data(p),
                                model_data.contact_pairs, model_data.contact_markers)

    gmsh.model.mesh.setOrder(1)

    node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
    xy_by_tag = Dict{Int,Tuple{Float64,Float64}}()
    for (i, tag) in enumerate(Int.(node_tags))
        xy_by_tag[tag] = (raw_nodes[3i - 2], raw_nodes[3i - 1])
    end

    if family == :Hex
        quads = orientation_fixed_quads(extract_2d_quads(1), xy_by_tag)
        base_tags = sorted_base_nodes(sort(unique(vec(quads))), xy_by_tag)
        nodes_xyz = swept_layer_nodes(base_tags, xy_by_tag, p)
        elements = sweep_quads_to_hexes(quads, base_tags, p)
        raw_back = collect(1:length(base_tags))
        raw_front = collect((p["n_z_elems"] * length(base_tags) + 1):((p["n_z_elems"] + 1) * length(base_tags)))
        elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
            compact_manual_mesh(elements, nodes_xyz, raw_back, raw_front, p)
        write_hex8_inp(output_file, elements, nodes_xyz)
        return elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
    end

    triangles = orientation_fixed_triangles(extract_2d_triangles(1), xy_by_tag)
    base_tags = sorted_base_nodes(sort(unique(vec(triangles))), xy_by_tag)
    nodes_xyz = swept_layer_nodes(base_tags, xy_by_tag, p)
    prisms = sweep_triangles_to_prisms(triangles, base_tags, p)
    raw_back = collect(1:length(base_tags))
    raw_front = collect((p["n_z_elems"] * length(base_tags) + 1):((p["n_z_elems"] + 1) * length(base_tags)))

    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        compact_manual_mesh(prisms, nodes_xyz, raw_back, raw_front, p)
    write_prism_inp(output_file, elements, nodes_xyz)
    return elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function add_discrete_display_mesh!(elements, nodes_xyz, element_type::Symbol;
                                    name::AbstractString = string(element_type, "_SWEEP"))
    vol = gmsh.model.addDiscreteEntity(3)

    node_offset = Int(gmsh.model.mesh.getMaxNodeTag())
    elem_offset = Int(gmsh.model.mesh.getMaxElementTag())

    node_tags = collect((node_offset + 1):(node_offset + size(nodes_xyz, 1)))
    coords = vec(permutedims(nodes_xyz))
    gmsh.model.mesh.addNodes(3, vol, node_tags, coords)

    elem_tags = collect((elem_offset + 1):(elem_offset + size(elements, 1)))
    conn = vec(permutedims(elements .+ node_offset))
    gmsh.model.mesh.addElementsByType(vol, GMSH_ELEM_CODE[element_type], elem_tags, conn)

    pg = gmsh.model.addPhysicalGroup(3, [vol])
    gmsh.model.setPhysicalName(3, pg, name)
    return vol
end

add_prism_display_mesh!(elements, nodes_xyz) =
    add_discrete_display_mesh!(elements, nodes_xyz, :Pri6; name = "PRI6_SWEEP")

function configure_mesh_options!(p)
    recombine_2d = get(p, "recombine_2d", p["recombine"])
    gmsh.option.setNumber("Mesh.ElementOrder", p["element_order"])
    gmsh.option.setNumber("Mesh.RecombineAll", recombine_2d ? 1 : 0)
    gmsh.option.setNumber("Mesh.MeshSizeMin", p["mesh_contact_h"])
    gmsh.option.setNumber("Mesh.MeshSizeMax", p["mesh_h"])
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    return nothing
end

# =============================================================================
# CORRECTIF PRINCIPAL : build_cable7_quad_contact_model!
# Flux : géométrie propre → extrusion → synchronize → generate(3)
# Les points de contact sont embed APRÈS generate(2) interne à generate(3)
# via le mécanisme de background mesh uniquement (pas d'embed géométrique)
# =============================================================================
function build_cable7_quad_contact_model!(p)
    centers_data  = build_centers_data(p)
    contact_pairs = build_contact_pairs(centers_data, p["contact_tol"])

    strands            = []
    contact_markers    = add_contact_seed_markers(centers_data, contact_pairs, p)
    contact_arc_points = add_contact_semicircle_markers(centers_data, contact_pairs, p)

    recombine_2d = get(p, "recombine_2d", p["recombine"])
    recombine_3d = get(p, "recombine_3d", p["recombine"])

    #  1. Géométrie : cercles parfaits, SANS outer_point_tags
    for (i, (cx, cy, r_strand)) in enumerate(centers_data)
        rot_ang = i == 1 ? 0.0 : atan(cy, cx) + pi
        st = make_strand_ogrid(cx, cy, r_strand, p["core_factor"], p["mesh_h"];
                               rot_ang          = rot_ang,
                               outer_angles     = (0.0, pi/2, pi, 3pi/2),
                               outer_point_tags = nothing)
        apply_transfinite_and_recombine!(
            st, p["n_theta"], p["n_radial"], p["p_radial"];
            use_transfinite = p["use_transfinite"],
            recombine       = recombine_2d,
        )
        push!(strands, st)
    end

    gmsh.model.geo.synchronize()

    #  2. Sweep des points de contact pour les courbes de raffinement 3D
    #       Ces points sont indépendants de la géométrie des fils
    contact_refinement_points = vcat(contact_markers.sweep_points, contact_arc_points)
    contact_curves = sweep_contact_markers(contact_refinement_points, p)

    #  3. Extrusion des surfaces (géométrie propre)
    back_surfs  = Int[]
    front_surfs = Int[]
    strand_vols = Vector{Vector{Int}}()
    helical_mode = abs(p["twist_angle"]) > 1.0e-14

    for st in strands
        vols_i = Int[]
        for surf in st["surfs"]
            push!(back_surfs, surf)
            if helical_mode
                out = gmsh.model.geo.twist(
                    [(2, surf)],
                    0.0, 0.0, 0.0,
                    0.0, 0.0, p["t"],
                    0.0, 0.0, 1.0,
                    p["twist_angle"],
                    [p["n_z_elems"]],
                    [1.0],
                    recombine_3d,
                )
            else
                out = gmsh.model.geo.extrude(
                    [(2, surf)],
                    0.0, 0.0, p["t"],
                    [p["n_z_elems"]],
                    [1.0],
                    recombine_3d,
                )
            end
            push!(front_surfs, out[1][2])
            push!(vols_i,      out[2][2])
        end
        push!(strand_vols, vols_i)
    end

    gmsh.model.geo.synchronize()

    #  4. Groupes physiques
    for (i, vols_i) in enumerate(strand_vols)
        pg   = gmsh.model.addPhysicalGroup(3, vols_i)
        name = i == 1 ? "CORE" : "OUTER_STRAND_$(i - 1)"
        gmsh.model.setPhysicalName(3, pg, name)
    end

    pg_back = gmsh.model.addPhysicalGroup(2, back_surfs)
    gmsh.model.setPhysicalName(2, pg_back, "BACK")
    pg_front = gmsh.model.addPhysicalGroup(2, front_surfs)
    gmsh.model.setPhysicalName(2, pg_front, "FRONT")

    if !isempty(contact_curves)
        pgc = gmsh.model.addPhysicalGroup(1, contact_curves)
        gmsh.model.setPhysicalName(1, pgc, "CONTACT_LINES")
    end

    #  5. Champ de raffinement basé sur les courbes 3D
    set_contact_refinement_field!(p, contact_curves)

    return (
        back           = back_surfs,
        front          = front_surfs,
        contact_curves = contact_curves,
        strand_vols    = strand_vols,
        strands        = strands,
        contact_markers = contact_markers,
        centers_data   = centers_data,
        contact_pairs  = contact_pairs,
    )
end

function generate_cable_mesh_and_retrieve_wfem_data(
    output_file, element_type, element_order;
    n_layers::Int = 1,
    n_cyl::Int = 7,
    show_gui::Bool = false,
    alpha_deg::Union{Nothing,Real} = nothing,
    cable_thickness::Union{Nothing,Real} = nothing,
    r_center::Union{Nothing,Real} = nothing,
    r_outer::Union{Nothing,Real} = nothing,
    helix_radius::Union{Nothing,Real} = nothing,
    R1::Float64 = 2.5e-3, R2::Float64 = 2.5e-3,
    mesh_contact_h::Float64 = R1 / 100.0,
    mesh_h::Float64 = R1 / 8.0,
    contact_half_width::Union{Nothing,Real} = nothing,
    contact_nodes::Union{Nothing,Int} = nothing,
    field_sampling::Union{Nothing,Int} = nothing,
    audit_contact_welds::Bool = false,)
    n_cyl == 7 || error("cable7_contact only supports n_cyl = 7")

    R1_eff = r_center === nothing ? R1 : Float64(r_center)
    R2_eff = r_outer === nothing ? R2 : Float64(r_outer)
    p = get_params(alpha_deg, R1_eff, R2_eff, n_layers,
                   mesh_contact_h, mesh_h, element_order, show_gui)

    if helix_radius !== nothing
        helix_radius > 0 || error("helix_radius must be > 0.")
        p["helix_radius"] = Float64(helix_radius)
        alpha = deg2rad(p["alpha_deg"])
        abs(cos(alpha)) > 1e-10 || error("alpha_deg = 90 is singular.")
        parallel_case = abs(alpha) <= 1e-14
        p["p2"] = parallel_case ? Inf : 2π * p["helix_radius"] / tan(alpha)
    end
    if cable_thickness !== nothing
        cable_thickness > 0 || error("cable_thickness must be > 0.")
        p["t"] = Float64(cable_thickness)
    end
    if field_sampling !== nothing
        field_sampling > 0 || error("field_sampling must be > 0.")
        p["field_sampling"] = field_sampling
    end
    if contact_half_width !== nothing
        contact_half_width >= 0 || error("contact_half_width must be >= 0.")
        p["contact_half_width"] = Float64(contact_half_width)
    else
        p["contact_half_width"] = Float64(mesh_contact_h)
    end
    if contact_nodes !== nothing
        contact_nodes > 0 || error("contact_nodes must be > 0.")
    end
    p["contact_nodes"] = contact_nodes
    update_contact_refinement_params!(p)
    p["twist_angle"] = isfinite(p["p2"]) ? (p["t"] / p["p2"]) * 2π : 0.0

    family = get_element_family(element_type)

    if family in (:Tet, :Pri, :Hex) && element_order != 1
        error("Only linear elements supported.")
    end
    p["recombine_2d"] = family == :Hex
    p["recombine_3d"] = family == :Hex || family == :Pri
    p["recombine"]    = p["recombine_2d"]

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", p["terminal"])
    gmsh.model.add("cable7_contact")
    configure_mesh_options!(p)

    model_data = build_cable7_quad_contact_model!(p)

    # generate(3) lance d'abord le maillage 2D puis le 3D
    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.setOrder(p["element_order"])

    if !isempty(output_file)
        gmsh.write(output_file)
    end

    elements = extract_volume_elements(element_type, element_order)
    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
    compact_return_data(elements, p;
                        back_surfs  = model_data.back,
                        front_surfs = model_data.front,
                        strand_vols = model_data.strand_vols,
                        audit_contact_welds = audit_contact_welds)
    show_gui && gmsh.fltk.run()
    gmsh.finalize()

    return elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

# =============================================================================
# MAIN
# =============================================================================

# include(joinpath(@__DIR__, "Example", "code", "mesh", "heat_exchanger_tube_mesh.jl"))

# generate_cable_mesh_and_retrieve_wfem_data(
#     "", :Pri6, 1;
#     n_layers = 2,
#     n_cyl = 7,
#     show_gui = true,
#     alpha_deg = 0,
#     cable_thickness = 1e-3,
# );


# generate_cable_mesh_and_retrieve_wfem_data(
#     "", :Tet4, 1;
#     n_layers = 15,
#     n_cyl = 7,
#     show_gui = true,
#     alpha_deg = 7.9,
# );
