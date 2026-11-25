using Gmsh: gmsh
using Printf: @printf

# Shared gmsh extraction helpers: element_symbol, extract_volume_elements.
include(joinpath(@__DIR__, "gmsh_extract.jl"))

const DEFAULT_OUTPUT_DIR = @__DIR__

Base.@kwdef mutable struct HeatExchangerTubeParams
    # Defauts = geometrie INFEREE par calibration de la branche TORSION sur
    # l'article (Gavilan Rojas JSV2024, Fig.4b) ; le papier ne publie pas ses
    # cotes. Caler la torsion aligne aussi ~les autres branches propagatives.
    # Materiau : aluminium E=69 GPa, nu=0.35, rho=2700, eta=0.001.
    cell_length::Float64 = 5.0e-3        # d (longueur de cellule, fixe par l'article)
    tube_inner_radius::Float64 = 7.2e-3
    tube_outer_radius::Float64 = 9.6e-3  # paroi 2.4 mm
    n_u_fins::Int = 5                    # symetrie cyclique C5
    fin_height::Float64 = 14.9e-3        # longueur des jambes du U
    fin_gap::Float64 = 2.4e-3
    fin_coverage::Float64 = 0.5          # span angulaire : 2a = 2pi*cov/n_u_fins
    t::Float64 = 0.86e-3                 # epaisseur tole U
    mesh_h::Float64 = 1.2e-3             # ~n=1470 DOF interface a cette echelle
    mesh_h_max::Float64 = 3.8e-3        # maillage gradue (bulk/z plus grossier)
    n_z_elems::Int = 0
    element_type::Symbol = :Tet10
    element_order::Int = 2
    show_gui::Bool = false
    # gmsh Mesh.HighOrderOptimize. The optimizer can hard-abort the whole
    # process (std::terminate, "ScaledJac") on slender-fin geometries; 0 places
    # quadratic nodes without optimization (validate physics anchors after).
    ho_optimize::Int = 0
    msh_name::String = "heat_exchanger_tube.msh"
    inp_name::String = "heat_exchanger_tube.inp"
end

Base.@kwdef mutable struct HeatExchangerUFinParams
    cell_length::Float64 = 5.0e-3
    tube_outer_radius::Float64 = 9.6e-3   # cf. defauts calibres ci-dessus
    fin_height::Float64 = 14.9e-3
    fin_gap::Float64 = 2.4e-3
    u_angle::Float64 = 0.0
    exact_u_angle::Bool = false
    t::Float64 = 0.86e-3
    mesh_h::Float64 = 1.2e-3
    mesh_h_max::Float64 = 3.8e-3
    n_z_elems::Int = 0
    element_type::Symbol = :Tet10
    element_order::Int = 2
    show_gui::Bool = false
end

function validate_params(p::HeatExchangerTubeParams)
    p.cell_length > 0 || error("cell_length must be positive.")
    p.tube_inner_radius > 0 || error("tube_inner_radius must be positive.")
    p.tube_outer_radius > p.tube_inner_radius ||
        error("tube_outer_radius must be larger than tube_inner_radius.")
    p.n_u_fins >= 0 || error("n_u_fins must be non-negative.")
    p.fin_height > 0 || error("fin_height must be positive.")
    p.fin_gap > 0 || error("fin_gap must be positive.")
    p.fin_coverage > 0 || error("fin_coverage must be positive.")
    p.fin_coverage < 1 || error("fin_coverage must be smaller than 1.")
    p.t > 0 || error("t must be positive.")
    fp = u_fin_params(p)
    validate_u_fin_span(fp)
    p.n_u_fins == 0 || u_fin_half_angle(fp) < pi / p.n_u_fins ||
        error("U fins overlap around the tube; reduce fin_gap/t or n_u_fins.")
    p.mesh_h > 0 || error("mesh_h must be positive.")
    p.n_z_elems >= 0 || error("n_z_elems must be non-negative.")
    p.element_order >= 1 || error("element_order must be at least 1.")
    family = get_element_family(p.element_type)
    family in (:Tet, :Pri) || error("Only :Tet* and :Pri* element types are supported.")
    expected = element_symbol(family, p.element_order)
    if p.element_type != family && p.element_type != expected
        error("element_type=$(p.element_type) is not compatible with element_order=$(p.element_order). Expected $expected.")
    end
    (family == :Tet || (family == :Pri && p.element_order == 1)) ||
        error("Prism meshes are currently supported as linear Pri6 only.")
    p.element_type = expected
    return p
end

function validate_params(p::HeatExchangerUFinParams)
    p.cell_length > 0 || error("cell_length must be positive.")
    p.tube_outer_radius > 0 || error("tube_outer_radius must be positive.")
    p.fin_height > 0 || error("fin_height must be positive.")
    p.fin_gap > 0 || error("fin_gap must be positive.")
    p.u_angle >= 0 || error("u_angle must be non-negative.")
    p.t > 0 || error("t must be positive.")
    validate_u_fin_span(p)
    u_fin_half_angle(p) < pi / 2 ||
        error("fin_gap + 2t is too large for tube_outer_radius; use a smaller U span.")
    p.mesh_h > 0 || error("mesh_h must be positive.")
    p.n_z_elems >= 0 || error("n_z_elems must be non-negative.")
    p.element_order >= 1 || error("element_order must be at least 1.")
    family = get_element_family(p.element_type)
    family in (:Tet, :Pri) || error("Only :Tet* and :Pri* element types are supported.")
    expected = element_symbol(family, p.element_order)
    if p.element_type != family && p.element_type != expected
        error("element_type=$(p.element_type) is not compatible with element_order=$(p.element_order). Expected $expected.")
    end
    (family == :Tet || (family == :Pri && p.element_order == 1)) ||
        error("Prism meshes are currently supported as linear Pri6 only.")
    p.element_type = expected
    return p
end

function u_fin_params(p::HeatExchangerTubeParams)
    u_angle = p.n_u_fins > 0 ? 2pi * p.fin_coverage / p.n_u_fins : 0.0
    return HeatExchangerUFinParams(
        cell_length = p.cell_length,
        tube_outer_radius = p.tube_outer_radius,
        fin_height = p.fin_height,
        fin_gap = p.fin_gap,
        u_angle = u_angle,
        exact_u_angle = p.n_u_fins > 0,
        t = p.t,
        mesh_h = p.mesh_h,
        mesh_h_max = p.mesh_h_max,
        n_z_elems = p.n_z_elems,
        element_type = p.element_type,
        element_order = p.element_order,
        show_gui = p.show_gui,
    )
end

function build_geometry!(p::HeatExchangerTubeParams)
    occ = gmsh.model.occ
    d = p.cell_length
    epsz = max(1e-7, 0.01 * d)

    outer = occ.addCylinder(0.0, 0.0, 0.0, 0.0, 0.0, d, p.tube_outer_radius)
    inner = occ.addCylinder(0.0, 0.0, -epsz, 0.0, 0.0, d + 2epsz, p.tube_inner_radius)
    tube, _ = occ.cut([(3, outer)], [(3, inner)])
    isempty(tube) && error("Tube boolean cut failed.")

    fins = build_u_fins_geometry!(p)
    if !isempty(fins)
        tube, _ = occ.fragment(tube, fins)
        isempty(tube) && error("Tube/U-fin boolean fragment failed.")
    end

    occ.synchronize()
    return tube
end

function build_section_geometry!(p::HeatExchangerTubeParams)
    occ = gmsh.model.occ
    outer = occ.addDisk(0.0, 0.0, 0.0, p.tube_outer_radius, p.tube_outer_radius)
    inner = occ.addDisk(0.0, 0.0, 0.0, p.tube_inner_radius, p.tube_inner_radius)
    tube, _ = occ.cut([(2, outer)], [(2, inner)])
    isempty(tube) && error("Tube section boolean cut failed.")

    fins = build_u_fins_section_geometry!(p)
    if !isempty(fins)
        tube, _ = occ.fragment(tube, fins)
        isempty(tube) && error("Tube/U-fin section boolean fragment failed.")
    end

    occ.synchronize()
    return tube
end

function u_fin_half_angle(p::HeatExchangerUFinParams)
    if p.exact_u_angle && p.u_angle > 0
        return 0.5 * p.u_angle
    end
    gap_angle = (p.fin_gap + 2 * p.t) / (p.tube_outer_radius + p.t)
    return 0.5 * max(gap_angle, p.u_angle)
end

function validate_u_fin_span(p::HeatExchangerUFinParams)
    if p.exact_u_angle && p.u_angle > 0
        min_angle = p.t / (p.tube_outer_radius + p.t)
        p.u_angle > min_angle ||
            error("U angular sector is too small for thickness t; reduce t or n_u_fins.")
    end
    return nothing
end

function effective_u_clear_gap(p::HeatExchangerUFinParams)
    angle = 2 * u_fin_half_angle(p)
    return max((p.tube_outer_radius + p.t) * angle - 2 * p.t, 0.0)
end

function add_occ_point_xy!(x::Real, y::Real)
    occ = gmsh.model.occ
    return occ.addPoint(Float64(x), Float64(y), 0.0)
end

function polar_xy(r::Real, theta::Real)
    return (Float64(r) * cos(theta), Float64(r) * sin(theta))
end

function add_polygon_surface!(points)
    occ = gmsh.model.occ
    point_tags = [add_occ_point_xy!(x, y) for (x, y) in points]
    lines = Int32[]
    for i in eachindex(point_tags)
        j = i == lastindex(point_tags) ? firstindex(point_tags) : i + 1
        push!(lines, occ.addLine(point_tags[i], point_tags[j]))
    end
    loop = occ.addCurveLoop(lines)
    return occ.addPlaneSurface([loop])
end

function add_curved_u_base_surface!(p::HeatExchangerUFinParams)
    occ = gmsh.model.occ
    rin = p.tube_outer_radius
    rout = p.tube_outer_radius + p.t
    a = u_fin_half_angle(p)

    center = occ.addPoint(0.0, 0.0, 0.0)
    pi0 = add_occ_point_xy!(polar_xy(rin, -a)...)
    po0 = add_occ_point_xy!(polar_xy(rout, -a)...)
    po1 = add_occ_point_xy!(polar_xy(rout, a)...)
    pi1 = add_occ_point_xy!(polar_xy(rin, a)...)

    l0 = occ.addLine(pi0, po0)
    outer = occ.addCircleArc(po0, center, po1)
    l1 = occ.addLine(po1, pi1)
    inner = occ.addCircleArc(pi1, center, pi0)
    loop = occ.addCurveLoop([l0, outer, l1, inner])
    return occ.addPlaneSurface([loop])
end

function add_radial_u_leg_surface!(p::HeatExchangerUFinParams, theta::Real)
    rin = p.tube_outer_radius
    rout = p.tube_outer_radius + p.t + p.fin_height
    c = cos(theta)
    s = sin(theta)
    ux, uy = c, s
    vx, vy = -s, c
    hw = 0.5 * p.t

    points = [
        (rin * ux - hw * vx, rin * uy - hw * vy),
        (rout * ux - hw * vx, rout * uy - hw * vy),
        (rout * ux + hw * vx, rout * uy + hw * vy),
        (rin * ux + hw * vx, rin * uy + hw * vy),
    ]
    return add_polygon_surface!(points)
end

function build_u_fin_section_geometry!(p::HeatExchangerUFinParams)
    occ = gmsh.model.occ
    a = u_fin_half_angle(p)
    leg_delta = p.t / (p.tube_outer_radius + p.t)
    left_angle = -a + 0.5 * leg_delta
    right_angle = a - 0.5 * leg_delta

    base = add_curved_u_base_surface!(p)
    left_leg = add_radial_u_leg_surface!(p, left_angle)
    right_leg = add_radial_u_leg_surface!(p, right_angle)
    section, _ = occ.fuse([(2, base)], [(2, left_leg), (2, right_leg)])
    isempty(section) && error("U-fin section boolean fuse failed.")

    occ.synchronize()
    return section
end

function build_u_fins_section_geometry!(p::HeatExchangerTubeParams)
    occ = gmsh.model.occ
    fins = Tuple{Int32,Int32}[]
    p.n_u_fins == 0 && return fins

    fp = u_fin_params(p)
    for i in 0:(p.n_u_fins - 1)
        section = build_u_fin_section_geometry!(fp)
        angle = 2pi * i / p.n_u_fins
        angle != 0.0 && occ.rotate(section, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, angle)
        append!(fins, section)
    end
    return fins
end

function build_u_fin_geometry!(p::HeatExchangerUFinParams)
    occ = gmsh.model.occ
    section = build_u_fin_section_geometry!(p)
    out = occ.extrude(section, 0.0, 0.0, p.cell_length)
    solid = Tuple{Int32,Int32}[(dim, tag) for (dim, tag) in out if dim == 3]
    isempty(solid) && error("U-fin extrusion failed.")

    occ.synchronize()
    return solid
end

function build_u_fins_geometry!(p::HeatExchangerTubeParams)
    occ = gmsh.model.occ
    fins = Tuple{Int32,Int32}[]
    p.n_u_fins == 0 && return fins

    fp = u_fin_params(p)
    for i in 0:(p.n_u_fins - 1)
        solid = build_u_fin_geometry!(fp)
        angle = 2pi * i / p.n_u_fins
        angle != 0.0 && occ.rotate(solid, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, angle)
        append!(fins, solid)
    end
    return fins
end

function surface_signature(tag::Integer)
    occ = gmsh.model.occ
    cx, cy, cz = occ.getCenterOfMass(2, tag)
    area = occ.getMass(2, tag)
    return (cx, cy, cz, area)
end

function z_surfaces(z::Real; tol::Real)
    out = Int[]
    for (dim, tag) in gmsh.model.occ.getEntities(2)
        dim == 2 || continue
        _, _, cz, area = surface_signature(tag)
        if abs(cz - z) <= tol && area > tol^2
            push!(out, Int(tag))
        end
    end
    return sort(out, by = t -> begin
        cx, cy, _, area = surface_signature(t)
        (round(area; digits=15), round(cx; digits=15), round(cy; digits=15))
    end)
end

function inner_tube_surfaces(p::HeatExchangerTubeParams)
    occ = gmsh.model.occ
    tol = max(1e-8, 0.05 * p.mesh_h)
    rin = p.tube_inner_radius
    out = Int[]
    for (dim, tag) in occ.getEntities(2)
        dim == 2 || continue
        xmin, ymin, zmin, xmax, ymax, zmax = occ.getBoundingBox(2, tag)
        _, _, cz, area = surface_signature(tag)
        radial_extent = max(abs(xmin), abs(ymin), abs(xmax), abs(ymax))
        if abs(cz - p.cell_length / 2) < p.cell_length / 4 &&
           abs(radial_extent - rin) < 0.25 * p.mesh_h &&
           zmin <= tol && zmax >= p.cell_length - tol &&
           area > tol^2
            push!(out, Int(tag))
        end
    end
    return sort(out)
end

function add_physical_groups!(p::HeatExchangerTubeParams, solid)
    tol = max(1e-8, 0.05 * p.mesh_h)
    volume_tags = Int[tag for (dim, tag) in solid if dim == 3]
    isempty(volume_tags) && error("No 3D volume found after boolean operations.")

    back = z_surfaces(0.0; tol = tol)
    front = z_surfaces(p.cell_length; tol = tol)
    inner = inner_tube_surfaces(p)
    isempty(back) && error("Could not identify BACK interface surfaces.")
    isempty(front) && error("Could not identify FRONT interface surfaces.")

    pg_solid = gmsh.model.addPhysicalGroup(3, volume_tags)
    gmsh.model.setPhysicalName(3, pg_solid, "SOLID_ALUMINUM")

    pg_back = gmsh.model.addPhysicalGroup(2, back)
    gmsh.model.setPhysicalName(2, pg_back, "BACK")

    pg_front = gmsh.model.addPhysicalGroup(2, front)
    gmsh.model.setPhysicalName(2, pg_front, "FRONT")

    if !isempty(inner)
        pg_inner = gmsh.model.addPhysicalGroup(2, inner)
        gmsh.model.setPhysicalName(2, pg_inner, "INNER_TUBE")
    end

    return (volume_tags = volume_tags, back = back, front = front)
end

function add_u_fin_physical_groups!(p::HeatExchangerUFinParams, solid)
    tol = max(1e-8, 0.05 * p.mesh_h)
    volume_tags = Int[tag for (dim, tag) in solid if dim == 3]
    isempty(volume_tags) && error("No 3D volume found for the U fin.")

    back = z_surfaces(0.0; tol = tol)
    front = z_surfaces(p.cell_length; tol = tol)
    isempty(back) && error("Could not identify BACK interface surfaces.")
    isempty(front) && error("Could not identify FRONT interface surfaces.")

    pg_solid = gmsh.model.addPhysicalGroup(3, volume_tags)
    gmsh.model.setPhysicalName(3, pg_solid, "SOLID_ALUMINUM")

    pg_back = gmsh.model.addPhysicalGroup(2, back)
    gmsh.model.setPhysicalName(2, pg_back, "BACK")

    pg_front = gmsh.model.addPhysicalGroup(2, front)
    gmsh.model.setPhysicalName(2, pg_front, "FRONT")

    return (volume_tags = volume_tags, back = back, front = front)
end

function set_periodic_interfaces!(p, groups)
    length(groups.back) == length(groups.front) ||
        error("BACK and FRONT must have the same number of surfaces.")

    # Gmsh expects the affine map from master (BACK) to slave (FRONT).
    transform = [
        1.0, 0.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,
        0.0, 0.0, 1.0, p.cell_length,
        0.0, 0.0, 0.0, 1.0,
    ]

    gmsh.model.mesh.setPeriodic(2, groups.front, groups.back, transform)
    return true
end

function configure_mesh!(p)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.ElementOrder", p.element_order)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)
    max_size = p.mesh_h_max > 0 ? p.mesh_h_max : p.mesh_h
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.55 * p.mesh_h)
    gmsh.option.setNumber("Mesh.MeshSizeMax", max_size)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 20)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    ho = hasproperty(p, :ho_optimize) ? p.ho_optimize : 1
    gmsh.option.setNumber("Mesh.HighOrderOptimize", ho)
    return nothing
end

function heat_nodes_by_tag()
    node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
    node_tags = Int.(node_tags)

    out = Dict{Int,NTuple{3,Float64}}()
    for (i, tag) in enumerate(node_tags)
        out[tag] = (
            raw_nodes[3i - 2],
            raw_nodes[3i - 1],
            raw_nodes[3i],
        )
    end
    return out
end

function heat_surface_mesh_nodes(surface_tag::Int)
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

function heat_sorted_section_nodes(ids, node_xyz; digits::Int = 12)
    return sort(Int.(ids), by = tag -> begin
        x, y, _ = node_xyz[tag]
        (round(x; digits = digits), round(y; digits = digits), tag)
    end)
end

function heat_compact_return_data(elements::Matrix{Int}, groups; digits::Int = 12)
    node_xyz = heat_nodes_by_tag()

    raw_back = Int[]
    raw_front = Int[]
    seen_back = Set{Int}()
    seen_front = Set{Int}()

    for (back_surf, front_surf) in zip(groups.back, groups.front)
        back_sorted = heat_sorted_section_nodes(
            heat_surface_mesh_nodes(back_surf), node_xyz; digits = digits
        )
        front_sorted = heat_sorted_section_nodes(
            heat_surface_mesh_nodes(front_surf), node_xyz; digits = digits
        )
        length(back_sorted) == length(front_sorted) ||
            error("BACK/FRONT node counts differ on surfaces $back_surf/$front_surf.")

        for (nb, nf) in zip(back_sorted, front_sorted)
            if !(nb in seen_back) && !(nf in seen_front)
                push!(raw_back, nb); push!(seen_back, nb)
                push!(raw_front, nf); push!(seen_front, nf)
            end
        end
    end

    used = sort(unique(vec(elements)))
    tag_to_new = Dict(tag => i for (i, tag) in enumerate(used))

    compact_elements = reshape([tag_to_new[Int(tag)] for tag in vec(elements)],
                               size(elements))
    nodes_xyz = zeros(Float64, length(used), 3)
    for (i, tag) in enumerate(used)
        x, y, z = node_xyz[tag]
        nodes_xyz[i, 1] = x
        nodes_xyz[i, 2] = y
        nodes_xyz[i, 3] = z
    end

    ind_BACK = Int[]
    ind_FRONT = Int[]
    seen_B = Set{Int}()
    seen_F = Set{Int}()
    for (nb, nf) in zip(raw_back, raw_front)
        haskey(tag_to_new, nb) && haskey(tag_to_new, nf) ||
            error("BACK/FRONT node is not used by volume elements.")
        b = tag_to_new[nb]
        f = tag_to_new[nf]
        if !(b in seen_B) && !(f in seen_F)
            push!(ind_BACK, b); push!(seen_B, b)
            push!(ind_FRONT, f); push!(seen_F, f)
        end
    end

    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK/FRONT compact node counts differ.")

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = Int[i for i in axes(nodes_xyz, 1) if !(i in boundary)]

    return compact_elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function heat_extract_2d_triangles(element_order::Int)
    tri_type = element_symbol(:Tri, element_order)
    elem_code = GMSH_ELEM_CODE[tri_type]
    types, _, conn = gmsh.model.mesh.getElements(2, -1)
    idx = findfirst(==(elem_code), types)
    isnothing(idx) &&
        error("Element $tri_type (Gmsh code $elem_code) not found.")
    return reshape_elements(conn[idx], tri_type, element_order)
end

function heat_orientation_fixed_triangles(triangles, xy_by_tag)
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

function heat_sorted_base_nodes(base_ids, xy_by_tag; digits::Int = 12)
    return sort(base_ids, by = tag -> begin
        x, y = xy_by_tag[tag]
        (round(x; digits = digits), round(y; digits = digits), tag)
    end)
end

function heat_axial_element_count(p)
    p.n_z_elems > 0 && return p.n_z_elems
    return max(1, ceil(Int, p.cell_length / p.mesh_h))
end

function heat_swept_layer_nodes(base_tags, xy_by_tag, p)
    nz = heat_axial_element_count(p)
    nb = length(base_tags)
    nodes = zeros(Float64, (nz + 1) * nb, 3)
    for layer in 0:nz
        z = p.cell_length * layer / nz
        for (i, tag) in enumerate(base_tags)
            x, y = xy_by_tag[tag]
            row = layer * nb + i
            nodes[row, 1] = x
            nodes[row, 2] = y
            nodes[row, 3] = z
        end
    end
    return nodes
end

function heat_sweep_triangles_to_prisms(triangles, base_tags, p)
    tag_to_base = Dict(tag => i for (i, tag) in enumerate(base_tags))
    nb = length(base_tags)
    nz = heat_axial_element_count(p)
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

function heat_compact_manual_mesh(elements, nodes_xyz, raw_back, raw_front)
    used = sort(unique(vec(elements)))
    tag_to_new = Dict(tag => i for (i, tag) in enumerate(used))

    compact_elements = reshape([tag_to_new[Int(tag)] for tag in vec(elements)],
                               size(elements))
    compact_nodes = zeros(Float64, length(used), 3)
    for (i, tag) in enumerate(used)
        compact_nodes[i, 1] = nodes_xyz[tag, 1]
        compact_nodes[i, 2] = nodes_xyz[tag, 2]
        compact_nodes[i, 3] = nodes_xyz[tag, 3]
    end

    ind_BACK = Int[]
    ind_FRONT = Int[]
    seen_B = Set{Int}()
    seen_F = Set{Int}()
    for (nb, nf) in zip(raw_back, raw_front)
        haskey(tag_to_new, nb) && haskey(tag_to_new, nf) ||
            error("BACK/FRONT node is not used by prism elements.")
        b = tag_to_new[nb]
        f = tag_to_new[nf]
        if !(b in seen_B) && !(f in seen_F)
            push!(ind_BACK, b); push!(seen_B, b)
            push!(ind_FRONT, f); push!(seen_F, f)
        end
    end

    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK/FRONT compact node counts differ.")

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = Int[i for i in axes(compact_nodes, 1) if !(i in boundary)]

    return compact_elements, compact_nodes, ind_BACK, ind_FRONT, ind_I
end

function heat_write_prism_inp(path::AbstractString, elements, nodes_xyz)
    isempty(path) && return nothing
    open(path, "w") do io
        println(io, "*Heading")
        println(io, " heat exchanger swept prism mesh")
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

function heat_add_discrete_display_mesh!(elements, nodes_xyz, element_type::Symbol)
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
    gmsh.model.setPhysicalName(3, pg, "SOLID_ALUMINUM")
    return vol
end

function mesh_counts(groups)
    node_tags, _, _ = gmsh.model.mesh.getNodes()
    types, element_tags, _ = gmsh.model.mesh.getElements(3, -1)
    n_elements = sum(length(tags) for tags in element_tags)
    back_nodes = unique(Int.(gmsh.model.mesh.getNodes(2, groups.back[1], true, false)[1]))
    front_nodes = unique(Int.(gmsh.model.mesh.getNodes(2, groups.front[1], true, false)[1]))
    for tag in groups.back[2:end]
        append!(back_nodes, Int.(gmsh.model.mesh.getNodes(2, tag, true, false)[1]))
    end
    for tag in groups.front[2:end]
        append!(front_nodes, Int.(gmsh.model.mesh.getNodes(2, tag, true, false)[1]))
    end
    return (
        n_nodes = length(node_tags),
        n_elements = n_elements,
        element_types = Int.(types),
        n_back_nodes = length(unique(back_nodes)),
        n_front_nodes = length(unique(front_nodes)),
    )
end

function write_metadata(path::AbstractString, p::HeatExchangerTubeParams,
                        back_surface_count::Integer, front_surface_count::Integer,
                        periodic_ok, counts)
    isempty(path) && return nothing
    open(path, "w") do io
        println(io, "heat_exchanger_tube mesh")
        println(io, "Reference: hollow tube with welded curved-base U fins, d = 5 mm.")
        println(io, "Units: meters")
        println(io)
        println(io, "cell_length = $(p.cell_length)")
        println(io, "tube_inner_radius = $(p.tube_inner_radius)")
        println(io, "tube_outer_radius = $(p.tube_outer_radius)")
        println(io, "n_u_fins = $(p.n_u_fins)")
        println(io, "visible_fin_legs = $(2 * p.n_u_fins)")
        println(io, "fin_height = $(p.fin_height)")
        println(io, "fin_gap = $(p.fin_gap)")
        println(io, "fin_coverage = $(p.fin_coverage)")
        println(io, "surface_parts = $(2 * p.n_u_fins)")
        println(io, "surface_part_angle = $(p.n_u_fins > 0 ? pi / p.n_u_fins : 0.0)")
        println(io, "u_pitch_angle = $(p.n_u_fins > 0 ? 2pi / p.n_u_fins : 0.0)")
        println(io, "effective_u_base_angle = $(2 * u_fin_half_angle(u_fin_params(p)))")
        println(io, "inter_u_gap_angle = $(p.n_u_fins > 0 ? 2pi / p.n_u_fins - 2 * u_fin_half_angle(u_fin_params(p)) : 0.0)")
        println(io, "effective_u_clear_gap = $(effective_u_clear_gap(u_fin_params(p)))")
        println(io, "t = $(p.t)")
        println(io, "mesh_h = $(p.mesh_h)")
        println(io, "mesh_h_max = $(p.mesh_h_max)")
        println(io, "n_z_elems = $(p.n_z_elems)")
        println(io, "element_type = $(p.element_type)")
        println(io, "element_order = $(p.element_order)")
        println(io)
        if get_element_family(p.element_type) == :Pri
            println(io, "physical_groups = SOLID_ALUMINUM; BACK/FRONT returned as node index sets")
        else
            println(io, "physical_groups = SOLID_ALUMINUM, BACK, FRONT, INNER_TUBE")
        end
        println(io, "periodic_front_back = $(periodic_ok)")
        println(io, "back_surface_count = $(back_surface_count)")
        println(io, "front_surface_count = $(front_surface_count)")
        println(io)
        println(io, "nodes = $(counts.n_nodes)")
        println(io, "volume_elements = $(counts.n_elements)")
        println(io, "gmsh_volume_element_types = $(counts.element_types)")
        println(io, "back_nodes = $(counts.n_back_nodes)")
        println(io, "front_nodes = $(counts.n_front_nodes)")
    end
    return nothing
end

function write_u_fin_metadata(path::AbstractString, p::HeatExchangerUFinParams,
                              back_surface_count::Integer, front_surface_count::Integer,
                              periodic_ok, counts)
    isempty(path) && return nothing
    open(path, "w") do io
        println(io, "heat_exchanger_u_fin mesh")
        println(io, "Reference: standalone solid U-shaped fin, not welded to the tube.")
        println(io, "Units: meters")
        println(io)
        println(io, "cell_length = $(p.cell_length)")
        println(io, "tube_outer_radius = $(p.tube_outer_radius)")
        println(io, "fin_height = $(p.fin_height)")
        println(io, "fin_gap = $(p.fin_gap)")
        println(io, "u_angle = $(p.u_angle)")
        println(io, "effective_u_angle = $(2 * u_fin_half_angle(p))")
        println(io, "t = $(p.t)")
        println(io, "mesh_h = $(p.mesh_h)")
        println(io, "mesh_h_max = $(p.mesh_h_max)")
        println(io, "n_z_elems = $(p.n_z_elems)")
        println(io, "element_type = $(p.element_type)")
        println(io, "element_order = $(p.element_order)")
        println(io)
        println(io, "physical_groups = SOLID_ALUMINUM, BACK, FRONT")
        println(io, "periodic_front_back = $(periodic_ok)")
        println(io, "back_surface_count = $(back_surface_count)")
        println(io, "front_surface_count = $(front_surface_count)")
        println(io)
        println(io, "nodes = $(counts.n_nodes)")
        println(io, "volume_elements = $(counts.n_elements)")
        println(io, "gmsh_volume_element_types = $(counts.element_types)")
        println(io, "back_nodes = $(counts.n_back_nodes)")
        println(io, "front_nodes = $(counts.n_front_nodes)")
    end
    return nothing
end

function heat_default_output_paths(output_file::AbstractString)
    isempty(output_file) && return ("", "", "")
    msh_path = abspath(output_file)
    root, _ = splitext(msh_path)
    return msh_path, root * ".inp", root * "_metadata.txt"
end

function heat_generate_tet_mesh(msh_path::AbstractString, inp_path::AbstractString,
                                meta_path::AbstractString, p::HeatExchangerTubeParams)
    gmsh.initialize()
    gmsh.model.add("heat_exchanger_tube")
    configure_mesh!(p)

    solid = build_geometry!(p)
    groups = add_physical_groups!(p, solid)
    periodic_ok = set_periodic_interfaces!(p, groups)

    gmsh.model.mesh.generate(3)
    p.element_order > 1 && gmsh.model.mesh.setOrder(p.element_order)

    isempty(msh_path) || gmsh.write(msh_path)
    isempty(inp_path) || gmsh.write(inp_path)

    elements = extract_volume_elements(p.element_type, p.element_order)
    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        heat_compact_return_data(elements, groups)

    counts = mesh_counts(groups)
    write_metadata(meta_path, p, length(groups.back), length(groups.front),
                   periodic_ok, counts)

    isempty(msh_path) || @printf("Wrote %s\n", msh_path)
    isempty(inp_path) || @printf("Wrote %s\n", inp_path)
    @printf("Nodes: %d | volume elements: %d | Gmsh types: %s\n",
            counts.n_nodes, counts.n_elements, string(counts.element_types))
    @printf("BACK nodes: %d | FRONT nodes: %d | periodic requested: %s\n",
            counts.n_back_nodes, counts.n_front_nodes, string(periodic_ok))
    @printf("Return data: elements=%s nodes=%s BACK/FRONT/I=%d/%d/%d\n",
            string(size(elements)), string(size(nodes_xyz)),
            length(ind_BACK), length(ind_FRONT), length(ind_I))

    p.show_gui && gmsh.fltk.run()
    gmsh.finalize()
    return elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function heat_generate_prism_mesh(msh_path::AbstractString, inp_path::AbstractString,
                                  meta_path::AbstractString, p::HeatExchangerTubeParams)
    gmsh.initialize()
    gmsh.model.add("heat_exchanger_tube_prism")
    configure_mesh!(p)

    build_section_geometry!(p)
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(1)

    node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
    xy_by_tag = Dict{Int,Tuple{Float64,Float64}}()
    for (i, tag) in enumerate(Int.(node_tags))
        xy_by_tag[tag] = (raw_nodes[3i - 2], raw_nodes[3i - 1])
    end

    triangles = heat_orientation_fixed_triangles(heat_extract_2d_triangles(1), xy_by_tag)
    base_tags = heat_sorted_base_nodes(sort(unique(vec(triangles))), xy_by_tag)
    nodes_xyz = heat_swept_layer_nodes(base_tags, xy_by_tag, p)
    prisms = heat_sweep_triangles_to_prisms(triangles, base_tags, p)

    nb = length(base_tags)
    nz = heat_axial_element_count(p)
    raw_back = collect(1:nb)
    raw_front = collect((nz * nb + 1):((nz + 1) * nb))
    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        heat_compact_manual_mesh(prisms, nodes_xyz, raw_back, raw_front)

    if !isempty(msh_path) || p.show_gui
        heat_add_discrete_display_mesh!(elements, nodes_xyz, p.element_type)
    end
    isempty(msh_path) || gmsh.write(msh_path)
    isempty(inp_path) || heat_write_prism_inp(inp_path, elements, nodes_xyz)

    counts = (
        n_nodes = size(nodes_xyz, 1),
        n_elements = size(elements, 1),
        element_types = [GMSH_ELEM_CODE[p.element_type]],
        n_back_nodes = length(ind_BACK),
        n_front_nodes = length(ind_FRONT),
    )
    write_metadata(meta_path, p, 1, 1, true, counts)

    isempty(msh_path) || @printf("Wrote %s\n", msh_path)
    isempty(inp_path) || @printf("Wrote %s\n", inp_path)
    @printf("Nodes: %d | volume elements: %d | Gmsh types: %s\n",
            counts.n_nodes, counts.n_elements, string(counts.element_types))
    @printf("BACK nodes: %d | FRONT nodes: %d | periodic requested: true\n",
            counts.n_back_nodes, counts.n_front_nodes)
    @printf("Return data: elements=%s nodes=%s BACK/FRONT/I=%d/%d/%d\n",
            string(size(elements)), string(size(nodes_xyz)),
            length(ind_BACK), length(ind_FRONT), length(ind_I))

    p.show_gui && gmsh.fltk.run()
    gmsh.finalize()
    return elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function heat_generate_u_fin_tet_mesh(msh_path::AbstractString, inp_path::AbstractString,
                                      meta_path::AbstractString, p::HeatExchangerUFinParams)
    gmsh.initialize()
    gmsh.model.add("heat_exchanger_u_fin")
    configure_mesh!(p)

    solid = build_u_fin_geometry!(p)
    groups = add_u_fin_physical_groups!(p, solid)
    periodic_ok = set_periodic_interfaces!(p, groups)

    gmsh.model.mesh.generate(3)
    p.element_order > 1 && gmsh.model.mesh.setOrder(p.element_order)

    isempty(msh_path) || gmsh.write(msh_path)
    isempty(inp_path) || gmsh.write(inp_path)

    elements = extract_volume_elements(p.element_type, p.element_order)
    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        heat_compact_return_data(elements, groups)

    counts = mesh_counts(groups)
    write_u_fin_metadata(meta_path, p, length(groups.back), length(groups.front),
                         periodic_ok, counts)

    isempty(msh_path) || @printf("Wrote %s\n", msh_path)
    isempty(inp_path) || @printf("Wrote %s\n", inp_path)
    @printf("Nodes: %d | volume elements: %d | Gmsh types: %s\n",
            counts.n_nodes, counts.n_elements, string(counts.element_types))
    @printf("BACK nodes: %d | FRONT nodes: %d | periodic requested: %s\n",
            counts.n_back_nodes, counts.n_front_nodes, string(periodic_ok))
    @printf("Return data: elements=%s nodes=%s BACK/FRONT/I=%d/%d/%d\n",
            string(size(elements)), string(size(nodes_xyz)),
            length(ind_BACK), length(ind_FRONT), length(ind_I))

    p.show_gui && gmsh.fltk.run()
    gmsh.finalize()
    return elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function heat_generate_u_fin_prism_mesh(msh_path::AbstractString, inp_path::AbstractString,
                                        meta_path::AbstractString, p::HeatExchangerUFinParams)
    gmsh.initialize()
    gmsh.model.add("heat_exchanger_u_fin_prism")
    configure_mesh!(p)

    build_u_fin_section_geometry!(p)
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(1)

    node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
    xy_by_tag = Dict{Int,Tuple{Float64,Float64}}()
    for (i, tag) in enumerate(Int.(node_tags))
        xy_by_tag[tag] = (raw_nodes[3i - 2], raw_nodes[3i - 1])
    end

    triangles = heat_orientation_fixed_triangles(heat_extract_2d_triangles(1), xy_by_tag)
    base_tags = heat_sorted_base_nodes(sort(unique(vec(triangles))), xy_by_tag)
    nodes_xyz = heat_swept_layer_nodes(base_tags, xy_by_tag, p)
    prisms = heat_sweep_triangles_to_prisms(triangles, base_tags, p)

    nb = length(base_tags)
    nz = heat_axial_element_count(p)
    raw_back = collect(1:nb)
    raw_front = collect((nz * nb + 1):((nz + 1) * nb))
    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        heat_compact_manual_mesh(prisms, nodes_xyz, raw_back, raw_front)

    if !isempty(msh_path) || p.show_gui
        heat_add_discrete_display_mesh!(elements, nodes_xyz, p.element_type)
    end
    isempty(msh_path) || gmsh.write(msh_path)
    isempty(inp_path) || heat_write_prism_inp(inp_path, elements, nodes_xyz)

    counts = (
        n_nodes = size(nodes_xyz, 1),
        n_elements = size(elements, 1),
        element_types = [GMSH_ELEM_CODE[p.element_type]],
        n_back_nodes = length(ind_BACK),
        n_front_nodes = length(ind_FRONT),
    )
    write_u_fin_metadata(meta_path, p, 1, 1, true, counts)

    isempty(msh_path) || @printf("Wrote %s\n", msh_path)
    isempty(inp_path) || @printf("Wrote %s\n", inp_path)
    @printf("Nodes: %d | volume elements: %d | Gmsh types: %s\n",
            counts.n_nodes, counts.n_elements, string(counts.element_types))
    @printf("BACK nodes: %d | FRONT nodes: %d | periodic requested: true\n",
            counts.n_back_nodes, counts.n_front_nodes)
    @printf("Return data: elements=%s nodes=%s BACK/FRONT/I=%d/%d/%d\n",
            string(size(elements)), string(size(nodes_xyz)),
            length(ind_BACK), length(ind_FRONT), length(ind_I))

    p.show_gui && gmsh.fltk.run()
    gmsh.finalize()
    return elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

"""
    generate_heat_exchanger_tube_mesh(output_file, element_type, element_order;
                                      mesh_h, show_gui, kwargs...)

Generate a hollow cylindrical tube with curved-base U fins and return
`elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I`.

`tube_inner_radius` and `tube_outer_radius` define the annular cross-section.
`n_u_fins` controls the number of U-shaped fins around the tube; each U
contributes two visible radial legs. By default, `fin_coverage = 0.5` divides
the circumference into `2*n_u_fins` equal angular sectors: one U-base sector,
one open sector, repeated around the tube. In the full tube geometry this
equal-sector rule controls the U opening automatically, so changing
`n_u_fins` is enough to test denser layouts. `cell_length` is the extrusion
length in z and `mesh_h` controls the target mesh size.
Supported volume types are tetrahedra (`:Tet4`, `:Tet10`, ...) and linear
prisms (`:Pri6`).
"""
function generate_heat_exchanger_tube_mesh(
    output_file::AbstractString = joinpath(DEFAULT_OUTPUT_DIR, "heat_exchanger_tube.msh"),
    element_type::Symbol = :Tet10,
    element_order::Integer = 2;
    # Defauts = geometrie INFEREE par calibration de la branche torsion (Fig.4b) ;
    # le papier ne publie pas ses cotes. (Idem HeatExchangerTubeParams ci-dessus.)
    mesh_h::Real = 1.2e-3,
    mesh_h_max::Real = 3.8e-3,
    show_gui::Bool = false,
    cell_length::Real = 5.0e-3,
    tube_inner_radius::Real = 7.2e-3,
    tube_outer_radius::Real = 9.6e-3,
    n_u_fins::Integer = 5,
    fin_height::Real = 14.9e-3,
    fin_gap::Real = 2.4e-3,
    fin_coverage::Real = 0.5,
    t::Real = 0.86e-3,
    n_z_elems::Integer = 0,
    ho_optimize::Integer = 0,
)
    p = validate_params(HeatExchangerTubeParams(
        cell_length = Float64(cell_length),
        tube_inner_radius = Float64(tube_inner_radius),
        tube_outer_radius = Float64(tube_outer_radius),
        n_u_fins = Int(n_u_fins),
        fin_height = Float64(fin_height),
        fin_gap = Float64(fin_gap),
        fin_coverage = Float64(fin_coverage),
        t = Float64(t),
        mesh_h = Float64(mesh_h),
        mesh_h_max = Float64(mesh_h_max),
        n_z_elems = Int(n_z_elems),
        element_type = element_type,
        element_order = Int(element_order),
        show_gui = show_gui,
        ho_optimize = Int(ho_optimize),
    ))

    msh_path, inp_path, meta_path = heat_default_output_paths(output_file)
    family = get_element_family(p.element_type)
    if family == :Pri
        return heat_generate_prism_mesh(msh_path, inp_path, meta_path, p)
    end
    return heat_generate_tet_mesh(msh_path, inp_path, meta_path, p)
end

"""
    generate_heat_exchanger_u_fin_mesh(output_file, element_type, element_order;
                                       mesh_h, t, fin_gap, u_angle, fin_height,
                                       show_gui, kwargs...)

Generate one standalone solid U-shaped fin, without the tube and without welding.
The U cross-section has a curved base whose inner radius matches
`tube_outer_radius`, plus two radial legs of thickness `t`. If `u_angle > 0`,
it controls the angular span of the U; otherwise `fin_gap + 2t` defines the
minimum span. The fin is extruded over `cell_length` in z.

Returns `elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I`.
"""
function generate_heat_exchanger_u_fin_mesh(
    output_file::AbstractString = joinpath(DEFAULT_OUTPUT_DIR, "u_fin.msh"),
    element_type::Symbol = :Tet10,
    element_order::Integer = 2;
    mesh_h::Real = 0.20e-3,
    mesh_h_max::Real = 0.0,
    t::Real = 0.20e-3,
    tube_outer_radius::Real = 4.0e-3,
    fin_gap::Real = 1.0e-3,
    u_angle::Real = 0.0,
    fin_height::Real = 4.6e-3,
    show_gui::Bool = false,
    cell_length::Real = 5.0e-3,
    n_z_elems::Integer = 0,
)
    p = validate_params(HeatExchangerUFinParams(
        cell_length = Float64(cell_length),
        tube_outer_radius = Float64(tube_outer_radius),
        fin_height = Float64(fin_height),
        fin_gap = Float64(fin_gap),
        u_angle = Float64(u_angle),
        t = Float64(t),
        mesh_h = Float64(mesh_h),
        mesh_h_max = Float64(mesh_h_max),
        n_z_elems = Int(n_z_elems),
        element_type = element_type,
        element_order = Int(element_order),
        show_gui = show_gui,
    ))

    msh_path, inp_path, meta_path = heat_default_output_paths(output_file)
    family = get_element_family(p.element_type)
    if family == :Pri
        return heat_generate_u_fin_prism_mesh(msh_path, inp_path, meta_path, p)
    end
    return heat_generate_u_fin_tet_mesh(msh_path, inp_path, meta_path, p)
end

if abspath(PROGRAM_FILE) == @__FILE__
     generate_heat_exchanger_tube_mesh(
        "",
        :Tet10,
        2;
        mesh_h = 0.5e-3,
        t = 0.20e-3,
        show_gui = true,
    )
end

# HeatExchangerTubeParams(
#   cell_length       = 5.0e-3,   # d (article)
#   tube_inner_radius = 7.2e-3,
#   tube_outer_radius = 9.6e-3,   # paroi 2.4 mm
#   n_u_fins          = 5,        # C5
#   fin_height        = 14.9e-3,
#   fin_gap           = 2.4e-3,
#   fin_coverage      = 0.5,      # span 2a = 2π·cov/n
#   t                 = 0.86e-3,
#   mesh_h            = 1.2e-3,  mesh_h_max = 3.8e-3,
#   ho_optimize       = 0,        # évite le crash gmsh
# )
# alu E=69 GPa, ν=0.35, ρ=2700, η=0.001 ; calibré sur la torsion (Fig.4b)
 generate_heat_exchanger_tube_mesh(
        "",
        :Tet10,
        2;
        mesh_h = 0.5e-3,
        t = 0.20e-3,
        show_gui = true,
    )