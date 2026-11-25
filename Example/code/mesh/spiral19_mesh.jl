# 19-wire spiral strand: geometry + gmsh meshing, grouped in one file.
#   - Spiral19Geometry / spiral19_geometry(...)     : wire layout & contacts
#   - show_spiral19_gmsh(...)                        : twist-extrude gmsh view/mesh
#   - generate_spiral19_periodic_mesh_and_retrieve_wfem_data(...) : translationally
#     periodic mesh (template wire replicated by exact rotation) for the WFE reference

# Geometry of the paper reference 19-wire spiral strand:
# core + layer 1 (6 wires) + layer 2 (12 wires).  The default values are the
# translational validation case of Fig. 6/7:
#   phi1 = 35 deg, r1/r0 = r2/r0 = 0.5, delta/r0 = 0.04,
#   phi2 chosen so abs(L2) = (N2/N1) * L1 (Eq. 19 for N1=6, N2=12).

# GMSH_ELEM_CODE (table des codes d'element gmsh) vit dans gmsh_extract.jl. On le
# charge nous-memes, de facon idempotente, pour rester autonome quelle que soit la
# chaine d'include qui amene ici (les chaines ont bouge avec la reorg studies/).
isdefined(@__MODULE__, :GMSH_ELEM_CODE) ||
    include(joinpath(@__DIR__, "gmsh_extract.jl"))

struct Spiral19Wire
    id::Int
    layer::Int
    index::Int
    x::Float64
    y::Float64
    radius::Float64
    theta::Float64
    helix_radius::Float64
    phi::Float64
    pitch::Float64
    twist_per_cell::Float64
end

struct Spiral19Geometry
    r0::Float64
    r1::Float64
    r2::Float64
    delta::Float64
    N1::Int
    N2::Int
    R1::Float64
    R2::Float64
    phi1::Float64
    phi2::Float64
    L1::Float64
    L2::Float64
    dz::Float64
    twist1::Float64
    twist2::Float64
    wires::Vector{Spiral19Wire}
    contact_pairs::Vector{Tuple{Int,Int}}
end

function positive_float(name::AbstractString, value::Real)
    v = Float64(value)
    v > 0 || error("$name must be > 0.")
    return v
end

function nonnegative_float(name::AbstractString, value::Real)
    v = Float64(value)
    v >= 0 || error("$name must be >= 0.")
    return v
end

pitch_length(R::Real, phi::Real) = 2pi * Float64(R) / tan(Float64(phi))

wire_center_at(w::Spiral19Wire, f::Real) =
    (w.helix_radius * cos(w.theta + f * w.twist_per_cell),
     w.helix_radius * sin(w.theta + f * w.twist_per_cell))

# Minimum surface-to-surface gap along the cell (f in [0,1] sweeps z in [0,dz]).
# Helical wires of opposite layers touch at DIFFERENT z, so a z=0-only test
# (the old `wire_gap`) misses half of the layer1<->layer2 point contacts and
# leaves the strand disconnected. Sampling along the helix fixes this.
function wire_gap(a::Spiral19Wire, b::Spiral19Wire; nf::Int = 48)
    m = Inf
    for q in 0:nf
        f = q / nf
        ax, ay = wire_center_at(a, f)
        bx, by = wire_center_at(b, f)
        m = min(m, hypot(ax - bx, ay - by) - a.radius - b.radius)
    end
    return m
end

function find_contact_pairs(wires::Vector{Spiral19Wire}, tol::Real)
    pairs = Tuple{Int,Int}[]
    for i in eachindex(wires), j in (i + 1):length(wires)
        wire_gap(wires[i], wires[j]) <= tol && push!(pairs, (i, j))
    end
    return pairs
end

"""
    spiral19_geometry(; kwargs...) -> Spiral19Geometry

Build the 19-wire spiral-strand geometry used by the bi-helical/WFE examples.
Defaults reproduce the translational reference case from the paper:
`N1=6`, `N2=12`, `phi1_deg=35`, `r1/r0=r2/r0=0.5`,
`delta/r0=0.04`, and `phi2` computed from the translational condition.

The stored `L2` is signed: it is negative when `phi2 < 0`.  Use `abs(g.L2)`
for the physical pitch magnitude.
"""
function spiral19_geometry(; r0::Real = 1.0,
                             r_ratio::Real = 0.5,
                             r1_ratio::Union{Nothing,Real} = nothing,
                             r2_ratio::Union{Nothing,Real} = nothing,
                             delta_over_r0::Real = 0.04,
                             phi1_deg::Real = 35.0,
                             phi2_deg::Union{Nothing,Real} = nothing,
                             N1::Integer = 6,
                             N2::Integer = 12,
                             layer1_phase::Real = 0.0,
                             layer2_phase::Real = 0.0,
                             cell_length::Union{Nothing,Real} = nothing,
                             contact_tol::Union{Nothing,Real} = nothing)
    N1 > 0 || error("N1 must be > 0.")
    N2 > 0 || error("N2 must be > 0.")

    r0 = positive_float("r0", r0)
    rr1 = r1_ratio === nothing ? Float64(r_ratio) : Float64(r1_ratio)
    rr2 = r2_ratio === nothing ? Float64(r_ratio) : Float64(r2_ratio)
    rr1 > 0 || error("r1_ratio/r_ratio must be > 0.")
    rr2 > 0 || error("r2_ratio/r_ratio must be > 0.")

    r1 = rr1 * r0
    r2 = rr2 * r0
    delta = nonnegative_float("delta_over_r0", delta_over_r0) * r0
    phi1 = deg2rad(Float64(phi1_deg))
    abs(tan(phi1)) > 1.0e-14 || error("phi1_deg must be non-zero.")

    R1 = r0 + r1 - delta
    R2 = R1 + r1 + r2 - delta
    R1 > 0 || error("Computed R1 <= 0. Reduce delta_over_r0.")
    R2 > 0 || error("Computed R2 <= 0. Reduce delta_over_r0.")

    phi2 = if phi2_deg === nothing
        -atan((N1 / N2) * (R2 / R1) * tan(phi1))
    else
        deg2rad(Float64(phi2_deg))
    end
    abs(tan(phi2)) > 1.0e-14 || error("phi2_deg must be non-zero.")

    L1 = pitch_length(R1, phi1)
    L2 = pitch_length(R2, phi2)
    dz = cell_length === nothing ? abs(L1) / N1 : positive_float("cell_length", cell_length)
    twist1 = 2pi * dz / L1
    twist2 = 2pi * dz / L2

    wires = Spiral19Wire[]
    push!(wires, Spiral19Wire(1, 0, 0, 0.0, 0.0, r0, 0.0, 0.0, 0.0, Inf, 0.0))

    id = 1
    for k in 0:(N1 - 1)
        theta = Float64(layer1_phase) + 2pi * k / N1
        id += 1
        push!(wires, Spiral19Wire(id, 1, k + 1,
                                  R1 * cos(theta), R1 * sin(theta),
                                  r1, theta, R1, phi1, L1, twist1))
    end
    for k in 0:(N2 - 1)
        theta = Float64(layer2_phase) + 2pi * k / N2
        id += 1
        push!(wires, Spiral19Wire(id, 2, k + 1,
                                  R2 * cos(theta), R2 * sin(theta),
                                  r2, theta, R2, phi2, L2, twist2))
    end

    tol = contact_tol === nothing ? max(1.0e-12 * r0, 1.05 * delta) :
          Float64(contact_tol)
    pairs = find_contact_pairs(wires, tol)

    return Spiral19Geometry(r0, r1, r2, delta, Int(N1), Int(N2), R1, R2,
                            phi1, phi2, L1, L2, dz, twist1, twist2,
                            wires, pairs)
end

spiral19_centers_data(g::Spiral19Geometry) =
    [(w.x, w.y, w.radius) for w in g.wires]

spiral19_centers_data(; kwargs...) =
    spiral19_centers_data(spiral19_geometry(; kwargs...))

spiral19_layer_wires(g::Spiral19Geometry, layer::Integer) =
    [w for w in g.wires if w.layer == layer]

function minimum_gap(wires::Vector{Spiral19Wire})
    length(wires) < 2 && return Inf
    return minimum(wire_gap(wires[i], wires[j])
                   for i in eachindex(wires) for j in (i + 1):length(wires))
end

function minimum_gap(g::Spiral19Geometry, layer_a::Integer, layer_b::Integer)
    wa = spiral19_layer_wires(g, layer_a)
    wb = spiral19_layer_wires(g, layer_b)
    (isempty(wa) || isempty(wb)) && return Inf
    return minimum(wire_gap(a, b) for a in wa for b in wb)
end

function spiral19_geometry_checks(g::Spiral19Geometry)
    return (
        n_wires = length(g.wires),
        pitch_ratio = abs(g.L2) / abs(g.L1),
        expected_pitch_ratio = g.N2 / g.N1,
        dz_over_r0 = g.dz / g.r0,
        phi1_deg = rad2deg(g.phi1),
        phi2_deg = rad2deg(g.phi2),
        twist1_deg = rad2deg(g.twist1),
        twist2_deg = rad2deg(g.twist2),
        layer1_min_gap = minimum_gap(spiral19_layer_wires(g, 1)),
        layer2_min_gap = minimum_gap(spiral19_layer_wires(g, 2)),
        core_layer1_gap = minimum_gap(g, 0, 1),
        layer1_layer2_gap = minimum_gap(g, 1, 2),
        n_contact_pairs = length(g.contact_pairs),
    )
end

function print_spiral19_geometry(g::Spiral19Geometry = spiral19_geometry(); io = stdout)
    c = spiral19_geometry_checks(g)
    println(io, "R1/r0=", round(g.R1 / g.r0; digits=4),
            "  R2/r0=", round(g.R2 / g.r0; digits=4))
    println(io, "phi1=", round(c.phi1_deg; digits=2),
            " deg  phi2=", round(c.phi2_deg; digits=2),
            " deg (paper reference ~ -30.3)")
    println(io, "L1/r0=", round(abs(g.L1) / g.r0; digits=4),
            "  abs(L2)/r0=", round(abs(g.L2) / g.r0; digits=4),
            "  abs(L2)/L1=", round(c.pitch_ratio; digits=4))
    println(io, "translational period dz/r0 = ",
            round(c.dz_over_r0; digits=4))
    println(io, "twist over dz: layer1 = ", round(g.twist1; digits=4),
            " rad (=", round(c.twist1_deg; digits=1),
            " deg), layer2 = ", round(g.twist2; digits=4),
            " rad (=", round(c.twist2_deg; digits=1), " deg)")
    println(io, "total wires = ", c.n_wires, " (core 1 + layer1 ",
            g.N1, " + layer2 ", g.N2, ")")
    println(io, "min intra-layer gap: layer1 = ",
            round(c.layer1_min_gap / g.r0; digits=4),
            " r0, layer2 = ",
            round(c.layer2_min_gap / g.r0; digits=4), " r0")
    println(io, "core-layer1 separation = ",
            round(c.core_layer1_gap / g.r0; digits=4),
            " r0 (<=0 => contact/penetration)")
    println(io, "layer1-layer2 nearest separation = ",
            round(c.layer1_layer2_gap / g.r0; digits=4),
            " r0 (<=0 => contact)")
    println(io, "contact pairs detected = ", c.n_contact_pairs)
    return nothing
end

# ---- gmsh viewer / mesher (twist-extrude) ----
# Builds horizontal circular sections at z=0, then extrudes/twists them to z=L1/6.
import Gmsh: gmsh
# include(joinpath(@__DIR__, "tri_cable.jl"))

function spiral19_add_disk_geo!(geo, cx::Real, cy::Real, r::Real, lc::Real)
    c = geo.addPoint(cx, cy, 0.0, lc)
    p1 = geo.addPoint(cx + r, cy, 0.0, lc)
    p2 = geo.addPoint(cx, cy + r, 0.0, lc)
    p3 = geo.addPoint(cx - r, cy, 0.0, lc)
    p4 = geo.addPoint(cx, cy - r, 0.0, lc)

    a1 = geo.addCircleArc(p1, c, p2)
    a2 = geo.addCircleArc(p2, c, p3)
    a3 = geo.addCircleArc(p3, c, p4)
    a4 = geo.addCircleArc(p4, c, p1)
    loop = geo.addCurveLoop([a1, a2, a3, a4])
    return geo.addPlaneSurface([loop])
end

function spiral19_sweep_surface_geo!(geo, surf::Integer, zlen::Real,
                                      twist_angle::Real,
                                      n_axial_elements::Integer,
                                      recombine::Bool)
    layers = [max(1, Int(n_axial_elements))]
    heights = [1.0]

    out = if abs(twist_angle) <= 1.0e-14
        geo.extrude([(2, surf)], 0.0, 0.0, Float64(zlen),
                    layers, heights, recombine)
    else
        geo.twist([(2, surf)],
                  0.0, 0.0, 0.0,
                  0.0, 0.0, Float64(zlen),
                  0.0, 0.0, 1.0,
                  Float64(twist_angle),
                  layers, heights, recombine)
    end

    vols = [tag for (dim, tag) in out if dim == 3]
    isempty(vols) && error("Gmsh sweep did not create a volume.")
    return vols[1]
end

function spiral19_mesh_counts()
    node_tags = gmsh.model.mesh.getNodes()[1]
    elem_types, elem_tags, _ = gmsh.model.mesh.getElements(3)
    n_elems = sum(length(tags) for tags in elem_tags)
    return (nodes = length(node_tags),
            element_types = collect(elem_types),
            elements = n_elems)
end


function spiral19_resolve_element_type(element_type::Union{Nothing,Symbol},
                                        element_order::Integer)
    element_order > 0 || error("element_order must be > 0.")
    default_type = element_symbol(:Tet, Int(element_order))
    element_type === nothing && return default_type

    get_element_family(element_type) == :Tet ||
        error("Only tetrahedral volume elements are supported for this Gmsh viewer.")
    haskey(GMSH_ELEM_CODE, element_type) ||
        error("Unknown element_type=$element_type.")
    element_type == default_type ||
        error("element_type=$element_type is incompatible with element_order=$element_order.")
    return element_type
end

function spiral19_color(dimtags, rgba)
    isempty(dimtags) && return nothing
    gmsh.model.setColor(dimtags, rgba...)
    return nothing
end

function spiral19_section_nodes(nodes_by_tag, ztarget::Real,
                                 ztol::Real; digits::Int = 12)
    ids = [tag for (tag, xyz) in nodes_by_tag if abs(xyz[3] - ztarget) <= ztol]
    return sort(ids, by = tag -> begin
        x, y, _ = nodes_by_tag[tag]
        (round(x; digits = digits), round(y; digits = digits), tag)
    end)
end

function spiral19_compact_return_data(elements::Matrix{Int},
                                       zlo::Real, zhi::Real;
                                       ztol::Real,
                                       digits::Int = 12)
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

    raw_back = spiral19_section_nodes(nodes_by_tag, zlo, ztol; digits = digits)
    raw_front = spiral19_section_nodes(nodes_by_tag, zhi, ztol; digits = digits)
    length(raw_back) == length(raw_front) ||
        error("BACK/FRONT node counts differ: $(length(raw_back)) vs $(length(raw_front)).")

    used = sort(unique(vec(elements)))
    tag_to_new = Dict(tag => i for (i, tag) in enumerate(used))

    compact_elements = reshape([tag_to_new[Int(tag)] for tag in vec(elements)],
                               size(elements))
    nodes_xyz = zeros(Float64, length(used), 3)
    for (i, tag) in enumerate(used)
        x, y, z = nodes_by_tag[tag]
        nodes_xyz[i, 1] = x
        nodes_xyz[i, 2] = y
        nodes_xyz[i, 3] = z
    end

    ind_BACK = Int[]
    ind_FRONT = Int[]
    seen_B = Set{Int}()
    seen_F = Set{Int}()
    for (nb, nf) in zip(raw_back, raw_front)
        haskey(tag_to_new, nb) && haskey(tag_to_new, nf) || continue
        b = tag_to_new[nb]
        f = tag_to_new[nf]
        if !(b in seen_B) && !(f in seen_F)
            push!(ind_BACK, b); push!(seen_B, b)
            push!(ind_FRONT, f); push!(seen_F, f)
        end
    end

    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK/FRONT compact node counts differ: $(length(ind_BACK)) vs $(length(ind_FRONT)).")

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = Int[i for i in axes(nodes_xyz, 1) if !(i in boundary)]

    return compact_elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

"""
    show_spiral19_gmsh(; kwargs...)

Open the 19-wire Fig. 6 geometry in the Gmsh GUI.

The default cell length is `L1 / N1`. Layer 1 is twisted by `+60 deg` and
layer 2 by `-30 deg` over that cell for the paper reference geometry.
"""
function show_spiral19_gmsh(; r0::Real = 2.7e-3,
                              r_ratio::Real = 0.5,
                              r1::Union{Nothing,Real} = nothing,
                              r2::Union{Nothing,Real} = nothing,
                              r1_ratio::Union{Nothing,Real} = nothing,
                              r2_ratio::Union{Nothing,Real} = nothing,
                              delta_over_r0::Real = 0.04,
                              phi1_deg::Real = 35.0,
                              phi2_deg::Union{Nothing,Real} = nothing,
                              N1::Integer = 6,
                              N2::Integer = 12,
                              n_cells::Integer = 1,
                              n_layers::Union{Nothing,Integer} = nothing,
                              mesh_h::Union{Nothing,Real} = nothing,
                              mesh_h_over_r0::Real = 0.35,
                              n_axial_elements_per_cell::Integer = 2,
                              display_z_scale::Real = 1.0,
                              mesh::Bool = true,
                              recombine::Bool = false,
                              element_order::Integer = 1,
                              element_type::Union{Nothing,Symbol} = nothing,
                              show_gui::Bool = true,
                              terminal::Bool = false,
                              model_name::AbstractString = "spiral19_fig6_view")
    n_cells > 0 || error("n_cells must be > 0.")
    n_axial_elements_per_cell > 0 || error("n_axial_elements_per_cell must be > 0.")
    display_z_scale > 0 || error("display_z_scale must be > 0.")
    r0 > 0 || error("r0 must be > 0.")

    elem_type = spiral19_resolve_element_type(element_type, element_order)
    r1_ratio_eff = r1 === nothing ? r1_ratio : Float64(r1) / Float64(r0)
    r2_ratio_eff = r2 === nothing ? r2_ratio : Float64(r2) / Float64(r0)
    g = spiral19_geometry(; r0 = r0, r_ratio = r_ratio,
                          r1_ratio = r1_ratio_eff,
                          r2_ratio = r2_ratio_eff,
                          delta_over_r0 = delta_over_r0,
                          phi1_deg = phi1_deg,
                          phi2_deg = phi2_deg,
                          N1 = N1, N2 = N2)
    zlen = Float64(display_z_scale) * n_cells * g.dz
    mesh_size = mesh_h === nothing ? Float64(mesh_h_over_r0) * g.r0 : Float64(mesh_h)
    mesh_size > 0 || error("mesh_h/mesh_h_over_r0 must define a positive mesh size.")
    n_axial = n_layers === nothing ?
              max(1, Int(n_cells) * Int(n_axial_elements_per_cell)) :
              max(1, Int(n_layers))

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", terminal ? 1 : 0)
    gmsh.option.setNumber("Mesh.ElementOrder", Int(element_order))
    gmsh.model.add(String(model_name))
    geo = gmsh.model.geo

    core_surf = spiral19_add_disk_geo!(geo, 0.0, 0.0, g.r0, mesh_size)
    core = spiral19_sweep_surface_geo!(geo, core_surf, zlen, 0.0,
                                        n_axial, recombine)

    layer1 = Int[]
    for w in spiral19_layer_wires(g, 1)
        surf = spiral19_add_disk_geo!(geo, w.x, w.y, w.radius, mesh_size)
        push!(layer1, spiral19_sweep_surface_geo!(
            geo, surf, zlen, n_cells * w.twist_per_cell, n_axial, recombine))
    end

    layer2 = Int[]
    for w in spiral19_layer_wires(g, 2)
        surf = spiral19_add_disk_geo!(geo, w.x, w.y, w.radius, mesh_size)
        push!(layer2, spiral19_sweep_surface_geo!(
            geo, surf, zlen, n_cells * w.twist_per_cell, n_axial, recombine))
    end

    geo.synchronize()

    pg_core = gmsh.model.addPhysicalGroup(3, [core])
    gmsh.model.setPhysicalName(3, pg_core, "CORE")
    pg_l1 = gmsh.model.addPhysicalGroup(3, layer1)
    gmsh.model.setPhysicalName(3, pg_l1, "LAYER_1")
    pg_l2 = gmsh.model.addPhysicalGroup(3, layer2)
    gmsh.model.setPhysicalName(3, pg_l2, "LAYER_2")

    spiral19_color([(3, core)], (180, 180, 180, 255))
    spiral19_color([(3, tag) for tag in layer1], (40, 130, 220, 255))
    spiral19_color([(3, tag) for tag in layer2], (230, 120, 40, 255))

    gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_size)
    gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size)
    counts = if mesh
        gmsh.model.mesh.generate(3)
        element_order > 1 && gmsh.model.mesh.setOrder(Int(element_order))
        spiral19_mesh_counts()
    else
        (nodes = 0, element_types = Int[], elements = 0)
    end

    n_nodes_per_elem = get_node_count(get_element_family(elem_type), Int(element_order))
    elements = Matrix{Int}(undef, 0, n_nodes_per_elem)
    nodes_xyz = zeros(Float64, 0, 3)
    ind_BACK = Int[]
    ind_FRONT = Int[]
    ind_I = Int[]
    if mesh
        elements = extract_volume_elements(elem_type, element_order)
        ztol = max(1.0e-10 * max(abs(zlen), g.r0), 1.0e-12)
        elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
            spiral19_compact_return_data(elements, 0.0, zlen; ztol = ztol)
    end

    print_spiral19_geometry(g)
    println("display_z_scale = ", display_z_scale,
            " ; displayed length/r0 = ", round(zlen / g.r0; digits=4))
    println("settings: element_type = ", elem_type,
            " ; element_order = ", element_order,
            " ; mesh_h = ", mesh_size,
            " ; n_layers = ", n_axial)
    println("gmsh mesh: nodes = ", counts.nodes,
            " ; volume elements = ", counts.elements,
            " ; element types = ", counts.element_types)
    println("wfem data: elements = ", size(elements),
            " ; nodes_xyz = ", size(nodes_xyz),
            " ; BACK/FRONT/I = ",
            length(ind_BACK), "/", length(ind_FRONT), "/", length(ind_I))

    show_gui && gmsh.fltk.run()
    gmsh.finalize()
    return (
        geometry = g,
        mesh = counts,
        elements = elements,
        nodes_xyz = nodes_xyz,
        ind_BACK = ind_BACK,
        ind_FRONT = ind_FRONT,
        ind_I = ind_I,
        params = (
            element_type = elem_type,
            element_order = Int(element_order),
            mesh_h = mesh_size,
            n_layers = n_axial,
            r0 = g.r0,
            r1 = g.r1,
            r2 = g.r2,
            phi1_deg = rad2deg(g.phi1),
            phi2_deg = rad2deg(g.phi2),
            L = zlen,
        ),
    )
end

function generate_spiral19_mesh_and_retrieve_wfem_data(; show_gui::Bool = false,
                                                        int_order::Integer = 2,
                                                        kwargs...)
    int_order > 0 || error("int_order must be > 0.")
    res = show_spiral19_gmsh(; show_gui = show_gui, mesh = true, kwargs...)
    return res.elements, res.nodes_xyz, res.ind_BACK, res.ind_FRONT, res.ind_I
end

# ---- translationally-periodic mesh (Fig. 7 reference) ----
# The strand is translationally periodic with period dz = L1/N1: a shift by dz
# rotates layer 1 by +2pi/N1 (=+60 deg) and layer 2 by -2pi/N2 (=-30 deg), and
# because L2/N2 = L1/N1 both layers share the same dz, so the whole strand maps
# onto itself. A *classical* (identity-transform) WFE is therefore valid -- but
# only if the MESH is also translationally periodic, i.e. the FRONT (z=dz) and
# BACK (z=0) faces have node-for-node coincident (x,y).
#
# `show_spiral19_gmsh` (above) meshes every disk independently and twist-extrudes
# it, so FRONT = BACK *rotated* per layer. Independently-translated disk meshes
# are not rotation-congruent, so the rotated set does NOT land on the native set:
# the BACK/FRONT (x,y) pairing error reaches several r0 and the Bloch BC is wrong.
#
# Fix: mesh ONE template wire per group (core, layer-1, layer-2) and replicate it
# by EXACT rotation (k*2pi/N1 for layer 1, k*2pi/N2 for layer 2). Then the rotated
# front face of wire k coincides exactly with the back face of wire k+1, so the
# union of FRONT faces equals the union of BACK faces and the classical
# translational Bloch BC becomes exact.

function spiral19_mesh_one_wire(cx::Real, cy::Real, radius::Real,
                                 twist_angle::Real, zlen::Real, mesh_size::Real,
                                 elem_type::Symbol, element_order::Integer,
                                 n_axial::Integer)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Mesh.ElementOrder", Int(element_order))
    gmsh.model.add("spiral19_template")
    geo = gmsh.model.geo

    surf = spiral19_add_disk_geo!(geo, cx, cy, radius, mesh_size)
    spiral19_sweep_surface_geo!(geo, surf, zlen, twist_angle, n_axial, false)
    geo.synchronize()

    gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_size)
    gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size)
    gmsh.model.mesh.generate(3)
    element_order > 1 && gmsh.model.mesh.setOrder(Int(element_order))

    elem_tags = extract_volume_elements(elem_type, Int(element_order))

    node_tags, raw, _ = gmsh.model.mesh.getNodes()
    node_tags = Int.(node_tags)
    pos = Dict{Int,NTuple{3,Float64}}()
    for (i, t) in enumerate(node_tags)
        pos[t] = (raw[3i - 2], raw[3i - 1], raw[3i])
    end

    used = sort(unique(vec(elem_tags)))
    tag2new = Dict(t => i for (i, t) in enumerate(used))
    nodes = zeros(Float64, length(used), 3)
    for (i, t) in enumerate(used)
        x, y, z = pos[t]
        nodes[i, 1] = x
        nodes[i, 2] = y
        nodes[i, 3] = z
    end
    elems = reshape([tag2new[Int(t)] for t in vec(elem_tags)], size(elem_tags))

    gmsh.finalize()
    return nodes, elems
end

function spiral19_rotate_xy(nodes::Matrix{Float64}, angle::Real)
    c = cos(Float64(angle))
    s = sin(Float64(angle))
    out = copy(nodes)
    for i in axes(nodes, 1)
        x = nodes[i, 1]
        y = nodes[i, 2]
        out[i, 1] = c * x - s * y
        out[i, 2] = s * x + c * y
    end
    return out
end

"""
    generate_spiral19_periodic_mesh_and_retrieve_wfem_data(; kwargs...)
        -> (elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I)

Build a *translationally periodic* mesh of the 19-wire strand by replicating
template wires through exact rotation.  The returned `ind_BACK[i]` and
`ind_FRONT[i]` are node-for-node coincident in `(x,y)` (up to floating-point
round-off), which is exactly what the classical translational WFE requires.
"""
function generate_spiral19_periodic_mesh_and_retrieve_wfem_data(;
        element_order::Integer = 2,
        element_type::Union{Nothing,Symbol} = nothing,
        r0::Real = 2.7e-3,
        r_ratio::Real = 0.5,
        r1_ratio::Union{Nothing,Real} = 0.5,
        r2_ratio::Union{Nothing,Real} = 0.5,
        delta_over_r0::Real = 0.04,
        phi1_deg::Real = 35.0,
        phi2_deg::Union{Nothing,Real} = nothing,
        N1::Integer = 6,
        N2::Integer = 12,
        mesh_h::Union{Nothing,Real} = nothing,
        mesh_h_over_r0::Real = 0.3,
        n_layers::Integer = 10,
        verbose::Bool = true,
        kwargs...)
    elem_type = spiral19_resolve_element_type(element_type, Int(element_order))
    g = spiral19_geometry(; r0 = r0, r_ratio = r_ratio,
                          r1_ratio = r1_ratio, r2_ratio = r2_ratio,
                          delta_over_r0 = delta_over_r0,
                          phi1_deg = phi1_deg, phi2_deg = phi2_deg,
                          N1 = N1, N2 = N2)
    zlen = g.dz
    mesh_size = mesh_h === nothing ? Float64(mesh_h_over_r0) * g.r0 : Float64(mesh_h)
    mesh_size > 0 || error("mesh_h/mesh_h_over_r0 must define a positive mesh size.")
    n_axial = max(1, Int(n_layers))

    ncols = get_node_count(get_element_family(elem_type), Int(element_order))
    all_nodes = Matrix{Float64}(undef, 0, 3)
    all_elems = Matrix{Int}(undef, 0, ncols)

    function add_wire!(nodes::Matrix{Float64}, elems::Matrix{Int})
        off = size(all_nodes, 1)
        all_nodes = vcat(all_nodes, nodes)
        all_elems = vcat(all_elems, elems .+ off)
        return nothing
    end

    # --- core: straight (no twist, no replication) ---
    cn, ce = spiral19_mesh_one_wire(0.0, 0.0, g.r0, 0.0, zlen, mesh_size,
                                     elem_type, Int(element_order), n_axial)
    add_wire!(cn, ce)

    # --- layer 1: one template at angle 0, replicated by k*2pi/N1 ---
    l1n, l1e = spiral19_mesh_one_wire(g.R1, 0.0, g.r1, g.twist1, zlen, mesh_size,
                                       elem_type, Int(element_order), n_axial)
    for k in 0:(Int(N1) - 1)
        add_wire!(spiral19_rotate_xy(l1n, 2pi * k / N1), l1e)
    end

    # --- layer 2: one template at angle 0, replicated by k*2pi/N2 ---
    l2n, l2e = spiral19_mesh_one_wire(g.R2, 0.0, g.r2, g.twist2, zlen, mesh_size,
                                       elem_type, Int(element_order), n_axial)
    for k in 0:(Int(N2) - 1)
        add_wire!(spiral19_rotate_xy(l2n, 2pi * k / N2), l2e)
    end

    nodes = all_nodes
    elements = all_elems
    nnode = size(nodes, 1)

    # --- pair BACK (z=0) and FRONT (z=dz) by (x,y) coincidence ---
    ztol = max(1.0e-9 * max(zlen, g.r0), 1.0e-12)
    back_ids = [i for i in 1:nnode if abs(nodes[i, 3]) <= ztol]
    front_ids = [i for i in 1:nnode if abs(nodes[i, 3] - zlen) <= ztol]
    length(back_ids) == length(front_ids) ||
        error("BACK/FRONT counts differ before pairing: $(length(back_ids)) vs $(length(front_ids)).")

    match_tol = 1.0e-4 * g.r0
    inv_h = 1.0 / match_tol
    buckets = Dict{NTuple{2,Int},Vector{Int}}()
    for b in back_ids
        key = (floor(Int, nodes[b, 1] * inv_h), floor(Int, nodes[b, 2] * inv_h))
        push!(get!(buckets, key, Int[]), b)
    end

    ind_BACK = Int[]
    ind_FRONT = Int[]
    used_back = Set{Int}()
    worst = 0.0
    for f in front_ids
        fx = nodes[f, 1]
        fy = nodes[f, 2]
        kx = floor(Int, fx * inv_h)
        ky = floor(Int, fy * inv_h)
        best = -1
        bestd = Inf
        for dx in -1:1, dy in -1:1
            for b in get(buckets, (kx + dx, ky + dy), Int[])
                b in used_back && continue
                d = hypot(nodes[b, 1] - fx, nodes[b, 2] - fy)
                if d < bestd
                    bestd = d
                    best = b
                end
            end
        end
        best > 0 && bestd <= match_tol ||
            error("No BACK match for FRONT node $f (nearest $bestd, tol $match_tol).")
        push!(ind_BACK, best)
        push!(ind_FRONT, f)
        push!(used_back, best)
        worst = max(worst, bestd)
    end

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = [i for i in 1:nnode if !(i in boundary)]

    if verbose
        println("[spiral19-periodic] nodes=", nnode, " elements=", size(elements, 1),
                " BACK/FRONT/I=", length(ind_BACK), "/", length(ind_FRONT), "/",
                length(ind_I))
        println("[spiral19-periodic] max BACK/FRONT (x,y) pairing distance / r0 = ",
                worst / g.r0, "  (should be ~1e-12)")
        println("[spiral19-periodic] dz/r0=", round(zlen / g.r0; digits = 4),
                " twist1=", round(rad2deg(g.twist1); digits = 2), " deg",
                " twist2=", round(rad2deg(g.twist2); digits = 2), " deg")
    end

    return elements, nodes, ind_BACK, ind_FRONT, ind_I
end
