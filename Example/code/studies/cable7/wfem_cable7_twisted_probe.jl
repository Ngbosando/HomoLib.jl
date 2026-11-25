# include(joinpath(@__DIR__, "wfem_cable7_twisted.jl"))
# include(joinpath(@__DIR__, "..", "..", "dispersion", "dispersion_plots.jl"))

# 1. DEPENDENCIES AND PROBE DIAGNOSTICS

using CairoMakie
using LinearAlgebra
using Printf
using SparseArrays

plot_twisted7_probe_dispersion(disp;
                               savepath = joinpath(@__DIR__, "figure", "probes", "twisted7_probe_dispersion.png"),
                               title = "Twisted seven-wire strand",
                               vmin::Real = 0.0,
                               vmax::Real = 2.5) =
    plot_phase_and_energy_velocity(disp; savepath = savepath, title = title,
                                   xlabel = L"\Omega = \omega\, r_0 / c_s",
                                   vmin = vmin, vmax = vmax, markersize = 4)

print_twisted7_probe_summary(disp) =
    print_dispersion_summary(disp; label = "twisted probe", show_vp = true)

function arnoldi_workspace_gib(n_total::Integer, n_target::Integer)
    maxdim = min(n_total, max(4 * n_target, 80))
    basis_gib = n_total * maxdim * sizeof(ComplexF64) / 2.0^30
    eigvec_gib = n_total * n_target * sizeof(ComplexF64) / 2.0^30
    return (
        n_total = Int(n_total),
        n_target = Int(n_target),
        maxdim = Int(maxdim),
        arnoldi_basis_gib = basis_gib,
        eigenvectors_gib = eigvec_gib,
        subtotal_gib = basis_gib + eigvec_gib,
    )
end

function print_lcc_memory_estimate(; n_total::Integer = 102498,
                                   targets = (120, 160, 200, 240, 300, 450, 675))
    println("[L-CC Arnoldi memory estimate]")
    @printf("    %-10s %-10s %-16s %-16s %-16s\n",
            "n_target", "maxdim", "basis GiB", "eigvec GiB", "subtotal GiB")
    for n_target in targets
        row = arnoldi_workspace_gib(n_total, n_target)
        @printf("    %-10d %-10d %-16.3f %-16.3f %-16.3f\n",
                row.n_target, row.maxdim,
                row.arnoldi_basis_gib,
                row.eigenvectors_gib,
                row.subtotal_gib)
    end
    return nothing
end

# 2. VECTOR AND FRENET-FRAME UTILITIES

function dot3(a, b)
    return a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
end

function norm3(a)
    return sqrt(dot3(a, a))
end

function unit3(a)
    n = norm3(a)
    n > 0 || error("zero vector cannot be normalized")
    return (a[1] / n, a[2] / n, a[3] / n)
end

function cross3(a, b)
    return (
        a[2] * b[3] - a[3] * b[2],
        a[3] * b[1] - a[1] * b[3],
        a[1] * b[2] - a[2] * b[1],
    )
end

function add3(a, b)
    return (a[1] + b[1], a[2] + b[2], a[3] + b[3])
end

function scale3(s, a)
    return (s * a[1], s * a[2], s * a[3])
end

function strand_frenet_section_basis(cx::Real, cy::Real, p)
    if hypot(cx, cy) <= 1.0e-14 || abs(get(p, "twist_angle", 0.0)) <= 1.0e-14
        return (
            center = (Float64(cx), Float64(cy), 0.0),
            e1 = (1.0, 0.0, 0.0),
            e2 = (0.0, 1.0, 0.0),
        )
    end

    theta = atan(cy, cx)
    er = (cos(theta), sin(theta), 0.0)
    et = (-sin(theta), cos(theta), 0.0)
    alpha = deg2rad(p["alpha_deg"])
    tangent = unit3(add3(scale3(sin(alpha), et),
                           scale3(cos(alpha), (0.0, 0.0, 1.0))))
    normal = scale3(-1.0, er)
    binormal = unit3(cross3(tangent, normal))
    return (
        center = (Float64(cx), Float64(cy), 0.0),
        e1 = normal,
        e2 = binormal,
    )
end

# 3. FRENET O-GRID GEOMETRY

function make_strand_ogrid_3d(center, r, core_factor, lc;
                              e1 = (1.0, 0.0, 0.0),
                              e2 = (0.0, 1.0, 0.0),
                              outer_angles = (0.0, pi / 2, pi, 3pi / 2))
    geo = gmsh.model.geo
    point_at(rad, ang) = add3(center,
                               add3(scale3(rad * cos(ang), e1),
                                     scale3(rad * sin(ang), e2)))

    c = geo.addPoint(center..., lc)
    outer = Int[]
    for ang in outer_angles
        xyz = point_at(r, ang)
        push!(outer, geo.addPoint(xyz..., lc))
    end

    s = core_factor * r
    inner = Int[]
    for ang in outer_angles
        xyz = point_at(s, ang)
        push!(inner, geo.addPoint(xyz..., lc))
    end

    n = length(outer)
    arcs = Int[]
    radials = Int[]
    inner_edges = Int[]
    for k in 1:n
        k1 = mod1(k + 1, n)
        push!(arcs, geo.addCircleArc(outer[k], c, outer[k1]))
        push!(radials, geo.addLine(outer[k], inner[k]))
        push!(inner_edges, geo.addLine(inner[k], inner[k1]))
    end

    ring_surfs = Int[]
    for k in 1:n
        k1 = mod1(k + 1, n)
        loop = geo.addCurveLoop([arcs[k], radials[k1], -inner_edges[k], -radials[k]])
        push!(ring_surfs, geo.addPlaneSurface([loop]))
    end
    core_surf = geo.addPlaneSurface([geo.addCurveLoop(inner_edges)])

    return Dict(
        "center" => c,
        "outer_pts" => outer,
        "inner_pts" => inner,
        "arcs" => arcs,
        "radials" => radials,
        "inner_edges" => inner_edges,
        "ring_surfs" => ring_surfs,
        "surfs" => vcat(ring_surfs, [core_surf]),
        "n_arcs" => n,
    )
end

function build_cable7_quad_contact_model_frenet_sections!(p)
    centers_data = build_centers_data(p)
    contact_pairs = build_contact_pairs(centers_data, p["contact_tol"])

    strands = []
    contact_markers = add_contact_seed_markers(centers_data, contact_pairs, p)
    contact_arc_points = add_contact_semicircle_markers(centers_data, contact_pairs, p)

    recombine_2d = get(p, "recombine_2d", p["recombine"])
    recombine_3d = get(p, "recombine_3d", p["recombine"])

    for (i, (cx, cy, r_strand)) in enumerate(centers_data)
        basis = i == 1 ? (
            center = (Float64(cx), Float64(cy), 0.0),
            e1 = (1.0, 0.0, 0.0),
            e2 = (0.0, 1.0, 0.0),
        ) : strand_frenet_section_basis(cx, cy, p)
        st = make_strand_ogrid_3d(basis.center, r_strand, p["core_factor"], p["mesh_h"];
                                  e1 = basis.e1,
                                  e2 = basis.e2,
                                  outer_angles = (0.0, pi / 2, pi, 3pi / 2))
        apply_transfinite_and_recombine!(
            st, p["n_theta"], p["n_radial"], p["p_radial"];
            use_transfinite = p["use_transfinite"],
            recombine = recombine_2d)
        push!(strands, st)
    end

    gmsh.model.geo.synchronize()

    contact_refinement_points = vcat(contact_markers.sweep_points, contact_arc_points)
    contact_curves = sweep_contact_markers(contact_refinement_points, p)

    back_surfs = Int[]
    front_surfs = Int[]
    strand_vols = Vector{Vector{Int}}()
    helical_mode = abs(p["twist_angle"]) > 1.0e-14

    for (sid, st) in enumerate(strands)
        vols_i = Int[]
        for surf in st["surfs"]
            push!(back_surfs, surf)
            if helical_mode && sid != 1
                out = gmsh.model.geo.twist(
                    [(2, surf)],
                    0.0, 0.0, 0.0,
                    0.0, 0.0, p["t"],
                    0.0, 0.0, 1.0,
                    p["twist_angle"],
                    [p["n_z_elems"]],
                    [1.0],
                    recombine_3d)
            else
                out = gmsh.model.geo.extrude(
                    [(2, surf)],
                    0.0, 0.0, p["t"],
                    [p["n_z_elems"]],
                    [1.0],
                    recombine_3d)
            end
            push!(front_surfs, out[1][2])
            push!(vols_i, out[2][2])
        end
        push!(strand_vols, vols_i)
    end

    gmsh.model.geo.synchronize()

    for (i, vols_i) in enumerate(strand_vols)
        pg = gmsh.model.addPhysicalGroup(3, vols_i)
        gmsh.model.setPhysicalName(3, pg, i == 1 ? "CORE" : "OUTER_STRAND_$(i - 1)")
    end
    pg_back = gmsh.model.addPhysicalGroup(2, back_surfs)
    gmsh.model.setPhysicalName(2, pg_back, "BACK")
    pg_front = gmsh.model.addPhysicalGroup(2, front_surfs)
    gmsh.model.setPhysicalName(2, pg_front, "FRONT")

    if !isempty(contact_curves)
        pgc = gmsh.model.addPhysicalGroup(1, contact_curves)
        gmsh.model.setPhysicalName(1, pgc, "CONTACT_LINES")
    end

    set_contact_refinement_field!(p, contact_curves)

    return (
        back = back_surfs,
        front = front_surfs,
        contact_curves = contact_curves,
        strand_vols = strand_vols,
        strands = strands,
        contact_markers = contact_markers,
        centers_data = centers_data,
        contact_pairs = contact_pairs,
    )
end

# 4. CONTACT WELDING AND MESH COMPACTION

function contact_weld_mapping_with_capture_tol(used::Vector{Int}, xyz_of_tag, p,
                                                capture_tol::Real;
                                                owner_sets = nothing)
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

    return tag_to_new, new_xyz, length(used) - length(new_xyz), capture_tol
end

function compact_return_data_frenet_sections(elements, p;
                                             back_surfs = nothing,
                                             front_surfs = nothing,
                                             strand_vols = nothing)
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
                                 nodes_by_tag, p; front = false),
            sorted_section_nodes(Int.(gmsh.model.mesh.getNodesForPhysicalGroup(2, front_phys)[1]),
                                 nodes_by_tag, p; front = true),
        )
    else
        sorted_paired_section_nodes(back_surfs, front_surfs, nodes_by_tag, p)
    end

    used = sort(unique(vec(elements)))
    owner_sets = strand_vols === nothing ? nothing : node_strand_membership(strand_vols)
    capture_tol = max(contact_weld_capture_tolerance(p),
                      1.25 * get(p, "mesh_contact_h", 1.0e-6))
    tag_to_new, new_xyz, n_welded, weld_tol =
        contact_weld_mapping_with_capture_tol(used, tag -> nodes_by_tag[tag], p,
                                               capture_tol; owner_sets = owner_sets)
    n_welded > 0 && @info "compact_return_data_frenet_sections : welded $n_welded contact nodes (tol = $weld_tol)"

    compact_elements = reshape([tag_to_new[Int(tag)] for tag in vec(elements)], size(elements))
    nodes_xyz = zeros(Float64, length(new_xyz), 3)
    for i in eachindex(new_xyz)
        nodes_xyz[i, 1] = new_xyz[i][1]
        nodes_xyz[i, 2] = new_xyz[i][2]
        nodes_xyz[i, 3] = new_xyz[i][3]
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
        error("BACK et FRONT n'ont pas le meme nombre de noeuds apres soudure")

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = Int[i for i in 1:size(nodes_xyz, 1) if !(i in boundary)]
    return compact_elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function generate_cable_mesh_and_retrieve_wfem_data_frenet_sections(
    output_file, element_type, element_order;
    n_layers::Int = 1,
    n_cyl::Int = 7,
    show_gui::Bool = false,
    alpha_deg::Union{Nothing,Real} = nothing,
    cable_thickness::Union{Nothing,Real} = nothing,
    r_center::Union{Nothing,Real} = nothing,
    r_outer::Union{Nothing,Real} = nothing,
    helix_radius::Union{Nothing,Real} = nothing,
    R1::Float64 = 2.5e-3,
    R2::Float64 = 2.5e-3,
    mesh_contact_h::Float64 = R1 / 100.0,
    mesh_h::Float64 = R1 / 8.0,
    contact_half_width::Union{Nothing,Real} = nothing,
    contact_nodes::Union{Nothing,Int} = nothing,
    field_sampling::Union{Nothing,Int} = nothing,
    audit_contact_welds::Bool = false)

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
        p["p2"] = parallel_case ? Inf : 2pi * p["helix_radius"] / tan(alpha)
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
    p["twist_angle"] = isfinite(p["p2"]) ? (p["t"] / p["p2"]) * 2pi : 0.0
    p["frenet_outer_sections"] = true

    family = get_element_family(element_type)
    if family in (:Tet, :Pri, :Hex) && element_order != 1
        error("The cable mesh routes currently support linear Tet4, Pri6 and Hex8 only.")
    end
    p["recombine_2d"] = family == :Hex
    p["recombine_3d"] = family == :Hex || family == :Pri
    p["recombine"] = p["recombine_2d"]

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", p["terminal"])
        gmsh.model.add("cable7_frenet_sections")
        configure_mesh_options!(p)
        model_data = build_cable7_quad_contact_model_frenet_sections!(p)

        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(p["element_order"])

        if !isempty(output_file)
            gmsh.write(output_file)
        end

        elements = extract_volume_elements(element_type, element_order)
        if audit_contact_welds
            compact_return_data(elements, p;
                                back_surfs = model_data.back,
                                front_surfs = model_data.front,
                                strand_vols = model_data.strand_vols,
                                audit_contact_welds = true)
        end
        return compact_return_data_frenet_sections(elements, p;
                                                   back_surfs = model_data.back,
                                                   front_surfs = model_data.front,
                                                   strand_vols = model_data.strand_vols)
    finally
        show_gui && gmsh.fltk.run()
        gmsh.finalize()
    end
end

# 5. FRENET-SECTION CELL BUILDERS

function build_cable7_cell_frenet_sections(; element_type::Symbol = :Pri6,
                                             E::Real = 210.0e9,
                                             nu::Real = 0.3,
                                             rho::Real = 7800.0,
                                             output_file::String = "",
                                             show_gui::Bool = false,
                                             n_layers::Int = 1,
                                             n_cyl::Int = 7,
                                             element_order::Int = 1,
                                             int_order::Int = 2,
                                             P_0::Real = 0.0,
                                             alpha_deg::Union{Nothing,Real} = nothing,
                                             cable_thickness::Union{Nothing,Real} = nothing,
                                             r_center::Union{Nothing,Real} = nothing,
                                             r_outer::Union{Nothing,Real} = nothing,
                                             helix_radius::Union{Nothing,Real} = nothing,
                                             mesh_contact_h::Union{Nothing,Real} = nothing,
                                             mesh_h::Union{Nothing,Real} = nothing,
                                             contact_half_width::Union{Nothing,Real} = nothing,
                                             contact_nodes::Union{Nothing,Int} = nothing,
                                             field_sampling::Union{Nothing,Int} = nothing)
    geom_params = resolved_cable7_geometry(alpha_deg = alpha_deg,
                                            cable_thickness = cable_thickness,
                                            r_center = r_center,
                                            r_outer = r_outer,
                                            helix_radius = helix_radius)
    P_phys_mesh = P_0 == 0 ? 0.0 :
                  P_0 * rho * steel_cs(E = E, nu = nu, rho = rho)^2 *
                  geom_params.r_center / 1.0e5
    contact_half_width_mesh = contact_half_width === nothing && P_phys_mesh > 0 ?
                              semi_contact_length(P_phys_mesh, geom_params.r_center, E, nu) :
                              contact_half_width

    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        generate_cable_mesh_and_retrieve_wfem_data_frenet_sections(
            output_file, element_type, element_order;
            n_layers = n_layers,
            n_cyl = n_cyl,
            show_gui = show_gui,
            alpha_deg = geom_params.alpha_deg,
            cable_thickness = geom_params.L,
            r_center = geom_params.r_center,
            r_outer = geom_params.r_outer,
            helix_radius = geom_params.helix_radius,
            mesh_contact_h = mesh_contact_h === nothing ? geom_params.r_center / 100 : Float64(mesh_contact_h),
            mesh_h = mesh_h === nothing ? geom_params.r_center / 8 : Float64(mesh_h),
            contact_half_width = contact_half_width_mesh,
            contact_nodes = contact_nodes,
            field_sampling = field_sampling)

    elements, ind_BACK, ind_FRONT, ind_I, _ =
        remap_tags(elements, ind_BACK, ind_FRONT, ind_I)
    nodes = nodes_xyz isa Matrix{Float64} ? nodes_xyz : Matrix{Float64}(nodes_xyz)

    dim = 3
    mat = ElasticMaterial(dim; E = E, ν = nu, ρ = rho)
    geom = precompute_geometric_data(element_type, int_order, dim, elements, nodes, mat)
    assembled = assemble_KMF(elements, nodes, mat, dim, geom; compute_mass = :consistent)
    K, M = assembled.K, assembled.M

    if P_0 != 0
        a0 = geom_params.r_center
        prm = PrestressParams(a0, E, nu, P_phys_mesh,
                              strand_centers(r_center = geom_params.r_center,
                                              r_outer = geom_params.r_outer,
                                              helix_radius = geom_params.helix_radius),
                              prestress_pairs())
        prestress_fn = cable7_prestress_field_factory(prm)
        K = K + assemble_K_sigma(elements, nodes, mat, dim, geom, prestress_fn)
    end

    dpn = 3
    expand(idx) = vcat([(dpn * (n - 1) + 1):(dpn * n) for n in idx]...)
    dofL_global = expand(ind_BACK)
    dofR_global = expand(ind_FRONT)
    dofI_global = expand(ind_I)
    nL = length(dofL_global)
    nR = length(dofR_global)
    nI = length(dofI_global)

    perm = vcat(dofL_global, dofR_global, dofI_global)
    T = screw_coordinate_transform(nL, nR, nI, geom_params.twist_angle)
    K = T' * (K[perm, perm] * T)
    M = T' * (M[perm, perm] * T)

    new_dofL = collect(1:nL)
    new_dofR = collect((nL + 1):(nL + nR))
    new_dofI = collect((nL + nR + 1):(nL + nR + nI))
    master = vcat(new_dofL, new_dofR)
    KMM = K[master, master]
    MMM = M[master, master]
    KMI = isempty(new_dofI) ? spzeros(length(master), 0) : K[master, new_dofI]
    KIM = isempty(new_dofI) ? spzeros(0, length(master)) : K[new_dofI, master]
    KII = isempty(new_dofI) ? spzeros(0, 0) : K[new_dofI, new_dofI]
    MMI = isempty(new_dofI) ? spzeros(length(master), 0) : M[master, new_dofI]
    MIM = isempty(new_dofI) ? spzeros(0, length(master)) : M[new_dofI, master]
    MII = isempty(new_dofI) ? spzeros(0, 0) : M[new_dofI, new_dofI]

    params = (
        a = geom_params.r_center,
        L = geom_params.L,
        r_center = geom_params.r_center,
        r_outer = geom_params.r_outer,
        helix_radius = geom_params.helix_radius,
        alpha_deg = geom_params.alpha_deg,
        twist_angle = geom_params.twist_angle,
        dof_permutation = perm,
        E = E,
        nu = nu,
        rho = rho,
        cs = steel_cs(E = E, nu = nu, rho = rho),
        cl = steel_cl(E = E, nu = nu, rho = rho),
        n_cyl = n_cyl,
        n_left = nL,
        n_right = nR,
        n_internal = nI,
        section_construction = :frenet_outer_sections,
    )

    return (
        K = K, M = M,
        dofL = new_dofL, dofR = new_dofR, dofI = new_dofI,
        master = master,
        KMM = KMM, MMM = MMM,
        KMI = KMI, KIM = KIM, KII = KII,
        MMI = MMI, MIM = MIM, MII = MII,
        KII_factor = isempty(new_dofI) ? nothing : factorize(KII),
        nodes = nodes, elements = elements,
        ind_BACK = ind_BACK, ind_FRONT = ind_FRONT, ind_I = ind_I,
        params = params,
    )
end

function build_treyssede2016_fig5_cell_frenet_sections(; kwargs...)
    ref = treyssede2016_fig5_reference(rc = get(kwargs, :r0, 2.7e-3))
    r0 = get(kwargs, :r0, 2.7e-3)
    outer_radius_ratio = get(kwargs, :outer_radius_ratio, 0.967)
    E = get(kwargs, :E, 2.17e11)
    nu = get(kwargs, :nu, 0.28)
    rho = get(kwargs, :rho, 7800.0)
    epsilon = get(kwargs, :epsilon, 0.006)
    contact_nodes = get(kwargs, :contact_nodes, 13)
    use_hertz_contact_geometry = get(kwargs, :use_hertz_contact_geometry, true)
    cable_thickness = get(kwargs, :cable_thickness, nothing)
    r1 = outer_radius_ratio * r0
    contact = treyssede2016_contact_summary(rc = r0,
                                            rp_over_rc = outer_radius_ratio,
                                            E = E,
                                            nu = nu,
                                            epsilon = epsilon,
                                            alpha_deg = ref.alpha_deg)
    updated = appendix_updated_layer1_geometry(ref, contact)
    helix_radius = use_hertz_contact_geometry ? updated.helix_radius : r0 + r1
    alpha_eff = use_hertz_contact_geometry ? updated.alpha_deg : ref.alpha_deg
    cell_length = cable_thickness === nothing && use_hertz_contact_geometry ?
                  updated.cell_length :
                  cable_thickness
    mesh_contact_h_default = use_hertz_contact_geometry ?
                             contact.a_contact / max(1, (contact_nodes - 1) / 2) :
                             nothing
    mesh_contact_h = get(kwargs, :mesh_contact_h, mesh_contact_h_default)

    return build_cable7_cell_frenet_sections(;
        element_type = get(kwargs, :element_type, :Tet4),
        n_layers = get(kwargs, :n_layers, 4),
        P_0 = get(kwargs, :P_0, 0.0),
        alpha_deg = alpha_eff,
        cable_thickness = cell_length,
        r_center = r0,
        r_outer = r1,
        helix_radius = helix_radius,
        E = E,
        nu = nu,
        rho = rho,
        mesh_contact_h = mesh_contact_h,
        mesh_h = get(kwargs, :mesh_h, nothing),
        contact_half_width = use_hertz_contact_geometry ? contact.a_contact : nothing,
        contact_nodes = use_hertz_contact_geometry ? contact_nodes : 1,
        field_sampling = get(kwargs, :field_sampling, nothing),
        output_file = get(kwargs, :output_file, ""),
        show_gui = get(kwargs, :show_gui, false),
    )
end

# 6. HELICAL-J BOUNDARY TRANSFORM

function helical_J_at_xyz(x::Real, y::Real, p2::Real; rtol::Real = 1.0e-14)
    isfinite(p2) || error("p2 must be finite for a helical J transform.")
    r = hypot(x, y)
    theta = r > rtol ? atan(y, x) : 0.0
    er = (cos(theta), sin(theta), 0.0)
    et = (-sin(theta), cos(theta), 0.0)
    ez = (0.0, 0.0, 1.0)

    ell = hypot(2pi * r, p2)
    sh = ell > rtol ? 2pi * r / ell : 0.0
    ch = ell > rtol ? p2 / ell : sign(p2)

    # Columns: helical tangent, radial direction, normal in the theta-z plane.
    gh = (sh * et[1] + ch * ez[1],
          sh * et[2] + ch * ez[2],
          sh * et[3] + ch * ez[3])
    gn = (ch * et[1] - sh * ez[1],
          ch * et[2] - sh * ez[2],
          ch * et[3] - sh * ez[3])

    return [
        gh[1] er[1] gn[1]
        gh[2] er[2] gn[2]
        gh[3] er[3] gn[3]
    ]
end

function boundary_helical_J_transform(ind_BACK, ind_FRONT, nodes_xyz, p2::Real)
    boundary_nodes = vcat(ind_BACK, ind_FRONT)
    nd = 3 * length(boundary_nodes)
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    sizehint!(rows, 9 * length(boundary_nodes))
    sizehint!(cols, 9 * length(boundary_nodes))
    sizehint!(vals, 9 * length(boundary_nodes))

    for (a, node) in enumerate(boundary_nodes)
        x = nodes_xyz[node, 1]
        y = nodes_xyz[node, 2]
        J = helical_J_at_xyz(x, y, p2)
        block = inv(transpose(J))
        offset = 3 * (a - 1)
        for i in 1:3, j in 1:3
            v = block[i, j]
            if v != 0.0
                push!(rows, offset + i)
                push!(cols, offset + j)
                push!(vals, v)
            end
        end
    end

    return sparse(rows, cols, vals, nd, nd)
end

function apply_helical_J_transform(KMM, MMM, ind_BACK, ind_FRONT, nodes_xyz,
                                   alpha_deg::Real, L::Real, p2::Real;
                                   return_transform::Bool = false)
    T = boundary_helical_J_transform(ind_BACK, ind_FRONT, nodes_xyz, p2)
    Kt = T' * (KMM * T)
    Mt = T' * (MMM * T)
    meta = (
        alpha_deg = Float64(alpha_deg),
        L = Float64(L),
        p2 = Float64(p2),
        transform = :helical_J,
        convention = "q = J' * u_cart, u_cart = inv(J') * q",
    )
    return return_transform ? (KMM = Kt, MMM = Mt, T = T, meta = meta) :
                              (KMM = Kt, MMM = Mt, meta = meta)
end

function apply_helical_J_transform!(args...; kwargs...)
    @warn "apply_helical_J_transform! returns transformed sparse matrices; it does not mutate the sparse pattern in-place."
    return apply_helical_J_transform(args...; kwargs...)
end

# 7. CELL TRANSFORMS AND IDENTITY PROBE

function replace_cell_matrices(cell, K, M; params = cell.params)
    nL = length(cell.dofL)
    nR = length(cell.dofR)
    nI = length(cell.dofI)
    new_dofL = collect(1:nL)
    new_dofR = collect((nL + 1):(nL + nR))
    new_dofI = collect((nL + nR + 1):(nL + nR + nI))
    master = vcat(new_dofL, new_dofR)

    KMM = K[master, master]
    MMM = M[master, master]
    KMI = isempty(new_dofI) ? spzeros(length(master), 0) : K[master, new_dofI]
    KIM = isempty(new_dofI) ? spzeros(0, length(master)) : K[new_dofI, master]
    KII = isempty(new_dofI) ? spzeros(0, 0) : K[new_dofI, new_dofI]
    MMI = isempty(new_dofI) ? spzeros(length(master), 0) : M[master, new_dofI]
    MIM = isempty(new_dofI) ? spzeros(0, length(master)) : M[new_dofI, master]
    MII = isempty(new_dofI) ? spzeros(0, 0) : M[new_dofI, new_dofI]

    return merge(cell, (
        K = K,
        M = M,
        dofL = new_dofL,
        dofR = new_dofR,
        dofI = new_dofI,
        master = master,
        KMM = KMM,
        MMM = MMM,
        KMI = KMI,
        KIM = KIM,
        KII = KII,
        MMI = MMI,
        MIM = MIM,
        MII = MII,
        KII_factor = isempty(new_dofI) ? nothing : factorize(KII),
        params = params,
    ))
end

function undo_screw_transform_cell(cell;
                                   twist_angle::Real = cell.params.twist_angle)
    nL = length(cell.dofL)
    nR = length(cell.dofR)
    nI = length(cell.dofI)
    Ts = screw_coordinate_transform(nL, nR, nI, twist_angle)

    # build_cable7_cell stores K,M after K_screw = Ts' * K_cart * Ts.
    # This probe maps back to the permuted Cartesian boundary basis.
    Kt = Ts * (cell.K * Ts')
    Mt = Ts * (cell.M * Ts')
    params = merge(cell.params, (
        boundary_transform = :identity_from_screw,
        boundary_screw_undo_twist_angle = Float64(twist_angle),
    ))

    return replace_cell_matrices(cell, Kt, Mt; params = params)
end

function run_identity_boundary_twisted7_probe(; save_fig::Bool = true,
                                              fig_savepath = joinpath(@__DIR__, "figure", "probes", "twisted7_identity_boundary_probe.png"),
                                              element_type::Symbol = :Tet4,
                                              n_layers::Int = 4,
                                              contact_nodes::Int = 13,
                                              Omega_min::Real = 0.02,
                                              Omega_max::Real = 1.8,
                                              n_freq::Int = 40,
                                              nfixed::Int = 160,
                                              nev::Int = 80,
                                              initial_lcc_modes::Union{Nothing,Int} = 200,
                                              max_lcc_modes::Union{Nothing,Int} = 400,
                                              fmax_factor::Real = 100.0,
                                              verbose::Bool = true,
                                              kwargs...)
    verbose && println("[identity-boundary twisted7 probe] building screw-transformed reference cell ...")
    cell0 = build_treyssede2016_fig5_cell(;
        element_type = element_type,
        n_layers = n_layers,
        contact_nodes = contact_nodes,
        kwargs...)

    verbose && println("[identity-boundary twisted7 probe] undoing screw transform ...")
    cellI = undo_screw_transform_cell(cell0)

    result = run_twisted_validation(;
        cell = cellI,
        save_fig = save_fig,
        fig_savepath = fig_savepath,
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        nfixed = nfixed,
        nev = nev,
        initial_lcc_modes = initial_lcc_modes,
        max_lcc_modes = max_lcc_modes,
        fmax_factor = fmax_factor,
        verbose = verbose)

    return merge(result, (
        screw_cell = cell0,
        identity_cell = cellI,
    ))
end

function helical_J_transform_cell(cell;
                                  alpha_deg::Real = cell.params.alpha_deg,
                                  L::Real = cell.params.L,
                                  p2::Real = abs(cell.params.twist_angle) > 1.0e-14 ?
                                             2pi * cell.params.L / cell.params.twist_angle :
                                             Inf,
                                  undo_existing_screw::Bool = true)
    nL = length(cell.dofL)
    nR = length(cell.dofR)
    nI = length(cell.dofI)

    Tb = boundary_helical_J_transform(cell.ind_BACK, cell.ind_FRONT,
                                       cell.nodes, p2)
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    sizehint!(rows, nnz(Tb) + nI)
    sizehint!(cols, nnz(Tb) + nI)
    sizehint!(vals, nnz(Tb) + nI)
    for col in 1:size(Tb, 2)
        for ptr in Tb.colptr[col]:(Tb.colptr[col + 1] - 1)
            push!(rows, Tb.rowval[ptr])
            push!(cols, col)
            push!(vals, Tb.nzval[ptr])
        end
    end
    for i in 1:nI
        d = nL + nR + i
        push!(rows, d)
        push!(cols, d)
        push!(vals, 1.0)
    end
    Tj = sparse(rows, cols, vals, nL + nR + nI, nL + nR + nI)

    K0 = cell.K
    M0 = cell.M
    if undo_existing_screw
        Ts = screw_coordinate_transform(nL, nR, nI, cell.params.twist_angle)
        K0 = Ts * (K0 * Ts')
        M0 = Ts * (M0 * Ts')
    end

    Kt = Tj' * (K0 * Tj)
    Mt = Tj' * (M0 * Tj)
    params = merge(cell.params, (
        boundary_transform = :helical_J,
        helical_J_alpha_deg = Float64(alpha_deg),
        helical_J_L = Float64(L),
        helical_J_p2 = Float64(p2),
        helical_J_undo_existing_screw = undo_existing_screw,
    ))

    return replace_cell_matrices(cell, Kt, Mt; params = params)
end

# 8. NONDENSE DISPERSION AND HELICAL-J PROBE

function compute_twisted7_dispersion_nodense(cell;
                                             Omega_min::Real = 0.02,
                                             Omega_max::Real = 1.8,
                                             n_freq::Int = 40,
                                             method::Symbol = :alvaro_sparse,
                                             nev::Int = 80,
                                             partial_solver::Symbol = :auto,
                                             vg_method::Symbol = :energy,
                                             tol_unit::Real = 5e-2,
                                             attn_max::Real = 1e-3,
                                             kL_min::Real = 1e-8,
                                             tol::Real = 1e-8,
                                             restarts::Int = 120,
                                             condensation::Symbol = :approx1)
    return compute_dispersion(cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        method = method,
        nev = nev,
        partial_solver = partial_solver,
        vg_method = vg_method,
        tol_unit = tol_unit,
        attn_max = attn_max,
        kL_min = kL_min,
        tol = tol,
        restarts = restarts,
        condensation = condensation)
end

function run_helical_J_twisted7_probe(; save_fig::Bool = true,
                                      fig_savepath = joinpath(@__DIR__, "figure", "probes", "twisted7_helicalJ_probe_dispersion.png"),
                                      element_type::Symbol = :Tet4,
                                      n_layers::Int = 4,
                                      contact_nodes::Int = 13,
                                      Omega_min::Real = 0.02,
                                      Omega_max::Real = 1.8,
                                      n_freq::Int = 40,
                                      nev::Int = 80,
                                      condensation::Symbol = :approx1,
                                      vmin::Real = 0.0,
                                      vmax::Real = 2.5,
                                      verbose::Bool = true,
                                      kwargs...)
    verbose && println("[helical-J twisted7 probe] building reference cell ...")
    cell0 = build_treyssede2016_fig5_cell(;
        element_type = element_type,
        n_layers = n_layers,
        contact_nodes = contact_nodes,
        kwargs...)

    verbose && println("[helical-J twisted7 probe] applying boundary J transform ...")
    cellJ = helical_J_transform_cell(cell0)

    verbose && println("[helical-J twisted7 probe] dispersion with condensation = $(condensation) ...")
    disp = compute_twisted7_dispersion_nodense(cellJ;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        nev = nev,
        condensation = condensation)

    verbose && print_twisted7_probe_summary(disp)
    fig = save_fig ? plot_twisted7_probe_dispersion(disp;
                                                    savepath = fig_savepath,
                                                    title = "Twisted seven-wire strand - helical J probe",
                                                    vmin = vmin,
                                                    vmax = vmax) :
          nothing

    return (
        cell = cellJ,
        base_cell = cell0,
        dispersion = disp,
        fig = fig,
    )
end

# 9. HIGH-FREQUENCY PROBES

function run_twisted_highomega_probe(; save_fig::Bool = true,
                                      fig_savepath = joinpath(@__DIR__, "figure", "probes", "twisted7_probe_dispersion.png"),
                                      element_type::Symbol = :Tet4,
                                      n_layers::Int = 4,
                                      reduction::Symbol = :gbms,
                                      Omega_min::Real = 1.0e-6,
                                      Omega_max::Real = 2.0,
                                      n_freq::Int = 200,
                                      nfixed::Int = 200,
                                      nev::Int = 80,
                                      initial_lcc_modes::Union{Nothing,Int} = 140,
                                      max_lcc_modes::Union{Nothing,Int} = 240,
                                      lcc_growth::Real = 1.5,
                                      fmax_factor::Real = 2.0,
                                      n_bar::Real = 3.5,
                                      mac_threshold::Real = 0.6,
                                      contact_nodes::Int = 13,
                                      max_modes_per_frequency::Union{Nothing,Int} = nothing,
                                      vmin::Real = 0.0,
                                      vmax::Real = 2.0,
                                      verbose::Bool = true,
                                      kwargs...)
    result = run_twisted_validation(;
        do_dispersion = true,
        save_fig = false,
        check_notch = false,
        check_branch_richness = false,
        element_type = element_type,
        n_layers = n_layers,
        reduction = reduction,
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        nfixed = nfixed,
        nev = nev,
        initial_lcc_modes = initial_lcc_modes,
        max_lcc_modes = max_lcc_modes,
        lcc_growth = lcc_growth,
        fmax_factor = fmax_factor,
        n_bar = n_bar,
        mac_threshold = mac_threshold,
        contact_nodes = contact_nodes,
        max_modes_per_frequency = max_modes_per_frequency,
        verbose = verbose,
        kwargs...)

    verbose && result.dispersion !== nothing &&
        print_twisted7_probe_summary(result.dispersion)
    probe_title = @sprintf("Twisted seven-wire strand (twist angle = %.1f°)",
                           result.reference.alpha_deg)
    fig = save_fig && result.dispersion !== nothing ?
          plot_twisted7_probe_dispersion(result.dispersion;
                                         savepath = fig_savepath,
                                         title = probe_title,
                                         vmin = vmin,
                                         vmax = vmax) :
          nothing

    return merge(result, (probe_fig = fig,))
end

function run_twisted_highomega_probe_safe(; save_fig::Bool = true,
                                           fig_savepath = joinpath(@__DIR__, "figure", "probes", "twisted7_probe_dispersion_safe.png"),
                                           kwargs...)
    return run_twisted_highomega_probe(;
        save_fig = save_fig,
        fig_savepath = fig_savepath,
        nfixed = 160,
        nev = 80,
        initial_lcc_modes = 120,
        max_lcc_modes = 240,
        lcc_growth = 1.25,
        fmax_factor = 4.0,
        n_bar = 2.5,
        contact_nodes = 9,
        kwargs...)
end
