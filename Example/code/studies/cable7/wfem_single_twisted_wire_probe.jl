# include(joinpath(@__DIR__, "wfem_cable7_base.jl"))

# 1. DEPENDENCIES AND ARTICLE REFERENCE

using Gmsh: gmsh
using LinearAlgebra
using SparseArrays
using Printf
using CairoMakie

# Ce probe s'appuie sur wfem_cable7_base.jl : il en tire steel_cs, les imports
# HomoLib (ElasticMaterial, precompute_geometric_data, assemble_KMF), tri_cable
# (-> GMSH_ELEM_CODE), wave_speeds et le module Cable7Prestress. La reorg studies/
# l'en avait detache ; on le charge ici de facon idempotente pour que le probe
# reste autonome quelle que soit la chaine d'include qui y mene.
isdefined(@__MODULE__, :steel_cs) ||
    include(joinpath(@__DIR__, "wfem_cable7_base.jl"))

function treyssede2008_table2_reference(; a::Real = 2.5e-3,
                                          E::Real = 210.0e9,
                                          nu::Real = 0.30,
                                          rho::Real = 7800.0)
    alpha = deg2rad(45.0)
    R = 2.0 * a
    Lz = 2 * pi * R / tan(alpha)
    ell = hypot(2 * pi * R, Lz)
    return (
        source = "Treyssede 2008, Elastic waves in helical waveguides, Table 2",
        a = Float64(a),
        helix_radius = R,
        alpha_deg = 45.0,
        Omega = 1.0,
        Lz_turn = Lz,
        arc_turn = ell,
        E = Float64(E),
        nu = Float64(nu),
        rho = Float64(rho),
        cs = steel_cs(E = E, nu = nu, rho = rho),
        ka = (
            L01 = 0.6038 + 0.0im,
            torsion = 0.8775 + 0.0im,
            F11_minus = 1.2756 + 0.0im,
            F11_plus = 1.7162 + 0.0im,
            F12 = 0.2524 + 0.7153im,
        ),
    )
end

# 2. CROSS-SECTION MESH AND HELICAL FRAME

function single_wire_disk_mesh(radius::Real, mesh_h::Real)
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("single_wire_section")
        geo = gmsh.model.geo

        c = geo.addPoint(0.0, 0.0, 0.0, mesh_h)
        p1 = geo.addPoint(radius, 0.0, 0.0, mesh_h)
        p2 = geo.addPoint(0.0, radius, 0.0, mesh_h)
        p3 = geo.addPoint(-radius, 0.0, 0.0, mesh_h)
        p4 = geo.addPoint(0.0, -radius, 0.0, mesh_h)
        arcs = [
            geo.addCircleArc(p1, c, p2),
            geo.addCircleArc(p2, c, p3),
            geo.addCircleArc(p3, c, p4),
            geo.addCircleArc(p4, c, p1),
        ]
        loop = geo.addCurveLoop(arcs)
        surf = geo.addPlaneSurface([loop])
        geo.synchronize()

        gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(1)

        types, _, conns = gmsh.model.mesh.getElements(2, surf)
        idx = findfirst(==(GMSH_ELEM_CODE[:Tri3]), types)
        isnothing(idx) && error("No Tri3 section mesh was generated.")
        raw_tri = reshape(Int.(conns[idx]), 3, :)'

        node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
        nodes_by_tag = Dict{Int,Tuple{Float64,Float64}}()
        for (i, tag) in enumerate(Int.(node_tags))
            nodes_by_tag[tag] = (raw_nodes[3i - 2], raw_nodes[3i - 1])
        end

        # Keep only mesh nodes referenced by surface elements. Gmsh construction
        # points such as the circle centre may otherwise become free FE nodes.
        base_tags = sort(unique(vec(raw_tri)))
        tag_to_base = Dict(tag => i for (i, tag) in enumerate(base_tags))
        xy = zeros(Float64, length(base_tags), 2)
        for tag in base_tags
            row = tag_to_base[tag]
            xy[row, 1], xy[row, 2] = nodes_by_tag[tag]
        end

        triangles = Matrix{Int}(undef, size(raw_tri, 1), 3)
        for e in axes(raw_tri, 1), j in 1:3
            triangles[e, j] = tag_to_base[raw_tri[e, j]]
        end
        fix_triangle_orientation!(triangles, xy)

        return triangles, xy
    finally
        gmsh.finalize()
    end
end

function fix_triangle_orientation!(triangles::Matrix{Int}, xy::Matrix{Float64})
    for e in axes(triangles, 1)
        a, b, c = triangles[e, 1], triangles[e, 2], triangles[e, 3]
        xa, ya = xy[a, 1], xy[a, 2]
        xb, yb = xy[b, 1], xy[b, 2]
        xc, yc = xy[c, 1], xy[c, 2]
        area2 = (xb - xa) * (yc - ya) - (xc - xa) * (yb - ya)
        if area2 < 0.0
            triangles[e, 2], triangles[e, 3] = triangles[e, 3], triangles[e, 2]
        end
    end
    return triangles
end

function helical_frame(s::Real, R::Real, Lz_turn::Real, arc_turn::Real)
    theta = 2 * pi * s / arc_turn
    c = cos(theta)
    q = sin(theta)
    center = (R * c, R * q, Lz_turn * s / arc_turn)
    tangent = (-2 * pi * R * q / arc_turn,
                2 * pi * R * c / arc_turn,
                Lz_turn / arc_turn)
    normal = (-c, -q, 0.0)
    binormal = (
        tangent[2] * normal[3] - tangent[3] * normal[2],
        tangent[3] * normal[1] - tangent[1] * normal[3],
        tangent[1] * normal[2] - tangent[2] * normal[1],
    )
    return center, normal, binormal, tangent, theta
end

# 3. PRISMATIC MESHES AND WFEM CELL

function single_helical_wire_prism_mesh(triangles::Matrix{Int},
                                         xy::Matrix{Float64};
                                         helix_radius::Real,
                                         alpha_deg::Real,
                                         turn_fraction::Real,
                                         n_layers::Int)
    n_layers > 0 || error("n_layers must be > 0.")
    0.0 < turn_fraction <= 1.0 || error("turn_fraction must be in (0, 1].")

    alpha = deg2rad(alpha_deg)
    abs(tan(alpha)) > 1.0e-12 || error("alpha_deg must be non-zero for a helical wire.")
    Lz_turn = 2 * pi * helix_radius / tan(alpha)
    arc_turn = hypot(2 * pi * helix_radius, Lz_turn)
    cell_arc = turn_fraction * arc_turn
    twist_angle = 2 * pi * turn_fraction

    nb = size(xy, 1)
    nodes = zeros(Float64, (n_layers + 1) * nb, 3)
    for layer in 0:n_layers
        s = cell_arc * layer / n_layers
        center, normal, binormal, _, _ = helical_frame(s, helix_radius, Lz_turn, arc_turn)
        for i in 1:nb
            x = xy[i, 1]
            y = xy[i, 2]
            row = layer * nb + i
            nodes[row, 1] = center[1] + x * normal[1] + y * binormal[1]
            nodes[row, 2] = center[2] + x * normal[2] + y * binormal[2]
            nodes[row, 3] = center[3] + x * normal[3] + y * binormal[3]
        end
    end

    prisms = Matrix{Int}(undef, n_layers * size(triangles, 1), 6)
    row = 1
    for layer in 0:(n_layers - 1)
        lo = layer * nb
        hi = (layer + 1) * nb
        for e in axes(triangles, 1)
            a, b, c = triangles[e, 1], triangles[e, 2], triangles[e, 3]
            prisms[row, :] .= (lo + a, lo + b, lo + c, hi + a, hi + b, hi + c)
            row += 1
        end
    end

    ind_BACK = collect(1:nb)
    ind_FRONT = collect((n_layers * nb + 1):((n_layers + 1) * nb))
    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = [i for i in axes(nodes, 1) if !(i in boundary)]
    return prisms, nodes, ind_BACK, ind_FRONT, ind_I, (
        L = cell_arc,
        Lz = turn_fraction * Lz_turn,
        Lz_turn = Lz_turn,
        arc_turn = arc_turn,
        twist_angle = twist_angle,
    )
end

function single_straight_wire_prism_mesh(triangles::Matrix{Int},
                                          xy::Matrix{Float64};
                                          cell_length::Real,
                                          n_layers::Int)
    n_layers > 0 || error("n_layers must be > 0.")
    cell_length > 0 || error("cell_length must be > 0.")

    nb = size(xy, 1)
    nodes = zeros(Float64, (n_layers + 1) * nb, 3)
    for layer in 0:n_layers
        z = cell_length * layer / n_layers
        for i in 1:nb
            row = layer * nb + i
            nodes[row, 1] = xy[i, 1]
            nodes[row, 2] = xy[i, 2]
            nodes[row, 3] = z
        end
    end

    prisms = Matrix{Int}(undef, n_layers * size(triangles, 1), 6)
    row = 1
    for layer in 0:(n_layers - 1)
        lo = layer * nb
        hi = (layer + 1) * nb
        for e in axes(triangles, 1)
            a, b, c = triangles[e, 1], triangles[e, 2], triangles[e, 3]
            prisms[row, :] .= (lo + a, lo + b, lo + c, hi + a, hi + b, hi + c)
            row += 1
        end
    end

    ind_BACK = collect(1:nb)
    ind_FRONT = collect((n_layers * nb + 1):((n_layers + 1) * nb))
    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = [i for i in axes(nodes, 1) if !(i in boundary)]
    return prisms, nodes, ind_BACK, ind_FRONT, ind_I, (
        L = Float64(cell_length),
        Lz = Float64(cell_length),
        Lz_turn = Inf,
        arc_turn = Inf,
        twist_angle = 0.0,
    )
end

function cell_from_prism_mesh(elements::Matrix{Int},
                               nodes::Matrix{Float64},
                               ind_BACK::Vector{Int},
                               ind_FRONT::Vector{Int},
                               ind_I::Vector{Int};
                               a::Real,
                               L::Real,
                               twist_angle::Real,
                               boundary_transform::Symbol,
                               E::Real,
                               nu::Real,
                               rho::Real,
                               int_order::Int = 2)
    dim = 3
    mat = ElasticMaterial(dim; E = E, ν = nu, ρ = rho)
    geom = precompute_geometric_data(:Pri6, int_order, dim, elements, nodes, mat)
    assembled = assemble_KMF(elements, nodes, mat, dim, geom; compute_mass = :consistent)
    K, M = assembled.K, assembled.M

    dpn = 3
    expand(idx) = vcat([(dpn * (n - 1) + 1):(dpn * n) for n in idx]...)
    dofL_global = expand(ind_BACK)
    dofR_global = expand(ind_FRONT)
    dofI_global = expand(ind_I)
    master_global = vcat(dofL_global, dofR_global)

    nL = length(dofL_global)
    nR = length(dofR_global)
    nI = length(dofI_global)
    perm = vcat(master_global, dofI_global)

    T = if boundary_transform === :screw
        screw_coordinate_transform(nL, nR, nI, twist_angle)
    elseif boundary_transform === :screw_inverse
        screw_coordinate_transform(nL, nR, nI, -twist_angle)
    elseif boundary_transform === :identity
        speye = sparse(I, nL + nR + nI, nL + nR + nI)
        speye
    else
        error("boundary_transform must be :screw, :screw_inverse or :identity.")
    end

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
    KII_factor = isempty(new_dofI) ? nothing : factorize(KII)

    params = (
        a = Float64(a),
        L = Float64(L),
        twist_angle = Float64(twist_angle),
        boundary_transform = boundary_transform,
        E = Float64(E),
        nu = Float64(nu),
        rho = Float64(rho),
        cs = steel_cs(E = E, nu = nu, rho = rho),
        cl = steel_cl(E = E, nu = nu, rho = rho),
        n_cyl = 1,
        n_left = nL,
        n_right = nR,
        n_internal = nI,
    )

    return (
        K = K, M = M,
        dofL = new_dofL, dofR = new_dofR, dofI = new_dofI,
        master = master,
        KMM = KMM, MMM = MMM,
        KMI = KMI, KIM = KIM, KII = KII,
        MMI = MMI, MIM = MIM, MII = MII,
        KII_factor = KII_factor,
        nodes = nodes, elements = elements,
        ind_BACK = ind_BACK, ind_FRONT = ind_FRONT, ind_I = ind_I,
        params = params,
    )
end

function build_treyssede2008_single_wire_cell(; a::Real = 2.5e-3,
                                                E::Real = 210.0e9,
                                                nu::Real = 0.30,
                                                rho::Real = 7800.0,
                                                helix_radius_ratio::Real = 2.0,
                                                alpha_deg::Real = 45.0,
                                                turn_fraction::Real = 1 / 12,
                                                n_layers::Int = 2,
                                                mesh_h::Real = a / 8,
                                                straight_cell_length_over_a::Real = 1.0,
                                                boundary_transform::Symbol = :screw)
    triangles, xy = single_wire_disk_mesh(a, mesh_h)
    elements, nodes, ind_BACK, ind_FRONT, ind_I, geom = if abs(alpha_deg) <= 1.0e-12
        single_straight_wire_prism_mesh(triangles, xy;
                                         cell_length = straight_cell_length_over_a * a,
                                         n_layers = n_layers)
    else
        single_helical_wire_prism_mesh(triangles, xy;
                                        helix_radius = helix_radius_ratio * a,
                                        alpha_deg = alpha_deg,
                                        turn_fraction = turn_fraction,
                                        n_layers = n_layers)
    end

    cell = cell_from_prism_mesh(elements, nodes, ind_BACK, ind_FRONT, ind_I;
                                a = a,
                                L = geom.L,
                                twist_angle = geom.twist_angle,
                                boundary_transform = boundary_transform,
                                E = E,
                                nu = nu,
                                rho = rho)

    return merge(cell, (
        section = (triangles = triangles, xy = xy),
        helical = geom,
    ))
end

# 4. TABLE-2 MODAL PROBE

function ka_candidates_at_omega(cell, omega::Real;
                                 method::Symbol = :alvaro_sparse,
                                 nev::Int = 80,
                                 tol::Real = 1.0e-9,
                                 restarts::Int = 120,
                                 branch_range::UnitRange{Int} = -3:3)
    modes = wfem_modes(cell, omega;
                       formulation = method,
                       nev = nev,
                       partial_solver = :auto,
                       tol = tol,
                       restarts = restarts)

    a = cell.params.a
    L = cell.params.L
    out = ComplexF64[]
    for m in modes
        lambda = ComplexF64(m.lambda)
        abs(lambda) > eps(Float64) || continue
        base = im * log(lambda) / L
        for b in branch_range
            k = base + (2 * pi * b / L)
            push!(out, k * a)
        end
    end
    return unique(out)
end

function nearest_ka(candidates, target)
    best = 0.0 + 0.0im
    best_err = Inf
    for ka in candidates
        isfinite(real(ka)) && isfinite(imag(ka)) || continue
        err = abs(ka - target)
        if err < best_err
            best = ka
            best_err = err
        end
    end
    return best, best_err
end

function run_treyssede2008_table2_probe(; a::Real = 2.5e-3,
                                          mesh_h::Real = a / 8,
                                          n_layers::Int = 2,
                                          turn_fraction::Real = 1 / 12,
                                          boundary_transform::Symbol = :screw,
                                          method::Symbol = :alvaro_sparse,
                                          nev::Int = 80,
                                          verbose::Bool = true)
    ref = treyssede2008_table2_reference(a = a)
    cell = build_treyssede2008_single_wire_cell(a = a,
                                                E = ref.E,
                                                nu = ref.nu,
                                                rho = ref.rho,
                                                mesh_h = mesh_h,
                                                n_layers = n_layers,
                                                turn_fraction = turn_fraction,
                                                boundary_transform = boundary_transform)
    omega = ref.Omega * ref.cs / ref.a
    candidates = ka_candidates_at_omega(cell, omega;
                                         method = method,
                                         nev = nev)

    rows = NamedTuple[]
    for name in propertynames(ref.ka)
        target = getproperty(ref.ka, name)
        ka, err = nearest_ka(candidates, target)
        push!(rows, (mode = name, computed = ka, reference = target, abs_error = err))
    end

    if verbose
        println("[Treyssede 2008 Table 2] single helical wire")
        @printf("    a = %.6g m, R/a = %.3f, alpha = %.3f deg, Omega = %.3f\n",
                ref.a, ref.helix_radius / ref.a, ref.alpha_deg, ref.Omega)
        @printf("    cell arc/a = %.5f, twist = %.3f deg, boundary = %s\n",
                cell.params.L / cell.params.a,
                rad2deg(cell.params.twist_angle),
                string(cell.params.boundary_transform))
        @printf("    WFEM method = %s\n", string(method))
        @printf("    nodes = %d, elements = %d, BACK/FRONT/I = %d/%d/%d\n",
                size(cell.nodes, 1), size(cell.elements, 1),
                length(cell.ind_BACK), length(cell.ind_FRONT), length(cell.ind_I))
        @printf("    %-12s %-20s %-20s %-12s\n",
                "mode", "computed ka", "reference ka", "abs error")
        for row in rows
            @printf("    %-12s %9.5f%+9.5fi   %9.5f%+9.5fi   %.3e\n",
                    string(row.mode),
                    real(row.computed), imag(row.computed),
                    real(row.reference), imag(row.reference),
                    row.abs_error)
        end
    end

    return (
        reference = ref,
        cell = cell,
        candidates = candidates,
        rows = rows,
    )
end

# 5. BOUNDARY TRANSFORM AND FIGURE-6 VALIDATION

function run_treyssede2008_boundary_transform_probe(;
        transforms = (:screw, :identity, :screw_inverse),
        kwargs...)
    results = NamedTuple[]
    for transform in transforms
        result = run_treyssede2008_table2_probe(;
            boundary_transform = transform,
            kwargs...)
        max_error = maximum(row.abs_error for row in result.rows)
        rms_error = sqrt(sum(row.abs_error^2 for row in result.rows) / length(result.rows))
        push!(results, (
            boundary_transform = transform,
            max_error = max_error,
            rms_error = rms_error,
            result = result,
        ))
    end

    println("[Treyssede 2008 Table 2] boundary transform comparison")
    @printf("    %-16s %-12s %-12s\n", "transform", "max error", "rms error")
    for row in results
        @printf("    %-16s %-12.4e %-12.4e\n",
                string(row.boundary_transform), row.max_error, row.rms_error)
    end
    return results
end

function fig6_branch_range(cell, ka_max::Real)
    spacing = 2 * pi * cell.params.a / cell.params.L
    n = ceil(Int, ka_max / spacing) + 3
    return -n:n
end

function compute_treyssede2008_fig6_angle(; alpha_deg::Real,
                                           a::Real = 2.5e-3,
                                           mesh_h::Real = a / 6,
                                           n_layers::Int = 2,
                                           turn_fraction::Real = 1 / 24,
                                           helix_radius_ratio::Real = 2.0,
                                           straight_cell_length_over_a::Real = 1.0,
                                           boundary_transform::Symbol = :screw,
                                           Omega_min::Real = 0.02,
                                           Omega_max::Real = 5.0,
                                           n_freq::Int = 80,
                                           ka_max::Real = 5.0,
                                           ka_im_max::Real = 5.0e-3,
                                           method::Symbol = :alvaro_sparse,
                                           nev::Int = 80,
                                           tol::Real = 1.0e-9,
                                           restarts::Int = 120,
                                           verbose::Bool = true)
    ref = treyssede2008_table2_reference(a = a)
    transform = abs(alpha_deg) <= 1.0e-12 ? :identity : boundary_transform
    cell = build_treyssede2008_single_wire_cell(a = a,
                                                E = ref.E,
                                                nu = ref.nu,
                                                rho = ref.rho,
                                                helix_radius_ratio = helix_radius_ratio,
                                                alpha_deg = alpha_deg,
                                                turn_fraction = turn_fraction,
                                                n_layers = n_layers,
                                                mesh_h = mesh_h,
                                                straight_cell_length_over_a = straight_cell_length_over_a,
                                                boundary_transform = transform)

    branch_range = fig6_branch_range(cell, ka_max)
    Omegas = collect(range(Omega_min, Omega_max; length = n_freq))
    ka_pts = Float64[]
    Om_pts = Float64[]

    verbose && @printf("    Fig.6 alpha=%5.1f deg: nodes=%d elems=%d L/a=%.4f branches=%s\n",
                       alpha_deg, size(cell.nodes, 1), size(cell.elements, 1),
                       cell.params.L / cell.params.a, string(branch_range))

    for Omega in Omegas
        omega = Omega * cell.params.cs / cell.params.a
        candidates = ka_candidates_at_omega(cell, omega;
                                             method = method,
                                             nev = nev,
                                             tol = tol,
                                             restarts = restarts,
                                             branch_range = branch_range)
        local_ka = Float64[]
        for ka in candidates
            isfinite(real(ka)) && isfinite(imag(ka)) || continue
            abs(imag(ka)) <= ka_im_max || continue
            kr = real(ka)
            0.0 <= kr <= ka_max || continue
            push!(local_ka, kr)
        end
        sort!(local_ka)
        for kr in local_ka
            push!(ka_pts, kr)
            push!(Om_pts, Omega)
        end
    end

    return (
        alpha_deg = Float64(alpha_deg),
        cell = cell,
        Omega = Om_pts,
        ka = ka_pts,
        settings = (
            Omega_min = Float64(Omega_min),
            Omega_max = Float64(Omega_max),
            n_freq = n_freq,
            ka_max = Float64(ka_max),
            ka_im_max = Float64(ka_im_max),
            method = method,
            nev = nev,
        ),
    )
end

function plot_treyssede2008_fig6(results;
                                 savepath = joinpath(@__DIR__, "figure", "fig6", "treyssede2008_fig6_single_wire.png"),
                                 title = "Single helical wire",
                                 ka_max::Real = 5.0,
                                 Omega_max::Real = 5.0)
    fig = CairoMakie.Figure(size = (1100, 1400), fontsize = 13)
    labels = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)"]

    for (idx, result) in enumerate(results)
        row = div(idx - 1, 2) + 1
        col = mod(idx - 1, 2) + 1
        ax = CairoMakie.Axis(fig[row, col],
                             xlabel = "ka",
                             ylabel = "Omega = omega*a/cs",
                             title = "$(labels[idx])  phi = $(round(result.alpha_deg, digits=1)) deg")
        CairoMakie.scatter!(ax, result.ka, result.Omega;
                            color = (:black, 0.55), markersize = 3)
        CairoMakie.xlims!(ax, 0, ka_max)
        CairoMakie.ylims!(ax, 0, Omega_max)
    end

    CairoMakie.Label(fig[0, :], title; fontsize = 18, font = :bold)
    CairoMakie.save(savepath, fig)
    println("    saved figure : ", savepath)
    return fig
end

function run_treyssede2008_fig6(; angles = (0, 15, 30, 45, 60, 75),
                                  save_fig::Bool = true,
                                  fig_savepath = joinpath(@__DIR__, "figure", "fig6", "treyssede2008_fig6_single_wire.png"),
                                  verbose::Bool = true,
                                  kwargs...)
    verbose && println("[Treyssede 2008 Fig. 6] single helical wire sweep")
    results = NamedTuple[]
    for alpha in angles
        push!(results, compute_treyssede2008_fig6_angle(alpha_deg = alpha;
                                                        verbose = verbose,
                                                        kwargs...))
    end
    fig = save_fig ? plot_treyssede2008_fig6(results;
                                             savepath = fig_savepath,
                                             ka_max = get(kwargs, :ka_max, 5.0),
                                             Omega_max = get(kwargs, :Omega_max, 5.0)) : nothing
    return (
        results = results,
        fig = fig,
    )
end

# 6. MODEL EXPORT AND VISUALIZATION

function write_single_twisted_wire_inp(path::AbstractString, elements, nodes)
    isempty(path) && return nothing
    open(path, "w") do io
        println(io, "*Heading")
        println(io, " single helical wire prism mesh")
        println(io, "*NODE")
        for i in axes(nodes, 1)
            println(io, i, ", ", nodes[i, 1], ", ", nodes[i, 2], ", ", nodes[i, 3])
        end
        println(io, "*ELEMENT, type=C3D6, ELSET=EALL")
        for e in axes(elements, 1)
            println(io, e, ", ", join(elements[e, :], ", "))
        end
    end
    return path
end

function print_single_twisted_wire_structure(cell)
    println("[single helical wire mesh]")
    @printf("    nodes/elements      : %d / %d\n",
            size(cell.nodes, 1), size(cell.elements, 1))
    @printf("    BACK/FRONT/I nodes  : %d / %d / %d\n",
            length(cell.ind_BACK), length(cell.ind_FRONT), length(cell.ind_I))
    @printf("    dof L/R/I           : %d / %d / %d\n",
            length(cell.dofL), length(cell.dofR), length(cell.dofI))
    @printf("    cell arc/a          : %.6f\n", cell.params.L / cell.params.a)
    @printf("    twist angle         : %.6f deg\n", rad2deg(cell.params.twist_angle))
    @printf("    transform           : %s\n", string(cell.params.boundary_transform))
    @printf("    section triangles   : %d\n", size(cell.section.triangles, 1))
    return nothing
end

function show_treyssede2008_single_wire_structure(;
        output_file = joinpath(@__DIR__, "treyssede2008_single_wire_prism.inp"),
        show_gui::Bool = false,
        kwargs...)
    cell = build_treyssede2008_single_wire_cell(; kwargs...)
    print_single_twisted_wire_structure(cell)
    write_single_twisted_wire_inp(output_file, cell.elements, cell.nodes)
    println("    saved mesh          : ", output_file)

    if show_gui
        gmsh.initialize()
        try
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.add("single_helical_wire_display")
            add_discrete_display_mesh!(cell.elements, cell.nodes, :Pri6;
                                       name = "SINGLE_HELICAL_WIRE")
            gmsh.fltk.run()
        finally
            gmsh.finalize()
        end
    end

    return cell
end

# 7. GMSH TWIST-MESH BUILDERS

function compact_gmsh_single_wire_mesh(elements::Matrix{Int},
                                        back_surf::Integer,
                                        front_surf::Integer,
                                        twist_angle::Real)
    node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
    nodes_by_tag = Dict{Int,NTuple{3,Float64}}()
    for (i, tag) in enumerate(Int.(node_tags))
        nodes_by_tag[tag] = (
            raw_nodes[3i - 2],
            raw_nodes[3i - 1],
            raw_nodes[3i],
        )
    end

    p = Dict("twist_angle" => twist_angle)
    raw_back = sorted_section_nodes(surface_mesh_nodes(Int(back_surf)),
                                    nodes_by_tag, p; front = false)
    raw_front = sorted_section_nodes(surface_mesh_nodes(Int(front_surf)),
                                     nodes_by_tag, p; front = true)
    length(raw_back) == length(raw_front) ||
        error("Gmsh single-wire BACK/FRONT node count mismatch.")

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

    boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
    ind_I = [i for i in axes(nodes_xyz, 1) if !(i in boundary)]
    return compact_elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I
end

function single_wire_gmsh_twist_prism_mesh(; a::Real,
                                             helix_radius::Real,
                                             alpha_deg::Real,
                                             turn_fraction::Real,
                                             n_layers::Int,
                                             mesh_h::Real,
                                             output_file::AbstractString = "")
    n_layers > 0 || error("n_layers must be > 0.")
    0.0 < turn_fraction <= 1.0 || error("turn_fraction must be in (0, 1].")

    alpha = deg2rad(alpha_deg)
    abs(tan(alpha)) > 1.0e-12 || error("alpha_deg must be non-zero for a Gmsh twist wire.")
    Lz_turn = 2 * pi * helix_radius / tan(alpha)
    arc_turn = hypot(2 * pi * helix_radius, Lz_turn)
    cell_z = turn_fraction * Lz_turn
    cell_arc = turn_fraction * arc_turn
    twist_angle = 2 * pi * turn_fraction

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("single_wire_gmsh_twist")
        geo = gmsh.model.geo

        c = geo.addPoint(helix_radius, 0.0, 0.0, mesh_h)
        p1 = geo.addPoint(helix_radius + a, 0.0, 0.0, mesh_h)
        p2 = geo.addPoint(helix_radius, a, 0.0, mesh_h)
        p3 = geo.addPoint(helix_radius - a, 0.0, 0.0, mesh_h)
        p4 = geo.addPoint(helix_radius, -a, 0.0, mesh_h)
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
            L = cell_arc,
            Lz = cell_z,
            Lz_turn = Lz_turn,
            arc_turn = arc_turn,
            twist_angle = twist_angle,
            construction = :gmsh_twist,
        )
    finally
        gmsh.finalize()
    end
end

function single_wire_gmsh_twist_frenet_section_prism_mesh(; a::Real,
                                                            helix_radius::Real,
                                                            alpha_deg::Real,
                                                            turn_fraction::Real,
                                                            n_layers::Int,
                                                            mesh_h::Real,
                                                            output_file::AbstractString = "")
    n_layers > 0 || error("n_layers must be > 0.")
    0.0 < turn_fraction <= 1.0 || error("turn_fraction must be in (0, 1].")

    alpha = deg2rad(alpha_deg)
    abs(tan(alpha)) > 1.0e-12 || error("alpha_deg must be non-zero for a Gmsh twist wire.")
    Lz_turn = 2 * pi * helix_radius / tan(alpha)
    arc_turn = hypot(2 * pi * helix_radius, Lz_turn)
    cell_z = turn_fraction * Lz_turn
    cell_arc = turn_fraction * arc_turn
    twist_angle = 2 * pi * turn_fraction

    # At theta = 0, the helical tangent is sin(alpha)*e_theta + cos(alpha)*e_z.
    # The cross-section plane normal to the wire is spanned by the Frenet
    # normal and binormal used in single_helical_wire_prism_mesh.
    normal = (-1.0, 0.0, 0.0)
    binormal = (0.0, -cos(alpha), sin(alpha))
    center = (helix_radius, 0.0, 0.0)
    point_on_section(x, y) = (
        center[1] + x * normal[1] + y * binormal[1],
        center[2] + x * normal[2] + y * binormal[2],
        center[3] + x * normal[3] + y * binormal[3],
    )

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("single_wire_gmsh_twist_frenet_section")
        geo = gmsh.model.geo

        cxyz = point_on_section(0.0, 0.0)
        p1xyz = point_on_section(a, 0.0)
        p2xyz = point_on_section(0.0, a)
        p3xyz = point_on_section(-a, 0.0)
        p4xyz = point_on_section(0.0, -a)

        c = geo.addPoint(cxyz..., mesh_h)
        p1 = geo.addPoint(p1xyz..., mesh_h)
        p2 = geo.addPoint(p2xyz..., mesh_h)
        p3 = geo.addPoint(p3xyz..., mesh_h)
        p4 = geo.addPoint(p4xyz..., mesh_h)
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
            L = cell_arc,
            Lz = cell_z,
            Lz_turn = Lz_turn,
            arc_turn = arc_turn,
            twist_angle = twist_angle,
            construction = :gmsh_twist_frenet_section,
        )
    finally
        gmsh.finalize()
    end
end

function build_treyssede2008_gmsh_twist_single_wire_cell(; a::Real = 2.5e-3,
                                                          E::Real = 210.0e9,
                                                          nu::Real = 0.30,
                                                          rho::Real = 7800.0,
                                                          helix_radius_ratio::Real = 2.0,
                                                          alpha_deg::Real = 45.0,
                                                          turn_fraction::Real = 1 / 12,
                                                          n_layers::Int = 2,
                                                          mesh_h::Real = a / 8,
                                                          boundary_transform::Symbol = :screw,
                                                          output_file::AbstractString = "")
    elements, nodes, ind_BACK, ind_FRONT, ind_I, geom =
        single_wire_gmsh_twist_prism_mesh(a = a,
                                           helix_radius = helix_radius_ratio * a,
                                           alpha_deg = alpha_deg,
                                           turn_fraction = turn_fraction,
                                           n_layers = n_layers,
                                           mesh_h = mesh_h,
                                           output_file = output_file)

    cell = cell_from_prism_mesh(elements, nodes, ind_BACK, ind_FRONT, ind_I;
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
                   xy = Matrix{Float64}(undef, 0, 2)),
    ))
end

function build_treyssede2008_gmsh_twist_frenet_section_single_wire_cell(;
                                                          a::Real = 2.5e-3,
                                                          E::Real = 210.0e9,
                                                          nu::Real = 0.30,
                                                          rho::Real = 7800.0,
                                                          helix_radius_ratio::Real = 2.0,
                                                          alpha_deg::Real = 45.0,
                                                          turn_fraction::Real = 1 / 12,
                                                          n_layers::Int = 2,
                                                          mesh_h::Real = a / 8,
                                                          boundary_transform::Symbol = :screw,
                                                          output_file::AbstractString = "")
    elements, nodes, ind_BACK, ind_FRONT, ind_I, geom =
        single_wire_gmsh_twist_frenet_section_prism_mesh(
            a = a,
            helix_radius = helix_radius_ratio * a,
            alpha_deg = alpha_deg,
            turn_fraction = turn_fraction,
            n_layers = n_layers,
            mesh_h = mesh_h,
            output_file = output_file)

    cell = cell_from_prism_mesh(elements, nodes, ind_BACK, ind_FRONT, ind_I;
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
                   xy = Matrix{Float64}(undef, 0, 2)),
    ))
end

# 8. GMSH TABLE-2 PROBES

function run_treyssede2008_gmsh_twist_table2_probe(; a::Real = 2.5e-3,
                                                    mesh_h::Real = a / 8,
                                                    n_layers::Int = 2,
                                                    turn_fraction::Real = 1 / 12,
                                                    boundary_transform::Symbol = :screw,
                                                    method::Symbol = :alvaro_sparse,
                                                    nev::Int = 80,
                                                    verbose::Bool = true)
    ref = treyssede2008_table2_reference(a = a)
    cell = build_treyssede2008_gmsh_twist_single_wire_cell(a = a,
                                                           E = ref.E,
                                                           nu = ref.nu,
                                                           rho = ref.rho,
                                                           mesh_h = mesh_h,
                                                           n_layers = n_layers,
                                                           turn_fraction = turn_fraction,
                                                           boundary_transform = boundary_transform)
    omega = ref.Omega * ref.cs / ref.a
    candidates = ka_candidates_at_omega(cell, omega;
                                         method = method,
                                         nev = nev)

    rows = NamedTuple[]
    for name in propertynames(ref.ka)
        target = getproperty(ref.ka, name)
        ka, err = nearest_ka(candidates, target)
        push!(rows, (mode = name, computed = ka, reference = target, abs_error = err))
    end

    if verbose
        println("[Treyssede 2008 Table 2] Gmsh twist single wire")
        @printf("    a = %.6g m, R/a = %.3f, alpha = %.3f deg, Omega = %.3f\n",
                ref.a, ref.helix_radius / ref.a, ref.alpha_deg, ref.Omega)
        @printf("    cell arc/a = %.5f, axial/a = %.5f, twist = %.3f deg, boundary = %s\n",
                cell.params.L / cell.params.a,
                cell.helical.Lz / cell.params.a,
                rad2deg(cell.params.twist_angle),
                string(cell.params.boundary_transform))
        @printf("    construction = %s, WFEM method = %s\n",
                string(cell.helical.construction), string(method))
        @printf("    nodes = %d, elements = %d, BACK/FRONT/I = %d/%d/%d\n",
                size(cell.nodes, 1), size(cell.elements, 1),
                length(cell.ind_BACK), length(cell.ind_FRONT), length(cell.ind_I))
        @printf("    %-12s %-20s %-20s %-12s\n",
                "mode", "computed ka", "reference ka", "abs error")
        for row in rows
            @printf("    %-12s %9.5f%+9.5fi   %9.5f%+9.5fi   %.3e\n",
                    string(row.mode),
                    real(row.computed), imag(row.computed),
                    real(row.reference), imag(row.reference),
                    row.abs_error)
        end
    end

    return (
        reference = ref,
        cell = cell,
        candidates = candidates,
        rows = rows,
    )
end

function run_treyssede2008_gmsh_twist_frenet_section_table2_probe(;
                                                    a::Real = 2.5e-3,
                                                    mesh_h::Real = a / 8,
                                                    n_layers::Int = 2,
                                                    turn_fraction::Real = 1 / 12,
                                                    boundary_transform::Symbol = :screw,
                                                    method::Symbol = :alvaro_sparse,
                                                    nev::Int = 80,
                                                    verbose::Bool = true)
    ref = treyssede2008_table2_reference(a = a)
    cell = build_treyssede2008_gmsh_twist_frenet_section_single_wire_cell(
        a = a,
        E = ref.E,
        nu = ref.nu,
        rho = ref.rho,
        mesh_h = mesh_h,
        n_layers = n_layers,
        turn_fraction = turn_fraction,
        boundary_transform = boundary_transform)
    omega = ref.Omega * ref.cs / ref.a
    candidates = ka_candidates_at_omega(cell, omega;
                                         method = method,
                                         nev = nev)

    rows = NamedTuple[]
    for name in propertynames(ref.ka)
        target = getproperty(ref.ka, name)
        ka, err = nearest_ka(candidates, target)
        push!(rows, (mode = name, computed = ka, reference = target, abs_error = err))
    end

    if verbose
        println("[Treyssede 2008 Table 2] Gmsh twist single wire, Frenet section")
        @printf("    a = %.6g m, R/a = %.3f, alpha = %.3f deg, Omega = %.3f\n",
                ref.a, ref.helix_radius / ref.a, ref.alpha_deg, ref.Omega)
        @printf("    cell arc/a = %.5f, axial/a = %.5f, twist = %.3f deg, boundary = %s\n",
                cell.params.L / cell.params.a,
                cell.helical.Lz / cell.params.a,
                rad2deg(cell.params.twist_angle),
                string(cell.params.boundary_transform))
        @printf("    construction = %s, WFEM method = %s\n",
                string(cell.helical.construction), string(method))
        @printf("    nodes = %d, elements = %d, BACK/FRONT/I = %d/%d/%d\n",
                size(cell.nodes, 1), size(cell.elements, 1),
                length(cell.ind_BACK), length(cell.ind_FRONT), length(cell.ind_I))
        @printf("    %-12s %-20s %-20s %-12s\n",
                "mode", "computed ka", "reference ka", "abs error")
        for row in rows
            @printf("    %-12s %9.5f%+9.5fi   %9.5f%+9.5fi   %.3e\n",
                    string(row.mode),
                    real(row.computed), imag(row.computed),
                    real(row.reference), imag(row.reference),
                    row.abs_error)
        end
    end

    return (
        reference = ref,
        cell = cell,
        candidates = candidates,
        rows = rows,
    )
end

# 9. ERROR METRICS AND LONG-WAVE VALIDATION

function table2_error_summary(result)
    errs = [row.abs_error for row in result.rows]
    return (
        max_error = maximum(errs),
        rms_error = sqrt(sum(abs2, errs) / length(errs)),
    )
end

function wittrick1966_circular_wire_reference(; a::Real = 2.5e-3,
                                               helix_radius_ratio::Real = 2.0,
                                               E::Real = 210.0e9,
                                               nu::Real = 0.30,
                                               rho::Real = 7800.0)
    R = helix_radius_ratio * a
    cs = steel_cs(E = E, nu = nu, rho = rho)
    V_torsion = (a / sqrt(2)) / R * cs
    V_bending = (a / 2) / R * sqrt(E / rho)
    return (
        source = "Wittrick 1966, On elastic wave propagation in helical springs, Eqs. (16), (23), (33)",
        a = Float64(a),
        R = Float64(R),
        R_over_a = Float64(helix_radius_ratio),
        E = Float64(E),
        nu = Float64(nu),
        rho = Float64(rho),
        cs = cs,
        V_over_cs = V_torsion / cs,
        Vprime_over_cs = V_bending / cs,
        ratio = V_bending / V_torsion,
        ratio_circular = sqrt(1 + nu),
    )
end

function nearest_velocity_branch(candidates, Omega::Real, target_v_over_cs::Real;
                                  ka_min::Real = 1.0e-8,
                                  imag_tol::Real = 5.0e-3)
    best = 0.0 + 0.0im
    best_v = NaN
    best_err = Inf
    for ka in candidates
        isfinite(real(ka)) && isfinite(imag(ka)) || continue
        abs(imag(ka)) <= imag_tol || continue
        real(ka) > ka_min || continue
        v = Omega / real(ka)
        err = abs(v - target_v_over_cs)
        if err < best_err
            best = ka
            best_v = v
            best_err = err
        end
    end
    return best, best_v, best_err
end

function run_wittrick1966_longwave_validation(;
        construction::Symbol = :gmsh_twist_frenet_section,
        Omegas = (0.05, 0.08, 0.10),
        a::Real = 2.5e-3,
        helix_radius_ratio::Real = 2.0,
        alpha_deg::Real = 45.0,
        mesh_h::Real = a / 8,
        n_layers::Int = 3,
        turn_fraction::Real = 1 / 12,
        boundary_transform::Symbol = :screw,
        method::Symbol = :alvaro_sparse,
        nev::Int = 80,
        branch_range::UnitRange{Int} = -4:4,
        imag_tol::Real = 5.0e-3,
        verbose::Bool = true)

    ref = wittrick1966_circular_wire_reference(a = a,
                                               helix_radius_ratio = helix_radius_ratio)
    build_cell = construction === :frenet ?
                 build_treyssede2008_single_wire_cell :
                 construction === :gmsh_twist ?
                 build_treyssede2008_gmsh_twist_single_wire_cell :
                 construction === :gmsh_twist_frenet_section ?
                 build_treyssede2008_gmsh_twist_frenet_section_single_wire_cell :
                 error("construction must be :frenet, :gmsh_twist or :gmsh_twist_frenet_section.")

    cell = build_cell(a = a,
                      E = ref.E,
                      nu = ref.nu,
                      rho = ref.rho,
                      helix_radius_ratio = helix_radius_ratio,
                      alpha_deg = alpha_deg,
                      mesh_h = mesh_h,
                      n_layers = n_layers,
                      turn_fraction = turn_fraction,
                      boundary_transform = boundary_transform)

    rows = NamedTuple[]
    for Omega in Omegas
        omega = Omega * ref.cs / ref.a
        candidates = ka_candidates_at_omega(cell, omega;
                                             method = method,
                                             nev = nev,
                                             branch_range = branch_range)

        kaV, vV, errV = nearest_velocity_branch(candidates, Omega, ref.V_over_cs;
                                                 imag_tol = imag_tol)
        kaVp, vVp, errVp = nearest_velocity_branch(candidates, Omega, ref.Vprime_over_cs;
                                                    imag_tol = imag_tol)
        push!(rows, (
            Omega = Float64(Omega),
            mode = :torsion_Mt,
            computed_ka = kaV,
            reference_ka = Omega / ref.V_over_cs,
            computed_v_over_cs = vV,
            reference_v_over_cs = ref.V_over_cs,
            abs_error = errV,
            rel_error = errV / ref.V_over_cs,
        ))
        push!(rows, (
            Omega = Float64(Omega),
            mode = :bending_M1,
            computed_ka = kaVp,
            reference_ka = Omega / ref.Vprime_over_cs,
            computed_v_over_cs = vVp,
            reference_v_over_cs = ref.Vprime_over_cs,
            abs_error = errVp,
            rel_error = errVp / ref.Vprime_over_cs,
        ))
    end

    if verbose
        println("[Wittrick 1966 long-wave validation] single circular helical wire")
        println("    source : ", ref.source)
        @printf("    R/a = %.3f, alpha = %.3f deg, construction = %s\n",
                ref.R_over_a, alpha_deg, string(construction))
        @printf("    mesh_h/a = %.5f, layers = %d, nodes/elements = %d/%d\n",
                mesh_h / a, n_layers, size(cell.nodes, 1), size(cell.elements, 1))
        @printf("    analytic V/cs = %.8f, V'/cs = %.8f, V'/V = %.8f (sqrt(1+nu)=%.8f)\n",
                ref.V_over_cs, ref.Vprime_over_cs, ref.ratio, ref.ratio_circular)
        @printf("    %-8s %-12s %-14s %-14s %-14s %-14s %-12s\n",
                "Omega", "mode", "ka WFE", "ka ref", "v/cs WFE", "v/cs ref", "rel err")
        for row in rows
            @printf("    %-8.4f %-12s %-14.6e %-14.6e %-14.6e %-14.6e %-12.4e\n",
                    row.Omega, string(row.mode),
                    real(row.computed_ka), row.reference_ka,
                    row.computed_v_over_cs, row.reference_v_over_cs,
                    row.rel_error)
        end
    end

    return (
        reference = ref,
        cell = cell,
        rows = rows,
    )
end

# 10. TABLE-2 MESH CONVERGENCE

function run_treyssede2008_table2_mesh_convergence(;
        construction::Symbol = :frenet,
        configs = nothing,
        a::Real = 2.5e-3,
        turn_fraction::Real = 1 / 12,
        boundary_transform::Symbol = :screw,
        method::Symbol = :alvaro_sparse,
        nev::Int = 80,
        verbose::Bool = true)
    configs === nothing && (configs = (
        (mesh_h = a / 6,  n_layers = 2, nev = 80),
        (mesh_h = a / 8,  n_layers = 2, nev = 90),
        (mesh_h = a / 10, n_layers = 3, nev = 110),
        (mesh_h = a / 12, n_layers = 3, nev = 130),
    ))

    run_one = construction === :frenet ?
              run_treyssede2008_table2_probe :
              construction === :gmsh_twist ?
              run_treyssede2008_gmsh_twist_table2_probe :
              construction === :gmsh_twist_frenet_section ?
              run_treyssede2008_gmsh_twist_frenet_section_table2_probe :
              error("construction must be :frenet, :gmsh_twist or :gmsh_twist_frenet_section.")

    rows = NamedTuple[]
    verbose && println("[Treyssede 2008 Table 2] mesh convergence, construction = $(construction)")
    verbose && @printf("    %-10s %-8s %-8s %-8s %-8s %-12s %-12s\n",
                       "mesh_h/a", "layers", "nev", "nodes", "elems", "max error", "rms error")

    for cfg in configs
        mesh_h = haskey(cfg, :mesh_h) ? cfg.mesh_h : a / 8
        n_layers = haskey(cfg, :n_layers) ? cfg.n_layers : 2
        local_nev = haskey(cfg, :nev) ? cfg.nev : nev

        result = run_one(;
            a = a,
            mesh_h = mesh_h,
            n_layers = n_layers,
            turn_fraction = turn_fraction,
            boundary_transform = boundary_transform,
            method = method,
            nev = local_nev,
            verbose = false)
        err = table2_error_summary(result)
        row = (
            construction = construction,
            mesh_h = mesh_h,
            mesh_h_over_a = mesh_h / a,
            n_layers = n_layers,
            nev = local_nev,
            nodes = size(result.cell.nodes, 1),
            elements = size(result.cell.elements, 1),
            max_error = err.max_error,
            rms_error = err.rms_error,
            result = result,
        )
        push!(rows, row)

        verbose && @printf("    %-10.5f %-8d %-8d %-8d %-8d %-12.4e %-12.4e\n",
                           row.mesh_h_over_a, row.n_layers, row.nev,
                           row.nodes, row.elements,
                           row.max_error, row.rms_error)
    end

    return rows
end
