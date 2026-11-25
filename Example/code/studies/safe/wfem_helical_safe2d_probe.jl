using Gmsh: gmsh
using LinearAlgebra
using SparseArrays
using Printf
import KrylovKit  # replaces Arpack (unmaintained)
using CairoMakie

include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))

# =============================================================================
# 1. REFERENCE PARAMETERS AND MATERIAL
# =============================================================================

const SAFE2D_TRI3_CODE = 2

safe2d_steel_cs(; E::Real, nu::Real, rho::Real) =
    shear_velocity(; E = E, nu = nu, rho = rho)

function safe2d_treyssede2016_unloaded7_reference(; a::Real = 2.7e-3,
                                                    outer_radius_ratio::Real = 0.967,
                                                    helix_center_ratio::Real = 1.967,
                                                    alpha_deg::Real = 7.9,
                                                    E::Real = 2.17e11,
                                                    nu::Real = 0.28,
                                                    rho::Real = 7800.0)
    a = Float64(a)
    r_outer = Float64(outer_radius_ratio) * a
    helix_radius = Float64(helix_center_ratio) * a
    alpha = deg2rad(Float64(alpha_deg))
    pitch = 2 * pi * helix_radius / tan(alpha)
    tau = 2 * pi / pitch
    return (
        source = "Treyssede et al., Mechanical modeling of helical structures, unloaded seven-wire SAFE reference",
        a = a,
        r_center = a,
        r_outer = r_outer,
        helix_radius = helix_radius,
        alpha_deg = Float64(alpha_deg),
        pitch = pitch,
        tau = tau,
        E = Float64(E),
        nu = Float64(nu),
        rho = Float64(rho),
        cs = safe2d_steel_cs(E = E, nu = nu, rho = rho),
        contact_model = :core_outer_line_stick,
    )
end

function safe2d_elasticity_matrix(E::Real, nu::Real)
    mu = E / (2 * (1 + nu))
    lambda = E * nu / ((1 + nu) * (1 - 2 * nu))
    C = zeros(Float64, 6, 6)
    for i in 1:3, j in 1:3
        C[i, j] = lambda
    end
    for i in 1:3
        C[i, i] = lambda + 2 * mu
    end
    C[4, 4] = mu
    C[5, 5] = mu
    C[6, 6] = mu
    return C
end

# =============================================================================
# 2. CROSS-SECTION GEOMETRY, MESH, AND CONTACT WELDING
# =============================================================================

function safe2d_unique_angles(angles; tol::Real = 1.0e-10)
    vals = sort(mod.(Float64.(collect(angles)), 2pi))
    out = Float64[]
    for a in vals
        if isempty(out) || abs(a - out[end]) > tol
            push!(out, a)
        end
    end
    if length(out) > 1 && abs(out[1] + 2pi - out[end]) <= tol
        pop!(out)
    end
    return out
end

function safe2d_add_disk!(geo, cx::Real, cy::Real, r::Real, mesh_h::Real;
                           marker_angles = Float64[])
    angles = safe2d_unique_angles(vcat(marker_angles, [0.0, pi / 2, pi, 3pi / 2]))
    center = geo.addPoint(cx, cy, 0.0, mesh_h)
    pts = Int[]
    for theta in angles
        push!(pts, geo.addPoint(cx + r * cos(theta), cy + r * sin(theta), 0.0, mesh_h))
    end

    arcs = Int[]
    for i in eachindex(pts)
        j = i == length(pts) ? 1 : i + 1
        push!(arcs, geo.addCircleArc(pts[i], center, pts[j]))
    end
    loop = geo.addCurveLoop(arcs)
    surf = geo.addPlaneSurface([loop])
    return surf
end

function safe2d_fix_triangle_orientation!(triangles::Matrix{Int}, xy::Matrix{Float64})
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

function safe2d_raw_surface_triangles(surf::Int)
    types, _, conns = gmsh.model.mesh.getElements(2, surf)
    idx = findfirst(==(SAFE2D_TRI3_CODE), types)
    isnothing(idx) && error("No Tri3 elements were generated on surface $surf.")
    return permutedims(reshape(Int.(conns[idx]), 3, :), (2, 1))
end

function safe2d_find_nearest_tag(used_tags, owners, coords, owner_id::Int, target)
    best_tag = 0
    best_d2 = Inf
    tx, ty = target
    for tag in used_tags
        owner_id in get(owners, tag, Set{Int}()) || continue
        x, y = coords[tag]
        d2 = (x - tx)^2 + (y - ty)^2
        if d2 < best_d2
            best_d2 = d2
            best_tag = tag
        end
    end
    best_tag == 0 && error("No mesh node found for owner $owner_id near $target.")
    return best_tag, sqrt(best_d2)
end

function safe2d_contact_weld(raw_triangles::Matrix{Int}, coords, owners, ref)
    used_tags = sort(unique(vec(raw_triangles)))
    parent = Dict(tag => tag for tag in used_tags)
    rank = Dict(tag => 0 for tag in used_tags)

    function root(tag)
        r = tag
        while parent[r] != r
            r = parent[r]
        end
        while parent[tag] != tag
            nxt = parent[tag]
            parent[tag] = r
            tag = nxt
        end
        return r
    end

    function unite!(a, b)
        ra = root(a)
        rb = root(b)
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

    rows = NamedTuple[]
    for k in 0:5
        theta = k * pi / 3
        target = (ref.r_center * cos(theta), ref.r_center * sin(theta))
        core_tag, d_core = safe2d_find_nearest_tag(used_tags, owners, coords, 1, target)
        outer_tag, d_outer = safe2d_find_nearest_tag(used_tags, owners, coords, k + 2, target)
        unite!(core_tag, outer_tag)
        push!(rows, (
            pair = (1, k + 2),
            theta = theta,
            target = target,
            tags = (core_tag, outer_tag),
            distances = (d_core, d_outer),
        ))
    end

    groups = Dict{Int,Vector{Int}}()
    for tag in used_tags
        push!(get!(groups, root(tag), Int[]), tag)
    end

    tag_to_new = Dict{Int,Int}()
    xy_new = zeros(Float64, length(groups), 2)
    for (i, rtag) in enumerate(sort(collect(keys(groups))))
        tags = groups[rtag]
        sx = 0.0
        sy = 0.0
        for tag in tags
            x, y = coords[tag]
            sx += x
            sy += y
        end
        xy_new[i, 1] = sx / length(tags)
        xy_new[i, 2] = sy / length(tags)
        for tag in tags
            tag_to_new[tag] = i
        end
    end

    tri_new = reshape([tag_to_new[tag] for tag in vec(raw_triangles)], size(raw_triangles))
    safe2d_fix_triangle_orientation!(tri_new, xy_new)
    return tri_new, xy_new, rows
end

function safe2d_unloaded7_mesh(; ref = safe2d_treyssede2016_unloaded7_reference(),
                                 mesh_h::Real = ref.a / 6)
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("safe2d_unloaded7")
        geo = gmsh.model.geo

        contact_angles = [k * pi / 3 for k in 0:5]
        surfaces = Int[]
        push!(surfaces, safe2d_add_disk!(geo, 0.0, 0.0, ref.r_center, mesh_h;
                                          marker_angles = contact_angles))
        for k in 0:5
            theta = k * pi / 3
            cx = ref.helix_radius * cos(theta)
            cy = ref.helix_radius * sin(theta)
            # Local inward contact point is at angle theta + pi around the
            # outer wire centre.
            push!(surfaces, safe2d_add_disk!(geo, cx, cy, ref.r_outer, mesh_h;
                                              marker_angles = [theta + pi]))
        end

        geo.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_h)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(1)

        node_tags, raw_nodes, _ = gmsh.model.mesh.getNodes()
        coords = Dict{Int,Tuple{Float64,Float64}}()
        for (i, tag) in enumerate(Int.(node_tags))
            coords[tag] = (raw_nodes[3i - 2], raw_nodes[3i - 1])
        end

        owners = Dict{Int,Set{Int}}()
        raw_all = Matrix{Int}(undef, 0, 3)
        for (sid, surf) in enumerate(surfaces)
            tri = safe2d_raw_surface_triangles(surf)
            raw_all = vcat(raw_all, tri)
            for tag in unique(vec(tri))
                push!(get!(owners, tag, Set{Int}()), sid)
            end
        end

        triangles, xy, contact_rows = safe2d_contact_weld(raw_all, coords, owners, ref)
        return (
            triangles = triangles,
            xy = xy,
            contact_rows = contact_rows,
            ref = ref,
            mesh_h = Float64(mesh_h),
            n_welded = length(unique(vec(raw_all))) - size(xy, 1),
        )
    finally
        gmsh.finalize()
    end
end

# =============================================================================
# 3. SAFE MATRIX ASSEMBLY
# =============================================================================

function safe2d_assemble_matrices(triangles::Matrix{Int}, xy::Matrix{Float64}, ref)
    C = safe2d_elasticity_matrix(ref.E, ref.nu)
    tau = ref.tau
    ndof = 3 * size(xy, 1)
    I = Int[]
    J = Int[]
    V1 = Float64[]
    V2 = Float64[]
    V3 = Float64[]
    VM = Float64[]
    ne = size(triangles, 1)
    sizehint!(I, 81 * ne)
    sizehint!(J, 81 * ne)
    sizehint!(V1, 81 * ne)
    sizehint!(V2, 81 * ne)
    sizehint!(V3, 81 * ne)
    sizehint!(VM, 81 * ne)

    qN = (
        (2 / 3, 1 / 6, 1 / 6),
        (1 / 6, 2 / 3, 1 / 6),
        (1 / 6, 1 / 6, 2 / 3),
    )

    for e in axes(triangles, 1)
        n1, n2, n3 = triangles[e, 1], triangles[e, 2], triangles[e, 3]
        x1, y1 = xy[n1, 1], xy[n1, 2]
        x2, y2 = xy[n2, 1], xy[n2, 2]
        x3, y3 = xy[n3, 1], xy[n3, 2]
        detJ = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        area = 0.5 * detJ
        area > 0 || error("Non-positive triangle area at element $e.")

        dNdx = [(y2 - y3), (y3 - y1), (y1 - y2)] ./ (2 * area)
        dNdy = [(x3 - x2), (x1 - x3), (x2 - x1)] ./ (2 * area)
        nodes = (n1, n2, n3)
        dofs = Int[]
        for node in nodes
            append!(dofs, (3 * (node - 1) + 1):(3 * node))
        end

        Ke1 = zeros(Float64, 9, 9)
        Ke2 = zeros(Float64, 9, 9)
        Ke3 = zeros(Float64, 9, 9)
        Me = zeros(Float64, 9, 9)

        for Nvals in qN
            weight = area / 3
            xq = Nvals[1] * x1 + Nvals[2] * x2 + Nvals[3] * x3
            yq = Nvals[1] * y1 + Nvals[2] * y2 + Nvals[3] * y3
            Bxy = zeros(Float64, 6, 9)
            Bz = zeros(Float64, 6, 9)
            Nmat = zeros(Float64, 3, 9)

            for a in 1:3
                col = 3 * (a - 1)
                N = Nvals[a]
                Nx = dNdx[a]
                Ny = dNdy[a]
                LambdaN = tau * (yq * Nx - xq * Ny)

                Bxy[1, col + 1] = Nx
                Bxy[2, col + 2] = Ny
                Bxy[3, col + 3] = LambdaN
                Bxy[4, col + 1] = Ny
                Bxy[4, col + 2] = Nx
                Bxy[5, col + 1] = LambdaN - tau * N
                Bxy[5, col + 3] = Nx
                Bxy[6, col + 1] = tau * N
                Bxy[6, col + 2] = LambdaN
                Bxy[6, col + 3] = Ny

                Bz[3, col + 3] = N
                Bz[5, col + 1] = N
                Bz[6, col + 2] = N

                Nmat[1, col + 1] = N
                Nmat[2, col + 2] = N
                Nmat[3, col + 3] = N
            end

            Ke1 .+= weight .* (Bxy' * C * Bxy)
            Ke2 .+= weight .* (Bxy' * C * Bz)
            Ke3 .+= weight .* (Bz' * C * Bz)
            Me .+= weight .* (ref.rho .* (Nmat' * Nmat))
        end

        for a in 1:9, b in 1:9
            push!(I, dofs[a])
            push!(J, dofs[b])
            push!(V1, Ke1[a, b])
            push!(V2, Ke2[a, b])
            push!(V3, Ke3[a, b])
            push!(VM, Me[a, b])
        end
    end

    K1 = sparse(I, J, V1, ndof, ndof)
    K2 = sparse(I, J, V2, ndof, ndof)
    K3 = sparse(I, J, V3, ndof, ndof)
    M = sparse(I, J, VM, ndof, ndof)
    return (K1 = K1, K2 = K2, K3 = K3, M = M, ref = ref)
end

# =============================================================================
# 4. MODAL EIGENSOLVER
# =============================================================================

function safe2d_modes_at_ka(mats, ka::Real;
                            n_modes::Int = 5,
                            extra_modes::Int = 12,
                            dense_limit::Int = 1400,
                            shift_invert::Bool = true,
                            omega_tol::Real = 1.0e-7)
    ref = mats.ref
    k = Float64(ka) / ref.a
    Kk = mats.K1 + im * k .* (mats.K2 - transpose(mats.K2)) + (k^2) .* mats.K3
    ndof = size(mats.M, 1)

    raw_vals, raw_vecs = if ndof <= dense_limit
        F = eigen(Hermitian(Matrix(Kk)), Hermitian(complex(Matrix(mats.M))))
        real.(F.values), F.vectors
    else
        nev = min(ndof - 2, n_modes + extra_modes)
        # Generalized Hermitian pencil K(k) v = ω² M v (M posdef): KrylovKit
        # geneigsolve for the smallest real eigenvalues (lowest frequencies).
        # Replaces Arpack `eigs` (sigma=0/:LM or :SM both target the lowest ω²).
        vals, vecs, _ = KrylovKit.geneigsolve((Kk, mats.M), rand(ComplexF64, ndof),
                                              nev, :SR;
                                              ishermitian = true, isposdef = true,
                                              tol = 1.0e-8, maxiter = 3000,
                                              krylovdim = max(20, 2 * nev + 10))
        real.(vals), reduce(hcat, vecs)
    end

    perm = sortperm(raw_vals)
    dKdk = im .* (mats.K2 - transpose(mats.K2)) + 2 * k .* mats.K3
    modes = NamedTuple[]
    for idx in perm
        v = raw_vals[idx]
        isfinite(v) && v > 0 || continue
        Omega = sqrt(v) * ref.a / ref.cs
        Omega > omega_tol || continue

        u = raw_vecs[:, idx]
        omega = sqrt(v)
        den = dot(u, mats.M * u)
        vg = real(dot(u, dKdk * u) / (2 * omega * den))
        push!(modes, (
            ka = Float64(ka),
            omega = omega,
            Omega = Omega,
            ve_over_cs = vg / ref.cs,
            lambda = v,
        ))
        length(modes) >= n_modes && break
    end
    length(modes) < n_modes &&
        @warn "safe2d_modes_at_ka: fewer positive modes than requested" ka n_found=length(modes) n_modes
    return modes
end

function safe2d_omega_values(mats, ka::Real; kwargs...)
    return [m.Omega for m in safe2d_modes_at_ka(mats, ka; kwargs...)]
end

# =============================================================================
# 5. DISPERSION AND ENERGY VELOCITY
# =============================================================================

function safe2d_energy_velocity(ka::Vector{Float64}, Omega::Matrix{Float64})
    n_ka, n_modes = size(Omega)
    ve = fill(NaN, n_ka, n_modes)
    for j in 1:n_modes
        for i in 1:n_ka
            if i == 1
                dk = ka[2] - ka[1]
                ve[i, j] = (Omega[2, j] - Omega[1, j]) / dk
            elseif i == n_ka
                dk = ka[end] - ka[end - 1]
                ve[i, j] = (Omega[end, j] - Omega[end - 1, j]) / dk
            else
                dk = ka[i + 1] - ka[i - 1]
                ve[i, j] = (Omega[i + 1, j] - Omega[i - 1, j]) / dk
            end
        end
    end
    return ve
end

function safe2d_unloaded7_dispersion(; ka_min::Real = 0.02,
                                      ka_max::Real = 2.4,
                                      n_ka::Int = 30,
                                      n_modes::Int = 12,
                                      mesh_h_over_a::Real = 1 / 4,
                                      ref = safe2d_treyssede2016_unloaded7_reference(),
                                      verbose::Bool = true)
    ka = collect(range(Float64(ka_min), Float64(ka_max); length = n_ka))
    mesh = safe2d_unloaded7_mesh(ref = ref, mesh_h = ref.a * mesh_h_over_a)
    mats = safe2d_assemble_matrices(mesh.triangles, mesh.xy, ref)
    Omega = fill(NaN, n_ka, n_modes)
    ve = fill(NaN, n_ka, n_modes)

    verbose && println("[SAFE 2D dispersion]")
    verbose && println("    mesh_h/a      : ", mesh_h_over_a)
    verbose && println("    nodes/elements: ", size(mesh.xy, 1), " / ", size(mesh.triangles, 1))
    verbose && println("    ka range      : [", ka[1], ", ", ka[end], "], n = ", n_ka)
    verbose && println("    modes/freq    : ", n_modes)

    for (i, kval) in enumerate(ka)
        modes = safe2d_modes_at_ka(mats, kval; n_modes = n_modes)
        vals = [m.Omega for m in modes]
        Omega[i, 1:length(modes)] .= vals
        ve[i, 1:length(modes)] .= [m.ve_over_cs for m in modes]
        verbose && @printf("    ka=%8.4f  Omega min/max = %.5e / %.5e\n",
                           kval, minimum(vals), maximum(vals))
    end

    return (
        ref = ref,
        mesh = mesh,
        mats = mats,
        ka = ka,
        Omega = Omega,
        ve = ve,
        n_modes = n_modes,
        mesh_h = ref.a * mesh_h_over_a,
    )
end

# =============================================================================
# 6. DISPERSION FIGURE DRIVER
# =============================================================================

function plot_safe2d_unloaded7_dispersion(disp;
                                          savepath = joinpath(@__DIR__, "figure", "fig5", "safe2d_unloaded7_dispersion.png"),
                                          omega_max::Real = 2.0,
                                          ve_max::Real = 2.2,
                                          title::AbstractString = "SAFE 2D helical seven-wire strand")
    fig = CairoMakie.Figure(size = (1100, 430), fontsize = 13)
    ax1 = CairoMakie.Axis(fig[1, 1],
                          xlabel = "ka",
                          ylabel = "Omega = omega*a/cs",
                          title = "frequency branches")
    ax2 = CairoMakie.Axis(fig[1, 2],
                          xlabel = "Omega = omega*a/cs",
                          ylabel = "Ve/cs",
                          title = "energy/group velocity")

    colors = CairoMakie.to_colormap(:tab10)
    for j in 1:disp.n_modes
        color = colors[mod1(j, length(colors))]
        omega_j = disp.Omega[:, j]
        valid = isfinite.(omega_j) .& (omega_j .>= 0.0) .& (omega_j .<= omega_max)
        if count(valid) >= 2
            CairoMakie.lines!(ax1, disp.ka[valid], omega_j[valid];
                              color = color, linewidth = 1.4)
        end

        ve_j = disp.ve[:, j]
        valid2 = valid .& isfinite.(ve_j) .& (ve_j .>= 0.0) .& (ve_j .<= ve_max)
        if any(valid2)
            CairoMakie.scatter!(ax2, omega_j[valid2], ve_j[valid2];
                                color = color, markersize = 5)
        end
    end

    CairoMakie.vlines!(ax2, [0.33]; color = :red, linestyle = :dash, linewidth = 1.4)
    CairoMakie.text!(ax2, 0.335, 0.08; text = "Fig. 5 notch ~0.33",
                     color = :red, fontsize = 11)

    CairoMakie.xlims!(ax1, minimum(disp.ka), maximum(disp.ka))
    CairoMakie.ylims!(ax1, 0.0, omega_max)
    CairoMakie.xlims!(ax2, 0.0, omega_max)
    CairoMakie.ylims!(ax2, 0.0, ve_max)
    CairoMakie.Label(fig[0, :], title; fontsize = 17, font = :bold)
    CairoMakie.save(savepath, fig)
    println("    saved figure : ", savepath)
    return fig
end

function run_safe2d_unloaded7_plot(; savepath = joinpath(@__DIR__, "figure", "fig5", "safe2d_unloaded7_dispersion.png"),
                                    ka_min::Real = 0.02,
                                    ka_max::Real = 2.4,
                                    n_ka::Int = 30,
                                    n_modes::Int = 12,
                                    mesh_h_over_a::Real = 1 / 4,
                                    omega_max::Real = 2.0,
                                    ve_max::Real = 2.2,
                                    verbose::Bool = true)
    disp = safe2d_unloaded7_dispersion(ka_min = ka_min,
                                       ka_max = ka_max,
                                       n_ka = n_ka,
                                       n_modes = n_modes,
                                       mesh_h_over_a = mesh_h_over_a,
                                       verbose = verbose)
    fig = plot_safe2d_unloaded7_dispersion(disp;
                                           savepath = savepath,
                                           omega_max = omega_max,
                                           ve_max = ve_max)
    return (dispersion = disp, fig = fig, savepath = savepath)
end

# =============================================================================
# 7. FREQUENCY TABLES AND CONVERGENCE
# =============================================================================

function print_safe2d_frequency_table(table)
    println("[SAFE 2D helical seven-wire reference]")
    println("    source        : ", table.ref.source)
    println("    a             : ", table.ref.a, " m")
    println("    r_outer/a     : ", table.ref.r_outer / table.ref.a)
    println("    R/a           : ", table.ref.helix_radius / table.ref.a)
    println("    alpha         : ", table.ref.alpha_deg, " deg")
    println("    mesh_h/a      : ", table.mesh_h / table.ref.a)
    println("    nodes/elements: ", size(table.mesh.xy, 1), " / ", size(table.mesh.triangles, 1))
    println("    welded contact node pairs: ", table.mesh.n_welded)
    print("    ")
    @printf("%-10s", "ka")
    for j in 1:table.n_modes
        @printf("  %-12s", "Omega_$j")
    end
    println()
    for row in table.rows
        print("    ")
        @printf("%-10.5f", row.ka)
        for val in row.Omega
            @printf("  %-12.6e", val)
        end
        println()
    end
    return nothing
end

function safe2d_unloaded7_frequency_table(; ka_values = (0.05, 0.10, 0.20, 0.40, 0.60),
                                           n_modes::Int = 5,
                                           mesh_h_over_a::Real = 1 / 6,
                                           ref = safe2d_treyssede2016_unloaded7_reference(),
                                           verbose::Bool = true)
    mesh = safe2d_unloaded7_mesh(ref = ref, mesh_h = ref.a * mesh_h_over_a)
    mats = safe2d_assemble_matrices(mesh.triangles, mesh.xy, ref)
    rows = NamedTuple[]
    for ka in ka_values
        Omega = safe2d_omega_values(mats, ka; n_modes = n_modes)
        push!(rows, (
            ka = Float64(ka),
            Omega = Omega,
            frequency_hz = Omega .* ref.cs ./ (2 * pi * ref.a),
        ))
    end
    table = (
        ref = ref,
        mesh = mesh,
        mats = mats,
        rows = rows,
        n_modes = n_modes,
        mesh_h = ref.a * mesh_h_over_a,
    )
    verbose && print_safe2d_frequency_table(table)
    return table
end

function safe2d_unloaded7_table_convergence(; ka_values = (0.05, 0.10, 0.20, 0.40, 0.60),
                                             mesh_h_over_a_values = (1 / 5, 1 / 6, 1 / 8),
                                             n_modes::Int = 5,
                                             verbose::Bool = true)
    tables = NamedTuple[]
    for ratio in mesh_h_over_a_values
        verbose && println("\n[SAFE 2D convergence] mesh_h/a = $ratio")
        table = safe2d_unloaded7_frequency_table(ka_values = ka_values,
                                                 mesh_h_over_a = ratio,
                                                 n_modes = n_modes,
                                                 verbose = verbose)
        push!(tables, (
            mesh_h_over_a = Float64(ratio),
            table = table,
        ))
    end
    return (tables = tables)
end
