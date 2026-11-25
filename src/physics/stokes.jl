# physics/stokes.jl — Stokes : carte des DDL et utilitaires de test
# (extrait de assembler/assemble.jl, sans modification)

# Stokes DOF Map (fieldwise block layout)
# ─────────────────────────────────────────────────────────────

"""
    StokesMap

Maps mesh nodes to fieldwise Stokes DOFs:
- Velocity: node i, component d → DOF (i-1)*dim + d
- Pressure: corner node with pressure index k → DOF n_vel + k

Total DOFs = n_vel + n_p
"""
struct StokesMap
    n_nodes::Int           # Total mesh nodes
    dim::Int               # Spatial dimension
    n_vel::Int             # = dim * n_nodes
    n_p::Int               # Number of pressure DOFs (unique pressure nodes)
    p1_map::Vector{Int}    # p1_map[i] = pressure index (0 if node has no pressure DOF)
end

"""
    make_stokes_map(conn, n_nodes, dim) → (StokesMap, corner_nodes)

Build the fieldwise Stokes DOF map. Pressure nodes are determined
from `pressure_nodes_indices` based on element topology.
"""
function make_stokes_map(conn::Matrix{Int}, n_nodes::Int, dim::Int)
    NN = size(conn, 2)
    p_indices = pressure_nodes_indices(NN, dim)
    corner_nodes = sort!(unique(vec(conn[:, p_indices])))
    p1_map = zeros(Int, n_nodes)
    for (k, nd) in enumerate(corner_nodes)
        p1_map[nd] = k
    end
    n_p = length(corner_nodes)
    n_vel = dim * n_nodes
    return StokesMap(n_nodes, dim, n_vel, n_p, p1_map), corner_nodes
end

"""
    gidx(sm, nd, comp) → global DOF index

comp = 1..dim → velocity DOF
comp = dim+1  → pressure DOF of node nd
"""
function gidx(sm::StokesMap, nd::Int, comp::Int)
    if comp <= sm.dim
        return (nd - 1) * sm.dim + comp
    else
        return sm.n_vel + sm.p1_map[nd]
    end
end

"""
    split_stokes_solution(U, sm) → (V=..., P=...)

Split solution vector into velocity V and pressure P parts.
"""
function split_stokes_solution(U::AbstractVector, sm::StokesMap)
    return (V=U[1:sm.n_vel], P=U[sm.n_vel+1:end])
end

"""
    stokes_velocity_dofs(sm, node_ids) → Vector{Int}

All velocity DOFs for the given nodes.
"""
function stokes_velocity_dofs(sm::StokesMap, node_ids)
    return [gidx(sm, nd, d) for nd in node_ids for d in 1:sm.dim]
end

# ─────────────────────────────────────────────────────────────
# Stokes test helpers: mesh generation and solver wrappers
# ─────────────────────────────────────────────────────────────

"""
    stokes_mesh_tri6(nx, ny; x_min=0.0, x_max=1.0, y_min=0.0, y_max=1.0)

Generate a structured Tri6 mesh on [x_min, x_max] × [y_min, y_max].
Each quad cell is split into 2 triangles; midside nodes are added for P2.
Returns `(nodes, connectivity)`.
"""
function stokes_mesh_tri6(nx::Int, ny::Int;
                          x_min::Float64=0.0, x_max::Float64=1.0,
                          y_min::Float64=0.0, y_max::Float64=1.0)
    dx = (x_max - x_min) / nx
    dy = (y_max - y_min) / ny

    # Step 1: build corner nodes on (2nx+1) × (2ny+1) grid (for P2)
    n2x = 2*nx + 1
    n2y = 2*ny + 1
    nodes = Matrix{Float64}(undef, n2x * n2y, 2)
    k = 1
    for j in 0:2*ny, i in 0:2*nx
        nodes[k, 1] = x_min + i * dx / 2
        nodes[k, 2] = y_min + j * dy / 2
        k += 1
    end

    # Node index helper (0-based i,j on the 2×-refined grid)
    nidx(i, j) = j * n2x + i + 1

    # Step 2: build Tri6 connectivity (2 triangles per quad cell)
    Ne = 2 * nx * ny
    conn = Matrix{Int}(undef, Ne, 6)
    e = 1
    for jj in 0:ny-1, ii in 0:nx-1
        # Corners of the quad on the 2×-grid
        i0 = 2*ii; j0 = 2*jj
        # 4 corners
        n1 = nidx(i0,   j0)
        n2 = nidx(i0+2, j0)
        n3 = nidx(i0+2, j0+2)
        n4 = nidx(i0,   j0+2)
        # 4 edge midpoints
        m12 = nidx(i0+1, j0)
        m23 = nidx(i0+2, j0+1)
        m34 = nidx(i0+1, j0+2)
        m41 = nidx(i0,   j0+1)
        # Center
        mc  = nidx(i0+1, j0+1)

        # Triangle 1: n1-n2-n4 (corners), m12, mc, m41 (midside)
        conn[e, :] = [n1, n2, n4, m12, mc, m41]
        e += 1
        # Triangle 2: n2-n3-n4 (corners), m23, m34, mc (midside)
        conn[e, :] = [n2, n3, n4, m23, m34, mc]
        e += 1
    end

    return nodes, conn
end

"""
    stokes_boundary_sets(nodes; x_left, x_right, y_bottom, y_top)

Return a NamedTuple `(left, right, bottom, top)` of node index vectors
for the four edges of a rectangular domain.
"""
function stokes_boundary_sets(nodes::Matrix{Float64};
                              x_left::Float64=0.0, x_right::Float64=1.0,
                              y_bottom::Float64=0.0, y_top::Float64=1.0)
    left   = findall(isapprox.(nodes[:,1], x_left;   atol=1e-12))
    right  = findall(isapprox.(nodes[:,1], x_right;  atol=1e-12))
    bottom = findall(isapprox.(nodes[:,2], y_bottom; atol=1e-12))
    top    = findall(isapprox.(nodes[:,2], y_top;    atol=1e-12))
    return (left=left, right=right, bottom=bottom, top=top)
end

"""
    first_p1_node(node_set, sm) → Int

Return the first node in `node_set` that carries a pressure DOF.
"""
function first_p1_node(node_set, sm::StokesMap)
    for nd in node_set
        sm.p1_map[nd] > 0 && return nd
    end
    error("No P1 node found in the given node set")
end

"""
    solve_stokes_via_solve!(nodes, conn, mat; vel_bcs, p_fix, p_val=0.0)

Assemble and solve a Stokes problem with velocity BCs specified as tuples:
  `vel_bcs = [(node_set, fix_ux::Bool, fix_uy::Bool, ux_val, uy_val), ...]`
and a single pressure pin node `p_fix`.
Returns `(u, v, p, U)` where u,v are per-node velocity, p is per-node pressure.
"""
function solve_stokes_via_solve!(
        nodes::Matrix{Float64}, conn::Matrix{Int}, mat::StokesMaterial;
        vel_bcs::Vector=Tuple{Vector{Int},Bool,Bool,Float64,Float64}[],
        p_fix::Int=0, p_val::Float64=0.0)

    dim = mat.dim
    sm, _ = make_stokes_map(conn, size(nodes, 1), dim)
    geom = precompute_geometric_data(:Tri6, 2, dim, conn, nodes, mat)
    res = assemble_KMF(conn, nodes, mat, dim, geom)
    n_dof = sm.n_vel + sm.n_p

    # Build Dirichlet DOFs/vals
    dofs = Int[]
    vals = Float64[]

    for bc_tuple in vel_bcs
        node_set, fix_ux, fix_uy, ux_val, uy_val = bc_tuple
        for nd in node_set
            if fix_ux
                push!(dofs, gidx(sm, nd, 1))
                push!(vals, ux_val)
            end
            if fix_uy
                push!(dofs, gidx(sm, nd, 2))
                push!(vals, uy_val)
            end
        end
    end

    # Pin pressure
    if p_fix > 0 && sm.p1_map[p_fix] > 0
        push!(dofs, gidx(sm, p_fix, dim + 1))
        push!(vals, p_val)
    end

    bc = StokesDirichletBC(dofs, vals)
    U = solve!(res.K, res.F, zeros(n_dof), [bc])

    split = split_stokes_solution(U, sm)
    u = split.V[1:2:end]
    v = split.V[2:2:end]
    p = zeros(size(nodes, 1))
    for i in 1:size(nodes, 1)
        sm.p1_map[i] > 0 && (p[i] = U[sm.n_vel + sm.p1_map[i]])
    end

    return u, v, p, U
end

"""
    solve_stokes_nodewise_via_solve!(nodes, conn, mat; vel_nodes, ux_fun, uy_fun,
                                     p_fix=0, p_val=0.0, pressure_gauge=:pin)

Assemble and solve a Stokes problem with per-node velocity functions.
`ux_fun(x,y)` and `uy_fun(x,y)` provide Dirichlet values at `vel_nodes`.
`pressure_gauge` can be `:pin` (fix one node) or `:mean` (zero-mean constraint).
"""
function solve_stokes_nodewise_via_solve!(
        nodes::Matrix{Float64}, conn::Matrix{Int}, mat::StokesMaterial;
        vel_nodes::Vector{Int}=Int[],
        ux_fun=nothing, uy_fun=nothing,
        p_fix::Int=0, p_val::Float64=0.0,
        pressure_gauge::Symbol=:pin)

    dim = mat.dim
    sm, _ = make_stokes_map(conn, size(nodes, 1), dim)
    geom = precompute_geometric_data(:Tri6, 2, dim, conn, nodes, mat)
    res = assemble_KMF(conn, nodes, mat, dim, geom)
    n_dof = sm.n_vel + sm.n_p

    dofs = Int[]
    vals = Float64[]

    for nd in vel_nodes
        x, y = nodes[nd, 1], nodes[nd, 2]
        if ux_fun !== nothing
            push!(dofs, gidx(sm, nd, 1))
            push!(vals, ux_fun(x, y))
        end
        if uy_fun !== nothing
            push!(dofs, gidx(sm, nd, 2))
            push!(vals, uy_fun(x, y))
        end
    end

    if pressure_gauge === :pin && p_fix > 0 && sm.p1_map[p_fix] > 0
        push!(dofs, gidx(sm, p_fix, dim + 1))
        push!(vals, p_val)
    end

    bc = StokesDirichletBC(dofs, vals)

    K = copy(res.K)
    F = copy(res.F)

    if pressure_gauge === :mean
        # Add zero-mean pressure constraint via Lagrange multiplier
        p_dof_indices = [sm.n_vel + sm.p1_map[i] for i in 1:sm.n_nodes if sm.p1_map[i] > 0]
        # Augment system: [K C'; C 0] [U; λ] = [F; 0]
        n_orig = size(K, 1)
        I_aug = Int[]; J_aug = Int[]; V_aug = Float64[]
        for pd in p_dof_indices
            push!(I_aug, n_orig + 1); push!(J_aug, pd); push!(V_aug, 1.0)
            push!(I_aug, pd); push!(J_aug, n_orig + 1); push!(V_aug, 1.0)
        end
        C_aug = sparse(I_aug, J_aug, V_aug, n_orig + 1, n_orig + 1)
        K_aug = blockdiag(K, spzeros(1, 1)) + C_aug
        F_aug = [F; 0.0]

        # Apply velocity BCs on augmented system
        for (d, v) in zip(dofs, vals)
            for j in axes(K_aug, 2)
                K_aug[d, j] = 0.0
            end
            K_aug[d, d] = 1.0
            F_aug[d] = v
        end

        U_aug = K_aug \ F_aug
        U = U_aug[1:n_dof]
    else
        U = solve!(K, F, zeros(n_dof), [bc])
    end

    split = split_stokes_solution(U, sm)
    u = split.V[1:2:end]
    v = split.V[2:2:end]
    p = zeros(size(nodes, 1))
    for i in 1:size(nodes, 1)
        sm.p1_map[i] > 0 && (p[i] = U[sm.n_vel + sm.p1_map[i]])
    end

    return u, v, p, U
end

"""
    solve_stokes_periodic_channel_body_force(nx, ny; L, h, mu, body_force_x)

Solve Poiseuille-type channel flow with periodic BCs in x, no-slip on top/bottom,
and a horizontal body force. Returns `(U, nodes, stokes_map, conn)`.
"""
function solve_stokes_periodic_channel_body_force(
        nx::Int, ny::Int;
        L::Float64=2.0, h::Float64=1.0,
        mu::Float64=1.0, body_force_x::Float64=1.0)

    dim = 2
    nodes, conn = stokes_mesh_tri6(nx, ny; x_min=0.0, x_max=L, y_min=0.0, y_max=h)
    mat = StokesMaterial(dim; μ=mu)
    sm, _ = make_stokes_map(conn, size(nodes, 1), dim)
    geom = precompute_geometric_data(:Tri6, 2, dim, conn, nodes, mat)

    bf = [body_force_x, 0.0]
    res = assemble_KMF(conn, nodes, mat, dim, geom; body_force=bf)
    n_dof = sm.n_vel + sm.n_p

    # No-slip on bottom and top
    bottom = findall(isapprox.(nodes[:, 2], 0.0; atol=1e-12))
    top    = findall(isapprox.(nodes[:, 2], h;   atol=1e-12))
    noslip_nodes = unique(vcat(bottom, top))

    dofs = Int[]
    vals = Float64[]
    for nd in noslip_nodes
        push!(dofs, gidx(sm, nd, 1)); push!(vals, 0.0)
        push!(dofs, gidx(sm, nd, 2)); push!(vals, 0.0)
    end

    # Periodic in x: left-right velocity pairs
    left  = findall(isapprox.(nodes[:, 1], 0.0; atol=1e-12))
    right = findall(isapprox.(nodes[:, 1], L;   atol=1e-12))

    # Match left/right by y-coordinate
    left_sorted  = sort(left, by=n -> nodes[n, 2])
    right_sorted = sort(right, by=n -> nodes[n, 2])

    vel_pairs = Tuple{Int,Int}[]
    p_pairs   = Tuple{Int,Int}[]
    for (ln, rn) in zip(left_sorted, right_sorted)
        push!(vel_pairs, (ln, rn))
        if sm.p1_map[ln] > 0 && sm.p1_map[rn] > 0
            push!(p_pairs, (ln, rn))
        end
    end

    bc_noslip   = StokesDirichletBC(dofs, vals)
    bc_periodic = StokesPeriodicHomogenizationBC(vel_pairs, p_pairs, sm)

    # Pin one interior pressure node
    interior_p = findfirst(i -> sm.p1_map[i] > 0 &&
                           !(i in Set(noslip_nodes)) &&
                           !isapprox(nodes[i, 1], 0.0; atol=1e-12) &&
                           !isapprox(nodes[i, 1], L; atol=1e-12),
                           1:size(nodes, 1))
    bc_pin = StokesDirichletBC([gidx(sm, interior_p, dim + 1)], [0.0])

    U = solve!(res.K, res.F, zeros(n_dof), [bc_noslip, bc_pin, bc_periodic])

    return (U=U, nodes=nodes, stokes_map=sm, conn=conn)
end
