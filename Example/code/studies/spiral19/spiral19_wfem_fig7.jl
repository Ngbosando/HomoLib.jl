using LinearAlgebra
using SparseArrays
using Printf: @printf
using CairoMakie
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF

include(joinpath(@__DIR__, "..", "..", "mesh", "spiral19_mesh.jl"))
include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))
include(joinpath(@__DIR__, "..", "..", "dispersion", "dispersion_plots.jl"))

# 1. RUNTIME, MATERIAL, AND INDEX UTILITIES

spiral19_steel_cs(; E::Real = 2.17e11, nu::Real = 0.28, rho::Real = 7800.0) =
    shear_velocity(; E = E, nu = nu, rho = rho)

spiral19_steel_cl(; E::Real = 2.17e11, nu::Real = 0.28, rho::Real = 7800.0) =
    long_velocity(; E = E, nu = nu, rho = rho)

function ensure_spiral19_wfem_runtime!()
    include(joinpath(@__DIR__, "..", "cable7", "wfem_cable7_twisted.jl"))
    return nothing
end

function spiral19_volume_element_type(element_order::Integer,
                                       element_type::Union{Nothing,Symbol})
    element_order > 0 || error("element_order must be > 0.")
    resolved = element_type === nothing ? element_symbol(:Tet, Int(element_order)) :
               element_type
    expected = element_symbol(:Tet, Int(element_order))
    get_element_family(resolved) == :Tet ||
        error("Only tetrahedral elements are supported for the 19-wire Gmsh mesh.")
    resolved == expected ||
        error("element_type=$resolved is incompatible with element_order=$element_order.")
    return resolved
end

function expand_vector_dofs(nodes::AbstractVector{<:Integer}; dofs_per_node::Int = 3)
    isempty(nodes) && return Int[]
    out = Vector{Int}(undef, dofs_per_node * length(nodes))
    k = 1
    for n in nodes
        base = dofs_per_node * (Int(n) - 1)
        for d in 1:dofs_per_node
            out[k] = base + d
            k += 1
        end
    end
    return out
end

function dedupe_preserve_order(values::AbstractVector{<:Integer})
    seen = Set{Int}()
    out = Int[]
    for v in values
        vi = Int(v)
        vi in seen && continue
        push!(out, vi)
        push!(seen, vi)
    end
    return out
end

# 2. WIRE OWNERSHIP AND CONTACT WELDING

function spiral19_wire_center_at(w::Spiral19Wire, z::Real,
                                  geometry::Spiral19Geometry)
    if w.layer == 0
        return 0.0, 0.0
    end
    theta = w.theta + (Float64(z) / geometry.dz) * w.twist_per_cell
    return w.helix_radius * cos(theta), w.helix_radius * sin(theta)
end

function spiral19_nearest_wire_id(geometry::Spiral19Geometry,
                                   x::Real, y::Real, z::Real)
    best_id = geometry.wires[1].id
    best_metric = Inf
    for w in geometry.wires
        cx, cy = spiral19_wire_center_at(w, z, geometry)
        metric = hypot(Float64(x) - cx, Float64(y) - cy) / w.radius
        if metric < best_metric
            best_metric = metric
            best_id = w.id
        end
    end
    return best_id
end

function spiral19_node_owner_sets(elements::Matrix{Int},
                                   nodes::Matrix{Float64},
                                   geometry::Spiral19Geometry)
    owners = [Set{Int}() for _ in axes(nodes, 1)]
    for e in axes(elements, 1)
        conn = @view elements[e, :]
        x = sum(nodes[n, 1] for n in conn) / length(conn)
        y = sum(nodes[n, 2] for n in conn) / length(conn)
        z = sum(nodes[n, 3] for n in conn) / length(conn)
        owner = spiral19_nearest_wire_id(geometry, x, y, z)
        for n in conn
            push!(owners[n], owner)
        end
    end

    for i in eachindex(owners)
        if isempty(owners[i])
            push!(owners[i], spiral19_nearest_wire_id(
                geometry, nodes[i, 1], nodes[i, 2], nodes[i, 3]))
        end
    end
    return owners
end

function spiral19_node_element_sets(elements::Matrix{Int}, nnode::Integer)
    node_elements = [Set{Int}() for _ in 1:Int(nnode)]
    for e in axes(elements, 1), n in @view elements[e, :]
        push!(node_elements[n], e)
    end
    return node_elements
end

spiral19_pair_key(a::Integer, b::Integer) =
    Int(a) < Int(b) ? (Int(a), Int(b)) : (Int(b), Int(a))

function spiral19_contact_owner_pair(owners_a::Set{Int},
                                      owners_b::Set{Int},
                                      contact_pairs::Set{Tuple{Int,Int}})
    for a in owners_a, b in owners_b
        a == b && continue
        spiral19_pair_key(a, b) in contact_pairs && return true
    end
    return false
end

function spiral19_weld_close_nodes(elements::Matrix{Int},
                                    nodes::Matrix{Float64},
                                    ind_BACK::Vector{Int},
                                    ind_FRONT::Vector{Int};
                                    geometry::Spiral19Geometry,
                                    tol::Real = 0.0)
    tol = Float64(tol)
    tol > 0 || return (
        elements = elements,
        nodes = nodes,
        ind_BACK = ind_BACK,
        ind_FRONT = ind_FRONT,
        ind_I = [i for i in axes(nodes, 1)
                 if !(i in Set{Int}(vcat(ind_BACK, ind_FRONT)))],
        n_welded = 0,
    )

    nnode = size(nodes, 1)
    parent = collect(1:nnode)
    rank = zeros(Int, nnode)
    owner_sets = spiral19_node_owner_sets(elements, nodes, geometry)
    root_element_sets = spiral19_node_element_sets(elements, nnode)
    contact_pairs = Set(spiral19_pair_key(a, b)
                        for (a, b) in geometry.contact_pairs)
    isempty(contact_pairs) && return (
        elements = elements,
        nodes = nodes,
        ind_BACK = ind_BACK,
        ind_FRONT = ind_FRONT,
        ind_I = [i for i in axes(nodes, 1)
                 if !(i in Set{Int}(vcat(ind_BACK, ind_FRONT)))],
        n_welded = 0,
    )

    function find_root(i::Int)
        root = i
        while parent[root] != root
            root = parent[root]
        end
        while parent[i] != i
            nxt = parent[i]
            parent[i] = root
            i = nxt
        end
        return root
    end

    function union_nodes!(a::Int, b::Int)
        ra = find_root(a)
        rb = find_root(b)
        ra == rb && return false
        isempty(intersect(root_element_sets[ra], root_element_sets[rb])) ||
            return false
        if rank[ra] < rank[rb]
            parent[ra] = rb
            union!(root_element_sets[rb], root_element_sets[ra])
        elseif rank[ra] > rank[rb]
            parent[rb] = ra
            union!(root_element_sets[ra], root_element_sets[rb])
        else
            parent[rb] = ra
            union!(root_element_sets[ra], root_element_sets[rb])
            rank[ra] += 1
        end
        return true
    end

    buckets = Dict{NTuple{3,Int},Vector{Int}}()
    tol2 = tol^2
    for i in 1:nnode
        key = (floor(Int, nodes[i, 1] / tol),
               floor(Int, nodes[i, 2] / tol),
               floor(Int, nodes[i, 3] / tol))
        for dx in -1:1, dy in -1:1, dz in -1:1
            other_key = (key[1] + dx, key[2] + dy, key[3] + dz)
            for j in get(buckets, other_key, Int[])
                dsq = (nodes[i, 1] - nodes[j, 1])^2 +
                      (nodes[i, 2] - nodes[j, 2])^2 +
                      (nodes[i, 3] - nodes[j, 3])^2
                if dsq <= tol2 &&
                   spiral19_contact_owner_pair(owner_sets[i], owner_sets[j],
                                                contact_pairs)
                    union_nodes!(i, j)
                end
            end
        end
        push!(get!(buckets, key, Int[]), i)
    end

    # Periodic consistency: if contact welding merges nodes on one end face,
    # merge the corresponding nodes on the opposite end face as well.
    changed = true
    while changed
        changed = false

        back_to_fronts = Dict{Int,Vector{Int}}()
        front_to_backs = Dict{Int,Vector{Int}}()
        for (nb, nf) in zip(ind_BACK, ind_FRONT)
            rb = find_root(nb)
            rf = find_root(nf)
            push!(get!(back_to_fronts, rb, Int[]), rf)
            push!(get!(front_to_backs, rf, Int[]), rb)
        end

        for fronts in values(back_to_fronts)
            refs = unique(find_root.(fronts))
            isempty(refs) && continue
            ref = refs[1]
            for f in refs[2:end]
                changed |= union_nodes!(ref, f)
                ref = find_root(ref)
            end
        end

        for backs in values(front_to_backs)
            refs = unique(find_root.(backs))
            isempty(refs) && continue
            ref = refs[1]
            for b in refs[2:end]
                changed |= union_nodes!(ref, b)
                ref = find_root(ref)
            end
        end
    end

    groups = Dict{Int,Vector{Int}}()
    for i in 1:nnode
        push!(get!(groups, find_root(i), Int[]), i)
    end

    old_to_new = zeros(Int, nnode)
    new_nodes = zeros(Float64, length(groups), 3)
    for (new_id, root) in enumerate(sort(collect(keys(groups))))
        ids = groups[root]
        for i in ids
            old_to_new[i] = new_id
        end
        new_nodes[new_id, :] .= vec(sum(nodes[ids, :]; dims = 1)) ./ length(ids)
    end

    new_elements = reshape([old_to_new[i] for i in vec(elements)], size(elements))
    n_corner_nodes = min(4, size(new_elements, 2))
    bad_elements = count(e -> length(unique(@view new_elements[e, 1:n_corner_nodes])) <
                              n_corner_nodes,
                         axes(new_elements, 1))
    bad_elements == 0 ||
        error("Contact welding collapsed $bad_elements elements. Reduce contact_weld_tol_over_r0.")

    new_BACK = Int[]
    new_FRONT = Int[]
    seen_B = Set{Int}()
    seen_F = Set{Int}()
    for (nb, nf) in zip(ind_BACK, ind_FRONT)
        b = old_to_new[nb]
        f = old_to_new[nf]
        if !(b in seen_B) && !(f in seen_F)
            push!(new_BACK, b)
            push!(new_FRONT, f)
            push!(seen_B, b)
            push!(seen_F, f)
        end
    end

    length(new_BACK) == length(new_FRONT) ||
        error("BACK/FRONT counts differ after contact welding: $(length(new_BACK)) vs $(length(new_FRONT)).")

    boundary = Set{Int}(vcat(new_BACK, new_FRONT))
    new_I = [i for i in axes(new_nodes, 1) if !(i in boundary)]

    return (
        elements = new_elements,
        nodes = new_nodes,
        ind_BACK = new_BACK,
        ind_FRONT = new_FRONT,
        ind_I = new_I,
        n_welded = nnode - size(new_nodes, 1),
    )
end

# 3. WFEM CELL ASSEMBLY

function build_spiral19_cell_from_wfem_data(elements::Matrix{Int},
                                            nodes_xyz::Matrix{Float64},
                                            ind_BACK::Vector{Int},
                                            ind_FRONT::Vector{Int},
                                            ind_I::Vector{Int};
                                            geometry::Spiral19Geometry,
                                            element_type::Symbol = :Tet10,
                                            int_order::Integer = 2,
                                            E::Real = 2.17e11,
                                            nu::Real = 0.28,
                                            rho::Real = 7800.0,
                                            contact_weld_tol::Real = 0.0)
    int_order > 0 || error("int_order must be > 0.")
    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK/FRONT counts differ: $(length(ind_BACK)) vs $(length(ind_FRONT)).")

    welded = spiral19_weld_close_nodes(elements, nodes_xyz, ind_BACK, ind_FRONT;
                                        geometry = geometry,
                                        tol = contact_weld_tol)
    elements = welded.elements
    nodes = welded.nodes
    ind_BACK = welded.ind_BACK
    ind_FRONT = welded.ind_FRONT
    ind_I = welded.ind_I

    dim = 3
    mat = ElasticMaterial(dim; E = E, ν = nu, ρ = rho)
    geom_data = precompute_geometric_data(element_type, Int(int_order), dim,
                                          elements, nodes, mat)
    assembled = assemble_KMF(elements, nodes, mat, dim, geom_data;
                             compute_mass = :consistent)
    K = assembled.K
    M = assembled.M

    dofL_global = expand_vector_dofs(ind_BACK)
    dofR_global = expand_vector_dofs(ind_FRONT)
    dofI_global = expand_vector_dofs(ind_I)

    nL = length(dofL_global)
    nR = length(dofR_global)
    nI = length(dofI_global)
    nL == nR || error("WFEM needs matching BACK/FRONT dofs. Got $nL vs $nR.")

    perm = vcat(dofL_global, dofR_global, dofI_global)
    K = K[perm, perm]
    M = M[perm, perm]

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

    cs = spiral19_steel_cs(E = E, nu = nu, rho = rho)
    cl = spiral19_steel_cl(E = E, nu = nu, rho = rho)
    params = (
        a = geometry.r0,
        L = geometry.dz,
        twist_angle = 0.0,
        element_type = element_type,
        int_order = Int(int_order),
        E = Float64(E),
        nu = Float64(nu),
        rho = Float64(rho),
        cs = cs,
        cl = cl,
        phi1_deg = rad2deg(geometry.phi1),
        phi2_deg = rad2deg(geometry.phi2),
        r0 = geometry.r0,
        r1 = geometry.r1,
        r2 = geometry.r2,
        n_left = nL,
        n_right = nR,
        n_internal = nI,
        n_welded_contact_nodes = welded.n_welded,
        contact_weld_tol = Float64(contact_weld_tol),
        contact_weld_tol_over_r0 = Float64(contact_weld_tol) / geometry.r0,
    )

    return (
        K = K, M = M,
        dofL = new_dofL, dofR = new_dofR, dofI = new_dofI,
        master = master,
        KMM = KMM, MMM = MMM,
        KMI = KMI, KIM = KIM, KII = KII,
        MMI = MMI, MIM = MIM, MII = MII,
        KII_factor = KII_factor,
        nodes = nodes,
        elements = elements,
        ind_BACK = ind_BACK,
        ind_FRONT = ind_FRONT,
        ind_I = ind_I,
        geometry = geometry,
        params = params,
    )
end

# 4. GMSH MESH-TO-CELL DRIVER

function build_spiral19_cell(; element_order::Integer = 2,
                               int_order::Integer = 2,
                               element_type::Union{Nothing,Symbol} = nothing,
                               show_gui::Bool = false,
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
                               E::Real = 2.17e11,
                               nu::Real = 0.28,
                               rho::Real = 7800.0,
                               periodic::Bool = true,
                               contact_weld_tol_over_r0::Union{Nothing,Real} = nothing,
                               mesh_kwargs...)
    elem_type = spiral19_volume_element_type(element_order, element_type)
    geometry = spiral19_geometry(; r0 = r0,
                                 r_ratio = r_ratio,
                                 r1_ratio = r1_ratio,
                                 r2_ratio = r2_ratio,
                                 delta_over_r0 = delta_over_r0,
                                 phi1_deg = phi1_deg,
                                 phi2_deg = phi2_deg,
                                 N1 = N1,
                                 N2 = N2)
    mesh_h_eff_over_r0 = mesh_h === nothing ?
                         Float64(mesh_h_over_r0) :
                         Float64(mesh_h) / geometry.r0
    weld_tol_over_r0 = contact_weld_tol_over_r0 === nothing ?
                       max(1.2 * Float64(delta_over_r0),
                           min(0.06, 0.2 * mesh_h_eff_over_r0)) :
                       Float64(contact_weld_tol_over_r0)
    weld_tol_over_r0 >= 0 ||
        error("contact_weld_tol_over_r0 must be >= 0.")

    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        if periodic
            generate_spiral19_periodic_mesh_and_retrieve_wfem_data(;
                element_order = Int(element_order),
                element_type = elem_type,
                phi1_deg = phi1_deg,
                phi2_deg = phi2_deg,
                r0 = r0,
                r_ratio = r_ratio,
                r1_ratio = r1_ratio,
                r2_ratio = r2_ratio,
                delta_over_r0 = delta_over_r0,
                N1 = N1,
                N2 = N2,
                mesh_h = mesh_h,
                mesh_h_over_r0 = mesh_h_over_r0,
                n_layers = n_layers,
                mesh_kwargs...,
            )
        else
            generate_spiral19_mesh_and_retrieve_wfem_data(;
                show_gui = show_gui,
                element_order = Int(element_order),
                int_order = Int(int_order),
                element_type = elem_type,
                phi1_deg = phi1_deg,
                phi2_deg = phi2_deg,
                r0 = r0,
                r_ratio = r_ratio,
                r1_ratio = r1_ratio,
                r2_ratio = r2_ratio,
                delta_over_r0 = delta_over_r0,
                N1 = N1,
                N2 = N2,
                mesh_h = mesh_h,
                mesh_h_over_r0 = mesh_h_over_r0,
                n_layers = n_layers,
                mesh_kwargs...,
            )
        end

    cell = build_spiral19_cell_from_wfem_data(
        elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I;
        geometry = geometry,
        element_type = elem_type,
        int_order = Int(int_order),
        E = E,
        nu = nu,
        rho = rho,
        contact_weld_tol = weld_tol_over_r0 * geometry.r0,
    )

    return (
        cell = cell,
        mesh = (
            elements = elements,
            nodes = nodes_xyz,
            ind_BACK = ind_BACK,
            ind_FRONT = ind_FRONT,
            ind_I = ind_I,
        ),
        geometry = geometry,
    )
end

# 5. DISPERSION POINTS AND FIGURE

function spiral19_selected_points(disp;
                                  ve_min::Real = 0.0,
                                  ve_max::Real = 1.8,
                                  vp_min::Real = -Inf,
                                  vp_max::Real = Inf,
                                  max_modes_per_frequency::Union{Nothing,Int} = 10)
    return dispersion_points(disp; ve_min = ve_min, ve_max = ve_max,
                             vp_min = vp_min, vp_max = vp_max,
                             max_modes_per_frequency = max_modes_per_frequency)
end

function plot_spiral19_fig7(disp;
                            savepath = joinpath(@__DIR__, "figure", "fig7", "spiral19_fig7_wfem.png"),
                            title::AbstractString = "19-wire spiral strand - WFEM Fig. 7",
                            ve_min::Real = 0.0,
                            ve_max::Real = 1.8,
                            max_modes_per_frequency::Union{Nothing,Int} = 10)
    return plot_energy_velocity(disp; savepath = savepath, title = title,
                                ve_min = ve_min, ve_max = ve_max,
                                max_modes_per_frequency = max_modes_per_frequency,
                                color = (:black, 0.50))
end

# 6. FIGURE-7 BENCHMARK DRIVER

function run_spiral19_fig7_wfem(; reduction::Symbol = :gbms,
                                  Omega_min::Real = 0.02,
                                  Omega_max::Real = 1.0,
                                  n_freq::Int = 18,
                                  method::Symbol = :alvaro_sparse,
                                  nev::Int = 120,
                                  nfixed::Int = 60,
                                  fmax_factor::Real = 4.0,
                                  n_bar::Real = 3.0,
                                  mac_threshold::Real = 0.3,
                                  initial_lcc_modes::Union{Nothing,Int} = 120,
                                  max_lcc_modes::Union{Nothing,Int} = 200,
                                  tol_unit::Real = 5.0e-2,
                                  attn_max::Real = 1.0e-3,
                                  partial_solver::Symbol = :auto,
                                  restarts::Int = 120,
                                  save_fig::Bool = true,
                                  fig_savepath = joinpath(@__DIR__, "figure", "fig7", "spiral19_fig7_wfem.png"),
                                  verbose::Bool = true,
                                  progress::Bool = true,
                                  mesh_kwargs...)
    built = build_spiral19_cell(; mesh_kwargs...)
    cell = built.cell
    reduction_eff = reduction === :gmbs ? :gbms : reduction
    ensure_spiral19_wfem_runtime!()
    verbose && @printf("[spiral19] nodes=%d elements=%d dofs=%d BACK/FRONT/I=%d/%d/%d welded=%d\n",
                       size(cell.nodes, 1), size(cell.elements, 1),
                       3 * size(cell.nodes, 1),
                       length(cell.ind_BACK), length(cell.ind_FRONT),
                       length(cell.ind_I), cell.params.n_welded_contact_nodes)
    verbose && @printf("           phi1=%.3f deg phi2=%.3f deg L/r0=%.5g cs=%.4g weld_tol/r0=%.4g\n",
                       cell.params.phi1_deg, cell.params.phi2_deg,
                       cell.params.L / cell.params.r0, cell.params.cs,
                       cell.params.contact_weld_tol_over_r0)

    reduce_fn = Base.invokelatest(getfield, @__MODULE__, :reduce_twisted7_cell)
    dispersion_fn = Base.invokelatest(getfield, @__MODULE__, :compute_twisted7_dispersion)

    reduced = Base.invokelatest(reduce_fn, cell;
                                reduction = reduction_eff,
                                Omega_max = Omega_max,
                                nfixed = nfixed,
                                fmax_factor = fmax_factor,
                                n_bar = n_bar,
                                mac_threshold = mac_threshold,
                                initial_lcc_modes = initial_lcc_modes,
                                max_lcc_modes = max_lcc_modes,
                                verbose = verbose)

    disp = Base.invokelatest(dispersion_fn, reduced.cell;
                             Omega_min = Omega_min,
                             Omega_max = Omega_max,
                             n_freq = n_freq,
                             method = method,
                             nev = nev,
                             partial_solver = partial_solver,
                             vg_method = :energy,
                             tol_unit = tol_unit,
                             attn_max = attn_max,
                             restarts = restarts,
                             progress = progress)

    fig = save_fig ? plot_spiral19_fig7(disp; savepath = fig_savepath) : nothing

    return (
        cell = cell,
        reduced = reduced,
        dispersion = disp,
        fig = fig,
        mesh = built.mesh,
        geometry = built.geometry,
    )
end


# 7. STANDALONE ENTRY POINT

# if abspath(PROGRAM_FILE) == @__FILE__
    res = run_spiral19_fig7_wfem(
        reduction = :gbms,

        element_order = 2,
        int_order = 2,
        phi1_deg = 35.0,
        r0 = 2.7e-3,
        r1_ratio = 0.5,
        r2_ratio = 0.5,
        mesh_h_over_r0 = 0.2,
        n_layers = 10,

        Omega_min = 0.02,
        Omega_max = 1.0,
        n_freq = 150,
        nev = 150,
        nfixed = 60,

        initial_lcc_modes = 120,
        max_lcc_modes = 200,

        save_fig = true,
        verbose = true,
        progress = true,
    )
# end

