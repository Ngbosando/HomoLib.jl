module BladedDiskFig15Fields

module ExistingCase
include("bladed_disk_coupled_article_compare.jl")
# The historical calibrated helper is absent in the current geometry file.
# Keep this compatibility name local to the new driver, with an explicit input
# override below; the shared benchmark and geometry remain unchanged.
p60_fig5_calibre() = p60_fig5_parameters()
end
include(joinpath(@__DIR__, "..", "structural_fields.jl"))
include(joinpath(@__DIR__, "..", "tetra_mesh_connectivity.jl"))
using .StructuralFields
using LinearAlgebra, SparseArrays, Printf

function build_model(; mesh_h = nothing, force_scale = ExistingCase.ARTICLE_SETTINGS.force_scale,
                     p60_geometry = ExistingCase.p60_fig5_parameters())
    api = ExistingCase
    cfg = api.case_config(:fig15)
    cfg = merge(cfg, (geometries = [cfg.geometries[1], cfg.geometries[2], p60_geometry],))
    geometries, hs, _ = api.case_mesh_settings(cfg, mesh_h)
    rings = [api.prepare_ring(g; mesh_h = h, MAT = api.MAT_BENCH) for (g, h) in zip(geometries, hs)]
    for (i, ring) in enumerate(rings)
        check_tetra_volume_connection(ring.sub.elements; name="Fig15 ring $i")
    end
    api.validate_problem_definition(cfg, rings)
    ports = api.build_ports(cfg, rings)
    maps = api.port_maps(ports)
    events = api.excitation_events(cfg, rings, maps; force_scale)
    counts = [size(r.sub.nodes, 1) for r in rings]
    offsets = cumsum(vcat(0, [r.N * n for (r, n) in zip(rings, counts)]))
    unions = api.DofUnion(last(offsets))
    raw_node(r, sector, node) = offsets[r] + sector * counts[r] + node
    for (i, ring) in enumerate(rings), sector in 0:ring.N-1
        for (left, right) in zip(ring.cell.ind_BACK, ring.cell.ind_FRONT)
            api.union_dofs!(unions, raw_node(i, sector, right),
                           raw_node(i, mod(sector + 1, ring.N), left))
        end
    end
    for constraint in api.physical_constraints(cfg, rings, maps)
        a = raw_node(constraint.a, constraint.sa, ports[constraint.a][constraint.qa])
        b = raw_node(constraint.b, constraint.sb, ports[constraint.b][constraint.qb])
        api.union_dofs!(unions, a, b)
    end
    roots = [api.find_root!(unions, i) for i in 1:last(offsets)]
    identifiers = Dict(root => i for (i, root) in enumerate(unique(roots)))
    numbering = [identifiers[root] for root in roots]
    ndof = 3length(identifiers)
    shifts = zeros(3)
    for interface in cfg.interfaces
        ra, rb = rings[interface.a], rings[interface.b]
        shifts[interface.b] = shifts[interface.a] +
            ra.sub.nodes[api.ring_node(ra, interface.anode), 3] -
            rb.sub.nodes[api.ring_node(rb, interface.bnode), 3]
    end
    # Keep local nodes for field recovery: tied ports need not be welded surfaces.
    display_nodes = zeros(last(offsets), 3)
    all_elements = Matrix{Int}[]
    Ik, Jk, Vk = Int[], Int[], Float64[]
    Im, Jm, Vm = Int[], Int[], Float64[]
    for (i, ring) in enumerate(rings), sector in 0:ring.N-1
        rotation = api.rotation_z(2pi * sector / ring.N)
        R = kron(sparse(I, counts[i], counts[i]), sparse(rotation))
        kg = sort_sparse_rows!(sort_sparse_rows!(R * ring.K) * R')
        mg = sort_sparse_rows!(sort_sparse_rows!(R * ring.M) * R')
        raw = [raw_node(i, sector, node) for node in 1:counts[i]]
        dofs = nodal_dofs(numbering[raw], 3)
        rows, cols, vals = findnz(kg)
        append!(Ik, dofs[rows]); append!(Jk, dofs[cols]); append!(Vk, vals)
        rows, cols, vals = findnz(mg)
        append!(Im, dofs[rows]); append!(Jm, dofs[cols]); append!(Vm, vals)
        display_nodes[raw, :] .= ring.sub.nodes * rotation'
        display_nodes[raw, 3] .+= shifts[i]
        push!(all_elements, ring.sub.elements .+ first(raw) .- 1)
    end
    K, M = sparse(Ik, Jk, Vk, ndof, ndof), sparse(Im, Jm, Vm, ndof, ndof)
    dropzeros!(K); dropzeros!(M)
    force = zeros(ComplexF64, ndof)
    for event in events
        node = numbering[raw_node(event.ring, event.sector, ports[event.ring][event.q])]
        force[3node-2:3node] .+= event.force
    end
    recovery_dofs = nodal_dofs(numbering, 3)
    # Noncoincident ports constrain translations, not a welded geometric body.
    # Build admissible rigid motions from the three ring motions and the actual
    # node unions, rather than assuming six motions of the displayed geometry.
    ring_rigid = zeros(3length(numbering), 18)
    for i in 1:3
        raw = offsets[i]+1:offsets[i+1]
        ring_rigid[nodal_dofs(raw, 3), 6i-5:6i] .= rigid_motions(display_nodes[raw, :], 3)
    end
    representatives = zeros(Int, length(identifiers))
    rigid_rows = zeros(ndof, 18)
    compatibility = Matrix{Float64}[]
    for raw in eachindex(numbering)
        node = numbering[raw]
        rows = 3raw-2:3raw
        if representatives[node] == 0
            representatives[node] = raw
            rigid_rows[3node-2:3node, :] .= ring_rigid[rows, :]
        else
            other = representatives[node]
            push!(compatibility, ring_rigid[rows, :] - ring_rigid[3other-2:3other, :])
        end
    end
    rigid_basis = rigid_rows * nullspace(reduce(vcat, compatibility); atol=1e-9)
    directions = zeros(ndof, 3)
    for d in 1:3
        directions[d:3:end, d] .= 1
    end
    @printf("[fig15 fields] %d independent DOF | sector nodes %s | 36 + 12 ties\n",
            ndof, join(counts, "+"))
    @printf("[fig15 fields] %d admissible rigid motions | stiffness residual %.3e\n",
            size(rigid_basis, 2), norm(K*rigid_basis)/(norm(K)*norm(rigid_basis)))
    return (K = K, M = M, force = force, directions = directions, eta = api.MAT_BENCH.eta,
            nodes = display_nodes, elements = reduce(vcat, all_elements),
            kind = :tet, stride = 3, recover = q -> q[recovery_dofs, :],
            rings = rings, cfg = cfg, rigid_basis = rigid_basis)
end

function main_physical_fe(; stress_frequency_hz = nothing, mesh_h = nothing, modal_options = (;),
              p60_geometry = ExistingCase.p60_fig5_parameters(),
              output = joinpath(@__DIR__, "figure", "fig15", "fields"))
    BLAS.set_num_threads(4)
    model = build_model(; mesh_h, p60_geometry)
    mat = ExistingCase.MAT_BENCH
    result = export_analysis(model; output, label = "P36 + P36 + P60 (physical FE)",
        stress_frequency_hz, modal_options,
        stress_recovery = u -> tet_stresses(model.nodes, model.elements, u; E = mat.E, nu = mat.nu))
    open(joinpath(output, "analysis.txt"), "a") do io
        println(io, "P60 geometry (explicit, current Fig.5 constructor): ", p60_geometry)
        println(io, "Couplings: 36 translational ties P36/P36, 12 translational ties P36/P60.")
    end
    return result
end

include("bladed_disk_fig15_cyclic_fields.jl")
include("bladed_disk_fig15_field_views.jl")

end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && BladedDiskFig15Fields.main()
