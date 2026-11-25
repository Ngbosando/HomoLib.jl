# Complete aircraft FRF comparison with CB and GBMS reduced WFE cells.
#
# Output: PNG only.

using LinearAlgebra
using SparseArrays
using Printf
using CairoMakie

include(joinpath(@__DIR__, "fuselage_cell.jl"))
using PeriodicStructures
using PeriodicStructures: cms_reduce_cell, gbms_reduce_cell, periodic_dsm

# =============================================================================
# 1. BENCHMARK PARAMETERS AND RUN SETTINGS
# =============================================================================

const E = 70e9
const NU = 0.3
const RHO = 2700.0
const ETA = 0.01
const RADIUS = 2.0
const PITCH = 0.4
const H_FRAME = 0.035
const CONDTOL = 1e6

# =============================================================================
# 2. DOF AND INTERFACE MAPPING UTILITIES
# =============================================================================

function vd6(nodes)
    out = Vector{Int}(undef, 6 * length(nodes))
    k = 1
    for n in nodes
        base = 6 * (n - 1)
        for d in 1:6
            out[k] = base + d
            k += 1
        end
    end
    return out
end

yz_key(nodes, n) = (round(Int, nodes[n, 2] * 1e5), round(Int, nodes[n, 3] * 1e5))

function order_like_cell(cell_node_order, target_nodes, cell_nodes, target_all_nodes)
    by_yz = Dict(yz_key(target_all_nodes, n) => n for n in target_nodes)
    return [by_yz[yz_key(cell_nodes, n)] for n in cell_node_order]
end

# =============================================================================
# 3. WFE CELL CONSTRUCTION AND DAMPING
# =============================================================================

function build_wfe_cell()
    c = build_fuselage_cell(; E = E, ν = NU, ρ = RHO)
    cn = c.nodes

    front_by_yz = Dict(yz_key(cn, n) => n for n in c.ind_FRONT)
    back_nodes = collect(c.ind_BACK)
    front_nodes = [front_by_yz[yz_key(cn, n)] for n in back_nodes]

    dL = vd6(back_nodes)
    dR = vd6(front_nodes)
    dI = vd6(c.ind_I)

    nL = length(dL)
    nI = length(dI)
    perm = vcat(dL, dR, dI)

    Kp = sparse(Matrix(c.K)[perm, perm])
    Mp = sparse(Matrix(c.M)[perm, perm])

    master = collect(1:(2 * nL))
    internal = collect((2 * nL + 1):(2 * nL + nI))

    KMM = Kp[master, master]
    MMM = Mp[master, master]
    KMI = Kp[master, internal]
    KIM = Kp[internal, master]
    KII = Kp[internal, internal]
    MMI = Mp[master, internal]
    MIM = Mp[internal, master]
    MII = Mp[internal, internal]

    cell = (
        K = Kp,
        M = Mp,
        dofL = collect(1:nL),
        dofR = collect((nL + 1):(2 * nL)),
        dofI = internal,
        master = master,
        KMM = KMM,
        MMM = MMM,
        KMI = KMI,
        KIM = KIM,
        KII = KII,
        MMI = MMI,
        MIM = MIM,
        MII = MII,
        KII_factor = factorize(KII),
        params = merge(c.params, (L = PITCH,)),
    )

    return cell, back_nodes, front_nodes, cn
end

function damped_cell(cell)
    KII_d = (1 + im * ETA) .* ComplexF64.(cell.KII)
    return merge(cell, (
        K = (1 + im * ETA) .* ComplexF64.(cell.K),
        M = ComplexF64.(cell.M),
        KMM = (1 + im * ETA) .* ComplexF64.(cell.KMM),
        MMM = ComplexF64.(cell.MMM),
        KMI = (1 + im * ETA) .* ComplexF64.(cell.KMI),
        KIM = (1 + im * ETA) .* ComplexF64.(cell.KIM),
        KII = KII_d,
        MMI = ComplexF64.(cell.MMI),
        MIM = ComplexF64.(cell.MIM),
        MII = ComplexF64.(cell.MII),
        KII_factor = isempty(cell.dofI) ? nothing : factorize(KII_d),
    ))
end

# =============================================================================
# 4. REDUCED INTERFACE ALGEBRA
# =============================================================================

function local_dof_index(ring_nodes, node, dof)
    i = findfirst(==(node), ring_nodes)
    i === nothing && error("node $node absent de l'anneau")
    return 6 * (i - 1) + dof
end

function embed_matrix(Dlocal, local_dofs, target_dofs)
    pos = Dict(d => i for (i, d) in enumerate(target_dofs))
    D = zeros(ComplexF64, length(target_dofs), length(target_dofs))
    for a in eachindex(local_dofs), b in eachindex(local_dofs)
        D[pos[local_dofs[a]], pos[local_dofs[b]]] += Dlocal[a, b]
    end
    return D
end

function two_ring_basis(Psi)
    n, m = size(Psi)
    T = zeros(ComplexF64, 2n, 2m)
    T[1:n, 1:m] .= Psi
    T[(n + 1):(2n), (m + 1):(2m)] .= Psi
    return T
end

function add_block!(D, block, ranges)
    ids = reduce(vcat, [collect(r) for r in ranges])
    for a in eachindex(ids), b in eachindex(ids)
        D[ids[a], ids[b]] += block[a, b]
    end
    return D
end

# =============================================================================
# 5. FE JUNCTIONS AND COMPLETE AIRCRAFT CONTEXT
# =============================================================================

function junction_KM(nodes, elements, xlo, xhi, nose)
    rad(n) = sqrt(nodes[n, 2]^2 + nodes[n, 3]^2)
    cent = [sum(nodes[elements[e, :], 1]) / 4 for e in axes(elements, 1)]
    rows = [e for e in axes(elements, 1) if xlo - 1e-6 <= cent[e] <= xhi + 1e-6]
    subel = elements[rows, :]
    used = sort(unique(vec(subel)))
    g2l = Dict(g => i for (i, g) in enumerate(used))
    lel = [g2l[subel[i, j]] for i in axes(subel, 1), j in axes(subel, 2)]

    function thickness(e)
        nose && return 0.001
        en = subel[e, :]
        rs = [rad(n) for n in en]
        maximum(rs) - minimum(rs) > 0.02 || return 0.001
        sk = en[[abs(r - RADIUS) < H_FRAME / 2 for r in rs]]
        isempty(sk) && return 0.001
        return (maximum(nodes[sk, 1]) - minimum(nodes[sk, 1])) > 1e-6 ? 0.002 : 0.005
    end

    K, M = assemble_shell(lel, nodes[used, :],
                          [thickness(e) for e in 1:size(subel, 1)], E, NU, RHO)
    return K, M, g2l
end

function jschur(K, M, g2l, interface_nodes, omega)
    retained = vd6([g2l[g] for g in interface_nodes])
    D = (1 + im * ETA) .* ComplexF64.(K) .- omega^2 .* ComplexF64.(M)
    internal = setdiff(1:size(D, 1), retained)
    return Matrix(D[retained, retained]) -
           Matrix(D[retained, internal]) * (lu(D[internal, internal]) \ Matrix(D[internal, retained]))
end

function build_aircraft_context(back_nodes, cell_nodes)
    fr = article_aircraft_fuselage_gmsh(""; radius = RADIUS, pitch = PITCH,
        head_length = 4.0, p1_substructures = 30, p4_substructures = 4,
        p2_substructures = 10, circumferential_divisions = 32, doors = true,
        write_mesh = false, show_gui = false)

    nodes = fr.nodes
    elements = fr.elements
    pg = fr.physical_nodes
    rad(n) = sqrt(nodes[n, 2]^2 + nodes[n, 3]^2)

    Ia = pg["INTERFACE_P3_P1"]
    Ib = pg["INTERFACE_P1_P4"]
    Ic = pg["INTERFACE_P4_P2"]
    Id = pg["LOADED_RIGHT_END"]

    ring(x) = [n for n in 1:size(nodes, 1)
               if abs(nodes[n, 1] - x) < 1e-6 &&
                  (abs(rad(n) - RADIUS) < H_FRAME / 2 || abs(rad(n) - (RADIUS - H_FRAME)) < H_FRAME / 2)]

    IaN = order_like_cell(back_nodes, Ia, cell_nodes, nodes)
    IbN = order_like_cell(back_nodes, Ib, cell_nodes, nodes)
    IcN = order_like_cell(back_nodes, Ic, cell_nodes, nodes)
    IdN = order_like_cell(back_nodes, Id, cell_nodes, nodes)
    Ie = ring(19.2)
    IeN = order_like_cell(back_nodes, Ie, cell_nodes, nodes)

    KP3, MP3, g2l3 = junction_KM(nodes, elements, 0.0, 4.0, true)
    KP4, MP4, g2l4 = junction_KM(nodes, elements, 16.0, 17.6, false)

    IaSkin = [n for n in IaN if abs(rad(n) - RADIUS) < H_FRAME / 2]

    function skin_top(group)
        candidates = [n for n in group if abs(rad(n) - RADIUS) < H_FRAME / 2]
        return candidates[argmax(nodes[candidates, 2])]
    end

    topE = skin_top(Ie)
    topD = skin_top(Id)

    return (
        nodes = nodes,
        elements = elements,
        Ia = Ia,
        Ib = Ib,
        Ic = Ic,
        Id = Id,
        Ie = Ie,
        IaN = IaN,
        IbN = IbN,
        IcN = IcN,
        IdN = IdN,
        IeN = IeN,
        IaSkin = IaSkin,
        KP3 = KP3,
        MP3 = MP3,
        g2l3 = g2l3,
        KP4 = KP4,
        MP4 = MP4,
        g2l4 = g2l4,
        topE = topE,
        topD = topD,
    )
end

# =============================================================================
# 6. PHYSICAL-INTERFACE CB FRF
# =============================================================================

function physical_cb_frf(freqs, cell_cb, ctx)
    rings = (ctx.IaN, ctx.IbN, ctx.IcN, ctx.IeN, ctx.IdN)
    freeD = reduce(vcat, vd6.(rings))
    pos = Dict(d => i for (i, d) in enumerate(freeD))
    force = zeros(ComplexF64, length(freeD))
    force[pos[6 * (ctx.topE - 1) + 2]] = 1.0
    force[pos[6 * (ctx.topD - 1) + 2]] = -1.0
    iE = pos[6 * (ctx.topE - 1) + 2]
    iD = pos[6 * (ctx.topD - 1) + 2]

    Rshell = Diagonal(repeat(ComplexF64[-1, 1, 1, 1, -1, -1], length(ctx.IaN)))
    vp = Vector{Float64}(undef, length(freqs))
    vb = Vector{Float64}(undef, length(freqs))

    for (i, f) in enumerate(freqs)
        omega = 2pi * f
        Dff = zeros(ComplexF64, length(freeD), length(freeD))

        add_phys!(D, gd) = add_block!(Dff, D, (map(d -> pos[d], gd),))

        add_phys!(periodic_dsm(cell_cb, omega, 30; symmetry = Rshell, cond_tol = CONDTOL),
                  vcat(vd6(ctx.IaN), vd6(ctx.IbN)))
        add_phys!(periodic_dsm(cell_cb, omega, 4; symmetry = Rshell, cond_tol = CONDTOL),
                  vcat(vd6(ctx.IcN), vd6(ctx.IeN)))
        add_phys!(periodic_dsm(cell_cb, omega, 6; symmetry = Rshell, cond_tol = CONDTOL),
                  vcat(vd6(ctx.IeN), vd6(ctx.IdN)))
        add_phys!(jschur(ctx.KP3, ctx.MP3, ctx.g2l3, ctx.IaSkin, omega),
                  vd6(ctx.IaSkin))
        add_phys!(jschur(ctx.KP4, ctx.MP4, ctx.g2l4, vcat(ctx.Ib, ctx.Ic), omega),
                  vd6(vcat(ctx.Ib, ctx.Ic)))

        q = lu!(Dff) \ force
        vp[i] = 20 * log10(omega * abs(q[iE]))
        vb[i] = 20 * log10(omega * abs(q[iD]))
        @printf("[CB]   f=%7.2f Hz  uy19.2=%8.3f dB  uy21.6=%8.3f dB\n", f, vp[i], vb[i])
        flush(stdout)
    end

    return vp, vb
end

# =============================================================================
# 7. GBMS PROJECTION AND FRF
# =============================================================================

function reduced_force(Psi, ring_nodes, node, dof, value)
    f = zeros(ComplexF64, length(ring_nodes) * 6)
    f[local_dof_index(ring_nodes, node, dof)] = value
    return Psi' * f
end

function observed_component(Psi, ring_nodes, qred, node, dof)
    row = local_dof_index(ring_nodes, node, dof)
    return sum(Psi[row, j] * qred[j] for j in axes(Psi, 2))
end

function project_one_ring(Dlocal, local_nodes, ring_nodes, Psi)
    full = embed_matrix(Dlocal, vd6(local_nodes), vd6(ring_nodes))
    return Psi' * full * Psi
end

function project_two_rings(Dlocal, local_nodes, ring_a, ring_b, Psi)
    full = embed_matrix(Dlocal, vd6(local_nodes), vcat(vd6(ring_a), vd6(ring_b)))
    T = two_ring_basis(Psi)
    return T' * full * T
end

function gbms_frf(freqs, cell_gbms, Psi, ctx)
    m = length(cell_gbms.dofL)
    ranges = (
        Ia = 1:m,
        Ib = (m + 1):(2m),
        Ic = (2m + 1):(3m),
        Ie = (3m + 1):(4m),
        Id = (4m + 1):(5m),
    )

    force = zeros(ComplexF64, 5m)
    force[collect(ranges.Ie)] .+= reduced_force(Psi, ctx.IeN, ctx.topE, 2, 1.0)
    force[collect(ranges.Id)] .+= reduced_force(Psi, ctx.IdN, ctx.topD, 2, -1.0)

    vp = Vector{Float64}(undef, length(freqs))
    vb = Vector{Float64}(undef, length(freqs))

    for (i, f) in enumerate(freqs)
        omega = 2pi * f
        Dff = zeros(ComplexF64, 5m, 5m)

        add_block!(Dff, periodic_dsm(cell_gbms, omega, 30; symmetry = nothing, cond_tol = CONDTOL),
                   (ranges.Ia, ranges.Ib))
        add_block!(Dff, periodic_dsm(cell_gbms, omega, 4; symmetry = nothing, cond_tol = CONDTOL),
                   (ranges.Ic, ranges.Ie))
        add_block!(Dff, periodic_dsm(cell_gbms, omega, 6; symmetry = nothing, cond_tol = CONDTOL),
                   (ranges.Ie, ranges.Id))

        J3 = jschur(ctx.KP3, ctx.MP3, ctx.g2l3, ctx.IaSkin, omega)
        add_block!(Dff, project_one_ring(J3, ctx.IaSkin, ctx.IaN, Psi), (ranges.Ia,))

        J4 = jschur(ctx.KP4, ctx.MP4, ctx.g2l4, vcat(ctx.Ib, ctx.Ic), omega)
        add_block!(Dff, project_two_rings(J4, vcat(ctx.Ib, ctx.Ic), ctx.IbN, ctx.IcN, Psi),
                   (ranges.Ib, ranges.Ic))

        q = lu!(Dff) \ force
        qE = observed_component(Psi, ctx.IeN, q[collect(ranges.Ie)], ctx.topE, 2)
        qD = observed_component(Psi, ctx.IdN, q[collect(ranges.Id)], ctx.topD, 2)
        vp[i] = 20 * log10(omega * abs(qE))
        vb[i] = 20 * log10(omega * abs(qD))
        @printf("[GBMS] f=%7.2f Hz  uy19.2=%8.3f dB  uy21.6=%8.3f dB\n", f, vp[i], vb[i])
        flush(stdout)
    end

    return vp, vb
end

# =============================================================================
# 8. PNG EXPORT
# =============================================================================

function save_frf_png(path, freqs, cb19, cb21, gb19, gb21)
    fig = Figure(size = (1050, 720), fontsize = 15)
    ax1 = Axis(fig[1, 1]; xlabel = "Frequency [Hz]", ylabel = "Velocity y [dB]",
               title = "FRF uy at x=19.2 m")
    lines!(ax1, freqs, cb19; color = :dodgerblue4, linewidth = 2.0, label = "CB")
    scatter!(ax1, freqs, cb19; color = :dodgerblue4, markersize = 7)
    lines!(ax1, freqs, gb19; color = :orangered3, linewidth = 2.0, label = "GBMS")
    scatter!(ax1, freqs, gb19; color = :orangered3, markersize = 7)
    axislegend(ax1; position = :rb)

    ax2 = Axis(fig[2, 1]; xlabel = "Frequency [Hz]", ylabel = "Velocity y [dB]",
               title = "FRF uy at x=21.6 m")
    lines!(ax2, freqs, cb21; color = :dodgerblue4, linewidth = 2.0, label = "CB")
    scatter!(ax2, freqs, cb21; color = :dodgerblue4, markersize = 7)
    lines!(ax2, freqs, gb21; color = :orangered3, linewidth = 2.0, label = "GBMS")
    scatter!(ax2, freqs, gb21; color = :orangered3, markersize = 7)
    axislegend(ax2; position = :rb)

    xmin = minimum(freqs)
    xmax = maximum(freqs)
    if xmin == xmax
        xmin -= 1.0
        xmax += 1.0
    end
    xlims!(ax1, xmin, xmax)
    xlims!(ax2, xmin, xmax)
    save(path, fig)
end

# =============================================================================
# 9. BENCHMARK ORCHESTRATION
# =============================================================================

function main(; freqs::AbstractVector{<:Real} = collect(20.0:20.0:200.0),
                nfixed_req::Int = 80,
                fmax_gbms::Float64 = 200.0,
                nbar::Float64 = 1.5,
                mac::Float64 = 0.6,
                initial_lcc_modes::Union{Nothing,Int} = nothing,
                max_lcc_modes::Union{Nothing,Int} = nothing,
                verbose::Bool = false)
    isempty(freqs) && error("freqs ne peut pas etre vide")

    @printf("[frf] %d frequences: %.2f -> %.2f Hz\n", length(freqs), minimum(freqs), maximum(freqs))
    flush(stdout)

    cell0, back_nodes, _, cell_nodes = build_wfe_cell()
    ctx = build_aircraft_context(back_nodes, cell_nodes)
    nfixed = min(nfixed_req, length(cell0.dofI))

    @printf("[frf] cellule WFE: nL=%d boundary=%d internal=%d | nfixed=%d\n",
            length(cell0.dofL), length(cell0.master), length(cell0.dofI), nfixed)
    flush(stdout)

    cb = cms_reduce_cell(cell0; nfixed = nfixed, solver = :auto,
                         iterative_solver = :arnoldi, storage = :sparse,
                         verbose = verbose)

    gbms = gbms_reduce_cell(cell0; cb = cb, nfixed = nfixed, fmax = fmax_gbms,
                            n_bar = nbar, mac_threshold = mac,
                            initial_lcc_modes = initial_lcc_modes,
                            max_lcc_modes = max_lcc_modes,
                            verbose = verbose)

    @printf("[frf] CB:   nL=%d boundary=%d internal=%d\n",
            length(cb.cell.dofL), length(cb.cell.master), length(cb.cell.dofI))
    @printf("[frf] GBMS: nL=%d boundary=%d internal=%d\n",
            length(gbms.cell.dofL), length(gbms.cell.master), length(gbms.cell.dofI))
    flush(stdout)

    cb19, cb21 = physical_cb_frf(freqs, damped_cell(cb.cell), ctx)
    gb19, gb21 = gbms_frf(freqs, damped_cell(gbms.cell), gbms.lcc.Psi_LR, ctx)

    figdir = joinpath(@__DIR__, "figure", "fig12")
    mkpath(figdir)
    pngpath = joinpath(figdir, "fuselage_cb_gbms_frf.png")
    save_frf_png(pngpath, freqs, cb19, cb21, gb19, gb21)
    println("[frf] PNG -> ", pngpath)
end

main()
