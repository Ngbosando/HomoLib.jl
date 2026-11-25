# Reproduction of Gavilán Rojas, Zhang & Droz (JSV 2024) Fig. 6(i):
# hollow-tube heat-exchanger dispersion via the Alvaro (η = μ(φ=π/2))
# linearisation solved with ArnoldiMethod.jl, coloured by the eigenvector
# error ε (eq. 21). Only the Alvaro linearisation is used here (not Zhong /
# Huang). The §3.3 eigenvector recovery lives in wfem_alvaro.jl.

using LinearAlgebra
using SparseArrays
using Printf
using CairoMakie
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF

using PeriodicStructures
include(joinpath(@__DIR__, "..", "..", "mesh", "heat_exchanger_tube_mesh.jl"))

# =============================================================================
# 1. HEAT-EXCHANGER FE CELL
# =============================================================================

he_vdofs(nodes) = vcat((collect(3 * (Int(n) - 1) + 1 : 3 * (Int(n) - 1) + 3)
                         for n in nodes)...)

"""
    build_heat_cell(elements, nodes, ind_BACK, ind_FRONT, ind_I; kwargs...)

Assemble the WFEM unit-cell of the heat exchanger. Hysteretic damping (loss
factor η) is applied as a complex stiffness K(1+iη); the mass stays real. The
cell is partitioned into master (L=BACK, R=FRONT) and interior (I) blocks.
"""
function build_heat_cell(elements, nodes, ind_BACK, ind_FRONT, ind_I;
                         E::Real = 69.0e9, nu::Real = 0.35, rho::Real = 2700.0,
                         eta::Real = 0.001, L::Real = 5.0e-3,
                         element_type::Symbol = :Tet10, int_order::Integer = 2)
    length(ind_BACK) == length(ind_FRONT) ||
        error("BACK/FRONT counts differ: $(length(ind_BACK)) vs $(length(ind_FRONT)).")

    mat = ElasticMaterial(3; E = E, ν = nu, ρ = rho)
    geom = precompute_geometric_data(element_type, Int(int_order), 3, elements, nodes, mat)
    asm = assemble_KMF(elements, nodes, mat, 3, geom; compute_mass = :consistent)
    # Keep K REAL here. Hysteretic damping K(1+iη) is a global scalar multiplier,
    # so it is applied AFTER the (real) CMS reduction — see apply_hysteretic_damping
    # — which is mathematically identical (the fixed-interface modes are the same
    # for K and (1+iη)K) and keeps the CB factorisation/Cholesky real.
    K = asm.K
    M = asm.M

    dofL = he_vdofs(ind_BACK)
    dofR = he_vdofs(ind_FRONT)
    dofI = he_vdofs(ind_I)
    nL, nR, nI = length(dofL), length(dofR), length(dofI)
    nL == nR || error("WFEM needs matching BACK/FRONT dofs ($nL vs $nR).")

    perm = vcat(dofL, dofR, dofI)
    K = K[perm, perm]
    M = M[perm, perm]

    L_idx = collect(1:nL)
    R_idx = collect(nL + 1 : nL + nR)
    I_idx = collect(nL + nR + 1 : nL + nR + nI)
    master = vcat(L_idx, R_idx)

    cs = sqrt(E / (2 * rho * (1 + nu)))
    return (
        dofL = L_idx, dofR = R_idx, dofI = I_idx, master = master,
        KMM = K[master, master], MMM = M[master, master],
        KMI = K[master, I_idx],  MMI = M[master, I_idx],
        KIM = K[I_idx, master],  MIM = M[I_idx, master],
        KII = K[I_idx, I_idx],   MII = M[I_idx, I_idx],
        KII_factor = nothing,
        params = (L = Float64(L), a = Float64(L), cs = cs, E = Float64(E),
                  nu = Float64(nu), rho = Float64(rho), eta = Float64(eta)),
        n_interface = nL,
    )
end

# =============================================================================
# 2. HYSTERETIC DAMPING
# =============================================================================

"""
    apply_hysteretic_damping(cell, eta) -> cell

Return a copy of `cell` with complex hysteretic stiffness K(1+iη) on every K
block (mass untouched). Applied AFTER the real CMS reduction; since (1+iη) is a
global scalar this commutes with the Craig-Bampton projection, so the result is
identical to damping the full model first — but the reduction stayed real.
"""
function apply_hysteretic_damping(cell, eta::Real)
    s = ComplexF64(1, eta)
    # Single fused broadcast per block: `s .* K` promotes to ComplexF64 directly
    # (the former `s .* ComplexF64.(K)` made TWO n_b² copies — 2.8 GB transient
    # at the fine-mesh boundary size).
    return merge(cell, (
        KMM = s .* cell.KMM, KMI = s .* cell.KMI,
        KIM = s .* cell.KIM, KII = s .* cell.KII,
        KII_factor = nothing,
    ))
end

# =============================================================================
# 3. ALVARO DISPERSION DRIVER
# =============================================================================

"""
    run_heat_alvaro_dispersion(; kwargs...)

Sweep [fmin, fmax] solving the Alvaro/η linearisation with ArnoldiMethod at each
frequency; collect (f, cp=ω/Re(k), ε) per Bloch mode. Returns the samples and
the wall-clock eigensolve time. Reproduces JSV-2024 Fig. 6(i).
"""
function run_heat_alvaro_dispersion(; mesh_h::Real = 1.6e-3,
                                    mesh_h_max::Real = 0.0,
                                    cell_length::Real = 5.0e-3,
                                    tube_inner_radius::Real = 3.0e-3,
                                    tube_outer_radius::Real = 4.0e-3,
                                    E::Real = 69.0e9, nu::Real = 0.35,
                                    rho::Real = 2700.0, eta::Real = 0.001,
                                    fmin::Real = 1.0e-3, fmax::Real = 1.0e4,
                                    element_type::Symbol = :Tet10,
                                    element_order::Int = 2, int_order::Int = 2,
                                    n_z_elems::Int = 0,
                                    nfreq::Int = 200, nev::Int = 40,
                                    partial_solver::Symbol = :arnoldi,
                                    condensation::Symbol = :exact,
                                    reduction::Symbol = :gbms, nfixed::Int = 120,
                                    n_bar::Real = 2.5, mac_threshold::Real = 0.6,
                                    initial_lcc_modes::Int = 400,
                                    tol::Real = 1.0e-9, restarts::Int = 200,
                                    cp_max::Real = 6.0e3, eps_max::Real = 1.0e-8,
                                    attn_max::Real = 10.0,
                                    verbose::Bool = true)
    # The INTERIOR (and, with GBMS, the boundary) is not the validation target —
    # we validate the Bloch dispersion via the Alvaro/η linearisation + recovery.
    # So the cell is reduced ONCE (Santos/Sales/Ouisse GBMS = Craig-Bampton on the
    # interior + L-CC on the boundary, or plain CMS) before the frequency loop. A
    # FINE mesh (to resolve the hollow tube wall modes, low ε) then stays
    # tractable: GBMS shrinks the interface too, so the per-frequency eigensolve
    # is small and fast. Damping K(1+iη) is applied AFTER the real reduction.
    verbose && println("[heat] meshing $(element_type) (mesh_h=$(mesh_h*1e3) mm, d=$(cell_length*1e3) mm, n_z=$(n_z_elems))...")
    elements, nodes, ind_BACK, ind_FRONT, ind_I =
        generate_heat_exchanger_tube_mesh("", element_type, element_order;
            mesh_h = mesh_h, mesh_h_max = mesh_h_max, n_z_elems = n_z_elems,
            cell_length = cell_length, tube_inner_radius = tube_inner_radius,
            tube_outer_radius = tube_outer_radius)

    verbose && @printf("[heat] nodes=%d elements=%d interface(BACK)=%d interior nodes=%d\n",
                       size(nodes, 1), size(elements, 1),
                       length(ind_BACK), length(ind_I))

    cell = build_heat_cell(elements, nodes, ind_BACK, ind_FRONT, ind_I;
                           E = E, nu = nu, rho = rho, eta = eta,
                           L = cell_length, element_type = element_type, int_order = int_order)
    verbose && @printf("[heat] full cell: interface n=%d (paper: 1314), interior dofs=%d\n",
                       cell.n_interface, length(cell.dofI))

    if reduction === :gbms && !isempty(cell.dofI)
        verbose && println("[heat] GBMS reduction (CB interior nfixed=$nfixed + L-CC boundary, fmax=$(fmax) Hz) ...")
        tred = time()
        red = PeriodicStructures.gbms_reduce_cell(cell; nfixed = nfixed, fmax = Float64(fmax),
            n_bar = n_bar, mac_threshold = mac_threshold,
            initial_lcc_modes = initial_lcc_modes, cb_mode = :matrix_free,
            verbose = verbose)
        cell = red.cell
        verbose && @printf("[heat] GBMS: interface -> %d (L-CC %d/side), interior -> %d modal (%.1fs)\n",
                           length(cell.dofL) * 2, length(cell.dofL),
                           length(cell.dofI), time() - tred)
    elseif reduction === :cms && !isempty(cell.dofI)
        verbose && println("[heat] CMS reduction of the interior (nfixed=$nfixed) ...")
        tred = time()
        red = PeriodicStructures.cms_reduce_cell(cell; nfixed = nfixed, storage = :dense)
        cell = red.cell
        verbose && @printf("[heat] CMS: interior -> %d modal dofs (%.1fs)\n",
                           length(cell.dofI), time() - tred)
    end
    # Hysteretic damping on the (reduced) real stiffness — global scalar (1+iη).
    cell = apply_hysteretic_damping(cell, eta)

    # After reduction the interior is tiny ⇒ dense :exact condensation is cheapest.
    # With no reduction the interior is large ⇒ must stay sparse (:exact_sparse).
    cond = (reduction === :none && condensation === :exact) ? :exact_sparse : condensation

    freqs = collect(range(Float64(fmin), Float64(fmax); length = nfreq))
    F = Float64[]; CP = Float64[]; EPS = Float64[]

    # Probe the first-frequency boundary blocks to decide storage. After a
    # reduction/condensation they are DENSE ⇒ allocate the reusable EigenArrays
    # (2nL×2nL) ONCE to keep the eigensolve out of the GC. For an UNREDUCED prism
    # cell (no interior, no condensation) the blocks stay SPARSE ⇒ alvaro uses its
    # sparse branch and the arrays are unused; dense EigenArrays would be (2nL)²
    # (≈22 GB at nL≈18600) and OOM, so keep it `nothing`.
    verbose && println("[heat] warmup (JIT compile) ...")
    local arrays
    let ω0 = 2π * freqs[1]
        b = PeriodicStructures.boundary_D_blocks_sparse(cell, ω0; condensation = cond)
        arrays = (b[1] isa SparseMatrixCSC) ? nothing : PeriodicStructures.EigenArrays(length(cell.dofL))
        PeriodicStructures.alvaro_modes_from_blocks(cell, ω0, b...; nev = nev, phi = π / 2,
            partial_solver = partial_solver, tol = tol, restarts = restarts, arrays = arrays)
    end

    verbose && println("[heat] Alvaro/η + $(partial_solver) sweep over $nfreq freqs ...")
    # Time the dynamic condensation and the eigensolver+recovery SEPARATELY.
    # Gavilán Rojas 2024 Fig. 6 reports ONLY "the partial eigensolver altogether
    # with the eigenvector recovery part" — i.e. t_eig below, NOT the condensation
    # (which builds D_BB and is common to all linearisations / solvers).
    t_cond = 0.0; t_eig = 0.0
    t0 = time()
    for (i, f) in enumerate(freqs)
        ω = 2π * f
        tc = time()
        DLL, DLR, DRL, DRR = PeriodicStructures.boundary_D_blocks_sparse(cell, ω; condensation = cond)
        t_cond += time() - tc
        te = time()
        modes = PeriodicStructures.alvaro_modes_from_blocks(cell, ω, DLL, DLR, DRL, DRR;
            nev = nev, phi = π / 2, partial_solver = partial_solver,
            tol = tol, restarts = restarts, arrays = arrays)
        t_eig += time() - te
        for m in modes
            # Keep only PROPAGATIVE physical Bloch modes, as in Gavilán Rojas 2024:
            #  • eps_err ≤ eps_max : eigenvector-recovery accuracy (eq. 21).
            #  • Re(k) > 0         : positive-going.
            #  • 0 < cp ≤ cp_max   : phase velocity in range.
            #  • |Im(k)| ≤ attn_max: attenuation constant α (Np/m, d-independent) is
            #    small ⇒ propagative (|λ|≈1). This drops the EVANESCENT waves that
            #    "do not propagate beyond one or two unit cells" (α≈100+ Np/m) which
            #    must NOT appear on the dispersion curves.
            m.eps_err <= eps_max || continue      # ε: eigenvector-recovery error (eq.21)
            # α = |Im(k)| is the attenuation constant (Np/m, d-independent). Evanescent
            # waves (|λ|≠1) have α ≈ 50-200 Np/m here vs α ≲ 0.1 for the propagative
            # ones — a 3-decade gap. A low ε only certifies the eigenVECTOR; it does
            # NOT exclude a genuine evanescent eigenPAIR, so this α gate (the one the
            # comment below always described but the code was missing) is what keeps the
            # dispersion curves free of evanescent clutter.
            abs(imag(m.k)) <= attn_max || continue
            kr = real(m.k)
            kr > 1e-6 || continue                 # positive-going
            cp = ω / kr
            (0.0 < cp <= cp_max) || continue
            push!(F, f); push!(CP, cp); push!(EPS, m.eps_err)
        end
        verbose && (i % 20 == 0) && @printf("   f=%.0f Hz (%d/%d)  elapsed=%.0fs\n",
                                            f, i, nfreq, time() - t0)
    end
    elapsed = time() - t0
    @printf("[heat] DONE: %d points\n", length(F))
    @printf("[heat] eigensolver+recovery (paper Fig.6 metric) = %s (%.1fs, %.2fs/freq)\n",
            hms(t_eig), t_eig, t_eig / nfreq)
    @printf("[heat] dynamic condensation (NOT in paper timing)  = %s (%.1fs, %.2fs/freq)\n",
            hms(t_cond), t_cond, t_cond / nfreq)
    return (f = F, cp = CP, eps = EPS, elapsed = t_eig, t_cond = t_cond, cell = cell)
end

# =============================================================================
# 4. TIMING FORMAT AND DISPERSION PNG
# =============================================================================

hms(s) = (h = floor(Int, s / 3600); m = floor(Int, (s - 3600h) / 60);
           @sprintf("%02d:%02d:%02d", h, m, floor(Int, s - 3600h - 60m)))

function plot_heat_alvaro(res; savepath = joinpath(@__DIR__, "figure", "fig6",
                                                   "heat_exchanger_alvaro_fig6i.png"))
    fig = CairoMakie.Figure(size = (760, 520), fontsize = 14)
    ax = CairoMakie.Axis(fig[1, 1];
                         xlabel = "Frequency f [kHz]", ylabel = "Phase velocity cp [m/ms]",
                         title = @sprintf("Heat exchanger — Alvaro(η)+ArnoldiMethod  (%s)",
                                          hms(res.elapsed)))
    # Colour by the eigenvector error ε (eq. 21) on a LOG colour scale — matching
    # Gavilán Rojas 2024 Fig. 6: the colourbar shows ε itself (ticks 10⁻⁶…10⁻¹²),
    # NOT log10(ε). For the η + ArnoldiMethod case ε stays low, ~[1e-12, 1e-6].
    epsv = clamp.(res.eps, 1e-13, 1e-1)
    sc = CairoMakie.scatter!(ax, res.f ./ 1e3, res.cp ./ 1e3;
                             color = epsv, colormap = :turbo, markersize = 5,
                             colorscale = log10, colorrange = (1e-12, 1e-6))
    CairoMakie.Colorbar(fig[1, 2], sc; label = "eigenvector error ε")
    CairoMakie.xlims!(ax, 0, maximum(res.f) / 1e3)
    CairoMakie.ylims!(ax, 0, 6)
    CairoMakie.save(savepath, fig)
    println("saved figure: ", savepath)
    return fig
end
