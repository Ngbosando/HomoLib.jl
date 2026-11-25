# Fig. 6-style dispersion SCATTER (no branch connection) for the heat exchanger
# on the REAL geometry — tube R 3→4 mm, 5 U-fins t=0.2 mm h=4.6 mm, Tet10
# mesh_h=0.5 mm, d=1 mm — η linearisation + ArnoldiMethod, CMS-only interior
# reduction (no L-CC), "first 40 Bloch modes" per §3.3 (2r=80 μ-pairs requested,
# r=40 least-attenuated forward kept).
#
# VALIDATION GATE (runs BEFORE the sweep, aborts on failure):
#   G1. compression anchor — the L(0,1) mode must sit at cp = √(E/ρ) = 5055 m/s
#       (geometry-independent ⇒ catches element/material/units bugs) within 1%.
#   G2. its eigenvector error ε (eq. 21) must be ≤ 1e-6.
#   G3. symplectic pairing — the raw spectrum must contain reciprocal pairs:
#       for the kept λ, a partner with |λ·λ'−1| small must exist in the full set.
#
# Outputs: figure/fig6/heat_exchanger_fig6_scatter.png + .csv (f, cp, eps, Imk) so
# the plot can be regenerated WITHOUT recomputing the sweep.
#
using LinearAlgebra, CairoMakie, Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie
BLAS.set_num_threads(Sys.CPU_THREADS)
include(joinpath(@__DIR__, "heat_exchanger_alvaro.jl"))

# =============================================================================
# 1. FIGURE-6 PARAMETERS AND FILTERS
# =============================================================================

mesh_h = 0.5e-3
# Graded mesh: keep 0.5 mm on the 0.2 mm fins, let the bulk coarsen to hmax so
# the interface lands at the paper's n≈1314 (probe: hmax=1.6mm ⇒ n=1470;
# hmax=1.0/1.2 crash gmsh's high-order optimizer; 0 ⇒ uniform mesh_h).
mesh_h_max = 0.0
# Cell length d. cp(f) is d-independent (z-uniform guide) but ε(eq.21) is NOT:
# it is a relative force residual and ‖f‖ ∝ kd, so a short cell amplifies the
# same absolute noise by 1/kd. The paper uses d = 5 mm.
d = 1.0e-3
nfreq  = 200
nev    = 80       # 2r (§3.3, r = 40)
nfixed = 150
nkeep  = 40     # "first 40 Bloch modes"
cp_max = 6.0e3
# Start at ~0 Hz like the paper's [0,10] kHz axis (1e-6 Hz: the linear grid is
# unchanged except the first point; the lowest bins fill in as soon as k passes
# the k>1e-6 rad/m forward cut).
fmin = 1.0e-6
fmax = 1.0e4
# Mode filters (both are the paper's own tools):
#  • eps_max — eq. 21 residual: the η linearisation doubles the spectrum and the
#    spurious half is identified precisely by its large ε. No filter ⇒ noise dots.
#  • amax_db — attenuation cap (paper Fig. 4b greys out α ≥ 10 dB/m): drops the
#    evanescent modes that "do not propagate beyond one or two unit cells".
# NOTE: the paper does NOT hard-filter by ε (it colours by it; the spurious
# η-double is removed by the §3.3 min-ε root choice). ε(eq.21) legitimately
# rises to ~1e-6 as f→0 (even for compression), so eps_max is only a loose
# junk guard — 1e-7 was over-aggressive and emptied the low-frequency band.
eps_max = 1.0e-4
amax_np = 10.0 / 8.686   # dB/m → Np/m
arn_tol = 1.0e-10
E = 69.0e9; rho = 2700.0

# HEAT_SCALE: homothety of the WHOLE cross-section (tube + fins) AND the mesh
# sizes — cp(f) levels are scale-invariant, frequencies scale as 1/s, and the
# scaled mesh keeps the same n. The wide-band test ([0,30] kHz, s=1) showed the
# paper's structure stretched by ≈2.4 ⇒ s=2.4 should reproduce Fig. 6 on [0,10] kHz.
s = 1.0
# Fin-shape multipliers (tube untouched — its anchors are calibrated). The
# low-f torsion start c_T = c_t·√(Ip_tube/(Ip_tube+Ip_fins)) is set by the fin
# POLAR INERTIA (∝ t·((R+h)³−R³)); the fin conversion-cluster frequency scales
# as t/h². Two knobs ⇒ both targets (paper digitised torsion start 1.42 m/ms,
# cluster 2.5–3.5 kHz) can be hit together.
fh = 1.0   # fin_height ×
ft = 1.0   # fin thickness ×
nfins = 5          # number of U-fins
# `high_order_optimize=false` disables gmsh's high-order optimizer (which hard-aborts on slender
# fins); the GATE anchors validate the un-optimized mesh.
ho = 1

# =============================================================================
# 2. FINE TET10 CELL AND FE ASSEMBLY
# =============================================================================

elements, nodes, iB, iF, iI = generate_heat_exchanger_tube_mesh("", :Tet10, 2;
    mesh_h = mesh_h * s, mesh_h_max = mesh_h_max * s,
    t = 0.20e-3 * s * ft, fin_gap = 1.0e-3 * s, fin_coverage = 0.5,
    fin_height = 4.6e-3 * s * fh, n_u_fins = nfins, n_z_elems = 1, cell_length = d,
    tube_inner_radius = 3.0e-3 * s, tube_outer_radius = 4.0e-3 * s,
    ho_optimize = ho)

cell_full = build_heat_cell(elements, nodes, iB, iF, iI;
    L = d, element_type = :Tet10, int_order = 2)
@info "full cell" n = length(cell_full.dofL) interior = length(cell_full.dofI)

# =============================================================================
# 3. INTERIOR REDUCTION AND EIGENSOLVER WORKSPACE
# =============================================================================

# Interior handling. `nfixed > 0` enables one CMS (CB) reduction, but the
# modal truncation puts an ε floor ~1e-7 in the blocks. `nfixed = 0` keeps the
# paper's EXACT dynamic condensation (eq. 1) per frequency — no truncation,
# ε down to ~1e-12; affordable when the graded mesh keeps the interior small.
if nfixed > 0
    tred = @elapsed red = PeriodicStructures.cms_reduce_cell(cell_full;
        nfixed = nfixed, solver = :arnoldi, storage = :dense,
        exact_mass_projection = true, chunk_size = 512, verbose = true)
    cell = apply_hysteretic_damping(red.cell, 0.001)
    cond = :exact
    red = nothing
    @info "CMS-reduced cell" n = length(cell.dofL) interior = length(cell.dofI) t = round(tred; digits = 1)
else
    cell = apply_hysteretic_damping(cell_full, 0.001)
    cond = :exact_sparse
    @info "no reduction — exact dynamic condensation each frequency" interior = length(cell.dofI)
end
cell_full = nothing; GC.gc()

nL = length(cell.dofL)
DBBbuf = cond === :exact ? Matrix{ComplexF64}(undef, 2nL, 2nL) : nothing
arrays = PeriodicStructures.EigenArrays(nL; eta_only = true)

solve_at(ω) = PeriodicStructures.alvaro_modes_from_blocks(cell, ω,
    PeriodicStructures.boundary_D_blocks_sparse(cell, ω; condensation = cond, buf = DBBbuf)...;
    nev = nev, phi = π/2, partial_solver = :arnoldi, tol = arn_tol, arrays = arrays)

# =============================================================================
# 4. SINGLE-FREQUENCY VALIDATION GATE
# =============================================================================

let fgate = 4.0e3, ω = 2π * fgate
    raw = solve_at(ω)
    fwd = [(cp = ω / real(m.k), eps = m.eps_err, lam = ComplexF64(m.lambda))
           for m in raw if real(m.k) > 1e-6 && 0 < ω / real(m.k) <= cp_max]
    isempty(fwd) && (println("[GATE] FAIL: no forward mode at $(fgate) Hz"); exit(1))
    cl = sqrt(E / rho)                                  # 5055.25 m/s
    best = argmin([abs(m.cp - cl) for m in fwd])
    dev = abs(fwd[best].cp - cl) / cl
    @printf("[GATE] G1 compression: cp=%.1f m/s vs √(E/ρ)=%.1f (dev %.3f%%) — %s\n",
            fwd[best].cp, cl, 100dev, dev <= 0.01 ? "OK" : "FAIL")
    @printf("[GATE] G2 ε(compression) = %.2e — %s\n",
            fwd[best].eps, fwd[best].eps <= 1e-6 ? "OK" : "FAIL")
    lams = ComplexF64[m.lambda for m in raw]
    pair_res = [minimum(abs(λ * λ2 - 1) for λ2 in lams) for λ in (m.lam for m in fwd)]
    @printf("[GATE] G3 symplectic pairing: max min|λλ'−1| = %.2e — %s\n",
            maximum(pair_res), maximum(pair_res) <= 1e-4 ? "OK" : "FAIL")
    ok = dev <= 0.01 && fwd[best].eps <= 1e-6 && maximum(pair_res) <= 1e-4
    ok || (println("[GATE] ABORT — physics anchors violated, no sweep launched."); exit(1))
    println("[GATE] PASS — launching the sweep.")
end

# =============================================================================
# 5. DISPERSION SCATTER SWEEP
# =============================================================================

# HEAT_POLISH=1 (default): one inverse-iteration step on P(λ) per KEPT mode with
# ε above HEAT_POLISH_EPS — brings isolated branches to machine ε (~5e-12, the
# paper's level); one dense n×n LU per polished mode, timed SEPARATELY (the
# paper does not polish, so this never enters the Fig.6 benchmark metric).
polish = true
polish_eps = 1.0e-11
Pbuf = polish ? Matrix{ComplexF64}(undef, nL, nL) : nothing
freqs = collect(range(fmin, fmax; length = nfreq))
F = Float64[]; CP = Float64[]; EPS = Float64[]; KI = Float64[]
t_cond = 0.0; t_eig = 0.0; t_pol = 0.0
t0 = time()
for (i, f) in enumerate(freqs)
    ω = 2π * f
    tc = time()
    DLL, DLR, DRL, DRR = PeriodicStructures.boundary_D_blocks_sparse(cell, ω;
        condensation = cond, buf = DBBbuf)
    global t_cond += time() - tc
    te = time()
    raw = PeriodicStructures.alvaro_modes_from_blocks(cell, ω, DLL, DLR, DRL, DRR;
        nev = nev, phi = π/2, partial_solver = :arnoldi, tol = arn_tol, arrays = arrays)
    global t_eig += time() - te
    # first r Bloch modes: forward, cp in range, PHYSICAL (ε ≤ eps_max, eq. 21 —
    # discards the spurious η-double of the spectrum) and PROPAGATIVE
    # (α ≤ amax — drops evanescents, like the paper's grey-out), r least-attenuated.
    cand = [(mode = m, cp = ω / real(m.k), eps = m.eps_err, ki = imag(m.k))
            for m in raw if real(m.k) > 1e-6 && 0 < ω / real(m.k) <= cp_max &&
                            m.eps_err <= eps_max && abs(imag(m.k)) <= amax_np]
    sort!(cand; by = c -> abs(c.ki))
    length(cand) > nkeep && resize!(cand, nkeep)
    tp = time()
    for c in cand
        cp = c.cp; ε = c.eps; ki = c.ki
        if polish && ε > polish_eps
            _, λp, εp = PeriodicStructures.polish_mode_quadratic!(Pbuf, DLL, DLR, DRL, DRR,
                                                    c.mode.qL, c.mode.lambda)
            # JUMP GUARD: inverse iteration must REFINE the eigenpair, not land
            # on a different one — a large λ move means the polish left the
            # original mode (phantom low-ε point at the wrong (f, cp)). Accept
            # only a strictly local improvement.
            if εp < ε && abs(λp - c.mode.lambda) <= 1e-3 * abs(c.mode.lambda)
                kp = (im * log(λp)) / d
                cp = ω / real(kp); ε = εp; ki = imag(kp)
            end
        end
        push!(F, f); push!(CP, cp); push!(EPS, ε); push!(KI, ki)
    end
    global t_pol += time() - tp
    (i == 1 || i % 10 == 0) && @printf("   f=%.2f kHz (%d/%d)  kept=%d  eig=%.1fs/f  cond=%.1fs/f  elapsed=%s\n",
        f/1e3, i, nfreq, length(cand), t_eig/i, t_cond/i, hms(time()-t0))
end
@printf("[fig6] eig+recovery (paper Fig.6 metric): %s (%.2fs/freq) | condensation: %s | polish: %s\n",
        hms(t_eig), t_eig/nfreq, hms(t_cond), hms(t_pol))

# =============================================================================
# 6. VERSIONED RAW-SAMPLE EXPORT
# =============================================================================

# Versioned outputs (band + nev in the name) — earlier runs are not overwritten.
tagname = @sprintf("heat_exchanger_fig6_scatter_f%.0fk_nev%d_s%.1f", fmax/1e3, nev, s)
(fh != 1.0 || ft != 1.0) && (tagname *= @sprintf("_fh%.2f_ft%.2f", fh, ft))
nfins != 5 && (tagname *= @sprintf("_nf%d", nfins))
figdir = joinpath(@__DIR__, "figure", "fig6")
mkpath(figdir)
csvpath = joinpath(figdir, tagname * ".csv")
open(csvpath, "w") do io
    println(io, "f_Hz,cp_m_per_s,eps,Im_k_Np_per_m")
    for j in eachindex(F)
        @printf(io, "%.6e,%.6e,%.6e,%.6e\n", F[j], CP[j], EPS[j], KI[j])
    end
end
println("[fig6] saved ", csvpath, "  (", length(F), " points)")

# =============================================================================
# 7. FIGURE-6 SCATTER PNG
# =============================================================================

fig = Figure(size = (900, 560), fontsize = 14)
ax = Axis(fig[1, 1]; xlabel = "Frequency f [kHz]", ylabel = "Phase velocity cp [m/ms]",
    title = @sprintf("Heat exchanger — Tet10 s=%.1f n=%d, η+ArnoldiMethod, %s (eig %s)",
                     s, nL, String(cond), hms(t_eig)))
sc = scatter!(ax, F ./ 1e3, CP ./ 1e3;
    color = clamp.(EPS, 1e-13, 1e-1), colormap = :turbo,
    colorscale = log10, colorrange = (1e-12, 1e-6), markersize = 5)
Colorbar(fig[1, 2], sc; label = "eigenvector error ε")
xlims!(ax, 0, fmax/1e3); ylims!(ax, 0, 6)
outpath = joinpath(figdir, tagname * ".png")
save(outpath, fig)
println("[fig6] saved ", outpath)
