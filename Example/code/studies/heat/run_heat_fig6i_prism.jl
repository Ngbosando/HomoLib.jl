# Fig. 6(i) with a single-layer PRISM (Pri6) mesh: all nodes lie on BACK/FRONT,
# so there are NO interior DOFs ⇒ no Craig-Bampton / GBMS reduction and no dynamic
# condensation. The WFEM eigensolve runs directly on the cross-section interface
# (one element layer along z carries the propagation via the Bloch phase). This
# also sidesteps the 8 GB memory limit (no large interior factorisation).
using LinearAlgebra

# =============================================================================
# 1. LINEAR-ALGEBRA BACKEND
# =============================================================================

BLAS.set_num_threads(Sys.CPU_THREADS)
@info "BLAS threads" n = BLAS.get_num_threads()

include(joinpath(@__DIR__, "heat_exchanger_alvaro.jl"))

# =============================================================================
# 2. SINGLE-LAYER PRISM DISPERSION RUN
# =============================================================================

res = run_heat_alvaro_dispersion(
    element_type = :Pri6, element_order = 1, int_order = 2, n_z_elems = 1,
    # Single linear prism layer along z ⇒ keep the cell SHORT: the tube is
    # z-uniform (dispersion is independent of L), and a short cell keeps the one
    # linear element accurate (L ≪ wavelength) with a good prism aspect ratio.
    # No interior ⇒ sparse shift-invert (no dense condensation), so the large
    # interface stays memory-feasible.
    mesh_h = 0.35e-3, cell_length = 0.5e-3,
    E = 69.0e9, nu = 0.35, rho = 2700.0, eta = 0.001,
    fmin = 1.0e-4, fmax = 80.0e3, nfreq = 200, nev = 40,   # wide scan [1e-4, 80 kHz]
    partial_solver = :arnoldi,
    reduction = :none, condensation = :exact,   # empty interior ⇒ no condensation
    eps_max = 1.0e-7, cp_max = 6.0e3,
    verbose = true,
)

# =============================================================================
# 3. FIGURE AND TIMING REPORT
# =============================================================================

plot_heat_alvaro(res)
println("points = ", length(res.f),
        "  eig+recovery total = ", res.elapsed, "s",
        "  eps range = ", isempty(res.eps) ? "n/a" : extrema(res.eps))
