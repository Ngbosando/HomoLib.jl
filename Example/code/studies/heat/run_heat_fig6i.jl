# Driver for Gavilan Rojas, Zhang & Droz (JSV 2024) Fig. 6(i):
# eta linearization + ArnoldiMethod on the paper Tet10 heat-exchanger geometry.
using LinearAlgebra

# =============================================================================
# 1. LINEAR-ALGEBRA BACKEND
# =============================================================================

BLAS.set_num_threads(Sys.CPU_THREADS)
@info "BLAS threads" n = BLAS.get_num_threads()

include(joinpath(@__DIR__, "heat_exchanger_alvaro.jl"))

# =============================================================================
# 2. TET10 FIGURE-6 DISPERSION RUN
# =============================================================================

res = run_heat_alvaro_dispersion(
    element_type = :Tet10,
    element_order = 2,
    int_order = 2,
    mesh_h = 1.6e-3,
    cell_length = 5.0e-3,
    E = 69.0e9,
    nu = 0.35,
    rho = 2700.0,
    eta = 0.001,
    fmin = 1.0e-4,
    fmax = 10.0e3,
    nfreq = 200,
    nev = 80,
    partial_solver = :arnoldi,
    reduction = :cms,
    nfixed = 200,
    condensation = :exact,
    eps_max = 1.0e-6,
    cp_max = 6.0e3,
    verbose = true,
)

# =============================================================================
# 3. FIGURE AND TIMING REPORT
# =============================================================================

plot_heat_alvaro(res)
println("points = ", length(res.f),
        "  eig+recovery total = ", res.elapsed, "s",
        "  condensation total = ", res.t_cond, "s",
        "  eps range = ", isempty(res.eps) ? "n/a" : extrema(res.eps))
