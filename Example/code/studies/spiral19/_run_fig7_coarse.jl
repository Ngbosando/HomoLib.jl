using LinearAlgebra
BLAS.set_num_threads(Sys.CPU_THREADS)

# 1. FIGURE-7 DRIVER DEPENDENCY

# Include the Fig.7 driver WITHOUT triggering its bottom auto-run guard
# (PROGRAM_FILE is THIS script, not the included file).
include(joinpath(@__DIR__, "spiral19_wfem_fig7.jl"))

# 2. COARSE FIGURE-7 RUN

# Coarser mesh so the GBMS reduction fits in 8 GB (the fine n_layers=10 mesh,
# interior 57409, OOMs only in the GBMS dense projection — a memory limit, not a
# method issue). This still validates that the WFEM method reproduces Fig.7.
res = run_spiral19_fig7_wfem(
    reduction = :gbms,
    element_order = 2, int_order = 2,
    phi1_deg = 35.0, r0 = 2.7e-3, r1_ratio = 0.5, r2_ratio = 0.5,
    mesh_h_over_r0 = 0.35, n_layers = 6,
    Omega_min = 0.02, Omega_max = 1.0, n_freq = 80, nev = 150,
    nfixed = 60, initial_lcc_modes = 120, max_lcc_modes = 200,
    save_fig = true,
    fig_savepath = joinpath(@__DIR__, "figure", "fig7", "spiral19_fig7_wfem.png"),
    verbose = true, progress = true,
)
println("spiral19 Fig.7 done.")
