# 1. DEPENDENCIES

# include(joinpath(@__DIR__, "wfem_cable7_base.jl"))
# include(joinpath(@__DIR__, "wfem_cable7_benchmark.jl"))
include(joinpath(@__DIR__, "..", "..", "dispersion", "dispersion_plots.jl"))

using CairoMakie
using Printf

# 2. DISPERSION REPORTING AND PLOTTING

parallel7_dispersion_summary(disp) =
    print_dispersion_summary(disp; label = "parallel dispersion", show_vp = true)

plot_parallel7_dispersion(disp;
                          savepath = joinpath(@__DIR__, "figure", "parallel", "parallel7_dispersion.png"),
                          title = "Parallel seven-wire strand",
                          vmin::Real = 0.0,
                          vmax::Real = 2.0) =
    plot_phase_and_energy_velocity(disp; savepath = savepath, title = title,
                                   xlabel = L"\Omega = \omega\, a / c_s",
                                   vmin = vmin, vmax = vmax, markersize = 5)

# 3. PARALLEL-STRAND DRIVER

function run_parallel_dispersion(; save_fig::Bool = true,
                                  fig_savepath = joinpath(@__DIR__, "figure", "parallel", "parallel7_dispersion.png"),
                                  element_type::Symbol = :Tet4,
                                  n_layers::Int = 4,
                                  cable_thickness::Real = 1.0e-3,
                                  reduction::Symbol = :gbms,
                                  Omega_min::Real = 0.02,
                                  Omega_max::Real = 0.8,
                                  n_freq::Int = 24,
                                  method::Symbol = :alvaro_sparse,
                                  nev::Int = 250,
                                  nfixed::Int = 50,
                                  fmax::Union{Nothing,Real} = nothing,
                                  fmax_factor::Real = 2.0,
                                  n_bar::Real = 2.5,
                                  mac_threshold::Real = 0.6,
                                  initial_lcc_modes::Union{Nothing,Int} = 120,
                                  max_lcc_modes::Union{Nothing,Int} = 180,
                                  lcc_growth::Real = 1.5,
                                  lcc_eig_tol::Real = 1.0e-8,
                                  lcc_restarts::Int = 200,
                                  vg_method::Symbol = :energy,
                                  tol_unit::Real = 5.0e-2,
                                  attn_max::Real = 1.0e-3,
                                  kL_min::Real = 1.0e-8,
                                  tol::Real = 1.0e-8,
                                  restarts::Int = 80,
                                  verbose::Bool = true,
                                  kwargs...)
    verbose && println("[build] parallel seven-wire cell with internal nodes ...")
    cell = build_cable7_cell(;
        element_type = element_type,
        n_layers = n_layers,
        cable_thickness = cable_thickness,
        alpha_deg = 0,
        kwargs...,
    )
    verbose && print_cell_summary(cell; label = "parallel full")
    isempty(cell.dofI) &&
        error("parallel dispersion needs internal nodes: use Tet4 with n_layers > 1.")

    cases = prepare_benchmark_cells(cell;
        reductions = (reduction,),
        Omega_max = Omega_max,
        nfixed = nfixed,
        fmax = fmax,
        fmax_factor = fmax_factor,
        n_bar = n_bar,
        mac_threshold = mac_threshold,
        initial_lcc_modes = initial_lcc_modes,
        max_lcc_modes = max_lcc_modes,
        lcc_growth = lcc_growth,
        lcc_eig_tol = lcc_eig_tol,
        lcc_restarts = lcc_restarts,
        verbose = verbose)
    red = only(cases)
    verbose && print_cell_summary(red.cell; label = "parallel $(red.reduction)")

    t0 = time()
    disp = compute_dispersion(red.cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        method = method,
        nev = nev,
        partial_solver = :auto,
        vg_method = vg_method,
        tol_unit = tol_unit,
        attn_max = attn_max,
        kL_min = kL_min,
        tol = tol,
        restarts = restarts)
    sweep_time = time() - t0

    verbose && parallel7_dispersion_summary(disp)
    fig = save_fig ? plot_parallel7_dispersion(disp; savepath = fig_savepath) : nothing

    return (
        full_cell = cell,
        reduced = red,
        dispersion = disp,
        setup_time = red.setup_time,
        sweep_time = sweep_time,
        fig = fig,
    )
end
