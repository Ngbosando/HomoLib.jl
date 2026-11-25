# include(joinpath(@__DIR__, "wfem_cable7_base.jl"))

# 1. SOLVER AND RESULT UTILITIES

function auto_wfem_solver(cell, requested::Symbol)
    requested !== :auto && return requested
    return length(cell.master) <= 256 ? :dense : :arpack_op
end

function effective_nev(cell, solver::Symbol, requested::Int)
    n = 2 * length(cell.dofL)
    return solver === :dense ? min(requested, n) : min(requested, max(n - 2, 1))
end

function case_row(name::Symbol, cell, setup_time::Real, object)
    return (
        reduction = name,
        cell = cell,
        object = object,
        setup_time = Float64(setup_time),
        master = cell === nothing ? 0 : length(cell.master),
        internal = cell === nothing ? 0 : length(cell.dofI),
    )
end

# 2. REDUCED BENCHMARK CELLS

function prepare_benchmark_cells(cell;
                                 reductions = (:full, :cms, :gbms),
                                 nfixed::Int = 80,
                                 Omega_max::Real = 1.0,
                                 fmax::Union{Nothing,Real} = nothing,
                                 fmax_factor::Real = 1.5,
                                 n_bar::Real = 2.5,
                                 mac_threshold::Real = 0.6,
                                 cb_mode::Symbol = :matrix_free,
                                 reuse_cms_for_gbms::Bool = false,
                                 initial_lcc_modes::Union{Nothing,Int} = 300,
                                 max_lcc_modes::Union{Nothing,Int} = nothing,
                                 lcc_growth::Real = 1.5,
                                 lcc_eig_tol::Real = 1e-8,
                                 lcc_restarts::Int = 200,
                                 cms_solver::Symbol = :auto,
                                 cms_iterative_solver::Symbol = :arnoldi,
                                 cms_restarts::Int = 200,
                                 verbose::Bool = true)
    nfixed_eff = min(nfixed, length(cell.dofI))
    fmax_eff = fmax === nothing ?
               fmax_factor * Omega_max * cell.params.cs / (2 * pi * cell.params.a) :
               Float64(fmax)

    cases = NamedTuple[]
    cb_obj = nothing

    for reduction in reductions
        if reduction === :full
            push!(cases, case_row(:full, cell, 0.0, nothing))
        elseif reduction === :cms
            verbose && println("[setup] CMS reduction ...")
            t0 = time()
            cb_obj = cms_reduce_cell(cell;
                                     nfixed = nfixed_eff,
                                     solver = cms_solver,
                                     iterative_solver = cms_iterative_solver,
                                     restarts = cms_restarts,
                                     storage = :sparse)
            push!(cases, case_row(:cms, cb_obj.cell, time() - t0, cb_obj))
        elseif reduction === :gbms
            verbose && println("[setup] GBMS reduction ...")
            t0 = time()
            cb_for_gbms = reuse_cms_for_gbms ? cb_obj : nothing
            gbms = gbms_reduce_cell(cell;
                                    cb = cb_for_gbms,
                                    cb_mode = cb_mode,
                                    nfixed = nfixed_eff,
                                    fmax = fmax_eff,
                                    n_bar = n_bar,
                                    mac_threshold = mac_threshold,
                                    initial_lcc_modes = initial_lcc_modes,
                                    max_lcc_modes = max_lcc_modes,
                                    lcc_growth = lcc_growth,
                                    lcc_eig_tol = lcc_eig_tol,
                                    lcc_restarts = lcc_restarts,
                                    solver = cms_solver,
                                    iterative_solver = cms_iterative_solver,
                                    restarts = cms_restarts,
                                    verbose = verbose)
            setup = cb_for_gbms === nothing ? gbms.elapsed_total : time() - t0
            push!(cases, case_row(:gbms, gbms.cell, setup, gbms))
        else
            error("Unknown reduction: $reduction. Use :full, :cms, or :gbms.")
        end
    end

    return cases
end

# 3. DISPERSION TIMING

function run_dispersion_benchmark(cell, method::Symbol;
                                   Omega_min::Real,
                                   Omega_max::Real,
                                   n_freq::Int,
                                   nev::Int,
                                   solver::Symbol,
                                   vg_method::Symbol,
                                   tol::Real,
                                   restarts::Int,
                                   tol_unit::Real,
                                   attn_max::Real,
                                   kL_min::Real,
                                   condensation::Symbol)
    solver_eff = auto_wfem_solver(cell, solver)
    nev_eff = effective_nev(cell, solver_eff, nev)
    t0 = time()
    disp = compute_dispersion(cell;
                              Omega_min = Omega_min,
                              Omega_max = Omega_max,
                              n_freq = n_freq,
                              method = method,
                              nev = nev_eff,
                              partial_solver = solver_eff,
                              vg_method = vg_method,
                              tol = tol,
                              restarts = restarts,
                              tol_unit = tol_unit,
                              attn_max = attn_max,
                              kL_min = kL_min,
                              condensation = condensation)
    return (
        elapsed = time() - t0,
        disp = disp,
        solver = solver_eff,
        nev = nev_eff,
        n_points = length(disp.Omega),
    )
end

# 4. BENCHMARK REPORTING

function print_benchmark_summary(rows)
    println("\nBenchmark summary")
    @printf("%-8s  %-16s  %8s  %8s  %9s  %9s  %9s  %9s\n",
            "case", "method", "master", "internal", "setup(s)", "sweep(s)",
            "total(s)", "x/full")
    for row in rows
        speed = isfinite(row.sweep_speedup) ? @sprintf("%.2f", row.sweep_speedup) : "-"
        @printf("%-8s  %-16s  %8d  %8d  %9.2f  %9.2f  %9.2f  %9s\n",
                string(row.reduction), string(row.method), row.master, row.internal,
                row.setup_time, row.sweep_time, row.total_time, speed)
    end
    return nothing
end

# 5. BENCHMARK DRIVER

function run_cable7_benchmark(; formulations = default_wfem_formulations(),
                                reductions = (:full, :cms, :gbms),
                                cell = nothing,
                                element_type::Symbol = :Pri6,
                                n_layers::Int = 4,
                                cable_thickness::Union{Nothing,Real} = 5e-4,
                                alpha_deg::Union{Nothing,Real} = nothing,
                                output_file::String = "",
                                show_gui::Bool = false,
                                Omega_min::Real = 0.005,
                                Omega_max::Real = 1.0,
                                n_freq::Int = 8,
                                nev::Int = 80,
                                solver::Symbol = :auto,
                                vg_method::Symbol = :energy,
                                tol::Real = 1e-8,
                                restarts::Int = 80,
                                tol_unit::Real = 5e-2,
                                attn_max::Real = 1e-3,
                                kL_min::Real = 1e-8,
                                condensation::Symbol = :exact,
                                verbose::Bool = true,
                                nfixed::Int = 80,
                                fmax::Union{Nothing,Real} = nothing,
                                fmax_factor::Real = 1.5,
                                n_bar::Real = 2.5,
                                mac_threshold::Real = 0.6,
                                cb_mode::Symbol = :matrix_free,
                                reuse_cms_for_gbms::Bool = false,
                                initial_lcc_modes::Union{Nothing,Int} = 300,
                                max_lcc_modes::Union{Nothing,Int} = nothing,
                                lcc_growth::Real = 1.5,
                                lcc_eig_tol::Real = 1e-8,
                                lcc_restarts::Int = 200,
                                cms_solver::Symbol = :auto,
                                cms_iterative_solver::Symbol = :arnoldi,
                                cms_restarts::Int = 200,
                                cell_kwargs...,
                                )
    configure_wfem_backend!(blas_threads = 1, mkl_threads = 1)

    # Accept a lone Symbol for formulations/reductions (e.g. `formulations =
    # (:alvaro_sparse)` without the trailing comma is a Symbol, not a 1-tuple):
    # wrap so the `for method in formulations` loops stay valid.
    formulations = formulations isa Symbol ? (formulations,) : formulations
    reductions   = reductions   isa Symbol ? (reductions,)   : reductions

    if cell === nothing
        verbose && println("[build] cable7 benchmark cell ...")
        cell = build_cable7_cell(;
            element_type = element_type,
            n_layers = n_layers,
            cable_thickness = cable_thickness,
            alpha_deg = alpha_deg,
            output_file = output_file,
            show_gui = show_gui,
            cell_kwargs...,
        )
    end
    verbose && print_cell_summary(cell; label = "benchmark full")

    cases = prepare_benchmark_cells(cell;
                                    reductions = reductions,
                                    Omega_max = Omega_max,
                                    verbose = verbose,
                                    nfixed = nfixed,
                                    fmax = fmax,
                                    fmax_factor = fmax_factor,
                                    n_bar = n_bar,
                                    mac_threshold = mac_threshold,
                                    cb_mode = cb_mode,
                                    reuse_cms_for_gbms = reuse_cms_for_gbms,
                                    initial_lcc_modes = initial_lcc_modes,
                                    max_lcc_modes = max_lcc_modes,
                                    lcc_growth = lcc_growth,
                                    lcc_eig_tol = lcc_eig_tol,
                                    lcc_restarts = lcc_restarts,
                                    cms_solver = cms_solver,
                                    cms_iterative_solver = cms_iterative_solver,
                                    cms_restarts = cms_restarts)

    rows = NamedTuple[]
    full_sweep_time = Dict{Symbol,Float64}()

    for case in cases
        for method in formulations
            verbose && println("\n[bench] $(case.reduction) / $method")
            result = run_dispersion_benchmark(case.cell, method;
                                               Omega_min = Omega_min,
                                               Omega_max = Omega_max,
                                               n_freq = n_freq,
                                               nev = nev,
                                               solver = solver,
                                               vg_method = vg_method,
                                               tol = tol,
                                               restarts = restarts,
                                               tol_unit = tol_unit,
                                               attn_max = attn_max,
                                               kL_min = kL_min,
                                               condensation = condensation)
            case.reduction === :full && (full_sweep_time[method] = result.elapsed)
            ref = get(full_sweep_time, method, NaN)
            speedup = isfinite(ref) ? ref / result.elapsed : NaN
            push!(rows, (
                reduction = case.reduction,
                method = method,
                setup_time = case.setup_time,
                sweep_time = result.elapsed,
                total_time = case.setup_time + result.elapsed,
                sweep_speedup = speedup,
                master = case.master,
                internal = case.internal,
                solver = result.solver,
                nev = result.nev,
                n_points = result.n_points,
                disp = result.disp,
            ))
        end
    end

    verbose && print_benchmark_summary(rows)
    return (cases = cases, rows = rows)
end
