# include(joinpath(@__DIR__, "wfem_cable7_base.jl"))

# 1. MODAL TABLE COMPUTATION

function compute_table1(cell;
                        Omega::Real = 0.2,
                        method::Symbol = :alvaro_sparse,
                        formulation::Union{Nothing,Symbol} = nothing,
                        nev::Int = 80,
                        tol_unit::Real = 5e-2,
                        attn_max::Real = 1e-3,
                        kL_min::Real = 1e-8,
                        partial_solver::Symbol = :auto,
                        residual_max::Real = Inf,
                        refine::Bool = false,
                        tol::Real = 1e-10,
                        restarts::Int = 200,
                        condensation::Symbol = :exact,
                        verbose::Bool = true)

    f_method = formulation === nothing ? method : formulation
    a = cell.params.a
    cs = cell.params.cs
    L = cell.params.L
    omega = omega_from_Omega(Omega, a, cs)

    modes_all = wfem_modes(cell, omega;
                           formulation = f_method,
                           nev = nev,
                           partial_solver = partial_solver,
                           residual_max = residual_max,
                           refine = refine,
                           tol = tol,
                           restarts = restarts,
                           condensation = condensation)

    fwd = forward_propagating_modes(modes_all;
                                    cell = cell,
                                    tol_unit = tol_unit,
                                    attn_max = attn_max,
                                    kL_min = kL_min)

    isempty(fwd) && error("compute_table1: no forward propagating mode at Omega = $Omega.")

    k_a_all = [real(m.k) * a for m in fwd]
    attenuation_all = [imag(m.k) * a for m in fwd]
    kL_over_pi_all = [real(m.k) * L / pi for m in fwd]
    perm = sortperm(k_a_all)

    if verbose
        println("    Omega = $Omega, method = $f_method")
        println("    omega = $(round(omega, digits = 1)) rad/s, f = ",
                round(frequency_hz_from_Omega(Omega, a, cs), digits = 1), " Hz")
        @printf("    %-4s  %-14s  %-14s  %-14s\n",
                "j", "Re(k)*a", "Im(k)*a", "Re(k*L)/pi")
        for (rank, j) in enumerate(perm)
            @printf("    %-4d  %-14.6e  %-14.6e  %-14.6e\n",
                    rank, k_a_all[j], attenuation_all[j], kL_over_pi_all[j])
        end
    end

    return (
        Omega = Omega,
        omega = omega,
        method = f_method,
        modes = fwd[perm],
        k_a = k_a_all[perm],
        kL_over_pi = kL_over_pi_all[perm],
        attenuation = attenuation_all[perm],
    )
end

# 2. LI 2017 REFERENCE COMPARISON

li2017_table1_wfe_ka() = [0.124416, 0.327874, 0.396855, 0.396893]

function compare_table1_li2017(table1;
                               reference = li2017_table1_wfe_ka(),
                               atol::Real = 5e-3,
                               rtol::Real = 5e-2,
                               verbose::Bool = true)
    available = collect(table1.k_a)
    used = falses(length(available))
    computed = Float64[]
    ref = Float64[]

    for target in reference
        best = 0
        best_err = Inf
        for j in eachindex(available)
            used[j] && continue
            err = abs(available[j] - target)
            if err < best_err
                best = j
                best_err = err
            end
        end
        best == 0 && break
        used[best] = true
        push!(computed, available[best])
        push!(ref, target)
    end

    abs_errors = abs.(computed .- ref)
    rel_errors = abs_errors ./ max.(abs.(ref), eps(Float64))
    tolerances = max.(atol, rtol .* abs.(ref))
    ok = length(computed) == length(reference) && all(abs_errors .<= tolerances)

    if verbose
        println("    Table 1 check against Li/Han/Liu 2017")
        @printf("    %-4s  %-14s  %-14s  %-14s  %-14s\n",
                "j", "computed ka", "reference ka", "abs error", "rel error")
        for j in eachindex(computed)
            @printf("    %-4d  %-14.6e  %-14.6e  %-14.6e  %-14.6e\n",
                    j, computed[j], ref[j], abs_errors[j], rel_errors[j])
        end
        length(computed) == length(reference) ||
            @warn "Table 1 check: not enough propagating modes were returned." computed=length(table1.k_a) expected=length(reference)
        println("    status : ", ok ? "ok" : "outside tolerance")
    end

    return (
        ok = ok,
        computed = computed,
        reference = ref,
        abs_errors = abs_errors,
        rel_errors = rel_errors,
        max_abs_error = isempty(abs_errors) ? Inf : maximum(abs_errors),
        max_rel_error = isempty(rel_errors) ? Inf : maximum(rel_errors),
        atol = atol,
        rtol = rtol,
    )
end

# 3. VALIDATION DRIVER

function run_table1_validation(; formulations = default_wfem_formulations(),
                                 cell = nothing,
                                 Omega::Real = 0.2,
                                 nev::Int = 80,
                                 partial_solver::Symbol = :auto,
                                 condensation::Symbol = :exact,
                                 compare_reference::Bool = true,
                                 verbose::Bool = true,
                                 cell_kwargs...)
    configure_wfem_backend!(blas_threads = 1, mkl_threads = 1)
    cell === nothing && (cell = build_cable7_cell(; cell_kwargs...))
    verbose && print_cell_summary(cell; label = "table1 cell")

    rows = NamedTuple[]
    for method in formulations
        verbose && println("\n[Table 1] method = $method")
        t0 = time()
        table = compute_table1(cell;
                               Omega = Omega,
                               method = method,
                               nev = nev,
                               partial_solver = partial_solver,
                               condensation = condensation,
                               verbose = verbose)
        check = compare_reference ?
                compare_table1_li2017(table; verbose = verbose) :
                nothing
        push!(rows, (
            method = method,
            ok = check === nothing ? true : check.ok,
            elapsed = time() - t0,
            table = table,
            check = check,
        ))
    end

    return (rows = rows)
end
