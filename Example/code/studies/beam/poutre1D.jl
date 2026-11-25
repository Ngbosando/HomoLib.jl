using MKL
using LinearAlgebra
using SparseArrays
using MKLSparse
using CairoMakie


include(joinpath(@__DIR__, "..", "..", "mesh", "tri_cable.jl"))
using PeriodicStructures
include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))
using PeriodicStructures: normalize_wfem_formulation,
             normalize_condensation_method,
             configure_wfem_backend!,
             group_velocity_from_k,
             wfem_modes,
             select_branch_mode,
             summarize_errors,
             wfem_backend_summary

# =============================================================================
# 1. METHOD, STORAGE, AND BACKEND POLICY
# =============================================================================

function normalize_poutre1D_method(method::Symbol)
    if method in (:without_internal_node, :without_internal, :no_internal)
        return :without_internal_node
    elseif method in (:with_internal_node, :with_internal, :internal)
        return :with_internal_node
    end
    error("Methode inconnue: $method")
end

function normalize_matrix_storage(method::Symbol)
    if method in (:dense, :full)
        return :dense
    elseif method in (:sparse, :csc)
        return :sparse
    end
    error("Stockage matriciel inconnu: $method")
end

function recommended_poutre1D_thread_setting()
    # On this benchmark the article-level observation is confirmed:
    # one BLAS/MKL thread is consistently the fastest setting.
    return (1, 1)
end

function resolve_poutre1D_thread_setting(threads = :auto)
    if threads === :auto
        return recommended_poutre1D_thread_setting()
    elseif threads isa Integer
        threads >= 1 || error("Le nombre de threads doit etre >= 1.")
        return (threads, threads)
    elseif threads isa Tuple{<:Integer, <:Integer}
        threads[1] >= 1 || error("Le nombre de threads BLAS doit etre >= 1.")
        threads[2] >= 1 || error("Le nombre de threads MKL doit etre >= 1.")
        return threads
    end
    error("Configuration de threads inconnue: $threads")
end

function configure_poutre1D_backend!(; threads = :auto)
    blas_threads, mkl_threads = resolve_poutre1D_thread_setting(threads)
    return configure_wfem_backend!(; blas_threads = blas_threads, mkl_threads = mkl_threads)
end

function recommended_poutre1D_storage(method::Symbol, formulation::Symbol)
    method = normalize_poutre1D_method(method)
    formulation = normalize_wfem_formulation(formulation)

    if method === :without_internal_node
        return :dense
    elseif formulation === :alvaro
        return :dense
    end

    return :sparse
end

function resolve_poutre1D_storage(method::Symbol, formulation::Symbol, storage::Symbol)
    if storage === :auto
        return recommended_poutre1D_storage(method, formulation)
    end
    return normalize_matrix_storage(storage)
end

function print_poutre1D_auto_policy(; methods = (:without_internal_node, :with_internal_node),
                                      formulations = (:transfer, :alvaro, :zhong, :huang))
    blas_threads, mkl_threads = recommended_poutre1D_thread_setting()
    println("politique auto benchmark poutre")
    println("  threads BLAS/MKL     = ", blas_threads, "/", mkl_threads)
    for method in methods
        for formulation in formulations
            storage = recommended_poutre1D_storage(method, formulation)
            println("  ", method, " / ", formulation, " -> stockage ", storage)
        end
    end
    println()
end

# =============================================================================
# 2. TIMOSHENKO SECTION AND PERIODIC CELL
# =============================================================================

function beam_section_properties(; D = 45e-3,
                                 nu = 0.3,
                                 L = 0.004,
                                 E = 210e9,
                                 rho = 7800.0)
    R = D / 4
    area = 2pi * R^2
    kappa = 6 * (1 + nu)^2 / (7 + 12nu + 4nu^2)
    Iz = pi * R^4 / 64
    Iy = Iz
    J = (Iy + Iz) / 2
    EI = E * Iz
    rhoA = rho * area
    rhoI = rho * Iz
    G = E / (2 * (1 + nu))
    KGA = kappa * area * G

    return (
        D = D,
        R = R,
        nu = nu,
        L = L,
        E = E,
        rho = rho,
        area = area,
        kappa = kappa,
        EI = EI,
        Iz = Iz,
        Iy = Iy,
        J = J,
        rhoA = rhoA,
        rhoI = rhoI,
        G = G,
        KGA = KGA,
        cl = sqrt(E / rho),
        cs = shear_velocity(; E = E, nu = nu, rho = rho),
    )
end

function timoshenko_element_matrices(Le, p)
    phi = (12 * p.EI) / (Le^2 * p.KGA)
    k = p.EI / (Le^3 * (1 + phi))
    mr = (p.rhoA * Le) / (420 * (1 + phi)^2)
    mi = p.rhoI / (30 * Le * (1 + phi)^2)

    m1 = 156 + 294 * phi + 140 * phi^2
    m2 = -0.5 * Le * (44 + 77 * phi + 35 * phi^2)
    m3 = 54 + 124 * phi + 70 * phi^2
    m4 = 0.5 * Le * (26 + 63 * phi + 35 * phi^2)
    m5 = 0.5 * Le^2 * (8 + 14 * phi + 7 * phi^2)
    m6 = -0.5 * Le^2 * (6 + 14 * phi + 7 * phi^2)
    m7 = 36
    m8 = -Le * (3 - 15 * phi)
    m9 = Le^2 * (4 + 5 * phi + 10 * phi^2)
    m10 = Le^2 * (1 + 5 * phi - 5 * phi^2)

    ke = k * [
         12.0                    -6 * Le              -12.0                    -6 * Le
        -6 * Le    Le^2 * (4 + phi)               6 * Le    Le^2 * (2 - phi)
        -12.0                     6 * Le               12.0                     6 * Le
        -6 * Le    Le^2 * (2 - phi)               6 * Le    Le^2 * (4 + phi)
    ]

    me = mr * [
        m1   m2    m3    m4
        m2   m5   -m4    m6
        m3  -m4    m1   -m2
        m4   m6   -m2    m5
    ] + mi * [
         m7   m8   -m7    m8
         m8   m9   -m8   m10
        -m7  -m8    m7   -m8
         m8  m10   -m8    m9
    ]

    return ke, me
end

function assemble_poutre1D_cell(; D = 45e-3,
                                 nu = 0.3,
                                 L = 0.004,
                                 E = 210e9,
                                 rho = 7800.0,
                                 nsubcells::Int = 1,
                                 storage::Symbol = :dense)
    nsubcells >= 1 || error("nsubcells doit etre >= 1.")
    storage = normalize_matrix_storage(storage)

    p = beam_section_properties(; D = D, nu = nu, L = L, E = E, rho = rho)
    nnodes = nsubcells + 1
    ndof = 2 * nnodes
    Le = L / nsubcells

    ke, me = timoshenko_element_matrices(Le, p)
    nnz_local = 16 * nsubcells
    rows = Vector{Int}(undef, nnz_local)
    cols = Vector{Int}(undef, nnz_local)
    valsK = Vector{Float64}(undef, nnz_local)
    valsM = Vector{Float64}(undef, nnz_local)
    cursor = 1

    for e in 1:nsubcells
        assembly = (2 * e - 1, 2 * e, 2 * (e + 1) - 1, 2 * (e + 1))
        @inbounds for i in 1:4
            ii = assembly[i]
            for j in 1:4
                jj = assembly[j]
                rows[cursor] = ii
                cols[cursor] = jj
                valsK[cursor] = ke[i, j]
                valsM[cursor] = me[i, j]
                cursor += 1
            end
        end
    end

    Ks = sparse(rows, cols, valsK, ndof, ndof)
    Ms = sparse(rows, cols, valsM, ndof, ndof)
    dropzeros!(Ks)
    dropzeros!(Ms)

    K = storage === :dense ? Matrix(Ks) : Ks
    M = storage === :dense ? Matrix(Ms) : Ms

    dofL = [1, 2]
    dofR = [ndof - 1, ndof]
    dofI = collect(3:(ndof - 2))
    isempty(dofI) && (dofI = Int[])
    master = vcat(dofL, dofR)

    KMM = K[master, master]
    MMM = M[master, master]

    if isempty(dofI)
        if storage === :dense
            KMI = zeros(Float64, length(master), 0)
            KIM = zeros(Float64, 0, length(master))
            KII = zeros(Float64, 0, 0)
            MMI = zeros(Float64, length(master), 0)
            MIM = zeros(Float64, 0, length(master))
            MII = zeros(Float64, 0, 0)
        else
            KMI = spzeros(Float64, length(master), 0)
            KIM = spzeros(Float64, 0, length(master))
            KII = spzeros(Float64, 0, 0)
            MMI = spzeros(Float64, length(master), 0)
            MIM = spzeros(Float64, 0, length(master))
            MII = spzeros(Float64, 0, 0)
        end
        KII_factor = nothing
    else
        KMI = K[master, dofI]
        KIM = K[dofI, master]
        KII = K[dofI, dofI]
        MMI = M[master, dofI]
        MIM = M[dofI, master]
        MII = M[dofI, dofI]
        KII_factor = factorize(KII)
    end

    params = merge(
        p,
        (
            nnodes = nnodes,
            nsubcells = nsubcells,
            Le = Le,
            ndof = ndof,
            n_internal_dof = length(dofI),
            storage = storage,
        ),
    )

    return (
        K = K,
        M = M,
        dofL = dofL,
        dofR = dofR,
        dofI = dofI,
        master = master,
        KMM = KMM,
        KMI = KMI,
        KIM = KIM,
        KII = KII,
        MMM = MMM,
        MMI = MMI,
        MIM = MIM,
        MII = MII,
        KII_factor = KII_factor,
        params = params,
    )
end

# =============================================================================
# 3. ANALYTICAL REFERENCE AND ERROR METRICS
# =============================================================================

function analytical_k1(omega, p)
    Cb = sqrt(p.EI / p.rhoA)
    Cs = sqrt(p.KGA / p.rhoA)
    Cr = sqrt(p.rhoI / p.rhoA)

    term1 = 0.5 .* ((1 / Cs)^2 .+ (Cr / Cb)^2) .* omega.^2
    term2 = sqrt.(omega.^2 ./ Cb^2 .+
                  0.25 .* ((1 / Cs)^2 .- (Cr / Cb)^2).^2 .* omega.^4)
    return sqrt.(term1 .+ term2)
end

function normalized_frequency(omega, p)
    return omega .* p.L ./ p.cs
end

function normalized_wavenumber(k, p)
    return real.(k) .* p.L
end

function relative_error(estimate, reference; atol_floor = 1e-14)
    out = fill(NaN, length(reference))
    @inbounds for i in eachindex(reference)
        denom = max(abs(reference[i]), atol_floor)
        val = abs(estimate[i] - reference[i]) / denom
        out[i] = isfinite(val) ? val : NaN
    end
    return out
end

# =============================================================================
# 4. WFEM SOLVERS AND VALIDATION CASES
# =============================================================================

function run_poutre1D_method(cell;
                             fmin = 1.0,
                             fmax = 2.0e5,
                             nfreq = 400,
                             formulation::Symbol = :alvaro,
                             condensation::Symbol = :exact,
                             inversion::Symbol = :auto,
                             phi::Real = pi / 2)
    formulation = normalize_wfem_formulation(formulation)
    frequencies = collect(range(fmin, fmax; length = nfreq))
    omega = 2pi .* frequencies
    kref = analytical_k1(omega, cell.params)

    lambda = Vector{ComplexF64}(undef, nfreq)
    k = Vector{ComplexF64}(undef, nfreq)
    power = Vector{Float64}(undef, nfreq)
    qL = Vector{Vector{ComplexF64}}(undef, nfreq)
    fL = Vector{Vector{ComplexF64}}(undef, nfreq)

    for i in eachindex(omega)
        modes = wfem_modes(cell, omega[i];
                           formulation = formulation,
                           condensation = condensation,
                           inversion = inversion,
                           phi = phi)
        mode = select_branch_mode(modes, kref[i])
        lambda[i] = mode.lambda
        k[i] = mode.k
        power[i] = mode.power
        qL[i] = mode.qL
        fL[i] = mode.fL
    end

    vg = group_velocity_from_k(omega, k)
    vgref = group_velocity_from_k(omega, kref)

    return (
        frequencies = frequencies,
        omega = omega,
        lambda = lambda,
        k = k,
        vg = vg,
        kref = kref,
        vgref = vgref,
        power = power,
        qL = qL,
        fL = fL,
    )
end

function run_poutre1D_case(method::Symbol;
                           D = 45e-3,
                           nu = 0.3,
                           L = 0.004,
                           E = 210e9,
                           rho = 7800.0,
                           fmin = 1.0,
                           fmax = 2.0e5,
                           nfreq = 400,
                           formulation::Symbol = :alvaro,
                           condensation::Symbol = :exact,
                           inversion::Symbol = :auto,
                           phi::Real = pi / 2,
                           storage::Symbol = :auto)
    method = normalize_poutre1D_method(method)
    formulation = normalize_wfem_formulation(formulation)
    nsubcells = method === :without_internal_node ? 1 : 2
    condensation = method === :without_internal_node ? :exact : normalize_condensation_method(condensation)
    storage = resolve_poutre1D_storage(method, formulation, storage)

    cell = assemble_poutre1D_cell(; D = D,
                                  nu = nu,
                                  L = L,
                                  E = E,
                                  rho = rho,
                                  nsubcells = nsubcells,
                                  storage = storage)

    result = run_poutre1D_method(cell;
                                 fmin = fmin,
                                 fmax = fmax,
                                 nfreq = nfreq,
                                 formulation = formulation,
                                 condensation = condensation,
                                 inversion = inversion,
                                 phi = phi)

    k_summary = summarize_errors(result.k, result.kref)
    vg_summary = summarize_errors(result.vg, result.vgref; atol_floor = 1e-9)

    summary = (
        max_abs_err_k = k_summary.max_abs,
        max_rel_err_k = k_summary.max_rel,
        rms_rel_err_k = k_summary.rms_rel,
        max_abs_err_vg = vg_summary.max_abs,
        max_rel_err_vg = vg_summary.max_rel,
        rms_rel_err_vg = vg_summary.rms_rel,
    )

    return (
        method = method,
        formulation = formulation,
        condensation = condensation,
        cell = cell,
        result = result,
        params = cell.params,
        kref = result.kref,
        vgref = result.vgref,
        branch_k = result.k,
        branch_vg = result.vg,
        summary = summary,
    )
end

function run_poutre1D_validation(; kwargs...)
    without_internal = run_poutre1D_case(:without_internal_node; kwargs...)
    with_internal = run_poutre1D_case(:with_internal_node; kwargs...)

    return (
        without_internal = without_internal,
        with_internal = with_internal,
    )
end

# =============================================================================
# 5. VALIDATION REPORTS AND FIGURES
# =============================================================================

function print_poutre1D_summary(rows)
    for (label, row) in (("sans noeud interne", rows.without_internal),
                         ("avec noeud interne", rows.with_internal))
        s = row.summary
        println(label)
        println("  formulation          = ", row.formulation)
        println("  sous-elements        = ", row.params.nsubcells)
        println("  ddl internes         = ", row.params.n_internal_dof)
        println("  condensation         = ", row.condensation)
        println("  stockage K/M         = ", row.params.storage)
        println("  max abs err k        = ", s.max_abs_err_k)
        println("  max rel err k        = ", s.max_rel_err_k)
        println("  rms rel err k        = ", s.rms_rel_err_k)
        println("  max abs err vg       = ", s.max_abs_err_vg)
        println("  max rel err vg       = ", s.max_rel_err_vg)
        println("  rms rel err vg       = ", s.rms_rel_err_vg)
        println()
    end
end

function print_wfem_backend_summary()
    backend = wfem_backend_summary()
    println("backend BLAS/LAPACK   = ", backend.blas)
    println("threads BLAS          = ", backend.blas_threads)
    println("threads MKL           = ", backend.mkl_threads)
    println("MKLSparse             = actif")
    println()
end

function plot_poutre1D_validation(rows; savepath = nothing)
    ref = rows.without_internal
    x = normalized_frequency(ref.result.omega, ref.params)
    formulation_label = String(ref.formulation)
    isnothing(savepath) && (savepath = joinpath(@__DIR__, "figure", "poutre1d",
                                                "poutre1D_wfem_$(formulation_label).png"))

    fig = Figure(size = (1300, 900), fontsize = 18)
    ax1 = Axis(fig[1, 1],
               xlabel = "omega * L / c_s",
               ylabel = "Re(k) * L",
               title = "Dispersion ($(formulation_label))")
    ax2 = Axis(fig[1, 2],
               xlabel = "omega * L / c_s",
               ylabel = "v_g (m/s)",
               title = "Vitesse de groupe ($(formulation_label))")
    ax3 = Axis(fig[2, 1],
               xlabel = "omega * L / c_s",
               ylabel = "Erreur relative sur k",
               title = "Erreur Wavenumber ($(formulation_label))",
               yscale = log10)
    ax4 = Axis(fig[2, 2],
               xlabel = "omega * L / c_s",
               ylabel = "Erreur relative sur v_g",
               title = "Erreur Vitesse de groupe ($(formulation_label))",
               yscale = log10)

    analytic_color = :black
    without_color = :dodgerblue3
    with_color = :orangered3

    lines!(ax1, x, normalized_wavenumber(ref.kref, ref.params),
           color = analytic_color, linewidth = 3, linestyle = :dash, label = "analytique")
    lines!(ax1, x, normalized_wavenumber(rows.without_internal.branch_k, rows.without_internal.params),
           color = without_color, linewidth = 2, label = "sans noeud interne")
    lines!(ax1, x, normalized_wavenumber(rows.with_internal.branch_k, rows.with_internal.params),
           color = with_color, linewidth = 2, label = "avec noeud interne")

    lines!(ax2, x, ref.vgref, color = analytic_color, linewidth = 3, linestyle = :dash, label = "analytique")
    lines!(ax2, x, rows.without_internal.branch_vg, color = without_color, linewidth = 2, label = "sans noeud interne")
    lines!(ax2, x, rows.with_internal.branch_vg, color = with_color, linewidth = 2, label = "avec noeud interne")

    err_k_without = relative_error(rows.without_internal.branch_k, rows.without_internal.kref)
    err_k_with = relative_error(rows.with_internal.branch_k, rows.with_internal.kref)
    err_vg_without = relative_error(rows.without_internal.branch_vg, rows.without_internal.vgref; atol_floor = 1e-9)
    err_vg_with = relative_error(rows.with_internal.branch_vg, rows.with_internal.vgref; atol_floor = 1e-9)

    lines!(ax3, x, err_k_without, color = without_color, linewidth = 2, label = "sans noeud interne")
    lines!(ax3, x, err_k_with, color = with_color, linewidth = 2, label = "avec noeud interne")
    lines!(ax4, x, err_vg_without, color = without_color, linewidth = 2, label = "sans noeud interne")
    lines!(ax4, x, err_vg_with, color = with_color, linewidth = 2, label = "avec noeud interne")

    axislegend(ax1, position = :rb)
    axislegend(ax2, position = :rt)
    axislegend(ax3, position = :rb)
    axislegend(ax4, position = :rb)

    save(savepath, fig)
    return fig
end

# =============================================================================
# 6. FORMULATION COMPARISON
# =============================================================================

function run_poutre1D_formulation_comparison(; formulations = (:transfer, :alvaro, :zhong, :huang), kwargs...)
    results = Dict{Symbol, Any}()
    for formulation in formulations
        results[formulation] = run_poutre1D_validation(; formulation = formulation, kwargs...)
    end
    return results
end

function print_poutre1D_formulation_comparison(results)
    formulations = sort!(collect(keys(results)); by = string)
    for formulation in formulations
        println("=== ", formulation, " ===")
        print_poutre1D_summary(results[formulation])
    end
end

function plot_poutre1D_formulation_comparison(results;
                                              nodal_case::Symbol = :with_internal_node,
                                              savepath = joinpath(@__DIR__, "figure", "poutre1d",
                                                                  "poutre1D_wfem_formulation_comparison.png"))
    nodal_case = normalize_poutre1D_method(nodal_case)
    case_key = nodal_case === :without_internal_node ? :without_internal : :with_internal
    formulations = sort!(collect(keys(results)); by = string)
    first_rows = results[first(formulations)]
    ref = getproperty(first_rows, case_key)
    x = normalized_frequency(ref.result.omega, ref.params)

    fig = Figure(size = (1200, 800), fontsize = 18)
    ax1 = Axis(fig[1, 1], xlabel = "omega * L / c_s", ylabel = "Re(k) * L", title = "Dispersion")
    ax2 = Axis(fig[1, 2], xlabel = "omega * L / c_s", ylabel = "v_g (m/s)", title = "Vitesse de groupe")
    ax3 = Axis(fig[2, 1], xlabel = "omega * L / c_s", ylabel = "Erreur relative sur k", title = "Erreur Wavenumber", yscale = log10)
    ax4 = Axis(fig[2, 2], xlabel = "omega * L / c_s", ylabel = "Erreur relative sur v_g", title = "Erreur Vitesse de groupe", yscale = log10)

    lines!(ax1, x, normalized_wavenumber(ref.kref, ref.params), color = :black, linewidth = 3, linestyle = :dash, label = "analytique")
    lines!(ax2, x, ref.vgref, color = :black, linewidth = 3, linestyle = :dash, label = "analytique")

    palette = Dict(
        :transfer => :slateblue4,
        :alvaro => :dodgerblue3,
        :zhong => :orangered3,
        :huang => :seagreen4,
    )

    for formulation in formulations
        row = getproperty(results[formulation], case_key)
        color = get(palette, formulation, :gray40)
        lines!(ax1, x, normalized_wavenumber(row.branch_k, row.params), color = color, linewidth = 2, label = String(formulation))
        lines!(ax2, x, row.branch_vg, color = color, linewidth = 2, label = String(formulation))
        lines!(ax3, x, relative_error(row.branch_k, row.kref), color = color, linewidth = 2, label = String(formulation))
        lines!(ax4, x, relative_error(row.branch_vg, row.vgref; atol_floor = 1e-9), color = color, linewidth = 2, label = String(formulation))
    end

    axislegend(ax1, position = :rb)
    axislegend(ax2, position = :rt)
    axislegend(ax3, position = :rb)
    axislegend(ax4, position = :rb)

    save(savepath, fig)
    return fig
end

# =============================================================================
# 7. STANDALONE ENTRY POINT
# =============================================================================

if abspath(PROGRAM_FILE) == @__FILE__
    configure_poutre1D_backend!(; threads = :auto)
    print_wfem_backend_summary()
    print_poutre1D_auto_policy()
    results = run_poutre1D_formulation_comparison()
    print_poutre1D_formulation_comparison(results)
    for formulation in (:transfer, :alvaro, :zhong, :huang)
        fig = plot_poutre1D_validation(results[formulation])
        println("Figure sauvee pour ", formulation, " dans : ",
                joinpath(@__DIR__, "figure", "poutre1d", "poutre1D_wfem_$(formulation).png"))
        display(fig)
    end
    fig_comp = plot_poutre1D_formulation_comparison(results)
    println("Figure de comparaison sauvee dans : ",
            joinpath(@__DIR__, "figure", "poutre1d", "poutre1D_wfem_formulation_comparison.png"))
    display(fig_comp)
end
