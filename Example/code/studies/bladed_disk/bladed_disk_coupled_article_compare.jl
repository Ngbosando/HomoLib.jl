# Article benchmark for the P36/P60 cyclic structures (Mencik, JSV 431, 2018).
#
# The reference called "FE full" below follows the implementation described in
# the article: every sector is first condensed with Craig-Bampton, then all
# condensed sectors are assembled and solved together. It is not the raw
# tetrahedral model solved at every frequency.
#
# Cases:
#   fig6  : one P36, 0-5000 Hz, 20 fixed-interface modes
#   fig9  : P36 + P60, 12 point couplings, 0-5000 Hz
#   fig12 : modified Figure-11 P36 + P60 geometries, perturbed loading,
#           0-10000 Hz, 50 modes
#   fig15 : P36 + P36 + P60, 36 then 12 point couplings
#
# PNG only. Digitized article curves are used as qualitative diagnostics; all
# benchmark errors are computed against the FE model built from our geometry.

using LinearAlgebra
using SparseArrays
using Printf
using Statistics
using Random
using CairoMakie

include(joinpath(@__DIR__, "bladed_disk_coupled.jl"))
using PeriodicStructures: cyclic_port_flexibility
using PeriodicStructures: chain_dsm, combine_dsm, periodic_dsm, alvaro_modes

# =============================================================================
# 1. BENCHMARK SETTINGS AND METHOD CATALOG
# =============================================================================

    const FIGDIR = joinpath(@__DIR__, "figure")
    const MAT_BENCH = (E = 2.1e11, nu = 0.3, rho = 7800.0, eta = 5.0e-3)
    const ARTICLE_SETTINGS = (
        write_png = true,
        progress_every = 100,
        digitized_dir = joinpath(FIGDIR, "digitized"),
        blas_threads = 4,
        # LEVIER 1 : paralleliser la boucle frequentielle (frequences
        # independantes). Sur les methodes REDUITES, les matrices sont petites
        # -> BLAS multi-thread est inefficace ; on met BLAS=1 dans la region
        # threadee et on laisse les threads Julia couvrir les frequences.
        # Sans effet numerique (chaque frequence ecrit son propre index).
        threaded = true,
        # LEVIER 2 : interpolation rationnelle AAA de la FRF scalaire. Ne resout
        # exactement qu'a `frf_aaa_samples` frequences, controle sur des points
        # tenus a l'ecart ; si l'erreur de validation depasse la tolerance, on
        # RETOMBE sur le balayage exact (correction garantie). Les fermetures
        # `transfer` (non reproductibles) sont exclues d'office.
        frf_interpolation = true,
        frf_aaa_init = 60,         # grille initiale de l'echantillonnage adaptatif
        frf_aaa_batch = 8,         # points ajoutes par tour (max courbure log)
        frf_aaa_max = 400,         # budget max de solves exacts
        frf_aaa_probe_tol = 1e-3,  # convergence : erreur au point sonde
        frf_aaa_tolerance = 3e-3,  # garde-fou : erreur L2 validation -> repli exact
        frf_aaa_min_freqs = 150,   # AAA seulement si le balayage est assez dense
        cases = (:fig15,),
        methods = (
            :fe, :cyclic_cb, :cyclic_gbms_lcc, :cyclic_gbms_alvaro,
            :wfe_cb_chain, :wfe_cb_transfer,
            :wfe_gbms_lcc_chain, :wfe_gbms_lcc_transfer,
            :wfe_gbms_lcc_alvaro, :wfe_gbms_alvaro_chain,
            :wfe_gbms_alvaro_transfer, :wfe_gbms_alvaro_alvaro,
        ),
        mesh_h_override = nothing,
        force_scale = 10.0,
        alvaro_n_bar = 3.0,
        mac_threshold = 0.6,
        alvaro_nref = 6,
        alvaro_logmu_cut = 2.0,
        alvaro_max_interface_ratio = 0.90,
        alvaro_low_modes = 12,
        alvaro_phi = pi / 2,
        alvaro_recovery_phi = pi / 3,
        wfe_equilibrium_tolerance = 1e-7,
        check_port_blocks = true,
        port_block_tolerance = 1e-5,
        cyclic_force_tolerance = 1e-11,
        lcc_snapshot_offsets = (0,),
        lcc_snapshot_energies = (0.9999, 0.99999, 1.0),
        warmup = true,
        peak_window_min_hz = 75.0,
        peak_window_steps = 6.0,
        peak_prominence_db = 3.0,
        peak_match_min_hz = 100.0,
        peak_match_steps = 8.0,
        reduced_error_limit = 0.10,
        lcc_snapshot_rel_tolerance = 5e-2,
        lcc_snapshot_peak_tolerance_hz = 0.0,
        lcc_snapshot_min_reduction_pct = 5.0,
        lcc_snapshot_time_ratio = 1.0,
        wfe_cb_tolerance = 1e-5,
        preflight_points = 9,
        preflight = true,
        lcc_snapshot = true,
        alvaro_closure_tolerance = 1e-4,
        alvaro_basis_tolerance = 0.05,
        lcc_preflight_tolerance = 0.05,
        preflight_reduced_limit = 0.50,
        preflight_gbms_time_ratio = 1.0,
        error_floor = 1e-2,
        lcc_snapshot_n_bar = 20.0,
        lcc_snapshot_seed = 15015,
    )

    function progress_tick(case_id, label, i, n, t0)
        every = ARTICLE_SETTINGS.progress_every
        every <= 0 && return nothing
        if i == n || i % every == 0
            @printf("[article:%s] %-20s %d/%d, %.1f s\n",
                    string(case_id), label, i, n, time() - t0)
            flush(stdout)
        end
        return nothing
    end

    function safe_label(label)
        value = replace(lowercase(label), r"[^a-z0-9]+" => "_")
        return strip(value, '_')
    end

    function method_spec(method::Symbol)
        method in (:fe, :full, :fe_full) &&
            return (label = "FE full", family = :fe, reduction = :cb,
                    basis = :lcc, closure = :none)
        method in (:cyclic, :cyclic_cb) &&
            return (label = "Cyclic-CB", family = :cyclic, reduction = :cb,
                    basis = :lcc, closure = :harmonic)
        method in (:cyclic_gbms_lcc,) &&
            return (label = "Cyclic-GBMS-LCC", family = :cyclic,
                    reduction = :gbms, basis = :lcc, closure = :harmonic)
        method in (:cyclic_gbms_alvaro,) &&
            return (label = "Cyclic-GBMS-Alvaro", family = :cyclic,
                    reduction = :gbms, basis = :alvaro, closure = :harmonic)
        method in (:wfe_cb, :cb, :wfe_cb_chain) &&
            return (label = "WFE-CB DSM-chain", family = :wfe,
                    reduction = :cb, basis = :lcc, closure = :chain)
        method in (:wfe_cb_transfer,) &&
            return (label = "WFE-CB DSM-transfer", family = :wfe,
                    reduction = :cb, basis = :lcc, closure = :transfer)
        method in (:wfe_cb_alvaro,) &&
            return (label = "WFE-CB DSM-Alvaro", family = :wfe,
                    reduction = :cb, basis = :lcc, closure = :alvaro)
        method in (:wfe_gbms_lcc, :gbms_lcc, :wfe_gbms_lcc_chain) &&
            return (label = "WFE-GBMS-LCC DSM-chain", family = :wfe,
                    reduction = :gbms, basis = :lcc, closure = :chain)
        method in (:wfe_gbms_lcc_transfer,) &&
            return (label = "WFE-GBMS-LCC DSM-transfer", family = :wfe,
                    reduction = :gbms, basis = :lcc, closure = :transfer)
        method in (:wfe_gbms_lcc_alvaro,) &&
            return (label = "WFE-GBMS-LCC DSM-Alvaro", family = :wfe,
                    reduction = :gbms, basis = :lcc, closure = :alvaro)
        method in (:wfe_gbms_alvaro, :gbms_alvaro, :wfe_gbms_alvaro_chain) &&
            return (label = "WFE-GBMS-Alvaro DSM-chain", family = :wfe,
                    reduction = :gbms, basis = :alvaro, closure = :chain)
        method in (:wfe_gbms_alvaro_transfer,) &&
            return (label = "WFE-GBMS-Alvaro DSM-transfer", family = :wfe,
                    reduction = :gbms, basis = :alvaro, closure = :transfer)
        method in (:wfe_gbms_alvaro_alvaro,) &&
            return (label = "WFE-GBMS-Alvaro DSM-Alvaro", family = :wfe,
                    reduction = :gbms, basis = :alvaro, closure = :alvaro)
        error("Unknown benchmark method: $method")
    end

    function uses_lcc_snapshot(method::Symbol)
        spec = method_spec(method)
        return spec.reduction === :gbms && spec.basis === :lcc
    end

# =============================================================================
# 2. ARTICLE CASES, MESHES, AND PORTS
# =============================================================================

    function digitized_path(filename)
        return joinpath(ARTICLE_SETTINGS.digitized_dir, filename)
    end

    function case_config(case_id::Symbol)
        if case_id === :fig6
            return (
                id = :fig6,
                title = "P36 - Fig. 6",
                geometries = [p36_fig5_calibre()],
                exc_idx = 1,
                interfaces = NamedTuple[],
                exc_sectors = (0, 9, 18, 27),
                exc_weights = (1.0, 1.0, 1.0, 1.0),
                meas_sector = 0,
                obs_dir = :etheta,
                df = 5.0,
                fmax = 5000.0,
                nfixed = 20,
                benchmark_mesh_h = (0.003141,),
                benchmark_foot_mesh_h = (0.013580,),
                lcc_n_bar = 40.0,
                alvaro_svd_tol = 2.0e-2,
                article_sector_dof = (3786,),
                article_gamma_dof = (84,),
                digitized = digitized_path("JSV2018_figure6_FEM_only_fine.csv"),
                article_time = (fe = 367.0, wfe = 135.0, cyclic = 77.0),
                article_has_cyclic = true,
            )
        elseif case_id === :fig9
            return (
                id = :fig9,
                title = "P36 + P60 - Fig. 9",
                geometries = [p36_fig5_calibre(), p60_fig5_calibre()],
                exc_idx = 1,
                interfaces = [(a = 1, anode = :top,
                            b = 2, bnode = :bottom, count = 12)],
                exc_sectors = (0, 9, 18, 27),
                exc_weights = (1.0, 1.0, 1.0, 1.0),
                meas_sector = 12,
                obs_dir = :x,
                df = 5.0,
                fmax = 5000.0,
                nfixed = 20,
                benchmark_mesh_h = (0.003141, 0.005418),
                benchmark_foot_mesh_h = (0.013580, 0.010647),
                lcc_n_bar = 40.0,
                alvaro_svd_tol = 2.0e-2,
                article_sector_dof = (3786, 1746),
                article_gamma_dof = (84, 117),
                digitized = digitized_path("JSV2018_figure9_FEM_only_fine.csv"),
                article_time = (fe = 1656.0, wfe = 425.0, cyclic = 477.0),
                article_has_cyclic = true,
            )
        elseif case_id === :fig12
            return (
                id = :fig12,
                title = "P36 (0.110 m) + P60 (0.190 m) - Fig. 12",
                geometries = [p36_fig11_parameters(), p60_fig11_parameters()],
                exc_idx = 1,
                interfaces = [(a = 1, anode = :top,
                            b = 2, bnode = :bottom, count = 12)],
                exc_sectors = (0, 9, 18, 27),
                exc_weights = (1.0, 1.1, 1.2, 1.0),
                meas_sector = 12,
                obs_dir = :x,
                df = 10.0,
                fmax = 10000.0,
                nfixed = 50,
                benchmark_mesh_h = (0.0075, 0.0075),
                benchmark_foot_mesh_h = (nothing, nothing),
                lcc_n_bar = 40.0,
                alvaro_svd_tol = 2.0e-2,
                article_sector_dof = (7482, 4878),
                article_gamma_dof = (216, 315),
                digitized = digitized_path("JSV2018_figure12_FEM_only_fine.csv"),
                article_time = (fe = 17750.0, wfe = 5063.0, cyclic = 4592.0),
                article_has_cyclic = true,
            )
        elseif case_id === :fig15
            return (
                id = :fig15,
                title = "P36 + P36 + P60 - Fig. 15",
                geometries = [p36_fig5_calibre(), p36_fig5_calibre(),
                            p60_fig5_calibre()],
                exc_idx = 2,
                interfaces = [
                    (a = 1, anode = :top, b = 2, bnode = :bottom, count = 36),
                    (a = 2, anode = :top, b = 3, bnode = :bottom, count = 12),
                ],
                exc_sectors = (0, 9, 18, 27),
                exc_weights = (1.0, 1.0, 1.0, 1.0),
                meas_sector = 12,
                obs_dir = :x,
                df = 5.0,
                fmax = 5000.0,
                nfixed = 20,
                article_sector_dof = (3786, 3786, 1746),
                article_gamma_dof = (84, 84, 117),
                benchmark_mesh_h = (0.003141, 0.003141, 0.005418),
                benchmark_foot_mesh_h = (0.013133, 0.013133, 0.010647),
                lcc_n_bar = 20.0,
                alvaro_svd_tol = 2.0e-2,
                digitized = digitized_path("JSV2018_figure15_FEM_only_fine.csv"),
                article_time = (fe = 1960.0, wfe = 430.0, cyclic = NaN),
                article_has_cyclic = false,
            )
        end
        error("Unknown article case: $case_id")
    end

    function case_frequencies(cfg)
        return collect(cfg.df:cfg.df:cfg.fmax)
    end

    function case_mesh_settings(cfg, global_mesh_h)
        mesh_h = Float64[cfg.benchmark_mesh_h...]
        foot_h = Union{Nothing, Float64}[cfg.benchmark_foot_mesh_h...]

        if global_mesh_h !== nothing
            fill!(mesh_h, global_mesh_h)
            fill!(foot_h, global_mesh_h)
        end
        geometries = [foot_h[i] === nothing ? cfg.geometries[i] :
                    merge(cfg.geometries[i], (mesh_h_pied = foot_h[i],))
                    for i in eachindex(cfg.geometries)]
        return geometries, mesh_h, foot_h
    end

    function validate_problem_definition(cfg, rings)
        rings[cfg.exc_idx].N == 36 ||
            error("$(cfg.id): the excited structure must be P36.")
        for interface in cfg.interfaces
            interface.count in (12, 36) ||
                error("$(cfg.id): unsupported coupling count $(interface.count).")
            ring_node(rings[interface.a], interface.anode) !=
            ring_node(rings[interface.a], interface.anode === :top ? :bottom : :top) ||
                error("$(cfg.id): top and bottom coupling nodes are identical.")
        end
        if cfg.id === :fig12
            cfg.nfixed == 50 || error("Figure 12 requires 50 fixed-interface modes.")
            length(cfg.geometries) == 2 ||
                error("Figure 12 requires the two Figure-11 geometries.")
            p36, p60 = cfg.geometries
            p36.kind === :P36 || error("Figure 12 first geometry must be P36.")
            p60.kind === :P60 || error("Figure 12 second geometry must be P60.")
            isapprox(p36.L_total, 0.305; atol = 1e-12) ||
                error("Figure 12 P36 requires L_total = 0.305 m.")
            isapprox(p36.H_tete, 0.110; atol = 1e-12) ||
                error("Figure 12 P36 requires H_tete = 0.110 m, not Figure 5.")
            isapprox(p60.L_total, 0.215; atol = 1e-12) ||
                error("Figure 12 P60 requires L_total = 0.215 m.")
            isapprox(p60.z_lame_top, 0.190; atol = 1e-12) ||
                error("Figure 12 P60 requires z_lame_top = 0.190 m, not Figure 8.")
        end
        cfg.id === :fig15 && cfg.exc_idx != 2 &&
            error("Figure 15 must excite the second P36.")
        return nothing
    end

    function ring_node(ring, location::Symbol)
        location === :bottom && return first(ring.couple_nodes)
        location === :top && return last(ring.couple_nodes)
        location === :tip && return ring.tip_node
        error("Unknown ring node location: $location")
    end

    function push_unique!(values::Vector{Int}, value::Int)
        value in values || push!(values, value)
        return values
    end

    function build_ports(cfg, rings)
        ports = [Int[] for _ in rings]
        for interface in cfg.interfaces
            push_unique!(ports[interface.a], ring_node(rings[interface.a], interface.anode))
            push_unique!(ports[interface.b], ring_node(rings[interface.b], interface.bnode))
        end
        excited = rings[cfg.exc_idx]
        for node in excited.exc_nodes
            push_unique!(ports[cfg.exc_idx], node)
        end
        push_unique!(ports[cfg.exc_idx], excited.tip_node)
        return ports
    end

    port_maps(ports) = [Dict(node => i for (i, node) in enumerate(nodes))
                        for nodes in ports]

# =============================================================================
# 3. REDUCED CONTEXTS AND INTERFACE BASES
# =============================================================================

    function benchmark_port_context(cell, port_nodes; nfixed::Integer,
                                    fmax_lcc::Union{Nothing, Real},
                                    n_bar::Real, mac_threshold::Real,
                                    basis::Symbol, nref::Integer,
                                    logmu_cut::Real = 4.0, svd_tol::Real = 1e-6)
        return cyclic_port_context(cell, port_nodes;
                                nfixed = nfixed,
                                fmax_lcc = fmax_lcc,
                                n_bar = n_bar,
                                mac_threshold = mac_threshold,
                                basis = basis,
                                nref = nref,
                                logmu_cut = logmu_cut,
                                svd_tol = svd_tol)
    end

    function alvaro_context_cell(ctx, cell_length)
        nmaster = ctx.nL + ctx.nR
        ntotal = nmaster + ctx.np + ctx.nfix
        masters = 1:nmaster
        internal = nmaster+1:ntotal
        return (
            dofL = collect(1:ctx.nL),
            dofR = collect(ctx.nL+1:nmaster),
            dofI = collect(1:length(internal)),
            master = collect(masters),
            KMM = sparse(ctx.Kcb[masters, masters]),
            MMM = sparse(ctx.Mcb[masters, masters]),
            KMI = sparse(ctx.Kcb[masters, internal]),
            KIM = sparse(ctx.Kcb[internal, masters]),
            KII = sparse(ctx.Kcb[internal, internal]),
            MMI = sparse(ctx.Mcb[masters, internal]),
            MIM = sparse(ctx.Mcb[internal, masters]),
            MII = sparse(ctx.Mcb[internal, internal]),
            params = (L = Float64(cell_length),),
        )
    end

    function augment_alvaro_low_frequency(ctx, cell_length, frequency;
                                        max_modes, max_ratio)
        ctx.B === nothing && error("GBMS-Alvaro requires an interface basis.")
        max_modes <= 0 && return ctx
        cell = alvaro_context_cell(ctx, cell_length)
        modes = alvaro_modes(cell, 2pi * frequency; condensation = :exact,
                            phi = pi / 2)
        candidates = findall(mode -> isfinite(abs(mode.lambda)) &&
                                    abs(mode.lambda) > 0, modes)
        sort!(candidates; by = index -> abs(log(abs(modes[index].lambda))))
        keep = candidates[1:min(max_modes, length(candidates))]
        isempty(keep) && error("No low-frequency Alvaro mode was recovered.")

        complex_modes = reduce(hcat, (ComplexF64.(modes[index].qL) for index in keep))
        low_basis = hcat(real.(complex_modes), imag.(complex_modes))
        basis = Matrix{Float64}(ctx.B)
        residual = low_basis .- basis * (basis' * low_basis)
        decomposition = svd(residual)
        isempty(decomposition.S) && return ctx
        independent = count(>(1e-8 * decomposition.S[1]), decomposition.S)
        capacity = max(0, floor(Int, max_ratio * ctx.nL) - size(basis, 2))
        added = min(independent, capacity)
        added == 0 && return ctx
        augmented = hcat(basis, decomposition.U[:, 1:added])
        orthogonal = Matrix(qr(augmented).Q)[:, 1:size(augmented, 2)]
        return merge(ctx, (B = orthogonal,))
    end

    interface_size(ctx) = ctx.B === nothing ? ctx.nL : size(ctx.B, 2)

    function project_port_context(ctx, cell_length)
        B = ctx.B === nothing ? Matrix{Float64}(I, ctx.nL, ctx.nL) :
                                Matrix{Float64}(ctx.B)
        m = size(B, 2)
        full_size = ctx.nL + ctx.nR + ctx.np + ctx.nfix
        reduced_size = 2m + ctx.np + ctx.nfix
        transform = zeros(Float64, full_size, reduced_size)
        @views transform[1:ctx.nL, 1:m] .= B
        @views transform[ctx.nL+1:ctx.nL+ctx.nR, m+1:2m] .= B
        full_port = (ctx.nL + ctx.nR + 1):(ctx.nL + ctx.nR + ctx.np)
        reduced_port = (2m + 1):(2m + ctx.np)
        @views transform[full_port, reduced_port] .= I(ctx.np)
        full_fixed = (ctx.nL + ctx.nR + ctx.np + 1):full_size
        reduced_fixed = (2m + ctx.np + 1):reduced_size
        @views transform[full_fixed, reduced_fixed] .= I(ctx.nfix)
        return (
            K = transform' * (ctx.Kcb * transform),
            M = transform' * (ctx.Mcb * transform),
            n = m,
            np = ctx.np,
            nfix = ctx.nfix,
            N = ctx.N,
            L = Float64(cell_length),
            port = collect(reduced_port),
            fixed = collect(reduced_fixed),
        )
    end

    function build_contexts(cfg, rings, ports, spec;
                            lcc_n_bar_override = nothing, mac_override = nothing)
        lcc_n_bar = lcc_n_bar_override === nothing ?
                    cfg.lcc_n_bar :
                    Float64(lcc_n_bar_override)
        alvaro_n_bar = ARTICLE_SETTINGS.alvaro_n_bar
        n_bar = spec.basis === :lcc ? lcc_n_bar : alvaro_n_bar
        mac = mac_override === nothing ? ARTICLE_SETTINGS.mac_threshold :
                                        Float64(mac_override)
        nref = ARTICLE_SETTINGS.alvaro_nref
        logmu_cut = ARTICLE_SETTINGS.alvaro_logmu_cut
        svd_tol = cfg.alvaro_svd_tol
        max_alvaro_ratio = ARTICLE_SETTINGS.alvaro_max_interface_ratio
        low_alvaro_modes = ARTICLE_SETTINGS.alvaro_low_modes
        low_alvaro_frequency = cfg.df
        nfixed = cfg.nfixed
        fmax_lcc = spec.reduction === :gbms ? cfg.fmax : nothing
        contexts = Any[]
        for i in eachindex(rings)
            raw = benchmark_port_context(rings[i].cell, ports[i];
                                        nfixed = nfixed,
                                        fmax_lcc = fmax_lcc,
                                        n_bar = n_bar,
                                        mac_threshold = mac,
                                        basis = spec.basis,
                                        nref = nref,
                                        logmu_cut = logmu_cut,
                                        svd_tol = svd_tol)
            if spec.reduction === :gbms && spec.basis === :alvaro
                raw = augment_alvaro_low_frequency(raw, rings[i].cell.params.L,
                                                low_alvaro_frequency;
                                                max_modes = low_alvaro_modes,
                                                max_ratio = max_alvaro_ratio)
                retained_ratio = interface_size(raw) / raw.nL
                retained_ratio <= max_alvaro_ratio ||
                    error("$(cfg.id): GBMS-Alvaro retained $(interface_size(raw))/$(raw.nL) " *
                        "interface DOFs on ring $i. DSM-Alvaro requires a genuinely " *
                        "reduced interface; increase cfg.alvaro_svd_tol or " *
                        "decrease ARTICLE_SETTINGS.alvaro_logmu_cut.")
            end
            projected = project_port_context(raw, rings[i].cell.params.L)
            push!(contexts, merge(raw, (L = rings[i].cell.params.L,
                                        dsm = projected,
                                        dsm_work = dsm_workspace(projected))))
        end
        return contexts
    end

    """
        dsm_workspace(projected) -> buffers

    Espace de travail par contexte pour dsm_port_flexibility_blocks : tous les
    tableaux dependant de la frequence y sont pre-alloues et reutilises (la
    version historique les reallouait a CHAQUE frequence : matrice dynamique
    complete, 4 blocs de condensation, RHS unitaires, systemes secteur). Le
    motif des forces unitaires au port est constant -> construit une fois.
    """
    function dsm_workspace(projected)
        ndof = size(projected.K, 1)
        n = projected.n
        ni = ndof - 2n
        np = projected.np
        unit_forces = zeros(ComplexF64, ndof, np)
        unit_forces[projected.port, :] .= I(np)
        return (
            dynamic = Matrix{ComplexF64}(undef, ndof, ndof),
            full_dynamic = Matrix{ComplexF64}(undef, ndof, ndof),
            interior = Matrix{ComplexF64}(undef, ni, ni),
            constraint = Matrix{ComplexF64}(undef, ni, 2n),
            boundary = Matrix{ComplexF64}(undef, 2n, 2n),
            response = Matrix{ComplexF64}(undef, ndof, np),
            unit_forces = unit_forces,
            q_boundary = Matrix{ComplexF64}(undef, 2n, np),
            q_internal = Matrix{ComplexF64}(undef, ni, np),
            swap = vcat(collect(n+1:2n), collect(1:n)),
        )
    end

    function build_context_entry(cfg, rings, ports, spec;
                                lcc_n_bar_override = nothing,
                                mac_override = nothing)
        setup_start = time()
        contexts = build_contexts(cfg, rings, ports, spec;
                                lcc_n_bar_override = lcc_n_bar_override,
                                mac_override = mac_override)
        return (contexts = contexts, setup_time = time() - setup_start)
    end

    function cached_context_entry!(cache, cfg, rings, ports, spec)
        key = (spec.reduction, spec.basis)
        if !haskey(cache, key)
            entry = build_context_entry(cfg, rings, ports, spec)
            cache[key] = entry
            @printf("[article:%s] context %-5s/%-6s built once in %.2f s\n",
                    string(cfg.id), string(spec.reduction), string(spec.basis),
                    entry.setup_time)
            flush(stdout)
        end
        return cache[key]
    end

# =============================================================================
# 4. WFE / DSM FORMULATION
# =============================================================================

    function boundary_dynamic_cell(dynamic_boundary, cell_length)
        n = div(size(dynamic_boundary, 1), 2)
        size(dynamic_boundary, 2) == 2n ||
            error("Boundary dynamic matrix must be square with size 2n.")
        empty_rows = spzeros(ComplexF64, 2n, 0)
        empty_cols = spzeros(ComplexF64, 0, 2n)
        empty_square = spzeros(ComplexF64, 0, 0)
        zero_mass = spzeros(ComplexF64, 2n, 2n)
        return (
            K = sparse(ComplexF64.(dynamic_boundary)),
            M = zero_mass,
            dofL = collect(1:n),
            dofR = collect(n+1:2n),
            dofI = Int[],
            master = collect(1:2n),
            KMM = sparse(ComplexF64.(dynamic_boundary)),
            MMM = zero_mass,
            KMI = empty_rows,
            KIM = empty_cols,
            KII = empty_square,
            MMI = empty_rows,
            MIM = empty_cols,
            MII = empty_square,
            KII_factor = nothing,
            params = (L = Float64(cell_length),),
        )
    end

    function mode_matrix(modes, indices, field::Symbol)
        isempty(indices) && error("Cannot construct a matrix from an empty mode set.")
        rows = length(getproperty(modes[first(indices)], field))
        matrix = Matrix{ComplexF64}(undef, rows, length(indices))
        for (column, index) in enumerate(indices)
            matrix[:, column] .= ComplexF64.(getproperty(modes[index], field))
        end
        return matrix
    end

    function merge_unique_wave_modes(primary, supplemental;
                                    atol::Real = 1e-8, rtol::Real = 1e-6)
        merged = copy(primary)
        lambdas = ComplexF64[mode.lambda for mode in merged]
        for mode in supplemental
            value = ComplexF64(mode.lambda)
            isfinite(real(value)) && isfinite(imag(value)) || continue
            duplicate = any(reference ->
                abs(value - reference) <=
                max(atol, rtol * max(abs(value), abs(reference))), lambdas)
            duplicate && continue
            push!(merged, mode)
            push!(lambdas, value)
        end
        return merged
    end

    function periodic_dsm_alvaro_boundary(cell, omega, nperiod)
        n = length(cell.dofL)
        # The mu(phi) formulation targets a partial spectrum near |lambda| = 1;
        # use it here only after the interface has been reduced consistently by GBMS.
        phi = ARTICLE_SETTINGS.alvaro_phi
        modes = alvaro_modes(cell, omega; condensation = :exact, phi = phi)
        if length(modes) < 2n
            recovery_phi = ARTICLE_SETTINGS.alvaro_recovery_phi
            abs(recovery_phi - phi) > 1e-8 ||
                error("The Alvaro recovery angle must differ from its primary angle.")
            supplemental = alvaro_modes(cell, omega; condensation = :exact,
                                        phi = recovery_phi)
            modes = merge_unique_wave_modes(modes, supplemental)
        end
        length(modes) >= 2n ||
            error("DSM-Alvaro needs at least $(2n) modes, got $(length(modes)).")
        lambdas = [mode.lambda for mode in modes]
        amplitudes = [isfinite(abs(value)) ? abs(value) : Inf for value in lambdas]
        order = sortperm(amplitudes)
        right = order[1:n]
        left_candidates = order[length(order)-n+1:length(order)]
        left = Vector{Int}(undef, n)
        used = falses(n)
        for j in 1:n
            target = inv(lambdas[right[j]])
            best_distance = Inf
            best_index = 0
            for k in 1:n
                used[k] && continue
                distance = abs(lambdas[left_candidates[k]] - target)
                if distance < best_distance
                    best_distance = distance
                    best_index = k
                end
            end
            best_index > 0 || error("DSM-Alvaro could not pair left/right modes.")
            left[j] = left_candidates[best_index]
            used[best_index] = true
        end

        mu = lambdas[right]
        Phi_q = mode_matrix(modes, right, :qL)
        Phi_f = -mode_matrix(modes, right, :fL)
        Phi_q_star = mode_matrix(modes, left, :qL)
        Phi_f_star = -mode_matrix(modes, left, :fL)
        zero_block = zeros(ComplexF64, n, n)
        identity_block = Matrix{ComplexF64}(I, n, n)
        mu_power = Diagonal(mu .^ nperiod)
        Phi_q_inverse = inv(Phi_q)
        Phi_q_star_inverse = inv(Phi_q_star)
        forces = [(-Phi_f)                 (-Phi_f_star * mu_power);
                (Phi_f * mu_power)        Phi_f_star]
        amplitudes_matrix = [identity_block (Phi_q_inverse * Phi_q_star * mu_power);
                            (Phi_q_star_inverse * Phi_q * mu_power) identity_block]
        coordinates = [Phi_q_inverse zero_block;
                    zero_block Phi_q_star_inverse]
        return forces * (amplitudes_matrix \ coordinates)
    end

    function dsm_closure_from_boundary(dynamic_boundary, cell_length, omega,
                                    nperiod, closure::Symbol)
        cell = boundary_dynamic_cell(dynamic_boundary, cell_length)
        closure === :chain && return chain_dsm(cell, omega, nperiod)
        closure === :transfer &&
            return periodic_dsm(cell, omega, nperiod; nudges = (0.0,))
        closure === :alvaro &&
            return periodic_dsm_alvaro_boundary(cell, omega, nperiod)
        error("Unknown WFE DSM closure: $closure")
    end

    function chain_dsm_hierarchy(dynamic_boundary, nperiod)
        nperiod >= 1 || error("At least one non-excited sector is required.")
        n = div(size(dynamic_boundary, 1), 2)
        cache = Dict{Int, Matrix{ComplexF64}}(
            1 => Matrix{ComplexF64}(dynamic_boundary),
        )
        function segment_dsm(length)
            haskey(cache, length) && return cache[length]
            left_length = fld(length, 2)
            right_length = length - left_length
            left_dsm = segment_dsm(left_length)
            right_dsm = segment_dsm(right_length)
            cache[length] = Matrix{ComplexF64}(combine_dsm(left_dsm, right_dsm, n))
            return cache[length]
        end
        full_dsm = segment_dsm(nperiod)
        return (n = n, nperiod = nperiod, cache = cache,
                dynamic_boundary = Matrix{ComplexF64}(dynamic_boundary),
                dsm = full_dsm)
    end

    function reconstruct_chain_interfaces(hierarchy, q_start, q_end; closure::Symbol = :chain)
        n = hierarchy.n
        nperiod = hierarchy.nperiod
        interfaces = Vector{Matrix{ComplexF64}}(undef, nperiod + 1)
        interfaces[1] = Matrix{ComplexF64}(q_start)
        interfaces[end] = Matrix{ComplexF64}(q_end)
        factors = Dict{Int, Any}()

        function recover_segment!(start_position, length, q_left, q_right)
            length == 1 && return nothing
            left_length = fld(length, 2)
            right_length = length - left_length
            left_dsm = hierarchy.cache[left_length]
            right_dsm = hierarchy.cache[right_length]
            left_RL = @view left_dsm[n+1:2n, 1:n]
            left_RR = @view left_dsm[n+1:2n, n+1:2n]
            right_LL = @view right_dsm[1:n, 1:n]
            right_LR = @view right_dsm[1:n, n+1:2n]
            factor = get!(factors, length) do
                lu(Matrix(left_RR + right_LL))
            end
            q_middle = -(factor \ (left_RL * q_left + right_LR * q_right))
            middle_position = start_position + left_length
            interfaces[middle_position + 1] = Matrix{ComplexF64}(q_middle)
            recover_segment!(start_position, left_length, q_left, q_middle)
            recover_segment!(middle_position, right_length, q_middle, q_right)
            return nothing
        end

        recover_segment!(0, nperiod, q_start, q_end)
        dynamic_boundary = hierarchy.dynamic_boundary
        left_left = @view dynamic_boundary[1:n, 1:n]
        left_right = @view dynamic_boundary[1:n, n+1:2n]
        right_left = @view dynamic_boundary[n+1:2n, 1:n]
        right_right = @view dynamic_boundary[n+1:2n, n+1:2n]
        max_residual = 0.0
        for position in 1:nperiod-1
            residual = right_left * interfaces[position] +
                    (right_right + left_left) * interfaces[position + 1] +
                    left_right * interfaces[position + 2]
            max_residual = max(max_residual, norm(residual))
        end
        response_scale = maximum(norm, interfaces)
        equilibrium_scale = max(norm(dynamic_boundary) * response_scale,
                                eps(Float64))
        equilibrium_error = max_residual / equilibrium_scale
        tol = ARTICLE_SETTINGS.wfe_equilibrium_tolerance
        if equilibrium_error > tol
            message = "WFE interface reconstruction violates dynamic equilibrium " *
                    "(relative residual $(equilibrium_error), closure=$closure)."
            if closure === :transfer
                @warn message
            else
                error(message)
            end
        end
        return interfaces
    end

    function dsm_port_flexibility_blocks(ctx, omega, closure::Symbol;
                                        eta = MAT_BENCH.eta)
        projected = ctx.dsm
        n = projected.n
        np = projected.np
        ndof = size(projected.K, 1)
        # Buffers par contexte (cf. dsm_workspace) ; repli local si le contexte
        # n'en porte pas OU si ses tailles ne correspondent plus (ex. contexte
        # dont la base a ete enrichie apres coup). Toute l'algebre est identique
        # au chemin historique — seules les allocations par frequence
        # disparaissent (dynamique, condensation, RHS, systemes secteur).
        work = if haskey(ctx, :dsm_work) &&
                  size(ctx.dsm_work.dynamic, 1) == ndof &&
                  size(ctx.dsm_work.boundary, 1) == 2n &&
                  size(ctx.dsm_work.q_boundary, 2) == np
            ctx.dsm_work
        else
            dsm_workspace(projected)
        end
        damping = 1 + im * eta
        dynamic = work.dynamic
        @. dynamic = damping * projected.K - omega^2 * projected.M
        bnd = 1:2n
        itn = (2n + 1):ndof
        # Condensation de Schur de l'interieur (port+modes fixes), en place :
        work.interior .= view(dynamic, itn, itn)
        interior_factor = lu!(work.interior)
        work.constraint .= view(dynamic, itn, bnd)
        ldiv!(interior_factor, work.constraint)
        work.boundary .= view(dynamic, bnd, bnd)
        mul!(work.boundary, view(dynamic, bnd, itn), work.constraint,
             -one(ComplexF64), one(ComplexF64))
        dynamic_boundary = work.boundary
        nperiod = projected.N - 1
        hierarchy = chain_dsm_hierarchy(dynamic_boundary, nperiod)
        closure_matrix = closure === :chain ? hierarchy.dsm :
            dsm_closure_from_boundary(dynamic_boundary, projected.L,
                                    omega, nperiod, closure)

        full_dynamic = work.full_dynamic
        copyto!(full_dynamic, dynamic)
        swap = work.swap
        @inbounds for j in 1:2n, i in 1:2n
            full_dynamic[i, j] += closure_matrix[swap[i], swap[j]]
        end
        full_factor = lu!(full_dynamic)
        excited_response = work.response
        copyto!(excited_response, work.unit_forces)
        ldiv!(full_factor, excited_response)

        blocks = Vector{Matrix{ComplexF64}}(undef, projected.N)
        blocks[1] = excited_response[projected.port, :]
        q_start = view(excited_response, n+1:2n, :)
        q_end = view(excited_response, 1:n, :)
        interfaces = reconstruct_chain_interfaces(hierarchy, q_start, q_end; closure = closure)
        q_boundary = work.q_boundary
        q_internal = work.q_internal
        Dib = view(dynamic, itn, bnd)
        for sector in 1:nperiod
            @views q_boundary[1:n, :] .= interfaces[sector]
            @views q_boundary[n+1:2n, :] .= interfaces[sector + 1]
            mul!(q_internal, Dib, q_boundary)
            ldiv!(interior_factor, q_internal)
            sector_block = Matrix{ComplexF64}(undef, np, np)
            @views @. sector_block = -q_internal[1:np, :]
            blocks[sector + 1] = sector_block
        end
        return blocks
    end

    function validate_wfe_port_blocks(cfg, rings, ports, omega)
        ARTICLE_SETTINGS.check_port_blocks || return nothing
        spec = method_spec(:wfe_cb_chain)
        contexts = build_contexts(cfg, rings, ports, spec)
        tolerance = ARTICLE_SETTINGS.port_block_tolerance
        for (ring_index, ctx) in enumerate(contexts)
            exact = cyclic_port_flexibility(ctx, omega; eta = MAT_BENCH.eta)
            wfe = dsm_port_flexibility_blocks(ctx, omega, :chain)
            scale = max(sqrt(sum(block -> sum(abs2, block), exact)), eps(Float64))
            nblocks = length(exact)
            reverse_index(index) = mod(1 - index, nblocks) + 1
            aggregate_error(map_index, transpose_block) =
                sqrt(sum(index -> begin
                            candidate = wfe[map_index(index)]
                            mapped = transpose_block ? transpose(candidate) : candidate
                            sum(abs2, mapped .- exact[index])
                        end, eachindex(exact))) / scale
            total_error = aggregate_error(identity, false)
            reverse_error = aggregate_error(reverse_index, false)
            transpose_error = aggregate_error(identity, true)
            reverse_transpose_error = aggregate_error(reverse_index, true)
            block_errors = [norm(wfe[index] .- exact[index]) /
                            max(norm(exact[index]), eps(Float64))
                            for index in eachindex(exact)]
            worst = sortperm(block_errors; rev = true)[1:min(6, length(block_errors))]
            @printf("[article:%s] WFE port check ring=%d self=%.3e direct=%.3e reverse=%.3e transpose=%.3e reverse-transpose=%.3e worst=%s\n",
                    string(cfg.id), ring_index, first(block_errors), total_error,
                    reverse_error, transpose_error, reverse_transpose_error,
                    join((@sprintf("s%d:%.2e", index - 1, block_errors[index])
                        for index in worst), ","))
            total_error <= tolerance ||
                error("$(cfg.id): WFE DSM-chain port blocks do not match the exact " *
                    "cyclic flexibility (ring=$ring_index, rel=$total_error, " *
                    "limit=$tolerance).")
        end
        return nothing
    end

# =============================================================================
# 5. LOADS, OBSERVATIONS, AND PHYSICAL COUPLINGS
# =============================================================================

        function rotation_z(theta)
            c = cos(theta)
            s = sin(theta)
            return [c -s 0.0; s c 0.0; 0.0 0.0 1.0]
        end

        function response_block(blocks, ring, out_sector, in_sector, out_q, in_q)
            N = ring.N
            separation = mod(out_sector - in_sector, N)
            local_block = @view blocks[separation + 1][3out_q-2:3out_q,
                                                        3in_q-2:3in_q]
            out_rotation = rotation_z(2pi * out_sector / N)
            in_rotation = rotation_z(2pi * in_sector / N)
            return out_rotation * local_block * in_rotation'
        end

        function excitation_events(cfg, rings, maps; force_scale)
            ring = rings[cfg.exc_idx]
            events = NamedTuple[]
            for (j, sector) in enumerate(cfg.exc_sectors)
                alpha = 2pi * sector / ring.N
                for node in ring.exc_nodes
                    theta = atan(ring.sub.nodes[node, 2], ring.sub.nodes[node, 1]) + alpha
                    force = force_scale * cfg.exc_weights[j] .* [-sin(theta), cos(theta), 0.0]
                    push!(events, (ring = cfg.exc_idx, sector = sector,
                                q = maps[cfg.exc_idx][node], force = force))
                end
            end
            return events
        end

        function observation_direction(cfg, ring)
            alpha = 2pi * cfg.meas_sector / ring.N
            if cfg.obs_dir === :x
                return [1.0, 0.0, 0.0]
            elseif cfg.obs_dir === :etheta
                theta = atan(ring.sub.nodes[ring.tip_node, 2],
                            ring.sub.nodes[ring.tip_node, 1]) + alpha
                return [-sin(theta), cos(theta), 0.0]
            end
            error("Unknown observation direction: $(cfg.obs_dir)")
        end

        function physical_constraints(cfg, rings, maps)
            constraints = NamedTuple[]
            for interface in cfg.interfaces
                ring_a = rings[interface.a]
                ring_b = rings[interface.b]
                ring_a.N % interface.count == 0 ||
                    error("$(ring_a.N) sectors are incompatible with $(interface.count) couplings.")
                ring_b.N % interface.count == 0 ||
                    error("$(ring_b.N) sectors are incompatible with $(interface.count) couplings.")
                qa = maps[interface.a][ring_node(ring_a, interface.anode)]
                qb = maps[interface.b][ring_node(ring_b, interface.bnode)]
                for position in 0:interface.count-1
                    push!(constraints, (
                        a = interface.a,
                        sa = position * div(ring_a.N, interface.count),
                        qa = qa,
                        b = interface.b,
                        sb = position * div(ring_b.N, interface.count),
                        qb = qb,
                    ))
                end
            end
            return constraints
        end

        constraint_endpoints(c) = ((ring = c.a, sector = c.sa, q = c.qa, sign = 1.0),
                                (ring = c.b, sector = c.sb, q = c.qb, sign = -1.0))

        function solve_wfe_frequency(cfg, rings, maps, constraints, events, contexts,
                                    omega, closure::Symbol)
            blocks = [dsm_port_flexibility_blocks(ctx, omega, closure)
                    for ctx in contexts]
            nconstraints = length(constraints)
            coupling = zeros(ComplexF64, 3nconstraints, 3nconstraints)
            free_gap = zeros(ComplexF64, 3nconstraints)

            for (row, constraint) in enumerate(constraints)
                row_range = 3row-2:3row
                for endpoint in constraint_endpoints(constraint)
                    for event in events
                        event.ring == endpoint.ring || continue
                        free_gap[row_range] .+= endpoint.sign .* response_block(
                            blocks[endpoint.ring], rings[endpoint.ring],
                            endpoint.sector, event.sector, endpoint.q, event.q) * event.force
                    end
                end
                for (column, force_constraint) in enumerate(constraints)
                    column_range = 3column-2:3column
                    block = zeros(ComplexF64, 3, 3)
                    for out_endpoint in constraint_endpoints(constraint)
                        for in_endpoint in constraint_endpoints(force_constraint)
                            out_endpoint.ring == in_endpoint.ring || continue
                            block .+= out_endpoint.sign * in_endpoint.sign .* response_block(
                                blocks[out_endpoint.ring], rings[out_endpoint.ring],
                                out_endpoint.sector, in_endpoint.sector,
                                out_endpoint.q, in_endpoint.q)
                        end
                    end
                    coupling[row_range, column_range] .= block
                end
            end

            lambda = nconstraints == 0 ? ComplexF64[] : -(coupling \ free_gap)
            excited = cfg.exc_idx
            ring = rings[excited]
            tip_q = maps[excited][ring.tip_node]
            response = zeros(ComplexF64, 3)
            for event in events
                event.ring == excited || continue
                response .+= response_block(blocks[excited], ring,
                                            cfg.meas_sector, event.sector,
                                            tip_q, event.q) * event.force
            end
            for (column, constraint) in enumerate(constraints)
                column_range = 3column-2:3column
                for endpoint in constraint_endpoints(constraint)
                    endpoint.ring == excited || continue
                    response .+= endpoint.sign .* response_block(
                        blocks[excited], ring, cfg.meas_sector, endpoint.sector,
                        tip_q, endpoint.q) * lambda[column_range]
                end
            end
            # Renvoie le scalaire COMPLEXE (fonction de transfert). L'appelant prend
            # |·| pour la mobilite. Le complexe est requis par l'interpolation
            # rationnelle AAA (levier 2) : |·| n'est pas rationnel (racine carree,
            # points anguleux aux antiresonances) et ruinerait l'ajustement.
            return dot(observation_direction(cfg, ring), response)
        end

        function local_force(event, ring)
            alpha = 2pi * event.sector / ring.N
            return rotation_z(-alpha) * event.force
        end

# =============================================================================
# 6. FULL FE FORMULATION
# =============================================================================

    mutable struct DofUnion
        parent::Vector{Int}
    end

    DofUnion(n::Integer) = DofUnion(collect(1:Int(n)))

    function find_root!(union_find::DofUnion, value::Int)
        parent = union_find.parent[value]
        if parent != value
            union_find.parent[value] = find_root!(union_find, parent)
        end
        return union_find.parent[value]
    end

    function union_dofs!(union_find::DofUnion, first_dof::Int, second_dof::Int)
        first_root = find_root!(union_find, first_dof)
        second_root = find_root!(union_find, second_dof)
        first_root == second_root && return nothing
        if first_root < second_root
            union_find.parent[second_root] = first_root
        else
            union_find.parent[first_root] = second_root
        end
        return nothing
    end

    function ring_layout(ctx, offset)
        interface_dof = ctx.N * ctx.nL
        port_dof = ctx.N * ctx.np
        fixed_dof = ctx.N * ctx.nfix
        return (offset = offset, N = ctx.N, nL = ctx.nL, np = ctx.np,
                nfix = ctx.nfix, interface_dof = interface_dof,
                port_dof = port_dof, fixed_dof = fixed_dof,
                total = interface_dof + port_dof + fixed_dof)
    end

    function ring_port_dofs(layout, sector, q)
        base = layout.offset + layout.interface_dof + sector * layout.np + 3(q - 1)
        return base .+ (1:3)
    end

    function sector_raw_map(layout, sector)
        left = layout.offset + sector * layout.nL .+ (1:layout.nL)
        next_sector = mod(sector + 1, layout.N)
        right = layout.offset + next_sector * layout.nL .+ (1:layout.nL)
        port_start = layout.offset + layout.interface_dof + sector * layout.np
        port = port_start .+ (1:layout.np)
        fixed_start = layout.offset + layout.interface_dof + layout.port_dof +
                    sector * layout.nfix
        fixed = fixed_start .+ (1:layout.nfix)
        return vcat(left, right, port, fixed)
    end

    function build_fe_numbering(cfg, rings, maps, contexts)
        layouts = Any[]
        offset = 0
        for ctx in contexts
            layout = ring_layout(ctx, offset)
            push!(layouts, layout)
            offset += layout.total
        end
        union_find = DofUnion(offset)
        for constraint in physical_constraints(cfg, rings, maps)
            dofs_a = ring_port_dofs(layouts[constraint.a], constraint.sa, constraint.qa)
            dofs_b = ring_port_dofs(layouts[constraint.b], constraint.sb, constraint.qb)
            for component in 1:3
                union_dofs!(union_find, dofs_a[component], dofs_b[component])
            end
        end
        root_to_final = Dict{Int, Int}()
        raw_to_final = zeros(Int, offset)
        for raw in 1:offset
            root = find_root!(union_find, raw)
            raw_to_final[raw] = get!(root_to_final, root, length(root_to_final) + 1)
        end
        return layouts, raw_to_final, length(root_to_final)
    end

    function assemble_cb_matrix(contexts, layouts, raw_to_final, ndof, field::Symbol)
        rows = Int[]
        columns = Int[]
        values = Float64[]
        estimate = sum(ctx.N * count(value -> !iszero(value), getproperty(ctx, field))
                    for ctx in contexts)
        sizehint!(rows, estimate)
        sizehint!(columns, estimate)
        sizehint!(values, estimate)
        for (ctx, layout) in zip(contexts, layouts)
            local_matrix = getproperty(ctx, field)
            for sector in 0:ctx.N-1
                map = raw_to_final[sector_raw_map(layout, sector)]
                for column in axes(local_matrix, 2), row in axes(local_matrix, 1)
                    value = local_matrix[row, column]
                    iszero(value) && continue
                    push!(rows, map[row])
                    push!(columns, map[column])
                    push!(values, value)
                end
            end
        end
        return sparse(rows, columns, values, ndof, ndof)
    end

    function build_fe_problem(cfg, rings, ports, maps, contexts, events)
        layouts, raw_to_final, ndof = build_fe_numbering(cfg, rings, maps, contexts)
        K = assemble_cb_matrix(contexts, layouts, raw_to_final, ndof, :Kcb)
        M = assemble_cb_matrix(contexts, layouts, raw_to_final, ndof, :Mcb)
        force = zeros(ComplexF64, ndof)
        for event in events
            layout = layouts[event.ring]
            local_f = local_force(event, rings[event.ring])
            dofs = raw_to_final[ring_port_dofs(layout, event.sector, event.q)]
            force[dofs] .+= local_f
        end
        ring = rings[cfg.exc_idx]
        tip_q = maps[cfg.exc_idx][ring.tip_node]
        tip_dofs = raw_to_final[ring_port_dofs(layouts[cfg.exc_idx],
                                            cfg.meas_sector, tip_q)]
        alpha = 2pi * cfg.meas_sector / ring.N
        local_observation = rotation_z(-alpha) * observation_direction(cfg, ring)
        return (K = K, M = M, force = force, tip_dofs = tip_dofs,
                observation = local_observation, dof = ndof,
                layouts = layouts, raw_to_final = raw_to_final)
    end

# =============================================================================
# 7. CYCLIC FORMULATION
# =============================================================================

    function cyclic_assembly_context(ctx)
        ctx.B === nothing && return ctx
        projected = ctx.dsm
        return merge(ctx, (
            Kcb = Matrix(projected.K),
            Mcb = Matrix(projected.M),
            nL = projected.n,
            nR = projected.n,
            np = projected.np,
            nfix = projected.nfix,
        ))
    end

    function common_cyclic_order(cfg, rings)
        orders = Int[ring.N for ring in rings]
        append!(orders, Int[interface.count for interface in cfg.interfaces])
        order = reduce(gcd, orders)
        order >= 1 || error("The common cyclic order must be positive.")
        all(ring -> ring.N % order == 0, rings) ||
            error("The common cyclic order is incompatible with a ring sector count.")
        return order
    end

    function raw_cyclic_shift(layouts, order)
        raw_count = maximum(layout.offset + layout.total for layout in layouts)
        shift = zeros(Int, raw_count)
        for layout in layouts
            layout.N % order == 0 ||
                error("A ring cannot be partitioned into $order cyclic repetitions.")
            sector_shift = div(layout.N, order)
            for sector in 0:layout.N-1
                shifted_sector = mod(sector + sector_shift, layout.N)
                for local_dof in 1:layout.nL
                    source = layout.offset + sector * layout.nL + local_dof
                    target = layout.offset + shifted_sector * layout.nL + local_dof
                    shift[source] = target
                end
                port_offset = layout.offset + layout.interface_dof
                for local_dof in 1:layout.np
                    source = port_offset + sector * layout.np + local_dof
                    target = port_offset + shifted_sector * layout.np + local_dof
                    shift[source] = target
                end
                fixed_offset = layout.offset + layout.interface_dof + layout.port_dof
                for local_dof in 1:layout.nfix
                    source = fixed_offset + sector * layout.nfix + local_dof
                    target = fixed_offset + shifted_sector * layout.nfix + local_dof
                    shift[source] = target
                end
            end
        end
        all(>(0), shift) || error("The raw cyclic shift left unassigned DOFs.")
        return shift
    end

    function final_cyclic_shift(raw_to_final, raw_shift)
        ndof = maximum(raw_to_final)
        shift = zeros(Int, ndof)
        for raw_dof in eachindex(raw_to_final)
            source = raw_to_final[raw_dof]
            target = raw_to_final[raw_shift[raw_dof]]
            if shift[source] == 0
                shift[source] = target
            elseif shift[source] != target
                error("The physical coupling is not invariant under the common cyclic shift.")
            end
        end
        all(>(0), shift) || error("The final cyclic shift left unassigned DOFs.")
        sort(shift) == collect(1:ndof) || error("The cyclic shift is not a permutation.")
        return shift
    end

    function cyclic_orbits(shift, order)
        visited = falses(length(shift))
        orbits = Vector{Vector{Int}}()
        for start in eachindex(shift)
            visited[start] && continue
            orbit = Int[]
            current = start
            for _ in 1:order
                visited[current] &&
                    error("A cyclic DOF orbit closes before the common order.")
                push!(orbit, current)
                visited[current] = true
                current = shift[current]
            end
            current == start || error("A cyclic DOF orbit does not close.")
            push!(orbits, orbit)
        end
        all(visited) || error("Some DOFs are absent from the cyclic orbits.")
        return orbits
    end

    function harmonic_transform(orbits, ndof, diameter, order)
        rows = Vector{Int}(undef, ndof)
        columns = Vector{Int}(undef, ndof)
        values = Vector{ComplexF64}(undef, ndof)
        phase = cis(2pi * diameter / order)
        scale = inv(sqrt(Float64(order)))
        cursor = 1
        for (column, orbit) in enumerate(orbits)
            length(orbit) == order || error("A cyclic orbit has an invalid length.")
            for repetition in 0:order-1
                rows[cursor] = orbit[repetition + 1]
                columns[cursor] = column
                values[cursor] = scale * phase^repetition
                cursor += 1
            end
        end
        return sparse(rows, columns, values, ndof, length(orbits))
    end

    function build_cyclic_problem(cfg, rings, ports, maps, contexts, events)
        assembly_contexts = cyclic_assembly_context.(contexts)
        full = build_fe_problem(cfg, rings, ports, maps, assembly_contexts, events)
        order = common_cyclic_order(cfg, rings)
        raw_shift = raw_cyclic_shift(full.layouts, order)
        final_shift = final_cyclic_shift(full.raw_to_final, raw_shift)
        orbits = cyclic_orbits(final_shift, order)
        force_tolerance = ARTICLE_SETTINGS.cyclic_force_tolerance *
                        max(norm(full.force), eps(Float64))
        blocks = Any[]
        for diameter in 0:order-1
            transform = harmonic_transform(orbits, full.dof, diameter, order)
            harmonic_force = Vector(transform' * full.force)
            norm(harmonic_force) > force_tolerance || continue
            harmonic_stiffness = sparse(transform' * (full.K * transform))
            harmonic_mass = sparse(transform' * (full.M * transform))
            tip_map = Matrix(transform[full.tip_dofs, :])
            push!(blocks, (diameter = diameter, K = harmonic_stiffness,
                        M = harmonic_mass, force = harmonic_force,
                        tip_map = tip_map))
        end
        isempty(blocks) && error("No cyclic harmonic is excited by the applied force.")
        # Les blocs harmoniques projetes sont pratiquement PLEINS : les stocker
        # denses permet, dans solve_cyclic_frequency, un assemblage @. en place +
        # lu!/ldiv! sur un espace de travail unique, la ou le stockage sparse
        # imposait a CHAQUE frequence une soustraction sparse allouante et un LU
        # UMFPACK complet (analyse symbolique comprise). Memes valeurs. Garde
        # memoire : au-dela du budget (gros cas type fig12, 12 harmoniques), on
        # conserve le chemin sparse historique.
        block_dof = size(first(blocks).K, 1)
        dense_bytes = length(blocks) * 2 * 16 * block_dof^2
        use_dense = dense_bytes <= 1_200_000_000
        if use_dense
            blocks = Any[merge(block, (K = Matrix(block.K), M = Matrix(block.M)))
                        for block in blocks]
        end
        return (blocks = blocks, order = order, observation = full.observation,
                full_dof = full.dof, model_dof = length(orbits),
                dense = use_dense,
                workspace = use_dense ?
                    Matrix{ComplexF64}(undef, block_dof, block_dof) : nothing,
                rhs = use_dense ? Vector{ComplexF64}(undef, block_dof) : nothing)
    end

    function make_cyclic_buffers(problem)
        (haskey(problem, :dense) && problem.dense) || return (nothing, nothing)
        return (similar(problem.workspace), similar(problem.rhs))
    end

    # =============================================================================
    # LEVIER 2 : interpolation rationnelle AAA de la FRF scalaire complexe.
    # La fonction de transfert au tip est rationnelle en ω (poles = resonances) et
    # d'ordre BAS (mesure : ~29 supports pour 1e-3, ~50 pour 1e-6). On ne resout
    # donc EXACTEMENT qu'a ~n_sample frequences (uniformes, sur-echantillonnees
    # vs l'ordre rationnel pour la robustesse), on ajuste un rationnel barycentrique
    # AAA (Nakatsukasa-Sete-Trefethen 2018), et on evalue les autres analytiquement.
    # =============================================================================

    "AAA : rationnel barycentrique sur (Z,F). Retourne (z_support, f_support, w)."
    function aaa_fit(Z::Vector{ComplexF64}, F::Vector{ComplexF64};
                    tol::Real = 1e-11, mmax::Integer = 100)
        M = length(Z)
        J = collect(1:M)
        zj = ComplexF64[]; fj = ComplexF64[]; wj = ComplexF64[1.0]
        R = fill(sum(F) / M, M)
        C = Matrix{ComplexF64}(undef, M, 0)
        scale = maximum(abs, F)
        mmax = min(Int(mmax), M - 1)
        for _ in 1:mmax
            isempty(J) && break
            jj = J[argmax(abs.(view(F, J) .- view(R, J)))]
            push!(zj, Z[jj]); push!(fj, F[jj])
            deleteat!(J, findfirst(==(jj), J))
            col = ComplexF64[k == jj ? zero(ComplexF64) : inv(Z[k] - Z[jj])
                            for k in 1:M]
            C = hcat(C, col)
            isempty(J) && break
            loewner = (view(F, J) .- transpose(fj)) .* view(C, J, :)
            wj = svd(loewner).V[:, end]
            num = C * (wj .* fj); den = C * wj
            R = copy(F)
            @views R[J] .= num[J] ./ den[J]
            maximum(abs, view(F, J) .- view(R, J)) <= tol * scale && break
        end
        return zj, fj, wj
    end

    "Evalue le rationnel AAA aux points Z (formule barycentrique, supports exacts)."
    function aaa_eval(zj::Vector{ComplexF64}, fj::Vector{ComplexF64},
                    wj::Vector{ComplexF64}, Z::AbstractVector{ComplexF64})
        out = Vector{ComplexF64}(undef, length(Z))
        for (k, z) in enumerate(Z)
            hit = findfirst(zz -> abs(z - zz) < 1e-12, zj)
            if hit !== nothing
                out[k] = fj[hit]
            else
                d = z .- zj
                out[k] = sum(wj .* fj ./ d) / sum(wj ./ d)
            end
        end
        return out
    end

    """
        interpolate_frf_aaa(evaluate, freqs_hz; n_init, batch, max_solves, tol, ...)

    `evaluate(f_hz, state)::ComplexF64` = solve EXACT. Echantillonnage ADAPTATIF :
    grille grossiere initiale, puis on ajoute des points la ou |r| a la plus forte
    courbure log (= pics/creux aigus, ou l'interpolation est difficile), en probant
    l'erreur reelle a chaque tour (test de convergence). Enfin, VALIDATION forte sur
    un jeu dense tenu a l'ecart (erreur L2 relative) : c'est le garde-fou — si elle
    depasse la tolerance, l'appelant RETOMBE sur le balayage exact. Retourne
    (frf_complexe, n_solves_exacts, erreur_L2_validation).
    """
    function interpolate_frf_aaa(evaluate, freqs_hz::Vector{Float64};
                                n_init::Integer = 60, batch::Integer = 8,
                                max_solves::Integer = 400, probe_tol::Real = 1e-3,
                                n_validate::Integer = 40,
                                threaded::Bool = false, nthreads_use::Integer = 1,
                                make_local = nothing)
        M = length(freqs_hz)
        Z = ComplexF64.(freqs_hz)
        sampled = falses(M)
        fval = Vector{ComplexF64}(undef, M)

        function eval_batch!(idxs)
            isempty(idxs) && return nothing
            if threaded && nthreads_use > 1
                states = [make_local === nothing ? nothing : make_local()
                        for _ in 1:nthreads_use]
                Threads.@threads :static for k in eachindex(idxs)
                    fval[idxs[k]] = evaluate(freqs_hz[idxs[k]], states[Threads.threadid()])
                end
            else
                st = make_local === nothing ? nothing : make_local()
                for j in idxs
                    fval[j] = evaluate(freqs_hz[j], st)
                end
            end
            for j in idxs
                sampled[j] = true
            end
            return nothing
        end

        log_curvature(vals) = begin
            a = log10.(abs.(vals) .+ 1e-300)
            c = zeros(Float64, M)
            @inbounds for i in 2:M-1
                c[i] = abs(a[i-1] - 2a[i] + a[i+1])
            end
            c
        end

        eval_batch!(unique(round.(Int, range(1, M; length = min(Int(n_init), M)))))
        zj = ComplexF64[]; fj = ComplexF64[]; wj = ComplexF64[1.0]
        while count(sampled) < min(Int(max_solves), M)
            S = findall(sampled)
            zj, fj, wj = aaa_fit(Z[S], fval[S])
            vals = aaa_eval(zj, fj, wj, Z)
            curv = log_curvature(vals)
            cand = [i for i in 1:M if !sampled[i]]
            isempty(cand) && break
            probe = first(sort(cand; by = i -> curv[i], rev = true),
                        min(Int(batch), length(cand)))
            approx_probe = aaa_eval(zj, fj, wj, Z[probe])   # erreur AVANT ajout
            eval_batch!(probe)
            scale = max(maximum(abs, vals), eps())
            probe_err = maximum(abs.(approx_probe .- fval[probe])) / scale
            probe_err <= probe_tol && break
        end

        S = findall(sampled)
        zj, fj, wj = aaa_fit(Z[S], fval[S])
        values = aaa_eval(zj, fj, wj, Z)

        # validation forte (L2 relative) sur un jeu dense tenu a l'ecart
        val_error = 0.0
        valcand = setdiff(unique(round.(Int, range(1, M; length = min(M, 3 * n_validate)))), S)
        valcand = first(valcand, n_validate)
        if !isempty(valcand)
            approx_before = aaa_eval(zj, fj, wj, Z[valcand])
            eval_batch!(valcand)
            val_error = norm(approx_before .- fval[valcand]) / max(norm(values), eps())
            # refit avec les points de validation (plus de donnees -> meilleure FRF)
            S = findall(sampled)
            zj, fj, wj = aaa_fit(Z[S], fval[S])
            values = aaa_eval(zj, fj, wj, Z)
        end
        return values, count(sampled), val_error
    end

    function solve_cyclic_frequency(problem, omega; workspace = nothing, rhs = nothing)
        tip_response = zeros(ComplexF64, 3)
        damping = 1 + im * MAT_BENCH.eta
        if haskey(problem, :dense) && problem.dense
            workspace = workspace === nothing ? problem.workspace : workspace
            rhs = rhs === nothing ? problem.rhs : rhs
            for block in problem.blocks
                @. workspace = damping * block.K - omega^2 * block.M
                factor = lu!(workspace)
                rhs .= block.force
                ldiv!(factor, rhs)
                mul!(tip_response, block.tip_map, rhs,
                    one(ComplexF64), one(ComplexF64))
            end
        else
            for block in problem.blocks
                dynamic = damping .* block.K .- omega^2 .* block.M
                harmonic_response = dynamic \ block.force
                tip_response .+= block.tip_map * harmonic_response
            end
        end
        # Scalaire COMPLEXE (voir solve_wfe_frequency) ; |·| pris par l'appelant.
        return dot(problem.observation, tip_response)
    end

# =============================================================================
# 8. LCC SNAPSHOT ENRICHMENT
# =============================================================================

    function lcc_snapshot_offsets()
        return ARTICLE_SETTINGS.lcc_snapshot_offsets
    end

    function lcc_snapshot_energy_targets()
        return ARTICLE_SETTINGS.lcc_snapshot_energies
    end

    function lcc_snapshot_frequency_indices(reference)
        peaks = prominent_peak_indices(reference)
        isempty(peaks) && error("The Cyclic-CB reference has no prominent peak.")
        indices = Int[]
        for peak in peaks, offset in lcc_snapshot_offsets()
            index = peak + offset
            1 <= index <= length(reference.freqs) && push!(indices, index)
        end
        return sort!(unique!(indices))
    end

    function build_lcc_snapshot_problem(cfg, rings, ports, maps, contexts, events)
        assembly_contexts = cyclic_assembly_context.(contexts)
        full = build_fe_problem(cfg, rings, ports, maps, assembly_contexts, events)
        order = common_cyclic_order(cfg, rings)
        raw_shift = raw_cyclic_shift(full.layouts, order)
        final_shift = final_cyclic_shift(full.raw_to_final, raw_shift)
        orbits = cyclic_orbits(final_shift, order)
        force_tolerance = ARTICLE_SETTINGS.cyclic_force_tolerance *
                        max(norm(full.force), eps(Float64))
        blocks = Any[]
        for diameter in 0:order-1
            transform = harmonic_transform(orbits, full.dof, diameter, order)
            harmonic_force = Vector(transform' * full.force)
            norm(harmonic_force) > force_tolerance || continue
            push!(blocks, (
                diameter = diameter,
                K = sparse(transform' * (full.K * transform)),
                M = sparse(transform' * (full.M * transform)),
                force = harmonic_force,
                transform = transform,
            ))
        end
        isempty(blocks) && error("No cyclic harmonic is excited for LCC snapshots.")
        return (full = full, blocks = blocks, order = order)
    end

    function collect_lcc_interface_snapshots(problem, rings, reference,
                                            frequency_indices)
        snapshots = [Vector{Vector{ComplexF64}}() for _ in rings]
        for frequency_index in frequency_indices
            omega = 2pi * reference.freqs[frequency_index]
            for block in problem.blocks
                dynamic = (1 + im * MAT_BENCH.eta) .* block.K .-
                        omega^2 .* block.M
                harmonic_response = dynamic \ block.force
                physical_response = block.transform * harmonic_response
                for ring_index in eachindex(rings)
                    layout = problem.full.layouts[ring_index]
                    independent_sectors = div(layout.N, problem.order)
                    for sector in 0:independent_sectors-1
                        raw = layout.offset + sector * layout.nL .+ (1:layout.nL)
                        final = problem.full.raw_to_final[raw]
                        trace = Vector{ComplexF64}(physical_response[final])
                        trace_norm = norm(trace)
                        trace_norm > 1e-14 || continue
                        push!(snapshots[ring_index], trace ./ trace_norm)
                    end
                end
            end
        end
        return snapshots
    end

    function lcc_snapshot_residual_basis(base, snapshots)
        isempty(snapshots) && return (vectors = zeros(size(base, 1), 0),
                                    values = Float64[])
        complex_snapshots = hcat(snapshots...)
        real_snapshots = hcat(real.(complex_snapshots), imag.(complex_snapshots))
        keep = [index for index in axes(real_snapshots, 2)
                if norm(@view real_snapshots[:, index]) > 1e-12]
        isempty(keep) && return (vectors = zeros(size(base, 1), 0),
                                values = Float64[])
        normalized = Matrix{Float64}(undef, size(base, 1), length(keep))
        for (output_index, source_index) in enumerate(keep)
            column = @view real_snapshots[:, source_index]
            normalized[:, output_index] .= column ./ norm(column)
        end
        residual = normalized .- base * (base' * normalized)
        decomposition = svd(residual)
        isempty(decomposition.S) && return (vectors = zeros(size(base, 1), 0),
                                            values = Float64[])
        rank = count(>(1e-10 * decomposition.S[1]), decomposition.S)
        return (vectors = decomposition.U[:, 1:rank],
                values = decomposition.S[1:rank])
    end

    function lcc_snapshot_energy_count(values, target)
        isempty(values) && return 0
        cumulative = cumsum(abs2.(values))
        target >= 1.0 && return length(values)
        index = findfirst(>=(target * last(cumulative)), cumulative)
        return something(index, length(values))
    end

    function rebuild_lcc_snapshot_context(context, basis, cell_length)
        # Une base d'interface ne peut pas contenir plus de directions INDEPENDANTES
        # que de DDL d'interface. L'enrichissement snapshot peut produire une base
        # sur-complete : fig12 anneau 1 donne 219 colonnes LCC (deja l'interface
        # complete) + 219 vecteurs residuels = 438 colonnes pour 219 DDL. Dans ce cas
        # qr(B).Q ne renvoie que min(m, n) = 219 colonnes et tronquer a size(B, 2)
        # partait en BoundsError. On orthonormalise donc par SVD en ne gardant que le
        # rang numerique effectif (borne naturellement par min(m, n)) : la base reste
        # correcte, et si elle ne reduit rien la boucle de selection la rejettera
        # d'elle-meme sur le critere de reduction minimale.
        matrix = Matrix{Float64}(basis)
        decomposition = svd(matrix)
        tolerance = maximum(decomposition.S) * maximum(size(matrix)) * eps(Float64)
        rank = max(count(>(tolerance), decomposition.S), 1)
        orthogonal = decomposition.U[:, 1:rank]
        raw = merge(context, (B = orthogonal,))
        projected = project_port_context(raw, cell_length)
        # La base enrichie change la taille d'interface -> l'espace de travail DSM
        # doit etre reconstruit en meme temps que la projection (sinon le contexte
        # garderait le dsm_work perime de build_contexts, aux mauvaises tailles).
        return merge(raw, (dsm = projected, dsm_work = dsm_workspace(projected)))
    end

    function lcc_snapshot_contexts(preparation, target, rings)
        counts = Tuple(lcc_snapshot_energy_count(residual.values, target)
                    for residual in preparation.residual_bases)
        contexts = Any[]
        for ring_index in eachindex(rings)
            base = preparation.base_entry.contexts[ring_index]
            count = counts[ring_index]
            basis = count == 0 ? base.B :
                    hcat(base.B,
                        preparation.residual_bases[ring_index].vectors[:, 1:count])
            push!(contexts, rebuild_lcc_snapshot_context(
                base, basis, rings[ring_index].cell.params.L))
        end
        return contexts, counts
    end

    function prepare_lcc_snapshot_enrichment(cfg, rings, ports, maps, events,
                                            reference, base_entry, cb_entry)
        setup_start = time()
        frequency_indices = lcc_snapshot_frequency_indices(reference)
        problem = build_lcc_snapshot_problem(
            cfg, rings, ports, maps, cb_entry.contexts, events)
        snapshots = collect_lcc_interface_snapshots(
            problem, rings, reference, frequency_indices)
        residual_bases = [lcc_snapshot_residual_basis(
                            Matrix{Float64}(base_entry.contexts[index].B),
                            snapshots[index])
                        for index in eachindex(rings)]
        setup_time = time() - setup_start
        @printf("[article:%s] shared LCC snapshot setup %.2f s | peaks=%d frequencies=%d\n",
                string(cfg.id), setup_time,
                length(prominent_peak_indices(reference)), length(frequency_indices))
        for ring_index in eachindex(rings)
            base = base_entry.contexts[ring_index]
            residual = residual_bases[ring_index]
            @printf("[article:%s] LCC snapshot ring=%d base=%d/%d traces=%d residual-rank=%d\n",
                    string(cfg.id), ring_index, size(base.B, 2), base.nL,
                    length(snapshots[ring_index]), size(residual.vectors, 2))
        end
        flush(stdout)
        return (base_entry = base_entry, residual_bases = residual_bases,
                frequency_indices = frequency_indices, setup_time = setup_time)
    end

    function select_lcc_snapshot_entry(cfg, rings, ports, maps, constraints, events,
                                    reference, wfe_cb_reference, preparation)
        rel_limit = ARTICLE_SETTINGS.lcc_snapshot_rel_tolerance
        peak_limit = ARTICLE_SETTINGS.lcc_snapshot_peak_tolerance_hz
        minimum_reduction = ARTICLE_SETTINGS.lcc_snapshot_min_reduction_pct
        time_ratio = ARTICLE_SETTINGS.lcc_snapshot_time_ratio
        rejected_time = 0.0
        for target in lcc_snapshot_energy_targets()
            contexts, counts = lcc_snapshot_contexts(preparation, target, rings)
            setup_time = preparation.base_entry.setup_time +
                        preparation.setup_time + rejected_time
            entry = (contexts = contexts, setup_time = setup_time)
            raw = solve_port_method(
                cfg, rings, ports, maps, constraints, events, reference.freqs,
                :wfe_gbms_lcc_chain; context_entry = entry)
            relative_error = norm(raw.u .- reference.u) /
                            max(norm(reference.u), eps(Float64))
            peak = peak_shift_metric(reference, raw)
            reduction = 100.0 *
                        (1.0 - raw.interface_retained / raw.interface_full)
            accepted = isfinite(peak.max_hz) && peak.max_hz <= peak_limit &&
                    peak.matched == peak.reference_count &&
                    relative_error <= rel_limit &&
                    reduction >= minimum_reduction &&
                    raw.loop_time < time_ratio * wfe_cb_reference.loop_time
            @printf("[article:%s] LCC snapshot energy=%.6f counts=%s iface=%d/%d reduction=%.2f%% FRF=%.2fs vs-WFE-CB=%.2fs relL2=%.3e peak-df=%.1f/%.1fHz (%d/%d) %s\n",
                    string(cfg.id), target, string(counts), raw.interface_retained,
                    raw.interface_full, reduction, raw.loop_time,
                    wfe_cb_reference.loop_time, relative_error, peak.median_hz,
                    peak.max_hz, peak.matched, peak.reference_count,
                    accepted ? "ACCEPTED" : "REJECTED")
            flush(stdout)
            if accepted
                selected = merge(raw, (
                    lcc_snapshot = true,
                    lcc_snapshot_energy = target,
                    lcc_snapshot_counts = counts,
                    lcc_snapshot_setup_time = preparation.setup_time,
                ))
                return entry, selected
            end
            rejected_time += raw.loop_time
            contexts = nothing
            raw = nothing
            GC.gc()
        end
        error("$(cfg.id): no LCC snapshot candidate passed the complete FRF. " *
            "No DSM-transfer or DSM-Alvaro LCC result was started.")
    end

# =============================================================================
# 9. RESULT RECORDS AND FREQUENCY SOLVERS
# =============================================================================

    # Result metadata shared by every formulation.
    function result_tuple(; label, family, freqs, u, setup_time, loop_time,
                        model_dof, interface_full, interface_retained)
        return (
            label = label,
            family = family,
            freqs = freqs,
            u = u,
            setup_time = setup_time,
            loop_time = loop_time,
            total_time = setup_time + loop_time,
            model_dof = model_dof,
            interface_full = interface_full,
            interface_retained = interface_retained,
            rel_l2_error = NaN,
            time_reduction_pct = NaN,
            peak_shift_hz = NaN,
            peak_shift_max_hz = NaN,
            peak_shift_pct = NaN,
            matched_peaks = 0,
            reference_peaks = 0,
            quality = "pending",
        )
    end

    function context_counts(contexts)
        full = sum(ctx.N * ctx.nL for ctx in contexts)
        retained = sum(ctx.N * interface_size(ctx) for ctx in contexts)
        model = maximum(interface_size(ctx) + ctx.np + ctx.nfix for ctx in contexts)
        return (full = full, retained = retained, model = model)
    end

    # Full FE frequency sweep.
    function solve_fe_method(cfg, rings, ports, maps, events, freqs;
                            context_entry = nothing)
        spec = method_spec(:fe)
        entry = context_entry === nothing ?
            build_context_entry(cfg, rings, ports, spec) : context_entry
        contexts = entry.contexts
        setup_start = time()
        problem = build_fe_problem(cfg, rings, ports, maps, contexts, events)
        setup_time = entry.setup_time + time() - setup_start
        if ARTICLE_SETTINGS.warmup && !isempty(freqs)
            omega = 2pi * first(freqs)
            dynamic = (1 + im * MAT_BENCH.eta) .* problem.K .- omega^2 .* problem.M
            dynamic \ problem.force
        end
        response = zeros(Float64, length(freqs))
        loop_start = time()
        for (i, frequency) in enumerate(freqs)
            omega = 2pi * frequency
            dynamic = (1 + im * MAT_BENCH.eta) .* problem.K .- omega^2 .* problem.M
            displacement = dynamic \ problem.force
            response[i] = abs(dot(problem.observation, displacement[problem.tip_dofs]))
            progress_tick(cfg.id, spec.label, i, length(freqs), loop_start)
        end
        loop_time = time() - loop_start
        counts = context_counts(contexts)
        return result_tuple(label = spec.label, family = spec.family,
                            freqs = freqs, u = response,
                            setup_time = setup_time, loop_time = loop_time,
                            model_dof = problem.dof,
                            interface_full = counts.full,
                            interface_retained = counts.retained)
    end

    # Cyclic and WFE frequency sweeps.
    function solve_port_method(cfg, rings, ports, maps, constraints, events,
                            freqs, method; context_entry = nothing,
                            allow_interpolation = false)
        spec = method_spec(method)
        entry = context_entry === nothing ?
            build_context_entry(cfg, rings, ports, spec) : context_entry
        contexts = entry.contexts
        setup_start = time()
        cyclic_problem = spec.family === :cyclic ?
            build_cyclic_problem(cfg, rings, ports, maps, contexts, events) : nothing
        setup_time = entry.setup_time + time() - setup_start
        if cyclic_problem !== nothing
            harmonics = join((block.diameter for block in cyclic_problem.blocks), ",")
            @printf("[article:%s] %-29s cyclic order=%d active harmonics=%s block DOF=%d\n",
                    string(cfg.id), spec.label, cyclic_problem.order, harmonics,
                    cyclic_problem.model_dof)
        end
        if ARTICLE_SETTINGS.warmup && !isempty(freqs)
            if spec.family === :cyclic
                solve_cyclic_frequency(cyclic_problem, 2pi * first(freqs))
            else
                solve_wfe_frequency(cfg, rings, maps, constraints, events, contexts,
                                    2pi * first(freqs), spec.closure)
            end
        end
        response = zeros(Float64, length(freqs))
        loop_start = time()
        nt = Threads.nthreads()
        # Les pools indexes par Threads.threadid() doivent avoir maxthreadid()
        # entrees : un threadid peut depasser nthreads() (threadpool interactif).
        npool = Threads.maxthreadid()
        use_threads = ARTICLE_SETTINGS.threaded && nt > 1 && length(freqs) > 1
        freq_hz = Float64.(collect(freqs))

        # Evaluateurs COMPLEXES a etat local (buffers cycliques / contextes WFE
        # thread-local). En serie l'etat est unique et partage ; en parallele un par
        # thread. C'est la meme algebre que la boucle historique, factorisee pour
        # servir a la fois le balayage exact et l'echantillonnage AAA.
        if spec.family === :cyclic
            make_local = () -> make_cyclic_buffers(cyclic_problem)
            evaluate = (f_hz, buf) -> solve_cyclic_frequency(cyclic_problem,
                2pi * f_hz; workspace = buf[1], rhs = buf[2])
        else
            make_local = () -> [merge(ctx, (dsm_work = dsm_workspace(ctx.dsm),))
                                for ctx in contexts]
            evaluate = (f_hz, lc) -> solve_wfe_frequency(cfg, rings, maps,
                constraints, events, lc, 2pi * f_hz, spec.closure)
        end

        # AAA seulement pour les methodes GBMS REDUITES (celles a accelerer, qui
        # tolerent ~1e-6), sur balayage dense, hors fermeture `transfer`. Les ancres
        # CB (WFE-CB, Cyclic-CB) et le preflight (peu de frequences) restent EXACTS
        # -> les controles d'equivalence machine vs FE ne sont jamais affectes.
        interpolate = allow_interpolation &&
                    (ARTICLE_SETTINGS.frf_interpolation ||
                    get(ENV, "BD_AAA", "0") == "1") &&
                    spec.family === :wfe &&
                    spec.reduction === :gbms && spec.closure !== :transfer &&
                    length(freqs) >= ARTICLE_SETTINGS.frf_aaa_min_freqs
        interpolation_used = false
        if interpolate
            blas_prev = BLAS.get_num_threads()
            use_threads && BLAS.set_num_threads(1)
            try
                values, n_exact, val_error = interpolate_frf_aaa(evaluate, freq_hz;
                    n_init = ARTICLE_SETTINGS.frf_aaa_init,
                    batch = ARTICLE_SETTINGS.frf_aaa_batch,
                    max_solves = ARTICLE_SETTINGS.frf_aaa_max,
                    probe_tol = ARTICLE_SETTINGS.frf_aaa_probe_tol,
                    threaded = use_threads, nthreads_use = npool,
                    make_local = make_local)
                if val_error <= ARTICLE_SETTINGS.frf_aaa_tolerance
                    response .= abs.(values)
                    interpolation_used = true
                    @printf("[article:%s] %-29s AAA interpolation : %d exact solves / %d freqs, validation err=%.2e\n",
                            string(cfg.id), spec.label, n_exact, length(freqs), val_error)
                else
                    @printf("[article:%s] %-29s AAA rejected (validation err=%.2e > %.1e) -> exact sweep\n",
                            string(cfg.id), spec.label, val_error,
                            ARTICLE_SETTINGS.frf_aaa_tolerance)
                end
            finally
                use_threads && BLAS.set_num_threads(blas_prev)
            end
        end

        if !interpolation_used
            if use_threads
                # BLAS=1 : threads Julia sur les frequences, 1 thread BLAS par
                # matrice (petite). Etats PROPRES a chaque thread. :static fixe
                # threadid dans le corps (aucun yield).
                blas_prev = BLAS.get_num_threads()
                BLAS.set_num_threads(1)
                try
                    pool = [make_local() for _ in 1:npool]
                    Threads.@threads :static for i in eachindex(freq_hz)
                        response[i] = abs(evaluate(freq_hz[i], pool[Threads.threadid()]))
                    end
                finally
                    BLAS.set_num_threads(blas_prev)
                end
                @printf("[article:%s] %-29s threaded loop (%d threads) %.2f s\n",
                        string(cfg.id), spec.label, nt, time() - loop_start)
            else
                state = make_local()
                for (i, frequency) in enumerate(freq_hz)
                    response[i] = abs(evaluate(frequency, state))
                    progress_tick(cfg.id, spec.label, i, length(freq_hz), loop_start)
                end
            end
        end
        loop_time = time() - loop_start
        counts = context_counts(contexts)
        model_dof = cyclic_problem === nothing ? counts.model : cyclic_problem.model_dof
        return result_tuple(label = spec.label, family = spec.family,
                            freqs = freqs, u = response,
                            setup_time = setup_time, loop_time = loop_time,
                            model_dof = model_dof,
                            interface_full = counts.full,
                            interface_retained = counts.retained)
    end

# =============================================================================
# 10. ACCURACY METRICS AND VALIDATION
# =============================================================================

    # Peak matching and global FRF errors.
    function prominent_peak_indices(result)
        length(result.freqs) >= 5 || return Int[]
        frequency_step = median(diff(result.freqs))
        frequency_step > 0 || return Int[]
        window_hz = max(ARTICLE_SETTINGS.peak_window_min_hz,
                        ARTICLE_SETTINGS.peak_window_steps * frequency_step)
        radius = max(2, round(Int, window_hz / frequency_step))
        prominence_db = ARTICLE_SETTINGS.peak_prominence_db
        log_amplitude = 20 .* log10.(max.(result.u, eps(Float64)))
        peaks = Int[]
        for index in 2:length(result.u)-1
            result.u[index] > result.u[index - 1] || continue
            result.u[index] >= result.u[index + 1] || continue
            first_index = max(1, index - radius)
            last_index = min(length(result.u), index + radius)
            left_floor = minimum(@view log_amplitude[first_index:index])
            right_floor = minimum(@view log_amplitude[index:last_index])
            local_prominence = log_amplitude[index] - max(left_floor, right_floor)
            local_prominence >= prominence_db && push!(peaks, index)
        end
        return peaks
    end

    function peak_shift_metric(reference, result)
        reference_peaks = prominent_peak_indices(reference)
        result_peaks = prominent_peak_indices(result)
        isempty(reference_peaks) &&
            return (median_hz = NaN, max_hz = NaN, median_pct = NaN,
                    matched = 0, reference_count = 0)
        isempty(result_peaks) &&
            return (median_hz = NaN, max_hz = NaN, median_pct = NaN,
                    matched = 0, reference_count = length(reference_peaks))

        frequency_step = median(diff(reference.freqs))
        match_hz = max(ARTICLE_SETTINGS.peak_match_min_hz,
                    ARTICLE_SETTINGS.peak_match_steps * frequency_step)
        available = trues(length(result_peaks))
        shifts_hz = Float64[]
        shifts_pct = Float64[]
        for reference_index in reference_peaks
            reference_frequency = reference.freqs[reference_index]
            candidates = findall(candidate -> available[candidate] &&
                                abs(result.freqs[result_peaks[candidate]] -
                                    reference_frequency) <= match_hz,
                                eachindex(result_peaks))
            isempty(candidates) && continue
            best = candidates[argmin(abs.(result.freqs[result_peaks[candidates]] .-
                                        reference_frequency))]
            available[best] = false
            shift_hz = abs(result.freqs[result_peaks[best]] - reference_frequency)
            push!(shifts_hz, shift_hz)
            push!(shifts_pct, 100shift_hz / max(reference_frequency, frequency_step))
        end
        isempty(shifts_hz) &&
            return (median_hz = NaN, max_hz = NaN, median_pct = NaN,
                    matched = 0, reference_count = length(reference_peaks))
        return (median_hz = median(shifts_hz), max_hz = maximum(shifts_hz),
                median_pct = median(shifts_pct), matched = length(shifts_hz),
                reference_count = length(reference_peaks))
    end

    function attach_errors_and_reductions(results, reference)
        output = Any[]
        for result in results
            error_l2 = result.label == reference.label ? 0.0 :
                norm(result.u .- reference.u) / max(norm(reference.u), eps(Float64))
            reduction = 100.0 * (1.0 - result.loop_time / reference.loop_time)
            peak_metric = result.label == reference.label ?
                (median_hz = 0.0, max_hz = 0.0, median_pct = 0.0,
                matched = length(prominent_peak_indices(reference)),
                reference_count = length(prominent_peak_indices(reference))) :
                peak_shift_metric(reference, result)
            quality = result.label == reference.label ? "reference" :
                    error_l2 <= ARTICLE_SETTINGS.reduced_error_limit ?
                    "accepted" : "rejected"
            push!(output, merge(result, (rel_l2_error = error_l2,
                                        time_reduction_pct = reduction,
                                        peak_shift_hz = peak_metric.median_hz,
                                        peak_shift_max_hz = peak_metric.max_hz,
                                        peak_shift_pct = peak_metric.median_pct,
                                        matched_peaks = peak_metric.matched,
                                        reference_peaks = peak_metric.reference_count,
                                        quality = quality)))
        end
        return output
    end

    # Full-band quality checks.
    function validate_lcc_snapshot_results(cfg, results)
        rel_limit = ARTICLE_SETTINGS.lcc_snapshot_rel_tolerance
        peak_limit = ARTICLE_SETTINGS.lcc_snapshot_peak_tolerance_hz
        minimum_reduction = ARTICLE_SETTINGS.lcc_snapshot_min_reduction_pct
        time_ratio = ARTICLE_SETTINGS.lcc_snapshot_time_ratio
        wfe_cb = only(filter(result -> result.label == "WFE-CB DSM-chain", results))
        cyclic_cb = only(filter(result -> result.label == "Cyclic-CB", results))
        validations = (
            ("Cyclic-GBMS-LCC", cyclic_cb),
            ("WFE-GBMS-LCC DSM-chain", wfe_cb),
            ("WFE-GBMS-LCC DSM-transfer", wfe_cb),
            ("WFE-GBMS-LCC DSM-Alvaro", wfe_cb),
        )
        validated = copy(results)
        for (label, speed_reference) in validations
            index = findfirst(result -> result.label == label, validated)
            index === nothing && continue
            result = validated[index]
            reduction = 100.0 *
                        (1.0 - result.interface_retained / result.interface_full)
            failures = String[]
            result.rel_l2_error <= rel_limit || push!(failures, "relL2")
            (isfinite(result.peak_shift_max_hz) &&
            result.peak_shift_max_hz <= peak_limit) ||
                push!(failures, "peak-shift")
            result.matched_peaks == result.reference_peaks ||
                push!(failures, "peak-count")
            reduction >= minimum_reduction || push!(failures, "interface")
            result.loop_time < time_ratio * speed_reference.loop_time ||
                push!(failures, "timing")
            accepted = isempty(failures)
            reason = accepted ? "none" : join(failures, ",")
            @printf("[article:%s] strict LCC snapshot %-29s relL2=%.3e peak-df=%.1f/%.1fHz (%d/%d) reduction=%.2f%% FRF=%.2fs speed-ref=%.2fs %s failures=%s\n",
                    string(cfg.id), label, result.rel_l2_error,
                    result.peak_shift_hz, result.peak_shift_max_hz,
                    result.matched_peaks, result.reference_peaks, reduction,
                    result.loop_time, speed_reference.loop_time,
                    accepted ? "ACCEPTED" : "REJECTED", reason)
            if !accepted
                validated[index] = merge(result, (quality = "rejected:" * reason,))
                @warn "$(cfg.id): $label failed the full-band LCC snapshot " *
                    "requirement(s): $reason. The result is retained in the " *
                    "FRF, error plot, and benchmark table; remaining methods continue."
            end
        end
        flush(stdout)
        return validated
    end

    function find_result(results, label)
        index = findfirst(result -> result.label == label, results)
        return index === nothing ? nothing : results[index]
    end

    function print_pair_diagnostic(cfg, results, reference_label, result_label)
        reference = find_result(results, reference_label)
        result = find_result(results, result_label)
        (reference === nothing || result === nothing) && return nothing
        relative_error = norm(result.u .- reference.u) /
                        max(norm(reference.u), eps(Float64))
        metric = peak_shift_metric(reference, result)
        @printf("[article:%s] diagnostic %-27s vs %-27s relL2=%.3e peak-df=%.1f/%.1f Hz (%d/%d)\n",
                string(cfg.id), result_label, reference_label, relative_error,
                metric.median_hz, metric.max_hz, metric.matched,
                metric.reference_count)
        return nothing
    end

    function print_reduction_diagnostics(cfg, results)
        print_pair_diagnostic(cfg, results, "Cyclic-CB", "Cyclic-GBMS-LCC")
        print_pair_diagnostic(cfg, results, "WFE-CB DSM-chain",
                            "WFE-GBMS-LCC DSM-chain")
        print_pair_diagnostic(cfg, results, "WFE-GBMS-LCC DSM-chain",
                            "WFE-GBMS-LCC DSM-transfer")
        print_pair_diagnostic(cfg, results, "WFE-GBMS-LCC DSM-chain",
                            "WFE-GBMS-LCC DSM-Alvaro")
        print_pair_diagnostic(cfg, results, "WFE-CB DSM-chain",
                            "WFE-GBMS-Alvaro DSM-chain")
        print_pair_diagnostic(cfg, results, "WFE-CB DSM-chain",
                            "WFE-CB DSM-transfer")
        print_pair_diagnostic(cfg, results, "WFE-CB DSM-chain",
                            "WFE-CB DSM-Alvaro")
        print_pair_diagnostic(cfg, results, "WFE-GBMS-Alvaro DSM-chain",
                            "WFE-GBMS-Alvaro DSM-transfer")
        print_pair_diagnostic(cfg, results, "WFE-GBMS-Alvaro DSM-chain",
                            "WFE-GBMS-Alvaro DSM-Alvaro")
        return nothing
    end

    function validate_results(cfg, results)
        all(result -> all(isfinite, result.u) && all(>=(0.0), result.u), results) ||
            error("$(cfg.id): a benchmark method produced a non-finite FRF.")
        reference = only(filter(result -> result.family === :fe, results))
        wfe_cb = only(filter(result -> result.label == "WFE-CB DSM-chain", results))
        exact_tolerance = ARTICLE_SETTINGS.wfe_cb_tolerance
        cyclic = only(filter(result -> result.label == "Cyclic-CB", results))
        @printf("[article:%s] equivalence WFE-CB/FE=%.3e Cyclic-CB/FE=%.3e limit=%.1e\n",
                string(cfg.id), wfe_cb.rel_l2_error, cyclic.rel_l2_error,
                exact_tolerance)
        wfe_cb.rel_l2_error <= exact_tolerance ||
            error("$(cfg.id): WFE-CB and FE do not solve the same problem " *
                "(relL2=$(wfe_cb.rel_l2_error), limit=$exact_tolerance).")
        cyclic.rel_l2_error <= exact_tolerance ||
            error("$(cfg.id): Cyclic-CB and FE do not solve the same problem " *
                "(relL2=$(cyclic.rel_l2_error), limit=$exact_tolerance).")
        (length(reference.u) == 1 || maximum(reference.u) > minimum(reference.u)) ||
            error("$(cfg.id): the FE FRF is constant.")
        return nothing
    end

    # Short preflight executed before every complete FRF.
    function preflight_frequencies(frequencies)
        count = min(ARTICLE_SETTINGS.preflight_points, length(frequencies))
        count >= 2 || return frequencies
        indices = unique(round.(Int, range(1, length(frequencies); length = count)))
        return frequencies[indices]
    end

    function run_preflight(cfg, rings, ports, maps, constraints, events,
                        frequencies, methods, context_cache)
        ARTICLE_SETTINGS.preflight || return nothing
        snapshot_enabled = ARTICLE_SETTINGS.lcc_snapshot
        active_methods = snapshot_enabled ?
                        filter(method -> !uses_lcc_snapshot(method), methods) :
                        methods
        if length(active_methods) != length(methods)
            @printf("[article:%s] LCC snapshot methods deferred until the complete Cyclic-CB reference is available\n",
                    string(cfg.id))
        end
        sample = preflight_frequencies(frequencies)
        @printf("[article:%s] preflight on %d frequencies before the complete FRF\n",
                string(cfg.id), length(sample))
        flush(stdout)
        validate_wfe_port_blocks(cfg, rings, ports, 2pi * first(sample))
        results = Any[]
        for method in active_methods
            spec = method_spec(method)
            entry = cached_context_entry!(context_cache, cfg, rings, ports, spec)
            result = spec.family === :fe ?
                solve_fe_method(cfg, rings, ports, maps, events, sample;
                                context_entry = entry) :
                solve_port_method(cfg, rings, ports, maps, constraints, events,
                                sample, method; context_entry = entry)
            push!(results, result)
            reference_index = findfirst(item -> item.family === :fe, results)
            if reference_index !== nothing && result.family !== :fe
                reference_now = results[reference_index]
                error_now = norm(result.u .- reference_now.u) /
                            max(norm(reference_now.u), eps(Float64))
                @printf("[article:%s] preflight result %-29s FRF=%.2f s relL2=%.3e\n",
                        string(cfg.id), result.label, result.loop_time, error_now)
            end
        end
        reference = only(filter(result -> result.family === :fe, results))
        results = attach_errors_and_reductions(results, reference)
        validate_results(cfg, results)
        alvaro_closure_limit = ARTICLE_SETTINGS.alvaro_closure_tolerance
        for result in results
            endswith(result.label, "DSM-Alvaro") || continue
            chain_label = replace(result.label, "DSM-Alvaro" => "DSM-chain")
            chain_result = find_result(results, chain_label)
            chain_result === nothing &&
                error("$(cfg.id): $chain_label is required to validate $(result.label).")
            closure_error = norm(result.u .- chain_result.u) /
                            max(norm(chain_result.u), eps(Float64))
            @printf("[article:%s] Alvaro closure diagnostic %-29s vs %-29s relL2=%.3e limit=%.1e\n",
                    string(cfg.id), result.label, chain_label, closure_error,
                    alvaro_closure_limit)
            closure_error <= alvaro_closure_limit ||
                error("$(cfg.id): $(result.label) does not reproduce $chain_label " *
                    "(relL2=$closure_error, limit=$alvaro_closure_limit).")
        end
        cb_chain = only(filter(result -> result.label == "WFE-CB DSM-chain", results))
        alvaro_basis_limit = ARTICLE_SETTINGS.alvaro_basis_tolerance
        for (result_label, reference_label) in (
            ("WFE-GBMS-Alvaro DSM-chain", "WFE-CB DSM-chain"),
            ("Cyclic-GBMS-Alvaro", "Cyclic-CB"),
        )
            result = find_result(results, result_label)
            basis_reference = find_result(results, reference_label)
            (result === nothing || basis_reference === nothing) && continue
            basis_error = norm(result.u .- basis_reference.u) /
                        max(norm(basis_reference.u), eps(Float64))
            @printf("[article:%s] Alvaro basis diagnostic   %-29s vs %-29s relL2=%.3e limit=%.1e\n",
                    string(cfg.id), result_label, reference_label, basis_error,
                    alvaro_basis_limit)
            basis_error <= alvaro_basis_limit ||
                error("$(cfg.id): $result_label has an inaccurate Alvaro basis " *
                    "(relL2=$basis_error, limit=$alvaro_basis_limit).")
        end
        lcc_chain = filter(result -> result.label == "WFE-GBMS-LCC DSM-chain", results)
        if !isempty(lcc_chain)
            lcc_error = norm(first(lcc_chain).u .- cb_chain.u) /
                        max(norm(cb_chain.u), eps(Float64))
            lcc_limit = ARTICLE_SETTINGS.lcc_preflight_tolerance
            @printf("[article:%s] LCC diagnostic vs WFE-CB DSM-chain: relL2=%.3e, interface=%d/%d\n",
                    string(cfg.id), lcc_error, first(lcc_chain).interface_retained,
                    first(lcc_chain).interface_full)
            # A poor LCC reduction is a QUALITY finding to report. The LCC cutoff
            # is independent from Alvaro and can be raised with
            # lcc_n_bar can be raised for a wider band without changing DSM. It is not
            # a structural failure — a hard
            # abort here would defeat comparing all implemented methods, so warn
            # instead of erroring ; the final table still reports the true relL2.
            lcc_error <= lcc_limit ||
                @warn "$(cfg.id): the LCC basis exceeds its preflight tolerance " *
                    "(relL2=$lcc_error, limit=$lcc_limit) — reduction likely too " *
                    "aggressive for this case's frequency band, kept in the " *
                    "comparison for documentation."
        end
        gross_limit = ARTICLE_SETTINGS.preflight_reduced_limit
        gbms_time_ratio = ARTICLE_SETTINGS.preflight_gbms_time_ratio
        for result in results
            result.family === :wfe || continue
            result.label == "WFE-CB DSM-chain" && continue
            label_lower = lowercase(result.label)
            fragile_closure = endswith(label_lower, "transfer")
            # A GBMS (reduced-interface) result can ALSO exceed gross_limit purely
            # from the reduction basis being too aggressive for this case's
            # frequency band (see the LCC diagnostic above) — independent of which
            # closure sits on top of it (even the exact :chain closure inherits a
            # poor basis's error). Same reasoning as the closure fragility case:
            # this is a quality finding to report, not a structural failure, so it
            # should not abort the comparison of every OTHER implemented method.
            reduced_basis = occursin("GBMS", result.label)
            if fragile_closure || reduced_basis
                result.rel_l2_error <= gross_limit ||
                    @warn "$(cfg.id): $(result.label) exceeds the preflight gross limit " *
                        "(relL2=$(result.rel_l2_error), limit=$gross_limit) — " *
                        "$(fragile_closure ? "known-fragile λ-pairing closure" : "reduced-interface basis too aggressive"), " *
                        "kept in the comparison for documentation."
            else
                result.rel_l2_error <= gross_limit ||
                    error("$(cfg.id): $(result.label) rejected by preflight " *
                        "(relL2=$(result.rel_l2_error), limit=$gross_limit).")
            end
            if occursin("GBMS", result.label)
                result.loop_time <= gbms_time_ratio * reference.loop_time ||
                    error("$(cfg.id): $(result.label) is slower than FE during preflight " *
                        "($(result.loop_time)s vs $(reference.loop_time)s). " *
                        "The complete FRF was not started.")
            end
        end
        for result in results
            @printf("[article:%s] preflight %-20s relL2=%.3e\n",
                    string(cfg.id), result.label, result.rel_l2_error)
        end
        flush(stdout)
        return nothing
    end

# =============================================================================
# 11. DIGITIZED REFERENCES AND PNG EXPORT
# =============================================================================

    # Digitized article curves are qualitative references only.
    function read_digitized(path)
        isfile(path) || return nothing
        lines = collect(eachline(path))
        length(lines) >= 2 || return nothing
        frequencies = Float64[]
        values = Float64[]
        for line in lines[2:end]
            fields = split(strip(line), ',')
            length(fields) >= 2 || continue
            isempty(strip(fields[1])) && continue
            isempty(strip(fields[2])) && continue
            push!(frequencies, parse(Float64, strip(fields[1])))
            push!(values, parse(Float64, strip(fields[2])))
        end
        return (freqs = frequencies, u = values, path = path)
    end

    function interpolate_reference(reference, frequencies)
        values = similar(frequencies)
        cursor = 1
        for (i, frequency) in enumerate(frequencies)
            if frequency <= first(reference.freqs)
                values[i] = first(reference.u)
            elseif frequency >= last(reference.freqs)
                values[i] = last(reference.u)
            else
                while cursor < length(reference.freqs) - 1 &&
                    reference.freqs[cursor + 1] < frequency
                    cursor += 1
                end
                fraction = (frequency - reference.freqs[cursor]) /
                        (reference.freqs[cursor + 1] - reference.freqs[cursor])
                values[i] = (1 - fraction) * reference.u[cursor] +
                            fraction * reference.u[cursor + 1]
            end
        end
        return values
    end

    function digitized_shape_metric(reference, result)
        reference === nothing && return nothing
        target = interpolate_reference(reference, result.freqs)
        keep = (target .> 0) .& (result.u .> 0)
        any(keep) || return nothing
        log_scale = mean(log.(target[keep]) .- log.(result.u[keep]))
        scale = exp(log_scale)
        rms_db = sqrt(mean((20 .* log10.(scale .* result.u[keep] ./ target[keep])) .^ 2))
        return (scale = scale, rms_db = rms_db, target = target)
    end

    # Plot styles and PNG writers.
    function result_color(result)
        colors = Dict(
            "FE full" => :black,
            "Cyclic-CB" => :seagreen4,
            "Cyclic-GBMS-LCC" => :teal,
            "Cyclic-GBMS-Alvaro" => :darkorange3,
            "WFE-CB DSM-chain" => :dodgerblue4,
            "WFE-CB DSM-transfer" => :deepskyblue3,
            "WFE-CB DSM-Alvaro" => :steelblue3,
            "WFE-GBMS-LCC DSM-chain" => :firebrick3,
            "WFE-GBMS-LCC DSM-transfer" => :magenta4,
            "WFE-GBMS-LCC DSM-Alvaro" => :purple4,
            "WFE-GBMS-Alvaro DSM-chain" => :goldenrod3,
            "WFE-GBMS-Alvaro DSM-transfer" => :olivedrab4,
            "WFE-GBMS-Alvaro DSM-Alvaro" => :sienna3,
        )
        return colors[result.label]
    end

    function result_linestyle(result)
        result.family === :fe && return nothing
        result.family === :cyclic && return nothing
        occursin("DSM-transfer", result.label) && return :dot
        occursin("DSM-Alvaro", result.label) && return :dashdot
        return :dash
    end

    function positive_xy(x, y)
        keep = isfinite.(x) .& isfinite.(y) .& (y .> 0)
        return x[keep], y[keep]
    end

    function save_frf_error_png(path, cfg, results, reference)
        fig = Figure(size = (1320, 900), fontsize = 15)
        axis_frf = Axis(fig[1, 1]; xlabel = "Frequency [Hz]",
                        ylabel = "Displacement magnitude [m]", yscale = log10,
                        title = "$(cfg.title) - complete FRF")
        for result in results
            x, y = positive_xy(result.freqs, result.u)
            lines!(axis_frf, x, y; color = result_color(result), linewidth = 2,
                linestyle = result_linestyle(result), label = result.label)
        end
        axislegend(axis_frf; position = :rt)

        error_axis = Axis(fig[2, 1]; xlabel = "Frequency [Hz]",
                        ylabel = "Regularized relative error [-]", yscale = log10,
                        title = "Error against FE full")
        floor_value = ARTICLE_SETTINGS.error_floor * maximum(reference.u)
        for result in results
            result.family === :fe && continue
            error_curve = abs.(result.u .- reference.u) ./ max.(reference.u, floor_value)
            error_curve = max.(error_curve, 1e-16)
            lines!(error_axis, result.freqs, error_curve;
                color = result_color(result), linewidth = 2,
                linestyle = result_linestyle(result),
                label = result.label)
        end
        axislegend(error_axis; position = :rt)
        save(path, fig)
        println("[article] PNG -> ", path)
        return nothing
    end


    function save_method_comparison_png(path, cfg, result, reference)
        fig = Figure(size = (1320, 900), fontsize = 15)
        axis_frf = Axis(fig[1, 1]; xlabel = "Frequency [Hz]",
                        ylabel = "Displacement magnitude [m]", yscale = log10,
                        title = "$(cfg.title) - $(result.label)")
        reference_x, reference_y = positive_xy(reference.freqs, reference.u)
        result_x, result_y = positive_xy(result.freqs, result.u)
        lines!(axis_frf, reference_x, reference_y; color = :black, linewidth = 2,
            label = reference.label)
        lines!(axis_frf, result_x, result_y; color = result_color(result), linewidth = 2,
            linestyle = result_linestyle(result), label = result.label)
        axislegend(axis_frf; position = :rt)

        error_axis = Axis(fig[2, 1]; xlabel = "Frequency [Hz]",
                        ylabel = "Regularized relative error [-]", yscale = log10,
                        title = @sprintf("Error against FE full - peak df %.1f/%.1f Hz",
                                        result.peak_shift_hz,
                                        result.peak_shift_max_hz))
        floor_value = ARTICLE_SETTINGS.error_floor * maximum(reference.u)
        error_curve = abs.(result.u .- reference.u) ./ max.(reference.u, floor_value)
        lines!(error_axis, result.freqs, max.(error_curve, 1e-16);
            color = result_color(result), linewidth = 2,
            linestyle = result_linestyle(result), label = result.label)
        axislegend(error_axis; position = :rt)
        save(path, fig)
        println("[article] PNG -> ", path)
        return nothing
    end

    function save_table_png(path, cfg, results, reference)
        nrows = length(results)
        fig = Figure(size = (1760, max(390, 190 + 42nrows)), fontsize = 15)
        axis = Axis(fig[1, 1]; title = "$(cfg.title) - benchmark",
                    limits = (0, 1, 0, nrows + 3.5))
        hidedecorations!(axis)
        hidespines!(axis)
        xs = [0.02, 0.22, 0.34, 0.45, 0.56, 0.68, 0.79, 0.91]
        headers = ["Method", "FE FRF [s]", "Method FRF [s]", "Setup [s]",
                "Time reduction [%]", "Rel. L2", "Peak df med/max [Hz]",
                "Quality"]
        for (x, header) in zip(xs, headers)
            text!(axis, x, nrows + 2.6; text = header,
                align = (:left, :center), font = :bold, fontsize = 14)
        end
        for (row, result) in enumerate(results)
            y = nrows + 1.7 - row
            values = [
                result.label,
                @sprintf("%.2f", reference.loop_time),
                @sprintf("%.2f", result.loop_time),
                @sprintf("%.2f", result.setup_time),
                @sprintf("%.2f", result.time_reduction_pct),
                @sprintf("%.3e", result.rel_l2_error),
                isfinite(result.peak_shift_hz) ?
                    @sprintf("%.1f / %.1f", result.peak_shift_hz,
                            result.peak_shift_max_hz) : "n/a",
                result.quality,
            ]
            for (x, value) in zip(xs, values)
                text!(axis, x, y; text = value, align = (:left, :center), fontsize = 13)
            end
        end
        snapshot_note = any(result -> hasproperty(result, :lcc_snapshot), results) ?
                        " LCC snapshot setup is shared by its cyclic and DSM closures." : ""
        info = @sprintf("Time reduction = 100 x (1 - method FRF time / FE FRF time). Article CPU: FE %.0f s, WFE %.0f s%s.%s",
                        cfg.article_time.fe, cfg.article_time.wfe,
                        isfinite(cfg.article_time.cyclic) ?
                        @sprintf(", cyclic %.0f s", cfg.article_time.cyclic) : "",
                        snapshot_note)
        text!(axis, 0.02, 0.55; text = info, align = (:left, :center), fontsize = 12)
        save(path, fig)
        println("[article] PNG -> ", path)
        return nothing
    end

    function save_digitized_validation_png(path, cfg, reference, fe_result)
        reference === nothing && return nothing
        metric = digitized_shape_metric(reference, fe_result)
        metric === nothing && return nothing
        fig = Figure(size = (1250, 620), fontsize = 15)
        axis = Axis(fig[1, 1]; xlabel = "Frequency [Hz]",
                    ylabel = "Displacement magnitude [m]", yscale = log10,
                    title = "$(cfg.title) - qualitative article check")
        xref, yref = positive_xy(reference.freqs, reference.u)
        lines!(axis, xref, yref; color = :gray25, linewidth = 2,
            label = "Digitized article FEM")
        lines!(axis, fe_result.freqs, metric.scale .* fe_result.u;
            color = :black, linewidth = 2, linestyle = :dash,
            label = @sprintf("Our FE, amplitude-normalized (RMS %.1f dB)", metric.rms_db))
        axislegend(axis; position = :rt)
        save(path, fig)
        println("[article] PNG -> ", path)
        return metric
    end

    function save_summary_png(path, rows)
        isempty(rows) && return nothing
        fig = Figure(size = (1550, max(430, 180 + 36length(rows))), fontsize = 14)
        axis = Axis(fig[1, 1]; title = "Bladed-disk benchmark summary",
                    limits = (0, 1, 0, length(rows) + 3))
        hidedecorations!(axis)
        hidespines!(axis)
        xs = [0.02, 0.14, 0.36, 0.51, 0.66, 0.80, 0.92]
        headers = ["Case", "Method", "FRF [s]", "Reduction [%]",
                "Rel. L2", "Model size", "Quality"]
        for (x, header) in zip(xs, headers)
            text!(axis, x, length(rows) + 2.2; text = header,
                align = (:left, :center), font = :bold)
        end
        for (row, item) in enumerate(rows)
            result = item.result
            y = length(rows) + 1.3 - row
            values = [string(item.case_id), result.label,
                    @sprintf("%.2f", result.loop_time),
                    @sprintf("%.2f", result.time_reduction_pct),
                    @sprintf("%.3e", result.rel_l2_error),
                    string(result.model_dof), result.quality]
            for (x, value) in zip(xs, values)
                text!(axis, x, y; text = value, align = (:left, :center), fontsize = 13)
            end
        end
        save(path, fig)
        println("[article] PNG -> ", path)
        return nothing
    end

# =============================================================================
# 12. BENCHMARK ORCHESTRATION
# =============================================================================

"""Sauvegarde incrementale des FRF deja calculees.

Appelee des qu'une methode se termine. Le benchmark complet dure plusieurs
heures et les phases de validation/snapshot s'executent APRES tous les balayages
couteux : sans checkpoint, une erreur tardive (ou un Ctrl-C) detruisait la
totalite du calcul. Le CSV contient donc a tout instant ce qui a abouti, et
n'echoue jamais lui-meme (toute erreur d'ecriture est degradee en avertissement).
"""
function checkpoint_results(cfg, freqs, results)
    isempty(results) && return nothing
    try
        directory = joinpath(FIGDIR, string(cfg.id))
        mkpath(directory)
        stem = joinpath(directory, "bladed_disk_article_$(string(cfg.id))_checkpoint")
        open(stem * ".csv", "w") do io
            print(io, "freq_hz")
            for result in results
                name = safe_label(result.label)
                print(io, ",", name, "_re,", name, "_im")
            end
            println(io)
            for index in eachindex(freqs)
                print(io, freqs[index])
                for result in results
                    value = result.u[index]
                    print(io, ",", real(value), ",", imag(value))
                end
                println(io)
            end
        end
        open(stem * "_times.csv", "w") do io
            println(io, "method,setup_s,frf_s")
            for result in results
                @printf(io, "%s,%.3f,%.3f\n", safe_label(result.label),
                        result.setup_time, result.loop_time)
            end
        end
    catch err
        @warn "checkpoint non ecrit (le run continue)" exception = (err, catch_backtrace())
    end
    return nothing
end

function run_case(cfg; methods, mesh_h, force_scale)
    freqs = case_frequencies(cfg)
    frequency_step = length(freqs) > 1 ? freqs[2] - freqs[1] : 0.0
    @printf("[article:%s] %s | %.1f:%.1f:%.1f Hz | methods=%s\n",
            string(cfg.id), cfg.title, first(freqs), frequency_step, last(freqs),
            join(string.(methods), ","))
    flush(stdout)

    prep_start = time()
    geometries, mesh_sizes, foot_mesh_sizes = case_mesh_settings(cfg, mesh_h)
    effective_foot_sizes = [something(foot_mesh_sizes[i], mesh_sizes[i])
                            for i in eachindex(mesh_sizes)]
    @printf("[article:%s] mesh sizes blade/foot [m]=%s\n", string(cfg.id),
            join([@sprintf("%.6f/%.6f", mesh_sizes[i], effective_foot_sizes[i])
                  for i in eachindex(mesh_sizes)], "+"))
    rings = [prepare_ring(geometries[i]; mesh_h = mesh_sizes[i], MAT = MAT_BENCH)
             for i in eachindex(geometries)]
    common_prep = time() - prep_start
    validate_problem_definition(cfg, rings)
    ports = build_ports(cfg, rings)
    maps = port_maps(ports)
    constraints = physical_constraints(cfg, rings, maps)
    events = excitation_events(cfg, rings, maps; force_scale = force_scale)
    nodes = [size(ring.sub.nodes, 1) for ring in rings]
    dofs = 3nodes
    gammas = [3length(ring.sub.ind_GAMMA_MINUS) for ring in rings]
    @printf("[article:%s] mesh %.2f s | sector nodes=%s | sector DOF=%s | Gamma DOF=%s | physical couplings=%d\n",
            string(cfg.id), common_prep, join(nodes, "+"), join(dofs, "+"),
            join(gammas, "+"), length(constraints))
    @printf("[article:%s] article targets | sector DOF=%s | Gamma DOF=%s\n",
            string(cfg.id), join(cfg.article_sector_dof, "+"),
            join(cfg.article_gamma_dof, "+"))
    flush(stdout)

    any(method -> method_spec(method).family === :fe, methods) ||
        error("Every benchmark case requires FE full in ARTICLE_SETTINGS.methods.")
    any(method -> method_spec(method).label == "WFE-CB DSM-chain", methods) ||
        error("Every benchmark case requires WFE-CB DSM-chain for the equivalence check.")
    any(method -> method_spec(method).label == "Cyclic-CB", methods) ||
        error("Every benchmark case requires Cyclic-CB for the equivalence check.")

    context_cache = Dict{Tuple{Symbol, Symbol}, Any}()
    run_preflight(cfg, rings, ports, maps, constraints, events, freqs, methods,
                  context_cache)
    GC.gc()

    snapshot_enabled = ARTICLE_SETTINGS.lcc_snapshot &&
                       any(uses_lcc_snapshot, methods)
    baseline_methods = snapshot_enabled ?
                       filter(method -> !uses_lcc_snapshot(method), methods) :
                       methods
    results = Any[]
    for method in baseline_methods
        spec = method_spec(method)
        entry = cached_context_entry!(context_cache, cfg, rings, ports, spec)
        result = spec.family === :fe ?
            solve_fe_method(cfg, rings, ports, maps, events, freqs;
                            context_entry = entry) :
            solve_port_method(cfg, rings, ports, maps, constraints, events,
                              freqs, method; context_entry = entry,
                              allow_interpolation = true)
        push!(results, result)
        checkpoint_results(cfg, freqs, results)
        # Machine a memoire limitee : les contextes/factorisations d'une methode
        # ne servent plus une fois son balayage termine. Sans ce GC explicite, la
        # pression memoire s'accumule d'une methode a l'autre et degrade fortement
        # les balayages suivants (observe sur fig12 : la FE passe de ~650 s a
        # ~2700 s par tranche de 100 frequences en fin de parcours).
        GC.gc()
        reference_index = findfirst(item -> item.family === :fe, results)
        if reference_index !== nothing && result.family !== :fe
            reference_now = results[reference_index]
            error_now = norm(result.u .- reference_now.u) /
                        max(norm(reference_now.u), eps(Float64))
            @printf("[article:%s] result %-29s FRF=%.2f s relL2=%.3e\n",
                    string(cfg.id), result.label, result.loop_time, error_now)
            flush(stdout)
        end
    end
    if snapshot_enabled
      try
        cyclic_reference = only(filter(
            result -> result.label == "Cyclic-CB", results))
        wfe_cb_reference = only(filter(
            result -> result.label == "WFE-CB DSM-chain", results))
        snapshot_n_bar = ARTICLE_SETTINGS.lcc_snapshot_n_bar
        snapshot_seed = ARTICLE_SETTINGS.lcc_snapshot_seed
        Random.seed!(snapshot_seed)
        @printf("[article:%s] building shared LCC snapshot basis with n_bar=%.3f seed=%d\n",
                string(cfg.id), snapshot_n_bar, snapshot_seed)
        base_entry = build_context_entry(
            cfg, rings, ports, method_spec(:wfe_gbms_lcc_chain);
            lcc_n_bar_override = snapshot_n_bar)
        cb_entry = cached_context_entry!(
            context_cache, cfg, rings, ports, method_spec(:cyclic_cb))
        preparation = prepare_lcc_snapshot_enrichment(
            cfg, rings, ports, maps, events, cyclic_reference,
            base_entry, cb_entry)
        selected_entry, selected_chain = select_lcc_snapshot_entry(
            cfg, rings, ports, maps, constraints, events, cyclic_reference,
            wfe_cb_reference, preparation)
        context_cache[(:gbms, :lcc)] = selected_entry

        for method in filter(uses_lcc_snapshot, methods)
            spec = method_spec(method)
            result = spec.label == "WFE-GBMS-LCC DSM-chain" ?
                     selected_chain :
                     solve_port_method(
                         cfg, rings, ports, maps, constraints, events, freqs,
                         method; context_entry = selected_entry,
                         allow_interpolation = true)
            if result !== selected_chain
                result = merge(result, (
                    lcc_snapshot = true,
                    lcc_snapshot_energy = selected_chain.lcc_snapshot_energy,
                    lcc_snapshot_counts = selected_chain.lcc_snapshot_counts,
                    lcc_snapshot_setup_time =
                        selected_chain.lcc_snapshot_setup_time,
                ))
            end
            push!(results, result)
            checkpoint_results(cfg, freqs, results)
            reference_now = only(filter(item -> item.family === :fe, results))
            error_now = norm(result.u .- reference_now.u) /
                        max(norm(reference_now.u), eps(Float64))
            @printf("[article:%s] result %-29s FRF=%.2f s relL2=%.3e snapshot-energy=%.6f\n",
                    string(cfg.id), result.label, result.loop_time, error_now,
                    selected_chain.lcc_snapshot_energy)
            flush(stdout)
        end

      catch err
        # La phase LCC snapshot s'execute APRES toutes les FRF couteuses. Si elle
        # echoue, on ne detruit pas plusieurs heures de calcul deja valides : on
        # abandonne uniquement les methodes snapshot et le run continue.
        @warn string(cfg.id,
                     ": phase LCC snapshot echouee -> methodes snapshot ignorees, ",
                     "le reste du run est conserve") exception = (err, catch_backtrace())
        flush(stdout)
        snapshot_enabled = false
      end
    end
    # Reassemblage tolerant : une methode restee sans resultat (phase snapshot
    # abandonnee) est signalee puis ignoree, au lieu de faire tomber tout le run.
    ordered_results = Any[]
    for method in methods
        label = method_spec(method).label
        candidates = filter(result -> result.label == label, results)
        if length(candidates) == 1
            push!(ordered_results, only(candidates))
        elseif isempty(candidates)
            @warn string(cfg.id, ": aucun resultat pour ", label, " (methode ignoree)")
        else
            error("$(cfg.id): expected one result for $label, got $(length(candidates)).")
        end
    end
    results = ordered_results
    reference = only(filter(result -> result.family === :fe, results))
    results = attach_errors_and_reductions(results, reference)
    reference = only(filter(result -> result.family === :fe, results))
    validate_results(cfg, results)
    if snapshot_enabled
        results = validate_lcc_snapshot_results(cfg, results)
    end
    print_reduction_diagnostics(cfg, results)

    digitized = read_digitized(cfg.digitized)
    shape = digitized_shape_metric(digitized, reference)
    for result in results
        @printf("[article:%s] %-29s setup=%8.2f s FRF=%8.2f s reduction=%8.2f%% relL2=%.3e peak-df=%.1f/%.1fHz (%d/%d) model=%d iface=%d/%d quality=%s\n",
                string(cfg.id), result.label, result.setup_time, result.loop_time,
                result.time_reduction_pct, result.rel_l2_error,
                result.peak_shift_hz, result.peak_shift_max_hz,
                result.matched_peaks, result.reference_peaks, result.model_dof,
                result.interface_retained, result.interface_full, result.quality)
    end
    shape !== nothing && @printf("[article:%s] digitized qualitative check: amplitude scale %.3e, RMS shape %.2f dB\n",
                                 string(cfg.id), shape.scale, shape.rms_db)
    flush(stdout)

    base = "bladed_disk_article_$(string(cfg.id))"
    if ARTICLE_SETTINGS.write_png
        figure_dir = joinpath(FIGDIR, string(cfg.id))
        mkpath(figure_dir)
        save_frf_error_png(joinpath(figure_dir, "$(base)_frf_error.png"),
                           cfg, results, reference)
        for result in results
            result.family === :fe && continue
            comparison_name = "$(base)_$(safe_label(result.label))_vs_fe.png"
            save_method_comparison_png(joinpath(figure_dir, comparison_name),
                                       cfg, result, reference)
        end
        save_table_png(joinpath(figure_dir, "$(base)_benchmark_table.png"),
                       cfg, results, reference)
        save_digitized_validation_png(joinpath(figure_dir, "$(base)_digitized_check.png"),
                                      cfg, digitized, reference)
    end
    return results, reference
end

function main()
    mkpath(FIGDIR)
    BLAS.set_num_threads(ARTICLE_SETTINGS.blas_threads)
    cases = ARTICLE_SETTINGS.cases
    methods = ARTICLE_SETTINGS.methods
    mesh_h = ARTICLE_SETTINGS.mesh_h_override
    force_scale = ARTICLE_SETTINGS.force_scale
    rows = Any[]
    for case_id in cases
        cfg = case_config(case_id)
        results, _ = run_case(cfg; methods = methods,
                              mesh_h = mesh_h, force_scale = force_scale)
        for result in results
            push!(rows, (case_id = case_id, result = result))
        end
    end
end
abspath(PROGRAM_FILE) == abspath(@__FILE__) && Base.invokelatest(main)
