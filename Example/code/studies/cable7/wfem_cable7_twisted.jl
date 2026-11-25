# include(joinpath(@__DIR__, "wfem_cable7_base.jl"))
# include(joinpath(@__DIR__, "..", "..", "dispersion", "dispersion_plots.jl"))

# 1. DEPENDENCIES

using CairoMakie

using PeriodicStructures: compute_dispersion,
             gbms_reduce_cell

# 2. ARTICLE REFERENCE AND CONTACT LOADS

function treyssede2016_fig5_reference(; rc::Real = 2.7e-3)
    rp = 0.967 * rc
    phi = deg2rad(7.9)
    L1 = 2 * pi * (rc + rp) / tan(phi)
    return (
        source = "Treyssede 2016, Dispersion curve veering of longitudinal guided waves, Fig. 5",
        alpha_deg = 7.9,
        rc = Float64(rc),
        rp_over_rc = 0.967,
        L1 = L1,
        tau1 = 2 * pi / L1,
        epsilon = 0.006,
        E = 2.17e11,
        nu = 0.28,
        rho = 7800.0,
        n1 = 0,
        notch_Omega = 0.43,
        Omega_max = 1.8,
        note = "Loaded seven-wire strand; stick contact; expected L(0,1) veering near Omega = omega*rc/cs ~= 0.43.",
    )
end

treyssede2026_twisted7_reference(; r0::Real = 2.7e-3) =
    treyssede2016_fig5_reference(rc = r0)

function costello_contact_force_per_length(; E::Real = 2.17e11,
                                           nu::Real = 0.28,
                                           rc::Real = 2.7e-3,
                                           rp::Real = 0.967 * rc,
                                           alpha_deg::Real = 7.9,
                                           epsilon::Real = 0.006)
    phi = deg2rad(alpha_deg)
    dphi = -(((1 + nu) * tan(phi) + nu * rc / rp) * epsilon) /
            (1 + (1 + nu) * tan(phi)^2)

    tau_p = sin(phi) * cos(phi) / (rc + rp)
    kappa_p = sin(phi)^2 / (rc + rp)
    axial_term = epsilon + rp * dphi * tan(phi) / (rc + rp)
    delta_kappa = 2 * tau_p * dphi + nu * axial_term * kappa_p
    delta_tau = -(2 * kappa_p - 1 / (rc + rp)) * dphi + nu * axial_term * tau_p

    g = (pi / 4) * rp * delta_kappa
    h = (pi / (4 * (1 + nu))) * rp * delta_tau
    t_costello = pi * (epsilon + dphi * tan(phi))
    n_costello = kappa_p * rp * h - tau_p * rp * g
    signed_N0 = E * rp^2 * (n_costello * tau_p - t_costello * kappa_p)
    N0 = abs(signed_N0)

    return (
        N0 = N0,
        signed_N0 = signed_N0,
        delta_phi = dphi,
        tau_p = tau_p,
        kappa_p = kappa_p,
    )
end

function appendix_line_contact_load_seven_wire(; E::Real = 2.17e11,
                                               rc::Real = 2.7e-3,
                                               rp::Real = 0.967 * rc,
                                               alpha_deg::Real = 7.9,
                                               epsilon::Real = 0.006)
    phi = deg2rad(alpha_deg)
    n0 = 1
    n1 = 6
    A0 = pi * rc^2
    A1 = pi * rp^2
    F = (n0 * E * A0 + n1 * E * A1 * cos(phi)) * epsilon
    denom = n0 * E * A0 + n1 * E * A1 * cos(phi)^3
    T1 = E * A1 * cos(phi)^2 * F / denom
    kappa1 = sin(phi)^2 / (rc + rp)
    P1 = T1 * kappa1
    return (
        F = F,
        T1 = T1,
        kappa1 = kappa1,
        P1 = P1,
        N0 = P1,
    )
end

function hertz_half_width_parallel_cylinders(N0::Real; E::Real = 2.17e11,
                                             nu::Real = 0.28,
                                             rc::Real = 2.7e-3,
                                             rp::Real = 0.967 * rc)
    Rstar = rc * rp / (rc + rp)
    return sqrt(max(0.0, 8 * N0 * Rstar * (1 - nu^2) / (pi * E)))
end

# 3. STATIC RESPONSE AND FIGURE-4 VALIDATION

function costello_static_response(; E::Real = 2.17e11,
                                  nu::Real = 0.28,
                                  rc::Real = 2.7e-3,
                                  rp::Real = 0.967 * rc,
                                  alpha_deg::Real = 7.9,
                                  epsilon::Real = 0.006,
                                  beta::Real = 0.0)
    phi = deg2rad(alpha_deg)
    delta_phi = (beta - ((1 + nu) * tan(phi) + nu * rc / rp) * epsilon) /
                (1 + (1 + nu) * tan(phi)^2)

    tau_p = sin(phi) * cos(phi) / (rc + rp)
    kappa_p = sin(phi)^2 / (rc + rp)
    axial_term = epsilon + rp * delta_phi * tan(phi) / (rc + rp)
    delta_kappa = 2 * tau_p * delta_phi + nu * axial_term * kappa_p
    delta_tau = -(2 * kappa_p - 1 / (rc + rp)) * delta_phi +
                nu * axial_term * tau_p

    g = (pi / 4) * rp * delta_kappa
    h = (pi / (4 * (1 + nu))) * rp * delta_tau
    t = pi * (epsilon + delta_phi * tan(phi))
    n = kappa_p * rp * h - tau_p * rp * g

    F0 = E * rc^2 * pi * epsilon +
         6 * E * rp^2 * (t * cos(phi) + n * sin(phi))
    M0 = E * rc^3 * (pi * rc / (4 * (1 + nu) * rp)) * beta +
         6 * E * rp^3 * (
             (rc + rp) / rp * (t * sin(phi) - n * cos(phi)) +
             h * cos(phi) + g * sin(phi)
         )

    signed_N0 = E * rp^2 * (n * tau_p - t * kappa_p)
    N0 = abs(signed_N0)
    a_contact = hertz_half_width_parallel_cylinders(N0;
                                                    E = E, nu = nu,
                                                    rc = rc, rp = rp)

    return (
        epsilon = Float64(epsilon),
        beta = Float64(beta),
        delta_phi = delta_phi,
        F0 = F0,
        M0 = M0,
        N0 = N0,
        signed_N0 = signed_N0,
        a_contact = a_contact,
        F_norm = F0 / (E * pi * rc^2),
        M_norm = M0 / (E * pi * rc^3),
        N_norm = N0 / (E * pi * rc),
        a_over_rc = a_contact / rc,
        t = t,
        n = n,
        g = g,
        h = h,
        tau_p = tau_p,
        kappa_p = kappa_p,
    )
end

function treyssede2016_fig4_curves(; epsilon_max::Real = 0.006,
                                   n_points::Int = 61,
                                   kwargs...)
    epsilons = collect(range(0.0, Float64(epsilon_max); length = n_points))
    responses = [costello_static_response(; epsilon = eps, kwargs...)
                 for eps in epsilons]
    return (
        epsilon = epsilons,
        F_norm = [r.F_norm for r in responses],
        M_norm = [r.M_norm for r in responses],
        N_norm = [r.N_norm for r in responses],
        a_over_rc = [r.a_over_rc for r in responses],
        responses = responses,
    )
end

function validate_treyssede2016_fig4(; epsilon_ref::Real = 0.006,
                                     verbose::Bool = true,
                                     kwargs...)
    response = costello_static_response(; epsilon = epsilon_ref, kwargs...)
    article_F0 = 190.1e3
    article_M0 = 118.1
    article_a_over_rc = 1.40e-2

    rows = [
        (
            quantity = "F0 kN",
            computed = response.F0 / 1e3,
            reference = article_F0 / 1e3,
            rel_error = abs(response.F0 - article_F0) / article_F0,
        ),
        (
            quantity = "M0 N.m",
            computed = response.M0,
            reference = article_M0,
            rel_error = abs(response.M0 - article_M0) / article_M0,
        ),
        (
            quantity = "a/rc",
            computed = response.a_over_rc,
            reference = article_a_over_rc,
            rel_error = abs(response.a_over_rc - article_a_over_rc) / article_a_over_rc,
        ),
    ]

    ok = all(row.rel_error <= 0.05 for row in rows if row.quantity != "M0 N.m") &&
         all(row.rel_error <= 0.25 for row in rows if row.quantity == "M0 N.m")

    if verbose
        println("[Treyssede 2016 Fig. 4] static Costello/Hertz check at epsilon = ",
                epsilon_ref)
        @printf("    %-10s  %-14s  %-14s  %-12s\n",
                "quantity", "computed", "paper", "rel error")
        for row in rows
            @printf("    %-10s  %-14.6g  %-14.6g  %-12.3e\n",
                    row.quantity, row.computed, row.reference, row.rel_error)
        end
        @printf("    normalized endpoint: F0/(E*pi*rc^2)=%.6g, M0/(E*pi*rc^3)=%.6g, N0/(E*pi*rc)=%.6g\n",
                response.F_norm, response.M_norm, response.N_norm)
        println("    status : ", ok ? "ok" : "outside tolerance")
    end

    return (
        ok = ok,
        response = response,
        rows = rows,
    )
end

function plot_treyssede2016_fig4(curves;
                                 savepath = joinpath(@__DIR__, "figure", "fig4", "treyssede2016_fig4_static.png"),
                                 title = "Seven-wire strand — static validation")
    CM = CairoMakie
    fig = CM.Figure(size = (900, 650), fontsize = 13)
    eps_milli = curves.epsilon .* 1e3

    ax1 = CM.Axis(fig[1, 1], xlabel = "epsilon x 1e-3",
                  ylabel = "F0 / (E*pi*rc^2)", title = "(a)")
    ax2 = CM.Axis(fig[1, 2], xlabel = "epsilon x 1e-3",
                  ylabel = "M0 / (E*pi*rc^3)", title = "(b)")
    ax3 = CM.Axis(fig[2, 1], xlabel = "epsilon x 1e-3",
                  ylabel = "N0 / (E*pi*rc)", title = "(c)")
    ax4 = CM.Axis(fig[2, 2], xlabel = "N0 / (E*pi*rc)",
                  ylabel = "a / rc", title = "(d)")

    CM.lines!(ax1, eps_milli, curves.F_norm; color = :black, linewidth = 1.6)
    CM.lines!(ax2, eps_milli, curves.M_norm; color = :black, linewidth = 1.6)
    CM.lines!(ax3, eps_milli, curves.N_norm; color = :black, linewidth = 1.6)
    CM.lines!(ax4, curves.N_norm, curves.a_over_rc; color = :black, linewidth = 1.6)

    CM.scatter!(ax1, eps_milli, curves.F_norm; color = (:black, 0.55), markersize = 5)
    CM.scatter!(ax2, eps_milli, curves.M_norm; color = (:black, 0.55), markersize = 5)
    CM.scatter!(ax3, eps_milli, curves.N_norm; color = (:black, 0.55), markersize = 5)
    CM.scatter!(ax4, curves.N_norm, curves.a_over_rc; color = (:black, 0.55), markersize = 5)

    CM.xlims!(ax1, 0.0, 8.0);    CM.ylims!(ax1, 0.0, 0.04)
    CM.xlims!(ax2, 0.0, 8.0);    CM.ylims!(ax2, 0.0, 0.01)
    CM.xlims!(ax3, 0.0, 8.0);    CM.ylims!(ax3, 0.0, 6e-5)
    CM.xlims!(ax4, 0.0, 6e-5);   CM.ylims!(ax4, 0.0, 0.014)

    CM.Label(fig[0, :], title; fontsize = 18, font = :bold)
    CM.save(savepath, fig)
    println("    saved figure : ", savepath)
    return fig
end

function run_treyssede2016_fig4_validation(; save_fig::Bool = true,
                                           fig_savepath = joinpath(@__DIR__, "figure", "fig4", "treyssede2016_fig4_static.png"),
                                           epsilon_max::Real = 0.006,
                                           n_points::Int = 61,
                                           verbose::Bool = true,
                                           kwargs...)
    curves = treyssede2016_fig4_curves(epsilon_max = epsilon_max,
                                       n_points = n_points;
                                       kwargs...)
    check = validate_treyssede2016_fig4(epsilon_ref = epsilon_max;
                                        verbose = verbose,
                                        kwargs...)
    fig = save_fig ? plot_treyssede2016_fig4(curves; savepath = fig_savepath) :
          nothing

    return (
        curves = curves,
        check = check,
        fig = fig,
    )
end

geometric_interpenetration_line_contact(a::Real; rc::Real = 2.7e-3,
                                        rp::Real = 0.967 * rc) =
    a^2 * (1 / rc + 1 / rp) / 2

# 4. LOADED GEOMETRY AND CELL BUILDERS

function appendix_updated_layer1_geometry(ref, contact)
    R_rest = contact.rc + contact.rp
    R_updated = R_rest - contact.delta_geo
    L1_updated = ref.L1 * (1 + contact.epsilon)
    alpha_updated = atan(2 * pi * R_updated / L1_updated)
    return (
        helix_radius = R_updated,
        L1 = L1_updated,
        cell_length = L1_updated / 6,
        alpha_deg = rad2deg(alpha_updated),
    )
end

function treyssede2016_contact_summary(; rc::Real = 2.7e-3,
                                        rp_over_rc::Real = 0.967,
                                        E::Real = 2.17e11,
                                        nu::Real = 0.28,
                                        epsilon::Real = 0.006,
                                        alpha_deg::Real = 7.9)
    rp = rp_over_rc * rc
    load = costello_static_response(E = E, nu = nu, rc = rc, rp = rp,
                                    alpha_deg = alpha_deg,
                                    epsilon = epsilon)
    a_contact = hertz_half_width_parallel_cylinders(load.N0; E = E, nu = nu,
                                                    rc = rc, rp = rp)
    delta_geo = geometric_interpenetration_line_contact(a_contact; rc = rc, rp = rp)
    return merge(load, (
        rc = Float64(rc),
        rp = Float64(rp),
        epsilon = Float64(epsilon),
        alpha_deg = Float64(alpha_deg),
        P1 = load.N0,
        a_contact = a_contact,
        a_over_rc = a_contact / rc,
        delta_geo = delta_geo,
        delta_geo_over_rc = delta_geo / rc,
        contact_formula = :costello_b4_hertz,
        n_contact_nodes_reference = 13,
    ))
end

function print_treyssede2016_reference_summary(ref, contact)
    println("[Treyssede 2016 Fig. 5 reference]")
    @printf("    rc = %.4g m, rp/rc = %.4f, phi = %.3f deg, nu = %.3f, epsilon = %.4f\n",
            ref.rc, ref.rp_over_rc, ref.alpha_deg, ref.nu, ref.epsilon)
    @printf("    L1 = %.6g m, tau1 = %.6g 1/m\n", ref.L1, ref.tau1)
    @printf("    Omega range = [0, %.3f], notch Omega ~= %.3f\n",
            ref.Omega_max, ref.notch_Omega)
    @printf("    Costello B.4 + Hertz Eq.(6): N0 = %.4g N/m, a/rc = %.4g, reference contact nodes = %d\n",
            contact.N0, contact.a_over_rc, contact.n_contact_nodes_reference)
    @printf("    static check: F0 = %.4g kN, M0 = %.4g N.m\n",
            contact.F0 / 1e3, contact.M0)
    @printf("    geometric interpenetration: delta1/rc = %.4g\n",
            contact.delta_geo_over_rc)
    println("    model note : Hertz contact width is imposed geometrically.")
    return nothing
end

function build_treyssede2016_fig5_cell(; element_type::Symbol = :Tet4,
                                        n_layers::Int = 4,
                                        r0::Real = 2.7e-3,
                                        outer_radius_ratio::Real = 0.967,
                                        E::Real = 2.17e11,
                                        nu::Real = 0.28,
                                        rho::Real = 7800.0,
                                        epsilon::Real = 0.006,
                                        cable_thickness::Union{Nothing,Real} = nothing,
                                        use_hertz_contact_geometry::Bool = true,
                                        contact_nodes::Int = 13,
                                        output_file::String = "",
                                        show_gui::Bool = false,
                                        kwargs...)
    ref = treyssede2016_fig5_reference(rc = r0)
    r1 = outer_radius_ratio * r0
    contact = treyssede2016_contact_summary(rc = r0,
                                            rp_over_rc = outer_radius_ratio,
                                            E = E,
                                            nu = nu,
                                            epsilon = epsilon,
                                            alpha_deg = ref.alpha_deg)
    updated = appendix_updated_layer1_geometry(ref, contact)
    helix_radius = use_hertz_contact_geometry ? updated.helix_radius : r0 + r1
    alpha_eff = use_hertz_contact_geometry ? updated.alpha_deg : ref.alpha_deg
    cell_length = cable_thickness === nothing && use_hertz_contact_geometry ?
                  updated.cell_length :
                  cable_thickness
    mesh_contact_h = use_hertz_contact_geometry ?
                     contact.a_contact / max(1, (contact_nodes - 1) / 2) :
                     nothing

    return build_cable7_cell(;
        element_type = element_type,
        n_layers = n_layers,
        alpha_deg = alpha_eff,
        cable_thickness = cell_length,
        r_center = r0,
        r_outer = r1,
        helix_radius = helix_radius,
        E = E,
        nu = nu,
        rho = rho,
        mesh_contact_h = mesh_contact_h,
        contact_half_width = use_hertz_contact_geometry ? contact.a_contact : nothing,
        contact_nodes = use_hertz_contact_geometry ? contact_nodes : 1,
        output_file = output_file,
        show_gui = show_gui,
        kwargs...,
    )
end

build_treyssede2026_twisted7_cell(; kwargs...) =
    build_treyssede2016_fig5_cell(; kwargs...)

function show_treyssede2016_fig5_mesh(; element_type::Symbol = :Tet4,
                                      n_layers::Int = 4,
                                      element_order::Int = 1,
                                      r0::Real = 2.7e-3,
                                      outer_radius_ratio::Real = 0.967,
                                      epsilon::Real = 0.006,
                                      cable_thickness::Union{Nothing,Real} = nothing,
                                      use_hertz_contact_geometry::Bool = true,
                                      contact_nodes::Int = 13,
                                      output_file::String = "",
                                      show_gui::Bool = true,
                                      kwargs...)
    ref = treyssede2016_fig5_reference(rc = r0)
    r1 = outer_radius_ratio * r0
    contact = treyssede2016_contact_summary(rc = r0,
                                            rp_over_rc = outer_radius_ratio,
                                            epsilon = epsilon,
                                            alpha_deg = ref.alpha_deg)
    updated = appendix_updated_layer1_geometry(ref, contact)
    helix_radius = use_hertz_contact_geometry ? updated.helix_radius : r0 + r1
    alpha_eff = use_hertz_contact_geometry ? updated.alpha_deg : ref.alpha_deg
    cell_length = cable_thickness === nothing && use_hertz_contact_geometry ?
                  updated.cell_length :
                  cable_thickness
    mesh_contact_h = use_hertz_contact_geometry ?
                     contact.a_contact / max(1, (contact_nodes - 1) / 2) :
                     nothing

    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        generate_cable_mesh_and_retrieve_wfem_data(output_file, element_type, element_order;
            n_layers = n_layers,
            n_cyl = 7,
            show_gui = show_gui,
            alpha_deg = alpha_eff,
            cable_thickness = cell_length,
            r_center = r0,
            r_outer = r1,
            helix_radius = helix_radius,
            mesh_contact_h = mesh_contact_h === nothing ? r0 / 40 : mesh_contact_h,
            contact_half_width = use_hertz_contact_geometry ? contact.a_contact : nothing,
            contact_nodes = use_hertz_contact_geometry ? contact_nodes : 1,
            kwargs...)

    @printf("[Treyssede 2016 mesh] %s, layers=%d, nodes=%d, elements=%d, BACK/FRONT/I=%d/%d/%d\n",
            string(element_type), n_layers, size(nodes_xyz, 1), size(elements, 1),
            length(ind_BACK), length(ind_FRONT), length(ind_I))
    @printf("    contact formula: %s, N0 = %.4g N/m, a/rc = %.6g, contact nodes = %d\n",
            string(contact.contact_formula), contact.N0, contact.a_over_rc, contact_nodes)

    return (
        elements = elements,
        nodes = nodes_xyz,
        ind_BACK = ind_BACK,
        ind_FRONT = ind_FRONT,
        ind_I = ind_I,
    )
end

show_treyssede2026_twisted7_mesh(; kwargs...) =
    show_treyssede2016_fig5_mesh(; kwargs...)

# 5. REDUCTION AND DISPERSION

function compute_twisted7_dispersion(cell;
                                     Omega_min::Real = 0.02,
                                     Omega_max::Real = 1.8,
                                     n_freq::Int = 24,
                                     method::Symbol = :alvaro_sparse,
                                     nev::Int = 80,
                                     partial_solver::Symbol = :auto,
                                     vg_method::Symbol = :energy,
                                     tol_unit::Real = 5e-2,
                                     attn_max::Real = 1e-3,
                                     kL_min::Real = 1e-8,
                                     tol::Real = 1e-8,
                                     restarts::Int = 120,
                                     progress::Bool = true)
    progress && println("      twisted7 scatter sweep ...")
    return compute_dispersion(cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        method = method,
        nev = nev,
        partial_solver = partial_solver,
        vg_method = vg_method,
        tol_unit = tol_unit,
        attn_max = attn_max,
        kL_min = kL_min,
        tol = tol,
        restarts = restarts)
end

function reduce_twisted7_cell(cell;
                              reduction::Symbol = :gbms,
                              Omega_max::Real = 1.8,
                              fmax::Union{Nothing,Real} = nothing,
                              fmax_factor::Real = 10.0,
                              nfixed::Int = 80,
                              n_bar::Real = 6.0,
                              mac_threshold::Real = 0.3,
                              cb_mode::Symbol = :matrix_free,
                              initial_lcc_modes::Union{Nothing,Int} = 400,
                              max_lcc_modes::Union{Nothing,Int} = 800,
                              lcc_growth::Real = 1.5,
                              lcc_eig_tol::Real = 1e-8,
                              lcc_restarts::Int = 200,
                              verbose::Bool = true)
    if reduction === :full
        return (
            reduction = :full,
            cell = cell,
            object = nothing,
            setup_time = 0.0,
        )
    elseif reduction !== :gbms
        error("Unknown twisted reduction: $reduction. Use :gbms or :full.")
    end

    nfixed_eff = min(nfixed, length(cell.dofI))
    fmax_eff = fmax === nothing ?
               fmax_factor * Omega_max * cell.params.cs / (2 * pi * cell.params.a) :
               Float64(fmax)

    verbose && println("[setup] twisted GBMS reduction ...")
    t0 = time()
    gbms = gbms_reduce_cell(cell;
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
                            verbose = verbose)

    return (
        reduction = :gbms,
        cell = gbms.cell,
        object = gbms,
        setup_time = time() - t0,
        nfixed = nfixed_eff,
        fmax = fmax_eff,
    )
end

# 6. PLOTTING AND POINT SELECTION

function plot_twisted7_energy_velocity(disp;
                                       savepath = joinpath(@__DIR__, "figure", "fig5", "treyssede2016_fig5_twisted7.png"),
                                       title = "Loaded seven-wire strand",
                                       ve_min::Real = 0.0,
                                       ve_max::Real = 1.8,
                                       max_modes_per_frequency::Union{Nothing,Int} = 8)
    return plot_energy_velocity(disp; savepath = savepath, title = title,
                                ve_min = ve_min, ve_max = ve_max,
                                max_modes_per_frequency = max_modes_per_frequency)
end

function plot_twisted_contact_sweep_overlay(results;
                                            savepath = joinpath(@__DIR__, "figure", "fig5", "treyssede2016_contact_dispersion_overlay.png"),
                                            title = "Contact refinement sweep",
                                            ve_min::Real = 0.0,
                                            ve_max::Real = 1.8,
                                            max_modes_per_frequency::Union{Nothing,Int} = 8)
    CM = CairoMakie
    fig = CM.Figure(size = (820, 480), fontsize = 14)
    ax = CM.Axis(fig[1, 1],
                 xlabel = L"\Omega = \omega\, r_0 / c_s",
                 ylabel = L"v_e / c_s",
                 title = title)

    keys_sorted = sort(collect(keys(results)))
    palette = CM.cgrad(:viridis, max(length(keys_sorted), 2), categorical = true)
    xmin = Inf
    xmax = -Inf

    for (i, contact_nodes) in enumerate(keys_sorted)
        result = results[contact_nodes]
        disp = result.dispersion
        disp === nothing && continue
        points = twisted7_selected_points(disp;
                                          ve_min = ve_min,
                                          ve_max = ve_max,
                                          max_modes_per_frequency = max_modes_per_frequency)
        isempty(points) && continue
        xs = [row.Omega for row in points]
        ys = [row.ve_over_cs for row in points]
        xmin = min(xmin, minimum(xs))
        xmax = max(xmax, maximum(xs))
        CM.scatter!(ax, xs, ys;
                    color = palette[i],
                    markersize = 5,
                    label = "n=$contact_nodes")
    end

    isfinite(xmin) && isfinite(xmax) && CM.xlims!(ax, xmin, xmax)
    CM.ylims!(ax, ve_min, ve_max)
    CM.axislegend(ax; position = :rb)
    CM.save(savepath, fig)
    println("    saved contact sweep overlay : ", savepath)
    return fig
end

function twisted7_selected_points(disp;
                                  ve_min::Real = 0.0,
                                  ve_max::Real = 1.8,
                                  vp_min::Real = -Inf,
                                  vp_max::Real = Inf,
                                  max_modes_per_frequency::Union{Nothing,Int} = 8)
    return dispersion_points(disp; ve_min = ve_min, ve_max = ve_max,
                             vp_min = vp_min, vp_max = vp_max,
                             max_modes_per_frequency = max_modes_per_frequency)
end

function twisted7_dispersion_points(disp)
    rows = NamedTuple[]
    if hasproperty(disp, :vg_mat)
        for i in eachindex(disp.Omega), j in axes(disp.vg_mat, 2)
            v = disp.vg_mat[i, j]
            isfinite(v) || continue
            push!(rows, (
                branch = j,
                Omega = disp.Omega[i],
                ve_over_cs = v,
            ))
        end
    else
        for i in eachindex(disp.Omega)
            v = disp.vg[i]
            isfinite(v) || continue
            push!(rows, (
                branch = 0,
                Omega = disp.Omega[i],
                ve_over_cs = v,
            ))
        end
    end
    return rows
end

# 7. DISPERSION DIAGNOSTICS

function twisted7_notch_candidates(disp;
                                   Omega_ref::Real = treyssede2016_fig5_reference().notch_Omega,
                                   Omega_window::Real = 0.08,
                                   min_points::Int = 1,
                                   ve_min::Real = 0.0,
                                   ve_max::Real = Inf,
                                   max_modes_per_frequency::Union{Nothing,Int} = nothing)
    rows = NamedTuple[]
    points = twisted7_selected_points(disp;
                                      ve_min = ve_min,
                                      ve_max = ve_max,
                                      max_modes_per_frequency = max_modes_per_frequency)
    branches = sort(unique(row.branch for row in points))

    for branch in branches
        vals = [row for row in points
                if row.branch == branch &&
                   abs(row.Omega - Omega_ref) <= Omega_window &&
                   ve_min <= row.ve_over_cs <= ve_max]
        length(vals) >= min_points || continue
        local_i = argmin([x.ve_over_cs for x in vals])
        row = vals[local_i]
        push!(rows, (
            branch = branch,
            Omega = row.Omega,
            ve_over_cs = row.ve_over_cs,
            distance_to_reference = abs(row.Omega - Omega_ref),
            n_points = length(vals),
        ))
    end

    sort!(rows; by = row -> (row.distance_to_reference, row.ve_over_cs))
    return rows
end

function twisted7_window_points(disp;
                                Omega_ref::Real = treyssede2016_fig5_reference().notch_Omega,
                                Omega_window::Real = 0.08,
                                ve_min::Real = 0.0,
                                ve_max::Real = Inf,
                                max_modes_per_frequency::Union{Nothing,Int} = nothing)
    points = twisted7_selected_points(disp;
                                      ve_min = ve_min,
                                      ve_max = ve_max,
                                      max_modes_per_frequency = max_modes_per_frequency)
    rows = [(
        branch = row.branch,
        Omega = row.Omega,
        ve_over_cs = row.ve_over_cs,
        distance_to_reference = abs(row.Omega - Omega_ref),
    ) for row in points
        if abs(row.Omega - Omega_ref) <= Omega_window]

    sort!(rows; by = row -> (row.distance_to_reference, row.ve_over_cs))
    return rows
end

function print_twisted7_window_summary(disp;
                                       Omega_ref::Real = treyssede2016_fig5_reference().notch_Omega,
                                       Omega_window::Real = 0.08)
    idx_window = findall(i -> abs(disp.Omega[i] - Omega_ref) <= Omega_window,
                         eachindex(disp.Omega))
    println("    finite points near notch window:")
    @printf("      %-12s  %-12s  %-12s\n", "Omega", "finite vg", "min ve/cs")
    for i in idx_window
        vals = if hasproperty(disp, :vg_mat)
            [disp.vg_mat[i, j] for j in axes(disp.vg_mat, 2)
             if isfinite(disp.vg_mat[i, j])]
        else
            [disp.vg[j] for j in eachindex(disp.Omega)
             if disp.Omega[j] == disp.Omega[i] && isfinite(disp.vg[j])]
        end
        minv = isempty(vals) ? NaN : minimum(vals)
        @printf("      %-12.5f  %-12d  %-12.5f\n",
                disp.Omega[i], length(vals), minv)
    end
    return nothing
end

print_twisted7_dispersion_summary(disp) =
    print_dispersion_summary(disp; label = "twisted Fig.5", show_vp = false)

function twisted7_finite_count_summary(disp;
                                       ve_min::Real = -Inf,
                                       ve_max::Real = Inf,
                                       max_modes_per_frequency::Union{Nothing,Int} = nothing)
    Omegas = sort(unique(disp.Omega))
    selected = twisted7_selected_points(disp;
                                        ve_min = ve_min,
                                        ve_max = ve_max,
                                        max_modes_per_frequency = max_modes_per_frequency)
    nfinite = Int[]
    min_ve = Float64[]
    max_ve = Float64[]

    for Omega in Omegas
        vals = [row.ve_over_cs for row in selected if row.Omega == Omega]
        push!(nfinite, length(vals))
        push!(min_ve, isempty(vals) ? NaN : minimum(vals))
        push!(max_ve, isempty(vals) ? NaN : maximum(vals))
    end

    return (
        Omega = Omegas,
        nfinite = nfinite,
        min_ve = min_ve,
        max_ve = max_ve,
    )
end

# 8. VALIDATION CHECKS

function validate_twisted7_branch_richness(disp;
                                           min_total_points::Union{Nothing,Int} = nothing,
                                           min_frequencies_with_multiple::Union{Nothing,Int} = nothing,
                                           min_points_per_frequency::Int = 2,
                                           ve_min::Real = 0.0,
                                           ve_max::Real = 1.8,
                                           max_modes_per_frequency::Union{Nothing,Int} = nothing,
                                           strict::Bool = false,
                                           verbose::Bool = true)
    counts = twisted7_finite_count_summary(disp;
                                           ve_min = ve_min,
                                           ve_max = ve_max,
                                           max_modes_per_frequency = max_modes_per_frequency)
    nfreq = length(counts.Omega)
    nfreq_multi_min = min_frequencies_with_multiple === nothing ?
                      max(3, cld(nfreq, 4)) :
                      min_frequencies_with_multiple
    total_min = min_total_points === nothing ?
                nfreq + nfreq_multi_min :
                min_total_points

    total_points = sum(counts.nfinite)
    max_points = isempty(counts.nfinite) ? 0 : maximum(counts.nfinite)
    nfreq_multiple = count(>=(min_points_per_frequency), counts.nfinite)
    ok = total_points >= total_min &&
         nfreq_multiple >= nfreq_multi_min &&
         max_points >= min_points_per_frequency

    if verbose
        println("[Treyssede 2016 Fig. 5] branch richness check")
        @printf("    counted ve/cs window             : [%.3g, %.3g]\n", ve_min, ve_max)
        if max_modes_per_frequency !== nothing
            @printf("    plotted modes per frequency      : <= %d\n", max_modes_per_frequency)
        end
        @printf("    total finite points              : %d / required %d\n",
                total_points, total_min)
        @printf("    frequencies with >= %d point(s)   : %d / required %d\n",
                min_points_per_frequency, nfreq_multiple, nfreq_multi_min)
        @printf("    max finite points at one Omega    : %d\n", max_points)
        println("    status : ", ok ? "ok" : "too sparse")
    end

    if strict && !ok
        error("Treyssede 2016 Fig. 5 branch richness check failed: dispersion has too few finite branches.")
    end

    return (
        ok = ok,
        counts = counts,
        total_points = total_points,
        min_total_points = total_min,
        frequencies_with_multiple = nfreq_multiple,
        min_frequencies_with_multiple = nfreq_multi_min,
        max_points_per_frequency = max_points,
    )
end

function validate_twisted7_notch(disp;
                                 Omega_ref::Real = treyssede2016_fig5_reference().notch_Omega,
                                 Omega_atol::Real = 0.08,
                                 ve_min::Real = 0.0,
                                 ve_max::Real = 0.45,
                                 min_points::Int = 1,
                                 max_modes_per_frequency::Union{Nothing,Int} = nothing,
                                 strict::Bool = false,
                                 verbose::Bool = true)
    candidates = twisted7_notch_candidates(disp;
                                           Omega_ref = Omega_ref,
                                           Omega_window = Omega_atol,
                                           min_points = min_points,
                                           ve_min = ve_min,
                                           ve_max = ve_max,
                                           max_modes_per_frequency = max_modes_per_frequency)
    window_points = twisted7_window_points(disp;
                                           Omega_ref = Omega_ref,
                                           Omega_window = Omega_atol,
                                           ve_min = ve_min,
                                           ve_max = ve_max,
                                           max_modes_per_frequency = max_modes_per_frequency)
    ok = any(row.distance_to_reference <= Omega_atol &&
             ve_min <= row.ve_over_cs <= ve_max
             for row in candidates)

    if verbose
        println("[Treyssede 2016 Fig. 5] notch check")
        @printf("%-8s  %-12s  %-12s  %-12s  %-8s\n",
                "branch", "Omega", "ve/cs", "|dOmega|", "npts")
        for row in candidates[1:min(end, 8)]
            @printf("%-8d  %-12.5f  %-12.5f  %-12.5f  %-8d\n",
                    row.branch, row.Omega, row.ve_over_cs,
                    row.distance_to_reference, row.n_points)
        end
        if isempty(candidates)
            print_twisted7_window_summary(disp;
                                          Omega_ref = Omega_ref,
                                          Omega_window = Omega_atol)
        elseif !ok
            println("    closest finite points:")
            for row in window_points[1:min(end, 8)]
                @printf("      branch=%-4d Omega=%-10.5f ve/cs=%-10.5f |dOmega|=%-10.5f\n",
                        row.branch, row.Omega, row.ve_over_cs, row.distance_to_reference)
            end
        end
        println("    status : ", ok ? "ok" : "not detected")
    end

    if strict && !ok
        error("Treyssede 2016 Fig. 5 notch not detected near Omega = $Omega_ref.")
    end

    return (
        ok = ok,
        candidates = candidates,
        window_points = window_points,
    )
end

# 9. CONTACT REFINEMENT SWEEP

function print_twisted_contact_sweep(rows)
    println("[Treyssede 2016 contact refinement sweep]")
    @printf("    %-8s %-10s %-10s %-10s %-10s %-12s %-12s %-10s %-10s\n",
            "nodes", "mesh", "elems", "master", "internal",
            "h/a", "elapsed", "richness", "notch")
    for row in rows
        richness = row.richness_ok === nothing ? "-" : string(row.richness_ok)
        notch = row.notch_ok === nothing ? "-" : string(row.notch_ok)
        @printf("    %-8d %-10d %-10d %-10d %-10d %-12.4g %-12.2f %-10s %-10s\n",
                row.contact_nodes, row.n_nodes, row.n_elements,
                row.n_master_dofs, row.n_internal_dofs,
                row.mesh_contact_h / row.a_contact,
                row.elapsed, richness, notch)
    end
    return nothing
end

function run_twisted_contact_refinement_sweep(; contact_nodes_values = (7, 9, 13, 17, 21),
                                              do_dispersion::Bool = false,
                                              write_meshes::Bool = false,
                                              output_dir::String = joinpath(@__DIR__, "figure", "fig5"),
                                              output_prefix::String = "treyssede2016_contact_sweep",
                                              save_each_fig::Bool = false,
                                              save_overlay_fig::Bool = true,
                                              overlay_savepath::String = joinpath(output_dir, "$(output_prefix)_overlay.png"),
                                              verbose::Bool = true,
                                              kwargs...)
    rows = NamedTuple[]
    results = Dict{Int,Any}()

    for contact_nodes in contact_nodes_values
        contact_nodes = Int(contact_nodes)
        verbose && println("[contact sweep] contact_nodes = $contact_nodes")

        output_file = write_meshes ?
                      joinpath(output_dir, "$(output_prefix)_n$(contact_nodes).inp") :
                      ""
        fig_savepath = joinpath(output_dir, "$(output_prefix)_n$(contact_nodes).png")

        t0 = time()
        result = run_twisted_validation(;
            do_dispersion = do_dispersion,
            save_fig = save_each_fig,
            fig_savepath = fig_savepath,
            contact_nodes = contact_nodes,
            output_file = output_file,
            verbose = verbose,
            kwargs...,
        )
        elapsed = time() - t0
        cell = result.full_cell
        contact = result.contact_reference

        richness_ok = result.richness === nothing ? nothing : result.richness.ok
        notch_ok = result.notch === nothing ? nothing : result.notch.ok

        push!(rows, (
            contact_nodes = contact_nodes,
            n_nodes = size(cell.nodes, 1),
            n_elements = size(cell.elements, 1),
            n_back = length(cell.ind_BACK),
            n_front = length(cell.ind_FRONT),
            n_internal_nodes = length(cell.ind_I),
            n_master_dofs = length(cell.master),
            n_internal_dofs = length(cell.dofI),
            N0 = contact.N0,
            N_norm = contact.N_norm,
            a_contact = contact.a_contact,
            a_over_rc = contact.a_over_rc,
            mesh_contact_h = contact.a_contact / max(1, (contact_nodes - 1) / 2),
            output_file = output_file,
            elapsed = elapsed,
            richness_ok = richness_ok,
            notch_ok = notch_ok,
        ))
        results[contact_nodes] = result
    end

    verbose && print_twisted_contact_sweep(rows)
    overlay_fig = do_dispersion && save_overlay_fig ?
                  plot_twisted_contact_sweep_overlay(results;
                      savepath = overlay_savepath) :
                  nothing

    return (
        rows = rows,
        results = results,
        overlay_fig = overlay_fig,
    )
end

# 10. COMPLETE VALIDATION DRIVER

function run_twisted_validation(; do_dispersion::Bool = true,
                                 save_fig::Bool = false,
                                 check_notch::Bool = false,
                                 strict_notch::Bool = false,
                                 notch_min_points::Int = 1,
                                 check_branch_richness::Bool = true,
                                 strict_branch_richness::Bool = false,
                                 min_total_points::Union{Nothing,Int} = nothing,
                                 min_frequencies_with_multiple::Union{Nothing,Int} = nothing,
                                 min_points_per_frequency::Int = 2,
                                 branch_ve_min::Real = 0.0,
                                 branch_ve_max::Real = 2.0,
                                 notch_ve_min::Real = 0.0,
                                 notch_ve_max::Real = 0.45,
                                 max_modes_per_frequency::Union{Nothing,Int} = 8,
                                 verbose::Bool = true,
                                 cell = nothing,
                                 fig_savepath = joinpath(@__DIR__, "figure", "fig5", "treyssede2016_fig5_twisted7.png"),
                                 element_type::Symbol = :Tet4,
                                 n_layers::Int = 4,
                                 r0::Real = 2.7e-3,
                                 outer_radius_ratio::Real = 0.967,
                                 E::Real = 2.17e11,
                                 nu::Real = 0.28,
                                 rho::Real = 7800.0,
                                 epsilon::Real = 0.006,
                                 cable_thickness::Union{Nothing,Real} = nothing,
                                 use_hertz_contact_geometry::Bool = true,
                                 contact_nodes::Int = 13,
                                 output_file::String = "",
                                 show_gui::Bool = false,
                                 reduction::Symbol = :gbms,
                                 nfixed::Int = 160,
                                 fmax::Union{Nothing,Real} = nothing,
                                 fmax_factor::Real = 100.0,
                                 n_bar::Real = 6,
                                 mac_threshold::Real = 0.3,
                                 cb_mode::Symbol = :matrix_free,
                                 initial_lcc_modes::Union{Nothing,Int} = 200,
                                 max_lcc_modes::Union{Nothing,Int} = 400,
                                 lcc_growth::Real = 1.5,
                                 lcc_eig_tol::Real = 1e-8,
                                 lcc_restarts::Int = 200,
                                 Omega_min::Real = 0.02,
                                 Omega_max::Real = 1.8,
                                 n_freq::Int = 24,
                                 method::Symbol = :alvaro_sparse,
                                 nev::Int = 250,
                                 partial_solver::Symbol = :auto,
                                 vg_method::Symbol = :energy,
                                 tol_unit::Real = 5e-2,
                                 attn_max::Real = 1e-3,
                                 kL_min::Real = 1e-8,
                                 tol::Real = 1e-8,
                                 restarts::Int = 80,
                                 progress::Bool = true,
                                 kwargs...)
    reference = treyssede2016_fig5_reference(rc = r0)
    contact_reference = treyssede2016_contact_summary(rc = r0,
                                                      rp_over_rc = outer_radius_ratio,
                                                      E = E,
                                                      nu = nu,
                                                      epsilon = epsilon,
                                                      alpha_deg = reference.alpha_deg)
    verbose && print_treyssede2016_reference_summary(reference, contact_reference)

    if cell === nothing
        verbose && println("[build] Treyssede 2016 loaded seven-wire geometry ...")
        cell = build_treyssede2016_fig5_cell(;
            element_type = element_type,
            n_layers = n_layers,
            r0 = r0,
            outer_radius_ratio = outer_radius_ratio,
            E = E,
            nu = nu,
            rho = rho,
            epsilon = epsilon,
            cable_thickness = cable_thickness,
            use_hertz_contact_geometry = use_hertz_contact_geometry,
            contact_nodes = contact_nodes,
            output_file = output_file,
            show_gui = show_gui,
            kwargs...,
        )
    end
    verbose && print_cell_summary(cell; label = "twisted Fig.5 full")

    reduced = do_dispersion ?
              reduce_twisted7_cell(cell;
                                   reduction = reduction,
                                   Omega_max = Omega_max,
                                   fmax = fmax,
                                   fmax_factor = fmax_factor,
                                   nfixed = nfixed,
                                   n_bar = n_bar,
                                   mac_threshold = mac_threshold,
                                   cb_mode = cb_mode,
                                   initial_lcc_modes = initial_lcc_modes,
                                   max_lcc_modes = max_lcc_modes,
                                   lcc_growth = lcc_growth,
                                   lcc_eig_tol = lcc_eig_tol,
                                   lcc_restarts = lcc_restarts,
                                   verbose = verbose) :
              reduce_twisted7_cell(cell; reduction = :full, verbose = false)
    if do_dispersion
        verbose && print_cell_summary(reduced.cell; label = "twisted Fig.5 $(reduced.reduction)")
    end

    disp = do_dispersion ? compute_twisted7_dispersion(reduced.cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        method = method,
        nev = nev,
        partial_solver = partial_solver,
        vg_method = vg_method,
        tol_unit = tol_unit,
        attn_max = attn_max,
        kL_min = kL_min,
        tol = tol,
        restarts = restarts,
        progress = progress) : nothing
    verbose && disp !== nothing && print_twisted7_dispersion_summary(disp)
    richness = check_branch_richness && disp !== nothing ?
               validate_twisted7_branch_richness(disp;
                   min_total_points = min_total_points,
                   min_frequencies_with_multiple = min_frequencies_with_multiple,
                   min_points_per_frequency = min_points_per_frequency,
                   ve_min = branch_ve_min,
                   ve_max = branch_ve_max,
                   max_modes_per_frequency = max_modes_per_frequency,
                   strict = strict_branch_richness,
                   verbose = verbose) :
               nothing
    fig = save_fig && disp !== nothing ?
          plot_twisted7_energy_velocity(disp;
              savepath = fig_savepath,
              ve_min = branch_ve_min,
              ve_max = branch_ve_max,
              max_modes_per_frequency = max_modes_per_frequency) :
          nothing
    notch = check_notch && disp !== nothing ?
            validate_twisted7_notch(disp;
                                    ve_min = notch_ve_min,
                                    ve_max = notch_ve_max,
                                    min_points = notch_min_points,
                                    max_modes_per_frequency = max_modes_per_frequency,
                                    strict = strict_notch,
                                    verbose = verbose) :
            nothing

    return (
        reference = reference,
        contact_reference = contact_reference,
        full_cell = cell,
        reduction = reduced,
        dispersion = disp,
        richness = richness,
        notch = notch,
        fig = fig,
    )
end
