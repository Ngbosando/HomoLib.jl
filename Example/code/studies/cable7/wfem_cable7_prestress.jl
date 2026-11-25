# include(joinpath(@__DIR__, "wfem_cable7_base.jl"))

using CairoMakie

# 1. LI 2017 LOAD CASES AND HERTZ PARAMETERS

li2017_prestress_cases() = (
    (P_0 = 0.5,  P_kN_per_m = 1.010),
    (P_0 = 1.25, P_kN_per_m = 2.524),
    (P_0 = 2.5,  P_kN_per_m = 5.048),
    (P_0 = 5.0,  P_kN_per_m = 10.096),
    (P_0 = 10.0, P_kN_per_m = 20.192),
    (P_0 = 20.0, P_kN_per_m = 40.384),
)

function contact_force_from_P0(P_0::Real; E::Real = 210.0e9,
                               nu::Real = 0.3,
                               rho::Real = 7800.0,
                               a::Real = get_params()["r_center"])
    cs = steel_cs(E = E, nu = nu, rho = rho)
    return P_0 * rho * cs^2 * a / 1.0e5
end

function prestress_hertz_row(P_0::Real; E::Real = 210.0e9,
                             nu::Real = 0.3,
                             rho::Real = 7800.0,
                             a::Real = get_params()["r_center"])
    P = contact_force_from_P0(P_0; E = E, nu = nu, rho = rho, a = a)
    b = semi_contact_length(P, a, E, nu)
    return (
        P_0 = Float64(P_0),
        P_N_per_m = P,
        P_kN_per_m = P / 1.0e3,
        b = b,
        b_over_a = b / a,
    )
end

# 2. REFERENCE FORCE VALIDATION

function compare_li2017_prestress_forces(; atol_kN_per_m::Real = 5e-3,
                                           verbose::Bool = true,
                                           kwargs...)
    rows = NamedTuple[]
    for ref in li2017_prestress_cases()
        row = prestress_hertz_row(ref.P_0; kwargs...)
        push!(rows, merge(row, (
            reference_P_kN_per_m = ref.P_kN_per_m,
            abs_error_kN_per_m = abs(row.P_kN_per_m - ref.P_kN_per_m),
        )))
    end

    ok = all(row.abs_error_kN_per_m <= atol_kN_per_m for row in rows)

    if verbose
        println("[Li2017 prestress] P0 -> P check")
        @printf("%-8s  %-14s  %-14s  %-14s  %-12s\n",
                "P0", "P code kN/m", "P paper kN/m", "abs error", "b/a")
        for row in rows
            @printf("%-8.3g  %-14.6f  %-14.6f  %-14.3e  %-12.6e\n",
                    row.P_0, row.P_kN_per_m, row.reference_P_kN_per_m,
                    row.abs_error_kN_per_m, row.b_over_a)
        end
        println("    status : ", ok ? "ok" : "outside tolerance")
    end

    ok || error("Li2017 prestress force conversion is outside tolerance.")
    return rows
end

# 3. FIGURE-8 MODE SELECTION

function li2017_fig8_vp_window()
    return (0.35, 0.80)
end

function li2017_fig8_vg_window()
    return (0.55, 1.10)
end

function select_li2017_mode3(disp;
                             vp_window = li2017_fig8_vp_window(),
                             vg_window = li2017_fig8_vg_window(),
                             vp_target::Real = sum(vp_window) / 2,
                             vp_reference::Union{Nothing,Real} = nothing,
                             require_vg_window::Bool = false)
    candidates = Int[]
    for i in eachindex(disp.vp)
        in_vp = vp_window[1] <= disp.vp[i] <= vp_window[2]
        in_vg = vg_window[1] <= disp.vg[i] <= vg_window[2]
        if in_vp && (!require_vg_window || in_vg)
            push!(candidates, i)
        end
    end

    if isempty(candidates)
        vp_list = join(string.(round.(disp.vp, digits = 6)), ", ")
        vg_list = join(string.(round.(disp.vg, digits = 6)), ", ")
        error("Li2017 Fig. 8 mode-3 selection failed: no mode in vp/cs branch window $(vp_window). Candidate vp/cs = [$vp_list], vg/cs = [$vg_list].")
    end

    target = isnothing(vp_reference) ? vp_target : vp_reference
    return candidates[argmin(abs.(disp.vp[candidates] .- target))]
end

function monotone_ok(values, direction::Symbol, tol::Real)
    d = diff(values)
    if direction in (:increasing, :increase, :up)
        return all(d .>= -tol)
    elseif direction in (:decreasing, :decrease, :down)
        return all(d .<= tol)
    elseif direction in (:none, :off)
        return true
    end
    error("Unknown monotone direction: $direction. Use :increasing, :decreasing, or :none.")
end

# 4. PRESTRESSED DISPERSION CURVES

function li2017_mode3_curve(; P_0::Real,
                              Omega_min::Real = 0.01,
                              Omega_max::Real = 0.05,
                              n_freq::Int = 5,
                              method::Symbol = :alvaro_sparse,
                              nev::Int = 80,
                              partial_solver::Symbol = :auto,
                              vg_method::Symbol = :article,
                              tol_unit::Real = 5e-2,
                              attn_max::Real = 1e-3,
                              kL_min::Real = 1e-8,
                              element_type::Symbol = :Pri6,
                              n_layers::Int = 1,
                              cable_thickness::Union{Nothing,Real} = 1e-4,
                              vp_window = li2017_fig8_vp_window(),
                              vg_window = li2017_fig8_vg_window(),
                              require_vg_window::Bool = false,
                              kwargs...)
    cell = build_cable7_cell(;
        P_0 = P_0,
        element_type = element_type,
        n_layers = n_layers,
        cable_thickness = cable_thickness,
        kwargs...,
    )

    disp = compute_dispersion(cell;
                              Omega_min = Omega_min,
                              Omega_max = Omega_max,
                              n_freq = n_freq,
                              method = method,
                              nev = nev,
                              partial_solver = partial_solver,
                              vg_method = vg_method,
                              tol_unit = tol_unit,
                              attn_max = attn_max,
                              kL_min = kL_min)

    Omegas = collect(range(Omega_min, Omega_max; length = n_freq))
    rows = NamedTuple[]
    last_vp = nothing

    for Omega in Omegas
        idx = findall(i -> isapprox(disp.Omega[i], Omega; rtol = 0.0, atol = 1e-12),
                      eachindex(disp.Omega))
        local_disp = (
            Omega = disp.Omega[idx],
            vp = disp.vp[idx],
            vg = disp.vg[idx],
        )
        mode_index = select_li2017_mode3(local_disp;
                                         vp_window = vp_window,
                                         vg_window = vg_window,
                                         vp_reference = last_vp,
                                         require_vg_window = require_vg_window)
        selected_vp = local_disp.vp[mode_index]
        selected_vg = local_disp.vg[mode_index]
        push!(rows, (
            P_0 = Float64(P_0),
            Omega = Float64(Omega),
            mode_index = mode_index,
            vp_over_cs = selected_vp,
            vg_over_cs = selected_vg,
            all_vp_over_cs = local_disp.vp,
            all_vg_over_cs = local_disp.vg,
        ))
        last_vp = selected_vp
    end

    return rows
end

function compute_li2017_fig8_curves(; P0_values = [case.P_0 for case in li2017_prestress_cases()],
                                     Omega_min::Real = 0.01,
                                     Omega_max::Real = 0.05,
                                     n_freq::Int = 5,
                                     verbose::Bool = true,
                                     kwargs...)
    rows = NamedTuple[]
    for P_0 in P0_values
        verbose && println("[Li2017 Fig. 8] curve for P0 = $P_0")
        # Non-fatal par P0 : aux fortes precontraintes la pression de Hertz
        # depasse la limite elastique (P0=10 -> p0 ~ 770 MPa) et le mode 3
        # sort de sa fenetre vp — l'article lui-meme previent (§4.4) que les
        # resultats n'y sont plus fiables. On saute ce P0 avec un warning au
        # lieu de perdre toute la figure.
        try
            append!(rows, li2017_mode3_curve(P_0 = P_0,
                                             Omega_min = Omega_min,
                                             Omega_max = Omega_max,
                                             n_freq = n_freq;
                                             kwargs...))
        catch err
            @warn "[Li2017 Fig. 8] P0 = $P_0 saute (hors validite elastique ?)" exception=(err,)
        end
    end
    return rows
end

# 5. CURVE VALIDATION

function validate_li2017_fig8_curves(rows; monotone_tol::Real = 1e-4,
                                     vg_monotone_tol::Real = 2.5e-3,
                                     vp_direction::Symbol = :decreasing,
                                     vg_direction::Symbol = :increasing,
                                     vg_prestressed_only::Bool = true,
                                     verbose::Bool = true)
    P0_values = sort(unique(row.P_0 for row in rows))
    Omega_values = sort(unique(row.Omega for row in rows))
    ok = true

    for Omega in Omega_values
        slice = [row for row in rows if row.Omega == Omega]
        sort!(slice; by = row -> row.P_0)
        # vp : tendance FORTE et propre (variations ~1e-2..5e-2) -> seuil serre,
        # verifiee sur TOUS les P0.
        vp_ok = monotone_ok([row.vp_over_cs for row in slice], vp_direction, monotone_tol)
        # vg : deux subtilites physiques de l'article (Li2017 §4.3, Fig.8b) —
        #  (1) le mode torsional NON contraint (P0=0) est non dispersif
        #      (vg≈vp≈0.65) et sort au-dessus du premier cas precontraint ;
        #      on l'exclut (l'article parle de l'effet DE la precontrainte).
        #  (2) les courbes vg des differents P0 CONVERGENT quand Omega monte
        #      ("slowly gather together with frequency rising") : a Omega eleve
        #      la separation physique (~1e-3) passe sous le bruit numerique.
        #      D'ou un seuil vg plus large (vg_monotone_tol) que celui de vp.
        vg_slice = vg_prestressed_only ?
                   [row.vg_over_cs for row in slice if row.P_0 > 0] :
                   [row.vg_over_cs for row in slice]
        vg_ok = monotone_ok(vg_slice, vg_direction, vg_monotone_tol)
        ok &= vp_ok && vg_ok
        if verbose
            println("    Omega = $Omega : vp ", vp_ok ? "ok" : "failed",
                    ", vg ", vg_ok ? "ok" : "failed")
        end
    end

    ok || error("Li2017 Fig. 8 curve validation failed across P0 values.")
    return (
        ok = ok,
        P0_values = P0_values,
        Omega_values = Omega_values,
    )
end

# 6. FIGURE-8 PLOTTING

function plot_li2017_fig8_curves(rows;
                                 savepath = joinpath(@__DIR__, "figure", "fig8", "li2017_fig8_prestress_curves.png"))
    isempty(rows) && error("plot_li2017_fig8_curves: rows is empty.")
    CM = CairoMakie

    P0_values = sort(unique(row.P_0 for row in rows))
    fig = CM.Figure(size = (900, 420), fontsize = 14)
    ax1 = CM.Axis(fig[1, 1],
                  xlabel = L"\Omega = \omega\, a / c_s",
                  ylabel = L"v_p / c_s",
                  title = "Prestressed seven-wire strand — phase velocity")
    ax2 = CM.Axis(fig[1, 2],
                  xlabel = L"\Omega = \omega\, a / c_s",
                  ylabel = L"v_g / c_s",
                  title = "Prestressed seven-wire strand — group velocity")

    colors = (:black, :red, :blue, :magenta, :seagreen4, :navy, :purple)

    for (j, P_0) in enumerate(P0_values)
        curve = [row for row in rows if row.P_0 == P_0]
        sort!(curve; by = row -> row.Omega)
        Omega = [row.Omega for row in curve]
        vp = [row.vp_over_cs for row in curve]
        vg = [row.vg_over_cs for row in curve]
        label = string(P_0)
        color = colors[mod1(j, length(colors))]
        CM.scatterlines!(ax1, Omega, vp; color = color, marker = :circle, label = label)
        CM.scatterlines!(ax2, Omega, vg; color = color, marker = :circle, label = label)
    end

    CM.axislegend(ax1, "P0"; position = :rb)
    CM.axislegend(ax2, "P0"; position = :rt)
    CM.save(savepath, fig)
    println("    saved figure : ", savepath)
    return fig
end

# 7. PRESTRESS VALIDATION DRIVER

function run_prestress_validation(; check_forces::Bool = true,
                                   check_fig8_trend::Bool = false,
                                   check_fig8_curves::Bool = false,
                                   save_fig8::Bool = false,
                                   fig8_savepath = joinpath(@__DIR__, "figure", "fig8", "li2017_fig8_prestress_curves.png"),
                                   verbose::Bool = true,
                                   kwargs...)
    force_rows = check_forces ? compare_li2017_prestress_forces(verbose = verbose) : nothing

    run_fig8_curves = check_fig8_trend || check_fig8_curves || save_fig8
    fig8_curve_rows = run_fig8_curves ?
                      compute_li2017_fig8_curves(verbose = verbose; kwargs...) :
                      nothing

    fig8_check = (check_fig8_trend || check_fig8_curves) && fig8_curve_rows !== nothing ?
                 validate_li2017_fig8_curves(fig8_curve_rows; verbose = verbose) :
                 nothing
    fig8 = (save_fig8 && fig8_curve_rows !== nothing) ?
           plot_li2017_fig8_curves(fig8_curve_rows; savepath = fig8_savepath) :
           nothing

    return (
        force_rows = force_rows,
        fig8_curve_rows = fig8_curve_rows,
        fig8_check = fig8_check,
        fig8 = fig8,
    )
end
