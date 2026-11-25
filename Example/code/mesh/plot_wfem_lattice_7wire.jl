using CairoMakie

"""
    plot_cellule_visualisation(; kwargs...)

Version de visualisation de la cellule :

- he augmenté pour voir clairement l'hélice ;
- brins périphériques plus petits ;
- jeu radial positif pour qu'ils ne se touchent pas ;
- sections plates à x = 0 et x = he_plot.

IMPORTANT
---------
Cette version vise la lisibilité géométrique.
Ce n'est pas forcément la cellule numérique exacte utilisée en WFEM.
"""
function plot_cellule_visualisation(;
        D::Float64 = 45.0e-3,
        ratio_brin::Float64 = 0.78,
        gap_factor::Float64 = 0.20,
        he_plot::Float64 = 0.08,
        psi_deg::Float64 = 7.9,
        nombre_points::Int = 800,
        nombre_points_section::Int = 240,
        couleur_toron = :black,
        couleur_brins = :dodgerblue3,
        savepath::AbstractString =
            joinpath(@__DIR__, "cellule_visualisation_he_grand_brins_separes.png"))

    # ============================================================
    # 1. Rayons et géométrie globale
    # ============================================================
    R0 = D / 4
    Rj = ratio_brin * R0

    gap = gap_factor * Rj
    Rh = R0 + Rj + gap

    psi = deg2rad(psi_deg)

    delta_theta = he_plot * tan(psi) / Rh
    pitch = 2pi * Rh / tan(psi)

    x = collect(range(0.0, he_plot; length = nombre_points))
    phi = collect(range(0.0, 2pi; length = nombre_points_section))

    figure = Figure(size = (1250, 860))

    axis = Axis3(
        figure[1, 1];
        title =
            "Cellule de visualisation — " *
            "he augmenté, brins séparés, " *
            "ψ = $(round(psi_deg; digits = 2))°, " *
            "Δθ = $(round(rad2deg(delta_theta); digits = 3))°",
        xlabel = "X (m)",
        ylabel = "Y (m)",
        zlabel = "Z (m)",
        aspect = :data,
        azimuth = -0.98,
        elevation = 0.35,
        perspectiveness = 0.55,
    )

    # ============================================================
    # 2. Toron central
    # ============================================================
    lines!(
        axis,
        x,
        zeros(nombre_points),
        zeros(nombre_points);
        color = couleur_toron,
        linewidth = 5,
        label = "Toron central",
    )

    # Sections plates du toron central
    for xs in (0.0, he_plot)
        lines!(
            axis,
            fill(xs, nombre_points_section),
            R0 .* cos.(phi),
            R0 .* sin.(phi);
            color = couleur_toron,
            linewidth = 3,
        )
    end

    # ============================================================
    # 3. Brins périphériques
    # ============================================================
    for j in 0:5
        beta = j * pi / 3
        theta = beta .+ x .* tan(psi) ./ Rh

        y = Rh .* cos.(theta)
        z = Rh .* sin.(theta)

        lines!(
            axis,
            x,
            y,
            z;
            color = couleur_brins,
            linewidth = 3,
            label = j == 0 ? "Brins périphériques" : nothing,
        )

        # --------------------------------------------------------
        # Sections plates de début et de fin
        # --------------------------------------------------------
        for (xs, theta_section) in (
                (0.0, beta),
                (he_plot, beta + delta_theta))

            yc = Rh * cos(theta_section)
            zc = Rh * sin(theta_section)

            # base locale dans le plan x = constante
            er_y = cos(theta_section)
            er_z = sin(theta_section)

            et_y = -sin(theta_section)
            et_z =  cos(theta_section)

            # ellipse de coupe plane du brin incliné
            semi_radial = Rj
            semi_tangential = Rj / cos(psi)

            y_section =
                yc .+
                semi_radial .* cos.(phi) .* er_y .+
                semi_tangential .* sin.(phi) .* et_y

            z_section =
                zc .+
                semi_radial .* cos.(phi) .* er_z .+
                semi_tangential .* sin.(phi) .* et_z

            lines!(
                axis,
                fill(xs, nombre_points_section),
                y_section,
                z_section;
                color = couleur_brins,
                linewidth = 2.4,
            )
        end
    end

    axislegend(axis; position = :lt)
    save(savepath, figure)
    display(figure)

    println("R0              = ", R0, " m")
    println("Rj              = ", Rj, " m")
    println("gap             = ", gap, " m")
    println("Rh              = ", Rh, " m")
    println("psi             = ", psi_deg, " deg")
    println("he_plot         = ", he_plot, " m")
    println("delta_theta     = ", rad2deg(delta_theta), " deg")
    println("pitch           = ", pitch, " m")

    return (
        figure = figure,
        R0 = R0,
        Rj = Rj,
        gap = gap,
        Rh = Rh,
        psi = psi,
        delta_theta = delta_theta,
        pitch = pitch,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_cellule_visualisation()
end
plot_cellule_visualisation()