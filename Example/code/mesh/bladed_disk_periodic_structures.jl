
using Gmsh: gmsh

# ============================================================
# PARAMÈTRES D’ENTRÉE
# ============================================================
#
# Figure 5 / 8 :
#   p36 = p36_parameters(H_tete = 0.070)
#   p60 = p60_parameters(z_lame_top = 0.150)
#
# Figure 11 :
#   p36 = p36_parameters(H_tete = 0.110)
#   p60 = p60_parameters(z_lame_top = 0.190)
#
# Assemblage fidèle au benchmark :
#   - pas de volume de liaison solide par défaut
#   - structures séparées géométriquement
#   - calcul des groupes de noeuds sur la frontière intérieure
#   - ces groupes sont retournés dans `node_sets`
#   - couplage u1 = u2 à imposer ensuite dans le solveur EF
#
# ============================================================

function p36_parameters(;
        N = 36,
        L_total = 0.305,
        L_pied = 0.055,
        H_tete = 0.070,
        H_pied_lame = 0.032,
        H_trapeze_gauche = 0.046,
        H_trapeze_droite = 0.032,
        epaisseur_lame = 0.002,
        rayon_pied_interne = 0.075,
        courbure_lame = 0.009,
        lame_plate = false,
        epaisseur_disque = 0.0,
        rayon_disque_interne = 0.030,
        angle_pied = 1.0,
        profil_lame = nothing,
        angle_lame = 0.0,
        mesh_h_pied = nothing)

    return (
        kind = :P36,
        name = "P36",
        N = Int(N),
        lame_plate = Bool(lame_plate),
        # profil de lame tabule optionnel [(y/L_lame, demi-largeur), ...] ;
        # nothing = Beziers historiques
        profil_lame = profil_lame,
        # inclinaison de la lame (rad) autour de eθ a la racine : 0 = lame
        # radiale plate ; > 0 = couronne conique (Fig. 6 COMPDYN 2017 / Fig. 5
        # JSV 2018 : les deux rendus du meme P36). Epaisseur reste selon eθ.
        angle_lame = Float64(angle_lame),
        # taille de maille dediee au pied (nothing = mesh_h global). L'article
        # maille fin la lame mais grossier le pied (28 noeuds/interface Γ) :
        # tout le cout WFE par frequence scale en (DOF interface)^3.
        mesh_h_pied = mesh_h_pied,
        # voile mince (plaque annulaire axiale entre moyeu et jante) ; 0 = absent
        epaisseur_disque = Float64(epaisseur_disque),
        rayon_disque_interne = Float64(rayon_disque_interne),
        # fraction d'arc du pied : 1 = anneau continu ; < 1 = plot local par lame
        # (pas de raideur circonferentielle entre plots -> le voile peut flechir
        # en ND ; une jante continue massive verrouille la famille de disque)
        angle_pied = Float64(angle_pied),

        L_total = Float64(L_total),
        L_pied = Float64(L_pied),
        L_lame = Float64(L_total) - Float64(L_pied),

        H_tete = Float64(H_tete),
        H_pied_lame = Float64(H_pied_lame),

        H_trapeze_gauche = Float64(H_trapeze_gauche),
        H_trapeze_droite = Float64(H_trapeze_droite),

        epaisseur_lame = Float64(epaisseur_lame),
        rayon_pied_interne = Float64(rayon_pied_interne),
        epaisseur_pied = 2.0 * Float64(rayon_pied_interne) * sin(pi / Int(N)),

        courbure_lame = Float64(courbure_lame),
    )
end

function p60_parameters(;
        N = 60,
        L_total = 0.215,
        L_pied = 0.055,
        H_lame = 0.024,
        z_lame_top = 0.150,
        H_pied_lame = 0.032,
        H_trapeze_gauche = 0.046,
        H_trapeze_droite = 0.032,
        epaisseur_lame = 0.002,
        rayon_pied_interne = 0.075,
        courbure_lame = 0.045)

    return (
        kind = :P60,
        name = "P60",
        N = Int(N),

        L_total = Float64(L_total),
        L_pied = Float64(L_pied),
        L_lame = Float64(L_total) - Float64(L_pied),

        H_lame = Float64(H_lame),
        z_lame_top = Float64(z_lame_top),
        z_lame_bottom = Float64(z_lame_top) - Float64(H_lame),

        H_pied_lame = Float64(H_pied_lame),
        z_pied_lame_bottom = 0.0,
        z_pied_lame_top = Float64(H_pied_lame),

        H_trapeze_gauche = Float64(H_trapeze_gauche),
        H_trapeze_droite = Float64(H_trapeze_droite),

        epaisseur_lame = Float64(epaisseur_lame),
        rayon_pied_interne = Float64(rayon_pied_interne),
        epaisseur_pied = 2.0 * Float64(rayon_pied_interne) * sin(pi / Int(N)),

        courbure_lame = Float64(courbure_lame),
    )
end

p36_fig5_parameters() = p36_parameters(H_tete = 0.070)
p60_fig5_parameters() = p60_parameters(z_lame_top = 0.150)

# P36 « blisk plat » : disque annulaire et lames dans le MEME plan (tole
# d'epaisseur epaisseur_lame, normale z). Lecture imposee par la famille
# modale en ND² de la Fig. 6 (128.7 -> 2457 Hz) : un disque revolu massif est
# rigide en flexion ND a >100 kHz quel que soit H_trapeze ; seul un disque de
# ~2 mm (l'epaisseur publiee de la lame) la produit a la bonne echelle.
# rayon_pied_interne remonte pour que les largeurs de lame publiees (tete
# 0.070, racine 0.032) tiennent dans le pas circonferentiel 2πr/N.
function p36_flat_parameters(; kwargs...)
    base = (
        lame_plate = true,
        H_trapeze_gauche = 0.002,
        H_trapeze_droite = 0.002,
        rayon_pied_interne = 0.145,
    )
    return p36_parameters(; merge(base, NamedTuple(kwargs))...)
end

p36_fig11_parameters() = p36_parameters(H_tete = 0.110)
p60_fig11_parameters() = p60_parameters(z_lame_top = 0.190)

# ---------------------------------------------------------------------------
# P36 CALIBRE sur la Fig. 6 du JSV 431 (2018) — calibration 2026-07-05 :
#   . la cote publiee 0.305 m est la LAME SEULE (la fleche de la Fig. 5l
#     s'arrete au bloc-pied) -> L_total = L_pied + 0.305 ;
#   . lame INCLINEE de 20 deg autour de eθ (couronne conique : le « soleil »
#     de la Fig. 5 JSV et le cone du papier compagnon COMPDYN 2017 sont le
#     meme objet vu selon l'axe / de cote) ;
#   . profil en pagaie mesure sur la Fig. 5 (tete 0.070 max a s=0.19, pointe
#     arrondie, racine 0.026), epaisseur 0.002 circonferentielle.
# Pics obtenus (Tet4 ~densite article, 4 paires eθ paralleles, obs eθ bout de
# lame) : 110 / 475 / 1295 / 2495 / 4075 Hz vs article 123 / 483 / 1255 /
# 2455 / 4071 (-10 % / -1.6 % / +3.2 % / +1.6 % / +0.1 %).
# ---------------------------------------------------------------------------
const P36_PROFIL_FIG5 = [
    (0.000, 0.0040), (0.032, 0.0120), (0.064, 0.0202), (0.128, 0.0310),
    (0.192, 0.0350), (0.256, 0.0298), (0.321, 0.0290), (0.385, 0.0265),
    (0.449, 0.0243), (0.513, 0.0220), (0.577, 0.0202), (0.641, 0.0184),
    (0.705, 0.0171), (0.769, 0.0157), (0.833, 0.0144), (0.897, 0.0139),
    (0.962, 0.0130), (1.000, 0.0127),
]

function p36_fig5_calibre(; kwargs...)
    base = (
        L_total = 0.055 + 0.305,
        profil_lame = P36_PROFIL_FIG5,
        angle_lame = deg2rad(20),
        # rayon ajuste sur f1 = 123.1 Hz (cote non publiee) : f1 = 122 Hz
        rayon_pied_interne = 0.060,
    )
    return p36_parameters(; merge(base, NamedTuple(kwargs))...)
end

# ============================================================
# OUTILS
# ============================================================

function add_named_group(dim::Integer, tags, name::AbstractString)
    ids = Int.(collect(tags))
    isempty(ids) && return nothing
    pg = gmsh.model.addPhysicalGroup(Int(dim), ids)
    gmsh.model.setPhysicalName(Int(dim), pg, String(name))
    return pg
end

current_volume_tags() = [Int(tag) for (dim, tag) in gmsh.model.getEntities(3)]
current_surface_tags() = [Int(tag) for (dim, tag) in gmsh.model.getEntities(2)]

function new_tags_after(before::Set{Int})
    return [v for v in current_volume_tags() if !(v in before)]
end

function configure_mesh!(; element_order::Integer = 1, mesh_h::Real = 0.008, terminal::Integer = 0)
    gmsh.option.setNumber("General.Terminal", terminal)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.ElementOrder", element_order)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.5 * Float64(mesh_h))
    gmsh.option.setNumber("Mesh.MeshSizeMax", Float64(mesh_h))
    gmsh.option.setNumber("Mesh.SaveGroupsOfNodes", 1)
    gmsh.option.setNumber("Mesh.SaveGroupsOfElements", 1)
    return nothing
end

function sample_bezier(p0, p1, p2, p3, n::Integer)
    pts = NTuple{2, Float64}[]

    for i in 0:(n - 1)
        t = i / (n - 1)
        u = 1.0 - t

        y = u^3 * p0[1] +
            3.0 * u^2 * t * p1[1] +
            3.0 * u * t^2 * p2[1] +
            t^3 * p3[1]

        z = u^3 * p0[2] +
            3.0 * u^2 * t * p1[2] +
            3.0 * u * t^2 * p2[2] +
            t^3 * p3[2]

        push!(pts, (y, z))
    end

    return pts
end

function point_cyl!(occ, r::Real, theta::Real, z::Real, mesh_h::Real)
    return occ.addPoint(
        Float64(r) * cos(Float64(theta)),
        Float64(r) * sin(Float64(theta)),
        Float64(z),
        Float64(mesh_h),
    )
end

function point_cyl_tangent!(
        occ,
        r::Real,
        theta::Real,
        t::Real,
        z::Real,
        mesh_h::Real)

    c = cos(Float64(theta))
    s = sin(Float64(theta))

    return occ.addPoint(
        Float64(r) * c - Float64(t) * s,
        Float64(r) * s + Float64(t) * c,
        Float64(z),
        Float64(mesh_h),
    )
end

function y_to_r(g, y::Real)
    return Float64(g.rayon_pied_interne) + Float64(g.L_total) - Float64(y)
end

function reference_z_bounds(g)
    if g.kind === :P36
        return (-0.5 * Float64(g.H_tete), 0.5 * Float64(g.H_tete))
    elseif g.kind === :P60
        return (0.0, Float64(g.z_lame_top))
    else
        error("g.kind inconnu")
    end
end

function root_center_z(g, z_shift::Real)
    if g.kind === :P36
        return Float64(z_shift)
    elseif g.kind === :P60
        return Float64(z_shift) + 0.5 * Float64(g.H_pied_lame)
    else
        error("g.kind inconnu")
    end
end

function auto_stack_shifts(gs; gap::Real = 0.0, first_bottom::Real = 0.0)
    shifts = Float64[]
    z_current = Float64(first_bottom)

    for g in gs
        zmin, zmax = reference_z_bounds(g)
        shift = z_current - zmin
        push!(shifts, shift)
        z_current += (zmax - zmin) + Float64(gap)
    end

    return shifts
end

function link_radius_bounds(gs)
    rin = maximum(Float64(g.rayon_pied_interne) for g in gs)
    rout = minimum(Float64(g.rayon_pied_interne + g.L_pied) for g in gs)

    rout <= rin && error("Impossible de créer la liaison : pas de zone radiale commune.")

    return rin, rout
end

# ============================================================
# PROFILS 2D
# ============================================================

function p36_blade_curves_yz(g; n_curve::Integer = 72)
    L = Float64(g.L_lame)
    Ht = 0.5 * Float64(g.H_tete)
    Hp = 0.5 * Float64(g.H_pied_lame)
    c = Float64(g.courbure_lame)

    A = (0.0, Ht)
    B = (L, Hp)
    C = (L, -Hp)
    D = (0.0, -Ht)

    top = sample_bezier(
        A,
        (0.25 * L, Ht - 1.15 * c),
        (0.68 * L, Hp + 0.15 * c),
        B,
        n_curve,
    )

    bottom = sample_bezier(
        D,
        (0.25 * L, -Ht + 1.15 * c),
        (0.68 * L, -Hp - 0.15 * c),
        C,
        n_curve,
    )

    head = sample_bezier(
        D,
        (-0.018, -0.35 * Ht),
        (-0.018,  0.35 * Ht),
        A,
        n_curve,
    )

    return top, bottom, head
end

function p60_blade_curves_yz(g; n_curve::Integer = 90)
    L = Float64(g.L_lame)
    c = Float64(g.courbure_lame)

    ys = collect(range(0.0, stop = L, length = n_curve))

    top = NTuple{2, Float64}[]
    bottom = NTuple{2, Float64}[]

    for y in ys
        s = y / L

        z_top_line = Float64(g.z_lame_top) +
                     (Float64(g.z_pied_lame_top) - Float64(g.z_lame_top)) * s

        z_bot_line = Float64(g.z_lame_bottom) +
                     (Float64(g.z_pied_lame_bottom) - Float64(g.z_lame_bottom)) * s

        z_top = z_top_line - c * s * (1.0 - s)
        z_bot = z_bot_line - c * s * (1.0 - s)

        push!(top, (y, z_top))
        push!(bottom, (y, z_bot))
    end

    return top, bottom
end

function blade_curves_yz(g)
    # profil tabule optionnel : vecteur de (fraction y/L_lame, demi-largeur) —
    # prioritaire sur les Beziers (mesure directe de la Fig. 5 du JSV 2018)
    prof = get(g, :profil_lame, nothing)
    if prof !== nothing
        L = Float64(g.L_lame)
        top = [(Float64(s) * L, +Float64(hw)) for (s, hw) in prof]
        bottom = [(Float64(s) * L, -Float64(hw)) for (s, hw) in prof]
        return top, bottom, nothing
    end
    if g.kind === :P36
        top, bottom, head = p36_blade_curves_yz(g)
        return top, bottom, head
    elseif g.kind === :P60
        top, bottom = p60_blade_curves_yz(g)
        return top, bottom, nothing
    else
        error("g.kind inconnu")
    end
end

function foot_profile_rz(g; z_shift::Real = 0.0)
    Rin = Float64(g.rayon_pied_interne)
    Rout = Rin + Float64(g.L_pied)

    if g.kind === :P36
        zc = Float64(z_shift)
    elseif g.kind === :P60
        zc = Float64(z_shift) + 0.5 * Float64(g.H_pied_lame)
    else
        error("g.kind inconnu")
    end

    return [
        (Rout, zc + 0.5 * Float64(g.H_trapeze_gauche)),
        (Rin,  zc + 0.5 * Float64(g.H_trapeze_droite)),
        (Rin,  zc - 0.5 * Float64(g.H_trapeze_droite)),
        (Rout, zc - 0.5 * Float64(g.H_trapeze_gauche)),
    ]
end

# ============================================================
# VOLUMES LAME / PIED
# ============================================================

function add_blade!(
        occ,
        g,
        theta::Real;
        z_shift::Real = 0.0,
        mesh_h::Real = 0.006)

    top_yz, bottom_yz, head_yz = blade_curves_yz(g)

    half_t = 0.5 * Float64(g.epaisseur_lame)
    flat = get(g, :lame_plate, false)

    # lame_plate = false : profil dans le plan (r, z), epaisseur tangentielle,
    #                      inclinable de angle_lame autour de eθ a la racine
    #                      (ancrage 4 mm dans le pied pour la soudure OCC) ;
    # lame_plate = true  : profil dans le plan (r, tangent), epaisseur axiale
    #                      (blisk plat, coplanaire avec le disque-tole).
    α = Float64(get(g, :angle_lame, 0.0))
    ca = cos(α); sa = sin(α)
    r0 = Float64(g.rayon_pied_interne) + Float64(g.L_pied)
    emb = 0.004
    function blade_point(y, z)
        if flat
            return point_cyl_tangent!(occ, y_to_r(g, y), theta, z,
                                      Float64(z_shift) - half_t, mesh_h)
        end
        u = y_to_r(g, y) - r0 + emb          # coordonnee le long de l'axe de lame
        return point_cyl_tangent!(occ,
                                  r0 - emb + u * ca - z * sa,
                                  theta,
                                  -half_t,
                                  Float64(z_shift) + u * sa + z * ca,
                                  mesh_h)
    end

    top_pts = [blade_point(y, z) for (y, z) in top_yz]

    bottom_pts = [blade_point(y, z) for (y, z) in reverse(bottom_yz)]

    c_top = occ.addSpline(top_pts)
    c_root = occ.addLine(top_pts[end], bottom_pts[1])
    c_bottom = occ.addSpline(bottom_pts)

    if g.kind === :P36 && head_yz !== nothing
        head_pts = Int[bottom_pts[end]]

        for (y, z) in head_yz[2:end-1]
            push!(head_pts, blade_point(y, z))
        end

        push!(head_pts, top_pts[1])
        c_head = occ.addSpline(head_pts)
    else
        c_head = occ.addLine(bottom_pts[end], top_pts[1])
    end

    wire = occ.addWire([c_top, c_root, c_bottom, c_head])
    surf = occ.addPlaneSurface([wire])

    if flat
        out = occ.extrude([(2, surf)], 0.0, 0.0, Float64(g.epaisseur_lame))
    else
        dx = Float64(g.epaisseur_lame) * (-sin(Float64(theta)))
        dy = Float64(g.epaisseur_lame) * ( cos(Float64(theta)))
        out = occ.extrude([(2, surf)], dx, dy, 0.0)
    end
    vol = [Int(tag) for (dim, tag) in out if dim == 3][1]

    return (surface = surf, volume = vol)
end

function add_foot_sector!(
        occ,
        g,
        theta_center::Real;
        z_shift::Real = 0.0,
        mesh_h::Real = 0.006)

    # angle_pied < 1 : plot local centre sur la lame (arc reduit)
    dtheta = Float64(get(g, :angle_pied, 1.0)) * 2.0 * pi / Float64(g.N)
    theta0 = Float64(theta_center) - 0.5 * dtheta

    # maille dediee au pied (grossiere possible : interface Γ petite = WFE rapide)
    hp = get(g, :mesh_h_pied, nothing)
    hfoot = hp === nothing ? Float64(mesh_h) : Float64(hp)

    prof = foot_profile_rz(g; z_shift = z_shift)
    pts = [point_cyl!(occ, r, theta0, z, hfoot) for (r, z) in prof]

    curves = Int[]

    for i in eachindex(pts)
        j = i == lastindex(pts) ? firstindex(pts) : nextind(pts, i)
        push!(curves, occ.addLine(pts[i], pts[j]))
    end

    wire = occ.addWire(curves)
    surf = occ.addPlaneSurface([wire])

    out = occ.revolve(
        [(2, surf)],
        0.0, 0.0, 0.0,
        0.0, 0.0, 1.0,
        dtheta,
    )

    vol = [Int(tag) for (dim, tag) in out if dim == 3][1]

    return (surface = surf, volume = vol)
end

"""
    add_web_sector!(occ, g, theta_center; z_shift, mesh_h)

Voile mince : secteur de plaque annulaire (epaisseur axiale `epaisseur_disque`)
entre `rayon_disque_interne` et la jante (recouvrement de 2 mm dans la jante,
soude par le fragment). C'est le voile qui porte la famille de flexion en ND²
de la Fig. 6 (JSV 2018) ; la jante trapezoidale et les lames restent intacts.
"""
function add_web_sector!(
        occ,
        g,
        theta_center::Real;
        z_shift::Real = 0.0,
        mesh_h::Real = 0.006)

    dtheta = 2.0 * pi / Float64(g.N)
    theta0 = Float64(theta_center) - 0.5 * dtheta

    zc = root_center_z(g, z_shift)
    ht = 0.5 * Float64(g.epaisseur_disque)
    Rin = Float64(g.rayon_disque_interne)
    # jante continue : le voile penetre de 2 mm dans sa face interne ;
    # plots locaux : le voile passe sous les plots jusqu'au rayon racine
    Rout = Float64(get(g, :angle_pied, 1.0)) < 1.0 ?
           Float64(g.rayon_pied_interne) + Float64(g.L_pied) + 1.0e-3 :
           Float64(g.rayon_pied_interne) + 2.0e-3

    prof = [(Rout, zc + ht), (Rin, zc + ht), (Rin, zc - ht), (Rout, zc - ht)]
    pts = [point_cyl!(occ, r, theta0, z, mesh_h) for (r, z) in prof]

    curves = Int[]
    for i in eachindex(pts)
        j = i == lastindex(pts) ? 1 : i + 1
        push!(curves, occ.addLine(pts[i], pts[j]))
    end

    wire = occ.addWire(curves)
    surf = occ.addPlaneSurface([wire])

    out = occ.revolve(
        [(2, surf)],
        0.0, 0.0, 0.0,
        0.0, 0.0, 1.0,
        dtheta,
    )

    vol = [Int(tag) for (dim, tag) in out if dim == 3][1]

    return (surface = surf, volume = vol)
end

function add_periodic_sector!(
        occ,
        g,
        theta::Real;
        z_shift::Real = 0.0,
        mesh_h::Real = 0.006)

    blade = add_blade!(occ, g, theta; z_shift = z_shift, mesh_h = mesh_h)
    foot = add_foot_sector!(occ, g, theta; z_shift = z_shift, mesh_h = mesh_h)

    vols = [blade.volume, foot.volume]
    web = nothing
    if Float64(get(g, :epaisseur_disque, 0.0)) > 0.0
        web = add_web_sector!(occ, g, theta; z_shift = z_shift, mesh_h = mesh_h)
        push!(vols, web.volume)
    end

    return (blade = blade, foot = foot, web = web, volumes = vols)
end

function add_complete_periodic_structure!(
        occ,
        g;
        z_shift::Real = 0.0,
        theta_phase::Real = 0.0,
        mesh_h::Real = 0.008)

    before = Set(current_volume_tags())
    dtheta = 2.0 * pi / Float64(g.N)

    for k in 0:(Int(g.N) - 1)
        add_periodic_sector!(
            occ,
            g,
            Float64(theta_phase) + k * dtheta;
            z_shift = z_shift,
            mesh_h = mesh_h,
        )
    end

    occ.synchronize()
    return new_tags_after(before)
end

function add_substructure!(
        occ,
        g;
        z_shift::Real = 0.0,
        theta_phase::Real = 0.0,
        mesh_h::Real = 0.006)

    before = Set(current_volume_tags())

    add_periodic_sector!(
        occ,
        g,
        theta_phase;
        z_shift = z_shift,
        mesh_h = mesh_h,
    )

    occ.synchronize()
    return new_tags_after(before)
end

# ============================================================
# LIAISON ANNULAIRE ENTRE STRUCTURES
# ============================================================

function add_annular_link_sector!(
        occ;
        r_in::Real,
        r_out::Real,
        z1::Real,
        z2::Real,
        theta0::Real,
        dtheta::Real,
        mesh_h::Real)

    z_low = min(Float64(z1), Float64(z2))
    z_high = max(Float64(z1), Float64(z2))

    if z_high - z_low < 1e-12
        return nothing
    end

    prof = [
        (Float64(r_out), z_high),
        (Float64(r_in),  z_high),
        (Float64(r_in),  z_low),
        (Float64(r_out), z_low),
    ]

    pts = [point_cyl!(occ, r, theta0, z, mesh_h) for (r, z) in prof]

    curves = Int[]
    for i in eachindex(pts)
        j = i == lastindex(pts) ? 1 : i + 1
        push!(curves, occ.addLine(pts[i], pts[j]))
    end

    wire = occ.addWire(curves)
    surf = occ.addPlaneSurface([wire])

    out = occ.revolve(
        [(2, surf)],
        0.0, 0.0, 0.0,
        0.0, 0.0, 1.0,
        Float64(dtheta),
    )

    vol = [Int(tag) for (dim, tag) in out if dim == 3][1]
    return vol
end

function add_annular_link!(
        occ,
        g1,
        z_shift1::Real,
        g2,
        z_shift2::Real;
        mesh_h::Real = 0.010,
        n_link_sectors = nothing,
        link_overlap::Real = 0.0)

    before = Set(current_volume_tags())

    r_in, r_out = link_radius_bounds([g1, g2])

    z1 = root_center_z(g1, z_shift1)
    z2 = root_center_z(g2, z_shift2)

    if z2 >= z1
        z_low = z1 - Float64(link_overlap)
        z_high = z2 + Float64(link_overlap)
    else
        z_low = z2 - Float64(link_overlap)
        z_high = z1 + Float64(link_overlap)
    end

    nsec = n_link_sectors === nothing ? lcm(Int(g1.N), Int(g2.N)) : Int(n_link_sectors)
    dtheta = 2.0 * pi / nsec

    for k in 0:(nsec - 1)
        theta0 = k * dtheta
        add_annular_link_sector!(
            occ;
            r_in = r_in,
            r_out = r_out,
            z1 = z_low,
            z2 = z_high,
            theta0 = theta0,
            dtheta = dtheta,
            mesh_h = mesh_h,
        )
    end

    occ.synchronize()
    return new_tags_after(before)
end

function fragment_all_volumes!(occ)
    vols = current_volume_tags()

    if length(vols) >= 2
        object = [(3, vols[1])]
        tools = [(3, v) for v in vols[2:end]]
        occ.fragment(object, tools)
    end

    occ.removeAllDuplicates()
    occ.synchronize()
    return current_volume_tags()
end


# ============================================================
# GROUPES DE NOEUDS DE COUPLAGE / FORCE
# ============================================================

function coupling_z_range(g, z_shift::Real)
    zc = root_center_z(g, z_shift)
    h = Float64(g.H_trapeze_droite)
    return (zc - 0.5 * h, zc + 0.5 * h)
end

function find_inner_boundary_nodes(
        g,
        z_shift::Real;
        mesh_h::Real = 0.008,
        radial_tol = nothing,
        z_tol = nothing)

    rin = Float64(g.rayon_pied_interne)
    zmin, zmax = coupling_z_range(g, z_shift)

    tol_r = radial_tol === nothing ? max(1.0e-7, 0.08 * Float64(mesh_h)) : Float64(radial_tol)
    tol_z = z_tol === nothing ? max(1.0e-7, 0.08 * Float64(mesh_h)) : Float64(z_tol)

    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    nodes = Int[]

    for i in eachindex(node_tags)
        x = Float64(coords[3i - 2])
        y = Float64(coords[3i - 1])
        z = Float64(coords[3i])
        r = hypot(x, y)

        if abs(r - rin) <= tol_r &&
           z >= zmin - tol_z &&
           z <= zmax + tol_z
            push!(nodes, Int(node_tags[i]))
        end
    end

    sort!(unique!(nodes))
    return nodes
end

function collect_node_sets(
        node_specs;
        mesh_h::Real = 0.008)

    sets = Dict{String, Vector{Int}}()

    for spec in node_specs
        name = String(spec[1])
        g = spec[2]
        z_shift = Float64(spec[3])
        sets[name] = find_inner_boundary_nodes(g, z_shift; mesh_h = mesh_h)
    end

    return sets
end

# ============================================================
# FINALISATION
# ============================================================

function finalize_and_mesh!(
        filename::AbstractString;
        element_order::Integer = 1,
        mesh_h::Real = 0.008,
        write_mesh::Bool = true,
        show_gui::Bool = false,
        fragment_before_mesh::Bool = true,
        node_specs = Tuple[])

    occ = gmsh.model.occ
    vols = fragment_before_mesh ? fragment_all_volumes!(occ) : current_volume_tags()
    surfs = current_surface_tags()

    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.setOrder(element_order)

    node_sets = collect_node_sets(
        node_specs;
        mesh_h = mesh_h,
    )

    write_mesh && gmsh.write(filename)
    show_gui && gmsh.fltk.run()

    return (
        volumes = vols,
        surfaces = surfs,
        node_sets = node_sets,
    )
end

# ============================================================
# SUBSTRUCTURES
# Ici lame + pied sont fragmentés avant le maillage.
# Donc pas deux volumes OCC indépendants avec maillages non conformes.
# ============================================================

function substructure_gmsh(
        g,
        filename::AbstractString = "$(g.name)_substructure.msh";
        mesh_h = 0.006,
        element_order = 1,
        write_mesh = true,
        show_gui = false,
        terminal = 0,
        z_shift = 0.0,
        theta_phase = 0.0)

    gmsh.initialize()

    try
        configure_mesh!(element_order = element_order, mesh_h = mesh_h, terminal = terminal)

        gmsh.model.add("$(g.name)_substructure")
        occ = gmsh.model.occ

        vols = add_substructure!(
            occ,
            g;
            z_shift = z_shift,
            theta_phase = theta_phase,
            mesh_h = mesh_h,
        )

        add_named_group(3, vols, "$(g.name)_SUBSTRUCTURE_SOLID")

        return finalize_and_mesh!(
            filename;
            element_order = element_order,
            mesh_h = mesh_h,
            write_mesh = write_mesh,
            show_gui = show_gui,
            fragment_before_mesh = true,
            node_specs = [
                ("$(g.name)_INNER_COUPLING_NODES", g, z_shift),
                ("$(g.name)_FORCE_NODES", g, z_shift),
            ],
        )

    finally
        gmsh.finalize()
    end
end

function p36_substructure_gmsh(filename::AbstractString = "p36_substructure.msh";
        p36 = p36_fig5_parameters(),
        kwargs...)

    return substructure_gmsh(p36, filename; kwargs...)
end

function p60_substructure_gmsh(filename::AbstractString = "p60_substructure.msh";
        p60 = p60_fig5_parameters(),
        kwargs...)

    return substructure_gmsh(p60, filename; kwargs...)
end

p36_microstructure_gmsh(args...; kwargs...) = p36_substructure_gmsh(args...; kwargs...)
p60_microstructure_gmsh(args...; kwargs...) = p60_substructure_gmsh(args...; kwargs...)

# ============================================================
# STRUCTURES COMPLÈTES
# ============================================================

function complete_structure_gmsh(
        g,
        filename::AbstractString = "$(g.name)_complete_structure.msh";
        mesh_h = 0.008,
        element_order = 1,
        write_mesh = true,
        show_gui = false,
        terminal = 0,
        z_shift = 0.0,
        theta_phase = 0.0)

    gmsh.initialize()

    try
        configure_mesh!(element_order = element_order, mesh_h = mesh_h, terminal = terminal)

        gmsh.model.add("$(g.name)_complete_structure")
        occ = gmsh.model.occ

        vols = add_complete_periodic_structure!(
            occ,
            g;
            z_shift = z_shift,
            theta_phase = theta_phase,
            mesh_h = mesh_h,
        )

        add_named_group(3, vols, "$(g.name)_COMPLETE_STRUCTURE_SOLID")

        return finalize_and_mesh!(
            filename;
            element_order = element_order,
            mesh_h = mesh_h,
            write_mesh = write_mesh,
            show_gui = show_gui,
            fragment_before_mesh = true,
            node_specs = [
                ("$(g.name)_INNER_COUPLING_NODES", g, z_shift),
                ("$(g.name)_FORCE_NODES", g, z_shift),
            ],
        )

    finally
        gmsh.finalize()
    end
end

function p36_complete_structure_gmsh(filename::AbstractString = "p36_complete_structure.msh";
        p36 = p36_fig5_parameters(),
        kwargs...)

    return complete_structure_gmsh(p36, filename; kwargs...)
end

function p60_complete_structure_gmsh(filename::AbstractString = "p60_complete_structure.msh";
        p60 = p60_fig5_parameters(),
        kwargs...)

    return complete_structure_gmsh(p60, filename; kwargs...)
end

# ============================================================
# ASSEMBLAGE : TWO PERIODIC STRUCTURES
# Par défaut : Figure 11.
# Lien activé par défaut.
# ============================================================

function two_periodic_structures_gmsh(
        filename::AbstractString = "two_periodic_structures_coupled_nodes.msh";
        p36 = p36_fig11_parameters(),
        p60 = p60_fig11_parameters(),
        mesh_h = 0.010,
        element_order = 1,
        write_mesh = true,
        show_gui = false,
        terminal = 0,
        z_shifts = nothing,
        gap = 0.0,
        theta_phase_p36 = 0.0,
        theta_phase_p60 = 0.0,
        link_structures = false,
        n_link_sectors = nothing)

    gs = [p36, p60]
    shifts = z_shifts === nothing ? auto_stack_shifts(gs; gap = gap) : Float64.(z_shifts)

    gmsh.initialize()

    try
        configure_mesh!(element_order = element_order, mesh_h = mesh_h, terminal = terminal)

        gmsh.model.add("two_periodic_structures_coupled_nodes")
        occ = gmsh.model.occ

        vols_p36 = add_complete_periodic_structure!(
            occ,
            p36;
            z_shift = shifts[1],
            theta_phase = theta_phase_p36,
            mesh_h = mesh_h,
        )

        vols_p60 = add_complete_periodic_structure!(
            occ,
            p60;
            z_shift = shifts[2],
            theta_phase = theta_phase_p60,
            mesh_h = mesh_h,
        )

        vols_link = Int[]
        if link_structures
            # Optionnel uniquement. Par défaut false : pas de liaison solide inventée.
            vols_link = add_annular_link!(
                occ,
                p36,
                shifts[1],
                p60,
                shifts[2];
                mesh_h = mesh_h,
                n_link_sectors = n_link_sectors,
                link_overlap = link_overlap,
            )
        end

        add_named_group(3, vols_p36, "TWO_P36")
        add_named_group(3, vols_p60, "TWO_P60")
        add_named_group(3, vols_link, "TWO_OPTIONAL_SOLID_LINK")
        add_named_group(3, vcat(vols_p36, vols_p60, vols_link), "TWO_PERIODIC_STRUCTURES")

        return finalize_and_mesh!(
            filename;
            element_order = element_order,
            mesh_h = mesh_h,
            write_mesh = write_mesh,
            show_gui = show_gui,
            fragment_before_mesh = true,
            node_specs = [
                ("TWO_P36_COUPLING_NODES", p36, shifts[1]),
                ("TWO_P60_COUPLING_NODES", p60, shifts[2]),
                ("TWO_FORCE_NODES", p36, shifts[1]),
            ],
        )

    finally
        gmsh.finalize()
    end
end

# ============================================================
# ASSEMBLAGE : THREE PERIODIC STRUCTURES
# Par défaut : Figure 5.
# Deux P36 + un P60.
# Lien activé par défaut.
# ============================================================

function three_periodic_structures_gmsh(
        filename::AbstractString = "three_periodic_structures_coupled_nodes.msh";
        p36 = p36_fig5_parameters(),
        p60 = p60_fig5_parameters(),
        mesh_h = 0.010,
        element_order = 1,
        write_mesh = true,
        show_gui = false,
        terminal = 0,
        z_shifts = nothing,
        gap = 0.0,
        theta_phase_p36_lower = 0.0,
        theta_phase_p36_upper = 0.0,
        theta_phase_p60 = 0.0,
        link_structures = false,
        n_link_sectors = nothing)

    gs = [p36, p36, p60]
    shifts = z_shifts === nothing ? auto_stack_shifts(gs; gap = gap) : Float64.(z_shifts)

    gmsh.initialize()

    try
        configure_mesh!(element_order = element_order, mesh_h = mesh_h, terminal = terminal)

        gmsh.model.add("three_periodic_structures_coupled_nodes")
        occ = gmsh.model.occ

        vols_p36_lower = add_complete_periodic_structure!(
            occ,
            p36;
            z_shift = shifts[1],
            theta_phase = theta_phase_p36_lower,
            mesh_h = mesh_h,
        )

        vols_p36_upper = add_complete_periodic_structure!(
            occ,
            p36;
            z_shift = shifts[2],
            theta_phase = theta_phase_p36_upper,
            mesh_h = mesh_h,
        )

        vols_p60 = add_complete_periodic_structure!(
            occ,
            p60;
            z_shift = shifts[3],
            theta_phase = theta_phase_p60,
            mesh_h = mesh_h,
        )

        vols_link_12 = Int[]
        vols_link_23 = Int[]

        if link_structures
            # Optionnel uniquement. Par défaut false : pas de liaison solide inventée.
            vols_link_12 = add_annular_link!(
                occ,
                p36,
                shifts[1],
                p36,
                shifts[2];
                mesh_h = mesh_h,
                n_link_sectors = n_link_sectors,
                link_overlap = link_overlap,
            )

            vols_link_23 = add_annular_link!(
                occ,
                p36,
                shifts[2],
                p60,
                shifts[3];
                mesh_h = mesh_h,
                n_link_sectors = n_link_sectors,
                link_overlap = link_overlap,
            )
        end

        add_named_group(3, vols_p36_lower, "THREE_P36_LOWER")
        add_named_group(3, vols_p36_upper, "THREE_P36_UPPER")
        add_named_group(3, vols_p60, "THREE_P60")
        add_named_group(3, vols_link_12, "THREE_OPTIONAL_SOLID_LINK_P36_P36")
        add_named_group(3, vols_link_23, "THREE_OPTIONAL_SOLID_LINK_P36_P60")
        add_named_group(
            3,
            vcat(vols_p36_lower, vols_p36_upper, vols_p60, vols_link_12, vols_link_23),
            "THREE_PERIODIC_STRUCTURES",
        )

        return finalize_and_mesh!(
            filename;
            element_order = element_order,
            mesh_h = mesh_h,
            write_mesh = write_mesh,
            show_gui = show_gui,
            fragment_before_mesh = true,
            node_specs = [
                ("THREE_P36_LOWER_COUPLING_NODES", p36, shifts[1]),
                ("THREE_P36_UPPER_COUPLING_NODES", p36, shifts[2]),
                ("THREE_P60_COUPLING_NODES", p60, shifts[3]),
                ("THREE_FORCE_NODES", p36, shifts[1]),
            ],
        )

    finally
        gmsh.finalize()
    end
end


# ============================================================
# AFFICHAGE SEUL : TROIS SOUS-STRUCTURES P36 + P36 + P60
#
# Contrairement à three_periodic_structures_gmsh, cette fonction
# ne construit pas les anneaux complets. Elle ajoute seulement un
# secteur P36, un second secteur P36 et un secteur P60 dans le même
# modèle Gmsh, puis ouvre une unique fenêtre graphique.
# Aucun maillage et aucun fichier .msh ne sont générés.
# ============================================================

function plot_three_substructures_gmsh(;
        p36 = p36_fig5_parameters(),
        p60 = p60_fig5_parameters(),
        mesh_h::Real = 0.006,
        element_order::Integer = 1,
        terminal::Integer = 1,
        z_shifts = nothing,
        gap::Real = 0.0,
        theta_phase_p36_lower::Real = 0.0,
        theta_phase_p36_upper::Real = 0.0,
        theta_phase_p60::Real = 0.0,
        show_gui::Bool = true)

    # Empilement vertical : P36 inférieur, P36 supérieur, puis P60.
    structures = [p36, p36, p60]
    shifts = z_shifts === nothing ?
             auto_stack_shifts(structures; gap = gap) :
             Float64.(z_shifts)

    length(shifts) == 3 ||
        error("z_shifts doit contenir exactement trois valeurs : P36, P36, P60.")

    gmsh.initialize()

    try
        configure_mesh!(
            element_order = element_order,
            mesh_h = mesh_h,
            terminal = terminal,
        )

        gmsh.model.add("three_substructures_P36_P36_P60")
        occ = gmsh.model.occ

        # Les trois sous-structures sont construites dans le MÊME modèle OCC.
        add_substructure!(
            occ,
            p36;
            z_shift = shifts[1],
            theta_phase = theta_phase_p36_lower,
            mesh_h = mesh_h,
        )

        add_substructure!(
            occ,
            p36;
            z_shift = shifts[2],
            theta_phase = theta_phase_p36_upper,
            mesh_h = mesh_h,
        )

        add_substructure!(
            occ,
            p60;
            z_shift = shifts[3],
            theta_phase = theta_phase_p60,
            mesh_h = mesh_h,
        )

        # Étape indispensable : elle rend conformes les jonctions lame/pied.
        # Elle remplace les anciens tags OCC par les tags fragmentés définitifs.
        volumes = fragment_all_volumes!(occ)
        surfaces = current_surface_tags()

        isempty(volumes) &&
            error("Aucun volume 3D n'a été créé pour P36 + P36 + P60.")

        # Le maillage est généré uniquement pour obtenir le vrai plot 3D.
        # Aucun fichier .msh n'est écrit.
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(Int(element_order))

        # Force l'affichage de toutes les entités et des arêtes du maillage.
        gmsh.model.setVisibility(gmsh.model.getEntities(), 1, true)
        gmsh.option.setNumber("Mesh.SurfaceEdges", 1)
        gmsh.option.setNumber("Mesh.VolumeEdges", 1)

        println("P36 + P36 + P60 : ", length(volumes), " volumes 3D et ",
                length(surfaces), " surfaces créés.")

        show_gui && gmsh.fltk.run()

        return (
            volumes = volumes,
            surfaces = surfaces,
            z_shifts = shifts,
        )

    finally
        gmsh.finalize()
    end
end

# ============================================================
# DISPATCH GLOBAL
# ============================================================

function global_periodic_structure_gmsh(case_name::Symbol; kwargs...)
    if case_name === :p36_substructure
        return p36_substructure_gmsh("p36_substructure.msh"; kwargs...)
    elseif case_name === :p60_substructure
        return p60_substructure_gmsh("p60_substructure.msh"; kwargs...)
    elseif case_name === :p36_complete
        return p36_complete_structure_gmsh("p36_complete_structure.msh"; kwargs...)
    elseif case_name === :p60_complete
        return p60_complete_structure_gmsh("p60_complete_structure.msh"; kwargs...)
    elseif case_name === :two_periodic_structures
        return two_periodic_structures_gmsh("two_periodic_structures_coupled_nodes.msh"; kwargs...)
    elseif case_name === :three_periodic_structures
        return three_periodic_structures_gmsh("three_periodic_structures_coupled_nodes.msh"; kwargs...)
    elseif case_name === :plot_three_substructures
        return plot_three_substructures_gmsh(; kwargs...)
    else
        error("case_name inconnu")
    end
end

# ============================================================
# EXÉCUTION DIRECTE : UNE SEULE FENÊTRE GMSH
# ============================================================

if abspath(PROGRAM_FILE) == @__FILE__
    plot_three_substructures_gmsh(
        p36 = p36_parameters(H_tete = 0.070),
        p60 = p60_parameters(z_lame_top = 0.150),
        gap = 0.0,
        show_gui = true,
        terminal = 1,
    )
     # ---- Substructure P60 Figure 5 / 8 ----
    # p60_substructure_gmsh(
    #     "p60_fig5_substructure.msh";
    #     p60 = p60_parameters(z_lame_top = 0.150),
    #     show_gui = true,
    #     terminal = 0,
    # )

    # ---- Two periodic structures Figure 11 avec liaison FE ----
    # two_periodic_structures_gmsh(
    #     "fig11_two_periodic_structures_coupled_nodes.msh";
    #     p36 = p36_parameters(H_tete = 0.110),
    #     p60 = p60_parameters(z_lame_top = 0.190),
    #     link_structures = false,
    #     show_gui = true,
    #     terminal = 0,
    # )

    # ---- Three periodic structures Figure 5 avec liaison FE ----
    # three_periodic_structures_gmsh(
    #     "fig5_three_periodic_structures_coupled_nodes.msh";
    #     p36 = p36_parameters(H_tete = 0.070),
    #     p60 = p60_parameters(z_lame_top = 0.150),
    #     link_structures = false,
    #     show_gui = true,
    #     terminal = 0,
    # )
end
