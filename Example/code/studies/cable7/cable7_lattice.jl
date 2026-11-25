# ==============================================================================
# studies/cable7/cable7_gbms_order_study.jl
# ==============================================================================
# Étude automatique Lin2 -> Lin5 du câble 7 brins.
#
# Modèle calculé :
#   - lignes moyennes hélicoïdales Gmsh ;
#   - BeamMaterial3D de HomoLib ;
#   - six contacts analytiques central-périphérique ;
#   - état de contact Hertz calculé depuis la tension totale ;
#   - formulation cartésienne comparée algébriquement à la base screw ;
#   - résolution WFEM suivie par les outils existants de PeriodicStructures.
#
# Référence unique :
#   modèle éléments finis 3D réduit par GBMS, calculé directement par
#   run_twisted_highomega_probe puis balayé avec le même solveur WFEM et les
#   mêmes paramètres de suivi que le modèle poutre (aucun fichier CSV).
#
# Les fonctions de forme, leurs dérivées, l'ordre nodal et les règles
# d'intégration ne sont pas redéfinis ici. Ils sont appelés depuis HomoLib.
# ==============================================================================

using HomoLib
using LinearAlgebra
using SparseArrays
using DelimitedFiles
using Printf
using Statistics
using CairoMakie
using LaTeXStrings

import HomoLib: shape_functions, integration_rule, get_element_family
import PeriodicStructures: compute_dispersion_tracked

include(joinpath(@__DIR__, "..", "..", "mesh", "cable_7_lattice.jl"))

# Référence GBMS : on réutilise le code WFEM torsadé existant et validé
# (run_twisted_highomega_probe), rien n'est réimplémenté ici.
if !isdefined(@__MODULE__, :run_twisted_highomega_probe)
    isdefined(@__MODULE__, :build_cable7_cell) ||
        include(joinpath(@__DIR__, "wfem_cable7_base.jl"))
    isdefined(@__MODULE__, :dispersion_points) ||
        include(joinpath(@__DIR__, "..", "..", "dispersion", "dispersion_plots.jl"))
    isdefined(@__MODULE__, :run_twisted_validation) ||
        include(joinpath(@__DIR__, "wfem_cable7_twisted.jl"))
    include(joinpath(@__DIR__, "wfem_cable7_twisted_probe.jl"))
end

Base.@kwdef struct Cable7GBMSParameters
    E::Float64 = 217.0e9
    nu::Float64 = 0.28
    rho::Float64 = 7800.0
    central_radius::Float64 = 2.7e-3
    outer_radius_ratio::Float64 = 0.967
    lay_angle_deg::Float64 = 7.9
    shear_correction::Float64 = 6.0 / 7.0

    cell_length::Float64 = 1.0e-4
    element_type::Symbol = :Lin3
    n_elements_per_wire::Int = 1
    helix_geometry_points::Int = 9

    total_pretension::Float64 = 192.0e3
    contact_farfield::Bool = true

    beam_integration_order::Int = 0
    contact_integration_order::Int = 0
    radial_integration_order::Int = 8
    angular_integration_order::Int = 32

    # Balayage fréquentiel partagé par le modèle poutre et la référence GBMS.
    Omega_min::Float64 = 1.0e-6
    Omega_max::Float64 = 2.0
    n_frequency::Int = 200

    # Modèle éléments finis 3D réduit par GBMS servant de référence.
    # Paramètres de l'appel validé run_twisted_highomega_probe.
    # gbms_cell_length est découplé de cell_length : la relation de dispersion
    # k(omega) est une propriété du guide et ne dépend pas de la longueur de
    # cellule (seul l'aliasing kL < pi compte), alors que la résolution axiale du
    # maillage 3D conditionne, elle, la complétude du spectre. Allonger la
    # cellule poutre pour l'étude en ordre ne doit donc pas dégrader la référence.
    gbms_cell_length::Float64 = 1.0e-4
    gbms_element_type::Symbol = :Pri6
    gbms_n_layers::Int = 2
    gbms_nfixed::Int = 200
    gbms_nev::Int = 120

    # Solveur dense : sur ces tailles de cellule (poutre ~210 DDL, GBMS réduite
    # ~678 DDL) il est plus rapide que le solveur partiel ET plus complet.
    # Mesuré : poutre x30 a x137, GBMS x5.6 ; branches 35 contre 34 (poutre) et
    # 35 contre 28 (GBMS), le solveur partiel amputant le spectre.
    wfem_method::Symbol = :alvaro
    nev::Union{Symbol,Int} = :auto
    max_branches::Int = 42
    tracking_method::Symbol = :mac
    mac_threshold::Float64 = 0.05
    mac_weight::Float64 = 0.05
    vg_weight::Float64 = 0.05
    max_tracking_gap::Int = 4
    max_k_deviation::Float64 = 0.40
    max_tracking_score::Float64 = 0.25
    revival_mac::Float64 = 0.45
    tol_unit::Float64 = 5.0e-2
    attn_max::Float64 = 1.0e-3
    kL_min::Float64 = 1.0e-8
    solver_tolerance::Float64 = 1.0e-8
    solver_restarts::Int = 160

    kR0_max::Float64 = 2.2
    velocity_max::Float64 = 1.75
    high_frequency_Omega_min::Float64 = 1.25

    appendix_g_omega_floor::Float64 = 0.02
    appendix_g_velocity_floor::Float64 = 0.05
    appendix_g_wavenumber_floor::Float64 = 0.05
    appendix_g_wavenumber_weight::Float64 = 0.0
    appendix_g_error_limit::Float64 = 0.05
    appendix_g_color_max_percent::Float64 = 20.0
    gbms_kR0_jump_max::Float64 = 0.10
    gbms_velocity_jump_max::Float64 = 0.20

    match_velocity_weight::Float64 = 0.15
    match_missing_weight::Float64 = 0.75
    match_acceptance_cost::Float64 = 1.50
    match_minimum_overlap::Int = 4
    complete_branch_coverage::Float64 = 0.95

    basis_validation_Omega::NTuple{3,Float64} = (0.137, 0.731, 1.619)
    basis_tolerance::Float64 = 5.0e-10
    show_solver_progress::Bool = true
end

const Cable7FrameValidationParameters = Cable7GBMSParameters

function beam_quadrature_order(p::Cable7GBMSParameters)
    p.beam_integration_order > 0 && return p.beam_integration_order
    return max(2, line_element_order(p.element_type) + 1)
end

function contact_quadrature_order(p::Cable7GBMSParameters)
    p.contact_integration_order > 0 && return p.contact_integration_order
    return max(3, line_element_order(p.element_type) + 2)
end

function validate_parameters(p::Cable7GBMSParameters)
    p.E > 0.0 || error("E doit être strictement positif.")
    -1.0 < p.nu < 0.5 || error("nu doit appartenir à (-1, 0.5).")
    p.rho > 0.0 || error("rho doit être strictement positif.")
    p.central_radius > 0.0 || error("central_radius doit être strictement positif.")
    p.outer_radius_ratio > 0.0 || error("outer_radius_ratio doit être strictement positif.")
    0.0 < p.lay_angle_deg < 90.0 || error("lay_angle_deg doit appartenir à (0, 90).")
    p.shear_correction > 0.0 || error("shear_correction doit être strictement positif.")
    p.cell_length > 0.0 || error("cell_length doit être strictement positif.")
    p.n_elements_per_wire >= 1 || error("n_elements_per_wire doit être au moins égal à 1.")
    p.helix_geometry_points >= 3 || error("helix_geometry_points doit être au moins égal à 3.")
    isodd(p.helix_geometry_points) || error("helix_geometry_points doit être impair.")
    p.total_pretension > 0.0 || error("total_pretension doit être strictement positive.")
    p.radial_integration_order >= 2 || error("radial_integration_order doit être au moins égal à 2.")
    p.angular_integration_order >= 8 || error("angular_integration_order doit être au moins égal à 8.")
    p.max_branches >= 1 || error("max_branches doit être positif.")
    p.nev isa Symbol || p.nev >= 2 || error("nev entier doit être au moins égal à 2.")
    0.0 < p.complete_branch_coverage <= 1.0 || error("complete_branch_coverage doit appartenir à (0,1].")
    p.match_minimum_overlap >= 1 || error("match_minimum_overlap doit être positif.")
    p.appendix_g_omega_floor > 0.0 || error("appendix_g_omega_floor doit être positif.")
    p.appendix_g_velocity_floor > 0.0 || error("appendix_g_velocity_floor doit être positif.")
    p.appendix_g_wavenumber_floor > 0.0 || error("appendix_g_wavenumber_floor doit être positif.")
    p.appendix_g_wavenumber_weight >= 0.0 || error("appendix_g_wavenumber_weight doit être positif ou nul.")
    0.0 < p.appendix_g_error_limit < 1.0 || error("appendix_g_error_limit doit appartenir à (0,1).")
    p.appendix_g_color_max_percent > 0.0 || error("appendix_g_color_max_percent doit être positif.")
    p.gbms_kR0_jump_max > 0.0 || error("gbms_kR0_jump_max doit être positif.")
    p.gbms_velocity_jump_max > 0.0 || error("gbms_velocity_jump_max doit être positif.")
    p.basis_tolerance > 0.0 || error("basis_tolerance doit être strictement positif.")
    p.gbms_cell_length > 0.0 || error("gbms_cell_length doit être strictement positif.")
    # Repliement de Brillouin : une cellule de longueur L ne représente que
    # |k| L < pi. Au-dela le spectre est replie sans avertissement.
    for (name, L) in (("cell_length", p.cell_length),
                      ("gbms_cell_length", p.gbms_cell_length))
        kL_max = (p.kR0_max / p.central_radius) * L
        kL_max < pi ||
            error("$name = $L replie le spectre : k_max*L = $(round(kL_max, digits=3)) " *
                  ">= pi. Reduire la longueur de cellule sous " *
                  "$(round(pi * p.central_radius / p.kR0_max, sigdigits=3)) m.")
    end
    line_element_order(p.element_type)
    beam_quadrature_order(p)
    contact_quadrature_order(p)
    return nothing
end

function with_element_type(p::Cable7GBMSParameters, element_type::Symbol)
    names = fieldnames(typeof(p))
    values = NamedTuple{names}(Tuple(getfield(p, name) for name in names))
    updated = merge(values, (; element_type))
    return Cable7GBMSParameters(; updated...)
end

shear_modulus(p::Cable7GBMSParameters) = p.E / (2.0 * (1.0 + p.nu))
shear_velocity(p::Cable7GBMSParameters) = sqrt(shear_modulus(p) / p.rho)

function cable7_helix_data(p::Cable7GBMSParameters)
    R0 = p.central_radius
    Rj = p.outer_radius_ratio * R0
    Rh = R0 + Rj
    psi = deg2rad(p.lay_angle_deg)
    pitch = 2.0 * pi * Rh / tan(psi)
    pitch_arc_length = hypot(pitch, 2.0 * pi * Rh)
    beta_rate = 2.0 * pi / pitch
    kappa = 4.0 * pi^2 * Rh / pitch_arc_length^2
    tau = 2.0 * pi * pitch / pitch_arc_length^2
    axial_to_arc = pitch / pitch_arc_length
    return (; R0, Rj, Rh, psi, pitch, pitch_arc_length, beta_rate, kappa, tau,
            axial_to_arc, cell_twist = beta_rate * p.cell_length)
end

function prestress_state(p::Cable7GBMSParameters)
    h = cable7_helix_data(p)
    A0 = pi * h.R0^2
    Aj = pi * h.Rj^2
    c = cos(h.psi)
    axial_rigidity = p.E * (A0 + 6.0 * Aj * c^3)
    axial_strain = p.total_pretension / axial_rigidity
    central_axial_force = p.E * A0 * axial_strain
    outer_axial_force = p.E * Aj * axial_strain * c^2
    reconstructed_tension = central_axial_force + 6.0 * outer_axial_force * c
    tension_error = abs(reconstructed_tension - p.total_pretension) / p.total_pretension
    tension_error <= 1.0e-12 ||
        error("La répartition des efforts ne reconstruit pas la tension totale.")

    contact_line_load = outer_axial_force * h.kappa
    reduced_radius = 1.0 / (1.0 / h.R0 + 1.0 / h.Rj)
    reduced_modulus = p.E / (2.0 * (1.0 - p.nu^2))
    contact_half_width = sqrt(4.0 * contact_line_load * reduced_radius /
                              (pi * reduced_modulus))
    0.0 < contact_half_width < min(h.R0, h.Rj) ||
        error("La demi-largeur de contact calculée est invalide.")

    return (; total_tension = p.total_pretension, axial_strain,
            central_axial_force, outer_axial_force, contact_line_load,
            reduced_radius, reduced_modulus, contact_half_width, tension_error)
end

function make_mesh_parameters(p::Cable7GBMSParameters)
    h = cable7_helix_data(p)
    return Cable7LatticeParameters(
        central_radius = p.central_radius,
        outer_radius_ratio = p.outer_radius_ratio,
        lay_angle_deg = p.lay_angle_deg,
        cell_length = p.cell_length,
        cell_twist_deg = rad2deg(h.cell_twist),
        helix_geometry_points = p.helix_geometry_points,
        element_type = p.element_type,
        n_elements_per_wire = p.n_elements_per_wire,
    )
end

function validate_mesh(cell, p::Cable7GBMSParameters)
    mesh = cell.mesh
    order = line_element_order(p.element_type)
    nodes_per_element = line_element_node_count(p.element_type)
    expected_elements = 7 * p.n_elements_per_wire
    expected_nodes = 7 * (order * p.n_elements_per_wire + 1)
    size(mesh.connectivity) == (expected_elements, nodes_per_element) ||
        error("Connectivité attendue ($expected_elements,$nodes_per_element), reçue $(size(mesh.connectivity)).")
    size(mesh.nodes, 1) == expected_nodes ||
        error("$expected_nodes nœuds compacts attendus; reçu $(size(mesh.nodes,1)).")
    length(mesh.back_nodes) == 7 || error("La section BACK doit contenir sept nœuds.")
    length(mesh.front_nodes) == 7 || error("La section FRONT doit contenir sept nœuds.")
    hasproperty(mesh, :wire_element_ranges) || error("wire_element_ranges est absent du maillage.")
    hasproperty(mesh, :element_wire_ids) || error("element_wire_ids est absent du maillage.")
    hasproperty(mesh, :nodes_per_element) || error("nodes_per_element est absent du maillage.")
    abs(cell.dimensions.twist) > 0.0 || error("La géométrie parallèle n'est pas admise.")
    angle_error = abs(rad2deg(cell.dimensions.effective_lay_angle) - p.lay_angle_deg)
    angle_error <= 1.0e-10 ||
        error("L'angle Gmsh et l'angle du modèle diffèrent de $angle_error degré.")
    return nothing
end

function frame_NBT_and_derivative(wire_id::Integer, z::Real, p::Cable7GBMSParameters)
    0 <= wire_id <= 6 || error("wire_id doit appartenir à 0:6.")
    h = cable7_helix_data(p)
    phase = h.beta_rate * Float64(z)
    beta = wire_id == 0 ? phase : (wire_id - 1) * pi / 3.0 + phase
    c = cos(beta)
    s = sin(beta)
    b = h.beta_rate
    N = [c, s, 0.0]
    dN = b .* [-s, c, 0.0]

    if wire_id == 0
        B = [-s, c, 0.0]
        dB = b .* [-c, -s, 0.0]
        T = [0.0, 0.0, 1.0]
        dT = zeros(3)
    else
        a = h.axial_to_arc
        g = 2.0 * pi * h.Rh / h.pitch_arc_length
        B = [-a * s, a * c, -g]
        dB = b .* [-a * c, -a * s, 0.0]
        T = [-g * s, g * c, a]
        dT = b .* [-g * c, -g * s, 0.0]
    end

    Q = hcat(N, B, T)
    dQ = hcat(dN, dB, dT)
    orthogonality = norm(transpose(Q) * Q - Diagonal(ones(3)), Inf)
    orthogonality <= 1.0e-12 ||
        error("Le repère NBT du fil $wire_id n'est pas orthonormal: $orthogonality.")
    return Q, dQ
end

function generalized_frame_NBT_and_derivative(wire_id::Integer, z::Real,
                                              p::Cable7GBMSParameters)
    Q3, dQ3 = frame_NBT_and_derivative(wire_id, z, p)
    Q6 = zeros(6, 6)
    dQ6 = zeros(6, 6)
    Q6[1:3, 1:3] .= Q3
    Q6[4:6, 4:6] .= Q3
    dQ6[1:3, 1:3] .= dQ3
    dQ6[4:6, 4:6] .= dQ3
    return Q6, dQ6
end

function section_frame_NBT_and_derivative(z::Real, p::Cable7GBMSParameters)
    Q = zeros(42, 42)
    dQ = zeros(42, 42)
    for wire_id in 0:6
        rows = 6 * wire_id + 1:6 * wire_id + 6
        Q6, dQ6 = generalized_frame_NBT_and_derivative(wire_id, z, p)
        Q[rows, rows] .= Q6
        dQ[rows, rows] .= dQ6
    end
    return Q, dQ
end

function beam_reference_direction(mesh, p::Cable7GBMSParameters)
    return function (element, quadrature_point, position, tangent)
        wire_id = mesh.element_wire_ids[element]
        Q, _ = frame_NBT_and_derivative(wire_id, position[3], p)
        return Q[:, 1]
    end
end

function circular_section(radius::Real)
    R = Float64(radius)
    R > 0.0 || error("Le rayon de section doit être strictement positif.")
    I = pi * R^4 / 4.0
    return (; radius = R, A = pi * R^2, I2 = I, I3 = I, J = 2.0 * I, Ip = 2.0 * I)
end

function make_beam_material(section, p::Cable7GBMSParameters)
    return BeamMaterial3D(E = p.E, ν = p.nu, ρ = p.rho, A = section.A,
                          κ2 = p.shear_correction, κ3 = p.shear_correction,
                          I2 = section.I2, I3 = section.I3,
                          J = section.J, Ip = section.Ip)
end

function assemble_beam_matrices_cartesian(cell, p::Cable7GBMSParameters)
    mesh = cell.mesh
    central_section = circular_section(p.central_radius)
    outer_section = circular_section(p.central_radius * p.outer_radius_ratio)
    central_material = make_beam_material(central_section, p)
    outer_material = make_beam_material(outer_section, p)
    materials = BeamMaterial3D[central_material, outer_material]
    element_phases = [wire_id == 0 ? 1 : 2 for wire_id in mesh.element_wire_ids]
    orientation = beam_reference_direction(mesh, p)

    geometry = precompute_geometric_data(
        p.element_type,
        beam_quadrature_order(p),
        3,
        mesh.connectivity,
        mesh.nodes,
        central_material;
        beam_orientation = orientation,
    )

    assembled = assemble_KMF(mesh.connectivity, mesh.nodes, materials, 3,
                             element_phases, geometry; compute_mass = :consistent)
    ndof = 6 * size(mesh.nodes, 1)
    size(assembled.K) == (ndof, ndof) ||
        error("Kbeam possède une taille incorrecte: $(size(assembled.K)).")
    size(assembled.M) == size(assembled.K) ||
        error("Kbeam et Mbeam doivent avoir la même taille.")
    return (; Kbeam = assembled.K, Mbeam = assembled.M, materials,
            central_section, outer_section, element_phases,
            geometric_data = geometry)
end


# ==============================================================================
# Lois analytiques des six contacts
# ==============================================================================

kolosov_constant(nu::Real) = 3.0 - 4.0 * Float64(nu)

function local_contact_compliance(radius::Real, half_width::Real, p::Cable7GBMSParameters;
                                  beam_correction::Bool = true, off_diagonal::Bool = false,
                                  moment_form::Bool = true)
    R, a = Float64(radius), Float64(half_width)
    R > 0.0 || error("Le rayon de contact doit être strictement positif.")
    0.0 < a < R || error("La demi-largeur de contact doit appartenir à (0,R).")
    mu, k = shear_modulus(p), kolosov_constant(p.nu)
    f, e = 1.0 / (4.0 * pi * mu), exp(1.0)
    Cxx = f * ((k + 1.0) * log(2.0 * R / (a * e)) + 3.0 - 1.0 / 6.0)
    Cyy = f * ((k + 1.0) * log(2.0 * R / (a * sqrt(e))) - 0.5)
    Czz = f * (4.0 * log(2.0 * R / a) + 0.5 - (beam_correction ? 24.0 / 7.0 : 0.0))
    Caa = f * (2.0 * R^2 / a^2 * (k + 1.0))
    moment_form && (Caa /= R^2)
    C = zeros(4, 4)
    C[1, 1], C[2, 2], C[3, 3], C[4, 4] = Cxx, Cyy, Czz, Caa
    if off_diagonal
        C[1, 4] = f * (-1.5 * k + 11.0 / 6.0)
        C[4, 1] = f * (R * pi * (k - 1.0) / (2.0 * a))
        if moment_form
            C[1, 4] /= R
            C[4, 1] /= R
        end
    end
    return C
end

function farfield_contact_compliance(theta::Real, p::Cable7GBMSParameters;
                                     beam_correction::Bool = true)
    angle = mod(Float64(theta), 2.0 * pi)
    mu, k = shear_modulus(p), kolosov_constant(p.nu)
    f, c, s = 1.0 / (4.0 * pi * mu), cos(angle), sin(angle)
    lg = log(abs(2.0 * sin(angle / 2.0)))
    Gyy = f * (0.5 - (k + 1.0) * lg - 0.5 * (k + 1.0 + 2.0 * c) * c)
    Gxy = f * (0.5 * (k - 1.0) * (angle - pi) + 0.5 * (k + 1.0 + 2.0 * c) * s)
    Gxx = f * (0.5 - (k + 1.0) * lg - (k - 1.0 / 3.0 - c) * c)
    Gyx = f * (-0.5 * (k - 1.0) * (angle - pi) - (k - 1.0 / 3.0 - c) * s)
    Gzz = f * (-4.0 * lg + 0.5 - (beam_correction ? 24.0 * c / 7.0 : 0.0))
    G = zeros(4, 4)
    G[1, 1], G[1, 2], G[2, 1], G[2, 2], G[3, 3] = Gxx, Gxy, Gyx, Gyy, Gzz
    R = [c -s 0.0 0.0; s c 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 1.0]
    return transpose(R) * G
end

function global_contact_compliance(p::Cable7GBMSParameters, prestress)
    R0, Rj, a = p.central_radius, p.outer_radius_ratio * p.central_radius, prestress.contact_half_width
    reorder = [2, 1, 3, 4]
    Cc = local_contact_compliance(R0, a, p)[reorder, reorder]
    Cp = local_contact_compliance(Rj, a, p)[reorder, reorder]
    C = zeros(24, 24)
    for contact in 1:6
        rows = 4 * contact - 3:4 * contact
        C[rows, rows] .= Cc + Cp
    end
    if p.contact_farfield
        for i in 1:6, j in 1:6
            i == j && continue
            rows, columns = 4 * i - 3:4 * i, 4 * j - 3:4 * j
            C[rows, columns] .= farfield_contact_compliance((i - j) * pi / 3.0, p)[reorder, reorder]
        end
    end
    reciprocity = norm(C - transpose(C)) / max(norm(C), eps(Float64))
    reciprocity <= 1.0e-12 || error("La compliance globale viole la réciprocité: $reciprocity.")
    eigmin(Symmetric(C)) > 0.0 || error("La compliance globale n'est pas définie positive.")
    return C
end

function beam_strain_kinematic_matrices(kappa::Real, tau::Real)
    k, t = Float64(kappa), Float64(tau)
    Ee0 = [0.0 -t k 0.0 -1.0 0.0; t 0.0 0.0 1.0 0.0 0.0; -k 0.0 0.0 0.0 0.0 0.0]
    Ee1 = [1.0 0.0 0.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0 0.0 0.0; 0.0 0.0 1.0 0.0 0.0 0.0]
    Er0 = [0.0 0.0 0.0 0.0 -t k; 0.0 0.0 0.0 t 0.0 0.0; 0.0 0.0 0.0 -k 0.0 0.0]
    Er1 = [0.0 0.0 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 0.0 0.0 1.0]
    return Ee0, Ee1, Er0, Er1
end

function augmented_contact_kinematics(radius::Real, kappa::Real, tau::Real, x1::Real, x2::Real, nu::Real)
    R, x_1, x_2, poisson = Float64(radius), Float64(x1), Float64(x2), Float64(nu)
    alpha = (2.0 * R^2 - 3.0 * (x_1^2 + x_2^2)) / (7.0 * R^2)
    UT0 = [1.0 0.0 0.0 0.0 0.0 -x_2; 0.0 1.0 0.0 0.0 0.0 x_1; 0.0 0.0 1.0 x_2 -x_1 0.0]
    Ve = [0.0 0.0 -poisson * x_1; 0.0 0.0 -poisson * x_2; alpha * x_1 alpha * x_2 0.0]
    Vr = [-poisson * x_1 * x_2 (poisson / 2.0) * (x_1^2 - x_2^2) 0.0;
          (poisson / 2.0) * (x_1^2 - x_2^2) poisson * x_1 * x_2 0.0; 0.0 0.0 0.0]
    Ee0, Ee1, Er0, Er1 = beam_strain_kinematic_matrices(kappa, tau)
    augment(A, last_value) = vcat(A, [0.0 0.0 0.0 0.0 0.0 last_value])
    return (; UT0 = augment(UT0, 1.0), Ue0 = augment(Ve * Ee0, 0.0), Ue1 = augment(Ve * Ee1, 0.0),
            Ur0 = augment(Vr * Er0, 0.0), Ur1 = augment(Vr * Er1, 0.0))
end

function contact_frame_matrix(radius::Real, pitch::Real, beta::Real)
    R, L, angle = Float64(radius), Float64(pitch), Float64(beta)
    l = hypot(L, 2.0 * pi * R)
    N = [cos(angle), sin(angle), 0.0]
    T = [-(2.0 * pi * R / l) * sin(angle), (2.0 * pi * R / l) * cos(angle), L / l]
    B = [-(L / l) * sin(angle), (L / l) * cos(angle), -2.0 * pi * R / l]
    Q = zeros(4, 4)
    Q[1:3, 1] .= N
    Q[1:3, 2] .= B
    Q[1:3, 3] .= T
    Q[4, 4] = 1.0
    return Q
end

function contact_transforms(p::Cable7GBMSParameters)
    h = cable7_helix_data(p)
    D0, D1 = zeros(24, 42), zeros(24, 42)
    Up = augmented_contact_kinematics(h.Rj, h.kappa, h.tau, -h.Rj, 0.0, p.nu)
    for contact in 1:6
        beta = (contact - 1) * pi / 3.0
        Rcj = contact_frame_matrix(h.R0, h.pitch, beta)
        Rpj = contact_frame_matrix(h.Rh, h.pitch, beta)
        Uc = augmented_contact_kinematics(h.R0, 0.0, h.beta_rate,
                                          h.R0 * cos(beta), h.R0 * sin(beta), p.nu)
        rows = 4 * contact - 3:4 * contact
        peripheral = 6 * contact + 1:6 * contact + 6
        D0[rows, 1:6] .= transpose(Rcj) * (Uc.UT0 + Uc.Ue0 + Uc.Ur0)
        D0[rows, peripheral] .= -transpose(Rcj) * Rpj * (Up.UT0 + Up.Ue0 + Up.Ur0)
        D1[rows, 1:6] .= transpose(Rcj) * (Uc.Ue1 + Uc.Ur1)
        D1[rows, peripheral] .= -transpose(Rcj) * Rpj * (Up.Ue1 + Up.Ur1)
    end
    axial_scaling = ones(42)
    for wire in 1:6
        axial_scaling[6 * wire + 1:6 * wire + 6] .= h.axial_to_arc
    end
    return D0, D1 * Diagonal(axial_scaling)
end

function contact_model(p::Cable7GBMSParameters, prestress)
    C = global_contact_compliance(p, prestress)
    D0, D1z = contact_transforms(p)
    Cfactor = cholesky(Symmetric(C))
    K0 = transpose(D0) * (Cfactor \ D0)
    K1 = transpose(D0) * (Cfactor \ D1z) - transpose(D1z) * (Cfactor \ D0)
    K2 = transpose(D1z) * (Cfactor \ D1z)
    return (; C, Cfactor, D0, D1z, K0, K1, K2)
end


# ==============================================================================
# Interpolation du contact par les fonctions existantes de HomoLib
# ==============================================================================

function line_quadrature(element_type::Symbol, integration_order::Integer)
    points, weights = integration_rule(element_type, Int(integration_order), Val(1))
    coordinates = Float64[]
    for point in points
        push!(coordinates, point isa Number ? Float64(point) : Float64(point[1]))
    end
    return coordinates, Float64.(weights)
end

function ordered_element_nodes(connectivity_row, nodes::AbstractMatrix)
    element_nodes = Int.(collect(connectivity_row))
    length(element_nodes) >= 2 || error("Un élément de ligne doit posséder au moins deux nœuds.")
    if nodes[element_nodes[1], 3] > nodes[element_nodes[2], 3]
        old_nodes = copy(element_nodes)
        element_nodes[1] = old_nodes[2]
        element_nodes[2] = old_nodes[1]
        length(element_nodes) > 2 && (element_nodes[3:end] .= reverse(old_nodes[3:end]))
    end
    nodes[element_nodes[1], 3] < nodes[element_nodes[2], 3] ||
        error("Un élément de ligne possède une longueur axiale nulle.")
    return element_nodes
end

function wire_element_descriptors(mesh)
    descriptors = Vector{Vector{NamedTuple}}(undef, 7)
    for wire_index in 1:7
        current = NamedTuple[]
        for element in mesh.wire_element_ranges[wire_index]
            element_nodes = ordered_element_nodes(view(mesh.connectivity, element, :), mesh.nodes)
            z_values = Float64.(mesh.nodes[element_nodes, 3])
            push!(current, (; element, nodes = element_nodes, z = z_values,
                            zleft = z_values[1], zright = z_values[2]))
        end
        sort!(current; by = descriptor -> descriptor.zleft)
        descriptors[wire_index] = current
    end
    return descriptors
end

function merged_axial_breakpoints(descriptors, p::Cable7GBMSParameters)
    raw = Float64[0.0, p.cell_length]
    for wire in descriptors
        for element in wire
            push!(raw, element.zleft, element.zright)
        end
    end
    sort!(raw)
    tolerance = max(1.0e-9 * p.cell_length, 100.0 * eps(Float64))
    merged = Float64[]
    for value in raw
        if isempty(merged) || abs(value - merged[end]) > tolerance
            push!(merged, value)
        else
            merged[end] = 0.5 * (merged[end] + value)
        end
    end
    merged[1] = 0.0
    merged[end] = p.cell_length
    return merged
end

function active_element_at_z(wire_descriptors, z::Real, tolerance::Real)
    target = Float64(z)
    for descriptor in wire_descriptors
        descriptor.zleft - tolerance <= target <= descriptor.zright + tolerance &&
            return descriptor
    end
    error("Aucun élément du fil ne contient la position z=$target.")
end

function shape_data_at_z(descriptor, z::Real, element_type::Symbol)
    target = Float64(z)
    zleft = descriptor.zleft
    zright = descriptor.zright
    tolerance = max(1.0e-12 * max(zright - zleft, 1.0e-6),
                    100.0 * eps(Float64))
    zleft - tolerance <= target <= zright + tolerance ||
        error("z=$target est hors de l'élément [$zleft,$zright].")

    low = -1.0
    high = 1.0
    xi = clamp(2.0 * (target - zleft) / (zright - zleft) - 1.0, low, high)

    for iteration in 1:40
        N, dN_dxi, _, _ = shape_functions(element_type, xi)
        zxi = dot(N, descriptor.z)
        residual = zxi - target
        abs(residual) <= tolerance && break

        if residual < 0.0
            low = xi
        else
            high = xi
        end

        dz_dxi = dot(dN_dxi, descriptor.z)
        midpoint = 0.5 * (low + high)
        candidate = abs(dz_dxi) > eps(Float64) ? xi - residual / dz_dxi : midpoint
        xi = low < candidate < high ? candidate : midpoint
        iteration == 40 && error("L'inversion z(xi) n'a pas convergé pour $element_type.")
    end

    N, dN_dxi, _, _ = shape_functions(element_type, xi)
    zxi = dot(N, descriptor.z)
    abs(zxi - target) <= 10.0 * tolerance ||
        error("Résidu d'inversion z(xi) trop grand: $(zxi-target).")
    dz_dxi = dot(dN_dxi, descriptor.z)
    abs(dz_dxi) > eps(Float64) || error("Le jacobien axial de $element_type est nul.")
    return Float64.(N), Float64.(dN_dxi) ./ dz_dxi
end

function section_interpolation_at_z(mesh, descriptors, z::Real,
                                    p::Cable7GBMSParameters)
    nodes_per_element = mesh.nodes_per_element
    local_dofs_per_wire = 6 * nodes_per_element
    local_dof_count = 7 * local_dofs_per_wire
    V = zeros(42, local_dof_count)
    Vz = zeros(42, local_dof_count)
    global_dofs = Vector{Int}(undef, local_dof_count)
    tolerance = max(1.0e-9 * p.cell_length, 100.0 * eps(Float64))

    for wire_index in 1:7
        descriptor = active_element_at_z(descriptors[wire_index], z, tolerance)
        N, dNdz = shape_data_at_z(descriptor, z, p.element_type)
        length(N) == nodes_per_element ||
            error("HomoLib renvoie $(length(N)) fonctions pour $(mesh.nodes_per_element) nœuds.")

        section_rows = 6 * (wire_index - 1) + 1:6 * wire_index
        wire_offset = local_dofs_per_wire * (wire_index - 1)
        for local_node in 1:nodes_per_element
            local_columns = wire_offset + 6 * (local_node - 1) + 1:wire_offset + 6 * local_node
            node = descriptor.nodes[local_node]
            first_dof = 6 * (node - 1) + 1
            global_dofs[local_columns] .= first_dof:first_dof + 5
            for component in 1:6
                V[section_rows[component], local_columns[component]] = N[local_node]
                Vz[section_rows[component], local_columns[component]] = dNdz[local_node]
            end
        end
    end
    return global_dofs, V, Vz
end

function scatter_dense_block!(rows::Vector{Int}, columns::Vector{Int},
                              values::Vector{Float64}, block::AbstractMatrix,
                              global_dofs::AbstractVector{<:Integer})
    size(block) == (length(global_dofs), length(global_dofs)) ||
        error("La taille du bloc local est incorrecte.")
    for j in axes(block, 2)
        for i in axes(block, 1)
            value = Float64(block[i, j])
            value == 0.0 && continue
            push!(rows, Int(global_dofs[i]))
            push!(columns, Int(global_dofs[j]))
            push!(values, value)
        end
    end
    return nothing
end

function assemble_contact_matrix_cartesian(cell, model, p::Cable7GBMSParameters)
    mesh = cell.mesh
    ndof = 6 * size(mesh.nodes, 1)
    rows = Int[]
    columns = Int[]
    values = Float64[]
    descriptors = wire_element_descriptors(mesh)
    breakpoints = merged_axial_breakpoints(descriptors, p)
    points, weights = line_quadrature(p.element_type, contact_quadrature_order(p))

    for interval in 1:length(breakpoints)-1
        zleft = breakpoints[interval]
        zright = breakpoints[interval + 1]
        zright - zleft > 100.0 * eps(Float64) || continue
        jacobian = 0.5 * (zright - zleft)
        midpoint = 0.5 * (zleft + zright)

        for (xi, weight) in zip(points, weights)
            z = midpoint + jacobian * xi
            global_dofs, V, Vz = section_interpolation_at_z(mesh, descriptors, z, p)
            Q, dQ = section_frame_NBT_and_derivative(z, p)
            H0 = transpose(Q) * V
            H1 = transpose(dQ) * V + transpose(Q) * Vz
            G = model.D0 * H0 + model.D1z * H1
            block = weight * jacobian .* (transpose(G) * (model.Cfactor \ G))
            scatter_dense_block!(rows, columns, values, block, global_dofs)
        end
    end

    Kcontact = sparse(rows, columns, values, ndof, ndof)
    Kcontact = 0.5 * (Kcontact + transpose(Kcontact))
    norm(Kcontact) > 0.0 || error("La matrice de contact est nulle.")

    central_nodes = sort!(unique(vec(mesh.connectivity[mesh.central_elements, :])))
    outer_nodes = sort!(unique(vec(mesh.connectivity[mesh.outer_elements, :])))
    central_dofs = vcat([collect(6 * (node - 1) + 1:6 * node) for node in central_nodes]...)
    outer_dofs = vcat([collect(6 * (node - 1) + 1:6 * node) for node in outer_nodes]...)
    coupling_norm = norm(Kcontact[central_dofs, outer_dofs])
    coupling_norm > 0.0 ||
        error("Le contact ne couple pas le fil central aux fils périphériques.")

    return (; Kcontact, norm = norm(Kcontact), coupling_norm,
            axial_breakpoints = breakpoints)
end


# ==============================================================================
# Correction de masse de warping
# ==============================================================================

function section_mass_integrals(radius::Real, kappa::Real, tau::Real,
                                p::Cable7GBMSParameters; radial_order::Integer = 8,
                                angular_order::Integer = 32)
    radial_order >= 2 || error("radial_order doit être supérieur ou égal à 2.")
    angular_order >= 8 || error("angular_order doit être supérieur ou égal à 8.")
    R = Float64(radius)
    Ee0, _, Er0, _ = beam_strain_kinematic_matrices(kappa, tau)
    radial_points, radial_weights = line_quadrature(:Lin2, radial_order)
    M00, M01, M11 = zeros(6, 6), zeros(6, 6), zeros(6, 6)
    for (rp, rw) in zip(radial_points, radial_weights)
        r = R * sqrt(0.5 * (rp + 1.0))
        radial_measure = R^2 * rw / 4.0
        for angular_index in 1:Int(angular_order)
            theta = 2.0 * pi * (angular_index - 0.5) / angular_order
            weight = radial_measure * 2.0 * pi / angular_order
            x1, x2 = r * cos(theta), r * sin(theta)
            alpha = (2.0 * R^2 - 3.0 * (x1^2 + x2^2)) / (7.0 * R^2)
            UT0 = [1.0 0.0 0.0 0.0 0.0 -x2; 0.0 1.0 0.0 0.0 0.0 x1; 0.0 0.0 1.0 x2 -x1 0.0]
            Ve = [0.0 0.0 -p.nu * x1; 0.0 0.0 -p.nu * x2; alpha * x1 alpha * x2 0.0]
            Vr = [-p.nu * x1 * x2 (p.nu / 2.0) * (x1^2 - x2^2) 0.0;
                  (p.nu / 2.0) * (x1^2 - x2^2) p.nu * x1 * x2 0.0; 0.0 0.0 0.0]
            U0 = UT0 + Ve * Ee0 + Vr * Er0
            U1 = hcat(Ve, Vr)
            M00 .+= weight .* (transpose(U0) * U0)
            M01 .+= weight .* (transpose(U0) * U1)
            M11 .+= weight .* (transpose(U1) * U1)
        end
    end
    return p.rho .* M00, p.rho .* M01, p.rho .* M11
end

function standard_section_mass_NBT(radius::Real, p::Cable7GBMSParameters)
    section = circular_section(radius)
    return Matrix(Diagonal([p.rho * section.A, p.rho * section.A, p.rho * section.A,
                            p.rho * section.I2, p.rho * section.I3, p.rho * section.Ip]))
end

function warping_mass_operators(p::Cable7GBMSParameters)
    h = cable7_helix_data(p)
    delta_M0, P, M2 = zeros(42, 42), zeros(42, 42), zeros(42, 42)
    for wire_id in 0:6
        if wire_id == 0
            radius, kappa, tau, derivative_scale, arc_measure = h.R0, 0.0, h.beta_rate, 1.0, 1.0
        else
            radius, kappa, tau = h.Rj, h.kappa, h.tau
            derivative_scale, arc_measure = h.axial_to_arc, 1.0 / h.axial_to_arc
        end
        M00, M01, M11 = section_mass_integrals(radius, kappa, tau, p; radial_order = p.radial_integration_order, angular_order = p.angular_integration_order)
        standard_mass = standard_section_mass_NBT(radius, p)
        rows = 6 * wire_id + 1:6 * wire_id + 6
        delta_M0[rows, rows] .= M00 - arc_measure .* standard_mass
        P[rows, rows] .= derivative_scale .* M01
        M2[rows, rows] .= derivative_scale^2 .* M11
    end
    return (; delta_M0, P, M2)
end

function assemble_warping_mass_correction_cartesian(cell, operators, p::Cable7GBMSParameters)
    mesh = cell.mesh
    ndof = 6 * size(mesh.nodes, 1)
    rows, columns, values = Int[], Int[], Float64[]
    descriptors = wire_element_descriptors(mesh)
    breakpoints = merged_axial_breakpoints(descriptors, p)
    points, weights = line_quadrature(p.element_type, contact_quadrature_order(p))
    for interval in 1:length(breakpoints)-1
        zleft, zright = breakpoints[interval], breakpoints[interval + 1]
        zright - zleft > 100.0 * eps(Float64) || continue
        jacobian = 0.5 * (zright - zleft)
        midpoint = 0.5 * (zleft + zright)
        for (xi, weight) in zip(points, weights)
            z = midpoint + jacobian * xi
            global_dofs, V, Vz = section_interpolation_at_z(mesh, descriptors, z, p)
            Q, dQ = section_frame_NBT_and_derivative(z, p)
            H0 = transpose(Q) * V
            H1 = transpose(dQ) * V + transpose(Q) * Vz
            block = transpose(H0) * operators.delta_M0 * H0 +
                    transpose(H0) * operators.P * H1 +
                    transpose(H1) * transpose(operators.P) * H0 +
                    transpose(H1) * operators.M2 * H1
            scatter_dense_block!(rows, columns, values, weight * jacobian .* block, global_dofs)
        end
    end
    correction = sparse(rows, columns, values, ndof, ndof)
    correction = 0.5 * (correction + transpose(correction))
    symmetry = norm(correction - transpose(correction), Inf) / max(norm(correction, Inf), eps(Float64))
    symmetry <= 1.0e-12 || error("La correction de masse de warping n'est pas symétrique: $symmetry.")
    return (; Mwarping = correction, norm = norm(correction), symmetry_error = symmetry)
end

# ==============================================================================
# Changement de base et cellules WFEM
# ==============================================================================

function node_wire_ids(mesh)
    ids = fill(-1, size(mesh.nodes, 1))
    for wire_index in 1:7
        nodes = unique(vec(mesh.connectivity[mesh.wire_element_ranges[wire_index], :]))
        for node in nodes
            ids[node] in (-1, wire_index - 1) || error("Le nœud $node appartient à plusieurs fils.")
            ids[node] = wire_index - 1
        end
    end
    all(ids .>= 0) || error("Au moins un nœud n'a pas de fil associé.")
    return ids
end

function nodal_screw_to_cartesian_matrix(mesh, p::Cable7GBMSParameters)
    wire_ids = node_wire_ids(mesh)
    ndof = 6 * size(mesh.nodes, 1)
    rows, columns, values = Int[], Int[], Float64[]
    for node in axes(mesh.nodes, 1)
        Q6, _ = generalized_frame_NBT_and_derivative(wire_ids[node], mesh.nodes[node, 3], p)
        offset = 6 * (node - 1)
        for j in 1:6, i in 1:6
            Q6[i, j] == 0.0 && continue
            push!(rows, offset + i); push!(columns, offset + j); push!(values, Q6[i, j])
        end
    end
    return sparse(rows, columns, values, ndof, ndof)
end

function expand_node_dofs(nodes::AbstractVector{<:Integer})
    dofs = Int[]
    for node in nodes
        append!(dofs, 6 * (Int(node) - 1) + 1:6 * Int(node))
    end
    return dofs
end

function cable7_make_wfem_cell(K::AbstractMatrix, M::AbstractMatrix,
                               nL::Integer, nR::Integer, nI::Integer,
                               p::Cable7GBMSParameters;
                               representation::Symbol)
    nL == nR || error("Les interfaces gauche et droite doivent avoir la même taille.")
    size(K) == size(M) || error("K et M doivent avoir la même taille.")
    size(K, 1) == nL + nR + nI ||
        error("La partition est incompatible avec la taille de K.")

    dofL = collect(1:nL)
    dofR = collect(nL + 1:nL + nR)
    dofI = nI == 0 ? Int[] : collect(nL + nR + 1:nL + nR + nI)
    master = vcat(dofL, dofR)
    K_sparse = sparse(K)
    M_sparse = sparse(M)

    if nI == 0
        empty_BI = spzeros(Float64, nL + nR, 0)
        empty_IB = spzeros(Float64, 0, nL + nR)
        empty_II = spzeros(Float64, 0, 0)
        params = (a = p.central_radius, L = p.cell_length,
                  cs = shear_velocity(p), E = p.E, nu = p.nu, rho = p.rho,
                  n_left = nL, n_right = nR, n_internal = 0,
                  representation, total_pretension = p.total_pretension,
                  contact_farfield = p.contact_farfield,
                  element_type = p.element_type,
                  element_order = line_element_order(p.element_type))
        return (; K = K_sparse, M = M_sparse, dofL, dofR, dofI, master,
                KMM = K_sparse, MMM = M_sparse,
                KMI = empty_BI, KIM = empty_IB, KII = empty_II,
                MMI = empty_BI, MIM = empty_IB, MII = empty_II,
                KII_factor = nothing, params)
    end

    KMM = K_sparse[master, master]
    MMM = M_sparse[master, master]
    KMI = K_sparse[master, dofI]
    KIM = K_sparse[dofI, master]
    KII = K_sparse[dofI, dofI]
    MMI = M_sparse[master, dofI]
    MIM = M_sparse[dofI, master]
    MII = M_sparse[dofI, dofI]
    KII_factor = factorize(KII)
    params = (a = p.central_radius, L = p.cell_length,
              cs = shear_velocity(p), E = p.E, nu = p.nu, rho = p.rho,
              n_left = nL, n_right = nR, n_internal = nI,
              representation, total_pretension = p.total_pretension,
              contact_farfield = p.contact_farfield,
              element_type = p.element_type,
              element_order = line_element_order(p.element_type))
    return (; K = K_sparse, M = M_sparse, dofL, dofR, dofI, master,
            KMM, MMM, KMI, KIM, KII, MMI, MIM, MII,
            KII_factor, params)
end

function cable7_build_screw_cell(Kcart, Mcart, Qall, dofL, dofR, dofI,
                                 p::Cable7GBMSParameters)
    Q_dense = Matrix(Qall)
    K_dense = Matrix(Kcart)
    M_dense = Matrix(Mcart)
    Kscrew = transpose(Q_dense) * K_dense * Q_dense
    Mscrew = transpose(Q_dense) * M_dense * Q_dense
    permutation = vcat(dofL, dofR, dofI)
    return cable7_make_wfem_cell(
        Kscrew[permutation, permutation],
        Mscrew[permutation, permutation],
        length(dofL), length(dofR), length(dofI), p;
        representation = :screw,
    )
end

function cable7_transform_boundary_matrix(A::AbstractMatrix, dofL, dofR,
                                          dofI, QL::AbstractMatrix,
                                          QR::AbstractMatrix)
    QL_dense = Matrix(QL)
    QR_dense = Matrix(QR)
    LL = transpose(QL_dense) * Matrix(A[dofL, dofL]) * QL_dense
    LR = transpose(QL_dense) * Matrix(A[dofL, dofR]) * QR_dense
    RL = transpose(QR_dense) * Matrix(A[dofR, dofL]) * QL_dense
    RR = transpose(QR_dense) * Matrix(A[dofR, dofR]) * QR_dense

    if isempty(dofI)
        return [LL LR; RL RR]
    end

    LI = transpose(QL_dense) * Matrix(A[dofL, dofI])
    RI = transpose(QR_dense) * Matrix(A[dofR, dofI])
    IL = Matrix(A[dofI, dofL]) * QL_dense
    IR = Matrix(A[dofI, dofR]) * QR_dense
    II = Matrix(A[dofI, dofI])
    return [LL LR LI; RL RR RI; IL IR II]
end

function cable7_build_cartesian_cell(Kcart, Mcart, Qall, dofL, dofR, dofI,
                                     p::Cable7GBMSParameters)
    QL = Matrix(Qall[dofL, dofL])
    QR = Matrix(Qall[dofR, dofR])
    K = cable7_transform_boundary_matrix(Kcart, dofL, dofR, dofI, QL, QR)
    M = cable7_transform_boundary_matrix(Mcart, dofL, dofR, dofI, QL, QR)
    return cable7_make_wfem_cell(
        K, M, length(dofL), length(dofR), length(dofI), p;
        representation = :cartesian_with_periodic_interfaces,
    )
end

function condensed_dynamic_matrix(cell, omega::Real)
    w2 = Float64(omega)^2
    DMM = Matrix(cell.KMM - w2 * cell.MMM)
    isempty(cell.dofI) && return DMM
    DMI = Matrix(cell.KMI - w2 * cell.MMI)
    DIM = Matrix(cell.KIM - w2 * cell.MIM)
    DII = Matrix(cell.KII - w2 * cell.MII)
    return DMM - DMI * (DII \ DIM)
end

relative_matrix_error(A, B) = norm(A - B, Inf) / max(norm(B, Inf), eps(Float64))

function validate_frame_equivalence(screw_cell, cartesian_cell, p::Cable7GBMSParameters)
    errors = Float64[]
    for Omega in p.basis_validation_Omega
        omega = Omega * shear_velocity(p) / p.central_radius
        error_value = relative_matrix_error(condensed_dynamic_matrix(cartesian_cell, omega),
                                            condensed_dynamic_matrix(screw_cell, omega))
        push!(errors, error_value)
        @printf("  Omega=%7.4f : erreur matrice condensée = %.3e\n", Omega, error_value)
    end
    maximum(errors) <= p.basis_tolerance || error("Équivalence screw/cartésien échouée: $(maximum(errors)).")
    return (; Omega = collect(p.basis_validation_Omega), relative_error = errors, maximum = maximum(errors))
end


# ==============================================================================
# Référence GBMS, suivi des branches et comparaison d'ordre
# ==============================================================================

"""
    build_gbms_reference_cell(p; verbose)

Cellule éléments finis 3D réduite par GBMS, obtenue par l'appel validé
`run_twisted_highomega_probe`. Le balayage interne de la sonde est réduit au
minimum : seule la cellule réduite est utilisée, la dispersion de référence est
recalculée ensuite avec les paramètres de `p`.
"""
function build_gbms_reference_cell(p::Cable7GBMSParameters; verbose::Bool = true)
    verbose && println("[Référence GBMS] maillage 3D et réduction GBMS ...")
    probe = run_twisted_highomega_probe(
        element_type = p.gbms_element_type,
        n_layers = p.gbms_n_layers,
        reduction = :gbms,
        cable_thickness = p.gbms_cell_length,
        Omega_min = p.Omega_min,
        Omega_max = p.Omega_max,
        n_freq = 3,
        nfixed = p.gbms_nfixed,
        nev = p.gbms_nev,
        show_gui = false,
        save_fig = false,
        verbose = verbose,
    )
    return (; cell = probe.reduction.cell,
            full_dof = size(probe.full_cell.K, 1),
            reduced_dof = size(probe.reduction.cell.K, 1),
            setup_time = probe.reduction.setup_time)
end

"""
    compute_gbms_reference(p; verbose)

Référence GBMS calculée directement, sans fichier CSV intermédiaire. Le balayage
utilise exactement le même solveur WFEM et les mêmes paramètres de suivi que le
modèle poutre, ce qui rend la comparaison directement interprétable.
"""
function compute_gbms_reference(p::Cable7GBMSParameters; verbose::Bool = true)
    model = build_gbms_reference_cell(p; verbose)
    verbose && @printf("[Référence GBMS] %d DOF -> %d DOF ; balayage suivi ...\n",
                       model.full_dof, model.reduced_dof)
    tracked = tracked_sweep(model.cell, p; label = "GBMS")
    cloud = tracked_cloud(tracked, p)
    return (; cloud...,
            name = "FE-WFEM-GBMS",
            path = @sprintf("calculé (%s, n_layers=%d, nfixed=%d, nev=%d)",
                            p.gbms_element_type, p.gbms_n_layers,
                            p.gbms_nfixed, p.gbms_nev),
            n_frequency = length(cloud.Omega),
            n_branches = size(cloud.vg, 2),
            full_dof = model.full_dof,
            reduced_dof = model.reduced_dof,
            setup_time = model.setup_time)
end

"""
    tracked_sweep(cell, p; Omega_min, Omega_max, n_freq, label)

Balayage WFEM suivi. Utilisé aussi bien pour la référence GBMS que pour le
modèle poutre, afin que les deux partagent solveur et paramètres de suivi.
"""
function tracked_sweep(cell, p::Cable7GBMSParameters;
                       Omega_min::Real = p.Omega_min,
                       Omega_max::Real = p.Omega_max,
                       n_freq::Integer = p.n_frequency,
                       label::AbstractString = String(p.element_type))
    return compute_dispersion_tracked(
        cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        method = p.wfem_method,
        nev = p.nev,
        max_branches = p.max_branches,
        mac_threshold = p.mac_threshold,
        mac_weight = p.mac_weight,
        vg_weight = p.vg_weight,
        tracking_method = p.tracking_method,
        tracking_vg_method = :energy,
        max_tracking_gap = p.max_tracking_gap,
        max_k_deviation = p.max_k_deviation,
        max_tracking_score = p.max_tracking_score,
        revival_mac = p.revival_mac,
        tol_unit = p.tol_unit,
        attn_max = p.attn_max,
        kL_min = p.kL_min,
        vg_max = p.velocity_max,
        vg_method = :energy,
        partial_solver = :auto,
        tol = p.solver_tolerance,
        restarts = p.solver_restarts,
        adaptive_nev = true,
        progress = p.show_solver_progress,
        progress_label = String(label),
    )
end

# Balayage du modèle poutre sur la grille fréquentielle de la référence.
function solve_tracked_dispersion(cell, p::Cable7GBMSParameters, reference)
    return tracked_sweep(cell, p;
                         Omega_min = first(reference.Omega),
                         Omega_max = last(reference.Omega),
                         n_freq = reference.n_frequency,
                         label = String(p.element_type))
end

function tracked_cloud(result, p::Cable7GBMSParameters)
    Omega = Float64.(result.Omega)
    vp = Float64.(result.vp_mat)
    vg = Float64.(result.vg_mat)
    kR0 = fill(NaN, size(vp))
    for branch in axes(vp, 2)
        for frequency in axes(vp, 1)
            value = vp[frequency, branch]
            if isfinite(value) && value > eps(Float64)
                kr = Omega[frequency] / value
                if isfinite(kr) && 0.0 <= kr <= p.kR0_max
                    kR0[frequency, branch] = kr
                end
            end
            if !(isfinite(vg[frequency, branch]) &&
                 abs(vg[frequency, branch]) <= p.velocity_max)
                vg[frequency, branch] = NaN
            end
        end
    end
    return (; name = "Beam WFEM $(p.element_type)", Omega, kR0, vp, vg,
            branches = result.branches, timings = result.timings)
end

function finite_positive(value)
    return isfinite(value) && value > 0.0
end

function error_statistics(values::AbstractVector{<:Real})
    finite_values = Float64[value for value in values if isfinite(value)]
    isempty(finite_values) &&
        return (; count = 0, mean = NaN, median = NaN, p95 = NaN, maximum = NaN)
    return (; count = length(finite_values), mean = mean(finite_values),
            median = median(finite_values), p95 = quantile(finite_values, 0.95),
            maximum = maximum(finite_values))
end

function branch_pair_metrics(reference, candidate, reference_branch::Int,
                             candidate_branch::Int, p::Cable7GBMSParameters)
    reference_mask = [finite_positive(reference.kR0[i, reference_branch])
                      for i in eachindex(reference.Omega)]
    candidate_mask = [finite_positive(candidate.kR0[i, candidate_branch])
                      for i in eachindex(candidate.Omega)]
    overlap_mask = reference_mask .& candidate_mask
    reference_points = count(reference_mask)
    candidate_points = count(candidate_mask)
    overlap_points = count(overlap_mask)
    minimum_overlap = min(reference_points, max(p.match_minimum_overlap,
                          round(Int, 0.05 * reference_points)))

    if reference_points == 0 || overlap_points < minimum_overlap
        return (; valid = false, cost = Inf, reference_points, candidate_points,
                overlap_points, coverage = 0.0, high_coverage = 0.0,
                k_errors = Float64[], vg_errors = Float64[],
                high_k_errors = Float64[], high_vg_errors = Float64[])
    end

    k_errors = Float64[]
    vg_errors = Float64[]
    high_k_errors = Float64[]
    high_vg_errors = Float64[]
    high_reference_points = 0
    high_overlap_points = 0

    for i in eachindex(reference.Omega)
        if reference_mask[i] && reference.Omega[i] >= p.high_frequency_Omega_min
            high_reference_points += 1
        end
        overlap_mask[i] || continue
        kr_error = abs(candidate.kR0[i, candidate_branch] -
                       reference.kR0[i, reference_branch]) /
                   max(abs(reference.kR0[i, reference_branch]), 0.02)
        push!(k_errors, kr_error)

        if isfinite(reference.vg[i, reference_branch]) &&
           isfinite(candidate.vg[i, candidate_branch])
            vg_error = abs(candidate.vg[i, candidate_branch] -
                           reference.vg[i, reference_branch]) /
                       max(abs(reference.vg[i, reference_branch]), 0.05)
            push!(vg_errors, vg_error)
        end

        if reference.Omega[i] >= p.high_frequency_Omega_min
            high_overlap_points += 1
            push!(high_k_errors, kr_error)
            if isfinite(reference.vg[i, reference_branch]) &&
               isfinite(candidate.vg[i, candidate_branch])
                push!(high_vg_errors,
                      abs(candidate.vg[i, candidate_branch] -
                          reference.vg[i, reference_branch]) /
                      max(abs(reference.vg[i, reference_branch]), 0.05))
            end
        end
    end

    coverage = overlap_points / reference_points
    high_coverage = high_reference_points == 0 ? NaN :
                    high_overlap_points / high_reference_points
    velocity_term = isempty(vg_errors) ? 0.0 : median(vg_errors)
    cost = median(k_errors) + p.match_velocity_weight * velocity_term +
           p.match_missing_weight * (1.0 - coverage)

    return (; valid = true, cost, reference_points, candidate_points,
            overlap_points, coverage, high_coverage, k_errors, vg_errors,
            high_k_errors, high_vg_errors)
end


# ==============================================================================
# Erreur relative suivant l'Appendix G de Kondylidis et al.
# ==============================================================================

function gbms_reference_segments(reference, p::Cable7GBMSParameters)
    omega_1 = Float64[]
    omega_2 = Float64[]
    velocity_1 = Float64[]
    velocity_2 = Float64[]
    kR0_1 = Float64[]
    kR0_2 = Float64[]
    branch_ids = Int[]

    for branch in axes(reference.kR0, 2)
        for frequency in eachindex(reference.Omega)
            omega = reference.Omega[frequency]
            velocity = reference.vg[frequency, branch]
            kR0 = reference.kR0[frequency, branch]
            if !(isfinite(omega) && isfinite(velocity) && isfinite(kR0) &&
                 0.0 <= velocity <= p.velocity_max && 0.0 <= kR0 <= p.kR0_max)
                continue
            end

            push!(omega_1, omega)
            push!(omega_2, omega)
            push!(velocity_1, velocity)
            push!(velocity_2, velocity)
            push!(kR0_1, kR0)
            push!(kR0_2, kR0)
            push!(branch_ids, branch)

            frequency == lastindex(reference.Omega) && continue
            next_omega = reference.Omega[frequency + 1]
            next_velocity = reference.vg[frequency + 1, branch]
            next_kR0 = reference.kR0[frequency + 1, branch]
            if !(isfinite(next_omega) && isfinite(next_velocity) &&
                 isfinite(next_kR0) && 0.0 <= next_velocity <= p.velocity_max &&
                 0.0 <= next_kR0 <= p.kR0_max)
                continue
            end
            abs(next_kR0 - kR0) <= p.gbms_kR0_jump_max || continue
            abs(next_velocity - velocity) <= p.gbms_velocity_jump_max || continue

            push!(omega_1, omega)
            push!(omega_2, next_omega)
            push!(velocity_1, velocity)
            push!(velocity_2, next_velocity)
            push!(kR0_1, kR0)
            push!(kR0_2, next_kR0)
            push!(branch_ids, branch)
        end
    end

    isempty(omega_1) && error("La référence GBMS ne contient aucun segment continu exploitable.")
    return (; omega_1, omega_2, velocity_1, velocity_2,
            kR0_1, kR0_2, branch_ids)
end

function candidate_appendix_g_points(candidate, p::Cable7GBMSParameters)
    rows = NamedTuple[]
    for branch in axes(candidate.kR0, 2)
        for frequency in eachindex(candidate.Omega)
            omega = candidate.Omega[frequency]
            velocity = candidate.vg[frequency, branch]
            kR0 = candidate.kR0[frequency, branch]
            if isfinite(omega) && isfinite(velocity) && isfinite(kR0) &&
               0.0 <= velocity <= p.velocity_max && 0.0 <= kR0 <= p.kR0_max
                push!(rows, (; frequency_index = frequency,
                              candidate_branch = branch,
                              Omega = omega, velocity, kR0))
            end
        end
    end
    isempty(rows) && error("Le modèle $(p.element_type) ne contient aucun point utilisable pour l'Appendix G.")
    return rows
end

function appendix_g_subset_summary(rows, predicate,
                                   error_limit::Real)
    selected = [row for row in rows if predicate(row)]
    values = [row.error for row in selected if isfinite(row.error)]
    statistics = error_statistics(values)
    below_limit = isempty(values) ? NaN :
                  count(value -> value <= error_limit, values) / length(values)
    return (; count = length(values), median = statistics.median,
            p95 = statistics.p95, maximum = statistics.maximum,
            below_limit)
end

function appendix_g_error(candidate, reference, p::Cable7GBMSParameters)
    points = candidate_appendix_g_points(candidate, p)
    segments = gbms_reference_segments(reference, p)
    rows = NamedTuple[]

    for point in points
        omega_i = point.Omega
        velocity_i = point.velocity
        kR0_i = point.kR0
        omega_scale = max(abs(omega_i), p.appendix_g_omega_floor)
        velocity_scale = max(abs(velocity_i), p.appendix_g_velocity_floor)
        wavenumber_scale = max(abs(kR0_i), p.appendix_g_wavenumber_floor)

        best_score = Inf
        best = nothing

        for segment in eachindex(segments.omega_1)
            a_omega = (segments.omega_1[segment] - omega_i) / omega_scale
            a_velocity = (segments.velocity_1[segment] - velocity_i) /
                         velocity_scale
            a_kR0 = p.appendix_g_wavenumber_weight *
                    (segments.kR0_1[segment] - kR0_i) / wavenumber_scale

            b_omega = (segments.omega_2[segment] -
                       segments.omega_1[segment]) / omega_scale
            b_velocity = (segments.velocity_2[segment] -
                          segments.velocity_1[segment]) / velocity_scale
            b_kR0 = p.appendix_g_wavenumber_weight *
                    (segments.kR0_2[segment] -
                     segments.kR0_1[segment]) / wavenumber_scale

            denominator = b_omega^2 + b_velocity^2 + b_kR0^2
            interpolation = 0.0
            if denominator > eps(Float64)
                interpolation = clamp(
                    -(a_omega * b_omega + a_velocity * b_velocity +
                      a_kR0 * b_kR0) / denominator,
                    0.0,
                    1.0,
                )
            end

            omega_j = segments.omega_1[segment] +
                      interpolation *
                      (segments.omega_2[segment] -
                       segments.omega_1[segment])
            velocity_j = segments.velocity_1[segment] +
                         interpolation *
                         (segments.velocity_2[segment] -
                          segments.velocity_1[segment])
            kR0_j = segments.kR0_1[segment] +
                    interpolation *
                    (segments.kR0_2[segment] -
                     segments.kR0_1[segment])

            omega_error = abs(omega_i - omega_j) /
                          max(abs(omega_j), p.appendix_g_omega_floor)
            velocity_error = abs(velocity_i - velocity_j) /
                             max(abs(velocity_j), p.appendix_g_velocity_floor)
            wavenumber_error = abs(kR0_i - kR0_j) /
                               max(abs(kR0_j), p.appendix_g_wavenumber_floor)
            score = omega_error^2 + velocity_error^2 +
                    (p.appendix_g_wavenumber_weight * wavenumber_error)^2

            if score < best_score
                best_score = score
                best = (; reference_branch = segments.branch_ids[segment],
                        Omega_j = omega_j, velocity_j, kR0_j,
                        omega_error, velocity_error,
                        error = max(omega_error, velocity_error))
            end
        end

        best === nothing && error("Aucun point GBMS correspondant n'a été trouvé.")
        push!(rows, merge(point, best))
    end

    overall = appendix_g_subset_summary(
        rows,
        row -> true,
        p.appendix_g_error_limit,
    )
    low_frequency = appendix_g_subset_summary(
        rows,
        row -> row.Omega < p.high_frequency_Omega_min,
        p.appendix_g_error_limit,
    )
    high_frequency = appendix_g_subset_summary(
        rows,
        row -> row.Omega >= p.high_frequency_Omega_min,
        p.appendix_g_error_limit,
    )
    return (; rows, overall, low_frequency, high_frequency)
end

function save_appendix_g_errors(result, path::AbstractString)
    mkpath(dirname(abspath(String(path))))
    open(path, "w") do io
        println(io, "frequency_index,candidate_branch,Omega_i,velocity_i,kR0_i,reference_branch,Omega_j,velocity_j,kR0_j,error_omega,error_velocity,error")
        for row in result.rows
            @printf(io, "%d,%d,%.17g,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                    row.frequency_index, row.candidate_branch,
                    row.Omega, row.velocity, row.kR0,
                    row.reference_branch, row.Omega_j,
                    row.velocity_j, row.kR0_j,
                    row.omega_error, row.velocity_error, row.error)
        end
    end
    return path
end

function plot_appendix_g_error(result, p::Cable7GBMSParameters,
                               output_path::AbstractString)
    omega = [row.Omega for row in result.rows]
    velocity = [row.velocity for row in result.rows]
    error_percent = [100.0 * row.error for row in result.rows]

    figure = Figure(size = (820, 610), fontsize = 13)
    axis = Axis(
        figure[1, 1];
        xlabel = L"\Omega=\omega R_0/c_s",
        ylabel = L"v_e/c_s",
        title = "Erreur relative Appendix G — $(p.element_type)",
    )
    plot = scatter!(
        axis,
        omega,
        velocity;
        color = error_percent,
        colormap = :turbo,
        colorrange = (0.0, p.appendix_g_color_max_percent),
        markersize = 4.0,
    )
    Colorbar(
        figure[1, 2],
        plot;
        label = "err (%)",
    )
    xlims!(axis, 0.0, maximum(omega))
    ylims!(axis, 0.0, p.velocity_max)
    mkpath(dirname(abspath(String(output_path))))
    save(output_path, figure)
    return figure
end

function hungarian_assignment(cost::AbstractMatrix{<:Real})
    n_rows, n_columns = size(cost)
    n_rows <= n_columns ||
        error("hungarian_assignment exige un nombre de lignes inférieur ou égal au nombre de colonnes.")

    u = zeros(Float64, n_rows + 1)
    v = zeros(Float64, n_columns + 1)
    p = zeros(Int, n_columns + 1)
    way = zeros(Int, n_columns + 1)

    for row in 1:n_rows
        p[1] = row
        column0 = 1
        min_value = fill(Inf, n_columns + 1)
        used = falses(n_columns + 1)

        while true
            used[column0] = true
            row0 = p[column0]
            delta = Inf
            column1 = 0

            for column in 2:n_columns+1
                used[column] && continue
                current = Float64(cost[row0, column - 1]) -
                          u[row0 + 1] - v[column]
                if current < min_value[column]
                    min_value[column] = current
                    way[column] = column0
                end
                if min_value[column] < delta
                    delta = min_value[column]
                    column1 = column
                end
            end

            isfinite(delta) || error("La matrice de coût ne permet aucune affectation finie.")
            for column in 1:n_columns+1
                if used[column]
                    u[p[column] + 1] += delta
                    v[column] -= delta
                else
                    min_value[column] -= delta
                end
            end

            column0 = column1
            p[column0] == 0 && break
        end

        while true
            column1 = way[column0]
            p[column0] = p[column1]
            column0 = column1
            column0 == 1 && break
        end
    end

    assignment = zeros(Int, n_rows)
    for column in 2:n_columns+1
        p[column] == 0 && continue
        assignment[p[column]] = column - 1
    end
    return assignment
end

function match_branches(reference, candidate, p::Cable7GBMSParameters)
    n_reference = size(reference.kR0, 2)
    n_candidate = size(candidate.kR0, 2)
    dimension = max(n_reference, n_candidate)
    unmatched_cost = p.match_acceptance_cost
    forbidden_cost = 1.0e6
    cost = fill(unmatched_cost, dimension, dimension)
    metrics = Dict{Tuple{Int,Int},Any}()

    for reference_branch in 1:n_reference
        for candidate_branch in 1:n_candidate
            pair = branch_pair_metrics(reference, candidate, reference_branch,
                                       candidate_branch, p)
            metrics[(reference_branch, candidate_branch)] = pair
            cost[reference_branch, candidate_branch] =
                pair.valid ? min(pair.cost, forbidden_cost) : forbidden_cost
        end
    end

    assignment = hungarian_assignment(cost)
    matches = Dict{Int,Int}()
    for reference_branch in 1:n_reference
        candidate_branch = assignment[reference_branch]
        candidate_branch <= n_candidate || continue
        pair = metrics[(reference_branch, candidate_branch)]
        pair.valid || continue
        pair.cost <= p.match_acceptance_cost || continue
        matches[reference_branch] = candidate_branch
    end
    return (; matches, metrics, assignment, cost)
end

function branch_and_global_summary(reference, candidate, matching,
                                   p::Cable7GBMSParameters)
    rows = NamedTuple[]
    all_k_errors = Float64[]
    all_vg_errors = Float64[]
    all_high_k_errors = Float64[]
    all_high_vg_errors = Float64[]
    total_reference_points = 0
    total_overlap_points = 0
    total_high_reference_points = 0
    total_high_overlap_points = 0
    reference_branches_with_data = 0

    for reference_branch in axes(reference.kR0, 2)
        reference_points = count(value -> finite_positive(value),
                                 view(reference.kR0, :, reference_branch))
        reference_points == 0 && continue
        reference_branches_with_data += 1
        total_reference_points += reference_points
        high_reference_points = count(i ->
            finite_positive(reference.kR0[i, reference_branch]) &&
            reference.Omega[i] >= p.high_frequency_Omega_min,
            eachindex(reference.Omega))
        total_high_reference_points += high_reference_points

        if !haskey(matching.matches, reference_branch)
            push!(rows, (; reference_branch, candidate_branch = 0, matched = false,
                          reference_points, candidate_points = 0, overlap_points = 0,
                          coverage = 0.0, high_coverage = high_reference_points == 0 ? NaN : 0.0,
                          k_median = NaN, k_p95 = NaN, k_maximum = NaN,
                          high_k_median = NaN, high_k_p95 = NaN, high_k_maximum = NaN,
                          vg_median = NaN, vg_p95 = NaN, vg_maximum = NaN,
                          match_cost = NaN))
            continue
        end

        candidate_branch = matching.matches[reference_branch]
        pair = matching.metrics[(reference_branch, candidate_branch)]
        total_overlap_points += pair.overlap_points
        high_overlap = count(i ->
            finite_positive(reference.kR0[i, reference_branch]) &&
            finite_positive(candidate.kR0[i, candidate_branch]) &&
            reference.Omega[i] >= p.high_frequency_Omega_min,
            eachindex(reference.Omega))
        total_high_overlap_points += high_overlap

        append!(all_k_errors, pair.k_errors)
        append!(all_vg_errors, pair.vg_errors)
        append!(all_high_k_errors, pair.high_k_errors)
        append!(all_high_vg_errors, pair.high_vg_errors)

        k_stats = error_statistics(pair.k_errors)
        high_k_stats = error_statistics(pair.high_k_errors)
        vg_stats = error_statistics(pair.vg_errors)
        push!(rows, (; reference_branch, candidate_branch, matched = true,
                      reference_points = pair.reference_points,
                      candidate_points = pair.candidate_points,
                      overlap_points = pair.overlap_points,
                      coverage = pair.coverage, high_coverage = pair.high_coverage,
                      k_median = k_stats.median, k_p95 = k_stats.p95,
                      k_maximum = k_stats.maximum,
                      high_k_median = high_k_stats.median,
                      high_k_p95 = high_k_stats.p95,
                      high_k_maximum = high_k_stats.maximum,
                      vg_median = vg_stats.median, vg_p95 = vg_stats.p95,
                      vg_maximum = vg_stats.maximum, match_cost = pair.cost))
    end

    matched_branches = count(row -> row.matched, rows)
    complete_branches = count(row -> row.matched &&
                              row.coverage >= p.complete_branch_coverage, rows)
    high_complete_branches = count(row -> row.matched &&
                                   isfinite(row.high_coverage) &&
                                   row.high_coverage >= p.complete_branch_coverage, rows)
    k_stats = error_statistics(all_k_errors)
    vg_stats = error_statistics(all_vg_errors)
    high_k_stats = error_statistics(all_high_k_errors)
    high_vg_stats = error_statistics(all_high_vg_errors)
    point_coverage = total_reference_points == 0 ? NaN :
                     total_overlap_points / total_reference_points
    high_point_coverage = total_high_reference_points == 0 ? NaN :
                          total_high_overlap_points / total_high_reference_points

    global_summary = (; reference_branches = reference_branches_with_data,
                      matched_branches, missing_branches =
                          reference_branches_with_data - matched_branches,
                      complete_branches, high_complete_branches,
                      point_coverage, high_point_coverage,
                      k = k_stats, vg = vg_stats,
                      high_k = high_k_stats, high_vg = high_vg_stats)
    return (; rows, global_summary)
end

function frequency_mode_coverage(reference, candidate, p::Cable7GBMSParameters)
    rows = NamedTuple[]
    differences = Float64[]
    high_differences = Float64[]
    for frequency in eachindex(reference.Omega)
        reference_modes = count(value -> finite_positive(value),
                                view(reference.kR0, frequency, :))
        candidate_modes = count(value -> finite_positive(value),
                                view(candidate.kR0, frequency, :))
        missing_modes = max(reference_modes - candidate_modes, 0)
        extra_modes = max(candidate_modes - reference_modes, 0)
        difference = candidate_modes - reference_modes
        push!(differences, abs(difference))
        reference.Omega[frequency] >= p.high_frequency_Omega_min &&
            push!(high_differences, abs(difference))
        push!(rows, (; frequency_index = frequency,
                      Omega = reference.Omega[frequency],
                      reference_modes, candidate_modes,
                      missing_modes, extra_modes, difference))
    end

    return (; rows, mean_absolute_difference = mean(differences),
            maximum_absolute_difference = maximum(differences),
            high_mean_absolute_difference =
                isempty(high_differences) ? NaN : mean(high_differences),
            high_maximum_absolute_difference =
                isempty(high_differences) ? NaN : maximum(high_differences))
end

function save_tracked_csv(candidate, path::AbstractString)
    mkpath(dirname(abspath(String(path))))
    open(path, "w") do io
        println(io, "frequency_index,branch,Omega,kR0,phase_velocity_over_cs,energy_velocity_over_cs")
        for frequency in eachindex(candidate.Omega)
            for branch in axes(candidate.kR0, 2)
                finite_positive(candidate.kR0[frequency, branch]) || continue
                @printf(io, "%d,%d,%.17g,%.17g,%.17g,%.17g\n",
                        frequency, branch, candidate.Omega[frequency],
                        candidate.kR0[frequency, branch],
                        candidate.vp[frequency, branch],
                        candidate.vg[frequency, branch])
            end
        end
    end
    return path
end

function save_branch_summary(rows, path::AbstractString)
    mkpath(dirname(abspath(String(path))))
    open(path, "w") do io
        println(io, "reference_branch,candidate_branch,matched,reference_points,candidate_points,overlap_points,coverage,high_coverage,k_median,k_p95,k_maximum,high_k_median,high_k_p95,high_k_maximum,vg_median,vg_p95,vg_maximum,match_cost")
        for row in rows
            @printf(io, "%d,%d,%s,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                    row.reference_branch, row.candidate_branch, string(row.matched),
                    row.reference_points, row.candidate_points, row.overlap_points,
                    row.coverage, row.high_coverage, row.k_median, row.k_p95,
                    row.k_maximum, row.high_k_median, row.high_k_p95,
                    row.high_k_maximum, row.vg_median, row.vg_p95,
                    row.vg_maximum, row.match_cost)
        end
    end
    return path
end

function save_frequency_coverage(rows, path::AbstractString)
    mkpath(dirname(abspath(String(path))))
    open(path, "w") do io
        println(io, "frequency_index,Omega,reference_modes,candidate_modes,missing_modes,extra_modes,difference")
        for row in rows
            @printf(io, "%d,%.17g,%d,%d,%d,%d,%d\n",
                    row.frequency_index, row.Omega, row.reference_modes,
                    row.candidate_modes, row.missing_modes,
                    row.extra_modes, row.difference)
        end
    end
    return path
end

function plot_order_comparison(reference, candidate, matching,
                               p::Cable7GBMSParameters,
                               output_path::AbstractString)
    figure = Figure(size = (1320, 580), fontsize = 13)
    dispersion_axis = Axis(
        figure[1, 1];
        xlabel = L"kR_0",
        ylabel = L"\Omega=\omega R_0/c_s",
        title = "$(p.element_type) — dispersion contre GBMS",
    )
    velocity_axis = Axis(
        figure[1, 2];
        xlabel = L"\Omega=\omega R_0/c_s",
        ylabel = L"v_e/c_s",
        title = "$(p.element_type) — vitesse d'énergie",
    )

    gbms_color = (:gray35, 0.65)
    model_color = :dodgerblue3
    gbms_dispersion_label_used = false
    gbms_velocity_label_used = false
    model_dispersion_label_used = false
    model_velocity_label_used = false

    # Référence GBMS en nuage de points. Relier les points d'une même branche
    # suivie suppose un suivi fiable ; ce n'est pas tenable près des veerings et
    # des cut-offs, où la vitesse d'énergie varie presque verticalement et où
    # aucun seuil de saut ne convient. Le nuage montre la référence telle quelle.
    reference_kR0 = Float64[]
    reference_dispersion_Omega = Float64[]
    reference_velocity_Omega = Float64[]
    reference_velocity = Float64[]
    for branch in axes(reference.kR0, 2), i in eachindex(reference.Omega)
        Omega = reference.Omega[i]
        isfinite(Omega) || continue
        if finite_positive(reference.kR0[i, branch])
            push!(reference_kR0, reference.kR0[i, branch])
            push!(reference_dispersion_Omega, Omega)
        end
        if isfinite(reference.vg[i, branch])
            push!(reference_velocity_Omega, Omega)
            push!(reference_velocity, reference.vg[i, branch])
        end
    end
    if !isempty(reference_kR0)
        scatter!(dispersion_axis, reference_kR0, reference_dispersion_Omega;
                 color = gbms_color, markersize = 4.5, label = "GBMS")
        gbms_dispersion_label_used = true
    end
    if !isempty(reference_velocity_Omega)
        scatter!(velocity_axis, reference_velocity_Omega, reference_velocity;
                 color = gbms_color, markersize = 4.5, label = "GBMS")
        gbms_velocity_label_used = true
    end

    for reference_branch in axes(reference.kR0, 2)
        haskey(matching.matches, reference_branch) || continue
        candidate_branch = matching.matches[reference_branch]

        dispersion_mask = [
            finite_positive(candidate.kR0[i, candidate_branch]) &&
            isfinite(candidate.Omega[i])
            for i in eachindex(candidate.Omega)
        ]

        if any(dispersion_mask)
            if model_dispersion_label_used
                scatter!(
                    dispersion_axis,
                    candidate.kR0[dispersion_mask, candidate_branch],
                    candidate.Omega[dispersion_mask];
                    color = model_color,
                    markersize = 3.5,
                )
            else
                scatter!(
                    dispersion_axis,
                    candidate.kR0[dispersion_mask, candidate_branch],
                    candidate.Omega[dispersion_mask];
                    color = model_color,
                    markersize = 3.5,
                    label = String(p.element_type),
                )
                model_dispersion_label_used = true
            end
        end

        velocity_mask = [
            isfinite(candidate.Omega[i]) &&
            isfinite(candidate.vg[i, candidate_branch])
            for i in eachindex(candidate.Omega)
        ]

        if any(velocity_mask)
            if model_velocity_label_used
                scatter!(
                    velocity_axis,
                    candidate.Omega[velocity_mask],
                    candidate.vg[velocity_mask, candidate_branch];
                    color = model_color,
                    markersize = 3.5,
                )
            else
                scatter!(
                    velocity_axis,
                    candidate.Omega[velocity_mask],
                    candidate.vg[velocity_mask, candidate_branch];
                    color = model_color,
                    markersize = 3.5,
                    label = String(p.element_type),
                )
                model_velocity_label_used = true
            end
        end
    end

    xlims!(dispersion_axis, 0.0, p.kR0_max)
    ylims!(dispersion_axis, first(reference.Omega), last(reference.Omega))
    xlims!(velocity_axis, first(reference.Omega), last(reference.Omega))
    ylims!(velocity_axis, -p.velocity_max, p.velocity_max)

    if gbms_dispersion_label_used || model_dispersion_label_used
        axislegend(dispersion_axis; position = :rb)
    end
    if gbms_velocity_label_used || model_velocity_label_used
        axislegend(velocity_axis; position = :rb)
    end

    mkpath(dirname(abspath(String(output_path))))
    save(output_path, figure)
    return figure
end

function build_cable7_model(p::Cable7GBMSParameters; write_mesh::Bool = false,
                            show_gui::Bool = false,
                            mesh_output_path::AbstractString =
                                joinpath(@__DIR__, "results", "cable7.msh"))
    validate_parameters(p)
    cell = build_7_cable_lattice(parameters = make_mesh_parameters(p),
                                 output_path = mesh_output_path,
                                 write_mesh = write_mesh, show_gui = show_gui,
                                 run_validation = true, terminal = 1)
    validate_mesh(cell, p)

    prestress = prestress_state(p)
    beam = assemble_beam_matrices_cartesian(cell, p)
    contact = contact_model(p, prestress)
    contact_assembly = assemble_contact_matrix_cartesian(cell, contact, p)
    warping = warping_mass_operators(p)
    warping_assembly = assemble_warping_mass_correction_cartesian(cell, warping, p)
    Kcart = beam.Kbeam + contact_assembly.Kcontact
    Mcart = beam.Mbeam + warping_assembly.Mwarping

    Qall = nodal_screw_to_cartesian_matrix(cell.mesh, p)
    dofL = expand_node_dofs(cell.mesh.back_nodes)
    dofR = expand_node_dofs(cell.mesh.front_nodes)
    boundary = Set(vcat(dofL, dofR))
    dofI = [dof for dof in 1:size(Kcart, 1) if !(dof in boundary)]
    length(dofL) == 42 || error("L'interface gauche doit contenir 42 DDL.")
    length(dofR) == 42 || error("L'interface droite doit contenir 42 DDL.")

    screw_cell = cable7_build_screw_cell(Kcart, Mcart, Qall, dofL, dofR, dofI, p)
    cartesian_cell = cable7_build_cartesian_cell(Kcart, Mcart, Qall, dofL, dofR, dofI, p)

    println("\n[Équivalence screw/cartésien — $(p.element_type)]")
    frame_validation = validate_frame_equivalence(screw_cell, cartesian_cell, p)

    @printf("\n[Assemblage %s]\n", String(p.element_type))
    @printf("  ordre polynomial          = %d\n", line_element_order(p.element_type))
    @printf("  quadrature poutre/contact = %d / %d\n",
            beam_quadrature_order(p), contact_quadrature_order(p))
    @printf("  éléments par fil          = %d\n", p.n_elements_per_wire)
    @printf("  nœuds / DDL               = %d / %d\n",
            size(cell.mesh.nodes, 1), size(Kcart, 1))
    @printf("  DDL L / R / I             = %d / %d / %d\n",
            length(dofL), length(dofR), length(dofI))
    @printf("  tension totale            = %.6f kN\n", prestress.total_tension / 1.0e3)
    @printf("  déformation axiale        = %.6f %%\n", 100.0 * prestress.axial_strain)
    @printf("  charge linéique contact   = %.6f kN/m\n",
            prestress.contact_line_load / 1.0e3)
    @printf("  demi-largeur de contact   = %.9e m\n", prestress.contact_half_width)
    @printf("  ||Kcontact|| / ||K||      = %.6e\n",
            norm(contact_assembly.Kcontact) / max(norm(Kcart), eps(Float64)))
    @printf("  ||Mwarping|| / ||M||      = %.6e\n",
            norm(warping_assembly.Mwarping) / max(norm(Mcart), eps(Float64)))

    return (; parameters = p, prestress, cable_cell = cell, beam, contact,
            contact_assembly, warping, warping_assembly, Kcart, Mcart, Qall,
            screw_cell, cartesian_cell, frame_validation)
end

function run_one_order(p::Cable7GBMSParameters, reference;
                       write_mesh::Bool = false, show_gui::Bool = false,
                       output_directory::AbstractString)
    model = build_cable7_model(
        p;
        write_mesh,
        show_gui,
        mesh_output_path = joinpath(
            output_directory,
            "cable7_$(lowercase(String(p.element_type))).msh",
        ),
    )

    tracked = solve_tracked_dispersion(model.cartesian_cell, p, reference)
    candidate = tracked_cloud(tracked, p)
    length(candidate.Omega) == length(reference.Omega) ||
        error("Les grilles fréquentielles calculée et GBMS n'ont pas la même taille.")
    maximum(abs.(candidate.Omega .- reference.Omega)) <= 1.0e-12 ||
        error("La grille calculée ne coïncide pas avec la grille GBMS.")

    matching = match_branches(reference, candidate, p)
    matching_summary = branch_and_global_summary(reference, candidate, matching, p)
    frequency_coverage = frequency_mode_coverage(reference, candidate, p)
    appendix_g = appendix_g_error(candidate, reference, p)

    mkpath(output_directory)
    prefix = "cable7_$(lowercase(String(p.element_type)))"
    save_tracked_csv(candidate, joinpath(output_directory, "$(prefix)_tracked.csv"))
    save_branch_summary(
        matching_summary.rows,
        joinpath(output_directory, "$(prefix)_branch_matching_diagnostics.csv"),
    )
    save_frequency_coverage(
        frequency_coverage.rows,
        joinpath(output_directory, "$(prefix)_mode_counts.csv"),
    )
    save_appendix_g_errors(
        appendix_g,
        joinpath(output_directory, "$(prefix)_appendix_g_errors.csv"),
    )

    comparison_figure = plot_order_comparison(
        reference,
        candidate,
        matching,
        p,
        joinpath(output_directory, "$(prefix)_vs_gbms.png"),
    )
    appendix_g_figure = plot_appendix_g_error(
        appendix_g,
        p,
        joinpath(output_directory, "$(prefix)_appendix_g_error.png"),
    )

    branch_result = matching_summary.global_summary
    overall = appendix_g.overall
    low = appendix_g.low_frequency
    high = appendix_g.high_frequency

    @printf("\n[Comparaison GBMS — %s]\n", String(p.element_type))
    @printf("  branches GBMS / appariées = %d / %d\n",
            branch_result.reference_branches, branch_result.matched_branches)
    @printf("  couverture des points     = %.3f %%\n",
            100.0 * branch_result.point_coverage)
    @printf("  erreur Appendix G         = max(err_v, err_Omega)\n")
    @printf("  tous points médiane/p95/max = %.3f / %.3f / %.3f %%\n",
            100.0 * overall.median, 100.0 * overall.p95,
            100.0 * overall.maximum)
    @printf("  Omega < %.2f p95/max       = %.3f / %.3f %%\n",
            p.high_frequency_Omega_min,
            100.0 * low.p95, 100.0 * low.maximum)
    @printf("  Omega < %.2f sous %.1f %%   = %.3f %% des points\n",
            p.high_frequency_Omega_min,
            100.0 * p.appendix_g_error_limit,
            100.0 * low.below_limit)
    @printf("  Omega >= %.2f p95/max      = %.3f / %.3f %%\n",
            p.high_frequency_Omega_min,
            100.0 * high.p95, 100.0 * high.maximum)
    @printf("  écart moyen nombre modes  = %.3f\n",
            frequency_coverage.mean_absolute_difference)

    return (; model, tracked, candidate, matching,
            matching_summary, frequency_coverage, appendix_g,
            comparison_figure, appendix_g_figure)
end

function save_order_summary(results, path::AbstractString)
    mkpath(dirname(abspath(String(path))))
    open(path, "w") do io
        println(io, "element_type,polynomial_order,nodes,dofs,internal_dofs,frame_error,appendix_g_points,appendix_g_median,appendix_g_p95,appendix_g_maximum,low_frequency_points,low_frequency_below_5_percent,low_frequency_median,low_frequency_p95,low_frequency_maximum,high_frequency_points,high_frequency_below_5_percent,high_frequency_median,high_frequency_p95,high_frequency_maximum,reference_branches,matched_branches,complete_branches,point_coverage,mode_count_mae,high_mode_count_mae,solve_time_s")
        for element_type in sort!(collect(keys(results)); by = line_element_order)
            result = results[element_type]
            model = result.model
            overall = result.appendix_g.overall
            low = result.appendix_g.low_frequency
            high = result.appendix_g.high_frequency
            branches = result.matching_summary.global_summary
            coverage = result.frequency_coverage
            @printf(io, "%s,%d,%d,%d,%d,%.17g,%d,%.17g,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%d,%d,%d,%.17g,%.17g,%.17g,%.17g\n",
                    String(element_type), line_element_order(element_type),
                    size(model.cable_cell.mesh.nodes, 1), size(model.Kcart, 1),
                    length(model.cartesian_cell.dofI),
                    model.frame_validation.maximum,
                    overall.count, overall.median, overall.p95,
                    overall.maximum,
                    low.count, 100.0 * low.below_limit,
                    low.median, low.p95, low.maximum,
                    high.count, 100.0 * high.below_limit,
                    high.median, high.p95, high.maximum,
                    branches.reference_branches,
                    branches.matched_branches,
                    branches.complete_branches,
                    branches.point_coverage,
                    coverage.mean_absolute_difference,
                    coverage.high_mean_absolute_difference,
                    result.tracked.timings.total)
        end
    end
    return path
end

function plot_order_evolution(results, element_types,
                              output_path::AbstractString)
    orders = [line_element_order(element_type) for element_type in element_types]
    labels = String.(element_types)
    overall_median = [100.0 * results[element_type].appendix_g.overall.median
                      for element_type in element_types]
    overall_p95 = [100.0 * results[element_type].appendix_g.overall.p95
                   for element_type in element_types]
    low_p95 = [100.0 * results[element_type].appendix_g.low_frequency.p95
               for element_type in element_types]
    overall_below = [100.0 * results[element_type].appendix_g.overall.below_limit
                     for element_type in element_types]
    low_below = [100.0 * results[element_type].appendix_g.low_frequency.below_limit
                 for element_type in element_types]
    threshold = results[first(element_types)].model.parameters.high_frequency_Omega_min
    error_limit = 100.0 *
                  results[first(element_types)].model.parameters.appendix_g_error_limit

    figure = Figure(size = (1240, 520), fontsize = 13)
    error_axis = Axis(
        figure[1, 1];
        xlabel = "Type d'élément",
        ylabel = "Erreur Appendix G (%)",
        title = "Erreur relative contre GBMS",
        xticks = (orders, labels),
    )
    agreement_axis = Axis(
        figure[1, 2];
        xlabel = "Type d'élément",
        ylabel = "Points sous $(error_limit) % (%)",
        title = "Part des points en bon accord",
        xticks = (orders, labels),
    )

    scatterlines!(
        error_axis,
        orders,
        overall_median;
        marker = :circle,
        label = "médiane, tout le domaine",
    )
    scatterlines!(
        error_axis,
        orders,
        overall_p95;
        marker = :rect,
        label = "p95, tout le domaine",
    )
    scatterlines!(
        error_axis,
        orders,
        low_p95;
        marker = :diamond,
        label = "p95, Omega < $(threshold)",
    )
    axislegend(error_axis; position = :rt)

    scatterlines!(
        agreement_axis,
        orders,
        overall_below;
        marker = :circle,
        label = "tout le domaine",
    )
    scatterlines!(
        agreement_axis,
        orders,
        low_below;
        marker = :rect,
        label = "Omega < $(threshold)",
    )
    ylims!(agreement_axis, 0.0, 105.0)
    axislegend(agreement_axis; position = :rb)

    mkpath(dirname(abspath(String(output_path))))
    save(output_path, figure)
    return figure
end

function plot_mode_count_evolution(reference, results, element_types,
                                   output_path::AbstractString)
    figure = Figure(size = (1100, 560), fontsize = 13)
    axis = Axis(
        figure[1, 1];
        xlabel = L"\Omega=\omega R_0/c_s",
        ylabel = L"\Delta N=N_{\mathrm{LinX}}-N_{\mathrm{GBMS}}",
        title = "Écart du nombre de modes propagatifs détectés",
    )

    zeros_reference = zeros(length(reference.Omega))
    lines!(
        axis,
        reference.Omega,
        zeros_reference;
        color = :black,
        linewidth = 1.8,
        label = "accord exact",
    )

    line_styles = (:solid, :dash, :dot, :dashdot)
    for (index, element_type) in enumerate(element_types)
        rows = results[element_type].frequency_coverage.rows
        difference = [row.difference for row in rows]
        lines!(
            axis,
            reference.Omega,
            difference;
            color = :dodgerblue3,
            linestyle = line_styles[mod1(index, length(line_styles))],
            linewidth = 1.8,
            label = String(element_type),
        )
    end

    axislegend(axis; position = :rb)
    mkpath(dirname(abspath(String(output_path))))
    save(output_path, figure)
    return figure
end

function run_gbms_order_study(
        base_parameters::Cable7GBMSParameters = Cable7GBMSParameters();
        element_types = (:Lin2, :Lin3, :Lin4, :Lin5),
        write_mesh::Bool = false,
        show_gui::Bool = false,
        output_directory::AbstractString =
            joinpath(@__DIR__, "results", "cable7_gbms_order_study"))

    validate_parameters(base_parameters)
    reference = compute_gbms_reference(base_parameters;
                                       verbose = base_parameters.show_solver_progress)
    results = Dict{Symbol,Any}()

    @printf("\n[Référence GBMS]\n")
    @printf("  modèle                     = %s\n", reference.path)
    @printf("  DOF complet / réduit       = %d / %d\n",
            reference.full_dof, reference.reduced_dof)
    @printf("  fréquences / branches      = %d / %d\n",
            reference.n_frequency, reference.n_branches)
    @printf("  intervalle Omega           = %.9g -> %.9g\n",
            first(reference.Omega), last(reference.Omega))

    for element_type in element_types
        parameters = with_element_type(base_parameters, element_type)
        validate_parameters(parameters)
        order_directory = joinpath(output_directory, lowercase(String(element_type)))
        results[element_type] = run_one_order(
            parameters,
            reference;
            write_mesh,
            show_gui,
            output_directory = order_directory,
        )
    end

    summary_path = save_order_summary(
        results,
        joinpath(output_directory, "cable7_gbms_order_summary.csv"),
    )
    error_figure = plot_order_evolution(
        results,
        collect(element_types),
        joinpath(output_directory, "cable7_gbms_error_evolution.png"),
    )
    mode_figure = plot_mode_count_evolution(
        reference,
        results,
        collect(element_types),
        joinpath(output_directory, "cable7_gbms_mode_count_evolution.png"),
    )

    return (; reference, results, summary_path, error_figure, mode_figure)
end

function main()
    parameters = Cable7GBMSParameters(
        n_elements_per_wire = 1,
        total_pretension = 192.0e3,
        contact_farfield = true,
        beam_integration_order = 0,
        contact_integration_order = 0,
        max_branches = 42,
        nev = :auto,
        high_frequency_Omega_min = 1.25,
        show_solver_progress = true,
    )

    return run_gbms_order_study(
        parameters;
        element_types = (:Lin2, :Lin3, :Lin4, :Lin5),
        write_mesh = false,
        show_gui = false,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
main()