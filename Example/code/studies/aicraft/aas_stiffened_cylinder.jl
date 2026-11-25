module AASStiffenedCylinder

using LinearAlgebra
using SparseArrays
using Printf

include(joinpath(@__DIR__, "..", "..", "mesh", "shell_mitc4.jl"))

export aas_parameters,
       aas_laminate_constitutive,
       aas_hat_section,
       aas_build_geometry,
       aas_build_cyclic_sector_geometry,
       aas_build_cell,
       aas_build_full_model,
       aas_build_cyclic_sector,
       aas_wfe_cell,
       aas_damped_wfe_cell,
       aas_load_and_observation,
       aas_observed_radial_displacement,
       aas_mobility_db,
       aas_model_summary

# =============================================================================
# 1. ARTICLE PARAMETERS AND EXPLICIT ASSUMPTIONS
# =============================================================================

"""
    aas_parameters(; kwargs...)

Parameters for Errico et al., AAS 2018, section 5.2 and figures 7-8.

Values under `article` are stated in the paper. Values under `assumptions` are
not reported and remain keyword-configurable. The default mesh is chosen so that
the WFE state has 1920 DoFs and the complete shell model has 72000 DoFs, close to
the published 72680 DoFs.
"""
function aas_parameters(;
        circumferential_divisions::Integer = 160,
        stringer_count::Integer = 40,
        frame_height::Real = 0.030,
        aluminum_E::Real = 70.0e9,
        aluminum_nu::Real = 0.30,
        aluminum_rho::Real = 2700.0,
        skin_rho::Real = 1600.0,
        skin_Gxz::Real = 6.89e9,
        skin_Gyz::Real = 6.89e9,
        eta::Real = 0.01,
        force_per_point::Real = 1.0)

    ntheta = Int(circumferential_divisions)
    nstringer = Int(stringer_count)
    ntheta >= 16 || error("circumferential_divisions must be at least 16")
    nstringer >= 1 || error("stringer_count must be positive")
    ntheta % nstringer == 0 ||
        error("circumferential_divisions must be divisible by stringer_count")

    length = 4.2
    cells = 37
    pitch = length / cells

    return (
        article = (
            source = "Errico et al., AAS 5(1), 2018, section 5.2",
            length = length,
            diameter = 2.8,
            radius = 1.4,
            cells = cells,
            pitch = pitch,
            skin_thickness = 4.0e-3,
            frame_thickness = 7.0e-3,
            hat_height = 3.0e-2,
            hat_thickness = 5.0e-3,
            hat_upper_width = 2.0e-2,
            hat_lower_width = 3.0e-2,
            lamina_Ex = 125.0e9,
            lamina_Ey = 12.5e9,
            lamina_Gxy = 6.89e9,
            lamina_nuxy = 0.38,
            half_layup_deg = (0.0, 90.0, 45.0, -45.0, 0.0),
            force_x = length / 3,
            observation_x = length / 2,
            frequency_hz = (10.0, 1000.0),
        ),
        assumptions = (
            circumferential_divisions = ntheta,
            stringer_count = nstringer,
            frame_height = Float64(frame_height),
            aluminum_E = Float64(aluminum_E),
            aluminum_nu = Float64(aluminum_nu),
            aluminum_rho = Float64(aluminum_rho),
            skin_rho = Float64(skin_rho),
            skin_Gxz = Float64(skin_Gxz),
            skin_Gyz = Float64(skin_Gyz),
            eta = Float64(eta),
            force_per_point = Float64(force_per_point),
            force_angles_deg = (0.0, 90.0, 180.0, 270.0),
            observation_angle_deg = 0.0,
            boundary_condition = :free_free,
            hat_section = :open_thin_wall,
        ),
    )
end

# =============================================================================
# 2. CLASSICAL LAMINATION THEORY
# =============================================================================

function aas_reduced_lamina_stiffness(Ex, Ey, Gxy, nuxy)
    nuyx = nuxy * Ey / Ex
    den = 1 - nuxy * nuyx
    return [Ex / den          nuxy * Ey / den  0.0;
            nuxy * Ey / den  Ey / den          0.0;
            0.0               0.0               Gxy]
end

function aas_transform_lamina(Q, angle_deg)
    angle = deg2rad(Float64(angle_deg))
    m = cos(angle)
    n = sin(angle)
    m2, n2 = m^2, n^2
    m4, n4 = m2^2, n2^2
    q11, q22, q12, q66 = Q[1, 1], Q[2, 2], Q[1, 2], Q[3, 3]

    qbar11 = q11 * m4 + 2 * (q12 + 2q66) * m2 * n2 + q22 * n4
    qbar22 = q11 * n4 + 2 * (q12 + 2q66) * m2 * n2 + q22 * m4
    qbar12 = (q11 + q22 - 4q66) * m2 * n2 + q12 * (m4 + n4)
    qbar16 = (q11 - q12 - 2q66) * m^3 * n -
             (q22 - q12 - 2q66) * m * n^3
    qbar26 = (q11 - q12 - 2q66) * m * n^3 -
             (q22 - q12 - 2q66) * m^3 * n
    qbar66 = (q11 + q22 - 2q12 - 2q66) * m2 * n2 + q66 * (m4 + n4)

    return [qbar11 qbar12 qbar16;
            qbar12 qbar22 qbar26;
            qbar16 qbar26 qbar66]
end

"Return laminate A, B and D matrices for the symmetric article layup."
function aas_laminate_constitutive(params = aas_parameters())
    article = params.article
    assumed = params.assumptions
    half = collect(article.half_layup_deg)
    layup = vcat(half, reverse(half))
    nply = length(layup)
    total_thickness = article.skin_thickness
    z = collect(range(-total_thickness / 2, total_thickness / 2, length = nply + 1))
    Q = aas_reduced_lamina_stiffness(article.lamina_Ex,
                                     article.lamina_Ey,
                                     article.lamina_Gxy,
                                     article.lamina_nuxy)

    A = zeros(3, 3)
    B = zeros(3, 3)
    D = zeros(3, 3)
    for ply in 1:nply
        Qbar = aas_transform_lamina(Q, layup[ply])
        z0, z1 = z[ply], z[ply + 1]
        A .+= Qbar .* (z1 - z0)
        B .+= 0.5 .* Qbar .* (z1^2 - z0^2)
        D .+= (1 / 3) .* Qbar .* (z1^3 - z0^3)
    end

    shear = (5 / 6) * total_thickness .*
            [assumed.skin_Gxz 0.0; 0.0 assumed.skin_Gyz]
    mass_per_area = assumed.skin_rho * total_thickness
    rotary_mass_per_area = assumed.skin_rho * total_thickness^3 / 12

    return (
        A = A,
        B = B,
        D = D,
        shear = shear,
        mass_per_area = mass_per_area,
        rotary_mass_per_area = rotary_mass_per_area,
        drilling_stiffness = A[3, 3],
        layup_deg = Tuple(layup),
        ply_thickness = total_thickness / nply,
    )
end

# =============================================================================
# 3. MITC4 ELEMENT WITH LAMINATE A/D MATRICES
# =============================================================================

function aas_shell_element_KM(X, laminate; drilling = 1e-3, membrane = :qm6)
    local_to_global, xy = shell_local_frame(X)
    Dm = laminate.A
    Db = laminate.D
    Ds = laminate.shear

    Km = zeros(8, 8)
    Kb = zeros(12, 12)
    Ks = zeros(12, 12)
    Kd = zeros(12, 12)
    alpha_d = drilling * laminate.drilling_stiffness
    gp = inv(sqrt(3.0))
    gauss_points = ((-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp))

    use_qm6 = membrane === :qm6
    _, Nxi0, Neta0 = q4_shape(0.0, 0.0)
    J0 = q4_jacobian(xy, Nxi0, Neta0)
    detJ0 = det(J0)
    J0inv = inv(J0)
    Kaa = zeros(4, 4)
    Kua = zeros(8, 4)

    for (xi, eta) in gauss_points
        N, Nxi, Neta = q4_shape(xi, eta)
        J = q4_jacobian(xy, Nxi, Neta)
        detJ = det(J)
        detJ > 0 || error("Invalid MITC4 element orientation")
        Jinv = inv(J)
        Nx = Jinv[1, 1] .* Nxi .+ Jinv[1, 2] .* Neta
        Ny = Jinv[2, 1] .* Nxi .+ Jinv[2, 2] .* Neta
        Bm = membrane_B(Nx, Ny)
        Bb = bending_B(Nx, Ny)
        Bs = mitc4_shear_B(xy, xi, eta)

        Bd = zeros(1, 12)
        for node in 1:4
            Bd[1, 3node - 2] = 0.5 * Ny[node]
            Bd[1, 3node - 1] = -0.5 * Nx[node]
            Bd[1, 3node] = N[node]
        end

        Km .+= transpose(Bm) * Dm * Bm .* detJ
        if use_qm6
            scale = detJ0 / detJ
            P1x = -2xi * J0inv[1, 1] * scale
            P1y = -2xi * J0inv[2, 1] * scale
            P2x = -2eta * J0inv[1, 2] * scale
            P2y = -2eta * J0inv[2, 2] * scale
            Bi = [P1x P2x 0.0 0.0;
                  0.0 0.0 P1y P2y;
                  P1y P2y P1x P2x]
            Kua .+= transpose(Bm) * Dm * Bi .* detJ
            Kaa .+= transpose(Bi) * Dm * Bi .* detJ
        end
        Kb .+= transpose(Bb) * Db * Bb .* detJ
        Ks .+= transpose(Bs) * Ds * Bs .* detJ
        Kd .+= alpha_d .* transpose(Bd) * Bd .* detJ
    end

    use_qm6 && (Km .-= Kua * (Kaa \ transpose(Kua)))
    plate = Kb .+ Ks
    Klocal = zeros(24, 24)

    for i in 1:4, j in 1:4
        bi, bj = 6(i - 1), 6(j - 1)
        Klocal[bi + 1, bj + 1] += Km[2i - 1, 2j - 1]
        Klocal[bi + 1, bj + 2] += Km[2i - 1, 2j]
        Klocal[bi + 2, bj + 1] += Km[2i, 2j - 1]
        Klocal[bi + 2, bj + 2] += Km[2i, 2j]

        wi, bxi, byi = 3i - 2, 3i - 1, 3i
        wj, bxj, byj = 3j - 2, 3j - 1, 3j
        left = ((wi, bi + 3, 1.0), (bxi, bi + 5, 1.0), (byi, bi + 4, -1.0))
        right = ((wj, bj + 3, 1.0), (bxj, bj + 5, 1.0), (byj, bj + 4, -1.0))
        for (pl, pg, ps) in left, (ql, qg, qs) in right
            Klocal[pg, qg] += ps * qs * plate[pl, ql]
        end
    end

    for i in 1:4, j in 1:4
        bi, bj = 6(i - 1), 6(j - 1)
        left = ((3i - 2, bi + 1), (3i - 1, bi + 2), (3i, bi + 6))
        right = ((3j - 2, bj + 1), (3j - 1, bj + 2), (3j, bj + 6))
        for (pl, pg) in left, (ql, qg) in right
            Klocal[pg, qg] += Kd[pl, ql]
        end
    end

    Mlocal = zeros(24, 24)
    for (xi, eta) in gauss_points
        N, Nxi, Neta = q4_shape(xi, eta)
        detJ = det(q4_jacobian(xy, Nxi, Neta))
        for i in 1:4, j in 1:4
            mass_shape = N[i] * N[j] * detJ
            bi, bj = 6(i - 1), 6(j - 1)
            for dof in 1:3
                Mlocal[bi + dof, bj + dof] += laminate.mass_per_area * mass_shape
            end
            for dof in 4:6
                Mlocal[bi + dof, bj + dof] += laminate.rotary_mass_per_area * mass_shape
            end
        end
    end

    transform = zeros(24, 24)
    for node in 1:4
        base = 6(node - 1)
        transform[base + 1:base + 3, base + 1:base + 3] .= local_to_global
        transform[base + 4:base + 6, base + 4:base + 6] .= local_to_global
    end

    return transform * Klocal * transpose(transform),
           transform * Mlocal * transpose(transform)
end

# =============================================================================
# 4. HAT AND FRAME BEAM SECTIONS
# =============================================================================

function aas_hat_section(params = aas_parameters())
    article = params.article
    height = article.hat_height
    thickness = article.hat_thickness
    upper = article.hat_upper_width
    lower = article.hat_lower_width

    segments = (
        ((0.0, -lower / 2), (height, -upper / 2)),
        ((height, -upper / 2), (height, upper / 2)),
        ((height, upper / 2), (0.0, lower / 2)),
    )

    segment_lengths = Float64[]
    area = 0.0
    first_y = 0.0
    first_z = 0.0
    for (p0, p1) in segments
        length_segment = hypot(p1[1] - p0[1], p1[2] - p0[2])
        push!(segment_lengths, length_segment)
        segment_area = thickness * length_segment
        area += segment_area
        first_y += segment_area * (p0[1] + p1[1]) / 2
        first_z += segment_area * (p0[2] + p1[2]) / 2
    end
    centroid_y = first_y / area
    centroid_z = first_z / area

    Iy = 0.0
    Iz = 0.0
    Iyz = 0.0
    for ((p0, p1), length_segment) in zip(segments, segment_lengths)
        y0, y1 = p0[1] - centroid_y, p1[1] - centroid_y
        z0, z1 = p0[2] - centroid_z, p1[2] - centroid_z
        weight = thickness * length_segment / 3
        Iy += weight * (z0^2 + z0 * z1 + z1^2)
        Iz += weight * (y0^2 + y0 * y1 + y1^2)
        Iyz += weight * (y0 * z0 + 0.5 * (y0 * z1 + y1 * z0) + y1 * z1)
    end

    torsion = sum(length_segment * thickness^3 / 3 for length_segment in segment_lengths)
    return (
        A = area,
        Iy = Iy,
        Iz = Iz,
        Iyz = Iyz,
        J = torsion,
        polar_mass_moment = Iy + Iz,
        offset_y = centroid_y,
        offset_z = centroid_z,
        height = height,
        thickness = thickness,
        upper_width = upper,
        lower_width = lower,
    )
end

function aas_frame_section(params = aas_parameters())
    article = params.article
    assumed = params.assumptions
    width_y = article.frame_thickness
    height_z = assumed.frame_height
    small, large = min(width_y, height_z), max(width_y, height_z)
    torsion = large * small^3 *
              (1 / 3 - 0.21 * (small / large) * (1 - small^4 / (12large^4)))
    return (
        A = width_y * height_z,
        Iy = width_y * height_z^3 / 12,
        Iz = height_z * width_y^3 / 12,
        Iyz = 0.0,
        J = torsion,
        polar_mass_moment = width_y * height_z * (width_y^2 + height_z^2) / 12,
        offset_y = 0.0,
        offset_z = height_z / 2,
        width = width_y,
        height = height_z,
    )
end

# =============================================================================
# 5. THREE-DIMENSIONAL TIMOSHENKO BEAM
# =============================================================================

function aas_skew(v)
    return [0.0 -v[3] v[2]; v[3] 0.0 -v[1]; -v[2] v[1] 0.0]
end

function aas_add_block!(target, ids, block)
    for i in eachindex(ids), j in eachindex(ids)
        target[ids[i], ids[j]] += block[i, j]
    end
end

function aas_beam_local_KM(length, section, E, nu, rho; shear_correction = 5 / 6)
    G = E / (2 * (1 + nu))
    A, Iy, Iz, J = section.A, section.Iy, section.Iz, section.J
    L = length
    K = zeros(12, 12)
    M = zeros(12, 12)

    aas_add_block!(K, [1, 7], E * A / L .* [1.0 -1.0; -1.0 1.0])
    aas_add_block!(K, [4, 10], G * J / L .* [1.0 -1.0; -1.0 1.0])

    function bending_stiffness(I)
        phi = 12 * E * I / (shear_correction * G * A * L^2)
        k1 = 12 * E * I / (L^3 * (1 + phi))
        k2 = 6 * E * I / (L^2 * (1 + phi))
        k3 = (4 + phi) * E * I / (L * (1 + phi))
        k4 = (2 - phi) * E * I / (L * (1 + phi))
        return [k1 k2 -k1 k2;
                k2 k3 -k2 k4;
                -k1 -k2 k1 -k2;
                k2 k4 -k2 k3]
    end

    Kvy = bending_stiffness(Iz)
    aas_add_block!(K, [2, 6, 8, 12], Kvy)
    sign_flip = Diagonal([1.0, -1.0, 1.0, -1.0])
    Kwz = sign_flip * bending_stiffness(Iy) * sign_flip
    aas_add_block!(K, [3, 5, 9, 11], Kwz)

    aas_add_block!(M, [1, 7], rho * A * L / 6 .* [2.0 1.0; 1.0 2.0])
    aas_add_block!(M, [4, 10], rho * section.polar_mass_moment * L / 6 .* [2.0 1.0; 1.0 2.0])
    bending_mass = rho * A * L / 420 .* [
        156.0 22L 54.0 -13L;
        22L 4L^2 13L -3L^2;
        54.0 13L 156.0 -22L;
        -13L -3L^2 -22L 4L^2
    ]
    aas_add_block!(M, [2, 6, 8, 12], bending_mass)
    aas_add_block!(M, [3, 5, 9, 11], sign_flip * bending_mass * sign_flip)
    return K, M
end

function aas_beam_element_KM(x1, x2, section, E, nu, rho,
                             local_y_hint, offset1, offset2)
    axis = x2 - x1
    length = norm(axis)
    length > 0 || error("Zero-length beam element")
    e1 = axis / length
    e2 = local_y_hint - dot(local_y_hint, e1) * e1
    norm(e2) > 1e-10 || error("Beam orientation is parallel to its axis")
    e2 ./= norm(e2)
    e3 = cross(e1, e2)
    rotation = hcat(e1, e2, e3)

    Klocal, Mlocal = aas_beam_local_KM(length, section, E, nu, rho)
    transform = zeros(12, 12)
    for (node, offset) in ((1, offset1), (2, offset2))
        base = 6(node - 1)
        global_to_local = zeros(6, 6)
        global_to_local[1:3, 1:3] .= transpose(rotation)
        global_to_local[4:6, 4:6] .= transpose(rotation)
        offset_map = Matrix{Float64}(I, 6, 6)
        offset_map[1:3, 4:6] .= -aas_skew(offset)
        transform[base + 1:base + 6, base + 1:base + 6] .=
            global_to_local * offset_map
    end

    return transpose(transform) * Klocal * transform,
           transpose(transform) * Mlocal * transform
end

# =============================================================================
# 6. STRUCTURED PERIODIC GEOMETRY
# =============================================================================

function aas_build_geometry(; cells::Integer = 1, params = aas_parameters())
    article = params.article
    assumed = params.assumptions
    ncells = Int(cells)
    ncells >= 1 || error("cells must be positive")
    ntheta = assumed.circumferential_divisions
    nstringer = assumed.stringer_count
    half_steps = 2 * ncells
    x_positions = collect(range(0.0, ncells * article.pitch, length = half_steps + 1))
    ring_count = length(x_positions)

    node_id(ring, circumferential) =
        ring * ntheta + mod(circumferential, ntheta) + 1

    nodes = Matrix{Float64}(undef, ring_count * ntheta, 3)
    for ring in 0:(ring_count - 1), j in 0:(ntheta - 1)
        theta = 2pi * j / ntheta
        node = node_id(ring, j)
        nodes[node, 1] = x_positions[ring + 1]
        nodes[node, 2] = article.radius * cos(theta)
        nodes[node, 3] = article.radius * sin(theta)
    end

    skin_elements = Matrix{Int}(undef, half_steps * ntheta, 4)
    element = 1
    for ring in 0:(half_steps - 1), j in 0:(ntheta - 1)
        skin_elements[element, :] .= (
            node_id(ring, j),
            node_id(ring + 1, j),
            node_id(ring + 1, j + 1),
            node_id(ring, j + 1),
        )
        element += 1
    end

    stringer_indices = collect(0:div(ntheta, nstringer):(ntheta - 1))
    stringer_beams = Matrix{Int}(undef, half_steps * nstringer, 2)
    beam = 1
    for ring in 0:(half_steps - 1), j in stringer_indices
        stringer_beams[beam, :] .= (node_id(ring, j), node_id(ring + 1, j))
        beam += 1
    end

    frame_beams = Matrix{Int}(undef, ncells * ntheta, 2)
    beam = 1
    for cell in 1:ncells
        frame_ring = 2cell - 1
        for j in 0:(ntheta - 1)
            frame_beams[beam, :] .= (node_id(frame_ring, j), node_id(frame_ring, j + 1))
            beam += 1
        end
    end

    back = collect(1:ntheta)
    front = collect((ring_count - 1) * ntheta + 1:ring_count * ntheta)
    interior = collect(ntheta + 1:(ring_count - 1) * ntheta)

    return (
        nodes = nodes,
        skin_elements = skin_elements,
        stringer_beams = stringer_beams,
        frame_beams = frame_beams,
        ind_BACK = back,
        ind_FRONT = front,
        ind_I = interior,
        x_positions = x_positions,
        stringer_indices = stringer_indices,
        cells = ncells,
        params = params,
    )
end

"Build one circumferential sector centered on one longitudinal stringer."
function aas_build_cyclic_sector_geometry(; params = aas_parameters())
    article = params.article
    assumed = params.assumptions
    sector_count = assumed.stringer_count
    subdivisions = div(assumed.circumferential_divisions, sector_count)
    subdivisions >= 1 || error("The cyclic sector has no shell subdivision")
    angular_nodes = subdivisions + 1
    half_steps = 2 * article.cells
    x_positions = collect(range(0.0, article.length, length = half_steps + 1))
    theta_step = 2pi / assumed.circumferential_divisions
    theta_start = -0.5 * subdivisions * theta_step
    theta_positions = [theta_start + j * theta_step for j in 0:subdivisions]
    center_j = div(subdivisions, 2)
    iseven(subdivisions) ||
        error("The cyclic sector needs an even number of shell subdivisions")

    node_id(ring, angular) = ring * angular_nodes + angular + 1
    nodes = Matrix{Float64}(undef, length(x_positions) * angular_nodes, 3)
    for ring in 0:half_steps, j in 0:subdivisions
        theta = theta_positions[j + 1]
        node = node_id(ring, j)
        nodes[node, :] .= (x_positions[ring + 1],
                           article.radius * cos(theta),
                           article.radius * sin(theta))
    end

    skin_elements = Matrix{Int}(undef, half_steps * subdivisions, 4)
    element = 1
    for ring in 0:(half_steps - 1), j in 0:(subdivisions - 1)
        skin_elements[element, :] .= (
            node_id(ring, j),
            node_id(ring + 1, j),
            node_id(ring + 1, j + 1),
            node_id(ring, j + 1),
        )
        element += 1
    end

    stringer_beams = Matrix{Int}(undef, half_steps, 2)
    for ring in 0:(half_steps - 1)
        stringer_beams[ring + 1, :] .=
            (node_id(ring, center_j), node_id(ring + 1, center_j))
    end

    frame_beams = Matrix{Int}(undef, article.cells * subdivisions, 2)
    beam = 1
    for cell in 1:article.cells
        frame_ring = 2cell - 1
        for j in 0:(subdivisions - 1)
            frame_beams[beam, :] .=
                (node_id(frame_ring, j), node_id(frame_ring, j + 1))
            beam += 1
        end
    end

    left = [node_id(ring, 0) for ring in 0:half_steps]
    right = [node_id(ring, subdivisions) for ring in 0:half_steps]
    boundary = Set(vcat(left, right))
    interior = [node for node in axes(nodes, 1) if !(node in boundary)]

    return (
        nodes = nodes,
        skin_elements = skin_elements,
        stringer_beams = stringer_beams,
        frame_beams = frame_beams,
        ind_BACK = left,
        ind_FRONT = right,
        ind_I = interior,
        x_positions = x_positions,
        theta_positions = theta_positions,
        center_angular_index = center_j,
        angular_nodes = angular_nodes,
        subdivisions = subdivisions,
        sector_count = sector_count,
        sector_angle = 2pi / sector_count,
        stringer_indices = [center_j],
        cells = article.cells,
        params = params,
    )
end

# =============================================================================
# 7. MIXED SHELL/BEAM ASSEMBLY
# =============================================================================

function aas_element_dofs(nodes)
    return Int[6(node - 1) + dof for node in nodes for dof in 1:6]
end

function aas_push_element!(Is, Js, Vk, Vm, dofs, Ke, Me)
    for i in eachindex(dofs), j in eachindex(dofs)
        stiffness = Ke[i, j]
        mass = Me[i, j]
        if stiffness != 0.0 || mass != 0.0
            push!(Is, dofs[i])
            push!(Js, dofs[j])
            push!(Vk, stiffness)
            push!(Vm, mass)
        end
    end
end

function aas_assemble(geometry)
    params = geometry.params
    article = params.article
    assumed = params.assumptions
    laminate = aas_laminate_constitutive(params)
    hat = aas_hat_section(params)
    frame = aas_frame_section(params)
    nodes = geometry.nodes
    ndof = 6 * size(nodes, 1)

    Is = Int[]
    Js = Int[]
    Vk = Float64[]
    Vm = Float64[]

    for element in axes(geometry.skin_elements, 1)
        connectivity = geometry.skin_elements[element, :]
        Ke, Me = aas_shell_element_KM(nodes[connectivity, :], laminate)
        aas_push_element!(Is, Js, Vk, Vm, aas_element_dofs(connectivity), Ke, Me)
    end

    E = assumed.aluminum_E
    nu = assumed.aluminum_nu
    rho = assumed.aluminum_rho
    for beam in axes(geometry.stringer_beams, 1)
        connectivity = geometry.stringer_beams[beam, :]
        x1 = vec(nodes[connectivity[1], :])
        x2 = vec(nodes[connectivity[2], :])
        outward1 = [0.0, x1[2], x1[3]] / article.radius
        outward2 = [0.0, x2[2], x2[3]] / article.radius
        inward = -(outward1 + outward2) / 2
        inward ./= norm(inward)
        offset1 = hat.offset_y .* (-outward1)
        offset2 = hat.offset_y .* (-outward2)
        Ke, Me = aas_beam_element_KM(x1, x2, hat, E, nu, rho,
                                     inward, offset1, offset2)
        aas_push_element!(Is, Js, Vk, Vm, aas_element_dofs(connectivity), Ke, Me)
    end

    for beam in axes(geometry.frame_beams, 1)
        connectivity = geometry.frame_beams[beam, :]
        x1 = vec(nodes[connectivity[1], :])
        x2 = vec(nodes[connectivity[2], :])
        outward1 = [0.0, x1[2], x1[3]] / article.radius
        outward2 = [0.0, x2[2], x2[3]] / article.radius
        offset1 = frame.offset_z .* (-outward1)
        offset2 = frame.offset_z .* (-outward2)
        Ke, Me = aas_beam_element_KM(x1, x2, frame, E, nu, rho,
                                     [-1.0, 0.0, 0.0], offset1, offset2)
        aas_push_element!(Is, Js, Vk, Vm, aas_element_dofs(connectivity), Ke, Me)
    end

    K = sparse(Is, Js, Vk, ndof, ndof)
    M = sparse(Is, Js, Vm, ndof, ndof)
    return K, M, laminate, hat, frame
end

function aas_build_cell(; params = aas_parameters(), assemble::Bool = true)
    geometry = aas_build_geometry(; cells = 1, params = params)
    if !assemble
        return merge(geometry, (K = nothing, M = nothing,
                                laminate = nothing, hat = nothing, frame = nothing))
    end
    K, M, laminate, hat, frame = aas_assemble(geometry)
    return merge(geometry, (K = K, M = M,
                            laminate = laminate, hat = hat, frame = frame))
end

function aas_build_full_model(; params = aas_parameters(), assemble::Bool = true)
    geometry = aas_build_geometry(; cells = params.article.cells, params = params)
    if !assemble
        return merge(geometry, (K = nothing, M = nothing,
                                laminate = nothing, hat = nothing, frame = nothing))
    end
    K, M, laminate, hat, frame = aas_assemble(geometry)
    return merge(geometry, (K = K, M = M,
                            laminate = laminate, hat = hat, frame = frame))
end

function aas_build_cyclic_sector(; params = aas_parameters(), assemble::Bool = true)
    geometry = aas_build_cyclic_sector_geometry(; params = params)
    if !assemble
        return merge(geometry, (K = nothing, M = nothing,
                                laminate = nothing, hat = nothing, frame = nothing))
    end
    K, M, laminate, hat, frame = aas_assemble(geometry)
    return merge(geometry, (K = K, M = M,
                            laminate = laminate, hat = hat, frame = frame))
end

# =============================================================================
# 8. WFE CELL ADAPTER (NO CHANGE TO WFEM/DSM IMPLEMENTATIONS)
# =============================================================================

function aas_node_dofs(nodes)
    return Int[6(node - 1) + dof for node in nodes for dof in 1:6]
end

function aas_wfe_cell(model = aas_build_cell())
    model.K === nothing && error("The cell must be assembled")
    dofL_global = aas_node_dofs(model.ind_BACK)
    dofR_global = aas_node_dofs(model.ind_FRONT)
    dofI_global = aas_node_dofs(model.ind_I)
    permutation = vcat(dofL_global, dofR_global, dofI_global)
    K = sparse(model.K[permutation, permutation])
    M = sparse(model.M[permutation, permutation])
    nL = length(dofL_global)
    nI = length(dofI_global)
    dofL = collect(1:nL)
    dofR = collect(nL + 1:2nL)
    dofI = collect(2nL + 1:2nL + nI)
    master = collect(1:2nL)

    return (
        K = K,
        M = M,
        dofL = dofL,
        dofR = dofR,
        dofI = dofI,
        master = master,
        KMM = K[master, master],
        MMM = M[master, master],
        KMI = K[master, dofI],
        KIM = K[dofI, master],
        KII = K[dofI, dofI],
        MMI = M[master, dofI],
        MIM = M[dofI, master],
        MII = M[dofI, dofI],
        KII_factor = factorize(K[dofI, dofI]),
        params = (
            L = model.params.article.pitch,
            radius = model.params.article.radius,
            ntheta = model.params.assumptions.circumferential_divisions,
            dof_per_node = 6,
            dof_permutation = permutation,
        ),
    )
end

function aas_damped_wfe_cell(cell; eta::Real = 0.01)
    scale = 1 + im * Float64(eta)
    KII = scale .* ComplexF64.(cell.KII)
    return merge(cell, (
        K = scale .* ComplexF64.(cell.K),
        M = ComplexF64.(cell.M),
        KMM = scale .* ComplexF64.(cell.KMM),
        MMM = ComplexF64.(cell.MMM),
        KMI = scale .* ComplexF64.(cell.KMI),
        KIM = scale .* ComplexF64.(cell.KIM),
        KII = KII,
        MMI = ComplexF64.(cell.MMI),
        MIM = ComplexF64.(cell.MIM),
        MII = ComplexF64.(cell.MII),
        KII_factor = factorize(KII),
    ))
end

# =============================================================================
# 9. ARTICLE LOAD AND OBSERVATION
# =============================================================================

function aas_axial_interpolation(x_positions, x)
    x < first(x_positions) - eps(Float64) && error("x is before the cylinder")
    x > last(x_positions) + eps(Float64) && error("x is after the cylinder")
    right = searchsortedfirst(x_positions, x)
    if right <= length(x_positions) && isapprox(x_positions[right], x; atol = 1e-12)
        return ((right - 1, 1.0),)
    end
    left = right - 1
    weight_right = (x - x_positions[left]) / (x_positions[right] - x_positions[left])
    return ((left - 1, 1 - weight_right), (right - 1, weight_right))
end

function aas_load_and_observation(model; force_per_point = model.params.assumptions.force_per_point)
    article = model.params.article
    assumed = model.params.assumptions
    ntheta = assumed.circumferential_divisions
    force = zeros(ComplexF64, 6 * size(model.nodes, 1))
    force_support = NamedTuple[]

    node_id(ring, j) = ring * ntheta + mod(j, ntheta) + 1
    for angle_deg in assumed.force_angles_deg
        j = mod(round(Int, angle_deg / 360 * ntheta), ntheta)
        theta = 2pi * j / ntheta
        radial = [0.0, cos(theta), sin(theta)]
        for (ring, weight) in aas_axial_interpolation(model.x_positions, article.force_x)
            node = node_id(ring, j)
            for component in 1:3
                force[6(node - 1) + component] +=
                    Float64(force_per_point) * weight * radial[component]
            end
            push!(force_support, (node = node, weight = weight,
                                  angle_deg = angle_deg, radial = radial))
        end
    end

    observation_angle = assumed.observation_angle_deg
    observation_j = mod(round(Int, observation_angle / 360 * ntheta), ntheta)
    observation_theta = 2pi * observation_j / ntheta
    observation_radial = [0.0, cos(observation_theta), sin(observation_theta)]
    observation_support = [
        (node = node_id(ring, observation_j), weight = weight)
        for (ring, weight) in aas_axial_interpolation(model.x_positions,
                                                       article.observation_x)
    ]

    return (
        force = force,
        force_support = force_support,
        observation_support = observation_support,
        observation_radial = observation_radial,
        force_x = article.force_x,
        observation_x = article.observation_x,
    )
end

function aas_observed_radial_displacement(solution, loadcase)
    displacement = 0.0 + 0.0im
    for support in loadcase.observation_support
        node = support.node
        translation = solution[6(node - 1) + 1:6(node - 1) + 3]
        displacement += support.weight * dot(loadcase.observation_radial, translation)
    end
    return displacement
end

aas_mobility_db(displacement, frequency_hz; reference_velocity = 1.0) =
    20log10(max(abs(2pi * frequency_hz * displacement) / reference_velocity, eps(Float64)))

# =============================================================================
# 10. MODEL SUMMARY
# =============================================================================

function aas_model_summary(model)
    params = model.params
    ntheta = params.assumptions.circumferential_divisions
    full_rings = 2 * params.article.cells + 1
    full_nodes = full_rings * ntheta
    full_dof = 6 * full_nodes
    article_dof = 72680
    wfe_boundary_dof = 6 * ntheta
    wfe_state_dof = 2 * wfe_boundary_dof
    return (
        cell_nodes = size(model.nodes, 1),
        cell_dof = 6 * size(model.nodes, 1),
        cell_skin_elements = size(model.skin_elements, 1),
        cell_stringer_beams = size(model.stringer_beams, 1),
        cell_frame_beams = size(model.frame_beams, 1),
        boundary_nodes = ntheta,
        boundary_dof = wfe_boundary_dof,
        wfe_state_dof = wfe_state_dof,
        full_nodes = full_nodes,
        full_dof = full_dof,
        article_full_dof = article_dof,
        full_dof_difference_percent = 100 * (full_dof - article_dof) / article_dof,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    params = aas_parameters()
    cell = aas_build_cell(; params = params)
    summary = aas_model_summary(cell)
    @printf("[AAS] cell nodes=%d DoF=%d | shell=%d stringer beams=%d frame beams=%d\n",
            summary.cell_nodes, summary.cell_dof, summary.cell_skin_elements,
            summary.cell_stringer_beams, summary.cell_frame_beams)
    @printf("[AAS] boundary=%d nodes/%d DoF | WFE state=%d DoF\n",
            summary.boundary_nodes, summary.boundary_dof, summary.wfe_state_dof)
    @printf("[AAS] full=%d nodes/%d DoF | article=%d DoF | difference=%+.3f %%\n",
            summary.full_nodes, summary.full_dof, summary.article_full_dof,
            summary.full_dof_difference_percent)
end

end
