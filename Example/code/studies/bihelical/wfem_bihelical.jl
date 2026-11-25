# =====================================================================
# Bi-helical coordinate system for two-layered spiral strands
#   F. Treyssede, "Elastic guided waves in a spiral wire rope", EJMS 2026.
#
# STAGE 1 (this file): the general bi-helical geometry/algebra foundation,
# valid for arbitrary (N1, N2, phi1, phi2, R1, R2):
#   * coordinate mapping (Eq. 6-7)
#   * covariant/contravariant bases and metric (Eq. 9) -- independent of
#     (xi1, xi2), which is what guarantees Bloch waves exist (Sec. 2.2)
#   * Jacobian J (Eq. 11) : contravariant/covariant <-> Cartesian
#   * unit-cell lengths (Eq. 8)
#   * wavenumber relations (Eq. 12-15)
#
# The single-helix limit (one layer) must reduce to the twisting system
# tau = 2pi/L used for the seven-wire SAFE/WFEM (validated separately).
#
# Later stages: helicoid-cut 3D unit-cell meshing, periodic-BC R matrix
# with the Gamma1 ∩ Gamma2 treatment, eigensolve, energy velocity, contact.
# =====================================================================
module BiHelical

using LinearAlgebra
using Printf

export LayerHelix, BiHelicalSystem, om_cartesian, covariant_basis, metric,
       jacobian, cell_lengths, k2_from_k1, k1_from_k2, kz_ktheta,
       lay_length, pitch_length, cutting_surface_point, wire_centerline_point,
       xi_to_cartesian, Rz

# =============================================================================
# 1. HELIX AND BI-HELICAL SYSTEM TYPES
# =============================================================================

"Rotation matrix about the z axis by angle t (3x3)."
Rz(t) = [cos(t) -sin(t) 0.0; sin(t) cos(t) 0.0; 0.0 0.0 1.0]

"Helix parameters of one layer: radius R, lay angle phi (rad), wire count N."
struct LayerHelix
    R::Float64
    phi::Float64
    N::Int
end

pitch_length(h::LayerHelix) = 2pi * h.R / tan(h.phi)   # L = 2piR/tan(phi)  (along z)
lay_length(h::LayerHelix)   = 2pi * h.R / sin(h.phi)   # l = 2piR/sin(phi)  (along xi)

"""
Bi-helical system built from two layers. Stores l_alpha (lay length) and
L_alpha (pitch) used throughout the mapping. By convention 1/L1 > 1/L2 so
that the (xi1, xi2, r) basis is right-handed (Sec. 2.4).
"""
struct BiHelicalSystem
    layer1::LayerHelix
    layer2::LayerHelix
    l1::Float64
    l2::Float64
    L1::Float64
    L2::Float64
end

function BiHelicalSystem(layer1::LayerHelix, layer2::LayerHelix)
    BiHelicalSystem(layer1, layer2,
        lay_length(layer1), lay_length(layer2),
        pitch_length(layer1), pitch_length(layer2))
end

# =============================================================================
# 2. COORDINATE MAPPING
# =============================================================================

# Eq. 7: (xi1, xi2, r=xi3) -> Cartesian.
function om_cartesian(s::BiHelicalSystem, xi1, xi2, r)
    ang = (2pi / s.l1) * xi1 + (2pi / s.l2) * xi2
    z = (s.L1 / s.l1) * xi1 + (s.L2 / s.l2) * xi2
    return (r * cos(ang), r * sin(ang), z)
end

# =============================================================================
# 3. COVARIANT BASIS, METRIC, AND JACOBIAN
# =============================================================================

# Covariant basis g_i = d(OM)/d(xi^i) (Eq. 9), in Cartesian.
# expressed at angular position theta (= ang above)
function covariant_basis(s::BiHelicalSystem, r, theta)
    er = (cos(theta), sin(theta), 0.0)
    eth = (-sin(theta), cos(theta), 0.0)
    ez = (0.0, 0.0, 1.0)
    g1 = (2pi * r / s.l1) .* eth .+ (s.L1 / s.l1) .* ez
    g2 = (2pi * r / s.l2) .* eth .+ (s.L2 / s.l2) .* ez
    g3 = er
    return g1, g2, g3
end

# ---- covariant metric g_ij = g_i . g_j (Eq. 9) ; independent of (xi1, xi2) ----
function metric(s::BiHelicalSystem, r)
    g = zeros(3, 3)
    g[1, 1] = (4pi^2 * r^2 + s.L1^2) / s.l1^2
    g[2, 2] = (4pi^2 * r^2 + s.L2^2) / s.l2^2
    g[1, 2] = g[2, 1] = (4pi^2 * r^2 + s.L1 * s.L2) / (s.l1 * s.l2)
    g[3, 3] = 1.0
    return g
end

# ---- Jacobian J (Eq. 11): columns map contravariant comps to Cartesian ----
# Paper: (g1;g2;g3) = J^T (ex;ey;ez). We return J (3x3) such that
# [vx;vy;vz] = J [v^1;v^2;v^3]  (contravariant -> Cartesian).
function jacobian(s::BiHelicalSystem, r, theta)
    g1, g2, g3 = covariant_basis(s, r, theta)
    # rows of J^T are g1,g2,g3 => columns of J are g1,g2,g3
    J = zeros(3, 3)
    J[:, 1] .= collect(g1)
    J[:, 2] .= collect(g2)
    J[:, 3] .= collect(g3)
    return J
end

# =============================================================================
# 4. CELL LENGTHS AND WAVENUMBER RELATIONS
# =============================================================================

# Unit-cell lengths (Eq. 8).
function cell_lengths(s::BiHelicalSystem)
    N1 = s.layer1.N; N2 = s.layer2.N
    dl1 = abs(s.l1 / N2 * s.L2 / (s.L2 - s.L1))
    dl2 = abs(s.l2 / N1 * s.L1 / (s.L2 - s.L1))
    return dl1, dl2
end

# Wavenumber relations (Eq. 12-15).
"Axial (kz) and circumferential (ktheta) wavenumbers from (k1,k2) (Eq. 12)."
function kz_ktheta(s::BiHelicalSystem, k1, k2)
    kz = (k2 * s.l2 - k1 * s.l1) / (s.L2 - s.L1)
    kth = (k1 * s.l1 * s.L2 - k2 * s.l2 * s.L1) / (2pi * (s.L2 - s.L1))
    return kz, kth
end

"k2 from (k1, n1) with the first-Brillouin-zone modulo (Eq. 13)."
function k2_from_k1(s::BiHelicalSystem, k1, n1)
    dl1, dl2 = cell_lengths(s)
    N1 = s.layer1.N; N2 = s.layer2.N
    k2 = dl1 * N2 / (dl2 * N1) * k1 - (2pi / dl2) * (n1 / N1)
    bz = 2pi / dl2
    k2 = mod(k2 + bz / 2, bz) - bz / 2     # wrap into [-pi/dl2, pi/dl2]
    return k2
end

"k1 from (k2, n2) with the first-Brillouin-zone modulo (Eq. 14)."
function k1_from_k2(s::BiHelicalSystem, k2, n2)
    dl1, dl2 = cell_lengths(s)
    N1 = s.layer1.N; N2 = s.layer2.N
    k1 = dl2 * N1 / (dl1 * N2) * k2 + (2pi / dl1) * (n2 / N2)
    bz = 2pi / dl1
    k1 = mod(k1 + bz / 2, bz) - bz / 2
    return k1
end

# =============================================================================
# 5. CUTTING SURFACES AND WIRE CENTERLINES
# =============================================================================

# Cutting surfaces Gamma^pm_alpha (helicoids), Sec. 2.4.
# Gamma^pm_1 : xi1 = ±dl1/2 fixed, parametrized by (xi2, r) :
#   x = r cos(±pi dl1/l1 + 2pi/l2 xi2), y = r sin(...), z = ±L1 dl1/(2 l1)+L2/l2 xi2
# Gamma^pm_2 : swap indices 1<->2, parametrized by (xi1, r).
function cutting_surface_point(s::BiHelicalSystem, alpha::Int, sgn::Int, xi_other, r)
    dl1, dl2 = cell_lengths(s)
    if alpha == 1
        ang = sgn * pi * dl1 / s.l1 + (2pi / s.l2) * xi_other
        z = sgn * s.L1 * dl1 / (2 * s.l1) + (s.L2 / s.l2) * xi_other
    elseif alpha == 2
        ang = sgn * pi * dl2 / s.l2 + (2pi / s.l1) * xi_other
        z = sgn * s.L2 * dl2 / (2 * s.l2) + (s.L1 / s.l1) * xi_other
    else
        error("alpha must be 1 or 2")
    end
    return (r * cos(ang), r * sin(ang), z)
end

# generic xi -> Cartesian at radius r (same as om_cartesian but explicit)
xi_to_cartesian(s::BiHelicalSystem, xi1, xi2, r) = om_cartesian(s, xi1, xi2, r)

# Helical centreline of wire i of a layer (phase theta0_i).
# A layer-alpha wire follows xi^alpha with the other xi fixed; its centreline
# is at r = R_alpha with an azimuthal phase theta0 = 2pi(i-1)/N_alpha.
function wire_centerline_point(s::BiHelicalSystem, alpha::Int, i::Int, xi)
    h = alpha == 1 ? s.layer1 : s.layer2
    l = alpha == 1 ? s.l1 : s.l2
    L = alpha == 1 ? s.L1 : s.L2
    theta0 = 2pi * (i - 1) / h.N
    ang = (2pi / l) * xi + theta0
    return (h.R * cos(ang), h.R * sin(ang), (L / l) * xi)
end

end # module
