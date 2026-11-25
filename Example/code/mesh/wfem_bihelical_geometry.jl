# =====================================================================
# Bi-helical coordinate geometry for two-layered spiral wire ropes.
#   F. Treyssede, "Elastic guided waves in a spiral wire rope", EJM/A 2025.
#
# Foundation for the bi-helical WFE unit cell:
#   * layer helix parameters  L_a = 2 pi R_a / tan(phi_a),
#                             ell_a = 2 pi R_a / sin(phi_a)            (Sec 2.3)
#   * coordinate mapping (xi1,xi2,xi3=r) -> (x,y,z)                    (Eq. 7)
#   * covariant metric tensor g (depends on r only -> Bloch waves)    (Eq. 9)
#   * Jacobian J (contravariant -> Cartesian) at (r,theta)            (Eq. 11)
#   * unit-cell lengths Dl1, Dl2                                      (Eq. 8)
#   * wavenumber relations k1<->k2, kz, ktheta                        (Eq. 12-15)
#
# Sign convention: phi_a may be negative (left-handed). L_a and ell_a
# carry the sign of phi_a. Right-handed (xi1,xi2,r) requires 1/L1 > 1/L2.
# =====================================================================

using LinearAlgebra
using Printf

struct LayerHelix
    N::Int        # number of wires in the layer
    R::Float64    # helix radius
    phi::Float64  # lay angle (rad), signed
    r::Float64    # wire cross-section radius
    L::Float64    # pitch length along z  = 2 pi R / tan(phi)
    ell::Float64  # lay length along xi   = 2 pi R / sin(phi)
end

function LayerHelix(; N::Int, R::Real, phi::Real, r::Real)
    phi = Float64(phi)
    abs(phi) > 1e-12 || error("phi must be non-zero for a helical layer.")
    L = 2pi*Float64(R)/tan(phi)
    ell = 2pi*Float64(R)/sin(phi)
    return LayerHelix(N, Float64(R), phi, Float64(r), L, ell)
end

struct BiHelicalGeometry
    layer1::LayerHelix
    layer2::LayerHelix
    r0::Float64        # core wire radius
    Dl1::Float64       # unit-cell length along xi1
    Dl2::Float64       # unit-cell length along xi2
end

function BiHelicalGeometry(layer1::LayerHelix, layer2::LayerHelix; r0::Real)
    L1, L2 = layer1.L, layer2.L
    abs(L2 - L1) > 1e-14 || error("L1 == L2 : degenerate (no bi-helical cell).")
    # Eq. 8 ; absolute values dropped when 1/L1 > 1/L2 (right-handed basis)
    Dl1 = abs(layer1.ell / layer2.N * L2 / (L2 - L1))
    Dl2 = abs(layer2.ell / layer1.N * L1 / (L2 - L1))
    return BiHelicalGeometry(layer1, layer2, Float64(r0), Dl1, Dl2)
end

"Cartesian position from bi-helical coordinates (xi1, xi2, r). Eq. (7)."
function bihelical_position(g::BiHelicalGeometry, xi1, xi2, r)
    l1, l2 = g.layer1.ell, g.layer2.ell
    L1, L2 = g.layer1.L, g.layer2.L
    th = 2pi*xi1/l1 + 2pi*xi2/l2
    z  = L1*xi1/l1 + L2*xi2/l2
    return SA_xyz(r*cos(th), r*sin(th), z)
end
SA_xyz(x,y,z) = (x,y,z)

"Covariant metric tensor g_ij at radius r. Eq. (9). Independent of xi1,xi2."
function covariant_metric(g::BiHelicalGeometry, r::Real)
    l1, l2 = g.layer1.ell, g.layer2.ell
    L1, L2 = g.layer1.L, g.layer2.L
    c = 4pi^2*r^2
    return [ (c+L1^2)/l1^2      (c+L1*L2)/(l1*l2)   0.0;
             (c+L1*L2)/(l1*l2)  (c+L2^2)/l2^2       0.0;
             0.0                0.0                 1.0 ]
end

"Jacobian J (covariant/contravariant -> Cartesian components), Eq. (11)."
function bihelical_jacobian(g::BiHelicalGeometry, r::Real, theta::Real)
    l1, l2 = g.layer1.ell, g.layer2.ell
    L1, L2 = g.layer1.L, g.layer2.L
    s, c = sin(theta), cos(theta)
    JT = [ -2pi*r/l1*s   2pi*r/l1*c   L1/l1;
           -2pi*r/l2*s   2pi*r/l2*c   L2/l2;
            c            s            0.0 ]
    return permutedims(JT)        # J = (J^T)^T
end

"""
Wavenumber relations (Eq. 12-14). Given k1 (free) and integer n1, return k2.
kz, ktheta from Eq. (12). ktheta must be an integer (here n1).
"""
function k2_from_k1(g::BiHelicalGeometry, k1::Real, n1::Integer)
    N1, N2 = g.layer1.N, g.layer2.N
    Dl1, Dl2 = g.Dl1, g.Dl2
    k2 = Dl1*N2/(Dl2*N1)*k1 - 2pi/Dl2*n1/N1     # Eq. 13 (without the mod)
    return k2
end

function axial_wavenumbers(g::BiHelicalGeometry, k1::Real, k2::Real)
    l1, l2 = g.layer1.ell, g.layer2.ell
    L1, L2 = g.layer1.L, g.layer2.L
    kz = (k2*l2 - k1*l1)/(L2 - L1)                      # Eq. 12
    kth = (k1*l1*L2 - k2*l2*L1)/(2pi*(L2 - L1))         # Eq. 12
    return (kz=kz, ktheta=kth)
end

# ---------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------
function selftest_bihelical()
    # 19-wire example (paper Sec 4.3 spirit): phi1 = -phi2, r_a/r0 = 0.75
    r0 = 1.0
    R1 = r0 + 0.75r0
    R2 = R1 + 0.75r0 + 0.75r0
    L1 = LayerHelix(N=6,  R=R1, phi=deg2rad(16.0),  r=0.75r0)
    L2 = LayerHelix(N=12, R=R2, phi=deg2rad(-16.0), r=0.75r0)
    g = BiHelicalGeometry(L1, L2; r0=r0)
    @printf("L1=%.4f ell1=%.4f | L2=%.4f ell2=%.4f\n", L1.L, L1.ell, L2.L, L2.ell)
    @printf("Dl1=%.5f  Dl2=%.5f\n", g.Dl1, g.Dl2)

    # 1) metric independent of (xi1,xi2): compute numerically via finite diff
    function num_metric(xi1, xi2, r; h=1e-6)
        p(a,b,c) = collect(bihelical_position(g, a, b, c))
        g1 = (p(xi1+h,xi2,r)-p(xi1-h,xi2,r))/(2h)
        g2 = (p(xi1,xi2+h,r)-p(xi1,xi2-h,r))/(2h)
        g3 = (p(xi1,xi2,r+h)-p(xi1,xi2,r-h))/(2h)
        B = hcat(g1,g2,g3)
        return B'*B
    end
    r = 1.3
    m_ref = covariant_metric(g, r)
    err = 0.0
    for (a,b) in ((0.0,0.0),(0.7,1.1),(-0.4,2.3))
        err = max(err, maximum(abs.(num_metric(a,b,r) .- m_ref)))
    end
    @printf("metric: max|FD - Eq.9| over 3 (xi1,xi2) = %.3e (should ~0)\n", err)
    @printf("  -> metric independent of (xi1,xi2): %s\n", err < 1e-4 ? "OK" : "FAIL")

    # 2) right-handed basis condition 1/L1 > 1/L2
    @printf("right-handed (1/L1 > 1/L2): %s\n", (1/L1.L > 1/L2.L) ? "OK" : "check sign")

    # 3) wavenumber round-trip and integer ktheta
    k1 = 0.37; n1 = 1
    k2 = k2_from_k1(g, k1, n1)
    w = axial_wavenumbers(g, k1, k2)
    @printf("k1=%.3f n1=%d -> k2=%.5f ; kz=%.5f ktheta=%.5f (target n1=%d)\n",
            k1, n1, k2, w.kz, w.ktheta, n1)
    return g
end
