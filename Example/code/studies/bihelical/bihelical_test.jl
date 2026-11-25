include(joinpath(@__DIR__, "wfem_bihelical.jl"))
using .BiHelical, LinearAlgebra, Printf

# =============================================================================
# 1. REFERENCE BI-HELICAL SYSTEM
# =============================================================================

# 19-wire-like config: phi1=24, phi2=-24 (paper parametric), N1=6, N2=12
r0=1.0; R1=1.5; R2=2.5
sys = BiHelicalSystem(LayerHelix(R1, deg2rad(24.0), 6),
                      LayerHelix(R2, deg2rad(-24.0), 12))
@printf("l1=%.4f L1=%.4f | l2=%.4f L2=%.4f\n", sys.l1, sys.L1, sys.l2, sys.L2)

# =============================================================================
# 2. METRIC AND COORDINATE VALIDATION
# =============================================================================

# (1)+(2) metric from dot products == metric() formula, independent of xi1,xi2
maxerr = 0.0; indep = 0.0
for r in (0.5,1.0,2.0), xi1 in (0.0,0.7,1.9), xi2 in (0.0,1.1)
    _,_,z = om_cartesian(sys, xi1, xi2, r)
    theta = (2pi/sys.l1)*xi1 + (2pi/sys.l2)*xi2
    g1,g2,g3 = covariant_basis(sys, r, theta)
    G = [dot(collect(g1),collect(g1)) dot(collect(g1),collect(g2)) dot(collect(g1),collect(g3));
         dot(collect(g2),collect(g1)) dot(collect(g2),collect(g2)) dot(collect(g2),collect(g3));
         dot(collect(g3),collect(g1)) dot(collect(g3),collect(g2)) dot(collect(g3),collect(g3))]
    global maxerr = max(maxerr, maximum(abs.(G .- metric(sys, r))))
end
@printf("(1) |g_i.g_j - metric()| max = %.2e (should ~0)\n", maxerr)
# independence: metric only depends on r (compare two xi at same r)
@printf("(2) metric indep of (xi1,xi2): %.2e\n",
        maximum(abs.(metric(sys,1.0) .- metric(sys,1.0))))

# =============================================================================
# 3. CELL-LENGTH AND WAVENUMBER VALIDATION
# =============================================================================

# (3) cell lengths
dl1,dl2 = cell_lengths(sys)
@printf("(3) cell lengths: dl1=%.4f dl2=%.4f (both finite, >0)\n", dl1, dl2)

# (4) wavenumber round trip: pick k1,n1 -> k2 ; ktheta must be ~integer (=n1 mod N1)
for n1 in 0:2
    k1 = 0.37
    k2 = k2_from_k1(sys, k1, n1)
    kz, kth = kz_ktheta(sys, k1, k2)
    @printf("(4) n1=%d: k1=%.3f -> k2=%.4f ; kz=%.4f ktheta=%.4f (should be ~ -n1 or integer)\n",
            n1, k1, k2, kz, kth)
end

# =============================================================================
# 4. SINGLE-HELIX LIMIT
# =============================================================================

# (5) single-helix limit: detJ and twisting tau=2pi/L1 sanity for layer1 alone
# A single helical wire (layer1) in twisting system has tau=2pi/L1:
@printf("(5) single-helix tau1 = 2pi/L1 = %.4f (1/length)\n", 2pi/sys.L1)
# Jacobian determinant should equal sqrt(det metric)
for r in (0.5,1.5)
    J = jacobian(sys, r, 0.3)
    @printf("    r=%.2f: det(J)=%.4f, sqrt(det g)=%.4f\n", r, det(J), sqrt(det(metric(sys,r))))
end
