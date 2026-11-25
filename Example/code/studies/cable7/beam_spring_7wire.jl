# Beam-spring model for the 7-wire strand (Kondylidis, Mora, Treyssede, Laguerre,
# J. Sound Vib. 642 (2026) 119946).
#
# SAFE-like beam model: 1 straight central + 6 helical peripheral Timoshenko
# beams (6 dof each -> 42 dof), enriched by Poisson + contact warping, coupled by
# Hertzian line-contact springs. k -> omega sweep of  (-w^2 M + K) phi = 0  (Eq. 35).
#
# The contact compliance follows Mora et al., Proc. R. Soc. A 480 (2024)
# 20230891, including the beam correction from Appendix C of the JSV paper.

using LinearAlgebra
using Printf
using CairoMakie
using SparseArrays
import PeriodicStructures: compute_dispersion

# ------------------------------------------------------------------ parameters
Base.@kwdef struct StrandParams
    E::Float64   = 217e9
    nu::Float64  = 0.28
    rho::Float64 = 7800.0
    R0::Float64  = 2.7e-3          # central wire radius
    ratio::Float64 = 0.967        # Rj / R0
    psi_deg::Float64 = 7.9        # lay angle
    gamma::Float64 = 6/7          # shear correction factor (circular beam)
end

mu_of(p::StrandParams)  = p.E / (2*(1+p.nu))
cs_of(p::StrandParams)  = sqrt(mu_of(p)/p.rho)

# section constants for a beam of radius R
section(R) = (A = pi*R^2, I = pi*R^4/4, J = pi*R^4/2)   # J = 2I (polar)

# Helical parameters for a peripheral beam (Appendix A).
function helix_params(p::StrandParams)
    Rh = p.R0 + p.ratio*p.R0                      # peripheral helix radius R0 + Rj
    L  = 2*pi*Rh / tan(deg2rad(p.psi_deg))        # tan psi = 2 pi Rh / L
    l  = sqrt(L^2 + 4*pi^2*Rh^2)
    kappa = 4*pi^2*Rh / l^2
    tau   = 2*pi*L / l^2
    (; Rh, L, l, kappa, tau, Ll = L/l)
end

# The central wire is straight, but its section frame rotates with the lay pitch
# so that the six helical contact lines remain fixed in local coordinates (B.2).
central_tau(p::StrandParams) = 2*pi/helix_params(p).L

# ---------------------------------------------------- per-beam element matrices
# dof order: (u1, u2, u3, theta1, theta2, theta3).
# K1, M1 are enforced antisymmetric (Hermiticity of  K, M(k)  => real omega^2);
# they are built from the upper triangle of Eq. B.1b / B.4b.
function beam_matrices(R, kappa, tau, p::StrandParams)
    (; A, I, J) = section(R)
    E, nu, rho, g = p.E, p.nu, p.rho, p.gamma
    mu = mu_of(p)
    k, t = kappa, tau

    # --- strain stiffness (Eq. B.1a = K0, B.1b = K1, K2 = S) ---
    K0 = [ A*(g*t^2*mu + k^2*E)  0.0            0.0           g*t*mu*A                    0.0             0.0;
           0.0                   g*t^2*mu*A    -g*t*k*mu*A    0.0                         g*t*mu*A        0.0;
           0.0                  -g*k*t*mu*A     g*k^2*mu*A    0.0                        -g*k*mu*A        0.0;
           g*t*mu*A              0.0            0.0           g*mu*A + I*(2k^2*mu+t^2*E)  0.0             0.0;
           0.0                   g*t*mu*A      -g*k*mu*A      0.0                         g*mu*A+t^2*E*I -k*t*E*I;
           0.0                   0.0            0.0           0.0                        -k*t*E*I         k^2*E*I ]
    K0 = Symmetric(K0)

    K1 = zeros(6,6)                               # antisymmetric, upper triangle of B.1b
    K1[1,2] =  2*g*t*mu*A
    K1[1,3] = -k*A*(g*mu+E)
    K1[1,5] =  g*mu*A
    K1[2,4] = -g*mu*A
    K1[4,5] =  2*t*E*I
    K1[4,6] = -k*I*(2*mu+E)
    K1 .= K1 .- transpose(K1)

    K2 = Diagonal([g*mu*A, g*mu*A, E*A, E*I, E*I, 2*mu*I])

    # --- mass (Eq. B.4a = M0, B.4b = M1, B.4c = M2) ---
    M0 = rho .* [ A + t^2*I/98 + nu^2*k^2*J   0.0                 0.0                t*I/98                    0.0                        0.0;
                  0.0                         A + t^2*I/98       -k*t*I/98           0.0                       t*I/98                     0.0;
                  0.0                        -k*t*I/98            A + k^2*I/98       0.0                      -k*I/98                     0.0;
                  t*I/98                      0.0                 0.0                99*I/98 + I*R^2*nu^2*t^2/3 0.0                        0.0;
                  0.0                         t*I/98             -k*I/98             0.0                       99*I/98 + I*R^2*nu^2*t^2/3 -I*R^2*nu^2*t/3;
                  0.0                         0.0                 0.0                0.0                      -I*R^2*nu^2*t/3             J + I*R^2*nu^2*k^2/3 ]
    M0 = Symmetric(M0)

    # M1 = P - P' with P = rho*int_A U0'U1 dA, integrated exactly from Eqs. (7),
    # (15), (16). The printed Eq. (B.4b) is NOT used: the same quadrature
    # reproduces M0 (B.4a) and M2 (B.4c) to quadrature accuracy but disagrees with
    # the printed B.4b by a factor ~37 (central) -- see validate_section_mass().
    P1 = section_mass_integrals(R, kappa, tau, p)[2]
    M1 = P1 .- transpose(P1)

    M2 = rho .* Diagonal([I/98, I/98, nu^2*J, nu^2*I*R^2/3, nu^2*I*R^2/3, 0.0])

    (; K0 = Matrix(K0), K1, K2 = Matrix(K2), M0 = Matrix(M0), M1, M2 = Matrix(M2))
end

# ------------------------------------------------- single-beam k->omega solver
# builds K(k), M(k) (Eq. 23b/33b with L1=L2=I for one straight beam) and solves
# the Hermitian pencil.  returns sorted omega (rad/s) and energy velocities.
function beam_dispersion(R, kappa, tau, p::StrandParams, ks)
    m = beam_matrices(R, kappa, tau, p)
    n = 6
    W  = Matrix{Float64}(undef, length(ks), n)    # omega
    Ve = Matrix{Float64}(undef, length(ks), n)    # energy velocity
    for (ik, k) in enumerate(ks)
        K = Hermitian(Complex.(m.K0) .+ im*k .* m.K1 .+ (k^2) .* m.K2)
        M = Hermitian(Complex.(m.M0) .+ im*k .* m.M1 .+ (k^2) .* m.M2)
        dK = im .* m.K1 .+ (2k) .* m.K2           # d/dk
        dM = im .* m.M1 .+ (2k) .* m.M2
        F = eigen(K, M)                            # generalized Hermitian
        lam = real.(F.values)
        for j in 1:n
            w2 = lam[j]
            w  = w2 > 0 ? sqrt(w2) : NaN
            W[ik,j] = w
            phi = F.vectors[:,j]
            num = real(phi' * (dK .- w2 .* dM) * phi)   # phi'(dK - w^2 dM)phi
            den = 2*w*real(phi' * Matrix(M) * phi)       # 2 w phi' M phi  (Eq. 36)
            Ve[ik,j] = isnan(w) ? NaN : num/den
        end
    end
    (; ks = collect(ks), omega = W, ve = Ve)
end

# ----------------------------------------------------------------- validation
# central cylinder (kappa = tau = 0): extension -> bar velocity sqrt(E/rho)
# (= sqrt(2(1+nu)) cs ~ 1.6 cs), torsion -> cs.
function validate_single_cylinder(; p::StrandParams = StrandParams())
    cs = cs_of(p)
    bar = sqrt(p.E/p.rho)
    ks = range(1.0, 400.0; length = 40)           # small k (long wavelength)
    d = beam_dispersion(p.R0, 0.0, 0.0, p, ks)
    # phase velocities vp = omega/k at the smallest k
    vp = d.omega[1,:] ./ d.ks[1]
    vp = sort(filter(isfinite, vp))
    @printf("central cylinder, cs = %.1f m/s, bar velocity/cs = %.4f (=sqrt(2(1+nu)))\n",
            cs, bar/cs)
    @printf("  phase velocities / cs at k=%.1f : %s\n", d.ks[1],
            join([@sprintf("%.4f", v/cs) for v in vp], ", "))
    @printf("  expected: torsion=1.000, bending(2x)->0, extension=%.4f\n", bar/cs)
    return d
end

# ------------------------------------------------------- contact compliance
# Ref [22] = Mora, Treyssede, Laguerre, Proc. R. Soc. A 480 (2024) 20230891.
# Order used here (Mora): (x = in-plane tangential, y = normal, z = axial, alpha = rolling).
# Kolosov constant, plane strain.
kolosov(nu) = 3 - 4*nu

# Local compliance from Mora Eqs. 4.5-4.8. Mora uses the state pair
# (u_x,u_y,u_z,R*alpha) and (Q_x,Q_y,Q_z,M/R), whereas the JSV beam model
# uses (u_1,u_2,u_3,alpha) and (Q_1,Q_2,Q_3,M). moment_form performs this
# change of variables. The axial term also includes the JSV beam correction.
function local_compliance(R, a, p::StrandParams; beam::Bool = true,
                          offdiag::Bool = false, moment_form::Bool = true)
    mu = mu_of(p); k = kolosov(p.nu); f = 1/(4*pi*mu); e = exp(1)
    Cxx = f*((k+1)*log(2R/(a*e)) + 3 - 1/6)          # (4.6a) in-plane tangential
    Cyy = f*((k+1)*log(2R/(a*sqrt(e))) - 1/2)         # (4.5)  normal
    Czz = beam ? f*(4*log(2R/a) + 1/2 - 24/7) :       # (C.4)  axial, beam-corrected
                 f*(4*log(2R/a) + 1/2)                # (4.7)  Mora cylinder
    Caa = f*(2*R^2/a^2*(k+1))                          # Mora (R*alpha)/(M/R)
    moment_form && (Caa /= R^2)                        # JSV alpha/M
    C = zeros(4,4)
    C[1,1]=Cxx; C[2,2]=Cyy; C[3,3]=Czz; C[4,4]=Caa    # order (x,y,z,alpha)
    if offdiag
        C[1,4] = f*(-1.5*k + 11/6)                    # (4.8b)
        C[4,1] = f*(R/(2a)*pi*(k-1))                  # (4.6b)
        if moment_form
            C[1,4] /= R
            C[4,1] /= R
        end
    end
    C
end

# Validation: four contact resonances of a steel cylinder on a vibrating soil
# (Mora Example 2, Eq 5.9).  K_hat = Rhat' C^-1 Rhat, M_hat = m diag(1,1,1,1/2).
function validate_mora_contact_resonances(; E=217e9, nu=0.28, rho=7800.0, R=3.6e-3, aR=0.01)
    p = StrandParams(E=E, nu=nu, rho=rho, R0=R)
    cs = cs_of(p); wcyl = cs/R
    a = aR*R
    m = rho*pi*R^2
    C = local_compliance(R, a, p; beam=false, moment_form=false)
    Rhat = [1.0 0 0 1; 0 1 0 0; 0 0 1 0; 0 0 0 1]       # Eq 3.5 (order x,y,z,alpha)
    Khat = Rhat' * inv(C) * Rhat
    Mhat = m .* Diagonal([1.0, 1.0, 1.0, 0.5])          # J/(mR^2)=1/2
    F = eigen(Symmetric(Khat), Matrix(Mhat))
    wn = sqrt.(sort(real.(F.values)))
    # analytic Eq 5.9
    Cxx=C[1,1]; Cyy=C[2,2]; Czz=C[3,3]; Caa=C[4,4]
    w1 = sqrt(1/(Caa*1.5m)); w2 = sqrt(1/(Czz*m))
    w3 = sqrt(1/(Cyy*m));    w4 = sqrt(1/(Cxx*(m/3)))
    ana = sort([w1,w2,w3,w4])
    println("Mora Example 2 - four contact resonances (a/R = $(aR*100)%), normalized wn R/cs:")
    @printf("  numeric (GEP)   : %s\n", join([@sprintf("%.4f", w/wcyl) for w in wn], ", "))
    @printf("  analytic Eq 5.9 : %s\n", join([@sprintf("%.4f", w/wcyl) for w in ana], ", "))
    @printf("  (pendulum w1 ~ a/R is orders of magnitude below the other three)\n")
    return (; wn, ana, wcyl)
end

# Far-field compliance G_hat (4x4), Mora Eqs. 4.1-4.4 at r=R.
# The published components are expressed in the source-contact frame. The final
# rotation expresses the displacement in the evaluation-contact frame, which is
# required by reciprocity when assembling several contacts around one cylinder.
function farfield_compliance(theta, p::StrandParams; beam::Bool = true)
    theta = mod(theta, 2*pi)
    mu = mu_of(p); k = kolosov(p.nu); f = 1/(4*pi*mu)
    c, s = cos(theta), sin(theta)
    lg = log(abs(2*sin(theta/2)))
    Gyy = f*(0.5 - (k+1)*lg - 0.5*(k+1+2c)*c)               # (4.1b)
    Gxy = f*(0.5*(k-1)*(theta-pi) + 0.5*(k+1+2c)*s)         # (4.1a)
    Gxx = f*(0.5 - (k+1)*lg - (k-1/3-c)*c)                 # (4.2a)
    Gyx = f*(-0.5*(k-1)*(theta-pi) - (k-1/3-c)*s)          # (4.2b)
    Gzz = f*(-4*lg + 0.5 + (beam ? -24/7*c : 0.0))         # (4.3)+(C.3)
    G = zeros(4,4)
    G[1,1]=Gxx; G[1,2]=Gxy; G[2,1]=Gyx; G[2,2]=Gyy; G[3,3]=Gzz
    Q = Matrix{Float64}(I, 4, 4)
    Q[1:2,1:2] .= [c -s; s c]
    Q' * G
end

# Local frame rotation R_hat (Eq. A.2): columns N, B, T (Eq. A.1 at s=0), plus 1 for alpha.
function Rhat(R, L, beta)
    l = sqrt(L^2 + 4*pi^2*R^2)
    N = [cos(beta), sin(beta), 0.0]
    T = [-(2*pi*R/l)*sin(beta), (2*pi*R/l)*cos(beta), L/l]
    B = [-(L/l)*sin(beta), (L/l)*cos(beta), -2*pi*R/l]
    Rh = zeros(4,4); Rh[1:3,1]=N; Rh[1:3,2]=B; Rh[1:3,3]=T; Rh[4,4]=1.0
    Rh
end

# ---------------------------------------------- 7-beam assembly (no contact yet)
# block-diagonal K/M (central + 6 helical peripheral) with L1, L2 (Eq. B.5).
blockdiag(mats) = (n = size(mats[1],1); B = zeros(ComplexF64, n*length(mats), n*length(mats));
    for (i,M) in enumerate(mats); B[(i-1)*n+1:i*n, (i-1)*n+1:i*n] .= M; end; B)

function assemble_strand(p::StrandParams)
    hp = helix_params(p); Rj = p.ratio*p.R0
    bm = [beam_matrices(p.R0, 0.0, central_tau(p), p)]
    for _ in 1:6; push!(bm, beam_matrices(Rj, hp.kappa, hp.tau, p)); end   # peripheral
    K0 = blockdiag([m.K0 for m in bm]); K1 = blockdiag([m.K1 for m in bm]); K2 = blockdiag([m.K2 for m in bm])
    M0 = blockdiag([m.M0 for m in bm]); M1 = blockdiag([m.M1 for m in bm]); M2 = blockdiag([m.M2 for m in bm])
    d1 = ones(42); d2 = ones(42)                            # L1, L2 diagonals (Eq. B.5)
    for j in 1:6; d1[6j+1:6j+6] .= hp.Ll; d2[6j+1:6j+6] .= hp.Ll^2; end
    L1 = Diagonal(d1); L2 = Diagonal(d2)
    (; K0, K1, K2, M0, M1, M2, L1, L2, hp)
end

# full-strand k->omega dispersion (no contact -> 7 uncoupled beams, 42 branches).
function strand_dispersion(p::StrandParams, ks; A = assemble_strand(p))
    n = 42
    W = Matrix{Float64}(undef, length(ks), n)
    for (ik, k) in enumerate(ks)
        K = Hermitian(A.K0 .+ im*k .* (A.L1*A.K1) .+ (k^2) .* (A.L2*A.K2))
        M = Hermitian(A.M0 .+ im*k .* (A.L1*A.M1) .+ (k^2) .* (A.L2*A.M2))
        W[ik,:] = sqrt.(clamp.(sort(real.(eigen(K, M).values)), 0, Inf))
    end
    (; ks = collect(ks), omega = W)
end

function validate_strand_nocontact(; p::StrandParams = StrandParams())
    d = strand_dispersion(p, range(1.0, 300.0; length = 20))
    nreal = count(isfinite, d.omega[1,:])
    @printf("7-beam assembly (no contact): %d/42 real modes at k=%.1f\n", nreal, d.ks[1])
    @printf("  central rotating-frame tau R0 = %.6f; peripheral kappa R0 = %.6f\n",
            central_tau(p)*p.R0, helix_params(p).kappa*p.R0)
    return d
end

# ------------------------------------------------------- contact coupling (C)
# strain-displacement E matrices (Eq. 8, 9), 3x6, for b = (0, kappa, tau).
function E_matrices(kappa, tau)
    k, t = kappa, tau
    Ee0 = [0.0 -t   k   0.0 -1.0 0.0;
           t   0.0 0.0 1.0 0.0 0.0;
          -k   0.0 0.0 0.0 0.0 0.0]
    Ee1 = [1.0 0 0 0 0 0; 0 1 0 0 0 0; 0 0 1 0 0 0]
    Er0 = [0.0 0 0 0.0 -t   k;
           0.0 0 0 t   0.0 0.0;
           0.0 0 0 -k  0.0 0.0]
    Er1 = [0.0 0 0 1 0 0; 0 0 0 0 1 0; 0 0 0 0 0 1]
    (Ee0, Ee1, Er0, Er1)
end

# augmented kinematic matrices (4x6) at contact point (x1,x2): standard Timoshenko
# (Eq. 7) + Poisson warping (Eq. 15, 16), with the inclination row (Eq. 30).
function U_augmented(R, kappa, tau, x1, x2, nu)
    a = (2R^2 - 3*(x1^2+x2^2))/(7R^2)                       # alpha (Eq. 15)
    UT0 = [1.0 0 0 0 0 -x2; 0 1 0 0 0 x1; 0 0 1 x2 -x1 0]   # Eq. 7
    Ve  = [0.0 0 -nu*x1; 0 0 -nu*x2; a*x1 a*x2 0]           # Eq. 15
    Vr  = [-nu*x1*x2 (nu/2)*(x1^2-x2^2) 0; (nu/2)*(x1^2-x2^2) nu*x1*x2 0; 0 0 0]  # Eq. 16
    Ee0, Ee1, Er0, Er1 = E_matrices(kappa, tau)
    aug(U, dT) = vcat(U, [0.0 0 0 0 0 dT])                  # Eq. 30
    (; UT0 = aug(UT0, 1.0),
       Ue0 = aug(Ve*Ee0, 0.0), Ue1 = aug(Ve*Ee1, 0.0),
       Ur0 = aug(Vr*Er0, 0.0), Ur1 = aug(Vr*Er1, 0.0))
end

# 24x24 global compliance C (Eq. 26 / D.4).  order per contact: (normal, tangential,
# axial, rolling).  farfield=false -> block diagonal (local only, Fig. F.1d case).
function global_compliance(p::StrandParams, a; farfield::Bool = true)
    Rj = p.ratio*p.R0
    reorder = [2,1,3,4]                                      # (x,y,z,a) -> (normal=y, tang=x, axial, roll)
    Cc = local_compliance(p.R0, a, p; beam=true)[reorder, reorder]
    Cp = local_compliance(Rj,  a, p; beam=true)[reorder, reorder]
    C = zeros(24,24)
    for i in 1:6
        C[4i-3:4i, 4i-3:4i] .= Cc .+ Cp
    end
    if farfield
        for i in 1:6, j in 1:6
            i == j && continue
            th = (i-j)*pi/3                                  # source j -> evaluation i
            C[4i-3:4i, 4j-3:4j] .= farfield_compliance(th, p; beam=true)[reorder, reorder]
        end
    end
    isapprox(C, C'; rtol=1e-12, atol=0.0) ||
        error("The assembled contact compliance violates Maxwell-Betti reciprocity.")
    C
end

# kinematic transforms D0, D1 (Eq. 27-29): 24x42.  D0 = D_T0+D_e0+D_rot0, D1 = D_e1+D_rot1.
function contact_transforms(p::StrandParams)
    hp = helix_params(p); Rj = p.ratio*p.R0
    D0 = zeros(24,42); D1 = zeros(24,42)
    Up = U_augmented(Rj, hp.kappa, hp.tau, -Rj, 0.0, p.nu)
    tau0 = central_tau(p)
    for j in 1:6
        beta = (j-1)*pi/3
        Rcj = Rhat(p.R0, hp.L, beta)                         # central contact frame (Eq. A.2)
        Rpj = Rhat(p.R0+Rj, hp.L, beta)                      # peripheral frame (Rh = R0+Rj)
        Uc = U_augmented(p.R0, 0.0, tau0,
                         p.R0*cos(beta), p.R0*sin(beta), p.nu)
        rows = 4j-3:4j
        D0[rows, 1:6]        .=  Rcj' * (Uc.UT0 .+ Uc.Ue0 .+ Uc.Ur0)      # central
        D0[rows, 6j+1:6j+6]  .= -Rcj' * Rpj * (Up.UT0 .+ Up.Ue0 .+ Up.Ur0) # peripheral j
        D1[rows, 1:6]        .=  Rcj' * (Uc.Ue1 .+ Uc.Ur1)
        D1[rows, 6j+1:6j+6]  .= -Rcj' * Rpj * (Up.Ue1 .+ Up.Ur1)
    end
    (D0, D1)
end

# full strand K/M with contact.  a = contact half-width (Kondylidis 5.1: 3.6e-2 mm).
function assemble_strand_contact(p::StrandParams; a::Float64 = 3.6e-5, farfield::Bool = true)
    A = assemble_strand(p)
    D0, D1 = contact_transforms(p)
    C = Symmetric(global_compliance(p, a; farfield=farfield))

    # Convert the s derivative of each beam to the common axial coordinate z
    # before forming the contact energy.
    D1z = D1*A.L1
    CD0 = C \ D0
    CD1 = C \ D1z
    K0c = D0'*CD0
    K1c = D0'*CD1 .- D1z'*CD0
    K2c = D1z'*CD1

    K0s = A.K0
    K1s = A.L1*A.K1
    K2s = A.L2*A.K2
    M0 = A.M0
    M1 = A.L1*A.M1
    M2 = A.L2*A.M2

    (; K0 = K0s .+ K0c, K1 = K1s .+ K1c, K2 = K2s .+ K2c,
       K0strain = K0s, K1strain = K1s, K2strain = K2s,
       K0contact = K0c, K1contact = K1c, K2contact = K2c,
       M0, M1, M2, hp = A.hp, C = Matrix(C), D0, D1z)
end

# dispersion (omega, energy velocity) over a k range for the full contact model.
function contact_dispersion(p::StrandParams, ks; a = 3.6e-5, farfield = true)
    A = assemble_strand_contact(p; a=a, farfield=farfield)
    n = 42
    W = fill(NaN, length(ks), n)
    Ve = fill(NaN, length(ks), n)
    Econtact = fill(NaN, length(ks), n)
    for (ik, k) in enumerate(ks)
        Kstrain = A.K0strain .+ im*k .* A.K1strain .+ (k^2) .* A.K2strain
        Kcontact = A.K0contact .+ im*k .* A.K1contact .+ (k^2) .* A.K2contact
        K = Hermitian(Kstrain .+ Kcontact)
        M = Hermitian(A.M0 .+ im*k .* A.M1 .+ (k^2) .* A.M2)
        dK = im .* A.K1 .+ (2k) .* A.K2
        dM = im .* A.M1 .+ (2k) .* A.M2
        F = eigen(K, M)
        for j in 1:n
            w2 = real(F.values[j]); w2 <= 0 && continue
            w = sqrt(w2); phi = F.vectors[:,j]
            W[ik,j] = w
            Ve[ik,j] = real(dot(phi, (dK .- w2 .* dM)*phi)) /
                       (2w*real(dot(phi, M*phi)))
            etot = real(dot(phi, K*phi))
            econtact = real(dot(phi, Kcontact*phi))
            Econtact[ik,j] = clamp(econtact/etot, 0.0, 1.0)
        end
    end
    (; ks = collect(ks), omega = W, ve = Ve,
       contact_fraction = Econtact, model = A)
end

# --------------------------------------------------------------- validation
function validate_contact_model(; p::StrandParams = StrandParams(),
                                  a::Float64 = 3.6e-5,
                                  farfield::Bool = true)
    A = assemble_strand_contact(p; a=a, farfield=farfield)
    compliance_symmetry = norm(A.C - A.C')/norm(A.C)
    compliance_min_eigenvalue = eigmin(Symmetric(A.C))

    k = 1/p.R0
    K = A.K0 .+ im*k .* A.K1 .+ k^2 .* A.K2
    M = A.M0 .+ im*k .* A.M1 .+ k^2 .* A.M2
    stiffness_hermiticity = norm(K - K')/norm(K)
    mass_hermiticity = norm(M - M')/norm(M)

    lambda0 = real.(eigen(Hermitian(A.K0), Hermitian(A.M0)).values)
    cutoff = sqrt.(max.(lambda0, 0.0)) .* p.R0 ./ cs_of(p)
    displayed = cutoff[cutoff .<= 2.2]

    @printf("contact compliance: symmetry %.3e, min eigenvalue %.3e\n",
            compliance_symmetry, compliance_min_eigenvalue)
    @printf("dynamic matrices at kR0=1: K Hermiticity %.3e, M Hermiticity %.3e\n",
            stiffness_hermiticity, mass_hermiticity)
    @printf("Fig. 4 cutoff modes in 0 <= omega R0/cs <= 2.2: %d/42\n",
            length(displayed))
    @printf("normalized cutoffs: %s\n",
            join((@sprintf("%.4f", value) for value in displayed), ", "))

    compliance_symmetry <= 1e-12 ||
        error("The contact compliance is not reciprocal.")
    compliance_min_eigenvalue > 0 ||
        error("The contact compliance is not positive definite.")
    max(stiffness_hermiticity, mass_hermiticity) <= 1e-12 ||
        error("The dynamic matrices are not Hermitian.")
    length(displayed) == 40 ||
        error("Figure 4 must contain exactly 40 of the 42 cutoff modes.")

    article_groups = (
        (1:10,  0.00, 0.05),
        (11:15, 0.28, 0.36),
        (16:19, 0.37, 0.45),
        (20:21, 0.52, 0.60),
        (22:24, 0.63, 0.72),
        (25:25, 0.84, 0.92),
        (26:27, 1.00, 1.18),
        (28:28, 1.48, 1.60),
        (29:36, 1.85, 1.95),
        (37:40, 1.95, 2.08),
    )
    for (indices, lower, upper) in article_groups
        values = cutoff[indices]
        all((lower .<= values) .& (values .<= upper)) ||
            error("A Figure 4 cutoff group lies outside the article band.")
    end

    (; compliance_symmetry, compliance_min_eigenvalue,
       stiffness_hermiticity, mass_hermiticity, cutoff)
end

function validate_energy_velocity(; p::StrandParams = StrandParams(),
                                    normalized_k::Float64 = 0.73,
                                    normalized_step::Float64 = 1e-5)
    model = assemble_strand_contact(p)
    k = normalized_k/p.R0
    h = normalized_step/p.R0

    function omega_at(wavenumber)
        K = Hermitian(model.K0 .+ im*wavenumber .* model.K1 .+
                      wavenumber^2 .* model.K2)
        M = Hermitian(model.M0 .+ im*wavenumber .* model.M1 .+
                      wavenumber^2 .* model.M2)
        sqrt.(max.(real.(eigen(K, M).values), 0.0))
    end

    finite_difference = (omega_at(k+h) .- omega_at(k-h)) ./ (2h)
    analytic = vec(contact_dispersion(p, [k]).ve)
    valid = isfinite.(analytic) .& isfinite.(finite_difference)
    errors = abs.(analytic[valid] .- finite_difference[valid]) ./ cs_of(p)
    rms_error = sqrt(sum(abs2, errors)/length(errors))
    max_error = maximum(errors)

    @printf("energy velocity finite difference at kR0=%.2f: RMS %.3e cs, max %.3e cs\n",
            normalized_k, rms_error, max_error)
    max_error <= 1e-6 ||
        error("The analytical energy velocity fails its finite-difference check.")

    (; rms_error, max_error)
end

# -------------------------------------------------------------- Figure 4 plot
function plot_fig4(; p::StrandParams = StrandParams(), a = 3.6e-5, farfield = true,
                     nk = 400, savepath = joinpath(@__DIR__, "figure", "beam_spring_fig4.png"))
    cs = cs_of(p)
    ks = range(1e-5/p.R0, 2.0/p.R0; length = nk)
    d = contact_dispersion(p, ks; a=a, farfield=farfield)
    Om = Float64[]; V = Float64[]; Ec = Float64[]
    for ik in 1:length(ks), j in 1:42
        w = d.omega[ik,j]; ve = d.ve[ik,j]; ec = d.contact_fraction[ik,j]
        (isfinite(w) && isfinite(ve) && isfinite(ec) &&
         0 <= w*p.R0/cs <= 2.2 && 0 <= ve/cs <= 1.7) || continue
        push!(Om, w*p.R0/cs); push!(V, ve/cs); push!(Ec, ec)
    end
    fig = CairoMakie.Figure(size=(940,500), fontsize=13)
    ax = CairoMakie.Axis(fig[1,1]; xlabel = L"\Omega = \omega R_0 / c_s", ylabel = L"v_e / c_s",
                         title = "Seven-wire strand - beam-spring model")
    plt = CairoMakie.scatter!(ax, Om, V; markersize=3.2, color=Ec,
                              colorrange=(0.0, 1.0), colormap=:coolwarm)
    CairoMakie.xlims!(ax, 0, 2.2); CairoMakie.ylims!(ax, 0, 1.7)
    CairoMakie.Colorbar(fig[1,2], plt;
                        label=L"E_{\mathrm{contact}} / E_{\mathrm{tot}}")
    mkpath(dirname(savepath)); CairoMakie.save(savepath, fig)
    println("saved ", savepath, "  (", length(Om), " points)")
    (; d, fig)
end

# ============================================== WFEM (alvaro) dispersion
# Solve the beam-spring dispersion with the WFEM omega->k alvaro formulation:
# wrap the 42-DOF axial operator A(k) = A0 + ik*A1 + k^2*A2 (A1,A2 already carry
# the L1/L2 helical factors, in the z coordinate) over one linear axial cell, then
# call PeriodicStructures.compute_dispersion(method = :alvaro_sparse) -- the same
# omega->k solver used for the FE reference. Complements contact_dispersion (SAFE).

_real_cell(A, name) = (r = norm(imag.(A)) / max(norm(A), eps()); r <= 1.0e-12 ||
    error("$name has a non-negligible imaginary part: $r"); Matrix{Float64}(real.(A)))

# Helical L1 factor (d/ds = (L/l) d/dz) as a 42x42 diagonal, per Eq. (B.5).
function axial_L1(p::StrandParams)
    hp = helix_params(p)
    d = ones(42)
    for j in 1:6; d[6j+1:6j+6] .= hp.Ll; end
    Diagonal(d)
end

# H (Eq. 21): eta = (epsilon, kappa) = H phi + phi,s. S = element material stiffness.
function beam_H_and_S(R, kappa, tau, p::StrandParams)
    (; A, I, J) = section(R)
    Ee0, _, Er0, _ = E_matrices(kappa, tau)
    mu = mu_of(p)
    H = vcat(Ee0, Er0)                                       # 6x6
    S = Matrix(Diagonal([p.gamma*mu*A, p.gamma*mu*A, p.E*A, p.E*I, p.E*I, 2*mu*I]))
    (H, S)
end

# Gauss-Legendre nodes/weights on [-1,1] (Golub-Welsch).
function gauss_legendre(n::Int)
    F = eigen(SymTridiagonal(zeros(n), [k/sqrt(4k^2 - 1) for k in 1:n-1]))
    (F.values, 2 .* (F.vectors[1, :] .^ 2))
end

"""
    section_mass_integrals(R, kappa, tau, p) -> (M00, M01, M11)

Cross-section integrals rho*int_A U0'U0, U0'U1, U1'U1 dA, with
U0 = U_T0 + U_e0 + U_rot0 (Eqs. 7, 15, 16) and U1 = [V_e | V_rot].
They are the paper's M0 (B.4a), M1 = M01 - M01' (B.4b) and M2 (B.4c).
Exact: Gauss-Legendre in u = (r/R)^2 (polynomial integrand) and the trapezoidal
rule in theta (spectrally exact for a periodic integrand).
"""
function section_mass_integrals(R, kappa, tau, p::StrandParams; nr::Int = 8, nt::Int = 32)
    Ee0, _, Er0, _ = E_matrices(kappa, tau)
    xs, ws = gauss_legendre(nr)
    M00 = zeros(6, 6); M01 = zeros(6, 6); M11 = zeros(6, 6)
    for (xk, wk) in zip(xs, ws), j in 1:nt
        u = 0.5*(xk + 1); r = R*sqrt(u); th = 2pi*(j - 0.5)/nt
        w = (R^2/2) * (0.5*wk) * (2pi/nt)                     # dA = (R^2/2) du dtheta
        x1 = r*cos(th); x2 = r*sin(th)
        al = (2R^2 - 3*(x1^2 + x2^2))/(7R^2)
        UT0 = [1.0 0 0 0 0 -x2; 0 1 0 0 0 x1; 0 0 1 x2 -x1 0]           # Eq. 7
        Ve  = [0.0 0 -p.nu*x1; 0 0 -p.nu*x2; al*x1 al*x2 0]             # Eq. 15
        Vr  = [-p.nu*x1*x2 (p.nu/2)*(x1^2-x2^2) 0;
               (p.nu/2)*(x1^2-x2^2) p.nu*x1*x2 0; 0 0 0]                # Eq. 16
        U0 = UT0 .+ Ve*Ee0 .+ Vr*Er0; U1 = hcat(Ve, Vr)
        M00 .+= w .* (U0'*U0); M01 .+= w .* (U0'*U1); M11 .+= w .* (U1'*U1)
    end
    (p.rho .* M00, p.rho .* M01, p.rho .* M11)
end

# Mass cross-term P = rho * int_A U0' U1 dA.
# The SAFE operator only carries M1 = P - P'; a finite element needs P itself.
beam_mass_cross(R, kappa, tau, p::StrandParams; kwargs...) =
    section_mass_integrals(R, kappa, tau, p; kwargs...)[2]

# Full first-gradient operators of the strand, in the z coordinate:
#   strain/contact energy = (A) phi'phi + (B) phi'phi,z + (B') phi,z'phi + (D) phi,z'phi,z
# Only B - B' (= K1) survives in the SAFE operator; the lattice element needs B.
function strand_gradient_operators(p::StrandParams; a = 3.6e-5, farfield = true)
    m = assemble_strand_contact(p; a = Float64(a), farfield = farfield)
    hp = helix_params(p)
    Rj = p.ratio * p.R0
    L1 = axial_L1(p)

    HS = zeros(42, 42)
    PM = zeros(42, 42)

    for b in 0:6
        R, kap, tau = b == 0 ?
            (p.R0, 0.0, central_tau(p)) :
            (Rj, hp.kappa, hp.tau)

        H, S = beam_H_and_S(R, kap, tau, p)
        rows = 6b + 1:6b + 6

        HS[rows, rows] .= H' * S
        PM[rows, rows] .= beam_mass_cross(R, kap, tau, p)
    end

    Bstrain = HS * L1
    Bcontact = m.D0' * (m.C \ m.D1z)

    # The global assembly uses ComplexF64 containers even when the
    # imaginary part is numerically zero. A genuine spatial WFEM cell
    # must contain real, k-independent finite-element matrices.
    Aop  = _real_cell(m.K0, "A")
    Bop  = _real_cell(Bstrain .+ Bcontact, "B")
    Dop  = _real_cell(m.K2, "D")
    M0op = _real_cell(m.M0, "M0")
    Pop  = _real_cell(PM * L1, "P")
    M2op = _real_cell(m.M2, "M2")

    (; A = Aop, B = Bop, D = Dop,
       M0 = M0op, P = Pop, M2 = M2op, model = m)
end

# Two-node linear finite element (length Le) of an energy
#   A phi'phi + B phi'phi,z + B' phi,z'phi + D phi,z'phi,z
# Real, k-independent, with left node DOFs first and right node DOFs second.
function lattice_element(A, B, D, Le::Real)
    Le > 0 || error("element length must be positive")
    n = size(A, 1)
    Bs = 0.5 .* (B .+ transpose(B)); Ba = 0.5 .* (B .- transpose(B))
    E = zeros(2n, 2n)
    E[1:n, 1:n]         .= (Le/3) .* A .- Bs .+ D ./ Le
    E[1:n, n+1:2n]      .= (Le/6) .* A .+ Ba .- D ./ Le
    E[n+1:2n, 1:n]      .= (Le/6) .* A .- Ba .- D ./ Le
    E[n+1:2n, n+1:2n]   .= (Le/3) .* A .+ Bs .+ D ./ Le
    0.5 .* (E .+ transpose(E))
end

"""
    beam_spring_lattice_cell(p; a, farfield, cell_length, n_elem)

Genuine WFEM lattice cell of the seven-wire beam-spring model: the strand segment
is discretised into `n_elem` axial beam+spring finite elements, giving real,
k-independent `K`/`M` with actual left (z=0) and right (z=L) node DOF sets.
The wave dependence comes only from the Bloch pairing u_R = lambda u_L, NOT from a
SAFE operator: this is the WFEM construction, not a wrapped k-dependent operator.
"""
function beam_spring_lattice_cell(p::StrandParams = StrandParams(); a = 3.6e-5,
                                  farfield = true, cell_length = 1.0e-4, n_elem::Int = 1)
    n_elem >= 1 || error("n_elem must be >= 1")
    op = strand_gradient_operators(p; a = a, farfield = farfield)
    n = 42; Le = Float64(cell_length)/n_elem
    Ke = lattice_element(op.A, op.B, op.D, Le)
    Me = lattice_element(op.M0, op.P, op.M2, Le)
    ndof = n*(n_elem + 1)
    K = zeros(ndof, ndof); M = zeros(ndof, ndof)
    for e in 1:n_elem                                        # chain of elements
        r = n*(e - 1) + 1 : n*(e + 1)
        K[r, r] .+= Ke; M[r, r] .+= Me
    end
    dofL = collect(1:n)                                      # nodes at z = 0
    dofR = collect(ndof - n + 1:ndof)                        # nodes at z = L
    dofI = collect(n + 1:ndof - n)                           # interior nodes
    master = vcat(dofL, dofR)
    Ks = sparse(K); Ms = sparse(M)
    params = (a = p.R0, L = Float64(cell_length), cs = cs_of(p), E = p.E, nu = p.nu,
              rho = p.rho, n_left = n, n_right = n, n_internal = length(dofI))
    (K = Ks, M = Ms, dofL = dofL, dofR = dofR, dofI = dofI, master = master,
     KMM = Ks[master, master], MMM = Ms[master, master],
     KMI = Ks[master, dofI], KIM = Ks[dofI, master], KII = Ks[dofI, dofI],
     MMI = Ms[master, dofI], MIM = Ms[dofI, master], MII = Ms[dofI, dofI],
     KII_factor = isempty(dofI) ? nothing : factorize(Matrix(Ks[dofI, dofI])),
     params = params, operators = op)
end

# Common call to the PeriodicStructures omega -> k solver.
function solve_wfem_cell(cell;
                         Omega_min = 1.0e-3,
                         Omega_max = 2.2,
                         n_freq::Int = 200,
                         nev::Int = 80)
    compute_dispersion(
        cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        method = :alvaro_sparse,
        nev = min(nev, 2 * length(cell.dofL) - 2),
        partial_solver = :auto,
        vg_method = :energy,
        tol_unit = 5.0e-2,
        attn_max = 1.0e-3,
        kL_min = 1.0e-8,
        tol = 1.0e-8,
        restarts = 120,
    )
end

# WFEM (alvaro, omega -> k) dispersion from the genuine lattice cell.
function wfem_dispersion(p::StrandParams = StrandParams();
                         a = 3.6e-5,
                         farfield = true,
                         cell_length = 1.0e-4,
                         n_elem::Int = 1,
                         Omega_min = 1.0e-3,
                         Omega_max = 2.2,
                         n_freq = 200,
                         nev = 80)
    cell = beam_spring_lattice_cell(
        p;
        a = a,
        farfield = farfield,
        cell_length = cell_length,
        n_elem = n_elem,
    )

    solve_wfem_cell(
        cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        nev = nev,
    )
end

# Extract finite WFEM points in the normalized coordinates used by the paper.
function wfem_normalized_points(dispersion;
                                Omega_min::Real,
                                Omega_max::Real,
                                kR0_max::Real,
                                velocity_max::Real)
    Omega = vec(Float64.(dispersion.Omega))
    phase_velocity = vec(Float64.(dispersion.vp))
    energy_velocity = vec(Float64.(dispersion.vg))

    # vp/cs = Omega/(kR0), hence kR0 = Omega/(vp/cs).
    kR0 = Omega ./ phase_velocity

    valid =
        isfinite.(Omega) .&
        isfinite.(phase_velocity) .&
        isfinite.(energy_velocity) .&
        isfinite.(kR0) .&
        (phase_velocity .> eps(Float64)) .&
        (Omega .>= Omega_min) .&
        (Omega .<= Omega_max) .&
        (kR0 .>= 0.0) .&
        (kR0 .<= kR0_max) .&
        (energy_velocity .>= 0.0) .&
        (energy_velocity .<= velocity_max)

    (
        Omega = Omega[valid],
        kR0 = kR0[valid],
        velocity = energy_velocity[valid],
        phase_velocity = phase_velocity[valid],
    )
end

# Extract finite points from the direct k -> omega reference.
function safe_normalized_points(dispersion,
                                normalized_k,
                                p::StrandParams;
                                Omega_min::Real,
                                Omega_max::Real,
                                kR0_max::Real,
                                velocity_max::Real)
    cs = cs_of(p)

    Omega = vec(dispersion.omega .* (p.R0 / cs))
    velocity = vec(dispersion.ve ./ cs)

    # Julia's vec stacks complete columns, i.e. one complete mode branch
    # after another. The normalized-k vector must follow the same layout.
    kR0 = repeat(
        collect(Float64, normalized_k);
        outer = size(dispersion.omega, 2),
    )

    valid =
        isfinite.(Omega) .&
        isfinite.(velocity) .&
        (Omega .>= Omega_min) .&
        (Omega .<= Omega_max) .&
        (kR0 .>= 0.0) .&
        (kR0 .<= kR0_max) .&
        (velocity .>= 0.0) .&
        (velocity .<= velocity_max)

    (
        Omega = Omega[valid],
        kR0 = kR0[valid],
        velocity = velocity[valid],
    )
end

"""
    compare_safe_wfem(; kwargs...)

Run and compare:

1. the direct k -> omega beam-spring reference;
2. the genuine one-element WFEM lattice cell;
3. the measured computation times after an optional Julia warm-up.

The validated cell uses `n_elem = 1`:
- two boundary sections;
- 42 DOF per section;
- 84 DOF before Bloch;
- 42 DOF after Bloch.
"""
function compare_safe_wfem(;
        p::StrandParams = StrandParams(),
        a::Float64 = 3.6e-5,
        farfield::Bool = true,
        cell_length::Float64 = 1.0e-4,
        n_elem::Int = 1,
        Omega_min::Float64 = 1.0e-3,
        Omega_max::Float64 = 2.2,
        kR0_max::Float64 = 2.0,
        velocity_max::Float64 = 1.7,
        n_k::Int = 300,
        n_freq::Int = 200,
        nev::Int = 80,
        warmup::Bool = true,
        savepath::AbstractString =
            joinpath(@__DIR__, "figure", "wfem_vs_safe_timing.png"))

    # This comparison is intentionally restricted to the validated cell.
    n_elem == 1 ||
        error("The validated beam-spring WFEM comparison requires n_elem = 1.")

    normalized_k = collect(range(
        1.0e-5,
        kR0_max;
        length = n_k,
    ))
    ks = normalized_k ./ p.R0

    # Optional warm-up: exclude most first-call JIT compilation
    # from the reported timings.
    if warmup
        contact_dispersion(
            p,
            ks;
            a = a,
            farfield = farfield,
        )

        warm_cell = beam_spring_lattice_cell(
            p;
            a = a,
            farfield = farfield,
            cell_length = cell_length,
            n_elem = n_elem,
        )

        solve_wfem_cell(
            warm_cell;
            Omega_min = Omega_min,
            Omega_max = Omega_max,
            n_freq = n_freq,
            nev = nev,
        )

        GC.gc()
    end

    # Timed direct k -> omega reference.
    safe_timed = @timed contact_dispersion(
        p,
        ks;
        a = a,
        farfield = farfield,
    )
    safe = safe_timed.value

    GC.gc()

    # Timed WFEM assembly and omega -> k solve.
    assembly_timed = @timed beam_spring_lattice_cell(
        p;
        a = a,
        farfield = farfield,
        cell_length = cell_length,
        n_elem = n_elem,
    )
    cell = assembly_timed.value

    solve_timed = @timed solve_wfem_cell(
        cell;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        n_freq = n_freq,
        nev = nev,
    )
    wfem = solve_timed.value

    safe_time = safe_timed.time
    wfem_assembly_time = assembly_timed.time
    wfem_solve_time = solve_timed.time
    wfem_total_time = wfem_assembly_time + wfem_solve_time

    safe_time_per_sample = safe_time / n_k
    wfem_time_per_sample = wfem_total_time / n_freq

    wfem_over_safe = wfem_total_time / max(safe_time, eps(Float64))
    safe_over_wfem = safe_time / max(wfem_total_time, eps(Float64))

    safe_points = safe_normalized_points(
        safe,
        normalized_k,
        p;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        kR0_max = kR0_max,
        velocity_max = velocity_max,
    )

    wfem_points = wfem_normalized_points(
        wfem;
        Omega_min = Omega_min,
        Omega_max = Omega_max,
        kR0_max = kR0_max,
        velocity_max = velocity_max,
    )

    # Figure: dispersion, energy velocity and computation time.
    figure = Figure(size = (1680, 570), fontsize = 13)

    dispersion_axis = Axis(
        figure[1, 1];
        xlabel = L"kR_0",
        ylabel = L"\Omega = \omega R_0/c_s",
        title = "Dispersion",
    )

    velocity_axis = Axis(
        figure[1, 2];
        xlabel = L"\Omega = \omega R_0/c_s",
        ylabel = L"v_e/c_s",
        title = "Vitesse d'énergie",
    )

    timing_axis = Axis(
        figure[1, 3];
        xlabel = "Méthode",
        ylabel = "Temps total (s)",
        title = "Temps de calcul",
        xticks = ([1, 2], ["Direct k → ω", "WFEM ω → k"]),
    )

    scatter!(
        dispersion_axis,
        safe_points.kR0,
        safe_points.Omega;
        markersize = 2.4,
        label = "Direct k → ω",
    )

    scatter!(
        dispersion_axis,
        wfem_points.kR0,
        wfem_points.Omega;
        markersize = 4.2,
        marker = :xcross,
        label = "WFEM, n_elem = 1",
    )

    scatter!(
        velocity_axis,
        safe_points.Omega,
        safe_points.velocity;
        markersize = 2.4,
        label = "Direct k → ω",
    )

    scatter!(
        velocity_axis,
        wfem_points.Omega,
        wfem_points.velocity;
        markersize = 4.2,
        marker = :xcross,
        label = "WFEM, n_elem = 1",
    )

    timing_values = [safe_time, wfem_total_time]
    barplot!(timing_axis, [1, 2], timing_values)

    timing_top = max(maximum(timing_values), eps(Float64))
    for (xpos, value) in zip((1, 2), timing_values)
        text!(
            timing_axis,
            xpos,
            value;
            text = @sprintf("%.4f s", value),
            align = (:center, :bottom),
            offset = (0, 5),
        )
    end

    text!(
        timing_axis,
        2,
        0.50 * timing_top;
        text =
            @sprintf("assemblage : %.4f s\nrésolution : %.4f s",
                     wfem_assembly_time,
                     wfem_solve_time),
        align = (:center, :center),
    )

    xlims!(dispersion_axis, 0.0, kR0_max)
    ylims!(dispersion_axis, Omega_min, Omega_max)

    xlims!(velocity_axis, Omega_min, Omega_max)
    ylims!(velocity_axis, 0.0, velocity_max)

    ylims!(timing_axis, 0.0, 1.22 * timing_top)

    axislegend(dispersion_axis; position = :rb)
    axislegend(velocity_axis; position = :rb)

    Label(
        figure[0, 1:3],
        "Cellule WFEM validée : 1 élément, 2 sections, 84 DDL avant Bloch — " *
        "comparaison sur $(n_k) valeurs de k et $(n_freq) fréquences",
        fontsize = 16,
    )

    mkpath(dirname(savepath))
    save(savepath, figure)

    # Console report.
    println()
    println("============================================================")
    println("COMPARAISON DES TEMPS DE CALCUL")
    println("============================================================")
    @printf("Direct k -> omega : %.6f s pour %d valeurs de k\n",
            safe_time, n_k)
    @printf("                   %.6e s par valeur de k\n",
            safe_time_per_sample)
    @printf("WFEM assemblage   : %.6f s\n", wfem_assembly_time)
    @printf("WFEM resolution   : %.6f s pour %d frequences\n",
            wfem_solve_time, n_freq)
    @printf("WFEM total        : %.6f s\n", wfem_total_time)
    @printf("                   %.6e s par frequence\n",
            wfem_time_per_sample)
    @printf("WFEM / direct     : %.4f\n", wfem_over_safe)
    @printf("Direct / WFEM     : %.4f\n", safe_over_wfem)
    println("Warm-up Julia     : ", warmup ? "oui" : "non")
    println("Figure enregistree: ", savepath)
    println("============================================================")

    display(figure)

    (
        figure = figure,
        safe = safe,
        wfem = wfem,
        cell = cell,
        points = (
            safe = safe_points,
            wfem = wfem_points,
        ),
        timings = (
            warmup = warmup,
            safe = safe_time,
            safe_per_sample = safe_time_per_sample,
            wfem_assembly = wfem_assembly_time,
            wfem_solve = wfem_solve_time,
            wfem_total = wfem_total_time,
            wfem_per_sample = wfem_time_per_sample,
            wfem_over_safe = wfem_over_safe,
            safe_over_wfem = safe_over_wfem,
        ),
    )
end

"""
    validate_section_mass(; p)

Check the cross-section mass integrals against the printed Appendix B.
`M0` (B.4a) and `M2` (B.4c) are reproduced by the quadrature, which validates
`U0`, `U1` and the rule itself; the printed `M1` (B.4b) then disagrees with
`P - P'` computed from those same fields, so B.4b is the odd one out and the
model uses the integrated value instead.
"""
function validate_section_mass(; p::StrandParams = StrandParams())
    rel(X, Y) = norm(X .- Y)/max(norm(Y), eps())
    hp = helix_params(p)
    println("cross-section mass integrals vs printed Appendix B:")
    for (name, R, kap, tau) in (("central", p.R0, 0.0, central_tau(p)),
                                ("periph.", p.ratio*p.R0, hp.kappa, hp.tau))
        (; A, I, J) = section(R)
        M00, M01, M11 = section_mass_integrals(R, kap, tau, p)
        bm = beam_matrices(R, kap, tau, p)
        printed = zeros(6, 6)                                  # Eq. (B.4b) as printed
        printed[1,3] = (I/98 - p.nu^2*J)*kap
        printed[1,5] = -I/98
        printed[2,4] =  I/98
        printed[4,6] =  I*R^2*kap*p.nu^2/3
        printed = p.rho .* (printed .- transpose(printed))
        @printf("    [%s] M0: %.2e   M2: %.2e   | model M1 == P-P': %.2e   printed B.4b vs P-P': %.2e\n",
                name, rel(M00, bm.M0), rel(M11, bm.M2),
                rel(bm.M1, M01 .- transpose(M01)), rel(printed, M01 .- transpose(M01)))
    end
end

# The lattice operators must reproduce the SAFE first-gradient terms:
# B - B' == K1 (stiffness) and P - P' == M1 (mass).
function validate_lattice_operators(; p::StrandParams = StrandParams(), a = 3.6e-5,
                                    farfield = true)
    op = strand_gradient_operators(p; a = a, farfield = farfield)
    rel(X, Y) = norm(X .- Y)/max(norm(Y), eps())
    eK = rel(op.B .- transpose(op.B), op.model.K1)
    eM = rel(op.P .- transpose(op.P), op.model.M1)
    println("lattice operators vs SAFE first-gradient terms:")
    @printf("    ||(B - B') - K1|| / ||K1|| = %.3e\n", eK)
    @printf("    ||(P - P') - M1|| / ||M1|| = %.3e\n", eM)
    @printf("    symmetric parts kept by the element (lost by the SAFE operator):\n")
    @printf("      ||sym(B)||/||B|| = %.3f   ||sym(P)||/||P|| = %.3f\n",
            norm(op.B .+ transpose(op.B))/(2*max(norm(op.B), eps())),
            norm(op.P .+ transpose(op.P))/(2*max(norm(op.P), eps())))
    (; eK, eM, op)
end

function main()
    validate_single_cylinder()
    println()

    validate_mora_contact_resonances()
    println()

    validate_strand_nocontact()
    println()

    validate_contact_model()
    println()

    validate_energy_velocity()
    println()

    validate_section_mass()
    println()

    validate_lattice_operators()
    println()

    plot_fig4()

    # Validated WFEM cell:
    # - one axial element;
    # - two sections;
    # - 42 DOF per section;
    # - 84 DOF before Bloch;
    # - 42 DOF after Bloch.
    compare_safe_wfem(
        cell_length = 1.0e-4,
        n_elem = 1,
        n_k = 300,
        n_freq = 200,
        nev = 80,
        warmup = true,
    )
end

# if abspath(PROGRAM_FILE) == @__FILE__
    main()
# end
