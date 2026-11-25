# =====================================================================
# Standalone SAFE (Semi-Analytical Finite Element) 2D solver
# reproducing the dispersion / energy-velocity figures of
#
#   F. Treyssede, L. Laguerre,
#   "Investigation of elastic modes propagating in multi-wire helical
#    waveguides", Journal of Sound and Vibration 329 (2010) 1702-1716.
#
# This implements the cross-section SAFE formulation written in a
# (possibly non-orthogonal) curvilinear coordinate system of constant
# curvature kappa and torsion tau (Eqs. 13-25 of the paper):
#
#   { K1 - w^2 M + i k (K2 - K2^T) + k^2 K3 } U = 0
#
# At fixed real wavenumber k the problem is a linear Hermitian
# generalized eigenproblem for w^2 (the simple approach used in the
# paper, "FE computations are held at fixed real wavenumbers k").
#
# Coordinate systems used:
#   * Cartesian / straight  : kappa = 0, tau = 0   (cylinder reference)
#   * Twisting  (s = Z)      : kappa = 0, tau = 2pi/L
#   * Helical (Frenet, s=arc): kappa = 4pi^2 R/l^2, tau = 2pi L/l^2
#
# Only Gmsh, CairoMakie, LinearAlgebra and StaticArrays are required.
# =====================================================================

using LinearAlgebra
using SparseArrays
using StaticArrays
using ArnoldiMethod
using Printf
import Gmsh: gmsh
import CairoMakie
const CM = CairoMakie

# ---------------------------------------------------------------------
# 1. Six-node (T6) triangle: shape functions and a degree-5 quadrature
#    Node order matches Gmsh: 3 vertices then 3 edge midpoints
#    (edges 1-2, 2-3, 3-1).
# ---------------------------------------------------------------------
function t6_shape(xi::Float64, eta::Float64)
    L1 = 1.0 - xi - eta
    L2 = xi
    L3 = eta
    N = SVector{6,Float64}(
        L1 * (2L1 - 1),
        L2 * (2L2 - 1),
        L3 * (2L3 - 1),
        4L1 * L2,
        4L2 * L3,
        4L3 * L1,
    )
    # derivatives wrt xi, eta
    dNxi = SVector{6,Float64}(
        -(4L1 - 1),
        4L2 - 1,
        0.0,
        4 * (L1 - L2),
        4L3,
        -4L3,
    )
    dNeta = SVector{6,Float64}(
        -(4L1 - 1),
        0.0,
        4L3 - 1,
        -4L2,
        4L2,
        4 * (L1 - L3),
    )
    return N, dNxi, dNeta
end

# 7-point, degree-5 symmetric rule on the reference triangle.
# Weights already scaled so that sum(weights) = 1/2 (reference area).
const T6_QPTS = SVector{7,SVector{2,Float64}}(
    SVector(1 / 3, 1 / 3),
    SVector(0.0597158717, 0.4701420641),
    SVector(0.4701420641, 0.0597158717),
    SVector(0.4701420641, 0.4701420641),
    SVector(0.7974269853, 0.1012865073),
    SVector(0.1012865073, 0.7974269853),
    SVector(0.1012865073, 0.1012865073),
)
const T6_QWTS = SVector{7,Float64}(
    0.5 * 0.225,
    0.5 * 0.1323941528,
    0.5 * 0.1323941528,
    0.5 * 0.1323941528,
    0.5 * 0.1259391805,
    0.5 * 0.1259391805,
    0.5 * 0.1259391805,
)

# ---------------------------------------------------------------------
# 2. Material matrix (isotropic, Eq. 20).
#    Voigt order: [nn, bb, tt, nb, nt, bt].
# ---------------------------------------------------------------------

function isotropic_C(E::Float64, nu::Float64)
    f = E / ((1 + nu) * (1 - 2nu))
    G = E / (2 * (1 + nu))
    C = zeros(6, 6)
    C[1, 1] = C[2, 2] = C[3, 3] = f * (1 - nu)
    C[1, 2] = C[2, 1] = f * nu
    C[1, 3] = C[3, 1] = f * nu
    C[2, 3] = C[3, 2] = f * nu
    C[4, 4] = C[5, 5] = C[6, 6] = G
    return C
end

# ---------------------------------------------------------------------
# 3. Strain-displacement operator built from the COVARIANT formulation
#    (Eqs. 15-17), then mapped to physical Serret-Frenet components via J.
#    This is used instead of the condensed Eq. (18) because the latter is
#    error-prone to transcribe: the covariant route keeps the tau^2
#    Christoffel terms (Gamma^1_33, Gamma^2_33) that make axisymmetric
#    L(0,n)/T(0,n) modes correctly invariant under twisting.
#    Returns 6x3 blocks Bxy, Bs (columns = u_n,u_b,u_t) in Voigt order
#    [enn, ebb, ett, 2enb, 2ent, 2ebt].
# ---------------------------------------------------------------------
function node_B(kappa::Float64, tau::Float64, x::Float64, y::Float64,
                        N::Float64, gx::Float64, gy::Float64)
    g = 1.0 + kappa * x
    J = @SMatrix [1.0 0.0 -tau*y; 0.0 1.0 tau*x; 0.0 0.0 g]
    Jinv = inv(J)
    JinvT = transpose(Jinv)
    Jx = @SMatrix [0.0 0.0 0.0; 0.0 0.0 tau; 0.0 0.0 kappa]   # dJ/dx
    Jy = @SMatrix [0.0 0.0 -tau; 0.0 0.0 0.0; 0.0 0.0 0.0]    # dJ/dy

    # Christoffel symbols Gamma[k,i,j] (Eq. 8), symmetric in (i,j)
    Γ = zeros(MArray{Tuple{3,3,3},Float64})
    Γ[1,3,3] = -kappa*tau*y^2/g - kappa*g - tau^2*x
    Γ[2,3,3] = kappa*tau^2*x*y/g - tau^2*y
    Γ[3,3,3] = -kappa*tau*y/g
    Γ[1,1,3] = Γ[1,3,1] = kappa*tau*y/g
    Γ[1,2,3] = Γ[1,3,2] = -tau
    Γ[2,1,3] = Γ[2,3,1] = -kappa*tau*x/g + tau
    Γ[3,1,3] = Γ[3,3,1] = kappa/g

    Bxy = zeros(MMatrix{6,3,Float64}); Bs = zeros(MMatrix{6,3,Float64})
    voig = ((1,1),(2,2),(3,3),(1,2),(1,3),(2,3))
    fac  = (1.0,1.0,1.0,2.0,2.0,2.0)
    for d in 1:3
        ua  = SVector(d==1 ? N : 0.0, d==2 ? N : 0.0, d==3 ? N : 0.0)
        uax = SVector(d==1 ? gx : 0.0, d==2 ? gx : 0.0, d==3 ? gx : 0.0)
        uay = SVector(d==1 ? gy : 0.0, d==2 ? gy : 0.0, d==3 ? gy : 0.0)
        uc  = SVector(ntuple(i -> sum(J[a,i]*ua[a]  for a in 1:3), 3))
        ucx = SVector(ntuple(i -> sum(Jx[a,i]*ua[a] + J[a,i]*uax[a] for a in 1:3), 3))
        ucy = SVector(ntuple(i -> sum(Jy[a,i]*ua[a] + J[a,i]*uay[a] for a in 1:3), 3))
        D = (ucx, ucy, SVector(0.0,0.0,0.0))         # D_1, D_2, D_3(xy-part)=0
        exy = zeros(MMatrix{3,3,Float64}); es = zeros(MMatrix{3,3,Float64})
        for i in 1:3, j in 1:3
            s = 0.5*(D[j][i] + D[i][j])
            for k in 1:3
                s -= Γ[k,i,j]*uc[k]
            end
            exy[i,j] = s
            es[i,j] = 0.5*((j==3 ? uc[i] : 0.0) + (i==3 ? uc[j] : 0.0))
        end
        Pxy = JinvT * exy * Jinv
        Ps  = JinvT * es  * Jinv
        for (r,(i,j)) in enumerate(voig)
            Bxy[r,d] = fac[r]*Pxy[i,j]
            Bs[r,d]  = fac[r]*Ps[i,j]
        end
    end
    return SMatrix(Bxy), SMatrix(Bs)
end

# ---------------------------------------------------------------------
# 4. SAFE assembly.
#    coords : (nnode x 2) cross-section node coordinates (x = N, y = B)
#    conn   : (nel x 6)   T6 connectivity (1-based, Gmsh order)
#    Returns dense Hermitian-ready K1,K2,K3,M (size 3*nnode).
# ---------------------------------------------------------------------

function assemble_safe(coords::Matrix{Float64}, conn::Matrix{Int};
                       E::Float64, nu::Float64, rho::Float64,
                       kappa::Float64, tau::Float64)
    C = isotropic_C(E, nu)
    nnode = size(coords, 1)
    ndof = 3 * nnode
    nel = size(conn, 1)
    ntrip = nel * 18 * 18
    I_ = Vector{Int}(undef, ntrip); J_ = Vector{Int}(undef, ntrip)
    V1 = Vector{Float64}(undef, ntrip); V2 = similar(V1)
    V3 = similar(V1); VM = similar(V1)
    ptr = 0

    edofs = zeros(Int, 18)
    Bxy = zeros(6, 18)
    Bs = zeros(6, 18)
    Nmat = zeros(3, 18)

    for e in 1:nel
        nd = @view conn[e, :]
        xc = SVector{6,Float64}(ntuple(i -> coords[nd[i], 1], 6))
        yc = SVector{6,Float64}(ntuple(i -> coords[nd[i], 2], 6))
        @inbounds for i in 1:6
            edofs[3i-2] = 3 * nd[i] - 2
            edofs[3i-1] = 3 * nd[i] - 1
            edofs[3i]   = 3 * nd[i]
        end

        Ke1 = zeros(18, 18)
        Ke2 = zeros(18, 18)
        Ke3 = zeros(18, 18)
        Me = zeros(18, 18)

        for q in 1:7
            xi, eta = T6_QPTS[q][1], T6_QPTS[q][2]
            N, dNxi, dNeta = t6_shape(xi, eta)
            # geometric Jacobian (param -> physical)
            dxdxi = dot(xc, dNxi); dxdeta = dot(xc, dNeta)
            dydxi = dot(yc, dNxi); dydeta = dot(yc, dNeta)
            detJ = dxdxi * dydeta - dxdeta * dydxi
            invdet = 1.0 / detJ
            # physical derivatives
            x = dot(xc, N); y = dot(yc, N)

            fill!(Bxy, 0.0); fill!(Bs, 0.0); fill!(Nmat, 0.0)
            for a in 1:6
                gx = invdet * (dydeta * dNxi[a] - dydxi * dNeta[a])
                gy = invdet * (-dxdeta * dNxi[a] + dxdxi * dNeta[a])
                bxy, bs = node_B(kappa, tau, x, y, N[a], gx, gy)
                col = 3a - 2
                @inbounds for r in 1:6, c in 1:3
                    Bxy[r, col+c-1] = bxy[r, c]
                    Bs[r, col+c-1] = bs[r, c]
                end
                Nmat[1, col]   = N[a]
                Nmat[2, col+1] = N[a]
                Nmat[3, col+2] = N[a]
            end

            sqrtg = 1.0 + kappa * x          # sqrt(det metric) = 1 + kappa x
            w = T6_QWTS[q] * abs(detJ) * sqrtg
            CBxy = C * Bxy
            CBs = C * Bs
            Ke1 .+= w .* (Bxy' * CBxy)
            Ke2 .+= w .* (Bxy' * CBs)
            Ke3 .+= w .* (Bs' * CBs)
            Me  .+= (w * rho) .* (Nmat' * Nmat)
        end

        @inbounds for j in 1:18, i in 1:18
            ptr += 1
            I_[ptr] = edofs[i]; J_[ptr] = edofs[j]
            V1[ptr] = Ke1[i, j]; V2[ptr] = Ke2[i, j]
            V3[ptr] = Ke3[i, j]; VM[ptr] = Me[i, j]
        end
    end
    K1 = sparse(I_, J_, V1, ndof, ndof)
    K2 = sparse(I_, J_, V2, ndof, ndof)
    K3 = sparse(I_, J_, V3, ndof, ndof)
    M  = sparse(I_, J_, VM, ndof, ndof)
    return K1, K2, K3, M
end

# ---------------------------------------------------------------------
# 5. Meshing helpers (Gmsh, second order triangles).
# ---------------------------------------------------------------------

function gmsh_collect_t6()
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(2)

    ntags, ncoords, _ = gmsh.model.mesh.getNodes()
    nmax = Int(maximum(ntags))
    remap = zeros(Int, nmax)
    coords = zeros(length(ntags), 2)
    for i in eachindex(ntags)
        remap[Int(ntags[i])] = i
        coords[i, 1] = ncoords[3i-2]
        coords[i, 2] = ncoords[3i-1]
    end
    # element type 9 = 6-node second order triangle
    etypes, _, enodes = gmsh.model.mesh.getElements(2)
    conn = Matrix{Int}(undef, 0, 6)
    for (k, et) in enumerate(etypes)
        et == 9 || continue
        raw = enodes[k]
        nel = length(raw) ÷ 6
        conn = Matrix{Int}(undef, nel, 6)
        for e in 1:nel, j in 1:6
            conn[e, j] = remap[Int(raw[6*(e-1)+j])]
        end
    end
    # drop nodes not referenced by any element and renumber compactly
    used = falses(size(coords, 1))
    for e in 1:size(conn, 1), j in 1:6
        used[conn[e, j]] = true
    end
    newid = zeros(Int, size(coords, 1))
    keep = findall(used)
    for (i, old) in enumerate(keep)
        newid[old] = i
    end
    coords = coords[keep, :]
    for e in 1:size(conn, 1), j in 1:6
        conn[e, j] = newid[conn[e, j]]
    end
    return coords, conn
end

"Mesh a disk of radius `a` (centred at origin) with target size `h`."
function mesh_disk(a::Float64, h::Float64)
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("disk")
        geo = gmsh.model.geo
        c = geo.addPoint(0, 0, 0, h)
        p1 = geo.addPoint(a, 0, 0, h)
        p2 = geo.addPoint(0, a, 0, h)
        p3 = geo.addPoint(-a, 0, 0, h)
        p4 = geo.addPoint(0, -a, 0, h)
        arcs = [geo.addCircleArc(p1, c, p2), geo.addCircleArc(p2, c, p3),
                geo.addCircleArc(p3, c, p4), geo.addCircleArc(p4, c, p1)]
        loop = geo.addCurveLoop(arcs)
        geo.addPlaneSurface([loop])
        geo.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin", h)
        gmsh.option.setNumber("Mesh.MeshSizeMax", h)
        return gmsh_collect_t6()
    finally
        gmsh.finalize()
    end
end

"""
Mesh the Z=0 cross-section of a helical wire of circular radius `a`,
helix-centreline radius `R` and lay angle `phi` (rad), analysed in the
twisting coordinate system. Boundary follows Eq. (10) of the paper.
"""
function mesh_helical_section(a::Float64, R::Float64, phi::Float64, h::Float64;
                              theta0::Float64 = 0.0, nb::Int = 120)
    L = 2pi * R / tan(phi)
    l = hypot(L, 2pi * R)
    alpha = 4pi^2 * R / (l * L)
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("helical_section")
        geo = gmsh.model.geo
        pts = Int[]
        for q in 0:(nb-1)
            t = 2pi * q / nb
            ang = alpha * a * sin(t) + theta0
            X = (R + a * cos(t)) * cos(ang) - a * (L / l) * sin(t) * sin(ang)
            Y = (R + a * cos(t)) * sin(ang) + a * (L / l) * sin(t) * cos(ang)
            # Keep the section at its true location (centred near radius R from
            # the Z/twist axis): the twisting operator needs (x,y) relative to
            # the rotation axis, NOT to the wire centre.
            push!(pts, geo.addPoint(X, Y, 0, h))
        end
        spline = geo.addSpline(vcat(pts, pts[1]))
        loop = geo.addCurveLoop([spline])
        geo.addPlaneSurface([loop])
        geo.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin", h)
        gmsh.option.setNumber("Mesh.MeshSizeMax", h)
        return gmsh_collect_t6()
    finally
        gmsh.finalize()
    end
end

"""
Mesh the seven-wire strand cross-section: one core disk of radius `a` at the
origin surrounded by six disks of radius `b` whose centres sit on a circle of
radius `R = a + b`, at angles k*60 deg. The six core/peripheral tangency
points are shared geometry points, so meshing welds a single node there
(stick contact = displacement continuity at the six contact points). The
peripheral wires do not touch each other. `h` is the global size, `h_contact`
optionally refines the contact points.
"""
function mesh_seven_wire(a::Float64, b::Float64, h::Float64;
                         h_contact::Float64 = h)
    R = a + b
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("seven_wire")
        geo = gmsh.model.geo

        O = geo.addPoint(0, 0, 0, h)
        thetas = [k * pi / 3 for k in 0:5]
        # shared contact points (on core boundary, at radius a)
        Pc = [geo.addPoint(a*cos(th), a*sin(th), 0, h_contact) for th in thetas]

        # core boundary: six 60-degree arcs through the contact points
        core_arcs = [geo.addCircleArc(Pc[k], O, Pc[k % 6 + 1]) for k in 1:6]
        core_loop = geo.addCurveLoop(core_arcs)
        core_surf = geo.addPlaneSurface([core_loop])

        # peripheral disks
        periph_surfs = Int[]
        for (ki, th) in enumerate(thetas)
            cx = R * cos(th); cy = R * sin(th)
            Ck = geo.addPoint(cx, cy, 0, h)
            # four boundary points of the peripheral circle, relative to Ck;
            # j=0 points inward and coincides with the shared contact point.
            bp = Int[Pc[ki]]
            for j in 1:3
                beta = (th + pi) + j * pi/2
                push!(bp, geo.addPoint(cx + b*cos(beta), cy + b*sin(beta), 0, h))
            end
            arcs = [geo.addCircleArc(bp[j], Ck, bp[j % 4 + 1]) for j in 1:4]
            lp = geo.addCurveLoop(arcs)
            push!(periph_surfs, geo.addPlaneSurface([lp]))
        end
        geo.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin", min(h, h_contact))
        gmsh.option.setNumber("Mesh.MeshSizeMax", h)
        coords, conn = gmsh_collect_t6()
        # contact-point coordinates for diagnostics
        contacts = [(a*cos(th), a*sin(th)) for th in thetas]
        return coords, conn, contacts
    finally
        gmsh.finalize()
    end
end

# ---------------------------------------------------------------------
# 6. Dispersion sweep at fixed real wavenumbers.
# ---------------------------------------------------------------------

struct SafeModel
    K1::SparseMatrixCSC{Float64,Int}
    K2::SparseMatrixCSC{Float64,Int}
    K3::SparseMatrixCSC{Float64,Int}
    M::SparseMatrixCSC{Float64,Int}
    coords::Matrix{Float64}
    conn::Matrix{Int}
    a::Float64
    cs::Float64
    kappa::Float64
    tau::Float64
end

function build_model(coords, conn; E, nu, rho, a, kappa, tau)
    K1, K2, K3, M = assemble_safe(coords, conn; E=E, nu=nu, rho=rho,
                                  kappa=kappa, tau=tau)
    cs = sqrt(E / (2 * rho * (1 + nu)))
    return SafeModel(K1, K2, K3, M, coords, conn, a, cs, kappa, tau)
end

# Shift-invert linear operator OP = (A - sigma M)^{-1} M for ArnoldiMethod.
struct ShiftInvert{TF,TM}
    F::TF
    M::TM
    tmp::Vector{ComplexF64}
end
Base.size(S::ShiftInvert) = size(S.M)
Base.size(S::ShiftInvert, i) = size(S.M, i)
Base.eltype(::ShiftInvert) = ComplexF64
function LinearAlgebra.mul!(y::AbstractVector, S::ShiftInvert, x::AbstractVector)
    mul!(S.tmp, S.M, x)
    ldiv!(y, S.F, S.tmp)
    return y
end

"""
Solve the SAFE eigenproblem at a real wavenumber `k` (physical, 1/m).
Computes the `nev` modes of smallest omega^2 via shift-invert Arnoldi.
Returns (omega, eigenvectors) with omega real >= 0.
"""
function solve_at_k(m::SafeModel, k::Float64; nev::Int = 60,
                    sigma::Float64 = -1.0e-3, tol::Float64 = 1.0e-10)
    A = m.K1 .+ (im * k) .* (m.K2 .- transpose(m.K2)) .+ (k^2) .* m.K3
    Mc = ComplexF64.(m.M)
    n = size(A, 1)
    # shift relative to the problem scale (sigma given in units of (cs/a)^2)
    scale = (m.cs / m.a)^2
    sig = sigma * scale
    F = lu(A - sig .* Mc)
    S = ShiftInvert(F, Mc, Vector{ComplexF64}(undef, n))
    nev_eff = min(nev, n - 2)
    decomp, _ = partialschur(S; nev = nev_eff, tol = tol, which = :LM)
    θ, X = partialeigen(decomp)
    λ = sig .+ 1.0 ./ θ
    w2 = real.(λ)
    omega = [v > 0 ? sqrt(v) : 0.0 for v in w2]
    p = sortperm(omega)
    return omega[p], X[:, p]
end

"Energy velocity (m/s) for an eigenmode (omega, U). Eqs. (21),(23),(25)."
function energy_velocity(m::SafeModel, k::Float64, omega::Float64, U::AbstractVector)
    omega > 0 || return NaN
    P = transpose(m.K2) .+ (im * k) .* m.K3
    num = imag(dot(U, P * U))             # ∫ P·n  = (omega/2)*num
    den = omega * real(dot(U, m.M * U))   # ∫(Ek+Ep) = (omega^2/2)*Re(U*MU)
    return num / den
end

# ---------------------------------------------------------------------
# 7. Modeshape circumferential order m (for the F(m,n) labelling).
#    Uses the boundary-ring angular Fourier content of the section.
# ---------------------------------------------------------------------

function circumferential_order(m::SafeModel, U::AbstractVector; mmax::Int = 4)
    a = m.a
    thetas = Float64[]; ur = ComplexF64[]; ut = ComplexF64[]; uz = ComplexF64[]
    for n in 1:size(m.coords, 1)
        x = m.coords[n, 1]; y = m.coords[n, 2]
        r = hypot(x, y)
        r > 0.5a || continue
        th = atan(y, x)
        ux = U[3n-2]; uy = U[3n-1]; w = U[3n]
        push!(thetas, th)
        push!(ur, ux * cos(th) + uy * sin(th))
        push!(ut, -ux * sin(th) + uy * cos(th))
        push!(uz, w)
    end
    isempty(thetas) && return 0
    bestm = 0; best = -Inf
    for mm in 0:mmax
        c = cis.(-mm .* thetas)
        s = abs2(sum(ur .* c)) + abs2(sum(ut .* c)) + abs2(sum(uz .* c))
        if s > best
            best = s; bestm = mm
        end
    end
    return bestm
end

# ---------------------------------------------------------------------
# 8. Dispersion sweep -> point clouds.
#    `a_norm` is the radius used for the normalized axes (ka, omega a/cs).
#    `k_axis_factor` scales the plotted wavenumber (l/L for helical->Z).
#    `ve_factor` scales the plotted energy velocity (1/(l/L) for helical).
# ---------------------------------------------------------------------

function sweep(m::SafeModel, ks::AbstractVector{<:Real};
               nev::Int = 60, Omega_max::Real = 5.0,
               a_norm::Float64 = m.a, k_axis_factor::Float64 = 1.0,
               ve_factor::Float64 = 1.0, with_m::Bool = false,
               omega_tol::Real = 1.0e-6)
    ka = Float64[]; Om = Float64[]; ve = Float64[]; mm = Int[]
    for kp in ks
        k = Float64(kp)
        omega, V = solve_at_k(m, k; nev = nev)
        for j in eachindex(omega)
            w = omega[j]
            w > omega_tol || continue
            Omega = w * a_norm / m.cs
            Omega <= Omega_max || continue
            v = energy_velocity(m, k, w, @view V[:, j]) / m.cs
            push!(ka, k * a_norm * k_axis_factor)
            push!(Om, Omega)
            push!(ve, v * ve_factor)
            push!(mm, with_m ? circumferential_order(m, @view V[:, j]) : -1)
        end
    end
    return (ka = ka, Om = Om, ve = ve, m = mm)
end

const OUTDIR = @__DIR__

# ---- Fig. 3 & 4 & 5 : cylindrical waveguide ----
# Cartesian (kappa=tau=0) reference vs twisting (kappa=0, tau a = 0.5).

function run_fig345(; a::Float64 = 1.0, E::Float64 = 1.0, nu::Float64 = 0.30,
                    rho::Float64 = 1.0, tau_a::Float64 = 0.5,
                    mesh_h::Float64 = a / 8, nk::Int = 80, ka_max::Float64 = 5.0,
                    nev::Int = 70)
    coords, conn = mesh_disk(a, mesh_h)
    cart = build_model(coords, conn; E=E, nu=nu, rho=rho, a=a, kappa=0.0, tau=0.0)
    twist = build_model(coords, conn; E=E, nu=nu, rho=rho, a=a, kappa=0.0, tau=tau_a / a)
    ks = range(1.0e-3, ka_max; length = nk) ./ a

    c_cart = sweep(cart, ks; nev=nev, Omega_max=ka_max, with_m=true)
    c_tw   = sweep(twist, ks; nev=nev, Omega_max=ka_max, with_m=true)

    # ---- Fig. 3 ----
    fig3 = CM.Figure(size = (560, 540))
    ax3 = CM.Axis(fig3[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                  title="Fig. 3 — cylindre : Cartésien (noir) vs torsadé (gris)",
                  limits=(0, ka_max, 0, ka_max))
    CM.scatter!(ax3, c_tw.ka, c_tw.Om; color=(:gray60,0.9), markersize=5)
    CM.scatter!(ax3, c_cart.ka, c_cart.Om; color=:black, markersize=4)
    CM.save(joinpath(OUTDIR, "safe2d_fig3_cylinder.png"), fig3)

    # ---- Fig. 4 : F(m,n) wavenumber translation +/- m*tau*a ----
    fig4 = CM.Figure(size = (560, 540))
    ax4 = CM.Axis(fig4[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                  title="Fig. 4 — translation ±m·τa des modes F(m,n)",
                  limits=(0, ka_max, 0, ka_max))
    # twisting result (gray) = reference
    CM.scatter!(ax4, c_tw.ka, c_tw.Om; color=(:gray60,0.9), markersize=6,
                label="système torsadé")
    # cartesian shifted by +/- m*tau_a should land on the twisting points
    shx = Float64[]; shy = Float64[]
    for i in eachindex(c_cart.ka)
        mval = c_cart.m[i]
        if mval == 0
            push!(shx, c_cart.ka[i]); push!(shy, c_cart.Om[i])
        else
            push!(shx, c_cart.ka[i] + mval*tau_a); push!(shy, c_cart.Om[i])
            push!(shx, c_cart.ka[i] - mval*tau_a); push!(shy, c_cart.Om[i])
        end
    end
    CM.scatter!(ax4, shx, shy; color=(:tomato,0.9), markersize=4,
                marker=:xcross, label="Cartésien décalé ±m·τa")
    CM.axislegend(ax4; position=:rb)
    CM.save(joinpath(OUTDIR, "safe2d_fig4_translation.png"), fig4)

    # ---- Fig. 5 : energy velocity ----
    fig5 = CM.Figure(size = (560, 460))
    ax5 = CM.Axis(fig5[1,1]; xlabel="ω a / cₛ", ylabel="vₑ / cₛ",
                  title="Fig. 5 — vitesse d'énergie : Cartésien vs torsadé",
                  limits=(0, ka_max, -0.5, 2.0))
    CM.scatter!(ax5, c_tw.Om, c_tw.ve; color=(:gray60,0.9), markersize=5)
    CM.scatter!(ax5, c_cart.Om, c_cart.ve; color=:black, markersize=4)
    CM.save(joinpath(OUTDIR, "safe2d_fig5_energy_velocity.png"), fig5)

    println("Saved Fig. 3, 4, 5 in ", OUTDIR)
    return (cart=cart, twist=twist, c_cart=c_cart, c_tw=c_tw)
end

# ---- Fig. 6 : helical waveguide R = 2a, phi = pi/4 ----
# Helical Frenet system (circular section, kappa a = tau a = 0.25) vs twisting
# system (kappa = 0, non-circular Z=0 section Eq. 10). Both operators are
# validated and must coincide (helical wavenumbers/velocities converted to the
# Z axis by the step ratio l/L).

function run_fig6(; a::Float64 = 1.0, E::Float64 = 1.0, nu::Float64 = 0.30,
                  rho::Float64 = 1.0, R_over_a::Float64 = 2.0,
                  phi::Float64 = pi/4, mesh_h::Float64 = a / 7,
                  nk::Int = 90, ka_max::Float64 = 5.0, nev::Int = 90)
    R = R_over_a * a
    L = 2pi * R / tan(phi)
    l = hypot(L, 2pi * R)
    kappa = 4pi^2 * R / l^2
    tau   = 2pi * L / l^2
    lL = l / L

    # helical (Frenet) : circular section
    coords_c, conn_c = mesh_disk(a, mesh_h)
    helic = build_model(coords_c, conn_c; E=E, nu=nu, rho=rho, a=a,
                        kappa=kappa, tau=tau)
    # twisting : non-circular Z=0 section (Eq. 10), kappa=0, tau=2pi/L
    coords_t, conn_t = mesh_helical_section(a, R, phi, mesh_h)
    twist = build_model(coords_t, conn_t; E=E, nu=nu, rho=rho, a=a,
                        kappa=0.0, tau=2pi/L)

    ks = range(1.0e-3, ka_max; length = nk) ./ a
    c_helic = sweep(helic, ks; nev=nev, Omega_max=ka_max,
                    k_axis_factor=lL, ve_factor=1/lL)   # arc s -> Z axis
    c_tw    = sweep(twist, ks; nev=nev, Omega_max=ka_max)

    fig6 = CM.Figure(size = (560, 540))
    ax6 = CM.Axis(fig6[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                  title="Fig. 6 — hélice R=2a, φ=π/4 : hélicoïdal (noir) vs torsadé (gris)",
                  limits=(0, ka_max, 0, ka_max))
    CM.scatter!(ax6, c_tw.ka, c_tw.Om; color=(:gray60,0.9), markersize=5)
    CM.scatter!(ax6, c_helic.ka, c_helic.Om; color=:black, markersize=4)
    CM.save(joinpath(OUTDIR, "safe2d_fig6_helical.png"), fig6)
    println("Saved Fig. 6 in ", OUTDIR)
    return (helic=helic, twist=twist, c_helic=c_helic, c_tw=c_tw)
end

# ---- Fig. 8 : single wires of the seven-wire strand ----
# Central straight wire (radius a_core, Cartesian) vs single peripheral
# helical wire (radius 0.967 a_core, R = 1.967 a_core, phi = 7.9 deg).
# Both normalized with the core radius a_core (so the small F(1,2) shift
# due to the different peripheral radius is visible).

function run_fig8(; a_core::Float64 = 2.7e-3, outer_ratio::Float64 = 0.967,
                  E::Float64 = 2.17e11, nu::Float64 = 0.28, rho::Float64 = 7800.0,
                  lay_deg::Float64 = 7.9, mesh_h_ratio::Float64 = 1/7,
                  nk::Int = 70, ka_max::Float64 = 2.0, Omega_max::Float64 = 2.0,
                  nev::Int = 60)
    a_out = outer_ratio * a_core
    R = (1 + outer_ratio) * a_core      # core + peripheral radii
    phi = deg2rad(lay_deg)
    L = 2pi * R / tan(phi)

    # central straight wire (Cartesian)
    cc, kc = mesh_disk(a_core, a_core*mesh_h_ratio)
    central = build_model(cc, kc; E=E, nu=nu, rho=rho, a=a_core, kappa=0.0, tau=0.0)
    # peripheral helical wire analysed in the TWISTING system (kappa=0, s=Z):
    # non-circular Z=0 section (Eq. 10), tau = 2pi/L. The kappa=0 operator is
    # the validated one (the helical/Frenet kappa!=0 form is not used here).
    ch, kh = mesh_helical_section(a_out, R, phi, a_out*mesh_h_ratio)
    periph = build_model(ch, kh; E=E, nu=nu, rho=rho, a=a_out, kappa=0.0, tau=2pi/L)

    ks = range(1.0e-3, ka_max/a_core; length = nk)   # k chosen via core radius
    c_cen = sweep(central, ks; nev=nev, Omega_max=Omega_max, a_norm=a_core)
    c_per = sweep(periph,  ks; nev=nev, Omega_max=Omega_max, a_norm=a_core)

    fig8 = CM.Figure(size = (1080, 470))
    axL = CM.Axis(fig8[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                  title="Fig. 8 (gauche) — dispersion fils seuls",
                  limits=(0, ka_max, 0, Omega_max))
    CM.scatter!(axL, c_per.ka, c_per.Om; color=(:gray55,0.9), markersize=4,
                label="fil hélicoïdal périphérique")
    CM.scatter!(axL, c_cen.ka, c_cen.Om; color=:black, markersize=4,
                label="fil central droit")
    CM.axislegend(axL; position=:rb)

    axR = CM.Axis(fig8[1,2]; xlabel="ω a / cₛ", ylabel="vₑ / cₛ",
                  title="Fig. 8 (droite) — vitesse d'énergie",
                  limits=(0, Omega_max, 0, 2.0))
    CM.scatter!(axR, c_per.Om, c_per.ve; color=(:gray55,0.9), markersize=4)
    CM.scatter!(axR, c_cen.Om, c_cen.ve; color=:black, markersize=4)
    CM.save(joinpath(OUTDIR, "safe2d_fig8_single_wires.png"), fig8)
    println("Saved Fig. 8 in ", OUTDIR)
    return (central=central, periph=periph, c_cen=c_cen, c_per=c_per)
end

# ---- Fig. 9 : seven-wire strand ----
# Core straight wire (a = 2.7 mm) + six peripheral helical wires
# (radius 0.967 a, R = 1.967 a, pitch L = 240 mm, phi = 7.9 deg) analysed in
# the twisting system (kappa = 0, tau = 2pi/L). Stick contact at six points.
# Also exports the five lowest non-dimensional phase velocities vp/cs = Omega/(ka)
# for later comparison with the WFEM solver.

function run_fig9(; a_core::Float64 = 2.7e-3, outer_ratio::Float64 = 0.967,
                  pitch::Float64 = 240e-3, E::Float64 = 2.17e11,
                  nu::Float64 = 0.28, rho::Float64 = 7800.0,
                  mesh_h_ratio::Float64 = 1/5, contact_ratio::Float64 = 1/12,
                  nk::Int = 60, ka_max::Float64 = 2.0, Omega_max::Float64 = 2.0,
                  nev::Int = 110, n_phase::Int = 5,
                  csvpath::AbstractString = joinpath(OUTDIR, "safe2d_fig9_phase_velocities.csv"))
    a = a_core
    b = outer_ratio * a
    tau = 2pi / pitch                                   # twisting torsion (s = Z)
    cs = sqrt(E / (2rho*(1+nu)))
    coords, conn, contacts = mesh_seven_wire(a, b, a*mesh_h_ratio;
                                             h_contact = a*contact_ratio)
    strand = build_model(coords, conn; E=E, nu=nu, rho=rho, a=a,
                         kappa=0.0, tau=tau)
    @printf("[Fig. 9] seven-wire strand : ndof = %d, tau*a = %.4f, contacts = %d\n",
            3size(coords,1), tau*a, length(contacts))

    ks = collect(range(1.0e-3, ka_max; length = nk) ./ a)

    # full cloud for the dispersion / energy-velocity plots
    ka_all = Float64[]; Om_all = Float64[]; ve_all = Float64[]
    # five lowest phase-velocity branches per wavenumber (for WFEM comparison)
    phase_rows = NTuple{5,Float64}[]   # (ka, Omega, vp/cs, ve/cs, branch)

    for kp in ks
        k = Float64(kp)
        omega, V = solve_at_k(strand, k; nev = nev)
        modes = NTuple{2,Float64}[]    # (Omega, ve/cs) per propagating mode
        kept = Int[]
        for j in eachindex(omega)
            w = omega[j]
            w > 1.0e-6 || continue
            Omega = w * a / cs
            Omega <= Omega_max || continue
            v = energy_velocity(strand, k, w, @view V[:, j]) / cs
            push!(ka_all, k*a); push!(Om_all, Omega); push!(ve_all, v)
            push!(modes, (Omega, v)); push!(kept, j)
        end
        # five lowest-frequency branches at this wavenumber
        order = sortperm([m[1] for m in modes])
        ka = k*a
        for (rank, idx) in enumerate(order)
            rank <= n_phase || break
            Omega, v = modes[idx]
            vp = ka > 1.0e-9 ? Omega / ka : NaN     # vp/cs = Omega/(ka)
            push!(phase_rows, (ka, Omega, vp, v, Float64(rank)))
        end
    end

    # write the phase-velocity table
    open(csvpath, "w") do io
        println(io, "# Treyssede-Laguerre 2010 seven-wire strand (SAFE, twisting system)")
        println(io, "# normalization: a = $(a) m, cs = $(cs) m/s, tau*a = $(tau*a)")
        println(io, "ka,Omega,vp_over_cs,ve_over_cs,branch")
        for r in phase_rows
            @printf(io, "%.8e,%.8e,%.8e,%.8e,%d\n", r[1], r[2], r[3], r[4], Int(r[5]))
        end
    end
    println("Saved phase velocities -> ", csvpath)

    # ---- plot ----
    fig9 = CM.Figure(size = (1080, 480))
    axL = CM.Axis(fig9[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                  title="Fig. 9 (gauche) — toron 7 fils, dispersion",
                  limits=(0, ka_max, 0, Omega_max))
    CM.scatter!(axL, ka_all, Om_all; color=:black, markersize=4)

    axR = CM.Axis(fig9[1,2]; xlabel="ω a / cₛ", ylabel="vₑ / cₛ",
                  title="Fig. 9 (droite) — vitesse d'énergie",
                  limits=(0, Omega_max, 0, 2.0))
    CM.scatter!(axR, Om_all, ve_all; color=:black, markersize=4)
    # mark the L(0,1) veering / notch reported around Omega = 0.35
    CM.vlines!(axR, [0.35]; color=(:tomato,0.7), linestyle=:dash)
    CM.text!(axR, 0.36, 0.1; text="notch ≈ 0.35", color=:tomato, fontsize=11)
    CM.save(joinpath(OUTDIR, "safe2d_fig9_strand.png"), fig9)
    println("Saved Fig. 9 in ", OUTDIR)

    notch_hz = 0.35 * cs / (2pi * a)
    @printf("[Fig. 9] reference notch: Omega=0.35 -> f = %.1f kHz (paper ~68 kHz)\n",
            notch_hz/1e3)

    return (strand=strand, ka=ka_all, Om=Om_all, ve=ve_all,
            phase_rows=phase_rows, cs=cs, a=a, tau=tau, csvpath=csvpath)
end

function run_all_figures()
    println("=== Fig. 3 / 4 / 5 (cylindre) ===");  run_fig345()
    println("=== Fig. 6 (hélice) ===");            run_fig6()
    println("=== Fig. 8 (fils seuls) ===");        run_fig8()
    println("=== Fig. 9 (toron 7 fils) ===");      run_fig9()
    return nothing
end
