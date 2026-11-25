module Cable7Prestress

using LinearAlgebra
using SparseArrays
using StaticArrays

using HomoLib: ElasticMaterial, precompute_geometric_data

export semi_contact_length,
       cable7_prestress_field_factory,
       assemble_K_sigma,
       PrestressParams

"""
    PrestressParams

Inputs needed to evaluate the static stress field of a seven-wire parallel
strand under a transverse distributed compaction force, following Li/Han/Liu
2017 §2.

Fields:
- `a`         wire radius (same for center and peripheral wires here)
- `E`, `nu`   Young modulus and Poisson ratio
- `P`         core–wire contact force per unit length (N/m). `P = 0` ⇒
              σ₀ ≡ 0 and `cable7_prestress_field_factory` returns the zero
              tensor without further work.
- `centers`   `Vector{NTuple{2,Float64}}` — `(cx_i, cy_i)` for i = 1..7,
              the first entry is the center wire (`(0, 0)`).
- `contact_pairs`  list of `(i, j)` strand index pairs in geometric contact
                   (1-based). Used to retrieve the contact-line direction
                   for each wire when summing local Hertz stress fields.
"""
struct PrestressParams
    a::Float64
    E::Float64
    nu::Float64
    P::Float64                          # core-wire contact force per unit length
    centers::Vector{NTuple{2,Float64}}  # 7 entries, centers[1] = (0,0)
    contact_pairs::Vector{Tuple{Int,Int}}
end

# ---------------------------------------------------------------------------
# 1. Hertz line contact (App. A and §2.1)
# ---------------------------------------------------------------------------

"""
    semi_contact_length(P, a, E, nu) -> b

Solve eq. (1) of the article for the Hertz semi-contact length `b`:
    P = π b² E / [4 a (1 − ν²)]
"""
semi_contact_length(P::Real, a::Real, E::Real, nu::Real) =
    sqrt(max(0.0, 4 * a * (1 - nu^2) * P / (π * E)))

"""
    hertz_line_stress(xL, yL, P, b, nu) -> (σx, σy, σz, τxy, τyz, τxz)

Closed-form Hertz line-contact stress, expressed in the LOCAL frame where:
- the surface is at `yL = 0`, with the half-plane `yL > 0` being the body;
- the contact pressure `q(l) = (2P/(πb²)) √(b² − l²)` for `|l| ≤ b` is applied
  along `yL = 0`.

This is the analytical evaluation of the integrals in article eq. (6).
Convention: positive σ ↔ tension. Plane-strain `σz = ν(σx + σy)` is enforced
to match eq. (6).

Source: K. L. Johnson, *Contact Mechanics* (1985), §4.5, eqs. 4.46–4.48,
rewritten here with the body taken as the half-plane `yL > 0`.
"""
function hertz_line_stress(xL::T, yL::T, P::T, b::T, nu::T) where {T<:Real}
    if abs(P) < eps(T) || b <= zero(T)
        return (zero(T), zero(T), zero(T), zero(T), zero(T), zero(T))
    end

    # peak pressure p0 = 2P/(πb)
    p0 = 2 * P / (π * b)

    # Johnson’s auxiliary variables. We work in the body convention y>0.
    y = max(abs(yL), 1e-30)
    x = xL

    disc = (b^2 - x^2 + y^2)
    rad  = sqrt(disc^2 + 4 * x^2 * y^2)
    m2   = 0.5 * (rad + disc)
    n2   = 0.5 * (rad - disc)

    m = sqrt(max(m2, zero(T)))
    n_sign = yL >= 0 ? one(T) : -one(T)  # n same sign as yL
    n = n_sign * sqrt(max(n2, zero(T)))

    den = m^2 + n^2
    den <= eps(T) && return (zero(T), zero(T), zero(T), zero(T), zero(T), zero(T))

    # Johnson 4.46: σx, σy, τxy expressed at depth |y| below contact.
    # Sign chosen so the surface y=0+ sees σy = -p(x) (compression).
    σx = -(p0 / b) * (m * (1 + (y^2 + n^2) / den) - 2 * y)
    σy = -(p0 / b) * (m * (1 - (y^2 + n^2) / den))
    τxy_signed = -(p0 / b) * (n * (m^2 - y^2) / den)
    # τ should follow the sign of yL relative to the surface normal
    τxy = τxy_signed

    σz = nu * (σx + σy)              # plane strain
    return (σx, σy, σz, τxy, zero(T), zero(T))
end

# ---------------------------------------------------------------------------
# 2. Frame rotations (App. A-1, A-2)
# ---------------------------------------------------------------------------

"""
    rotate_stress_2d(σx, σy, τxy, θ) -> (σX, σY, τXY)

Rotate the 2-D in-plane stress (σx, σy, τxy) by angle `θ` to obtain the
stress in a frame rotated by `θ` from the original. Eq. (A-1).
"""
function rotate_stress_2d(σx::T, σy::T, τxy::T, θ::T) where {T<:Real}
    c = cos(θ); s = sin(θ)
    σX = σx * c^2 + σy * s^2 + 2 * τxy * c * s
    σY = σx * s^2 + σy * c^2 - 2 * τxy * c * s
    τXY = (σy - σx) * c * s + τxy * (c^2 - s^2)
    return (σX, σY, τXY)
end

# ---------------------------------------------------------------------------
# 3. Center wire — eq. (6)–(10)
# ---------------------------------------------------------------------------

"""
    center_wire_contact_angles() -> Vector{Float64}

Angles (from +x axis) of the six core-wire contact points on the central
wire boundary. Six peripheral wires placed at k π/3 for k = 0..5.
"""
center_wire_contact_angles() = collect((0:5) .* (π / 3))

"""
    center_wire_stress(x, y, prm) -> SMatrix{3,3,Float64}

σ₀ at point `(x, y)` inside the central wire. Sum of:
- six Hertz line-contact stress fields (one per peripheral contact, rotated
  into the global frame) — `σ_0c` of eq. (7);
- three uniform boundary corrections `−P/(πa)` to enforce traction-free
  boundary at zero-th order — `σ_0b` of eq. (9).
"""
function center_wire_stress(x::Real, y::Real, prm::PrestressParams)
    a = prm.a
    P = prm.P
    nu = prm.nu

    if abs(P) < eps()
        return zero(SMatrix{3,3,Float64})
    end

    b = semi_contact_length(P, a, prm.E, nu)

    σxg = 0.0; σyg = 0.0; τxyg = 0.0; σzg = 0.0
    for θ in center_wire_contact_angles()
        # Local frame at this contact: yL axis points from contact point
        # towards strand center, i.e. local +yL ↔ inward radial direction.
        cosθ, sinθ = cos(θ), sin(θ)
        # vector from contact point to (x, y) in global, projected on the
        # local axes.
        xL =  (x - a * cosθ) * (-sinθ) + (y - a * sinθ) * cosθ      # tangent
        yL = -((x - a * cosθ) * cosθ + (y - a * sinθ) * sinθ)        # inward radial
        σxL, σyL, σzL, τxyL, _, _ = hertz_line_stress(xL, yL, P, b, nu)

        # Rotate local → global. Local x-axis is the tangent at angle θ+π/2
        # in the global frame.
        ψ = θ + π / 2
        σxG, σyG, τxyG = rotate_stress_2d(σxL, σyL, τxyL, ψ)
        σxg += σxG; σyg += σyG; τxyg += τxyG
        σzg += σzL
    end

    # Boundary correction σ_0b = 3 σ_0d, σ_0d = (−P/(πa), −P/(πa), ν · ...)
    σ_uniform = -P / (π * a)
    σxg += 3 * σ_uniform
    σyg += 3 * σ_uniform
    σzg += 3 * nu * 2 * σ_uniform   # σz = ν(σx + σy) for each correction

    return SMatrix{3,3,Float64}(σxg, τxyg, 0.0,
                                τxyg, σyg, 0.0,
                                0.0,  0.0,  σzg)
end

# ---------------------------------------------------------------------------
# 4. Peripheral wire — eq. (12)–(22)
# ---------------------------------------------------------------------------

"""
    peripheral_wire_stress(x, y, strand_idx, prm) -> SMatrix{3,3,Float64}

σ₀ in peripheral wire `strand_idx` ∈ {2..7}. Three contact forces are
applied on the wire boundary:
- one with the center wire (force `P`, inward radial),
- two with the neighbouring peripheral wires (force `P' = π P / 3`,
  symmetric about the inward-radial direction).

Stress is built in polar coordinates centered on the strand, then
rotated back to the global Cartesian frame via eq. (A-2).
"""
function peripheral_wire_stress(x::Real, y::Real, strand_idx::Int,
                                prm::PrestressParams)
    a = prm.a
    P = prm.P
    nu = prm.nu

    if abs(P) < eps()
        return zero(SMatrix{3,3,Float64})
    end

    b = semi_contact_length(P, a, prm.E, nu)
    Pprime = π * P / 3

    cx, cy = prm.centers[strand_idx]
    # local cartesian
    xl = x - cx
    yl = y - cy
    r = hypot(xl, yl)
    # avoid singularity exactly at center
    r = max(r, 1.0e-12)

    # the inward-radial direction on this peripheral wire points toward the
    # central wire, i.e. opposite to its position vector
    θ_center = atan(-cy, -cx)   # direction from strand center toward (0,0)
    # the two outer–outer contacts sit at ±π/3 from θ_center (since the six
    # neighbours are at k·π/3 around the strand)
    θ_left  = θ_center + π / 3
    θ_right = θ_center - π / 3

    σxg = 0.0; σyg = 0.0; τxyg = 0.0; σzg = 0.0
    for (θ, Pk) in ((θ_center, P), (θ_left, Pprime), (θ_right, Pprime))
        cosθ, sinθ = cos(θ), sin(θ)
        # local Hertz frame: contact point at (a cosθ, a sinθ) in strand
        # local cartesian; yL inward radial (toward strand center).
        xL =  (xl - a * cosθ) * (-sinθ) + (yl - a * sinθ) * cosθ
        yL = -((xl - a * cosθ) * cosθ + (yl - a * sinθ) * sinθ)
        σxL, σyL, σzL, τxyL, _, _ = hertz_line_stress(xL, yL, Pk, b, nu)

        ψ = θ + π / 2  # tangent angle in strand-local cartesian
        σxG, σyG, τxyG = rotate_stress_2d(σxL, σyL, τxyL, ψ)
        σxg += σxG; σyg += σyG; τxyg += τxyG
        σzg += σzL
    end

    # Boundary correction (eq. 20):
    # σ_rb  = -(2π/3 + 1) P/(πa) − (π/3 + 1) P/(πa)  (r/a) cos θ
    # σ_θb  = -(2π/3 + 1) P/(πa) − (π + 3)   P/(πa)  (r/a) cos θ
    # τ_rθb = -(π/3 + 1) P/(πa) (r/a) sin θ
    # θ measured from the inward-radial direction (toward strand center)
    # so we rotate the global xy by `θ_center` to align with the article frame.
    Φ      = atan(yl, xl) - θ_center            # angle from inward radial
    coef   = P / (π * a)
    σ_rb   = -(2π/3 + 1) * coef - (π/3 + 1) * coef * (r/a) * cos(Φ)
    σ_θb   = -(2π/3 + 1) * coef - (π + 3)   * coef * (r/a) * cos(Φ)
    τ_rθb  = -(π/3 + 1)  * coef * (r/a) * sin(Φ)
    σ_zb   = nu * (σ_rb + σ_θb)

    # convert (σ_rb, σ_θb, τ_rθb) polar → cartesian in strand-local frame,
    # using θ measured from x-axis of strand-local frame (= Φ + θ_center).
    θ_polar = Φ + θ_center
    cp, sp = cos(θ_polar), sin(θ_polar)
    σx_b = σ_rb * cp^2 + σ_θb * sp^2 - 2 * τ_rθb * cp * sp
    σy_b = σ_rb * sp^2 + σ_θb * cp^2 + 2 * τ_rθb * cp * sp
    τxy_b = (σ_rb - σ_θb) * cp * sp + τ_rθb * (cp^2 - sp^2)

    # Article eq. (21): σ_1p = σ_1c − σ_1b. We followed the same sign
    # convention by subtracting the boundary correction.
    σxg -= σx_b
    σyg -= σy_b
    τxyg -= τxy_b
    σzg -= σ_zb

    return SMatrix{3,3,Float64}(σxg, τxyg, 0.0,
                                τxyg, σyg, 0.0,
                                0.0,  0.0,  σzg)
end

# ---------------------------------------------------------------------------
# 5. Top-level dispatcher
# ---------------------------------------------------------------------------

"""
    cable7_prestress_field_factory(prm; tol_strand) -> (x, y, z) -> SMatrix{3,3,Float64}

Build the prestress evaluator for the seven-wire bundle. The returned
closure determines which strand contains the query point (by distance to
the nearest strand center, with `tol_strand` tolerance), then calls the
relevant analytical expression.

Points further than `r_outer + tol_strand` from every strand center fall
outside the bundle and receive a zero tensor (mesh artefacts only).

The field is independent of `z` because the transverse load is uniform
along the wire axis (§2 hypothesis).
"""
function cable7_prestress_field_factory(prm::PrestressParams;
                                        tol_strand::Real = 1e-9)
    a = prm.a
    a_eps = a + tol_strand
    centers = prm.centers
    P = prm.P

    if abs(P) < eps()
        return (x, y, z) -> zero(SMatrix{3,3,Float64})
    end

    return function prestress(x::Real, y::Real, _z::Real)
        # find strand containing (x,y): use squared distance for speed
        best_i = 0
        best_d2 = Inf
        for i in eachindex(centers)
            cx, cy = centers[i]
            d2 = (x - cx)^2 + (y - cy)^2
            if d2 < best_d2
                best_d2 = d2
                best_i = i
            end
        end
        if best_d2 > a_eps^2
            return zero(SMatrix{3,3,Float64})
        end

        if best_i == 1
            return center_wire_stress(x, y, prm)
        else
            return peripheral_wire_stress(x, y, best_i, prm)
        end
    end
end

# ---------------------------------------------------------------------------
# 6. Geometric stiffness  K_σ  (article eq. 24, 25 and App. A-3, A-4)
# ---------------------------------------------------------------------------

"""
    assemble_K_sigma(elements, nodes, mat, dim, geom, prestress_fn) -> SparseMatrixCSC

Assemble the geometric stiffness matrix induced by the prestress field
`prestress_fn :: (x, y, z) -> SMatrix{3,3}` evaluated at each Gauss point.

For 3-D elasticity the element-level integral simplifies to

    K_σ^e = ∫_Ve  B_σᵀ τ B_σ  dV
          = ∑_α  blockdiag_α ( ∫_Ve  ∇Nᵀ σ₀ ∇N  dV )      (α = ux, uy, uz)

i.e. each Cartesian displacement component carries the same `NN×NN` scalar
operator `S = ∇Nᵀ σ₀ ∇N`. We assemble `S` once per element and scatter to
the three diagonal `D×D` displacement blocks.

`geom` is the `HomoLib.GeometricData` already used by `assemble_KMF`; we
re-use its shape data and Jacobians to keep K, M and K_σ on the same
quadrature.
"""
function assemble_K_sigma(elements::Matrix{Int}, nodes::Matrix{Float64},
                          ::ElasticMaterial, dim::Int, geom,
                          prestress_fn)
    dim == 3 || error("assemble_K_sigma currently implemented for 3-D only")

    NN = size(elements, 2)
    Ne = size(elements, 1)
    n_nodes = size(nodes, 1)
    n_dof = dim * n_nodes

    shp  = geom.shape_function_data
    jacs = geom.jacobian_transformation_data
    NGP  = length(shp.weights)

    # only the dim diagonal blocks are non-zero → NN² · dim entries per element
    nnz_total = dim * NN * NN * Ne
    I = Vector{Int}(undef, nnz_total)
    J = Vector{Int}(undef, nnz_total)
    V = Vector{Float64}(undef, nnz_total)

    S = zeros(NN, NN)
    G = zeros(dim, NN)
    Xn = zeros(NN, dim)

    idx = 0
    @inbounds for e in 1:Ne
        fill!(S, 0.0)

        # Copy element node coordinates
        for i in 1:NN
            ni = elements[e, i]
            Xn[i, 1] = nodes[ni, 1]
            Xn[i, 2] = nodes[ni, 2]
            Xn[i, 3] = nodes[ni, 3]
        end

        for qp in 1:NGP
            detJ_abs, invJ, _ = jacs[qp, e]
            w_qp  = shp.weights[qp]
            scale = detJ_abs * w_qp

            # Gauss-point physical coordinates: x = Σ_i N_i(ξ_qp) X_i
            xg = 0.0; yg = 0.0; zg = 0.0
            Nqp = shp.N[qp]
            for i in 1:NN
                Ni = Nqp[i]
                xg += Ni * Xn[i, 1]
                yg += Ni * Xn[i, 2]
                zg += Ni * Xn[i, 3]
            end

            # Reference gradients (∂N/∂ξ, ∂N/∂η, ∂N/∂ζ)
            ∇Nξ = shp.∇N_ξ[qp]
            ∇Nη = shp.∇N_η[qp]
            ∇Nζ = shp.∇N_ζ[qp]

            # Physical gradients : G[:,i] = invJ * (∂N_i/∂ξ, ∂N_i/∂η, ∂N_i/∂ζ)
            for i in 1:NN
                ξi = ∇Nξ[i]
                ηi = ∇Nη[i]
                ζi = ∇Nζ[i]
                G[1, i] = invJ[1,1]*ξi + invJ[1,2]*ηi + invJ[1,3]*ζi
                G[2, i] = invJ[2,1]*ξi + invJ[2,2]*ηi + invJ[2,3]*ζi
                G[3, i] = invJ[3,1]*ξi + invJ[3,2]*ηi + invJ[3,3]*ζi
            end

            # σ₀(x_qp) — 3 × 3 symmetric tensor
            σ = prestress_fn(xg, yg, zg)

            # Accumulate S += (Gᵀ σ G) * scale
            for j in 1:NN
                G1j = G[1, j]; G2j = G[2, j]; G3j = G[3, j]
                # u = σ · G[:,j]
                u1 = σ[1,1]*G1j + σ[1,2]*G2j + σ[1,3]*G3j
                u2 = σ[2,1]*G1j + σ[2,2]*G2j + σ[2,3]*G3j
                u3 = σ[3,1]*G1j + σ[3,2]*G2j + σ[3,3]*G3j
                for i in 1:NN
                    sij = G[1,i]*u1 + G[2,i]*u2 + G[3,i]*u3
                    S[i, j] += sij * scale
                end
            end
        end

        # Scatter S into the three diagonal displacement blocks
        for j in 1:NN
            nj = elements[e, j]
            for i in 1:NN
                ni = elements[e, i]
                v = S[i, j]
                for α in 1:dim
                    idx += 1
                    I[idx] = dim * (ni - 1) + α
                    J[idx] = dim * (nj - 1) + α
                    V[idx] = v
                end
            end
        end
    end

    return sparse(I, J, V, n_dof, n_dof)
end

end # module Cable7Prestress
