# Element coque MITC4 (Dvorkin-Bathe) — coque facette plate Quad4, 6 DOF/noeud
# (u,v,w, theta_x,theta_y,theta_z) en repere GLOBAL. Membrane Q4 (contrainte plane)
# + flexion Reissner-Mindlin avec cisaillement transverse ASSUME (MITC4, anti-blocage)
# + raideur de drilling fictive. Assembleur creux autonome (HomoLib n'a que du
# continuum 3 DOF). A valider : patch test + frequences propres plaque/cylindre.
#
# Convention locale : repere (e1,e2,n) de l'element ; DOF plaque internes (w,bx,by)
# avec cisaillement gxz=w,x+bx, gyz=w,y+by ; courbures k=[bx,x; by,y; bx,y+by,x].
# Rotations physiques locales : theta_x' = -by, theta_y' = bx (drilling = theta_z').
using LinearAlgebra, SparseArrays

# --- fonctions de forme Q4 + derivees au point (xi,eta) ---
function q4_shape(ξ, η)
    N  = 0.25 .* [(1-ξ)*(1-η), (1+ξ)*(1-η), (1+ξ)*(1+η), (1-ξ)*(1+η)]
    Nξ = 0.25 .* [-(1-η), (1-η), (1+η), -(1+η)]
    Nη = 0.25 .* [-(1-ξ), -(1+ξ), (1+ξ), (1-ξ)]
    return N, Nξ, Nη
end

# --- repere local de l'element + coords planes (4x2) ---
function shell_local_frame(X)                 # X : 4x3 (coords globales des noeuds)
    d1 = X[3, :] .- X[1, :]; d2 = X[4, :] .- X[2, :]
    n = cross(d1, d2); n ./= norm(n)
    e1 = X[2, :] .- X[1, :]; e1 .-= (e1 ⋅ n) .* n; e1 ./= norm(e1)
    e2 = cross(n, e1)
    Tt = hcat(e1, e2, n)                      # 3x3 : colonnes = axes locaux (global->local = Tt')
    xy = Matrix{Float64}(undef, 4, 2)
    for i in 1:4
        r = X[i, :] .- X[1, :]
        xy[i, 1] = r ⋅ e1; xy[i, 2] = r ⋅ e2
    end
    return Tt, xy
end

# --- matrices constitutives de coque (contrainte plane) ---
function shell_constitutive(E, ν, t)
    c = E / (1 - ν^2)
    C = c .* [1.0 ν 0.0; ν 1.0 0.0; 0.0 0.0 (1-ν)/2]
    G = E / (2 * (1 + ν))
    Dm = t .* C                               # membrane
    Db = (t^3 / 12) .* C                      # flexion
    Ds = (5/6) * G * t .* [1.0 0.0; 0.0 1.0]         # cisaillement (k=5/6)
    return Dm, Db, Ds
end

# --- jacobien plan au point (xi,eta) ---
function q4_jacobian(xy, Nξ, Nη)
    J = Matrix{Float64}(undef, 2, 2)
    J[1,1] = Nξ ⋅ xy[:,1]; J[1,2] = Nξ ⋅ xy[:,2]   # dx/dξ, dy/dξ
    J[2,1] = Nη ⋅ xy[:,1]; J[2,2] = Nη ⋅ xy[:,2]   # dx/dη, dy/dη
    return J
end

# --- B membrane (3 x 8) : DOF (u1,v1,...,u4,v4) ---
function membrane_B(Nx, Ny)
    B = zeros(3, 8)
    for i in 1:4
        B[1, 2i-1] = Nx[i]
        B[2, 2i]   = Ny[i]
        B[3, 2i-1] = Ny[i]; B[3, 2i] = Nx[i]
    end
    return B
end

# --- B flexion (3 x 12) : DOF (w1,bx1,by1, ... w4,bx4,by4), k=[bx,x; by,y; bx,y+by,x] ---
function bending_B(Nx, Ny)
    B = zeros(3, 12)
    for i in 1:4
        B[1, 3i-1] = Nx[i]                    # bx,x
        B[2, 3i]   = Ny[i]                    # by,y
        B[3, 3i-1] = Ny[i]; B[3, 3i] = Nx[i]  # bx,y + by,x
    end
    return B
end

# --- B cisaillement MITC4 (2 x 12) au point (xi,eta) : tying covariant + transform ---
function mitc4_shear_B(xy, ξ, η)
    # covariant g_ξ aux points de tying A=(0,1),C=(0,-1) ; g_η a B=(1,0),D=(-1,0)
    function covar_row(ξm, ηm, dir)           # dir=1 -> g_ξ ; dir=2 -> g_η
        N, Nξ, Nη = q4_shape(ξm, ηm)
        Nd = dir == 1 ? Nξ : Nη
        xd = Nd ⋅ xy[:,1]; yd = Nd ⋅ xy[:,2]  # x,ξ et y,ξ (ou ,η)
        r = zeros(12)
        for i in 1:4
            r[3i-2] = Nd[i]                   # w_i  : ∂N_i/∂(ξ ou η)
            r[3i-1] = N[i] * xd               # bx_i : N_i * x,dir
            r[3i]   = N[i] * yd               # by_i : N_i * y,dir
        end
        return r
    end
    gξA = covar_row(0.0,  1.0, 1); gξC = covar_row(0.0, -1.0, 1)
    gηB = covar_row(1.0,  0.0, 2); gηD = covar_row(-1.0, 0.0, 2)
    gξ = 0.5*(1+η).*gξA .+ 0.5*(1-η).*gξC     # interpolation covariante
    gη = 0.5*(1+ξ).*gηB .+ 0.5*(1-ξ).*gηD
    _, Nξ, Nη = q4_shape(ξ, η)
    J = q4_jacobian(xy, Nξ, Nη)               # [γξ;γη] = Jᵀ[γxz;γyz] -> physique = J⁻ᵀ[gξ;gη]
    JinvT = inv(transpose(J))
    return JinvT * vcat(transpose(gξ), transpose(gη))   # 2 x 12
end

# --- K/M elementaire coque (24x24, global) ---
function shell_element_KM(X, E, ν, ρ, t; drilling = 1e-3, membrane = :qm6)
    Tt, xy = shell_local_frame(X)
    Dm, Db, Ds = shell_constitutive(E, ν, t)
    Km = zeros(8, 8); Kb = zeros(12, 12); Ks = zeros(12, 12); Kd = zeros(12, 12)
    G = E / (2*(1+ν)); αd = drilling * G * t   # penalite drilling FICTIVE : facteur ~1e-3 (1.0 verrouille la flexion dans le plan)
    gp = 1/sqrt(3); G2 = ((-gp,-gp),(gp,-gp),(gp,gp),(-gp,gp))
    # membrane :qm6 — modes incompatibles de Wilson-Taylor (P1=1-ξ², P2=1-η², 4 DOF
    # internes condenses). Supprime le verrouillage en cisaillement parasite du Q4 pur
    # en flexion DANS LE PLAN — crucial pour les voiles de raidisseurs (elancement
    # ~11:1 avec 1 element dans la hauteur : Q4 pur ~20x trop raide, cf. SHELL181).
    qm6 = membrane === :qm6
    _, Nξ0, Nη0 = q4_shape(0.0, 0.0)
    J0 = q4_jacobian(xy, Nξ0, Nη0); detJ0 = det(J0); J0inv = inv(J0)
    Kaa = zeros(4, 4); Kua = zeros(8, 4)
    for (ξ, η) in G2
        N, Nξ, Nη = q4_shape(ξ, η)
        J = q4_jacobian(xy, Nξ, Nη); detJ = det(J); Jinv = inv(J)
        Nx = Jinv[1,1].*Nξ .+ Jinv[1,2].*Nη   # ∂N/∂x = Jinv * [Nξ;Nη] (lignes)
        Ny = Jinv[2,1].*Nξ .+ Jinv[2,2].*Nη
        Bm = membrane_B(Nx, Ny); Bb = bending_B(Nx, Ny); Bs = mitc4_shear_B(xy, ξ, η)
        Bd = zeros(1, 12)                       # drilling RELATIF : θz - ½(v,x - u,y) (ordre u,v,θz)
        for i in 1:4
            Bd[1,3i-2] = 0.5*Ny[i]; Bd[1,3i-1] = -0.5*Nx[i]; Bd[1,3i] = N[i]
        end
        w = detJ                               # poids Gauss = 1
        Km .+= (transpose(Bm)*Dm*Bm) .* w
        if qm6                                  # modes incompatibles (jacobien central, Taylor)
            s = detJ0 / detJ
            P1x = -2ξ*J0inv[1,1]*s; P1y = -2ξ*J0inv[2,1]*s
            P2x = -2η*J0inv[1,2]*s; P2y = -2η*J0inv[2,2]*s
            Bi = [P1x  P2x  0.0  0.0;
                  0.0  0.0  P1y  P2y;
                  P1y  P2y  P1x  P2x]
            Kua .+= (transpose(Bm)*Dm*Bi) .* w
            Kaa .+= (transpose(Bi)*Dm*Bi) .* w
        end
        Kb .+= (transpose(Bb)*Db*Bb) .* w
        Ks .+= (transpose(Bs)*Ds*Bs) .* w
        Kd .+= αd .* (transpose(Bd)*Bd) .* w
    end
    qm6 && (Km .-= Kua * (Kaa \ transpose(Kua)))   # condensation statique des 4 modes
    Kp = Kb .+ Ks                              # plaque (w,bx,by) 12x12
    # assemblage local 6 DOF/noeud : (u,v,w, θx,θy,θz) ; θx=-by, θy=bx, θz=drilling
    Kl = zeros(24, 24)
    # indices locaux dans le bloc 6/noeud
    for i in 1:4, j in 1:4
        bi = 6(i-1); bj = 6(j-1)
        # membrane (u,v)
        Kl[bi+1, bj+1] += Km[2i-1, 2j-1]; Kl[bi+1, bj+2] += Km[2i-1, 2j]
        Kl[bi+2, bj+1] += Km[2i,   2j-1]; Kl[bi+2, bj+2] += Km[2i,   2j]
        # plaque (w, bx, by) avec θy=bx (DOF+5), θx=-by (DOF+4)
        wi=3i-2; xi=3i-1; yi=3i; wj=3j-2; xj=3j-1; yj=3j
        # map plaque-local (w,bx,by) -> 6dof-local (w=+3, θy=+5, θx=+4 avec signe -)
        P = ((wi,bi+3,1.0),(xi,bi+5,1.0),(yi,bi+4,-1.0))
        Q = ((wj,bj+3,1.0),(xj,bj+5,1.0),(yj,bj+4,-1.0))
        for (pl,pg,ps) in P, (ql,qg,qs) in Q
            Kl[pg, qg] += ps*qs*Kp[pl, ql]
        end
    end
    # drilling RELATIF (Hughes-Brezzi) : Kd sur (u,v,θz) -> rotations rigides preservees
    for i in 1:4, j in 1:4
        bi=6(i-1); bj=6(j-1)
        Pd = ((3i-2,bi+1),(3i-1,bi+2),(3i,bi+6))   # (u,v,θz)_loc Kd -> 6dof (u,v,θz)
        Qd = ((3j-2,bj+1),(3j-1,bj+2),(3j,bj+6))
        for (pl,pg) in Pd, (ql,qg) in Qd
            Kl[pg,qg] += Kd[pl,ql]
        end
    end
    # masse coherente : translationnelle ρt + inertie rotatoire ρt³/12
    Ml = zeros(24, 24); mt = ρ*t; mr = ρ*t^3/12
    for (ξ, η) in G2
        N, Nξ, Nη = q4_shape(ξ, η); detJ = det(q4_jacobian(xy, Nξ, Nη))
        for i in 1:4, j in 1:4
            m = N[i]*N[j]*detJ; bi=6(i-1); bj=6(j-1)
            for d in 1:3; Ml[bi+d, bj+d] += mt*m; end          # u,v,w
            for d in 4:6; Ml[bi+d, bj+d] += mr*m; end          # θx,θy,θz (inertie rotatoire ; θz régularise M)
        end
    end
    # transformation local -> global : T bloc-diagonal (Tt pour trans + rot)
    T = zeros(24, 24)
    for i in 1:4; b=6(i-1); T[b+1:b+3, b+1:b+3] .= Tt; T[b+4:b+6, b+4:b+6] .= Tt; end
    return T*Kl*transpose(T), T*Ml*transpose(T)    # K_g = Tt·Kl·Ttᵀ (Tt : local->global)
end

# --- assembleur creux (6 DOF/noeud) ---
function assemble_shell(elements, nodes, t_elem, E, ν, ρ; drilling = 1e-3, membrane = :qm6, weights = nothing)
    nn = size(nodes, 1); ndof = 6nn
    Is = Int[]; Js = Int[]; Vk = Float64[]; Vm = Float64[]
    for e in eachindex(axes(elements, 1))
        X = nodes[elements[e, :], :]
        Ke, Me = shell_element_KM(X, E, ν, ρ, t_elem isa Number ? t_elem : t_elem[e];
                                  drilling = drilling, membrane = membrane)
        if weights !== nothing; Ke = weights[e] .* Ke; Me = weights[e] .* Me; end   # ex: ½ cadres de bord (periodicite)
        g = Int[]; for a in elements[e, :], d in 1:6; push!(g, 6(a-1)+d); end
        for a in 1:24, b in 1:24
            push!(Is, g[a]); push!(Js, g[b]); push!(Vk, Ke[a,b]); push!(Vm, Me[a,b])
        end
    end
    K = sparse(Is, Js, Vk, ndof, ndof); M = sparse(Is, Js, Vm, ndof, ndof)
    return K, M
end
