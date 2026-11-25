# Fig.5 (Gavilan Rojas JSV2024) : modes de Bloch PROPAGATIFS de l'echangeur,
# exportes en VTK (.vtu) pour ParaView.
#
# Pour chaque mode cible (freq, cp) : on calcule l'eigenvector d'interface phi
# (WFEM eta), on recouvre le deplacement INTERIEUR de la cellule
#   q_I = -(K_II - w^2 M_II)^-1 (K_IM - w^2 M_IM) [q_back; q_front=lambda*q_back],
# puis on reconstruit le champ sur un ASSEMBLAGE de N cellules avec la phase de
# Bloch : cellule k a z+k*d et deplacement Re(u * lambda^k).
# Sortie : un .vtu par mode (tetraedres QUADRATIQUES = les 10 noeuds Tet10, donc
# VOLUME PLEIN fidele dans ParaView), champ "displacement" vecteur + "disp_mag",
# "sigma_zz", "von_mises". Dans ParaView : Warp By Vector (displacement).
using HomoLib, LinearAlgebra, SparseArrays, Printf, WriteVTK
import PeriodicStructures  # binding explicite du module pour l'acces qualifie

# Permutation ordre Tet10 lexicographique HomoLib -> VTK_QUADRATIC_TETRA.
# HomoLib (barycentrique lexico) place les COINS aux colonnes 1,3,6,10
# = (0,0,0),(1,0,0),(0,1,0),(0,0,1) ; les milieux d'arete aux 2,4,5,7,8,9.
# VTK_QUADRATIC_TETRA attend : [v0,v1,v2,v3, e01,e12,e02,e03,e13,e23].
const TET10_VTK = [1, 3, 6, 10, 2, 5, 4, 7, 8, 9]
include(joinpath(@__DIR__, "heat_exchanger_alvaro.jl"))   # build_heat_cell, WFEM, mesher

# =============================================================================
# 1. MODE-TARGET AND EXPORT PARAMETERS
# =============================================================================

const ETA   = 0.001
# Problem Parameters
const NCELL = 100   # 100 x d=5mm = 50 cm de tube
const MH    = 2.0e-3   # maillage de viz
const OUTDIR = joinpath(@__DIR__, "figure", "fig5", "modes")
const ANIMDIR = joinpath(OUTDIR, "anim")          # series temporelles .pvd (animation)
const NANIM = NCELL                                 # animation = meme longueur (50 cm)
const MANIM = 12                                   # images de phase sur une periode

# Modes de la Fig.5 : (nom, frequence [Hz], cp cible [m/ms])
const TARGETS = [
    ("compression",       4.0e3, 5.06),
    ("torsion",           2.0e3, 1.17),
    ("bending",           2.0e3, 0.87),
    ("polarized_bending", 4.0e3, 1.38),
    ("fin_bending_a",     4.0e3, 0.36),
    ("fin_bending_b",     4.0e3, 0.39),
]

vdofs(ns) = vcat([[3n - 2, 3n - 1, 3n] for n in ns]...)

# =============================================================================
# 2. STATIC VTK MODE EXPORT
# =============================================================================

# Ecrit l'assemblage de N cellules (tets lineaires = coins) avec le mode u, lambda
# et la contrainte complexe σc (n×6 Voigt [xx,yy,zz,..3 cisaillements]).
function write_mode_vtk(path, nodes, elems, u, σc, λ, d, N)
    nn = size(nodes, 1); ne = size(elems, 1)
    pts  = Array{Float64}(undef, 3, N * nn)         # TOUS les noeuds (tets quadratiques)
    disp = Array{Float64}(undef, 3, N * nn)
    szz  = Array{Float64}(undef, N * nn)            # sigma_zz
    svm  = Array{Float64}(undef, N * nn)            # von Mises
    for k in 0:N-1
        ph = λ^k; off = k * nn
        for n in 1:nn
            pts[1, off+n] = nodes[n, 1]
            pts[2, off+n] = nodes[n, 2]
            pts[3, off+n] = nodes[n, 3] + k * d
            disp[1, off+n] = real(u[3n-2] * ph)
            disp[2, off+n] = real(u[3n-1] * ph)
            disp[3, off+n] = real(u[3n]   * ph)
            s = real.(view(σc, n, :) .* ph)         # contrainte reelle a la cellule k
            szz[off+n] = s[3]
            svm[off+n] = sqrt(0.5 * ((s[1]-s[2])^2 + (s[2]-s[3])^2 + (s[3]-s[1])^2)
                              + 3 * (s[4]^2 + s[5]^2 + s[6]^2))
        end
    end
    for A in (disp, szz, svm)                        # garde-fou : pas de NaN/Inf
        replace!(A, NaN => 0.0, Inf => 0.0, -Inf => 0.0)
    end
    szz ./= max(maximum(abs.(szz)), eps())           # normalise pour ParaView
    svm ./= max(maximum(svm), eps())
    cells = Vector{MeshCell{VTKCellType,Vector{Int}}}(undef, N * ne)
    c = 1
    for k in 0:N-1
        off = k * nn
        for e in 1:ne
            conn = [elems[e, TET10_VTK[j]] + off for j in 1:10]
            cells[c] = MeshCell(VTKCellTypes.VTK_QUADRATIC_TETRA, conn); c += 1
        end
    end
    vtk_grid(path, pts, cells) do vtk
        vtk["displacement"] = disp
        vtk["disp_mag"] = vec(sqrt.(sum(disp .^ 2, dims = 1)))
        vtk["sigma_zz"] = szz
        vtk["von_mises"] = svm
    end
end

# =============================================================================
# 3. ANIMATED VTK MODE EXPORT
# =============================================================================

# Serie temporelle .pvd : geometrie DEJA deformee (pre-warpee, amplitude amp) sur
# une periode (M images de phase theta=2pi*m/M), deplacement instantane
#   Re(u * lambda^k * e^{i theta}).  Tetraedres LINEAIRES (coins 1,3,6,10) pour
# rester leger. Dans ParaView : ouvrir le .pvd, Play ; couleur sigma_zz/von_mises
# puis "Rescale to Data Range Over All Timesteps".
function write_mode_anim(path, nodes, elems, u, σc, λ, d, N, M, amp)
    ne = size(elems, 1)
    corners = sort(unique(vec(elems[:, [1, 3, 6, 10]])))   # vrais coins Tet10
    remap = Dict(c => i for (i, c) in enumerate(corners)); ncn = length(corners)
    cells = Vector{MeshCell{VTKCellType,Vector{Int}}}(undef, N * ne)
    c = 1
    for k in 0:N-1, e in 1:ne                               # connectivite constante
        conn = [remap[elems[e, col]] + k * ncn for col in (1, 3, 6, 10)]
        cells[c] = MeshCell(VTKCellTypes.VTK_TETRA, conn); c += 1
    end
    paraview_collection(path) do pvd
        for m in 0:M-1
            ph0 = cis(2π * m / M)                           # e^{i theta}
            pts  = Array{Float64}(undef, 3, N * ncn)
            disp = Array{Float64}(undef, 3, N * ncn)
            szz  = Array{Float64}(undef, N * ncn)
            svm  = Array{Float64}(undef, N * ncn)
            for k in 0:N-1
                ph = λ^k * ph0; off = k * ncn
                for (i, cc) in enumerate(corners)
                    dx = real(u[3cc-2]*ph); dy = real(u[3cc-1]*ph); dz = real(u[3cc]*ph)
                    pts[1, off+i] = nodes[cc,1] + amp*dx
                    pts[2, off+i] = nodes[cc,2] + amp*dy
                    pts[3, off+i] = nodes[cc,3] + k*d + amp*dz
                    disp[1, off+i] = dx; disp[2, off+i] = dy; disp[3, off+i] = dz
                    s = real.(view(σc, cc, :) .* ph)
                    szz[off+i] = s[3]
                    svm[off+i] = sqrt(0.5*((s[1]-s[2])^2+(s[2]-s[3])^2+(s[3]-s[1])^2)
                                      + 3*(s[4]^2+s[5]^2+s[6]^2))
                end
            end
            for A in (pts, disp, szz, svm)
                replace!(A, NaN => 0.0, Inf => 0.0, -Inf => 0.0)
            end
            vtk = vtk_grid("$(path)_t$(lpad(m,2,'0'))", pts, cells)
            vtk["displacement"] = disp
            vtk["sigma_zz"] = szz
            vtk["von_mises"] = svm
            pvd[m] = vtk
        end
    end
end

# =============================================================================
# 4. CALIBRATED VISUALIZATION CELL
# =============================================================================

elems, nodes, iB, iF, iI = generate_heat_exchanger_tube_mesh("", :Tet10, 2;
                                                             mesh_h = MH, mesh_h_max = 2 * MH)
cell = apply_hysteretic_damping(build_heat_cell(elems, nodes, iB, iF, iI; eta = ETA), ETA)
d  = cell.params.L
nn = size(nodes, 1)
dB = vdofs(iB); dFr = vdofs(iF); dI = vdofs(iI)
@printf("[fig5] cellule Tet10: %d noeuds, %d elems, interface=%d | N=%d cellules, d=%.1fmm\n",
        nn, size(elems, 1), length(iB), NCELL, d * 1e3)
mat3d  = ElasticMaterial(3; E = 69.0e9, ν = 0.35, ρ = 2700.0)   # pour recover_field_values
geom3d = precompute_geometric_data(:Tet10, 2, 3, elems, nodes, mat3d)
# amplitude de pre-warp pour l'animation : ~12% du rayon max (deplacement normalise a 1)
const AMP = 0.12 * maximum(sqrt.(nodes[:, 1] .^ 2 .+ nodes[:, 2] .^ 2))
mkpath(OUTDIR); mkpath(ANIMDIR)

# =============================================================================
# 5. INTERFACE MODE-IDENTIFICATION PATTERNS
# =============================================================================

xb = nodes[iB, 1]; yb = nodes[iB, 2]; rb = sqrt.(xb .^ 2 .+ yb .^ 2)
nb = length(iB)
pat_ax = zeros(3nb); pat_rot = zeros(3nb); pat_tx = zeros(3nb); pat_ty = zeros(3nb)
finmask = falses(3nb)
for i in 1:nb
    pat_ax[3i] = 1.0                                  # translation axiale -> compression
    pat_rot[3i-2] = -yb[i]; pat_rot[3i-1] = xb[i]     # rotation rigide -> torsion
    pat_tx[3i-2] = 1.0; pat_ty[3i-1] = 1.0            # translation transverse -> flexion
    rb[i] > 9.7e-3 && (finmask[3i-2] = finmask[3i-1] = finmask[3i] = true)  # ailette (r>Rout)
end
macv(q, p) = abs(dot(p, q))^2 / (real(dot(q, q)) * dot(p, p))
finfrac(q) = sum(abs2, q[finmask]) / sum(abs2, q)

# =============================================================================
# 6. INTERIOR RECOVERY AND TARGET-MODE EXPORT
# =============================================================================

# recouvre l'interieur + ecrit le .vtu d'un mode
function emit(name, m, f, ω, Fii, DIM)
    φ = ComplexF64.(m.qL); λ = ComplexF64(m.lambda)
    qI = -(Fii \ (DIM * vcat(φ, λ .* φ)))
    u = zeros(ComplexF64, 3nn); u[dB] = φ; u[dFr] = λ .* φ; u[dI] = qI
    u ./= maximum(abs.(u))
    # contrainte : recouvre sur Re(u) et Im(u) -> contrainte complexe (C reel, lineaire)
    σRe = recover_field_values(mat3d, elems, nodes, (U = real(u),), geom3d).stress
    σIm = recover_field_values(mat3d, elems, nodes, (U = imag(u),), geom3d).stress
    σc  = σRe .+ im .* σIm
    @printf("  %-18s f=%.0fkHz cp=%.2f |lambda|=%.3f fin=%.2f eps=%.1e -> .vtu\n",
            name, f/1e3, ω/real(m.k)/1e3, abs(λ), finfrac(φ), m.eps_err)
    write_mode_vtk(joinpath(OUTDIR, "fig5_$(name)"), nodes, elems, u, σc, λ, d, NCELL)
    write_mode_anim(joinpath(ANIMDIR, "fig5_$(name)_anim"), nodes, elems, u, σc, λ, d,
                    NANIM, MANIM, AMP)
end

# =============================================================================
# 7. TARGET-FREQUENCY ORCHESTRATION
# =============================================================================

for f in unique(t[2] for t in TARGETS)
    ω = 2π * f
    b  = PeriodicStructures.boundary_D_blocks_sparse(cell, ω; condensation = :exact_sparse)
    ms = PeriodicStructures.alvaro_modes_from_blocks(cell, ω, b...; nev = 120, phi = π / 2,
                                       partial_solver = :arnoldi, tol = 1e-11)
    DII = cell.KII .- ω^2 .* cell.MII
    DIM = cell.KIM .- ω^2 .* cell.MIM
    Fii = lu(DII)
    prop = [m for m in ms if real(m.k) > 1e-6 && abs(imag(m.k)) * 8.686 < 30]
    isempty(prop) && (@printf("  f=%.0fkHz : aucun mode propagatif\n", f/1e3); continue)
    φs = [ComplexF64.(m.qL) for m in prop]
    if isapprox(f, 4.0e3)
        emit("compression",       prop[argmax([macv(φ, pat_ax) for φ in φs])], f, ω, Fii, DIM)
        emit("polarized_bending", prop[argmax([max(macv(φ, pat_tx), macv(φ, pat_ty)) for φ in φs])], f, ω, Fii, DIM)
        ford = sortperm([finfrac(φ) for φ in φs]; rev = true)
        emit("fin_bending_a", prop[ford[1]], f, ω, Fii, DIM)
        emit("fin_bending_b", prop[ford[2]], f, ω, Fii, DIM)
    else  # 2 kHz
        emit("torsion", prop[argmax([macv(φ, pat_rot) for φ in φs])], f, ω, Fii, DIM)
        emit("bending", prop[argmax([max(macv(φ, pat_tx), macv(φ, pat_ty)) for φ in φs])], f, ω, Fii, DIM)
    end
end
println("[fig5] VTU ecrits dans ", OUTDIR, " (ParaView: Warp By Vector = displacement)")
