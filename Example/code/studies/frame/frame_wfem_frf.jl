# WFEM pour la FRF du frame 2D (Silva-Mencik-Arruda 2015) : la DSM d'une structure
# periodique par modes d'ondes (Eq. 23) vit desormais dans le module WFEM
# (`periodic_dsm`). Ici on se contente de : (1) batir la cellule WFE au bon format,
# (2) appeler la DSM, (3) la VALIDER contre la condensation FE exacte d'une bande.
using HomoLib, LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "..", "..", "mesh", "article_2d_frame.jl"))
using PeriodicStructures
using PeriodicStructures: periodic_dsm, periodic_wave_modes, wfe_symmetry_reflection

# =============================================================================
# 1. MATERIAL PARAMETERS
# =============================================================================

const E = 2.1e11; const NU = 0.3; const RHO = 7850.0; const ETA = 0.01
mat = ElasticMaterial(2; E = E, ν = NU, ρ = RHO, stress = true)

# =============================================================================
# 2. PERIODIC WFE CELL
# =============================================================================

# Cellule WFE au format module (dofL/dofR/dofI, KMM/MMM, ...). Amortissement
# hysteretique s=1+iη bake dans KMM -> reduced_dynamic_matrix donne (1+iη)K-ω²M.
function build_frame_cell(; delta = 0.01, width = 0.4, n_width = 20)
    sub = frame_substructure("", delta = delta, width = width, n_width = n_width,
                             n_length = 1, element_family = :Quad, element_order = 1)
    geom = precompute_geometric_data(:Quad4, 2, 2, sub.elements, sub.nodes, mat)
    asm  = assemble_KMF(sub.elements, sub.nodes, mat, 2, geom; compute_mass = :consistent)
    vd(ns) = vcat([[2i - 1, 2i] for i in ns]...)
    dofL = vd(sub.ind_BACK); dofR = vd(sub.ind_FRONT); dofI = vd(sub.ind_I)  # tries par y
    nL = length(dofL); nI = length(dofI)
    perm = vcat(dofL, dofR, dofI)
    Kc = ((1 + im * ETA) .* ComplexF64.(Matrix(asm.K)))[perm, perm]
    Mc = ComplexF64.(Matrix(asm.M))[perm, perm]
    mst = collect(1:2nL); dI = collect((2nL + 1):(2nL + nI)); e = isempty(dI)
    return (dofL = collect(1:nL), dofR = collect((nL + 1):2nL), dofI = dI,
            KMM = Kc[mst, mst], MMM = Mc[mst, mst],
            KMI = e ? zeros(ComplexF64, 2nL, 0) : Kc[mst, dI],
            KIM = e ? zeros(ComplexF64, 0, 2nL) : Kc[dI, mst],
            KII = e ? zeros(ComplexF64, 0, 0)   : Kc[dI, dI],
            MMI = e ? zeros(ComplexF64, 2nL, 0) : Mc[mst, dI],
            MIM = e ? zeros(ComplexF64, 0, 2nL) : Mc[dI, mst],
            MII = e ? zeros(ComplexF64, 0, 0)   : Mc[dI, dI],
            KII_factor = e ? nothing : factorize(Kc[dI, dI]),
            params = (L = delta,))
end

cell = build_frame_cell()
n = length(cell.dofL)
Rsym = wfe_symmetry_reflection(n, 2, 1)            # cellule sym L-R, propagation x
@printf("[wfem] cellule : n_L=%d n_R=%d interieur=%d\n", n, length(cell.dofR), length(cell.dofI))

# =============================================================================
# 3. COMPLETE FE STRIP REFERENCE
# =============================================================================

# Bande de N cellules, encastree a gauche, forcee a droite.
#   DSM-WFE : qL=0 -> DRR qR = FR ;  FE direct : maillage complet de la bande.
function fe_strip(Ncell)   # rectangle 0.4(y) x Ncell*delta(x), 20 x Ncell Quad4
    Lx = Ncell * 0.01
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("strip"); g = gmsh.model.geo
    a=g.addPoint(0,0,0); b=g.addPoint(Lx,0,0); c=g.addPoint(Lx,0.4,0); d=g.addPoint(0,0.4,0)
    l1=g.addLine(a,b); l2=g.addLine(b,c); l3=g.addLine(c,d); l4=g.addLine(d,a)
    s=g.addPlaneSurface([g.addCurveLoop([l1,l2,l3,l4])])
    g.mesh.setTransfiniteCurve(l1,Ncell+1); g.mesh.setTransfiniteCurve(l3,Ncell+1)
    g.mesh.setTransfiniteCurve(l2,21); g.mesh.setTransfiniteCurve(l4,21)
    g.mesh.setTransfiniteSurface(s,"Left",[a,b,c,d]); g.mesh.setRecombine(2,s); g.synchronize()
    gmsh.model.mesh.generate(2)
    nd=article_extract_nodes_2d(); el=article_extract_surface_elements(:Quad4,1); gmsh.finalize()
    used=sort(unique(vec(Int.(el)))); rmp=Dict(o=>i for (i,o) in enumerate(used))
    nd[used,:], reshape([rmp[Int(e)] for e in vec(el)], size(el)), Lx
end

const NCELL = 50
nd, el, Lx = fe_strip(NCELL)
geomS = precompute_geometric_data(:Quad4, 2, 2, el, nd, mat)
asmS = assemble_KMF(el, nd, mat, 2, geomS; compute_mass=:consistent)
KS, MS = asmS.K, asmS.M; ndofS = size(KS,1)
vdofs(ns) = vcat([[2i-1, 2i] for i in ns]...)
leftN  = sort([i for i in 1:size(nd,1) if abs(nd[i,1])    < 1e-9], by=i->nd[i,2])
rightN = sort([i for i in 1:size(nd,1) if abs(nd[i,1]-Lx) < 1e-9], by=i->nd[i,2])
Rdof_fe = vdofs(rightN)
obs = 2 * rightN[argmin(abs.(nd[rightN,2] .- 0.2))] - 1   # ux au milieu du bord droit (axial)
FR = zeros(ComplexF64, n);      FR[1:2:end] .= 1.0
Fg = zeros(ComplexF64, ndofS);  Fg[Rdof_fe[1:2:end]] .= 1.0
bcS = DirichletBC(leftN, [true,true], [0.0,0.0], 2)
obs_dsm = findfirst(==(obs), Rdof_fe)

# =============================================================================
# 4. DSM MATRIX VALIDATION
# =============================================================================

# DSM par condensation FE vs Eq.23 (module) a 1 kHz (doivent etre egales).
let ω0 = 2π * 1000.0
    ends = vcat(vdofs(leftN), vdofs(rightN)); interior = setdiff(1:ndofS, ends)
    Df = ComplexF64.(KS) .* (1 + im*ETA) .- ω0^2 .* ComplexF64.(MS)
    Dee=Matrix(Df[ends,ends]); Dei=Matrix(Df[ends,interior])
    Die=Matrix(Df[interior,ends]); Dii=Matrix(Df[interior,interior])
    D_FE = Dee - Dei * (Dii \ Die)
    D_s = periodic_dsm(cell, ω0, NCELL; symmetry = Rsym)
    nf = norm(D_FE)
    @printf("[wfem] DEBUG @1kHz : ||D_FE-D_s||/||D_FE||=%.2e  symetrie ||D_s-D_s'||/||D_s||=%.2e\n",
            norm(D_FE - D_s)/nf, norm(D_s - transpose(D_s))/norm(D_s))
    b(X,i,j) = X[(i-1)*n+1:i*n, (j-1)*n+1:j*n]
    for i in 1:2, j in 1:2
        @printf("   bloc(%d,%d) : ||FE-s||/||FE||=%.2e\n", i, j, norm(b(D_FE,i,j)-b(D_s,i,j))/norm(b(D_FE,i,j)))
    end
end

# =============================================================================
# 5. FORCED-RESPONSE VALIDATION
# =============================================================================

@printf("[wfem] VALIDATION bande %d cellules (%.2f m) : DSM-WFE vs FE\n", NCELL, Lx)
println("   f(Hz)   |u| DSM-WFE   |u| FE        ecart rel")
sFE = 1 + im*ETA
for f in (300.0, 800.0, 1500.0, 3000.0, 6000.0)
    ω = 2π*f
    Ds = periodic_dsm(cell, ω, NCELL; symmetry = Rsym)
    qR = Ds[n+1:2n, n+1:2n] \ FR                       # qL=0 -> DRR qR = FR
    uw = abs(qR[obs_dsm])
    D = ComplexF64.(KS).*sFE .- ω^2 .* ComplexF64.(MS)
    u = solve!(D, Fg, zeros(ComplexF64,ndofS), [bcS])
    uf = abs(u[obs])
    @printf("   %5.0f   %.4e   %.4e   %.1e\n", f, uw, uf, abs(uw-uf)/uf)
end
