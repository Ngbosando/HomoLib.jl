# Reproduce Gavilán Rojas 2024 Fig. 8(b,c): dispersion of the FULLY-SPECIFIED
# homogeneous steel beam (the paper's clean validation case — no unknown
# geometry). Unit cell d=3 mm, thickness t=10 mm, quadratic triangles (Tri6),
# steel E=210 GPa ν=0.3 ρ=7850 loss η=0.002, n=42 interface DOFs.
# Fig. 8(c) uses mu(delta_phi), delta_phi = 1e-6, with ArnoldiMethod.jl and
# 16 eigenpairs. All recovered partial-spectrum modes are plotted, including
# evanescent modes, and colored by their eigenvector error.
using LinearAlgebra, SparseArrays, Printf, CairoMakie
import HomoLib
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
using PeriodicStructures

# =============================================================================
# 1. ARTICLE PARAMETERS
# =============================================================================

const d = 3.0e-3; const t = 10.0e-3
const E = 210.0e9; const nu = 0.3; const rho = 7850.0; const eta = 0.002
const PLANE_STRESS = true        # true = plane stress, false = plane strain

# =============================================================================
# 2. TRI6 MESH AND FE ASSEMBLY
# =============================================================================

# Structured Tri6 rectangle (nx=3, ny=10 => left edge 21 nodes => n=42 interface).
nodes, conn = HomoLib.stokes_mesh_tri6(3, 10; x_max = d, y_max = t)
bs = HomoLib.stokes_boundary_sets(nodes; x_right = d, y_top = t)
@printf("[beam] nodes=%d elems=%d | left=%d right=%d ⇒ interface n=%d (paper 42)\n",
        size(nodes,1), size(conn,1), length(bs.left), length(bs.right), 2*length(bs.left))

mat = ElasticMaterial(2; E = E, ν = nu, ρ = rho, stress = PLANE_STRESS)
geom = precompute_geometric_data(:Tri6, 2, 2, conn, nodes, mat)
asm = assemble_KMF(conn, nodes, mat, 2, geom; compute_mass = :consistent)
K = asm.K; M = asm.M

# =============================================================================
# 3. PERIODIC WFE CELL
# =============================================================================

vdofs(ns) = vcat(([2(Int(n)-1)+1, 2(Int(n)-1)+2] for n in ns)...)
# left[k] and right[k] are at the same y (structured grid, row-major) ⇒ paired.
dofL = vdofs(bs.left); dofR = vdofs(bs.right)
allb = Set(vcat(dofL, dofR))
dofI = [i for i in 1:size(K,1) if !(i in allb)]
nL = length(dofL)
perm = vcat(dofL, dofR, dofI)
Kp = K[perm, perm]; Mp = M[perm, perm]
L_idx = 1:nL; R_idx = nL+1:2nL; I_idx = 2nL+1:length(perm); master = vcat(L_idx, R_idx)
s = ComplexF64(1, eta)
cell = (dofL = collect(L_idx), dofR = collect(R_idx), dofI = collect(I_idx), master = collect(master),
        KMM = s .* ComplexF64.(Kp[master,master]), MMM = Mp[master,master],
        KMI = s .* ComplexF64.(Kp[master,I_idx]),  MMI = Mp[master,I_idx],
        KIM = s .* ComplexF64.(Kp[I_idx,master]),  MIM = Mp[I_idx,master],
        KII = s .* ComplexF64.(Kp[I_idx,I_idx]),   MII = Mp[I_idx,I_idx],
        KII_factor = nothing,
        params = (L = d, a = d, cs = sqrt(E/(2rho*(1+nu))), E = E, nu = nu, rho = rho, eta = eta),
        n_interface = nL)
@printf("[beam] plane %s | interface n=%d interior=%d\n",
        PLANE_STRESS ? "STRESS" : "STRAIN", nL, length(dofI))

# bar-speed anchor (geometry-independent): plane-stress plate longitudinal speed
cl = PLANE_STRESS ? sqrt(E/(rho*(1-nu^2))) : sqrt(E*(1-nu)/(rho*(1+nu)*(1-2nu)))
@printf("[beam] longitudinal anchor cl = %.0f m/s = %.2f m/ms\n", cl, cl/1e3)

# =============================================================================
# 4. PARTIAL-SPECTRUM DISPERSION SWEEP
# =============================================================================

fmin = 1.0e2
fmax = 4.0e5
nfreq = 300
nev = 16
delta_phi = 1.0e-6
cp_max = 8.0e3
freqs = collect(range(fmin, fmax; length = nfreq))
nLh = length(cell.dofL)
arrays = PeriodicStructures.EigenArrays(nLh)
F = Float64[]; CP = Float64[]; EPS = Float64[]
t0 = time()
for (i,f) in enumerate(freqs)
    ω = 2π*f
    b = PeriodicStructures.boundary_D_blocks_sparse(cell, ω; condensation = :exact_sparse)
    modes = PeriodicStructures.alvaro_modes_from_blocks(cell, ω, b...; nev = nev, phi = delta_phi,
        partial_solver = :arnoldi, tol = 1e-11, arrays = arrays)
    for m in modes
        kr = real(m.k); kr > 1e-6 || continue
        cp = ω/kr; (0 < cp <= cp_max) || continue
        push!(F,f); push!(CP,cp); push!(EPS,m.eps_err)
    end
    i % 50 == 0 && @printf("   f=%.0f kHz (%d/%d) pts=%d elapsed=%.0fs\n", f/1e3, i, nfreq, length(F), time()-t0)
end
@printf("[beam] %d points, %.1fs\n", length(F), time()-t0)

# =============================================================================
# 5. DISPERSION PNG
# =============================================================================

fig = Figure(size=(760,520), fontsize=14)
ax = Axis(fig[1,1]; xlabel="Frequency f [kHz]", ylabel="Phase velocity cp [m/ms]",
    title=@sprintf("Homogeneous beam Fig. 8(c) - mu(delta phi)+Arnoldi (plane %s, n=%d)",
                   PLANE_STRESS ? "stress" : "strain", nLh))
sc = scatter!(ax, F./1e3, CP./1e3; color=clamp.(EPS,1e-13,1e-1), colormap=:turbo,
    colorscale=log10, colorrange=(1e-13,1e-1), markersize=5)
Colorbar(fig[1,2], sc; label="eigenvector error ε")
xlims!(ax, 0, fmax/1e3); ylims!(ax, 0, 8)
out = joinpath(@__DIR__, "figure", "fig8", "beam_fig8_dispersion.png")
mkpath(dirname(out))
save(out, fig); println("[beam] saved ", out)
