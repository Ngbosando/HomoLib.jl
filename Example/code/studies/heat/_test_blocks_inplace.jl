# Regression gate for the memory-path edits (buf + views + in-place :exact
# condensation + eta_only arrays): on a small U-fin Tet10 cell WITH an interior,
# compare λ from (new η-block path on buffered/view blocks) vs (reference full
# 2n×2n path on freshly allocated blocks).
using LinearAlgebra, Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie
include(joinpath(@__DIR__, "heat_exchanger_alvaro.jl"))

# =============================================================================
# 1. SMALL REDUCED REGRESSION CELL
# =============================================================================

elements, nodes, iB, iF, iI = generate_heat_exchanger_u_fin_mesh("", :Tet10, 2;
    mesh_h = 0.4e-3, cell_length = 1.0e-3, n_z_elems = 1)
cell0 = build_heat_cell(elements, nodes, iB, iF, iI; L = 1.0e-3,
                        element_type = :Tet10, int_order = 2)
@info "u-fin cell" n = length(cell0.dofL) interior = length(cell0.dofI)

red = PeriodicStructures.cms_reduce_cell(cell0; nfixed = 30, solver = :arnoldi, storage = :dense,
                           exact_mass_projection = true, chunk_size = 256)
cell = apply_hysteretic_damping(red.cell, 0.001)
nL = length(cell.dofL)

ω = 2π * 5.0e3
nev = 24

# =============================================================================
# 2. BUFFERED IN-PLACE PATH
# =============================================================================

buf = Matrix{ComplexF64}(undef, 2nL, 2nL)
arrays = PeriodicStructures.EigenArrays(nL; eta_only = true)
b_new = PeriodicStructures.boundary_D_blocks_sparse(cell, ω; condensation = :exact, buf = buf)
m_new = PeriodicStructures.alvaro_modes_from_blocks(cell, ω, b_new...; nev = nev, phi = π/2,
    partial_solver = :arnoldi, tol = 1e-10, arrays = arrays, eta_block = true)

# =============================================================================
# 3. FRESH-BLOCK REFERENCE PATH
# =============================================================================

b_ref = PeriodicStructures.boundary_D_blocks_sparse(cell, ω; condensation = :exact)
m_ref = PeriodicStructures.alvaro_modes_from_blocks(cell, ω, b_ref...; nev = nev, phi = π/2,
    partial_solver = :arnoldi, tol = 1e-10, eta_block = false)

# =============================================================================
# 4. BLOCK AND EIGENVALUE REGRESSION CHECKS
# =============================================================================

# Blocks must be numerically identical.
db = maximum(maximum(abs.(Matrix(a) .- Matrix(b))) for (a, b) in zip(b_new, b_ref))
@printf("[gate] max block diff (buf/in-place vs fresh) = %.3e\n", db)

lam(modes) = sort(ComplexF64[m.lambda for m in modes], by = z -> (abs(z), angle(z)))
ln, lr = lam(m_new), lam(m_ref)
nm = min(length(ln), length(lr))
dl = nm == 0 ? NaN : maximum(abs.(ln[1:nm] .- lr[1:nm]))
@printf("[gate] modes new=%d ref=%d | max|Δλ| = %.3e\n", length(ln), length(lr), dl)
en = maximum(m.eps_err for m in m_new); er = maximum(m.eps_err for m in m_ref)
@printf("[gate] eps max: new=%.2e ref=%.2e\n", en, er)
ok = db < 1e-10 && dl < 1e-6
println(ok ? "[gate] PASS" : "[gate] FAIL")
exit(ok ? 0 : 1)
