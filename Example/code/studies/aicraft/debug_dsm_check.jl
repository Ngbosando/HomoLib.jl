using LinearAlgebra

include(joinpath(@__DIR__, "fuselage_cell.jl"))
using PeriodicStructures

# =============================================================================
# 1. DEBUG WFE CELL CONSTRUCTION
# =============================================================================

function build_debug_cell()
    c = build_fuselage_cell()
    cn = c.nodes

    vd6(ns) = vcat([[6 * (n - 1) + dd for dd in 1:6] for n in ns]...)
    key(n) = (round(Int, cn[n, 2] * 1e5), round(Int, cn[n, 3] * 1e5))

    fmap = Dict(key(n) => n for n in c.ind_FRONT)
    back = collect(c.ind_BACK)
    front = [fmap[key(n)] for n in back]

    dL = vd6(back)
    dR = vd6(front)
    dI = vd6(c.ind_I)
    perm = vcat(dL, dR, dI)

    Kc = ((1 + 0.01im) .* ComplexF64.(Matrix(c.K)))[perm, perm]
    Mc = ComplexF64.(Matrix(c.M))[perm, perm]

    nL = length(dL)
    nI = length(dI)
    mst = 1:(2 * nL)
    dii = (2 * nL + 1):(2 * nL + nI)

    return (
        dofL = collect(1:nL),
        dofR = collect((nL + 1):(2 * nL)),
        dofI = collect(dii),
        KMM = Kc[mst, mst],
        MMM = Mc[mst, mst],
        KMI = Kc[mst, dii],
        KIM = Kc[dii, mst],
        KII = Kc[dii, dii],
        MMI = Mc[mst, dii],
        MIM = Mc[dii, mst],
        MII = Mc[dii, dii],
        KII_factor = factorize(Kc[dii, dii]),
        params = (L = 0.4,),
    )
end

# =============================================================================
# 2. ONE-CELL DSM SYMMETRY COMPARISON
# =============================================================================

cell = build_debug_cell()
nL = length(cell.dofL)
omega = 2pi * 100.0

Dred = PeriodicStructures.reduced_dynamic_matrix(cell, omega)
Dnone = PeriodicStructures.periodic_dsm(cell, omega, 1; symmetry = nothing)
Dvec = PeriodicStructures.periodic_dsm(cell, omega, 1; symmetry = PeriodicStructures.wfe_symmetry_reflection(nL, 6, 1))

shell_signs = ComplexF64[-1, 1, 1, 1, -1, -1]
Rshell = Diagonal(repeat(shell_signs, div(nL, 6)))
Dshell = PeriodicStructures.periodic_dsm(cell, omega, 1; symmetry = Rshell)

println("nL=", nL)
println("rel none=", norm(Dnone - Dred) / norm(Dred))
println("rel vec=", norm(Dvec - Dred) / norm(Dred))
println("rel shell=", norm(Dshell - Dred) / norm(Dred))
