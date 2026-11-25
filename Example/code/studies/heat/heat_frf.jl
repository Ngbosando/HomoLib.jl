# FRF de l'échangeur (cellule de tube à ailettes) via wfem_frf : chaîne de
# `ncells` cellules, bord gauche entraîné (déplacement axial uz), bord droit
# fixé, section observée à la cellule `kobs`. L'intérieur est réduit (CMS) puis
# amorti (η). Même scénario que beam_fig9.

# =============================================================================
# 1. GUARDED DEPENDENCIES
# =============================================================================

isdefined(@__MODULE__, :build_heat_cell) ||
    include(joinpath(@__DIR__, "heat_exchanger_alvaro.jl"))
isdefined(@__MODULE__, :wfem_frf) ||
    include(joinpath(@__DIR__, "..", "..", "FRF", "frf.jl"))
isdefined(@__MODULE__, :frf_figure) ||
    include(joinpath(@__DIR__, "..", "..", "FRF", "frf_plot.jl"))
using Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie

# =============================================================================
# 2. HEAT-EXCHANGER FRF DRIVER
# =============================================================================

"""
    run_heat_frf(; ncells, kobs, n_freq, Omega_min, Omega_max, amplitude,
                 mesh_h, cell_length, nfixed, eta, nev) -> (freqs, response)

Réponse forcée d'une chaîne de cellules d'échangeur (U-fin). L'intérieur est
réduit par CMS (`nfixed` modes), puis l'amortissement hystérétique η est
appliqué ; bord gauche entraîné axialement, bord droit fixé, section observée à
la cellule `kobs`.
"""
function run_heat_frf(; ncells::Int = 20, kobs::Int = 10,
                      n_freq::Int = 40, Omega_min::Real = 0.02, Omega_max::Real = 1.0,
                      amplitude::Real = 1.0e-5,
                      mesh_h::Real = 0.4e-3, cell_length::Real = 1.0e-3,
                      nfixed::Int = 30, eta::Real = 0.001,
                      method::Symbol = :chain, nev::Union{Nothing,Int} = nothing,
                      save_fig::Bool = true,
                      savepath::AbstractString = joinpath(@__DIR__, "figure", "frf", "heat_frf.png"))
    elements, nodes, iB, iF, iI =
        generate_heat_exchanger_u_fin_mesh("", :Tet10, 2;
            mesh_h = mesh_h, cell_length = cell_length, n_z_elems = 1)
    cell0 = build_heat_cell(elements, nodes, iB, iF, iI;
                            L = cell_length, element_type = :Tet10, int_order = 2)
    red = PeriodicStructures.cms_reduce_cell(cell0; nfixed = nfixed, solver = :arnoldi,
                               storage = :dense, exact_mass_projection = true)
    cell = red.cell                     # non amortie : η est applique dans chain_frf
    nL = length(cell.dofL)
    a = cell.params.a; cs = cell.params.cs
    Omegas = collect(range(Omega_min, Omega_max; length = n_freq))
    freqs = Omegas .* cs ./ (2π * a)
    # :chain = FEM direct exact (déplacement imposé) ; :wave = WFEM ondes §3 (force)
    exc = zeros(ComplexF64, nL); exc[3:3:end] .= amplitude       # uz (chain) / fz (wave) à gauche
    obs_idx = collect(1:nL)                                      # norme de la section
    resp = method === :wave ?
        wfem_wave_force_frf(cell, freqs, exc, ncells, kobs, obs_idx;
                            eta = eta, nev = nev === nothing ? 80 : nev) :
        chain_frf(cell, freqs, exc, ncells, kobs, obs_idx; eta = eta)
    @printf("[heat-frf] method=%s nL=%d ncells=%d kobs=%d | %d freqs, %d points valides\n",
            method, nL, ncells, kobs, n_freq, count(isfinite, resp))
    if save_fig
        frf_figure(Omegas, resp; savepath = savepath,
                   title = "Échangeur U-fin — FRF (chaîne de $ncells cellules)",
                   label = method === :wave ? "WFEM ondes (η)" : "FEM chaîne (η)")
        @printf("[heat-frf] figure: %s\n", savepath)
    end
    return freqs, resp
end

# =============================================================================
# 3. STANDALONE ENTRY POINT
# =============================================================================

# if abspath(PROGRAM_FILE) == @__FILE__
    freqs, resp = run_heat_frf()
    ok = filter(isfinite, resp)
    @printf("heat FRF : max |u| = %.3e sur %d points\n",
            isempty(ok) ? NaN : maximum(ok), length(ok))
# end
