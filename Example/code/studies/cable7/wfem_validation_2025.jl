# =====================================================================
# WFEM validation against
#   F. Treyssede, "Elastic guided waves in a spiral wire rope: Theory
#   and modeling", Eur. J. Mech. A/Solids 115 (2026) 105821.
#
# The in-house WFEM is a single-direction (twisting / screw) Bloch-Floquet
# wave finite-element solver. It can reproduce the single-periodicity
# reference cases of the paper:
#   * Fig. 4 : single cylindrical wire  -> L(0,1), T(0,1), F(1,1)
#   * Fig. 5 : seven-wire strand (eps=0.6%) -> notch near omega r0/cs ~ 0.42
#
# Energy velocity (= group velocity for the undamped case) is the clean
# post-processed quantity: compute_dispersion + forward_propagating_modes
# + vg_method = :energy.
# =====================================================================

# 1. DEPENDENCIES AND SHARED VALIDATION CHAIN

using Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie
import CairoMakie
using CairoMakie: @L_str
const CV = CairoMakie

const HEREV = @__DIR__

# Ce script vit desormais dans studies/cable7/ : multiwire est un dossier FRERE
# (../multiwire), et wfem_cable7_twisted.jl est dans le meme dossier.
include(joinpath(HEREV, "..", "multiwire", "wfem_multiwire2010_validation.jl"))
include(joinpath(HEREV, "wfem_cable7_twisted.jl"))

# 2. FIGURE-4 SINGLE-WIRE VALIDATION

# ---- Fig. 4 : single cylindrical wire ----
function wfem_fig4_cylinder(; r0::Float64 = 2.7e-3, E::Float64 = 2.17e11,
                            nu::Float64 = 0.30, rho::Float64 = 7800.0,
                            mesh_h_ratio::Float64 = 1/6, n_layers::Int = 2,
                            Omega_min::Float64 = 0.02, Omega_max::Float64 = 1.0,
                            n_freq::Int = 40, nev::Int = 80)
    cell = Base.invokelatest(build_treyssede2008_single_wire_cell;
            a=r0, E=E, nu=nu, rho=rho, alpha_deg=0.0,
            mesh_h=r0*mesh_h_ratio, n_layers=n_layers,
            straight_cell_length_over_a=1.0, boundary_transform=:identity)
    disp = PeriodicStructures.compute_dispersion(cell; Omega_min=Omega_min, Omega_max=Omega_max,
            n_freq=n_freq, method=:alvaro_sparse, nev=nev, vg_method=:energy,
            partial_solver=:auto)
    fig = CV.Figure(size=(640,460))
    ax = CV.Axis(fig[1,1]; xlabel=L"\omega\, r_0 / c_s", ylabel=L"v_e / c_s",
                 title="Fil cylindrique seul (WFEM)",
                 limits=(0, Omega_max, 0, 2.0))
    CV.scatter!(ax, disp.Omega, disp.vg; color=(:black,0.7), markersize=6)
    # reference horizontal markers
    CV.hlines!(ax, [1.0]; color=(:gray,0.5), linestyle=:dash)        # T(0,1)
    CV.hlines!(ax, [sqrt(2*(1+nu))]; color=(:tomato,0.5), linestyle=:dash)  # bar velocity (L01 @ low f)
    CV.save(joinpath(HEREV, "figure", "fig4", "wfem_fig4_cylinder.png"), fig)
    println("Saved ", joinpath(HEREV, "figure", "fig4", "wfem_fig4_cylinder.png"),
            " ; bar velocity/cs = ", round(sqrt(2*(1+nu)), digits=4))
    return (cell=cell, disp=disp)
end

# 3. FIGURE-5 SEVEN-WIRE VALIDATION

# ---- Fig. 5 : seven-wire strand (loaded, eps = 0.6%) ----
function wfem_fig5_strand(; r0::Float64 = 2.7e-3, outer_ratio::Float64 = 0.967,
                          E::Float64 = 2.17e11, nu::Float64 = 0.28, rho::Float64 = 7800.0,
                          epsilon::Float64 = 0.006, contact_nodes::Int = 7,
                          n_layers::Int = 2, Omega_min::Float64 = 0.02,
                          Omega_max::Float64 = 1.0, n_freq::Int = 30,
                          nfixed::Int = 80, nev::Int = 80)
    cell = build_treyssede2016_fig5_cell(; element_type=:Pri6, n_layers=n_layers,
            r0=r0, outer_radius_ratio=outer_ratio, E=E, nu=nu, rho=rho,
            epsilon=epsilon, use_hertz_contact_geometry=true, contact_nodes=contact_nodes)
    @printf("[Fig.5] seven-wire (eps=%.3f) ndof=%d, tau*a=%.4f\n",
            epsilon, 3size(cell.nodes,1), cell.params.twist_angle/cell.params.L*cell.params.a)
    red = reduce_twisted7_cell(cell; reduction=:gbms, Omega_max=Omega_max,
            nfixed=nfixed, fmax_factor=6.0, n_bar=4.0,
            initial_lcc_modes=150, max_lcc_modes=350, verbose=false)
    disp = PeriodicStructures.compute_dispersion(red.cell; Omega_min=Omega_min, Omega_max=Omega_max,
            n_freq=n_freq, method=:alvaro_sparse, nev=nev, vg_method=:energy,
            partial_solver=:auto)
    fig = CV.Figure(size=(640,460))
    ax = CV.Axis(fig[1,1]; xlabel=L"\omega\, r_0 / c_s", ylabel=L"v_e / c_s",
                 title="Toron 7 fils chargé ε=0.6% (WFEM)",
                 limits=(0, Omega_max, 0, 1.8))
    CV.scatter!(ax, disp.Omega, disp.vg; color=(:black,0.6), markersize=6)
    CV.vlines!(ax, [0.42]; color=(:tomato,0.7), linestyle=:dash)
    CV.text!(ax, 0.43, 0.2; text="notch ≈ 0.42", color=:tomato, fontsize=11)
    CV.save(joinpath(HEREV, "figure", "fig5", "wfem_fig5_strand.png"), fig)
    println("Saved ", joinpath(HEREV, "figure", "fig5", "wfem_fig5_strand.png"))
    return (cell=cell, reduced=red, disp=disp)
end
