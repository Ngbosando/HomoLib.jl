# =====================================================================
# Helical seven-wire strand (alpha = 7.9 deg, twisting system) :
# WFEM vs corrected SAFE, IDENTICAL configuration
#   geometry : r0=2.7mm, r1=0.967 r0, R=r0+r1, L=2piR/tan(phi)
#   material : E=2.17e11, nu=0.28, rho=7800
#   contact  : point (single welded node), no prestress
#   plotted in (Omega, vp/cs) and (Omega, ve/cs) like parallel7.
# The WFEM must converge to the SAFE (reference) non-dim phase velocities.
# =====================================================================
using Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie
import CairoMakie
const CH = CairoMakie
const HH = @__DIR__

include(joinpath(HH, "..", "cable7", "wfem_cable7_twisted.jl"))
include(joinpath(HH, "..", "cable7", "wfem_cable7_benchmark.jl"))
include(joinpath(HH, "..", "..", "safe", "safe2d_treyssede2010.jl"))
include(joinpath(HH, "..", "..", "common", "wave_speeds.jl"))

# 1. HELICAL SEVEN-WIRE SAFE-WFEM COMPARISON

function compare7_helical(; r0::Float64=2.7e-3, outer_ratio::Float64=0.967,
                          E::Float64=2.17e11, nu::Float64=0.28, rho::Float64=7800.0,
                          Omega_max::Float64=2.0, safe_nk::Int=80, safe_meshratio::Float64=1/6,
                          safe_contact_ratio::Float64=1/24,
                          wfem_nfreq::Int=30, nfixed::Int=200, nev::Int=120,
                          wfem_mesh_ratio::Float64=1/5, wfem_contact_ratio::Float64=1/80,
                          cable_frac::Float64=1.0,
                          tol_unit::Float64=1.0e-2, attn_max::Float64=1.0e-4)
    cs = shear_velocity(; E=E, nu=nu, rho=rho)
    a = r0; b = outer_ratio*r0; R = a + b
    phi = deg2rad(7.9); L = 2pi*R/tan(phi); tau = 2pi/L

    # ---------- WFEM (helical, POINT contact) via the SAME pipeline as the
    # trusted parallel7 result: Tet4 + n_layers=4 + prepare_benchmark_cells
    # with conservative GBMS retention (fmax_factor=2, n_bar=2.5) to avoid the
    # spurious high-frequency modes that aggressive retention folds in. ----------
    cellW = build_cable7_cell(; element_type=:Tet4, n_layers=4, alpha_deg=7.9,
            r_center=r0, r_outer=b, helix_radius=R, cable_thickness=1.0e-3,
            E=E, nu=nu, rho=rho, contact_nodes=1, contact_half_width=nothing,
            mesh_h=r0*wfem_mesh_ratio, mesh_contact_h=r0*wfem_contact_ratio)
    cases = prepare_benchmark_cells(cellW; reductions=(:gbms,), Omega_max=Omega_max,
            nfixed=50, fmax_factor=2.0, n_bar=2.5, mac_threshold=0.6,
            initial_lcc_modes=120, max_lcc_modes=180, lcc_growth=1.5,
            lcc_eig_tol=1.0e-8, lcc_restarts=200, verbose=false)
    redW = only(cases)
    dispW = PeriodicStructures.compute_dispersion(redW.cell; Omega_min=0.02, Omega_max=Omega_max,
            n_freq=wfem_nfreq, method=:alvaro_sparse, nev=nev, vg_method=:energy,
            partial_solver=:auto, tol_unit=tol_unit, attn_max=attn_max, restarts=80)
    @printf("WFEM: tau*a=%.5f cs=%.2f ndof=%d reduced nL=%d, points=%d\n",
            cellW.params.twist_angle/cellW.params.L*a, cellW.params.cs,
            3size(cellW.nodes,1), redW.cell.params.n_left, length(dispW.Omega))

    # ---------- SAFE (helical via twisting, same geometry/material, refined contact) ----------
    sc, scn, _ = mesh_seven_wire(a, b, a*safe_meshratio; h_contact=a*safe_contact_ratio)
    ms = build_model(sc, scn; E=E, nu=nu, rho=rho, a=a, kappa=0.0, tau=tau)
    sOm=Float64[]; sVp=Float64[]; sVe=Float64[]
    for ka in range(0.01, Omega_max/0.45; length=safe_nk)
        om, V = solve_at_k(ms, ka/a; nev=80)
        for j in eachindex(om)
            w = om[j]; w>1e-6 || continue
            Om = w*a/cs; Om <= Omega_max || continue
            ve = energy_velocity(ms, ka/a, w, @view V[:,j])/cs
            push!(sOm, Om); push!(sVp, Om/ka); push!(sVe, ve)
        end
    end
    @printf("SAFE: tau*a=%.5f cs=%.2f points=%d\n", tau*a, cs, length(sOm))

    fig = CH.Figure(size=(1100,460))
    ax1 = CH.Axis(fig[1,1]; xlabel="Ω = ω a / cₛ", ylabel="vₚ / cₛ",
                  title="7 fils hélicoïdal — vitesse de phase", limits=(0,Omega_max,0,2.0))
    CH.scatter!(ax1, sOm, sVp; color=(:gray45,0.8), markersize=5, label="SAFE (réf.)")
    CH.scatter!(ax1, dispW.Omega, dispW.vp; color=(:tomato,0.85), markersize=7, marker=:xcross, label="WFEM")
    CH.axislegend(ax1; position=:rt)
    ax2 = CH.Axis(fig[1,2]; xlabel="Ω = ω a / cₛ", ylabel="vₑ / cₛ",
                  title="7 fils hélicoïdal — vitesse d'énergie", limits=(0,Omega_max,0,2.0))
    CH.scatter!(ax2, sOm, sVe; color=(:gray45,0.8), markersize=5, label="SAFE")
    CH.scatter!(ax2, dispW.Omega, dispW.vg; color=(:tomato,0.85), markersize=7, marker=:xcross, label="WFEM")
    CH.axislegend(ax2; position=:rt)
    CH.save(joinpath(HH, "figure", "fig5", "compare7_helical_vs_safe.png"), fig)
    println("Saved ", joinpath(HH, "figure", "fig5", "compare7_helical_vs_safe.png"))

    # ---------- quantitative convergence table at fixed Omega ----------
    println("\n[Convergence] lowest vp/cs at fixed Omega (bin +/-0.025):")
    @printf("  %-7s | %-32s | %-32s\n", "Omega", "SAFE vp/cs (sorted)", "WFEM vp/cs (sorted)")
    for Ot in (0.2, 0.35, 0.5, 0.75, 1.0, 1.5)
        sb = sort([sVp[i] for i in eachindex(sOm) if abs(sOm[i]-Ot)<=0.025])
        wb = sort([dispW.vp[i] for i in eachindex(dispW.Omega) if abs(dispW.Omega[i]-Ot)<=0.025])
        safe_str = join([@sprintf("%.3f",v) for v in sb[1:min(6,end)]], " ")
        wfem_str = join([@sprintf("%.3f",v) for v in wb[1:min(6,end)]], " ")
        @printf("  %-7.3f | %-32s | %-32s\n", Ot, safe_str, wfem_str)
    end
    return (wfem=dispW, safeOm=sOm, safeVp=sVp, safeVe=sVe)
end
