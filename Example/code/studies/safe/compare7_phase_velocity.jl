# =====================================================================
# Seven-wire strand convergence test: SAFE vs WFEM, IDENTICAL point
# contact (single welded node), straight (Li 2017 parallel geometry,
# r0=r1=2.5 mm). Compared in the (Omega, vp/cs) plane so the fixed-k
# (SAFE) and fixed-omega (WFEM) samplings lie on the same dispersion
# surface. Li 2017 Table 1 reference points overlaid.
# =====================================================================
using Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie
import CairoMakie
const C7 = CairoMakie
const H7 = @__DIR__

include(joinpath(H7, "..", "cable7", "wfem_cable7_twisted.jl"))
include(joinpath(H7, "..", "cable7", "wfem_cable7_table1.jl"))
include(joinpath(H7, "..", "..", "safe", "safe2d_treyssede2010.jl"))
include(joinpath(H7, "..", "..", "common", "wave_speeds.jl"))

# 1. STRAIGHT SEVEN-WIRE SAFE-WFEM COMPARISON

function compare7_phase(; a::Float64=2.5e-3, E::Float64=210e9, nu::Float64=0.30,
                        rho::Float64=7800.0, Omega_max::Float64=0.6,
                        safe_nk::Int=60, wfem_nfreq::Int=20, nfixed::Int=200, nev::Int=80)
    cs = shear_velocity(; E=E, nu=nu, rho=rho)

    # ---- SAFE: point contact, ka sweep -> (Omega, vp/cs) ----
    sc, scn, _ = mesh_seven_wire(a, a, a/5; h_contact=a/14)
    ms = build_model(sc, scn; E=E, nu=nu, rho=rho, a=a, kappa=0.0, tau=0.0)
    safeOm=Float64[]; safeVp=Float64[]
    for ka in range(0.02, Omega_max/0.4; length=safe_nk)   # ka up to ~1.5 covers Omega<0.6
        om,_ = solve_at_k(ms, ka/a; nev=40)
        for w in om
            w>1e-6 || continue
            Om = w*a/cs
            Om <= Omega_max || continue
            push!(safeOm, Om); push!(safeVp, Om/ka)
        end
    end

    # ---- WFEM: point contact, GBMS reduce, Omega sweep -> (Omega, vp/cs) ----
    cellW = build_cable7_cell(; element_type=:Pri6, n_layers=2, alpha_deg=0.0,
            r_center=a, r_outer=a, helix_radius=2a, E=E, nu=nu, rho=rho,
            contact_nodes=1, contact_half_width=nothing)
    redW = reduce_twisted7_cell(cellW; reduction=:gbms, Omega_max=Omega_max, nfixed=nfixed,
            fmax_factor=10.0, n_bar=8.0, initial_lcc_modes=300, max_lcc_modes=700, verbose=false)
    dispW = PeriodicStructures.compute_dispersion(redW.cell; Omega_min=0.02, Omega_max=Omega_max,
            n_freq=wfem_nfreq, method=:alvaro_sparse, nev=nev, vg_method=:none,
            partial_solver=:auto)

    # ---- Li 2017 reference (Omega=0.2) ----
    li_ka = [0.124416, 0.327874, 0.396855, 0.396893]
    li_vp = [0.2/k for k in li_ka]

    fig = C7.Figure(size=(720,540))
    ax = C7.Axis(fig[1,1]; xlabel="ω a / cₛ", ylabel="vₚ / cₛ",
                 title="Toron 7 fils droit, contact ponctuel : SAFE vs WFEM",
                 limits=(0, Omega_max, 0, 2.0))
    C7.scatter!(ax, safeOm, safeVp; color=(:gray45,0.8), markersize=6, label="SAFE")
    C7.scatter!(ax, dispW.Omega, dispW.vp; color=(:tomato,0.85), markersize=7,
                marker=:xcross, label="WFEM")
    C7.scatter!(ax, fill(0.2,4), li_vp; color=:blue, markersize=12, marker=:diamond,
                label="Li 2017 (réf.)")
    C7.axislegend(ax; position=:rt)
    C7.save(joinpath(H7, "figure", "fig9", "compare7_phase_velocity.png"), fig)
    println("Saved ", joinpath(H7, "figure", "fig9", "compare7_phase_velocity.png"))
    @printf("SAFE pts=%d, WFEM pts=%d, WFEM reduced nL=%d\n",
            length(safeOm), length(dispW.Omega), redW.cell.params.n_left)
    return (safeOm=safeOm, safeVp=safeVp, wfem=dispW, li_vp=li_vp)
end
