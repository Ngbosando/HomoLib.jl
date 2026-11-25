include(joinpath(@__DIR__, "wfem_bihelical.jl"))
using .BiHelical, Printf
import CairoMakie
const CB = CairoMakie

# =============================================================================
# 1. REFERENCE CELL GEOMETRY
# =============================================================================

# Fig. 7 reference spiral strand geometry (Sec. 4.2), delta applied
r0=1.0; r1=0.5; r2=0.5; delta=0.04
R1 = (r0+r1)-delta; R2 = (R1+r1+r2)-delta
phi1 = deg2rad(35.0)
phi2 = -atan(R2*tan(phi1)/(2*R1))
sys = BiHelicalSystem(LayerHelix(R1, phi1, 6), LayerHelix(R2, phi2, 12))
dl1, dl2 = cell_lengths(sys)
@printf("dl1=%.4f dl2=%.4f  l1=%.3f L1=%.3f l2=%.3f L2=%.3f\n",
        dl1, dl2, sys.l1, sys.L1, sys.l2, sys.L2)

fig = CB.Figure(size=(820,720))
ax = CB.Axis3(fig[1,1]; xlabel="x", ylabel="y", zlabel="z",
              title="Cellule unité bi-hélicoïdale (Fig. 3) — 4 hélicoïdes + centrelines")

rmax = R2 + r2
rs = range(0.0, rmax; length=24)

# =============================================================================
# 2. BI-HELICAL CUTTING SURFACES
# =============================================================================

# cutting surfaces Gamma^pm_1 (param by xi2,r) and Gamma^pm_2 (param by xi1,r)
function surf(alpha, sgn, color)
    other_max = alpha==1 ? dl2/2 : dl1/2
    os = range(-other_max, other_max; length=24)
    X=[cutting_surface_point(sys,alpha,sgn,o,r)[1] for r in rs, o in os]
    Y=[cutting_surface_point(sys,alpha,sgn,o,r)[2] for r in rs, o in os]
    Z=[cutting_surface_point(sys,alpha,sgn,o,r)[3] for r in rs, o in os]
    CB.surface!(ax, X, Y, Z; colormap=[color,color], transparency=true, alpha=0.35)
end
surf(1,+1,(:red,0.35)); surf(1,-1,(:red,0.35))
surf(2,+1,(:blue,0.35)); surf(2,-1,(:blue,0.35))

# =============================================================================
# 3. WIRE AND CORE CENTERLINES
# =============================================================================

# Only the reference wires inside THIS cell: layer1 i=1 over xi1, layer2 j=1
# over xi2 (with the other xi=0). They span exactly the helicoid wedge.
xs1 = range(-dl1/2, dl1/2; length=60)
xs2 = range(-dl2/2, dl2/2; length=60)
P1=[wire_centerline_point(sys,1,1,x) for x in xs1]
CB.lines!(ax, [p[1] for p in P1],[p[2] for p in P1],[p[3] for p in P1];
          color=:black, linewidth=4, label="couche 1 (i=1)")
P2=[wire_centerline_point(sys,2,1,x) for x in xs2]
CB.lines!(ax, [p[1] for p in P2],[p[2] for p in P2],[p[3] for p in P2];
          color=:green, linewidth=4, label="couche 2 (j=1)")
# core centreline (straight along z, within cell z-range)
zc = [cutting_surface_point(sys,1,s,0.0,0.0)[3] for s in (-1,1)]
CB.lines!(ax, [0,0],[0,0],[minimum(zc),maximum(zc)]; color=:gray, linewidth=4, label="cœur")
CB.axislegend(ax)

# =============================================================================
# 4. PNG EXPORT
# =============================================================================

CB.save(joinpath(@__DIR__,"figure","fig3","bihelical_cell_view.png"), fig)
println("Saved ", joinpath(@__DIR__, "figure", "fig3", "bihelical_cell_view.png"))
