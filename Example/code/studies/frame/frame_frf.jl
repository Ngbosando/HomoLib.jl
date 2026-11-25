# FRF de reference FE du frame 2D (Silva-Mencik-Arruda 2015, §6.1, Fig. 6a).
# ETAPE 3 : on part des matrices M, K, F (frame_matrices.jl), on applique
# l'encastrement (groupe physique Clamp_left_bottom_edge) via DirichletBC, et on
# resout D(ω)u = F (D = K(1+iη) - ω²M) par le solveur HomoLib `solve!` sur
# [110, 10000] Hz. On trace la vitesse-y |ωu| au coin bas-droit (bord charge).
include(joinpath(@__DIR__, "frame_matrices.jl"))   # -> nodes, elements, pg, loadnodes, K, M, F
using CairoMakie

# =============================================================================
# 1. FRF PARAMETERS
# =============================================================================

const ETA = 0.01
const THK = 0.001          # epaisseur physique (plane stress) : D = t*(K(1+iη)-ω²M)
const FRAME_FE_DF = 10.0                              # pas frequentiel [Hz] (article : 10)
ndof = size(K, 1)

# =============================================================================
# 2. DIRICHLET BOUNDARY CONDITIONS
# =============================================================================

# Encastrement : groupe physique, ux = uy = 0.
clampnodes = pg["Clamp_left_bottom_edge"]
bc = DirichletBC(clampnodes, [true, true], [0.0, 0.0], 2)
@printf("[frame-frf] encastrement : %d noeuds (groupe Clamp, y∈[%.2f,%.2f])\n",
        length(clampnodes), minimum(nodes[clampnodes, 2]), maximum(nodes[clampnodes, 2]))

# =============================================================================
# 3. RESPONSE OBSERVATION
# =============================================================================

# Coin exterieur (x max) du bord charge.
obsnode = loadnodes[argmax(nodes[loadnodes, 1])]
obs_uy  = 2 * obsnode
@printf("[frame-frf] observation : noeud %d (x=%.2f y=%.2f), vitesse uy\n",
        obsnode, nodes[obsnode, 1], nodes[obsnode, 2])

# =============================================================================
# 4. COMPLETE FE FREQUENCY SWEEP
# =============================================================================

# D(ω)u = F via solve! (HomoLib).
freqs  = collect(110:FRAME_FE_DF:10000.0)
vel_db = fill(NaN, length(freqs))
Fc = ComplexF64.(F)
s  = 1 + im * ETA
t0 = time()
for (i, f) in enumerate(freqs)
    ω = 2π * f
    D = THK .* (K .* s .- ω^2 .* M)            # raideur dynamique physique (epaisseur t)
    u = solve!(D, Fc, zeros(ComplexF64, ndof), [bc])
    vel_db[i] = 20 * log10(abs(ω * u[obs_uy]))
    i % 100 == 0 && @printf("   f=%.0f Hz (%d/%d) %.0fs\n", f, i, length(freqs), time() - t0)
end
@printf("[frame-frf] %d freqs, %.1fs | vitesse %.1f .. %.1f dB\n",
        length(freqs), time() - t0, minimum(vel_db), maximum(vel_db))

# =============================================================================
# 5. DIGITIZED REFERENCE AND NUMERICAL EXPORT
# =============================================================================

# Courbe FE de reference digitisee (article Fig. 6a, panel 6a, FE_solution_black).
figdir = joinpath(@__DIR__, "figure", "fig6")
digpath = joinpath(@__DIR__, "figure", "digitized", "frame_figure6_digitized.csv")
mkpath(figdir)
df = Float64[]; ddb = Float64[]
for ln in eachline(digpath)
    p = split(ln, ',')
    (length(p) >= 4 && p[1] == "6a_FRF_2D_frame" && p[2] == "FE_solution_black") || continue
    (isempty(p[3]) || isempty(p[4])) && continue
    push!(df, parse(Float64, p[3])); push!(ddb, parse(Float64, p[4]))
end
o = sortperm(df); df = df[o]; ddb = ddb[o]

# sauvegarde de ma courbe (pour superpositions ulterieures sans re-solve)
open(joinpath(figdir, "frame_frf_FE.csv"), "w") do io
    println(io, "frequency_Hz,velocity_dB")
    for (f, v) in zip(freqs, vel_db); println(io, f, ",", v); end
end

# =============================================================================
# 6. COMPARISON PNG
# =============================================================================

fig = Figure(size = (900, 500), fontsize = 14)
ax = Axis(fig[1, 1]; xlabel = "Frequency [Hz]", ylabel = "Velocity y [dB]",
          title = "Frame 2D Fig. 6a — FE HomoLib vs FE article (digitise)")
lines!(ax, df, ddb; color = :black, label = "FE article (digitise)")
lines!(ax, freqs, vel_db; color = (:red, 0.8), label = "FE HomoLib")
axislegend(ax; position = :rb); xlims!(ax, 0, 10000); ylims!(ax, -45, 25)
out = joinpath(figdir, "frame_frf_FE.png")
mkpath(dirname(out)); save(out, fig); println("[frame-frf] figure: ", out)
