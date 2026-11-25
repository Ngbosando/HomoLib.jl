# =====================================================================
# Cross-validation : SAFE (2D cross-section) vs WFEM (3D periodic cell)
#
# The SAFE solver (safe2d_treyssede2010.jl) and the in-house WFEM solver
# (wfem.jl) should produce the SAME non-dimensional dispersion curves for
# a translationally/screw invariant waveguide. This script overlays both
# on the cylinder (twisting system) and prepares the seven-wire strand
# comparison against the saved SAFE phase-velocity reference.
#
# Normalisation is non-dimensional (ka, omega a / cs, vp/cs, ve/cs) so the
# absolute material/scale of each solver is irrelevant; only nu matters.
# =====================================================================

using Printf
import PeriodicStructures  # binding explicite du module pour l'acces qualifie
import CairoMakie
const CMP = CairoMakie

const HERE = @__DIR__

# SAFE solver (defines mesh_disk, build_model, sweep, SafeModel, ...)
include(joinpath(HERE, "..", "..", "safe", "safe2d_treyssede2010.jl"))
# WFEM stack + 2010 validation helpers (defines WFEM module, the twisting
# cylinder cell builder and the modal-cloud helper).
include(joinpath(HERE, "..", "multiwire", "wfem_multiwire2010_validation.jl"))
# seven-wire twisting cell builder + reduced dispersion pipeline
include(joinpath(HERE, "..", "cable7", "wfem_cable7_twisted.jl"))

# 1. WFEM DISPERSION CLOUD
# WFEM dispersion cloud (ka, Omega, vp/cs, ve/cs) for a periodic cell.
# Wavenumbers are unfolded from the Floquet multiplier lambda over the
# Brillouin branches `brange`. Energy velocity uses the WFEM post-process.
# ---------------------------------------------------------------------
function wfem_cloud(cell, Omegas; method::Symbol = :alvaro_sparse,
                    nev::Int = 80, ka_max::Float64 = 5.0,
                    imag_tol::Float64 = 5.0e-3, brange = -2:2,
                    lambda_tol::Float64 = 5.0e-2, with_ve::Bool = true)
    a = cell.params.a; L = cell.params.L; cs = cell.params.cs
    ka = Float64[]; Om = Float64[]; vp = Float64[]; ve = Float64[]
    for Omega in Omegas
        omega = Float64(Omega) * cs / a
        modes = PeriodicStructures.wfem_modes(cell, omega; formulation = method,
                                nev = nev, partial_solver = :auto)
        for m in modes
            lam = ComplexF64(m.lambda)
            PeriodicStructures.is_valid_lambda(lam) || continue
            base_k = im * log(lam) / L
            veval = with_ve ? PeriodicStructures.energy_group_velocity(m, cell, omega) / cs : NaN
            for b in brange
                k = base_k + 2pi * b / L
                kka = k * a
                isfinite(real(kka)) && isfinite(imag(kka)) || continue
                abs(imag(kka)) <= imag_tol || continue
                kr = real(kka)
                0.0 <= kr <= ka_max || continue
                push!(ka, kr); push!(Om, Float64(Omega))
                push!(vp, kr > 1e-9 ? Float64(Omega) / kr : NaN)
                push!(ve, veval)
            end
        end
    end
    return (ka = ka, Om = Om, vp = vp, ve = ve)
end

# 2. TWISTED-CYLINDER SAFE-WFEM COMPARISON
# Cylinder : SAFE (twisting) vs WFEM (twisting), tau a = 0.5.
# ---------------------------------------------------------------------
function compare_cylinder(; tau_a::Float64 = 0.5, nu::Float64 = 0.30,
                          safe_h::Float64 = 1/8, safe_nk::Int = 70,
                          wfem_mesh_h::Float64 = 2.5e-3/5, wfem_layers::Int = 2,
                          n_freq::Int = 24, ka_max::Float64 = 5.0,
                          safe_nev::Int = 70, wfem_nev::Int = 80)
    # --- SAFE ---
    coords, conn = mesh_disk(1.0, safe_h)
    safe = build_model(coords, conn; E=1.0, nu=nu, rho=1.0, a=1.0,
                       kappa=0.0, tau=tau_a/1.0)
    ks = range(1.0e-3, ka_max; length = safe_nk) ./ 1.0
    c_safe = sweep(safe, ks; nev=safe_nev, Omega_max=ka_max)

    # --- WFEM ---
    aW = 2.5e-3
    cellW = build_multiwire2010_fig3_twisting_candidate_cell(; a=aW, E=210e9,
                nu=nu, rho=7800.0, tau_a=tau_a, cell_length_over_a=1.0,
                n_layers=wfem_layers, mesh_h=wfem_mesh_h)
    Omegas = collect(range(0.02, ka_max; length = n_freq))
    c_wfem = wfem_cloud(cellW, Omegas; nev=wfem_nev, ka_max=ka_max, with_ve=false)

    fig = CMP.Figure(size = (620, 580))
    ax = CMP.Axis(fig[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                  title="Cylindre torsadé τa=$(tau_a) : SAFE (gris) vs WFEM (rouge)",
                  limits=(0, ka_max, 0, ka_max))
    CMP.scatter!(ax, c_safe.ka, c_safe.Om; color=(:gray55,0.85), markersize=6,
                 label="SAFE 2D")
    CMP.scatter!(ax, c_wfem.ka, c_wfem.Om; color=(:tomato,0.9), markersize=5,
                 marker=:xcross, label="WFEM 3D")
    CMP.axislegend(ax; position=:rb)
    CMP.save(joinpath(HERE, "figure", "fig3", "compare_cylinder_safe_vs_wfem.png"), fig)
    println("Saved ", joinpath(HERE, "figure", "fig3", "compare_cylinder_safe_vs_wfem.png"))
    return (safe=c_safe, wfem=c_wfem, cellW=cellW)
end

# 3. SAFE PHASE-VELOCITY REFERENCE
# Read the SAFE phase-velocity reference exported by run_fig9 (Fig. 9).
# Returns (ka, Omega, vp_over_cs, ve_over_cs, branch).
# ---------------------------------------------------------------------
function read_safe_phase_csv(path = joinpath(HERE, "figure", "fig9", "safe2d_fig9_phase_velocities.csv"))
    ka=Float64[]; Om=Float64[]; vp=Float64[]; ve=Float64[]; br=Int[]
    for line in eachline(path)
        (isempty(line) || startswith(line, "#") || startswith(line, "ka,")) && continue
        p = split(line, ",")
        push!(ka, parse(Float64,p[1])); push!(Om, parse(Float64,p[2]))
        push!(vp, parse(Float64,p[3])); push!(ve, parse(Float64,p[4]))
        push!(br, parse(Int,p[5]))
    end
    return (ka=ka, Om=Om, vp=vp, ve=ve, branch=br)
end

# 4. SEVEN-WIRE SAFE-WFEM COMPARISON
# Seven-wire strand : SAFE (Fig. 9 CSV) vs WFEM (reduced bi-helical/twisting).
# WFEM uses stick *point* contact (use_hertz_contact_geometry=false), no
# prestress, which is the configuration of the SAFE Fig. 9 reference.
# ---------------------------------------------------------------------
function compare_seven_wire(; a::Float64 = 2.7e-3, pitch::Float64 = 240e-3,
                            outer_ratio::Float64 = 0.967, E::Float64 = 2.17e11,
                            nu::Float64 = 0.28, rho::Float64 = 7800.0,
                            n_layers::Int = 2, cell_frac::Float64 = 1/30,
                            Omega_max::Float64 = 1.0, n_freq::Int = 24,
                            nfixed::Int = 60, nev::Int = 70,
                            safe_csv = joinpath(HERE, "figure", "fig9", "safe2d_fig9_phase_velocities.csv"),
                            wfem_csv = joinpath(HERE, "figure", "fig9", "wfem_fig9_phase_velocities.csv"))
    # --- WFEM reduced pipeline ---
    cell = build_treyssede2016_fig5_cell(; element_type=:Pri6, n_layers=n_layers,
                r0=a, outer_radius_ratio=outer_ratio, E=E, nu=nu, rho=rho,
                use_hertz_contact_geometry=false, cable_thickness=pitch*cell_frac)
    tau_a = 2pi/pitch*a
    red = reduce_twisted7_cell(cell; reduction=:gbms, Omega_max=Omega_max,
                nfixed=nfixed, fmax_factor=6.0, n_bar=4.0,
                initial_lcc_modes=150, max_lcc_modes=350, verbose=false)
    disp = compute_dispersion(red.cell; Omega_min=0.02, Omega_max=Omega_max,
                n_freq=n_freq, method=:alvaro_sparse, nev=nev,
                vg_method=:energy, partial_solver=:auto)
    wf_ka = [disp.vp[i] > 1e-9 ? disp.Omega[i]/disp.vp[i] : NaN for i in eachindex(disp.Omega)]

    # save WFEM phase velocities (5 lowest per frequency) for the record
    open(wfem_csv, "w") do io
        println(io, "# WFEM bi-helical/twisting seven-wire strand (stick point contact, no prestress)")
        println(io, "# tau*a = $(tau_a), a = $(a) m")
        println(io, "Omega,ka,vp_over_cs,ve_over_cs")
        for Om in sort(unique(disp.Omega))
            idx = findall(==(Om), disp.Omega)
            vps = disp.vp[idx]
            kas = wf_ka[idx]
            ves = disp.vg[idx]
            for j in sortperm(kas)[1:min(5,length(idx))]
                @printf(io, "%.6e,%.6e,%.6e,%.6e\n", Om, kas[j], vps[j], ves[j])
            end
        end
    end
    println("Saved WFEM phase velocities -> ", wfem_csv)

    # --- SAFE full cloud on the SAME stick seven-wire geometry ---
    b = outer_ratio * a
    sc, scn, _ = mesh_seven_wire(a, b, a/5; h_contact = a/12)
    safe_model = build_model(sc, scn; E=E, nu=nu, rho=rho, a=a, kappa=0.0, tau=2pi/pitch)
    sks = collect(range(1.0e-3, 2.0; length = n_freq) ./ a)
    safe = sweep(safe_model, sks; nev=nev, Omega_max=Omega_max, a_norm=a)

    fig = CMP.Figure(size = (1180, 470))
    ax1 = CMP.Axis(fig[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                   title="Toron 7 fils — dispersion complète : SAFE (gris) vs WFEM (rouge)",
                   limits=(0, 2.0, 0, Omega_max))
    CMP.scatter!(ax1, safe.ka, safe.Om; color=(:gray55,0.85), markersize=5,
                 label="SAFE 2D")
    CMP.scatter!(ax1, wf_ka, disp.Omega; color=(:tomato,0.7), markersize=5,
                 marker=:xcross, label="WFEM 3D")
    CMP.axislegend(ax1; position=:rb)

    ax2 = CMP.Axis(fig[1,2]; xlabel="ω a / cₛ", ylabel="vₑ / cₛ",
                   title="Vitesse d'énergie (notch ≈ 0.35)",
                   limits=(0, Omega_max, 0, 1.8))
    CMP.scatter!(ax2, safe.Om, safe.ve; color=(:gray55,0.85), markersize=5,
                 label="SAFE")
    CMP.scatter!(ax2, disp.Omega, disp.vg; color=(:tomato,0.7), markersize=5,
                 marker=:xcross, label="WFEM")
    CMP.vlines!(ax2, [0.35]; color=(:black,0.4), linestyle=:dash)
    CMP.axislegend(ax2; position=:rb)

    CMP.save(joinpath(HERE, "figure", "fig9", "compare_seven_wire_safe_vs_wfem.png"), fig)
    println("Saved ", joinpath(HERE, "figure", "fig9", "compare_seven_wire_safe_vs_wfem.png"))
    return (disp=disp, wf_ka=wf_ka, safe=safe, tau_a=tau_a, cell=cell, reduced=red)
end

# 5. SAVED-CLOUD RELOADING AND PLOTTING
# Clean "5 branches vs 5 branches" overlay built directly from the two
# saved CSV files (no recomputation). Both files store the five lowest
# phase-velocity branches per sampled frequency/wavenumber.
# ---------------------------------------------------------------------
function read_wfem_phase_csv(path = joinpath(HERE, "figure", "fig9", "wfem_fig9_phase_velocities.csv"))
    Om=Float64[]; ka=Float64[]; vp=Float64[]; ve=Float64[]
    for line in eachline(path)
        (isempty(line) || startswith(line,"#") || startswith(line,"Omega,")) && continue
        p = split(line, ",")
        push!(Om, parse(Float64,p[1])); push!(ka, parse(Float64,p[2]))
        push!(vp, parse(Float64,p[3])); push!(ve, parse(Float64,p[4]))
    end
    return (Om=Om, ka=ka, vp=vp, ve=ve)
end

function plot_seven_wire_from_csv(; Omega_max::Float64 = 1.0,
        safe_csv = joinpath(HERE, "figure", "fig9", "safe2d_fig9_phase_velocities.csv"),
        wfem_csv = joinpath(HERE, "figure", "fig9", "wfem_fig9_phase_velocities.csv"),
        savepath = joinpath(HERE, "figure", "fig9", "compare_seven_wire_5branches.png"))
    safe = read_safe_phase_csv(safe_csv)
    wf = read_wfem_phase_csv(wfem_csv)

    fig = CMP.Figure(size = (1180, 470))
    ax1 = CMP.Axis(fig[1,1]; xlabel="k a", ylabel="ω a / cₛ",
                   title="Toron 7 fils — 5 branches : SAFE (gris) vs WFEM (rouge)",
                   limits=(0, Omega_max, 0, Omega_max))
    CMP.scatter!(ax1, safe.ka, safe.Om; color=(:gray45,0.9), markersize=7, label="SAFE")
    CMP.scatter!(ax1, wf.ka, wf.Om; color=(:tomato,0.9), markersize=6, marker=:xcross, label="WFEM")
    CMP.axislegend(ax1; position=:rb)

    ax2 = CMP.Axis(fig[1,2]; xlabel="ω a / cₛ", ylabel="vₚ / cₛ",
                   title="Vitesse de phase (5 branches)",
                   limits=(0, Omega_max, 0, 2.0))
    CMP.scatter!(ax2, safe.Om, safe.vp; color=(:gray45,0.9), markersize=7, label="SAFE")
    CMP.scatter!(ax2, wf.Om, wf.vp; color=(:tomato,0.9), markersize=6, marker=:xcross, label="WFEM")
    CMP.axislegend(ax2; position=:rt)
    CMP.save(savepath, fig)
    println("Saved ", savepath)
    return (safe=safe, wfem=wf)
end
