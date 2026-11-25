include(joinpath(@__DIR__, "safe2d_treyssede2010.jl"))
# Li, Han, Liu 2017 Table 1 reference: straight seven-wire parallel strand,
# all radii equal (a = b), at Omega = omega*a/cs = 0.2 the four forward
# propagating modes have ka = [0.124416, 0.327874, 0.396855, 0.396893].
# At each reference ka, the SAFE solve (fixed k) must contain a mode at
# Omega ~= 0.2.
a = 2.5e-3; b = a
E = 210.0e9; nu = 0.30; rho = 7800.0
ref_ka = [0.124416, 0.327874, 0.396855, 0.396893]
coords, conn, _ = mesh_seven_wire(a, b, a/5; h_contact = a/14)
m = build_model(coords, conn; E=E, nu=nu, rho=rho, a=a, kappa=0.0, tau=0.0)
cs = m.cs
println("straight 7-wire SAFE : ndof=", 3size(coords,1))
println("ref ka  ->  SAFE modes (Omega, vp/cs) near 0.2")
for ka in ref_ka
    om, V = solve_at_k(m, ka/a; nev=50)
    cand = Tuple{Float64,Float64}[]
    for j in eachindex(om)
        w = om[j]; w>1e-6 || continue
        Om = w*a/cs; Om < 0.6 || continue
        push!(cand, (Om, Om/ka))
    end
    sort!(cand, by=x->abs(x[1]-0.2))
    best = cand[1]
    @printf("ka=%.6f -> Omega=%.4f (target 0.2, err %.4f), vp/cs=%.4f\n",
            ka, best[1], best[1]-0.2, best[2])
end
