# Validation de l'element coque MITC4 (shell_mitc4.jl) : 3 tests decisifs.
#  [A] plaque libre-libre -> 6 modes rigides exacts (pas de mode parasite, MITC4 sain)
#  [B] encastre etroit    -> fleche = poutre Euler-Bernoulli/Timoshenko (~1 %)
#  [C] plaque carree SS    -> 1ere frequence = Kirchhoff (~0.3 %)
# Lancer : julia --project=. Example/code/mesh/shell_mitc4_validate.jl
using LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "shell_mitc4.jl"))

function plate_mesh(Lx, Ly, nx, ny)            # plaque structuree Quad4 dans z=0
    xs = range(0, Lx, nx+1); ys = range(0, Ly, ny+1)
    idx = Dict{Tuple{Int,Int},Int}(); coords = Tuple{Float64,Float64,Float64}[]; k = 0
    for j in 0:ny, i in 0:nx
        k += 1; idx[(i,j)] = k; push!(coords, (xs[i+1], ys[j+1], 0.0))
    end
    nodes = reduce(vcat, [[c[1] c[2] c[3]] for c in coords])
    elem = Vector{Int}[]
    for j in 0:ny-1, i in 0:nx-1
        push!(elem, [idx[(i,j)], idx[(i+1,j)], idx[(i+1,j+1)], idx[(i,j+1)]])
    end
    return nodes, reduce(vcat, [reshape(e,1,4) for e in elem])
end

const E = 210e9; const NU = 0.3; const RHO = 7850.0

nodes, elements = plate_mesh(1.0, 0.6, 6, 4)   # [A]
K, _ = assemble_shell(elements, nodes, 0.01, E, NU, RHO)
λ = sort(abs.(eigvals(Symmetric(Matrix(K)))))
@printf("[A] plaque libre : %d modes ~nuls (attendu 6) ; saut %.1e -> %.1e\n",
        count(<(1e-8), λ ./ maximum(λ)), λ[6], λ[7])

L=1.0; b=0.1; t=0.01                           # [B]
nodes, elements = plate_mesh(L, b, 20, 2)
K, _ = assemble_shell(elements, nodes, t, E, NU, RHO); nn = size(nodes,1)
clamp = [i for i in 1:nn if nodes[i,1] < 1e-9]; tip = [i for i in 1:nn if abs(nodes[i,1]-L) < 1e-9]
free = setdiff(1:6nn, vcat([[6(i-1)+d for d in 1:6] for i in clamp]...))
F = zeros(6nn); for i in tip; F[6(i-1)+3] = 1.0/length(tip); end
u = zeros(6nn); u[free] = Matrix(K[free,free]) \ F[free]
wtip = sum(u[6(i-1)+3] for i in tip)/length(tip)
Imom = b*t^3/12; wEB = L^3/(3*E*Imom)
@printf("[B] encastre : w_tip/EB = %.3f (attendu ~0.99)\n", wtip/wEB)

a=1.0; tt=0.01                                 # [C]
nodes, elements = plate_mesh(a, a, 16, 16)
K, M = assemble_shell(elements, nodes, tt, E, NU, RHO); nn = size(nodes,1)
edge = [i for i in 1:nn if nodes[i,1]<1e-9||abs(nodes[i,1]-a)<1e-9||nodes[i,2]<1e-9||abs(nodes[i,2]-a)<1e-9]
free = setdiff(1:6nn, [6(i-1)+3 for i in edge])
λ2 = eigvals(Symmetric(Matrix(K[free,free])), Symmetric(Matrix(M[free,free])))
f1 = sqrt(minimum(filter(>(1e-3), real(λ2))))/(2π)
D = E*tt^3/(12*(1-NU^2)); fK = (π/2)*(2/a^2)*sqrt(D/(RHO*tt))
@printf("[C] plaque SS : f1/Kirchhoff = %.3f (attendu ~1.00)\n", f1/fK)

# [D] Scordelis-Lo roof : benchmark coque COURBE (MacNeal-Harder), fleche verticale
#     au milieu du bord libre. Reference 0.3024. Teste membrane+flexion sur cylindre.
R=25.0; Lr=50.0; tr=0.25; Es=4.32e8; nus=0.0; g=90.0; nx=24; nt=24
θ0=deg2rad(50); θ1=deg2rad(130)
nm=Dict{Tuple{Int,Int},Int}(); coords=Tuple{Float64,Float64,Float64}[]
for i in 0:nx, j in 0:nt
    nm[(i,j)]=i*(nt+1)+j+1; x=Lr*i/nx; θ=θ0+(θ1-θ0)*j/nt
    push!(coords, (x, R*cos(θ), R*sin(θ)))
end
nodes = reduce(vcat, [[c[1] c[2] c[3]] for c in coords])
elem=Vector{Int}[]
for i in 0:nx-1, j in 0:nt-1; push!(elem,[nm[(i,j)],nm[(i+1,j)],nm[(i+1,j+1)],nm[(i,j+1)]]); end
elements=reduce(vcat,[reshape(e,1,4) for e in elem])
K,_=assemble_shell(elements, nodes, tr, Es, nus, RHO); nn=size(nodes,1)
F=zeros(6nn)                                   # poids propre -z, lumpe par aire
for e in eachindex(view(elements, :, 1))
    X=nodes[elements[e,:],:]
    area=0.5*(norm(cross(X[2,:].-X[1,:], X[4,:].-X[1,:]))+norm(cross(X[2,:].-X[3,:], X[4,:].-X[3,:])))
    for n in elements[e,:]; F[6(n-1)+3] -= g*area/4; end
end
fixed=Int[]                                    # diaphragme rigide aux 2 bouts x=0,Lr : uy=uz=0
for i in (0,nx), j in 0:nt; n=nm[(i,j)]; push!(fixed, 6(n-1)+2, 6(n-1)+3); end
free=setdiff(1:6nn, unique(fixed))
u=zeros(6nn); u[free]=Matrix(K[free,free])\F[free]
wmid=u[6(nm[(nx÷2,0)]-1)+3]
@printf("[D] Scordelis-Lo : w_vert bord libre = %.4f (ref -0.3024 ; ratio %.3f)\n", wmid, wmid/(-0.3024))
