# Cellule WFE periodique du fuselage (geometrie CORRIGEE : raidisseurs plats internes
# r-h, cadre circonferentiel au MILIEU de la cellule x=0.2 -> interieur). Element MITC4.
# Retourne (nodes, elements, ind_BACK/FRONT/I, K, M) en 6 DOF/noeud.
using LinearAlgebra, SparseArrays, Printf
include(joinpath(@__DIR__, "..", "..", "mesh", "shell_mitc4.jl"))
include(joinpath(@__DIR__, "..", "..", "mesh", "article_aircraft_fuselage.jl"))

# =============================================================================
# 1. PERIODIC FUSELAGE CELL AND FE ASSEMBLY
# =============================================================================

function build_fuselage_cell(; radius=2.0, pitch=0.4, ntheta=32, n_stringer=16,
                             h=0.035, E=70e9, ν=0.3, ρ=2700.0,
                             t_skin=0.001, t_str=0.002, t_frame=0.005,
                             stiffener_style=:web)
    sub = article_aircraft_fuselage_substructure_gmsh(""; radius=radius, pitch=pitch,
            circumferential_divisions=ntheta, axial_stiffener_count=n_stringer,
            stiffener_style=stiffener_style,
            element_order=1, element_family=:Quad)
    nodes = sub.nodes; elements = sub.elements
    rad(n) = sqrt(nodes[n,2]^2 + nodes[n,3]^2)
    dθ = 2π/ntheta
    function th(e)
        en = elements[e,:]
        if stiffener_style === :flat
            # bandes a r=R : cadre = centroide x a station+h/2 (mod demi-pas) ;
            # stringer = centroide angulaire a theta_j + (h/r)/2 ; sinon peau.
            xc = sum(nodes[en,1])/4
            abs(mod(xc + 1e-9, pitch/2) - h/2) < 0.25h && return t_frame
            θc = mod(atan(sum(nodes[en,3])/4, sum(nodes[en,2])/4), 2π)
            mod(θc, dθ) < 0.75h/radius && return t_str
            return t_skin
        end
        rs = [rad(n) for n in en]
        maximum(rs)-minimum(rs) > 0.02 || return t_skin               # peau
        sk = en[[abs(r-radius) < h/2 for r in rs]]; isempty(sk) && return t_skin
        (maximum(nodes[sk,1])-minimum(nodes[sk,1])) > 1e-6 ? t_str : t_frame  # axial / circ
    end
    tvec = [th(e) for e in 1:size(elements,1)]
    K, M = assemble_shell(elements, nodes, tvec, E, ν, ρ)
    return (nodes=nodes, elements=elements, ind_BACK=sub.ind_BACK,
            ind_FRONT=sub.ind_FRONT, ind_I=sub.ind_I, K=K, M=M, tvec=tvec,
            params=(radius=radius, pitch=pitch, h=h, E=E, ν=ν, ρ=ρ))
end

# =============================================================================
# 2. STANDALONE CELL DIAGNOSTIC
# =============================================================================

if abspath(PROGRAM_FILE) == @__FILE__
    c = build_fuselage_cell(); nn=size(c.nodes,1)
    @printf("[cell] %d noeuds | nL=6*%d=%d interieur=%d | masse=%.2f kg\n",
            nn, length(c.ind_BACK), 6length(c.ind_BACK), length(c.ind_I), sum(c.M[1:6:end,1:6:end]))
end
