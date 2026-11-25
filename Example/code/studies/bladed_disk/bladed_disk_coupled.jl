# Assemblage de DEUX structures periodiques couplees (P36 + P60, Sec. 3.2 du
# JSV 2018) par DECOMPOSITION DE DOMAINE exacte (WFE) — PAS la theorie cyclique
# qui echoue >2500 Hz (l'article le dit : couplage inter-harmoniques neglige).

# Chaque anneau i fournit sa flexibilite BLOC-CIRCULANTE au bord interne
# (cyclic_port_flexibility, validee machine). La flexibilite globale entre le
# port du secteur a et celui du secteur b :
#     X_i[a,b] = R_z(a·2Δθ_i) · H_i[(a-b) mod N_i] · R_z(-b·2Δθ_i)ᵀ
# (le port est cartesien a l'orientation du secteur de reference).

# Decomposition (Eq. 53-56) : q1 = X1(F + L1ᵀλ), q2 = X2(-L2ᵀλ),
# continuite L1 q1 = L2 q2 -> (G1_c + G2_c) λ = -b1,  λ = coupling forces.
# On mesure la reponse P36 au bout de lame.

using LinearAlgebra, SparseArrays, Printf
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
include(joinpath(@__DIR__, "bladed_disk_wfe.jl"))
using PeriodicStructures: cyclic_port_flexibility, cyclic_port_context, port_cell_dofs, rotz_block

# =============================================================================
# 1. CALIBRATED MODEL AND ARTICLE LIMITATIONS
# =============================================================================

# Parameters used by the default P36 + P60 case (Figures 8 and 9):
#   . gA = p36_fig5_calibre() : couronne compacte, lame 0.305 m + pied,
#       inclinaison angle_lame = 20 deg, profil pagaie (P36_PROFIL_FIG5),
#       epaisseur 0.002 m, rayon interne 0.060 m. Pics 123/497/1333/2551 Hz.
#   . gB = p60_fig5_calibre() : lame banane arc 0.215 m, z-span 0.150 m,
#       epaisseur 0.002 m, courbure_lame = 0.045 (modes d2/d4/d0 = 1725/2964/
#       3614 Hz, cales sur les antiresonances P60 de la Fig. 9 : 1700/2950/3650).
#   . COUPLAGE : 12 azimuts coincidents = gcd(36,60). A chaque azimut, on lie la
#       COLONNE ENTIERE des nœuds de la SURFACE CIRCONFERENTIELLE INTERIEURE
#       (r = rmin, ~7 nœuds repartis en z = les "traits rouges" de la Fig. 5/8),
#       continuite x/y/z appariee niveau a niveau. Choix du centre de secteur
#       (θ≈0) et non de l'arete Γ- : P36 (demi-secteur 5 deg) et P60 (3 deg) ont
#       leurs Γ- NON alignees, mais leurs centres coincident pile aux 12 azimuts.
#   . OBSERVABLE : deplacement selon x GLOBAL (article : "transverse x-direction")
#       au bout de lame P36, secteur de mesure decale (meas_sector = 12 ≈ 120 deg,
#       hors des excitations 0/90/180/270). Excitation = 4 paires eθ (bas/haut de
#       colonne). Reduction CB nfixed = 20 (valeur article). Maillage h = 0.0075.
#
# Limites identifiees pour reproduire exactement l'article (2026-07-07):
# L'allure BASSE FREQUENCE (< 1300 Hz) et les antiresonances P60 (2950/3650 Hz)
# suivent la Fig. 9. Au-dessus de 1300 Hz le motif se degrade. Cause EXCLUE :
# solveur (exact, ratio 1.000 vs FE), reduction (plancher identique nfixed
# 40/100/200/exact), amortissement (η ×10 sans effet), maillage (2.3× nœuds sans
# effet), localisation du couplage (colonne d'alesage verifiee nœud par nœud).
# Cause REELLE = CONTENU MODAL DU P36 : sa dispersion diametre-nodal est PLATE et
# ses familles d≥1 NON EXCITEES (mode de flexion de pale LIBRE a 53 Hz, racine
# fixe, insensible au diametre nodal quel que soit Rin/L_pied/voile/plots/
# inclinaison 0-50 deg — tous testes). L'article ETALE sa 1ere famille 123→~420
# Hz (le "cluster" 207/285/356/420/483 qui remplit le plancher) ; cet etalement
# EXIGE un DISQUE FLEXIBLE couplant les racines de pale (crown+disk), ABSENT de
# la couronne compacte. Demontre des deux cotes : couronne = pics sans plancher ;
# blisk plat (disque mince) = plancher + etalement montant (33→50) mais SANS les
# pics de couronne. L'hybride correct (plots + voile atteignant les racines) ne
# maille pas (bug periodicite gmsh du generateur). => limite GEOMETRIQUE (detail
# structurel de l'article hors CAD couronne-compacte), pas erreur de calibration.

# =============================================================================
# 2. FE RING PREPARATION AND PHYSICAL PORTS
# =============================================================================

"""
    prepare_ring(g; mesh_h, MAT) -> (cell, sub, couple_nodes, exc_nodes, tip_node, N)

Maille + assemble + cellule cyclique. `couple_nodes` = COLONNE de nœuds de la
surface circonferentielle interne (ligne verticale en z, nœuds rouges de
l'article), port-legale (interieure) ; `exc_nodes` = [haut, bas] de cette
colonne (paire d'excitation) ; `tip_node` = noeud interieur de plus grand rayon
(observation / mesure u_x).
"""
function prepare_ring(g; mesh_h, MAT)
    sub = wfe_ready_substructure(g; mesh_h = mesh_h, element_order = 1)
    mat = ElasticMaterial(3; E = MAT.E, ν = MAT.nu, ρ = MAT.rho)
    geo = precompute_geometric_data(:Tet4, 2, 3, sub.elements, sub.nodes, mat)
    asm = assemble_KMF(sub.elements, sub.nodes, mat, 3, geo; compute_mass = :consistent)
    cell = bladed_disk_cell(sub, asm.K, asm.M; N = g.N)
    γ = Set(vcat(sub.ind_GAMMA_MINUS, sub.ind_GAMMA_PLUS))
    nn = size(sub.nodes, 1)
    rr(n) = hypot(sub.nodes[n, 1], sub.nodes[n, 2])
    θθ(n) = atan(sub.nodes[n, 2], sub.nodes[n, 1])
    zz(n) = sub.nodes[n, 3]
    rmin = minimum(rr(n) for n in 1:nn)
    # COLONNE DE COUPLAGE = nœuds de la surface circonferentielle interne formant
    # une LIGNE VERTICALE (en z), i.e. les nœuds rouges de l'article (Fig. 5/8 :
    # « boundary DOFs on the inner circumferential surface », une colonne cote Γ⁻).
    # L'arête Γ⁻ exacte est un master WFE (interdit comme port) : on prend la
    # colonne INTERIEURE equivalente au centre du secteur (θ≈0), meme alesage
    # r=rmin — pour l'anneau assemble c'est la meme surface de bord continue.
    # -> le couplage tient TOUTE la colonne (transfert reparti sur la hauteur),
    #    et non un seul point (ancienne hypothese ntop fausse).
    # tolerance serree : uniquement les nœuds EXACTEMENT sur l'alesage (r=rmin),
    # interieurs au secteur (hors Γ) = precisement les traits rouges de l'article.
    cand = [n for n in 1:nn if !(n in γ) && rr(n) < rmin + 0.0015 && abs(θθ(n)) < 0.03]
    isempty(cand) && error("$(g.name): pas de colonne d'alesage interieure (mailler plus fin)")
    cand = sort(cand, by = zz)
    couple = Int[]                        # un nœud par niveau z (colonne propre)
    for n in cand
        (isempty(couple) || abs(zz(n) - zz(couple[end])) > 0.003) && push!(couple, n)
    end
    ntop = couple[end]; nbot = couple[1]  # paire d'excitation = extremites de colonne
    # observation : bout de lame interieur (hors Γ), coin haut (r grand, z grand)
    r = [rr(i) for i in 1:nn]
    intr = [n for n in 1:nn if !(n in γ)]
    capt = intr[r[intr] .> 0.97 * maximum(r[intr])]
    tip_node = capt[argmax(sub.nodes[capt, 3])]
    return (cell = cell, sub = sub, K = asm.K, M = asm.M,
            couple_nodes = couple, exc_nodes = [ntop, nbot],
            tip_node = tip_node, N = g.N)
end

# =============================================================================
# 3. GLOBAL PORT FLEXIBILITY
# =============================================================================

"3x3 : bloc du noeud `q` (dans le port) de X_i[secteur a, secteur b]."
function Xblock(H, dtheta, a, b, N, qi, qj)
    m = mod(a - b, N)
    Hm = @view H[m+1][3qi-2:3qi, 3qj-2:3qj]
    Ra = [cos(a*2dtheta) -sin(a*2dtheta) 0; sin(a*2dtheta) cos(a*2dtheta) 0; 0 0 1]
    Rb = [cos(b*2dtheta) -sin(b*2dtheta) 0; sin(b*2dtheta) cos(b*2dtheta) 0; 0 0 1]
    return Ra * Hm * Rb'
end

# =============================================================================
# 4. TWO-STRUCTURE RESPONSE AT ONE FREQUENCY
# =============================================================================

"""
    coupled_response(rA, rB, ω; eta, ncoupling, exc_sectors, exc_dir, meas_sector) -> u (3)

rA = anneau EXCITE (P36), rB = anneau couple (P60). Le couplage lie, a chaque
azimut coincident (gcd), la COLONNE ENTIERE de nœuds de la surface interne (ligne
verticale en z = nœuds rouges de l'article), continuite x/y/z appariee niveau a
niveau. Excitation : paire eθ (bas/haut de colonne) aux `exc_sectors`. Retourne
le deplacement cartesien global au bout de lame de A, secteur `meas_sector`.
"""
function coupled_response(rA, rB, ω; eta, ncoupling = 12,
                          exc_sectors = (0, 9, 18, 27), exc_dir = :etheta,
                          exc_weights = nothing, meas_sector = 12,
                          ctxA = nothing, ctxB = nothing)
    NA = rA.N; NB = rB.N
    dtA = pi / NA; dtB = pi / NB
    # PORT A = colonne de couplage + bout de lame (observation) ; PORT B = colonne.
    colA = rA.couple_nodes; colB = rB.couple_nodes
    kcA = length(colA); tipA = kcA + 1            # bout de lame = dernier port A
    kc = min(kcA, length(colB))                    # niveaux z couples (appariés)
    portA = vcat(colA, rA.tip_node)
    portB = colB
    HA = ctxA === nothing ? cyclic_port_flexibility(rA.cell, ω, portA; eta = eta) :
                            cyclic_port_flexibility(ctxA, ω; eta = eta)
    HB = ctxB === nothing ? cyclic_port_flexibility(rB.cell, ω, portB; eta = eta) :
                            cyclic_port_flexibility(ctxB, ω; eta = eta)

    # azimuts de couplage COINCIDENTS (gcd(36,60)=12) : sA[i] cote A, sB[i] cote B
    if ncoupling == NA
        sA = collect(0:NA-1)
        sB = [round(Int, k * NB / NA) % NB for k in 0:NA-1]
    else
        sA = [j * div(NA, ncoupling) for j in 0:ncoupling-1]
        sB = [j * div(NB, ncoupling) for j in 0:ncoupling-1]
    end
    nc = length(sA)
    ndof = 3 * nc * kc                              # DDL couplage = azimuts × niveaux × 3
    idx(i, a) = 3 * ((i - 1) * kc + (a - 1))        # bloc lineaire (azimut i, niveau a)

    # --- flexibilites couplage-couplage (colonne complete des deux cotes) ---
    G1 = zeros(ComplexF64, ndof, ndof)
    G2 = zeros(ComplexF64, ndof, ndof)
    for i in 1:nc, j in 1:nc, a in 1:kc, b in 1:kc
        ia = idx(i, a); jb = idx(j, b)
        G1[ia+1:ia+3, jb+1:jb+3] .= Xblock(HA, dtA, sA[i], sA[j], NA, a, b)
        G2[ia+1:ia+3, jb+1:jb+3] .= Xblock(HB, dtB, sB[i], sB[j], NB, a, b)
    end

    # --- excitation : PAIRE eθ GLOBAL (bas=1, haut=kcA de la colonne) ---
    edir(θ) = exc_dir === :etheta ? [-sin(θ), cos(θ), 0.0] :
              exc_dir === :er ? [cos(θ), sin(θ), 0.0] : [0.0, 0.0, 1.0]
    exc_qi = (1, kcA)                               # extremites de la colonne A
    θexc = [atan(rA.sub.nodes[portA[q], 2], rA.sub.nodes[portA[q], 1]) for q in exc_qi]
    # poids par secteur excite (Fig. 11 : magnitudes perturbees +10%/+20% a 90/180
    # deg -> brise la symetrie cyclique de l'excitation) ; defaut = tous a 1.
    wts = exc_weights === nothing ? ntuple(_ -> 1.0, length(exc_sectors)) : exc_weights
    excs = [(s, exc_qi[k], wts[si] * edir(θexc[k] + s * 2dtA))
            for (si, s) in enumerate(exc_sectors) for k in eachindex(exc_qi)]

    # b1 : reponse aux DDL de couplage de A due a l'excitation externe
    b1 = zeros(ComplexF64, ndof)
    for i in 1:nc, a in 1:kc, (s, q, Fv) in excs
        ia = idx(i, a)
        b1[ia+1:ia+3] .+= Xblock(HA, dtA, sA[i], s, NA, a, q) * Fv
    end

    # λ : (G1 + G2) λ = -b1
    λ = -((G1 .+ G2) \ b1)

    # reponse au bout de lame de A (secteur de mesure) : excitation + forces λ
    u = zeros(ComplexF64, 3)
    for (s, q, Fv) in excs
        u .+= Xblock(HA, dtA, meas_sector, s, NA, tipA, q) * Fv
    end
    for j in 1:nc, b in 1:kc
        jb = idx(j, b)
        u .+= Xblock(HA, dtA, meas_sector, sA[j], NA, tipA, b) * λ[jb+1:jb+3]
    end
    return u
end

# =============================================================================
# 5. TWO-STRUCTURE COMPLETE FRF DRIVER
# =============================================================================

"""
    coupled_frf(; gA, gB, mesh_h, MAT, df, fmax, ncoupling, exc_sectors, meas_sector, csv)

FRF de l'assemblage P36+P60 par decomposition de domaine exacte. Observable =
deplacement selon x GLOBAL au bout de lame P36 (article : "transverse
x-direction"), secteur de mesure decale des excitations. Retourne
(freqs, u = |u_x| bout de lame P36, rA, rB, timings).
"""
function coupled_frf(; gA = p36_fig5_calibre(), gB = p60_fig5_calibre(),
                     mesh_h = 0.0075, MAT = (E=2.1e11, nu=0.3, rho=7800.0, eta=5.0e-3),
                     df = 5.0, fmax = 5000.0, ncoupling = nothing,
                     exc_sectors = (0, 9, 18, 27), exc_weights = nothing,
                     meas_sector = 12, reduction::Symbol = :cb,
                     nfixed = 20, n_bar = 3.0, gbms_basis::Symbol = :lcc, nref = 6,
                     csv::Union{Nothing,AbstractString} = nothing,
                     verbose = true)
    t0 = time()
    rA = prepare_ring(gA; mesh_h = mesh_h, MAT = MAT)
    rB = prepare_ring(gB; mesh_h = mesh_h, MAT = MAT)
    # couplage aux 12 azimuts COINCIDENTS (P36 tous les 3 secteurs = P60 tous
    # les 5 : gcd(36,60)=12), sur la COLONNE complete des nœuds d'alesage.
    ncoupling === nothing && (ncoupling = gcd(rA.N, rB.N))
    # contextes reduits (une fois par anneau) : rend le maillage fin abordable.
    # :cb  -> interface pleine ; :gbms -> interface reduite L-CC (plus rapide).
    # Port = colonne de couplage (+ bout de lame cote A pour l'observation).
    ctxA = ctxB = nothing
    if reduction in (:cb, :gbms)
        flcc = reduction === :gbms ? fmax : nothing
        portA = vcat(rA.couple_nodes, rA.tip_node)
        portB = rB.couple_nodes
        ctxA = cyclic_port_context(rA.cell, portA; nfixed = nfixed, fmax_lcc = flcc,
                                   n_bar = n_bar, basis = gbms_basis, nref = nref)
        ctxB = cyclic_port_context(rB.cell, portB; nfixed = nfixed, fmax_lcc = flcc,
                                   n_bar = n_bar, basis = gbms_basis, nref = nref)
    end
    t_prep = time() - t0
    freqs = collect(df:df:fmax)
    u = zeros(length(freqs))
    t1 = time()
    for (i, f) in enumerate(freqs)
        uu = coupled_response(rA, rB, 2π * f; eta = MAT.eta, ncoupling = ncoupling,
                              exc_sectors = exc_sectors, exc_weights = exc_weights,
                              meas_sector = meas_sector, ctxA = ctxA, ctxB = ctxB)
        u[i] = abs(uu[1])                          # u_x GLOBAL (article)
        verbose && i % 100 == 0 && @printf("   f=%.0f (%d/%d) %.0fs\n",
                                           f, i, length(freqs), time() - t1)
    end
    t_loop = time() - t1
    if csv !== nothing
        open(csv, "w") do io
            println(io, "frequency_Hz,ux_tip_abs_m")
            for i in eachindex(freqs); println(io, freqs[i], ",", u[i]); end
        end
    end
    verbose && @printf("[coupled] prep %.0fs + boucle %.0fs | P36 %d DOF, P60 %d DOF\n",
                       t_prep, t_loop, 3size(rA.sub.nodes,1), 3size(rB.sub.nodes,1))
    # info reduction interface (par face) : plein nL (CB) vs base L-CC+port (GBMS)
    redinfo(ctx) = ctx === nothing ? (nL = 0, red = 0) :
                   (nL = ctx.nL, red = ctx.B === nothing ? ctx.nL : size(ctx.B, 2))
    return (freqs = freqs, u = u, rA = rA, rB = rB,
            dofA = 3size(rA.sub.nodes, 1), dofB = 3size(rB.sub.nodes, 1),
            reduction = reduction, redA = redinfo(ctxA), redB = redinfo(ctxB),
            timings = (prep = t_prep, loop = t_loop))
end

# =============================================================================
# 6. MULTI-STRUCTURE RESPONSE AT ONE FREQUENCY
# =============================================================================

# Assemblage de N structures periodiques (Fig. 14 : P36 + P36 + P60) partageant
# UNE interface d'alesage commune (les N disques empiles partagent l'anneau
# interne). Generalisation exacte d'Eq. 53-56 : chaque corps i impose
# u_c = b_i + G_i f_i (u_c = deplacement d'interface commun, f_i = force
# d'interface sur i, b_i = reponse a l'excitation externe, non nulle pour le
# seul corps excite) ; equilibre Σ f_i = 0 -> (Σ G_i⁻¹) u_c = Σ G_i⁻¹ b_i.
# Se reduit EXACTEMENT au 2-corps λ = -(G_1+G_2)⁻¹ b_1 (verifie).

"""
    coupled_response_multi(rings, exc_idx, ω; eta, ncoupling, exc_sectors,
                           exc_weights, meas_sector, ctxs) -> u (3)

`rings` = liste d'anneaux (prepare_ring) partageant l'alesage ; `exc_idx` = indice
du corps EXCITE (et observe au bout de lame). Couplage de la COLONNE d'alesage aux
`ncoupling` azimuts coincidents. Retourne le deplacement cartesien global au bout
de lame du corps excite.
"""
function coupled_response_multi(rings, exc_idx, ω; eta, ncoupling = 12,
                                exc_sectors = (0, 9, 18, 27), exc_dir = :etheta,
                                exc_weights = nothing, meas_sector = 12,
                                ctxs = nothing)
    n = length(rings)
    cols = [r.couple_nodes for r in rings]
    kc = minimum(length(c) for c in cols)              # niveaux z couples (min commun)
    ports = [i == exc_idx ? vcat(cols[i], rings[i].tip_node) : cols[i] for i in 1:n]
    tipE = length(cols[exc_idx]) + 1                    # port du bout de lame (excite)
    Hs = [ctxs === nothing ? cyclic_port_flexibility(rings[i].cell, ω, ports[i]; eta = eta) :
                             cyclic_port_flexibility(ctxs[i], ω; eta = eta) for i in 1:n]
    dts = [pi / r.N for r in rings]
    ss = [[j * div(rings[i].N, ncoupling) for j in 0:ncoupling-1] for i in 1:n]
    nc = ncoupling
    ndof = 3 * nc * kc
    idx(p, a) = 3 * ((p - 1) * kc + (a - 1))
    Gof(i) = begin
        G = zeros(ComplexF64, ndof, ndof)
        for p in 1:nc, q in 1:nc, a in 1:kc, b in 1:kc
            G[idx(p,a)+1:idx(p,a)+3, idx(q,b)+1:idx(q,b)+3] .=
                Xblock(Hs[i], dts[i], ss[i][p], ss[i][q], rings[i].N, a, b)
        end
        G
    end
    Ginv = [inv(Gof(i)) for i in 1:n]

    # excitation sur le corps excite (paire eθ, extremites de sa colonne)
    re = rings[exc_idx]; He = Hs[exc_idx]; dte = dts[exc_idx]; Ne = re.N; se = ss[exc_idx]
    edir(θ) = exc_dir === :etheta ? [-sin(θ), cos(θ), 0.0] :
              exc_dir === :er ? [cos(θ), sin(θ), 0.0] : [0.0, 0.0, 1.0]
    kcE = length(cols[exc_idx]); exc_qi = (1, kcE)
    θexc = [atan(re.sub.nodes[ports[exc_idx][q], 2], re.sub.nodes[ports[exc_idx][q], 1]) for q in exc_qi]
    wts = exc_weights === nothing ? ntuple(_ -> 1.0, length(exc_sectors)) : exc_weights
    excs = [(s, exc_qi[k], wts[si] * edir(θexc[k] + s * 2dte))
            for (si, s) in enumerate(exc_sectors) for k in eachindex(exc_qi)]
    # b_e : reponse interface du corps excite due a l'excitation
    be = zeros(ComplexF64, ndof)
    for p in 1:nc, a in 1:kc, (s, q, Fv) in excs
        be[idx(p,a)+1:idx(p,a)+3] .+= Xblock(He, dte, se[p], s, Ne, a, q) * Fv
    end
    # u_c = (Σ G_i⁻¹)⁻¹ (G_e⁻¹ b_e)  ;  f_e = G_e⁻¹ (u_c - b_e)
    uc = sum(Ginv) \ (Ginv[exc_idx] * be)
    fe = Ginv[exc_idx] * (uc .- be)
    # bout de lame du corps excite : excitation + forces interface f_e
    u = zeros(ComplexF64, 3)
    for (s, q, Fv) in excs
        u .+= Xblock(He, dte, meas_sector, s, Ne, tipE, q) * Fv
    end
    for p in 1:nc, a in 1:kc
        u .+= Xblock(He, dte, meas_sector, se[p], Ne, tipE, a) * fe[idx(p,a)+1:idx(p,a)+3]
    end
    return u
end

# =============================================================================
# 7. MULTI-STRUCTURE COMPLETE FRF DRIVER
# =============================================================================

"""
    coupled_frf_multi(; gs, exc_idx, mesh_h, MAT, df, fmax, ncoupling, exc_sectors,
                      exc_weights, meas_sector, reduction, nfixed, csv) -> named tuple

FRF d'un assemblage de N structures (`gs` = liste de geometries). `exc_idx` =
corps excite/observe. Meme observable u_x. Renvoie freqs, u, timings, reductions.
"""
function coupled_frf_multi(; gs, exc_idx = length(gs),
                           mesh_h = 0.0075, MAT = (E=2.1e11, nu=0.3, rho=7800.0, eta=5.0e-3),
                           df = 5.0, fmax = 5000.0, ncoupling = nothing,
                           exc_sectors = (0, 9, 18, 27), exc_weights = nothing,
                           meas_sector = 12, reduction::Symbol = :cb, nfixed = 20,
                           n_bar = 3.0, gbms_basis::Symbol = :lcc, nref = 6,
                           csv::Union{Nothing,AbstractString} = nothing, verbose = true)
    t0 = time()
    rings = [prepare_ring(g; mesh_h = mesh_h, MAT = MAT) for g in gs]
    ncoupling === nothing && (ncoupling = gcd([r.N for r in rings]...))
    ctxs = nothing
    if reduction in (:cb, :gbms)
        flcc = reduction === :gbms ? fmax : nothing
        ctxs = [cyclic_port_context(rings[i].cell,
                    i == exc_idx ? vcat(rings[i].couple_nodes, rings[i].tip_node) :
                                   rings[i].couple_nodes;
                    nfixed = nfixed, fmax_lcc = flcc, n_bar = n_bar,
                    basis = gbms_basis, nref = nref) for i in eachindex(rings)]
    end
    t_prep = time() - t0
    freqs = collect(df:df:fmax); u = zeros(length(freqs))
    t1 = time()
    for (i, f) in enumerate(freqs)
        uu = coupled_response_multi(rings, exc_idx, 2π * f; eta = MAT.eta,
                ncoupling = ncoupling, exc_sectors = exc_sectors,
                exc_weights = exc_weights, meas_sector = meas_sector, ctxs = ctxs)
        u[i] = abs(uu[1])
        verbose && i % 100 == 0 && @printf("   f=%.0f (%d/%d) %.0fs\n",
                                           f, i, length(freqs), time() - t1)
    end
    t_loop = time() - t1
    if csv !== nothing
        open(csv, "w") do io
            println(io, "frequency_Hz,ux_tip_abs_m")
            for i in eachindex(freqs); println(io, freqs[i], ",", u[i]); end
        end
    end
    redinfo(ctx) = ctx === nothing ? (nL = 0, red = 0) :
                   (nL = ctx.nL, red = ctx.B === nothing ? ctx.nL : size(ctx.B, 2))
    verbose && @printf("[multi] %d corps | prep %.0fs + boucle %.0fs\n",
                       length(rings), t_prep, t_loop)
    return (freqs = freqs, u = u, rings = rings, reduction = reduction,
            reds = ctxs === nothing ? nothing : [redinfo(c) for c in ctxs],
            dofs = [3size(r.sub.nodes, 1) for r in rings],
            timings = (prep = t_prep, loop = t_loop))
end
