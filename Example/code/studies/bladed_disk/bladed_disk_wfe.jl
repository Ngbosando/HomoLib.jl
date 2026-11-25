# WFE cyclique (Mencik, JSV 431, 2018) construit sur le module WFEM existant.
# AUCUNE reimplementation : la seule nouveaute est la transformation de
# coordonnees CYLINDRIQUES de la cellule (Eqs. 13-20 du papier), appliquee par
# congruence K <- T'KT exactement comme screw_coordinate_transform du cas
# cable7 (vissage). Ensuite tout le pipeline WFEM standard s'applique tel quel :
#   - cellule canonique (dofL/dofR/dofI/master + blocs K*/M* + KII_factor),
#   - CB : PeriodicStructures.cms_reduce_cell (modes a interfaces fixes existants),
#   - modes d'ondes / DSM : PeriodicStructures.periodic_dsm, PeriodicStructures.transfer_matrix_modes, ...
#
# Idee cle (papier Eq. 24) : en composantes cylindriques, la continuite entre
# deux sous-structures consecutives est l'IDENTITE. L'anneau ferme de N
# sous-structures avec une sous-structure excitee se traite donc comme le
# fuselage : bloc FE creux pour la sous-structure excitee (forces sur ses DOF
# de bord, face interne) + chaine periodique de N-1 cellules via periodic_dsm,
# refermee sur les deux interfaces de la sous-structure excitee.
#
#   interfaces : (1) = Γ+ de l'excitee = entree de la chaine ;
#                (N) = Γ- de l'excitee = sortie de la chaine.
#
# On ne lance PAS le calcul complet ici : ce fichier fournit les briques ;
# la validation (symplecticite, FE direct petit N) viendra ensuite.
using LinearAlgebra, SparseArrays
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
using PeriodicStructures
using PeriodicStructures: periodic_dsm, cms_reduce_cell, transfer_matrix_modes, reduced_dynamic_matrix
# machinerie cyclique generique : DESORMAIS DANS LE MODULE (dispersion/wfem/cyclic.jl)
using PeriodicStructures: cyclic_node_dofs, pair_interfaces_rz, try_pair_interfaces_rz,
             cyclic_coordinate_transform, cyclic_cell, cyclic_gamma_maps,
             combine_dsm, chain_dsm,
             cyclic_ring_context, cyclic_ring_response, cyclic_frf
include(joinpath(@__DIR__, "..", "..", "mesh", "bladed_disk_periodic_structures.jl"))

# =============================================================================
# 1. CYCLIC CELL AND COMPATIBILITY API
# =============================================================================

# alias de compatibilite (anciens noms bd_* des scripts existants)
const bd_node_dofs = cyclic_node_dofs
const bd_pair_gamma = pair_interfaces_rz
const bd_gamma_maps = cyclic_gamma_maps

"""
    bladed_disk_cell(sub, K, M; N) -> cell

Cellule cyclique canonique depuis une sous-structure `wfe_ready_substructure`
(delegue a PeriodicStructures.cyclic_cell).
"""
bladed_disk_cell(sub, K, M; N::Integer) =
    cyclic_cell(K, M, sub.nodes, sub.ind_GAMMA_MINUS, sub.ind_GAMMA_PLUS;
                N = N, elements = sub.elements, geometry = sub.geometry)

# fermetures d'anneau : wrappers de compatibilite vers WFEM
ring_context_fast(cell, K, M, keep; kw...) = cyclic_ring_context(cell, K, M, keep; kw...)
ring_response_fast(ctx, ω, F) = cyclic_ring_response(ctx, ω, F; method = :chain)
ring_response_cyclic(ctx, ω, F) = cyclic_ring_response(ctx, ω, F; method = :cyclic)

# chaine exacte (combine_dsm/chain_dsm) et transformation cylindrique :
# desormais dans WFEM (dispersion/wfem/cyclic.jl), importees ci-dessus.

# =============================================================================
# 2. CLOSED-RING WFE CONTEXTS AND RESPONSES
# =============================================================================

# Cellule canonique / appariement / cartes Γ : voir PeriodicStructures.cyclic_cell,
# PeriodicStructures.pair_interfaces_rz, PeriodicStructures.cyclic_gamma_maps (alias bd_* ci-dessus).

"""
    ring_context(cell, K, M; eta, nfixed = 20, cond_tol = 1e6) -> ctx

Precalculs INDEPENDANTS de la frequence pour la reponse de l'anneau ferme :
1. CB de l'interieur de la cellule via cms_reduce_cell (UNE fois — c'est ce qui
   ramene le cout par frequence au niveau du papier, Table 1) ;
2. cellule amortie (blocs complexes (1+iη)K̂, M̂) construite UNE fois ;
3. cartes d'interfaces G (rotations I⊗T∓) et matrice creuse D0 symbolique.
"""
function ring_context(cell, K, M; eta::Real, nfixed::Integer = 20, cond_tol::Real = 1e6,
                      period::Union{Nothing, Integer} = nothing)
    red = cms_reduce_cell(cell; nfixed = Int(nfixed))
    c = red.cell
    s = 1 + im * eta
    KIId = s .* Matrix(c.KII)
    celld = merge(c, (
        KMM = s .* Matrix(c.KMM), MMM = Matrix{ComplexF64}(Matrix(c.MMM)),
        KMI = s .* Matrix(c.KMI), KIM = s .* Matrix(c.KIM),
        KII = KIId, MMI = Matrix{ComplexF64}(Matrix(c.MMI)),
        MIM = Matrix{ComplexF64}(Matrix(c.MIM)), MII = Matrix{ComplexF64}(Matrix(c.MII)),
        KII_factor = factorize(KIId),
        params = merge(c.params, (L = cell.params.L,)),
    ))
    dofGm, dofGp, Tm, Tp = bd_gamma_maps(cell)
    n = length(dofGm)
    ndof = size(K, 1)
    G = spzeros(Float64, 2n, ndof)
    G[1:n, dofGp] .= Tp
    G[n+1:2n, dofGm] .= Tm
    # `period` : nombre de secteurs de la super-periode a refermer. Pour un
    # chargement M-symetrique (M charges identiques regulierement espacees),
    # la solution est periodique de periode N/M secteurs : on referme le bloc
    # excite sur une chaine de (period-1) cellules seulement (papier Sec. 3.1,
    # excitation 4-symetrique -> period = N/4, seuls les diametres nodaux
    # multiples de M repondent).
    P = period === nothing ? Int(cell.params.N) : Int(period)
    return (celld = celld, cb = red, G = G, n = n,
            K = SparseMatrixCSC{ComplexF64}(s .* K), M = SparseMatrixCSC{ComplexF64}(M),
            N = P, eta = Float64(eta), cond_tol = Float64(cond_tol))
end

"""
    ring_response(ctx, ω, F) -> q0

Version rapide par frequence (contexte precalcule par `ring_context`) :
periodic_dsm sur la cellule CB-reduite amortie + assemblage + LU creuse.
"""
function ring_response(ctx::NamedTuple, ω::Real, F::AbstractVector)
    Dchain = chain_dsm(ctx.celld, ω, ctx.N - 1)
    Dtot = (ctx.K .- ω^2 .* ctx.M) .+ ctx.G' * sparse(Dchain) * ctx.G
    # les produits G'·D·G peuvent laisser des rowvals non tries (UMFPACK :
    # "invalid matrix") -> recanonisation via sparse(findnz...)
    Is, Js, Vs = findnz(Dtot)
    return lu(sparse(Is, Js, Vs, size(Dtot, 1), size(Dtot, 2))) \ Vector{ComplexF64}(F)
end

# (anciennes ring_context_fast / ring_response_fast / ring_response_cyclic :
#  deplacees dans WFEM, cf. wrappers en tete de fichier)

"""
    ring_response(cell, sub, K, M, ω, F; eta, cond_tol = 1e6) -> q0

Reponse harmonique de l'anneau ferme de N sous-structures, chargee par le
vecteur F (taille 3*nnodes, typiquement des forces sur les noeuds de bord
`sub.ind_BOUNDARY` de la sous-structure excitee). Assemblage type fuselage :

    [ (1+iη)K - ω²M ]  (sous-structure excitee, cartesien local)
  + G' * periodic_dsm(cell, ω, N-1) * G   (chaine des N-1 autres, refermee)

avec G = [I⊗T+ sur Γ+ ; I⊗T- sur Γ-] (continuite = identite en cylindrique,
Eq. 24). Retourne le deplacement complet q0 de la sous-structure excitee.
Les modes/DSM de la chaine viennent du module WFEM (rien de reimplemente).
"""
function ring_response(cell, sub, K, M, ω::Real, F::AbstractVector;
                       eta::Real, cond_tol::Real = 1e6)
    N = cell.params.N
    ndof = 3 * size(sub.nodes, 1)
    length(F) == ndof || error("F doit avoir $(ndof) composantes.")

    dofGm, dofGp, Tm, Tp = bd_gamma_maps(cell)
    n = length(dofGm)

    # cellule amortie pour la chaine (blocs complexes, meme convention fuselage)
    s = 1 + im * eta
    celld = merge(cell, (
        KMM = s .* cell.KMM, MMM = SparseMatrixCSC{ComplexF64}(cell.MMM),
        KMI = s .* cell.KMI, KIM = s .* cell.KIM,
        KII = s .* cell.KII, MMI = SparseMatrixCSC{ComplexF64}(cell.MMI),
        MIM = SparseMatrixCSC{ComplexF64}(cell.MIM),
        MII = SparseMatrixCSC{ComplexF64}(cell.MII),
        KII_factor = factorize(s .* cell.KII),
    ))
    Dchain = chain_dsm(celld, ω, N - 1)

    # G : q0 -> [q̂ chaine gauche ; q̂ chaine droite] = [q̂Γ+ ; q̂Γ-]
    G = spzeros(Float64, 2n, ndof)
    G[1:n, dofGp] .= Tp
    G[n+1:2n, dofGm] .= Tm

    D0 = s .* K .- ω^2 .* M
    Dtot = SparseMatrixCSC{ComplexF64}(D0) .+ G' * sparse(Dchain) * G
    return lu(Dtot) \ Vector{ComplexF64}(F)
end


# =============================================================================
# 3. PERIODIC MESH AND FE SUBSTRUCTURE
# =============================================================================

"""
    wfe_ready_substructure(g; mesh_h, element_order, attempts = 3)

Enveloppe robuste : le maillage periodique de gmsh echoue parfois de maniere
non deterministe (faces Γ± non conformes) ; on verifie l'appariement (r,z) et
on remaille avec un mesh_h legerement perturbe si necessaire.
"""
function wfe_ready_substructure(g; mesh_h = 0.006, element_order = 1, attempts = 3)
    for a in 1:attempts
        h = mesh_h * (1.0, 1.031, 0.967)[min(a, 3)]
        sub = _wfe_ready_substructure_once(g; mesh_h = h, element_order = element_order)
        # appariement (r,z) : predicat non-lancant plutot que try/catch
        if try_pair_interfaces_rz(sub.nodes, sub.ind_GAMMA_MINUS,
                                  sub.ind_GAMMA_PLUS) !== nothing
            return sub
        end
        @warn "appariement Γ± rate (maillage non periodique), nouvel essai" attempt = a mesh_h = h
    end
    error("wfe_ready_substructure: maillage periodique non conforme apres $attempts essais.")
end

function _wfe_ready_substructure_once(g; mesh_h = 0.006, element_order = 1)
    gmsh.initialize()
    result = _mesh_substructure(g, mesh_h, element_order)
    gmsh.finalize()
    return result
end

function _mesh_substructure(g, mesh_h, element_order)
    configure_mesh!(element_order = element_order, mesh_h = mesh_h, terminal = 0)
        # pied maille plus grossierement (mesh_h_pied) : relever le plafond
        # global pour que les tailles portees par les points du pied s'appliquent
        hp = get(g, :mesh_h_pied, nothing)
        hp !== nothing && gmsh.option.setNumber("Mesh.MeshSizeMax",
                                                max(Float64(mesh_h), Float64(hp)))
        gmsh.model.add("$(g.name)_wfe_substructure")
        occ = gmsh.model.occ
        add_substructure!(occ, g; z_shift = 0.0, theta_phase = 0.0, mesh_h = mesh_h)
        fragment_all_volumes!(occ)   # SOUDE lame et pied (volumes OCC distincts sinon)

        # faces de coupe radiales du pied : centroides a θ = ∓π/N (les faces de
        # la lame, plaque mince a θ≈0, restent bien en dessous en |θ|).
        dth = pi / g.N
        gm_faces = Int[]; gp_faces = Int[]; inner_faces = Int[]
        # les faces de coupe vivent dans l'anneau du pied/disque : le filtre en
        # rayon exclut les parois laterales de la lame (en config lame_plate,
        # leur centroide tombe vers θ ≈ ±4.6°, dans la fenetre angulaire).
        rdisk = g.rayon_pied_interne + g.L_pied - 1e-4
        # bord interne : voile si present, sinon la jante
        rin_eff = Float64(get(g, :epaisseur_disque, 0.0)) > 0.0 ?
                  g.rayon_disque_interne : g.rayon_pied_interne
        rmord = Float64[]; rpord = Float64[]      # rayons pour tri listwise
        for (dim, tag) in gmsh.model.getEntities(2)
            cx, cy, _ = gmsh.model.occ.getCenterOfMass(2, tag)
            θ = atan(cy, cx); rc = hypot(cx, cy)
            if abs(θ + dth) < 0.3 * dth && rc < rdisk
                push!(gm_faces, tag); push!(rmord, rc)
            elseif abs(θ - dth) < 0.3 * dth && rc < rdisk
                push!(gp_faces, tag); push!(rpord, rc)
            elseif rc < rin_eff + 1e-4
                push!(inner_faces, tag)          # face cylindrique interne (bord B)
            end
        end
        (isempty(gm_faces) || isempty(gp_faces)) &&
            error("faces de coupe radiales non identifiees (Γ-: $(length(gm_faces)), Γ+: $(length(gp_faces)))")
        length(gm_faces) == length(gp_faces) ||
            error("Γ-/Γ+ : nombres de faces differents ($(length(gm_faces)) vs $(length(gp_faces)))")
        # setPeriodic apparie les listes terme a terme : aligner par rayon centroide
        gm_faces = gm_faces[sortperm(rmord)]
        gp_faces = gp_faces[sortperm(rpord)]

        # periodicite rotationnelle : la face -Δθ se transforme en +Δθ (rotation 2Δθ)
        c = cos(2dth); s = sin(2dth)
        rot = [c, -s, 0.0, 0.0,  s, c, 0.0, 0.0,  0.0, 0.0, 1.0, 0.0,  0.0, 0.0, 0.0, 1.0]
        gmsh.model.mesh.setPeriodic(2, gp_faces, gm_faces, rot)

        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(element_order)

        # extraction noeuds + Tet4
        tags, coords, _ = gmsh.model.mesh.getNodes()
        tags = Int.(tags)
        nodes_raw = fill(NaN, maximum(tags), 3)
        for (i, t) in enumerate(tags)
            nodes_raw[t, :] .= coords[3i-2:3i]
        end
        etypes, _, enodes = gmsh.model.mesh.getElements(3, -1)
        # ordre 1 : Tet4 (type gmsh 4). ordre 2 : Tet10 (type 11), a permuter de
        # l'ordre gmsh [v1 v2 v3 v4 e12 e23 e31 e14 e34 e24] vers l'ordre
        # treillis HomoLib [v1 e12 v2 e13 e23 v3 e14 e24 e34 v4].
        gtype, nn_el, ekind, perm = element_order == 1 ?
            (4, 4, :Tet4, collect(1:4)) :
            (11, 10, :Tet10, [1, 5, 2, 7, 6, 3, 8, 10, 9, 4])
        it = findfirst(==(gtype), etypes)
        it === nothing && error("pas d'elements de type $gtype dans le maillage")
        conn = reshape(Int.(enodes[it]), nn_el, :)'
        conn = conn[:, perm]

        facenodes(tags2d) = sort(unique(reduce(vcat,
            [Int.(gmsh.model.mesh.getNodes(2, t, true, false)[1]) for t in tags2d])))
        gm_n = facenodes(gm_faces); gp_n = facenodes(gp_faces)
        bn_n = isempty(inner_faces) ? Int[] : facenodes(inner_faces)

        # compactage
        used = sort(unique(vec(conn)))
        old2new = Dict(o => n for (n, o) in enumerate(used))
        nodes = nodes_raw[used, :]
        elements = [old2new[conn[i, j]] for i in axes(conn, 1), j in axes(conn, 2)]
        remap(v) = Int[old2new[x] for x in v if haskey(old2new, x)]

        return (
            nodes = nodes, elements = Matrix{Int}(elements),
            ind_GAMMA_MINUS = remap(gm_n), ind_GAMMA_PLUS = remap(gp_n),
            ind_BOUNDARY = remap(bn_n),
            geometry = g,
            element_kind = ekind,
            # colonnes sommets dans l'ordre treillis HomoLib (volumes/masses geo)
            vertex_cols = ekind === :Tet4 ? [1, 2, 3, 4] : [1, 3, 6, 10],
        )
end

# =============================================================================
# 4. ARTICLE LOADS AND OBSERVABLES
# =============================================================================

"charge article : paire de forces +eθ (haut/bas de la face interne du pied)."
function bd_excitation_pair(sub, ndof)
    bn = sub.ind_BOUNDARY
    θn(n) = atan(sub.nodes[n, 2], sub.nodes[n, 1])
    ztop = maximum(sub.nodes[bn, 3]); zbot = minimum(sub.nodes[bn, 3])
    ntop = bn[argmin(abs.(θn.(bn)) .+ abs.(sub.nodes[bn, 3] .- ztop))]
    nbot = bn[argmin(abs.(θn.(bn)) .+ abs.(sub.nodes[bn, 3] .- zbot))]
    eθ(n) = (θ = θn(n); [-sin(θ), cos(θ), 0.0])
    F = zeros(ComplexF64, ndof)
    F[3ntop-2:3ntop] .= eθ(ntop)
    F[3nbot-2:3nbot] .= eθ(nbot)
    return F, ntop, nbot
end

"observable article : coin haut du bout libre de la lame, direction eθ (= x)."
function bd_tip_observable(sub)
    r = [hypot(sub.nodes[i, 1], sub.nodes[i, 2]) for i in axes(sub.nodes, 1)]
    cand = findall(r .> 0.97 * maximum(r))
    rtip = cand[argmax(sub.nodes[cand, 3])]
    θ = atan(sub.nodes[rtip, 2], sub.nodes[rtip, 1])
    return rtip, [-sin(θ), cos(θ), 0.0]
end

# =============================================================================
# 5. COMPLETE FRF DRIVER
# =============================================================================

"""
    bladed_disk_frf(; g = p36_fig5_calibre(), kwargs...) -> (freqs, u, uz, ...)

FRF complete du benchmark P36 (JSV 2018, Fig. 6) en UN appel : maillage,
assemblage HomoLib, cellule cyclique, excitation 4-symetrique de l'article,
contexte reduit (CB + GBMS) et balayage par la voie cyclique.

Options principales :
  g          : parametres geometrie (p36_fig5_calibre() par defaut)
  mesh_h     : taille de maille (0.0075), element_order 1=Tet4 / 2=Tet10
  df, fmax   : pas et bande (5 Hz, 5000 Hz — comme l'article)
  symmetry   : M du chargement M-symetrique (4 -> super-periode N/4)
  reduction  : :gbms (defaut, boucle ~1.3 s) ou :cb (interface pleine)
  method     : :cyclic (defaut) ou :chain
  csv        : chemin de sortie optionnel

Retourne (freqs, u = |uθ| bout de lame, uz, mass, sub, ctx, timings).
"""
function bladed_disk_frf(; g = p36_fig5_calibre(), mesh_h = 0.0075,
                          element_order = 1,
                          E = 2.1e11, nu = 0.3, rho = 7800.0, eta = 5.0e-3,
                          df = 5.0, fmax = 5000.0, symmetry = 4,
                          reduction::Symbol = :gbms, method::Symbol = :cyclic,
                          nfixed = 30, nfixed_exc = 40,
                          n_bar = 1.5, mac_threshold = 0.6,
                          csv::Union{Nothing, AbstractString} = nothing,
                          verbose::Bool = true)
    t0 = time()
    sub = wfe_ready_substructure(g; mesh_h = mesh_h, element_order = element_order)
    mat = ElasticMaterial(3; E = E, ν = nu, ρ = rho)
    intord = sub.element_kind === :Tet4 ? 2 : 4
    geo = precompute_geometric_data(sub.element_kind, intord, 3,
                                    sub.elements, sub.nodes, mat)
    asm = assemble_KMF(sub.elements, sub.nodes, mat, 3, geo; compute_mass = :consistent)
    K, M = asm.K, asm.M
    mass = sum(M[1:3:end, 1:3:end])
    t_mesh = time() - t0

    cell = bladed_disk_cell(sub, K, M; N = g.N)
    F, ntop, nbot = bd_excitation_pair(sub, size(K, 1))
    rtip, et = bd_tip_observable(sub)
    keep = vcat(3ntop-2:3ntop, 3nbot-2:3nbot, 3rtip-2:3rtip)

    t1 = time()
    ctx = cyclic_ring_context(cell, K, M, keep;
                              eta = eta, nfixed = nfixed, nfixed_exc = nfixed_exc,
                              period = div(g.N, symmetry),
                              fmax_lcc = reduction === :gbms ? fmax : nothing,
                              n_bar = n_bar, mac_threshold = mac_threshold)
    t_ctx = time() - t1

    freqs = collect(df:df:fmax)
    t2 = time()
    U = cyclic_frf(ctx, F, [3rtip-2, 3rtip-1, 3rtip]; freqs = freqs, method = method)
    t_loop = time() - t2
    u = abs.(et[1] .* U[:, 1] .+ et[2] .* U[:, 2])
    uz = abs.(U[:, 3])

    if csv !== nothing
        open(csv, "w") do io
            println(io, "frequency_Hz,utheta_tip_abs_m,uz_tip_abs_m")
            for i in eachindex(freqs)
                println(io, freqs[i], ",", u[i], ",", uz[i])
            end
        end
    end
    timings = (mesh = t_mesh, contexte = t_ctx, boucle = t_loop,
               total = time() - t0)
    verbose && @info "bladed_disk_frf" dof = size(K, 1) mass timings
    return (freqs = freqs, u = u, uz = uz, mass = mass,
            sub = sub, ctx = ctx, timings = timings)
end

# =============================================================================
# 6. DISPERSION DRIVER
# =============================================================================

"""
    bladed_disk_dispersion(; g = p36_fig5_calibre(), kwargs...) -> (freqs, modes, ...)

Dispersion μ(ω) de la cellule couronne en UN appel : maillage + assemblage +
cellule cyclique + reduction (:cb ou :gbms) + modes d'ondes par la formulation
`formulation` (:alvaro — robuste en evanescence extreme — ou :transfer).
Retourne modes[i] = Vector de NamedTuples (lambda, k, qL, ..., eps_err).
"""
function bladed_disk_dispersion(; g = p36_fig5_calibre(), mesh_h = 0.0075,
                                 element_order = 1,
                                 E = 2.1e11, nu = 0.3, rho = 7800.0, eta = 5.0e-3,
                                 freqs = exp10.(range(2.0, log10(5000.0), length = 36)),
                                 formulation::Symbol = :alvaro,
                                 reduction::Symbol = :cb,
                                 nfixed = 30, fmax_lcc = 5000.0,
                                 n_bar = 1.5, mac_threshold = 0.6,
                                 verbose::Bool = true)
    sub = wfe_ready_substructure(g; mesh_h = mesh_h, element_order = element_order)
    mat = ElasticMaterial(3; E = E, ν = nu, ρ = rho)
    intord = sub.element_kind === :Tet4 ? 2 : 4
    geo = precompute_geometric_data(sub.element_kind, intord, 3,
                                    sub.elements, sub.nodes, mat)
    asm = assemble_KMF(sub.elements, sub.nodes, mat, 3, geo; compute_mass = :consistent)
    cell = bladed_disk_cell(sub, asm.K, asm.M; N = g.N)

    red = reduction === :gbms ?
          PeriodicStructures.gbms_reduce_cell(cell; nfixed = nfixed, fmax = fmax_lcc,
                                n_bar = n_bar, mac_threshold = mac_threshold).cell :
          cms_reduce_cell(cell; nfixed = nfixed).cell
    s = 1 + im * eta
    celld = merge(red, (
        KMM = s .* Matrix(red.KMM), MMM = Matrix{ComplexF64}(Matrix(red.MMM)),
        KMI = s .* Matrix(red.KMI), KIM = s .* Matrix(red.KIM),
        KII = s .* Matrix(red.KII), MMI = Matrix{ComplexF64}(Matrix(red.MMI)),
        MIM = Matrix{ComplexF64}(Matrix(red.MIM)),
        MII = Matrix{ComplexF64}(Matrix(red.MII)),
        KII_factor = factorize(s .* Matrix(red.KII)),
    ))
    modes = Vector{Any}(undef, length(freqs))
    for (i, f) in enumerate(freqs)
        ω = 2π * f
        modes[i] = formulation === :alvaro ? PeriodicStructures.alvaro_modes(celld, ω) :
                   formulation === :transfer ? PeriodicStructures.periodic_wave_modes(celld, ω) :
                   error("formulation :alvaro ou :transfer")
        verbose && i % 10 == 0 && @info "dispersion" f i length(freqs)
    end
    return (freqs = freqs, modes = modes, cell = cell, celld = celld, sub = sub)
end
