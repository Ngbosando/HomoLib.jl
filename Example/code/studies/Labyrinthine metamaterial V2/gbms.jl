# Adaptateur de l'étude vers la GBMS de PeriodicStructures.
# Aucune réimplémentation des algorithmes Craig–Bampton ou L-CC/MAC ici.
using PeriodicStructures: gbms_reduce_cell, lcc_retarget_basis
isdefined(@__MODULE__,:require_fsi_numbering) || include(joinpath(@__DIR__,"parametres.jl"))

"""Lire les coordonnées MSH 2.2 ASCII, triées par tag comme à l'assemblage."""
gbms_mesh_nodes(path)=msh22_mesh_nodes(path)

"""Faces guidées : seuls les UY restent physiques aux deux ports."""
function gbms_partition(xyz;tol=1e-9)
    fixed=Int[]
    for n in axes(xyz,1)
        abs(xyz[n,1])<tol && push!(fixed,3n-2)
        abs(xyz[n,3]+0.0365)<tol && push!(fixed,3n)
        if abs(xyz[n,2]+0.108)<tol || abs(xyz[n,2]-0.058)<tol
            push!(fixed,3n-2);push!(fixed,3n)
        end
    end
    free=setdiff(1:3size(xyz,1),fixed)
    index=zeros(Int,3size(xyz,1));index[free]=eachindex(free)
    key(n)=(round(xyz[n,1];digits=10),round(xyz[n,3];digits=10))
    left=sort!(findall(n->abs(xyz[n,2]+0.108)<tol,axes(xyz,1));by=key)
    right=sort!(findall(n->abs(xyz[n,2]-0.058)<tol,axes(xyz,1));by=key)
    !isempty(left) && length(left)==length(right) || error("Faces de tailles différentes ou vides")
    all(norm(xyz[l,[1,3]]-xyz[r,[1,3]],Inf)<tol for (l,r) in zip(left,right)) ||
        error("Appariement X/Z des faces impossible")
    dofL=index[3left .- 1];dofR=index[3right .- 1]
    all(>(0),vcat(dofL,dofR)) || error("UY de frontière contraint")
    boundary=vcat(dofL,dofR);interior=setdiff(eachindex(free),boundary)
    return (;free,dofL,dofR,boundary,interior,nodes=size(xyz,1))
end

function gbms_operator_blocks(cfg,name,p)
    raw=deserialize(joinpath(cfg.cache_dir,name))
    size(raw,1)==length(p.free) || error("Assemblage et contraintes incompatibles")
    # Indexer le CSC directement : Symmetric(CSC)[I,I] suit sinon un chemin
    # générique très coûteux sur Julia 1.12. Reconstruire la symétrie des
    # seuls blocs extraits, même si les indices de frontière sont permutés.
    B=p.boundary;I=p.interior
    symmetric_block(S)=S+sparse(transpose(S))-spdiagm(0=>Vector(diag(S)))
    BB=symmetric_block(raw[B,B])
    IB=raw[I,B]+sparse(transpose(raw[B,I]))
    II=symmetric_block(raw[I,I])
    return BB,IB,sparse(transpose(IB)),II
end

"""Construire uniquement les blocs utiles, sans copie globale permutée K/M."""
function gbms_cell(cfg,p)
    note("Extraction creuse des blocs K")
    KMM,KIM,KMI,KII=gbms_operator_blocks(cfg,"K.jls",p)
    GC.gc()
    note("Extraction creuse des blocs M")
    MMM,MIM,MMI,MII=gbms_operator_blocks(cfg,"M.jls",p)
    nL=length(p.dofL);nb=length(p.boundary);ni=length(p.interior)
    return (;dofL=collect(1:nL),dofR=collect(nL+1:nb),dofI=collect(nb+1:nb+ni),
        master=collect(1:nb),KMM,KMI,KIM,KII,MMM,MMI,MIM,MII,
        params=(;L=0.166,n_left=nL,n_right=nL,n_internal=ni))
end

gbms_settings(cfg)=(;method=:gbms_cb_lcc,implementation=:matrix_free_projected,
    nfixed=cfg.gbms_nfixed,fmax=cfg.gbms_fmax,nbar=cfg.gbms_nbar,
    mac=cfg.gbms_mac_threshold,initial_modes=cfg.gbms_initial_modes,
    max_modes=cfg.gbms_max_modes,eig_tol=cfg.eig_tol)

function gbms_signature(cfg)
    return (;mesh=mtime(cfg.mesh_file),K=mtime(joinpath(cfg.cache_dir,"K.jls")),
        M=mtime(joinpath(cfg.cache_dir,"M.jls")),operators=mtime(joinpath(cfg.cache_dir,"operators.jls")),
        settings=gbms_settings(cfg))
end

function current_gbms(cfg)
    file=joinpath(cfg.result_dir,"reduced.jls")
    isfile(file) || return false
    r=deserialize(file)
    return hasproperty(r,:method) && r.method==:gbms_cb_lcc && r.signature==gbms_signature(cfg)
end

"""Forces et observations portées sur les faces, comme dans l'étude physique."""
function gbms_port_projection(v,p,Psi,nfixed)
    length(v)==length(p.free) || throw(DimensionMismatch("Vecteur physique"))
    norm(view(v,p.interior))==0 || error("Un effort/une observation interne demande la projection ΓL correspondante")
    return vcat(Psi'*v[p.dofL],Psi'*v[p.dofR],zeros(nfixed))
end

# La permutation sauvegardée porte sur les ddl libres avant partition.
# La restreindre à I et la transporter vers [B,I], sans changer les champs.
function gbms_factor_options(cfg,p)
    file=joinpath(cfg.cache_dir,"permutation.jls")
    permutations=Dict{Int,Vector{Int}}()
    if isfile(file)
        perm=Int.(deserialize(file));n=length(p.free)
        length(perm)==n && isperm(perm) || error("Permutation nodale incompatible")
        interior_index=zeros(Int,n);interior_index[p.interior]=eachindex(p.interior)
        permutations[length(p.interior)]=filter(>(0),interior_index[perm])
        cell_index=zeros(Int,n);cell_index[vcat(p.boundary,p.interior)]=1:n
        permutations[n]=cell_index[perm]
    end
    return (;permutations,max_bytes=cfg.gbms_factor_budget)
end

function gbms_interior_signature(cfg,p)
    return (;mesh=mtime(cfg.mesh_file),K=mtime(joinpath(cfg.cache_dir,"K.jls")),
        M=mtime(joinpath(cfg.cache_dir,"M.jls")),nfixed=min(cfg.gbms_nfixed,length(p.interior)),tol=cfg.eig_tol)
end

# La base de face dépend du problème modal complet et de sa coupure,
# mais pas du nombre de modes intérieurs CB ni du chargement.
function gbms_boundary_signature(signature::NamedTuple)
    settings=Base.structdiff(signature.settings,(;nfixed=nothing))
    return (;mesh=signature.mesh,K=signature.K,M=signature.M,settings)
end

function gbms_saved_boundary(cfg,p)
    signature=gbms_boundary_signature(gbms_signature(cfg))
    file=joinpath(cfg.result_dir,"lcc_basis.jls")
    if isfile(file)
        saved=deserialize(file)
        saved.signature==signature && return saved.basis
        old=saved.signature
        if old.mesh==signature.mesh && old.K==signature.K && old.M==signature.M &&
                old.settings.eig_tol<=cfg.eig_tol && old.settings.method==signature.settings.method &&
                old.settings.implementation==signature.settings.implementation
            retargeted=lcc_retarget_basis(saved.basis;fmax=cfg.gbms_fmax,
                n_bar=cfg.gbms_nbar,mac_threshold=cfg.gbms_mac_threshold,svd_orth=true)
            if !isnothing(retargeted) && retargeted.n_lcc_initial<=cfg.gbms_max_modes
                note("Traces propres L-CC reprises pour la coupure $(cfg.gbms_nbar*cfg.gbms_fmax) Hz")
                return retargeted
            end
        end
    end
    # Compatibilité avec les premières sorties GBMS : seule Ψ était gardée.
    # Les compteurs intermédiaires et les fréquences L-CC ne sont pas inventés.
    file=joinpath(cfg.result_dir,"basis.jls")
    if isfile(file)
        saved=deserialize(file)
        if saved.method==:gbms_cb_lcc && gbms_boundary_signature(saved.signature)==signature
            Psi=saved.Psi
            size(Psi,1)==length(p.dofL) || error("Base de face sauvegardée incompatible")
            return (;Psi_LR=Psi,n_lcc_orth=size(Psi,2),n_lcc_initial=nothing,
                n_lcc_after_mac=nothing,mac_values=Float64[],gammas=Float64[],
                meta=(;cutoff_enclosed=true,n_target_final=nothing,source=:saved_basis,
                    frequency_data_available=false))
        end
    end
    return nothing
end

function reduce_gbms(cell,p,operators,cfg;reducer=gbms_reduce_cell)
    note("GBMS : $(length(p.interior)) ddl intérieurs, $(length(p.dofL)) UY par face ; $(cfg.gbms_nfixed) modes fixes demandés")
    cbfile=joinpath(cfg.result_dir,"cb_modes.jls")
    cb_signature=gbms_interior_signature(cfg,p)
    cb=nothing
    if isfile(cbfile)
        saved=deserialize(cbfile)
        if saved.signature==cb_signature && size(saved.basis.vectors)==(length(p.interior),cb_signature.nfixed)
            cb=saved.basis
            note("Reprise des modes internes GBMS déjà calculés")
        end
        saved=nothing;GC.gc()
    end
    function save_cb(basis)
        cfg.save_basis || return
        checkpoint(cbfile,(;signature=cb_signature,basis))
        note("Modes internes GBMS sauvegardés avant L-CC")
    end
    lcc_basis=gbms_saved_boundary(cfg,p)
    function save_lcc(basis)
        cfg.save_basis || return
        signature=gbms_boundary_signature(gbms_signature(cfg))
        checkpoint(joinpath(cfg.result_dir,"lcc_basis.jls"),(;signature,basis))
        note("Base L-CC sauvegardée avant projection")
    end
    # Pérenniser aussi la base des premières sorties, sans recréer L-CC.
    isnothing(lcc_basis) || save_lcc(lcc_basis)
    red=reducer(cell;cb=cb,on_fixed_basis=save_cb,lcc_basis=lcc_basis,on_boundary_basis=save_lcc,nfixed=min(cfg.gbms_nfixed,length(p.interior)),fmax=cfg.gbms_fmax,
        n_bar=cfg.gbms_nbar,mac_threshold=cfg.gbms_mac_threshold,svd_orth=true,
        initial_lcc_modes=cfg.gbms_initial_modes,max_lcc_modes=cfg.gbms_max_modes,
        cb_mode=:matrix_free_projected,solver=:auto,iterative_solver=cfg.gbms_eigensolver,
        # KII est vérifiée définie positive : garder huit candidats de marge.
        candidate_modes=min(length(p.interior)-2,cfg.gbms_nfixed+8),
        tol=cfg.eig_tol,lcc_eig_tol=cfg.eig_tol,verbose=true,
        factor_options=gbms_factor_options(cfg,p))
    red.lcc.meta.cutoff_enclosed || error("Coupure L-CC non encadrée : augmenter gbms_max_modes")
    Phi=red.cb.vectors;Psi=real.(red.lcc.Psi_LR)
    norm(imag.(red.lcc.Psi_LR))<1e-8*max(norm(Psi),1) || error("Base de frontière complexe inattendue pour ce solide réel")
    nr=size(Phi,2);m=size(Psi,2)
    nr==min(cfg.gbms_nfixed,length(p.interior)) || error("Modes internes manquants : augmenter la marge de candidats")
    r=(;method=:gbms_cb_lcc,Kr=Matrix(red.cell.K),Mr=Matrix(red.cell.M),
        fr=gbms_port_projection(operators.f,p,Psi,nr),
        cir=gbms_port_projection(operators.ci,p,Psi,nr),cor=gbms_port_projection(operators.co,p,Psi,nr),
        n=2m+nr,nodes=p.nodes,internal_modes=nr,boundary_modes_per_face=m,
        internal_frequencies_Hz=sqrt.(max.(real.(red.cb.values),0))./(2pi),
        boundary_cutoff_Hz=cfg.gbms_nbar*cfg.gbms_fmax,
        signature=gbms_signature(cfg),loss_factor=cfg.loss_factor,frequencies=collect(cfg.frequencies))
    note("GBMS construite : $nr modes internes + 2 × $m modes de frontière = $(r.n) coordonnées")
    return r,(;method=:gbms_cb_lcc,partition=p,Phi,Psi,signature=r.signature)
end

