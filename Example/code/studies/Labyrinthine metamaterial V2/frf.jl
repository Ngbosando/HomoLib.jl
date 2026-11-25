# FRF du solide réduit par les briques GBMS de PeriodicStructures.
using DelimitedFiles
import KrylovKit
import PeriodicStructures
using PeriodicStructures: structural_harmonic_response, project_operator, coupled_reference_point,
    coupled_acoustic_pencil, harmonic_response, coupled_solid_expand, coupled_solid_project, coupled_physical_action,
    append_solid_response, append_pressure_response, append_air_projection,
    append_solid_projection, corrected_coupling
isdefined(@__MODULE__,:require_fsi_numbering) || include(joinpath(@__DIR__,"parametres.jl"))
isdefined(@__MODULE__,:reduce_gbms) || include(joinpath(@__DIR__,"gbms.jl"))

function write_transfer(path,rows)
    open(path*".tmp","w") do io
        println(io,"frequency_Hz,ain_real,ain_imag,aout_real,aout_imag,TF_dB,phase_deg")
        for row in rows;println(io,join(row,','));end
    end
    mv(path*".tmp",path;force=true)
end

function solve_quarter(cfg=solid_case())
    BLAS.set_num_threads(cfg.blas_threads);mkpath(cfg.result_dir)
    if current_gbms(cfg)
        r=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
        note("Matrices GBMS compatibles réutilisées")
    else
        xyz=gbms_mesh_nodes(cfg.mesh_file);p=gbms_partition(xyz);xyz=nothing
        operators=deserialize(joinpath(cfg.cache_dir,"operators.jls"))
        operators.nodes==p.nodes || error("Maillage/assemblage incompatibles")
        hasproperty(operators,:upper_storage) && operators.upper_storage || error("Assemblage triangulaire supérieur attendu")
        cell=gbms_cell(cfg,p);GC.gc()
        r,basis=reduce_gbms(cell,p,operators,cfg)
        checkpoint(joinpath(cfg.result_dir,"reduced.jls"),r)
        if cfg.save_basis
            # ΦI reste dans cb_modes.jls : ne pas dupliquer cette grande matrice.
            saved_basis=merge(Base.structdiff(basis,(;Phi=nothing)),(;interior_file="cb_modes.jls"))
            checkpoint(joinpath(cfg.result_dir,"basis.jls"),saved_basis)
        end
        cell=nothing;basis=nothing;GC.gc()
    end
    r=merge(r,(;loss_factor=cfg.loss_factor,frequencies=collect(cfg.frequencies)))
    checkpoint(joinpath(cfg.result_dir,"reduced.jls"),r)
    rows=structural_harmonic_response(r.Kr,r.Mr,r.fr,r.cir,r.cor;frequencies=cfg.frequencies,loss_factor=cfg.loss_factor)
    write_transfer(joinpath(cfg.result_dir,"transfer.csv"),rows)
    direct_error=validate_gbms_reference(r,cfg)
    open(joinpath(cfg.result_dir,"metadata.txt"),"w") do io
        println(io,"method=GBMS Craig-Bampton + L-CC/MAC (PeriodicStructures)")
        println(io,"nodes=$(r.nodes)\nreduced_dofs=$(r.n)\ninternal_modes=$(r.internal_modes)\nboundary_modes_per_face=$(r.boundary_modes_per_face)")
        println(io,"fixed_interface_max_Hz=$(isempty(r.internal_frequencies_Hz) ? 0.0 : maximum(r.internal_frequencies_Hz))\nboundary_cutoff_Hz=$(r.boundary_cutoff_Hz)")
        println(io,"loss_factor=$(cfg.loss_factor)\nreduction_convergence=not_established\nmesh_convergence=not_yet_checked")
        println(io,"reference_max_abs_error_dB=$(isnothing(direct_error) ? "unavailable" : direct_error)")
        println(io,"plate_boundary=$(cfg.plate_boundary)\nupdated=$(now())")
    end
    write(joinpath(cfg.result_dir,"gbms_ready.txt"),"GBMS construite ; la convergence en ordre et en maillage est à vérifier.\n")
    note("Transmission GBMS enregistrée : $(cfg.result_dir)")
    return (;r...,rows)
end

"""Comparer aux résolutions directes déjà calculées, sans nouveau grand facteur."""
function validate_gbms_reference(r,cfg)
    reference=gbms_reference_points(r,cfg)
    isempty(reference) && return nothing
    frequencies=first.(reference)
    rows=structural_harmonic_response(r.Kr,r.Mr,r.fr,r.cir,r.cor;frequencies,loss_factor=cfg.loss_factor)
    deltas=[rows[i][6]-reference[i][2] for i in eachindex(rows)]
    open(joinpath(cfg.result_dir,"validation_gbms.csv"),"w") do io
        println(io,"frequency_Hz,full_dB,gbms_dB,gbms_minus_full_dB,full_phase_deg,gbms_phase_deg")
        for i in eachindex(rows)
            println(io,join((frequencies[i],reference[i][2],rows[i][6],deltas[i],reference[i][3],rows[i][7]),','))
        end
    end
    note("Contrôle direct/GBMS : écart max=$(maximum(abs,deltas)) dB sur $(length(rows)) fréquences ; contrôle à maillage fixé")
    return maximum(abs,deltas)
end

# Préconditionnement réel : l'opérateur GMRES garde les N inconnues physiques.
struct FullReferenceMap{TK,TM,TF,TS}
    K::TK
    M::TM
    factor::TF
    scale::TS
    omega2::Float64
    loss_factor::Float64
end

function (op::FullReferenceMap)(y)
    u=op.scale .* (op.factor\y)
    result=op.K*u
    result .*=1+im*op.loss_factor
    mul!(result,op.M,u,-op.omega2,1)
    result .*=op.scale
    return result
end

function full_scaled_stiffness(KU,MU,omega2,scale;mass_sign=-1)
    upper=KU+mass_sign*omega2*MU
    P=upper+sparse(transpose(upper))-spdiagm(0=>Vector(diag(upper)))
    for j in axes(P,2),z in nzrange(P,j)
        P.nzval[z]*=scale[P.rowval[z]]*scale[j]
    end
    return P
end

function full_reference_factor(KU,MU,omega2,scale,perm;max_bytes=Inf)
    P=full_scaled_stiffness(KU,MU,omega2,scale;mass_sign=1)
    options=(;permutations=Dict(size(P,1)=>perm),max_bytes)
    return PeriodicStructures.cms_cholesky(Symmetric(P);factor_options=options)
end

"""Résoudre le système complet, sans troncature, par GMRES préconditionné.

Le produit dynamique utilise les K/M triangulaires ; le préconditionnement
réel K + ω₀²M, construit une seule fois, remplace la LU complexe trop
volumineuse. Le résidu est vérifié sur
les N équations physiques. Les points terminés sont repris depuis le cache.
"""
function solve_full_reference(cfg=solid_case();frequencies,
        outdir=joinpath(dirname(cfg.result_dir),"reference_complete"))
    BLAS.set_num_threads(cfg.blas_threads);mkpath(outdir)
    signature=(;mesh=mtime(cfg.mesh_file),K=mtime(joinpath(cfg.cache_dir,"K.jls")),
        M=mtime(joinpath(cfg.cache_dir,"M.jls")),operators=mtime(joinpath(cfg.cache_dir,"operators.jls")),
        loss_factor=cfg.loss_factor)
    file=joinpath(outdir,"reference.jls")
    done=Dict{Float64,NTuple{7,Float64}}();residuals=Dict{Float64,Float64}();times=Dict{Float64,Float64}()
    if isfile(file)
        old=deserialize(file)
        if old.signature==signature
            for (i,row) in enumerate(old.rows)
                done[row[1]]=row;residuals[row[1]]=old.residuals[i];times[row[1]]=old.seconds[i]
            end
        end
    end
    requested=unique(Float64.(collect(frequencies)))
    !isempty(requested) && all(x->isfinite(x)&&x>0,requested) || error("Fréquences complètes invalides")
    pending=filter(f->!haskey(done,f),requested)
    isempty(pending) && return deserialize(file)
    note("Référence complète GMRES : $(length(pending)) nouveaux points ; aucune troncature")
    KU=deserialize(joinpath(cfg.cache_dir,"K.jls"));MU=deserialize(joinpath(cfg.cache_dir,"M.jls"))
    K=Symmetric(KU,:U);M=Symmetric(MU,:U);n=size(K,1)
    operators=deserialize(joinpath(cfg.cache_dir,"operators.jls"))
    scale=Vector(1 ./sqrt.(abs.(diag(K))+(2pi*maximum(requested))^2 .*abs.(diag(M))))
    all(isfinite,scale) || error("Diagonale de mise à l'échelle invalide")
    permfile=joinpath(cfg.cache_dir,"permutation.jls")
    perm=isfile(permfile) ? Int.(deserialize(permfile)) : collect(1:n)
    length(perm)==n && isperm(perm) || error("Permutation complète invalide")
    rhs=ComplexF64.(Vector(scale .*operators.f))
    old_reference=isfile(cfg.reference_file) ? readdlm(cfg.reference_file,',',Float64;skipstart=1) : zeros(0,9)
    compatible_history=size(old_reference,1)>0 && size(old_reference,2)>=8 &&
        all(old_reference[:,5].==operators.nodes) &&
        maximum(abs.(old_reference[:,6].-signature.K))<1e-3 &&
        maximum(abs.(old_reference[:,7].-signature.M))<1e-3 && all(old_reference[:,8].==cfg.loss_factor)
    anchor_hz=maximum(requested)/2
    note("Préconditionnement positif partagé : $anchor_hz Hz")
    factor=full_reference_factor(KU,MU,(2pi*anchor_hz)^2,scale,perm;max_bytes=cfg.gbms_factor_budget)
    GC.gc()
    for (step,hz) in enumerate(pending)
        omega2=(2pi*hz)^2
        seconds=@elapsed begin
            note("Complet $step/$(length(pending)) : résolution des $n équations à $hz Hz")
            op=FullReferenceMap(K,M,factor,scale,omega2,cfg.loss_factor)
            y,info=KrylovKit.linsolve(op,rhs;atol=0.,rtol=1e-11,krylovdim=120,maxiter=30,verbosity=0)
            u=scale .* (factor\y)
            residual=norm((1+im*cfg.loss_factor)*(K*u)-omega2*(M*u)-operators.f)/norm(operators.f)
            note("Complet $hz Hz : $(info.numops) produits ; résidu physique=$residual")
            residual<1e-7 || error("Résidu complet trop élevé à $hz Hz : $residual")
            ai=-omega2*sum(operators.ci.*u);ao=-omega2*sum(operators.co.*u);tf=ao/ai
            row=(hz,real(ai),imag(ai),real(ao),imag(ao),20log10(abs(tf)),rad2deg(angle(tf)))
            all(isfinite,row) || error("Référence complète non finie")
            op=nothing;u=nothing;y=nothing;info=nothing;GC.gc()
        end
        old=findfirst(==(hz),old_reference[:,1])
        if compatible_history && !isnothing(old)
            gap=row[6]-old_reference[old,2]
            abs(gap)<1e-3 || error("Référence historique à $hz Hz : actuel=$(row[6]) dB, historique=$(old_reference[old,2]) dB, résidu=$residual")
        end
        done[hz]=row;residuals[hz]=residual;times[hz]=seconds
        ordered=sort!(collect(keys(done)))
        data=(;signature,nodes=operators.nodes,rows=[done[f] for f in ordered],
            residuals=[residuals[f] for f in ordered],seconds=[times[f] for f in ordered],solver=:full_gmres_shared_cholesky)
        checkpoint(file,data);write_transfer(joinpath(outdir,"transfer.csv"),data.rows)
        note("Complet terminé $step/$(length(pending)) : $hz Hz ; $(round(seconds;digits=1)) s")
    end
    finalize(factor)
    return deserialize(file)
end

"""Réunir uniquement les références directes du même problème physique."""
function gbms_reference_points(r,cfg)
    points=Dict{Float64,Tuple{Float64,Float64}}()
    if isfile(cfg.reference_file)
        ref=readdlm(cfg.reference_file,',',Float64;skipstart=1)
        compatible=all(ref[:,5].==r.nodes) && all(ref[:,8].==cfg.loss_factor) &&
            maximum(abs.(ref[:,6].-r.signature.K))<1e-3 && maximum(abs.(ref[:,7].-r.signature.M))<1e-3 &&
            (size(ref,2)<9 || maximum(abs.(ref[:,9].-r.signature.operators))<1e-3)
        if compatible
            for row in eachrow(ref);points[row[1]]=(row[2],row[3]);end
        end
    end
    file=joinpath(dirname(cfg.result_dir),"reference_complete","reference.jls")
    if isfile(file)
        full=deserialize(file)
        expected=(;mesh=r.signature.mesh,K=r.signature.K,M=r.signature.M,
            operators=r.signature.operators,loss_factor=cfg.loss_factor)
        if full.signature==expected && full.nodes==r.nodes
            for row in full.rows;points[row[1]]=(row[6],row[7]);end
        end
    end
    return [(hz,points[hz]...) for hz in sort!(collect(keys(points)))]
end

"""Extraire un ordre intérieur inférieur d'une même base GBMS.

Les coordonnées de frontière et leur coupure restent identiques. Cette
sous-matrice est la projection Galerkin sur les premiers modes internes,
sans nouveau calcul propre ni nouvelle condensation statique.
"""
function truncate_gbms_interior(r,nfixed::Integer)
    r.method==:gbms_cb_lcc || error("Résultat GBMS attendu")
    hasproperty(r,:residual_vectors) && throw(ArgumentError("Tronquer la base modale initiale ; les compléments enrichis ne sont pas des modes propres ordonnés"))
    0<=nfixed<=r.internal_modes || throw(ArgumentError("Ordre intérieur hors de la base disponible"))
    nfixed==r.internal_modes && return r
    n=2*r.boundary_modes_per_face+nfixed;idx=1:n
    settings=merge(r.signature.settings,(;nfixed=Int(nfixed)))
    signature=merge(r.signature,(;settings))
    base=hasproperty(r,:rows) ? Base.structdiff(r,(;rows=nothing)) : r
    source_modes=hasproperty(r,:basis_source_modes) ? r.basis_source_modes : r.internal_modes
    return merge(base,(;Kr=r.Kr[idx,idx],Mr=r.Mr[idx,idx],fr=r.fr[idx],
        cir=r.cir[idx],cor=r.cor[idx],n,internal_modes=Int(nfixed),
        internal_frequencies_Hz=r.internal_frequencies_Hz[1:nfixed],
        signature,basis_source_modes=source_modes))
end

"""Enrichissement intérieur GBMS, piloté par les références complètes du même maillage.

Les fréquences de référence servent à choisir où contrôler la précision ;
les vecteurs ajoutés viennent exclusivement du résidu K/M et du chargement.
Le résultat initial reste dans gbms/. La variante enrichie va dans gbms_enrichi/.
La stabilité d'un balayage fin est contrôlée en plus de l'écart au complet.
"""
function converge_gbms(cfg=solid_case(;gbms_nfixed=640);
        tolerance_db=0.05,stability_db=0.025,max_steps=8,
        outdir=joinpath(dirname(cfg.result_dir),"gbms_enrichi"))
    BLAS.set_num_threads(cfg.blas_threads);mkpath(outdir)
    base=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
    base.signature==gbms_signature(cfg) || error("Paramètres incompatibles avec la GBMS sauvegardée")
    base.loss_factor==cfg.loss_factor || error("Amortissement différent : recalculer les références et revalider la base enrichie")
    reference=gbms_reference_points(base,cfg)
    isempty(reference) && error("Référence complète requise pour ce contrôle de convergence")
    rf=first.(reference);rd=getindex.(reference,2)
    grid=sort!(unique(vcat(collect(20.:5.:2000.),collect(990.:.1:1040.),rf)))
    # Une diagonalisation du modèle réduit remplace des centaines de LU denses.
    function scan(r,fs)
        scale=1 ./sqrt.(diag(r.Mr))
        e=eigen(Symmetric(scale .*r.Kr .*transpose(scale)),Symmetric(scale .*r.Mr .*transpose(scale)))
        V=scale .*e.vectors;load=V'*r.fr
        pin=(transpose(r.cir)*V)[:].*load;pout=(transpose(r.cor)*V)[:].*load
        return [20log10(abs(sum(pout./((1+im*r.loss_factor).*e.values.-(2pi*f)^2))/
            sum(pin./((1+im*r.loss_factor).*e.values.-(2pi*f)^2)))) for f in fs]
    end
    cachefile=joinpath(outdir,"enrichment.jls")
    if isfile(cachefile) && isfile(joinpath(outdir,"reduced.jls"))
        cached_info=deserialize(cachefile);cached=deserialize(joinpath(outdir,"reduced.jls"))
        if cached_info.signature==base.signature && cached.loss_factor==cfg.loss_factor && cached_info.converged &&
                last(cached_info.history).max_change_db<=stability_db &&
                maximum(abs.(scan(cached,rf).-rd))<=tolerance_db
            gap=validate_gbms_reference(cached,merge(cfg,(;result_dir=outdir)))
            metadata=joinpath(outdir,"metadata.txt")
            if isfile(metadata)
                text=read(metadata,String)
                text=replace(text,r"reference_max_abs_error_dB=[^\r\n]+"=>"reference_max_abs_error_dB=$gap",
                    r"validated_reference_points=\d+"=>"validated_reference_points=$(length(rf))")
                write(metadata,text)
            end
            note("GBMS enrichie validée réutilisée ; aucun grand calcul relancé")
            return cached
        end
    end
    saved=deserialize(joinpath(cfg.result_dir,"basis.jls"));p=saved.partition;Psi=saved.Psi
    fixed=deserialize(joinpath(cfg.result_dir,saved.interior_file))
    fixed.signature==gbms_interior_signature(cfg,p) || error("Modes internes incompatibles")
    Phi=fixed.basis.vectors
    size(Phi,2)==base.internal_modes || error("Ordre intérieur incompatible")
    m=size(Psi,2);L=[Psi zeros(size(Psi));zeros(size(Psi)) Psi]
    saved=nothing;fixed=nothing;GC.gc()
    cell=gbms_cell(cfg,p);GC.gc()
    note("Enrichissement : factorisation KII partagée, $(size(Phi,2)) modes conservés")
    factor,_,_=PeriodicStructures.regularized_KII_factor(cell.KII,length(p.interior);
        factor_options=gbms_factor_options(cfg,p))
    r=base;Z=zeros(length(p.interior),0);history=NamedTuple[];previous=scan(r,grid)
    converged=false
    for step in 1:max_steps
        errors=scan(r,rf).-rd;hz=rf[argmax(abs.(errors))]
        note("Complément $step : résidu physique à $hz Hz ; écart complet=$(maximum(abs,errors)) dB")
        correction=PeriodicStructures.gbms_residual_step(cell,r.Kr,r.Mr,r.fr,Phi,L,Z;
            frequency=hz,loss_factor=r.loss_factor,factor)
        correction.added>0 || error("Base intérieure saturée ; contrôler la frontière L-CC")
        Z=correction.Z;nz=size(Z,2)
        r=merge(base,(;Kr=correction.K,Mr=correction.M,fr=correction.f,
            cir=vcat(base.cir,zeros(nz)),cor=vcat(base.cor,zeros(nz)),n=base.n+nz,
            internal_modes=base.internal_modes+nz,fixed_interface_modes=base.internal_modes,
            residual_vectors=nz,enrichment=:interior_residual_flexibility,
            signature=merge(base.signature,(;enrichment=(;kind=:interior_residual_flexibility,vectors=nz)))))
        now=scan(r,grid);errors=scan(r,rf).-rd
        delta=maximum(abs.(now.-previous));gap=maximum(abs,errors)
        near=findall(f->990<=f<=1040,grid);dip=grid[near[argmin(now[near])]]
        push!(history,(;step,vectors=nz,seed_Hz=hz,max_error_db=gap,max_change_db=delta,dip_Hz=dip))
        note("$nz compléments : erreur complet=$gap dB ; variation=$delta dB ; creux=$dip Hz")
        converged=gap<=tolerance_db && delta<=stability_db
        checkpoint(joinpath(outdir,"reduced.jls"),r)
        checkpoint(joinpath(outdir,"enrichment.jls"),(;signature=base.signature,Z,history,
            tolerance_db,stability_db,converged,reference_frequencies=rf))
        open(joinpath(outdir,"convergence.csv"),"w") do io
            println(io,join(string.(keys(first(history))),','))
            for row in history;println(io,join(values(row),','));end
        end
        previous=now
        converged && break
    end
    finalize(factor);factor=nothing;cell=nothing;Phi=nothing;GC.gc()
    # Vérification indépendante du petit solveur spectral aux fréquences contrôlées.
    rows=structural_harmonic_response(r.Kr,r.Mr,r.fr,r.cir,r.cor;frequencies=grid,loss_factor=r.loss_factor)
    maximum(abs.(getindex.(rows,6).-previous))<1e-3 || error("Diagonalisation réduite imprécise")
    write_transfer(joinpath(outdir,"transfer.csv"),rows)
    checked_cfg=merge(cfg,(;result_dir=outdir))
    error_db=validate_gbms_reference(r,checked_cfg)
    open(joinpath(outdir,"metadata.txt"),"w") do io
        println(io,"method=GBMS + flexibilité résiduelle intérieure\nnodes=$(r.nodes)\nfixed_interface_modes=$(r.fixed_interface_modes)\nresidual_vectors=$(r.residual_vectors)\nreduced_dofs=$(r.n)")
        println(io,"reference_max_abs_error_dB=$error_db\ntolerance_dB=$tolerance_db\nstability_tolerance_dB=$stability_db\nvalidated_reference_points=$(length(rf))\nreduction_convergence=$(converged ? "passed_reference_and_stability_checks" : "not_established")\nmesh_convergence=not_established")
    end
    converged || error("Tolérance non atteinte : résultat intermédiaire sauvegardé")
    note("Convergence contrôlée : erreur $error_db dB sur $(length(rf)) références")
    return r
end

"""Reconstituer ΓL avec le solveur de la bibliothèque, sans la grande base T.
ΓL est indépendant des modes CB retenus : le cache reste réutilisable lors
qu'on augmente leur nombre. Les résolutions sont groupées par 12 colonnes.
"""
function prepare_constraint_lift(cfg)
    basis=deserialize(joinpath(cfg.result_dir,"basis.jls"));p=basis.partition
    signature=gbms_boundary_signature(basis.signature)
    file=joinpath(cfg.result_dir,"constraint_lift.jls")
    if isfile(file)
        old=deserialize(file)
        old.signature==signature || error("Relèvement ΓL périmé")
        return old
    end
    _,KIB,_,KII=gbms_operator_blocks(cfg,"K.jls",p)
    Psi=basis.Psi;m=size(Psi,2);L=zeros(length(p.boundary),2m)
    L[1:size(Psi,1),1:m]=Psi;L[size(Psi,1)+1:end,m+1:end]=Psi
    note("Relèvement statique GBMS : $(2m) colonnes")
    F,epsilon,kind=PeriodicStructures.regularized_KII_factor(KII,length(p.interior);
        factor_options=gbms_factor_options(cfg,p))
    epsilon==0 || error("Relèvement régularisé inattendu")
    GammaL=Matrix{Float64}(undef,length(p.interior),2m)
    for first in 1:12:2m
        cols=first:min(first+11,2m)
        rhs=KIB*view(L,:,cols)
        GammaL[:,cols]=-(F\rhs)
    end
    residual=norm(KII*view(GammaL,:,1)+KIB*view(L,:,1))/max(norm(KIB*view(L,:,1)),eps())
    residual<1e-7 || error("Résidu du relèvement GBMS : $residual")
    result=(;GammaL,L,signature,residual)
    checkpoint(file,result)
    return result
end

"""Projeter B avec [L;ΓL] et [0;Φ], sans matérialiser T dans l'espace physique."""
function project_air_coupling(mode,cfg,acfg=air_case(basename(cfg.cache_dir)))
    BLAS.set_num_threads(cfg.blas_threads)
    dir=air_directory(acfg,mode)
    saved=deserialize(joinpath(dir,"coupling_physical.jls"))
    require_fsi_numbering(saved.signature)
    r=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
    expected=(;physical=saved.signature,solid=r.signature)
    cache=joinpath(dir,"coupling_gbms.jls")
    if isfile(cache)
        previous=deserialize(cache)
        previous.signature==expected && return previous.C
        previous=nothing;GC.gc()
    end
    basis=deserialize(joinpath(cfg.result_dir,"basis.jls"));p=basis.partition
    lift=deserialize(joinpath(cfg.result_dir,"constraint_lift.jls"))
    lift.signature==gbms_boundary_signature(basis.signature) || error("Relèvement incompatible")
    BI=saved.B[p.interior,:];BB=saved.B[p.boundary,:]
    CB=transpose(lift.L)*BB+transpose(lift.GammaL)*BI
    lift=nothing;BB=nothing;GC.gc()
    cb=deserialize(joinpath(cfg.result_dir,basis.interior_file))
    CI=transpose(cb.basis.vectors)*BI
    C=vcat(CB,CI)
    r=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
    size(C,1)==r.n || error("Ordre GBMS/couplage incompatible")
    signature=(;physical=saved.signature,solid=r.signature)
    checkpoint(joinpath(dir,"coupling_gbms.jls"),(;C,signature,area=saved.area,
        max_projection=saved.max_projection))
    note("Couplage GBMS projeté : $(size(C))")
    return C
end

"""Base acoustique réelle M0-orthonormée ; la PML reste dans H et M projetées.
Le décalage positif conserve le mode de pression constant de la cavité.
La réduction structurelle demeure la GBMS ; aucune base Krylov globale
ne la remplace. Les opérateurs physiques sont conservés pour vérification.
"""
function reduce_air_modes(mode,acfg=air_config();nmodes=320)
    BLAS.set_num_threads(2)
    dir=air_directory(acfg,mode);a=deserialize(joinpath(dir,"acoustic_operators.jls"))
    file=joinpath(dir,"pressure_modes_$(nmodes).jls")
    signature=(;operators=a.signature,nmodes,sound_speed=acfg.sound_speed,shift_Hz=200.,tol=1e-8)
    if isfile(file)
        saved=deserialize(file)
        saved.signature==signature || error("Base acoustique périmée")
        return saved
    end
    shift=(2pi*200/acfg.sound_speed)^2
    note("Modes acoustiques $mode : $nmodes modes, $(size(a.H,1)) pressions")
    modes=PeriodicStructures.fixed_interface_modes(a.H0+shift*a.M0,a.M0;
        nev=nmodes,iterative_solver=:arnoldi,tol=1e-8,candidate_modes=nmodes+8,
        factor_options=(;max_bytes=1.5e9))
    V=real.(modes.vectors)
    size(V,2)==nmodes || error("Modes acoustiques manquants")
    # Rayleigh-Ritz enlève le décalage ; la cavité fermée garde λ=0.
    E=eigen(Symmetric(project_operator(a.H0,V)),Symmetric(project_operator(a.M0,V)))
    V=V*E.vectors;values=E.values
    minimum(values)>-1e-5 || error("Valeur propre acoustique négative")
    residual=norm(a.H0*view(V,:,size(V,2))-values[end]*(a.M0*view(V,:,size(V,2))))/max(norm(a.H0*view(V,:,size(V,2))),eps())
    residual<1e-5 || error("Résidu modal acoustique : $residual")
    Ha=project_operator(a.H,V);Ma=project_operator(a.M,V)
    Ra=hasproperty(a,:R) ? project_operator(a.R,V) : zeros(size(Ha))
    result=(;V,Ha,Ma,Ra,values,signature,residual,frequencies_Hz=sqrt.(max.(values,0))*acfg.sound_speed/(2pi),keep=a.keep)
    checkpoint(file,result)
    note("Modes acoustiques $mode : coupure=$(last(result.frequencies_Hz)) Hz ; résidu=$residual")
    return result
end

"""Paire couplée bien équilibrée, convention temporelle exp(iωt).
Ds*q + C*p = f ; (H-ω²M/c²)*p + ρ*ω²*Cᵀ*q = 0.
La variable t vérifie p=c*sqrt(ρ)*ω0*V*t. La cavité ajoute ainsi
une raideur de compression positive à basse fréquence.
"""
function coupled_pencil(r,Ha,Ma,C,acfg;Ra=nothing)
    return coupled_acoustic_pencil(r.Kr,r.Mr,r.fr,r.cir,r.cor,Ha,Ma,C;
        density=acfg.air_density,sound_speed=acfg.sound_speed,loss_factor=r.loss_factor,R=Ra)
end

function pencil_response(p;frequencies)
    progress=(j,n)->(j%50==0 && note("FRF du paquet : $j/$n"))
    return harmonic_response(p;frequencies,progress)
end

function solve_air_modal_initial(mode,cfg,acfg=air_case(basename(cfg.cache_dir));nmodes=320)
    BLAS.set_num_threads(cfg.blas_threads)
    dir=air_directory(acfg,mode)
    r=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
    coupling=deserialize(joinpath(dir,"coupling_gbms.jls"))
    require_fsi_numbering(coupling.signature.physical)
    coupling.signature.solid==r.signature || error("Couplage/GBMS incompatibles")
    air=deserialize(joinpath(dir,"pressure_modes_$(nmodes).jls"))
    C=coupling.C[:,air.keep]*air.V
    Ra=hasproperty(air,:Ra) ? air.Ra : zeros(size(air.Ha))
    data=pencil_response(coupled_pencil(r,air.Ha,air.Ma,C,acfg;Ra);frequencies=cfg.frequencies)
    write_transfer(joinpath(dir,"transfer.csv"),data.rows)
    checkpoint(joinpath(dir,"coupled_reduced.jls"),(;r,C,Ha=air.Ha,Ma=air.Ma,Ra,
        solid_signature=r.signature,air_signature=air.signature,coupling_signature=coupling.signature,nmodes,air_density=acfg.air_density,sound_speed=acfg.sound_speed))
    # Réduction acoustique à moitié de l'ordre, même solide, même maillage.
    k=nmodes÷2
    lower=pencil_response(coupled_pencil(r,air.Ha[1:k,1:k],air.Ma[1:k,1:k],C[:,1:k],acfg;Ra=Ra[1:k,1:k]);frequencies=cfg.frequencies)
    write_transfer(joinpath(dir,"transfer_pressure_$(k).csv"),lower.rows)
    delta=maximum(abs(data.rows[i][6]-lower.rows[i][6]) for i in eachindex(data.rows))
    open(joinpath(dir,"response_metadata.txt"),"w") do io
        println(io,"solid_nodes=$(r.nodes)\npressure_nodes=$(size(coupling.C,2))\npressure_modes=$nmodes\npressure_modal_cutoff_Hz=$(last(air.frequencies_Hz))")
        println(io,"solid_reduction=GBMS CB + L-CC\nsolid_internal_modes=$(r.internal_modes)\nboundary_modes_per_face=$(r.boundary_modes_per_face)")
        println(io,"air_density_kg_m3=$(acfg.air_density)\nsound_speed_m_s=$(acfg.sound_speed)\nloss_factor=$(r.loss_factor)")
        println(io,"reduced_scaled_residual=$(data.residual_max)")
        check=hasproperty(data,:method) ? "not_applicable" : string(data.lu_error_max)
        println(io,"QZ_vs_LU_max_error_dB=$check\npressure_$(k)_to_$(nmodes)_max_error_dB=$delta")
        mesh=deserialize(joinpath(dir,"mesh.jls"))
        conformal=hasproperty(mesh,:conformal) && mesh.conformal
        unique_nodes=conformal ? r.nodes+size(mesh.xyz,1)-length(mesh.fsi_global) : r.nodes+size(mesh.xyz,1)
        println(io,"conformal=$conformal\nunique_nodes=$unique_nodes\nouter_boundary=$(mode=="open" ? acfg.boundary_model : :rigid)")
        println(io,"response_solver=$(hasproperty(data,:method) ? data.method : :qz)\nphysical_coupling=$(coupling.signature.physical.mapping)")
        println(io,"full_system_convergence=not_established\nmesh_convergence=not_checked\nupdated=$(now())")
    end
    note("Transmission $mode : $(length(data.rows)) fréquences ; écart pression $k/$nmodes = $delta dB")
    return data
end


"""Résoudre les N déplacements/pressions physiques avec un préconditionnement
à deux niveaux. La GBMS et les modes d'air accélèrent GMRES sans supprimer
aucune équation de la référence. Les résultats sont sauvegardés par fréquence.
"""
function solve_full_coupled_reference(mode,cfg=solid_case("ansys125_conforme";gbms_nfixed=320),
        acfg=air_case(basename(cfg.cache_dir));frequencies=[1460.],basis_override=nothing,pencil_override=nothing,
        reference_name="reference_complete",rtol=1e-10,preconditioner_nfixed=160,preconditioner_npressure=(mode=="open" ? 256 : 160),corrected_model_file=nothing)
    BLAS.set_num_threads(cfg.blas_threads)
    dir=air_directory(acfg,mode);outdir=joinpath(dir,reference_name);mkpath(outdir)
    signature=full_coupled_signature(cfg,acfg,dir)
    file=joinpath(outdir,"reference.jls");done=Dict{Float64,NamedTuple}()
    if isfile(file)
        old=deserialize(file)
        old.signature==signature || error("Référence physique périmée : choisir un nouveau dossier")
        for item in old.points;done[item.row[1]]=item;end
    end
    pending=filter(f->!haskey(done,Float64(f)),unique(frequencies))
    isempty(pending) && return deserialize(file)
    note("Référence couplée $mode : chargement des opérateurs physiques")
    KU=deserialize(joinpath(cfg.cache_dir,"K.jls"));MU=deserialize(joinpath(cfg.cache_dir,"M.jls"))
    op=deserialize(joinpath(cfg.cache_dir,"operators.jls"))
    a=deserialize(joinpath(dir,"acoustic_operators.jls"))
    physical=deserialize(joinpath(dir,"coupling_physical.jls"))
    require_fsi_numbering(physical.signature)
    saved=deserialize(joinpath(dir,"coupled_reduced.jls"))
    saved.air_signature.operators==a.signature || error("Modèle réduit et air incompatibles")
    if isnothing(basis_override)
        sb=deserialize(joinpath(cfg.result_dir,"basis.jls"))
        cb=deserialize(joinpath(cfg.result_dir,sb.interior_file))
        lift=deserialize(joinpath(cfg.result_dir,"constraint_lift.jls"))
        air=deserialize(joinpath(dir,"pressure_modes_320.jls"))
        source=isnothing(corrected_model_file) ? saved : deserialize(corrected_model_file)
        if !isnothing(corrected_model_file)
            source.signature.physical==signature || error("Correction et modèle physique incompatibles")
        end
        nb=size(lift.L,2);ni=min(preconditioner_nfixed,size(cb.basis.vectors,2))
        na_pre=min(preconditioner_npressure,size(air.V,2))
        b=(;p=sb.partition,L=lift.L,GammaL=lift.GammaL,Phi=copy(cb.basis.vectors[:,1:ni]),
            Z=isnothing(corrected_model_file) ? zeros(length(sb.partition.free),0) : source.Zs,
            V=copy(air.V[:,1:na_pre]),Vp=isnothing(corrected_model_file) ? zeros(size(air.V,1),0) : source.Zp)
        keepS=vcat(collect(1:nb+ni),collect(saved.r.n+1:source.r.n))
        keepP=vcat(collect(1:na_pre),collect(size(saved.Ha,1)+1:size(source.Ha,1)))
        smallr=merge(source.r,(;n=length(keepS),Kr=source.r.Kr[keepS,keepS],Mr=source.r.Mr[keepS,keepS],
            fr=source.r.fr[keepS],cir=source.r.cir[keepS],cor=source.r.cor[keepS]))
        pre_pencil=coupled_pencil(smallr,source.Ha[keepP,keepP],source.Ma[keepP,keepP],
            source.C[keepS,keepP],acfg;Ra=source.Ra[keepP,keepP])
        source=nothing
        cb=nothing;air=nothing;sb=nothing;lift=nothing;GC.gc()
    else
        b=basis_override
    end
    comparison_pencil=coupled_pencil(saved.r,saved.Ha,saved.Ma,saved.C,acfg;Ra=saved.Ra)
    pencil=isnothing(pencil_override) ? pre_pencil : pencil_override
    c=acfg.sound_speed;w0=2pi*1000;alpha=c*sqrt(acfg.air_density)*w0
    ns=size(KU,1);na=size(a.H,1);n_nodes=op.nodes
    R=hasproperty(a,:R) ? a.R : spzeros(na,na)
    all(a.keep.==collect(1:na)) || error("La référence conforme attend toutes les pressions physiques")
    scale=vcat(1 ./sqrt.(abs.(diag(KU))+w0^2 .*abs.(diag(MU))),
        1 ./sqrt.(c^2 .*abs.(diag(a.H))+w0^2 .*abs.(diag(a.M))+w0*c.*abs.(diag(R))))
    s=(;K=Symmetric(KU,:U),M=Symmetric(MU,:U),H=a.H,Ma=a.M,R,B=physical.B,
        f=op.f,ci=op.ci,co=op.co,eta=cfg.loss_factor,c,w0,alpha,scale)
    saved=nothing;physical=nothing;a=nothing;op=nothing;GC.gc()
    perm=deserialize(joinpath(cfg.cache_dir,"permutation.jls"))
    note("Préconditionneur complet : bloc solide réel positif")
    fs=full_reference_factor(KU,MU,w0^2,ones(ns),perm;max_bytes=cfg.gbms_factor_budget)
    note("Préconditionneur complet : bloc acoustique réel positif")
    fa=PeriodicStructures.cms_cholesky(Symmetric(s.H+(2pi*200/c)^2*s.Ma);factor_options=(;max_bytes=1.5e9))
    factors=(;solid=fs,air=fa);GC.gc()
    for hz in pending
        result=coupled_reference_point(s,b,pencil,factors,Float64(hz);rtol,progress=note)
        w2=(2pi*hz)^2
        Ar=comparison_pencil.K-w2*comparison_pencil.M
        hasproperty(comparison_pencil,:D) && (Ar.+=im*sqrt(w2).*comparison_pencil.D)
        qr=Ar\comparison_pencil.f
        ai=-w2*sum(comparison_pencil.ci.*qr);ao=-w2*sum(comparison_pencil.co.*qr);tf=ao/ai
        initial_row=(Float64(hz),real(ai),imag(ai),real(ao),imag(ao),20log10(abs(tf)),rad2deg(angle(tf)))
        result=merge(result,(;preconditioner_row=result.coarse_row,coarse_row=initial_row))
        snapshot=@sprintf("solution_%09.3fHz.jls",hz)
        saved_dynamic=coupled_physical_action(s,vcat(result.u,result.t),w2)
        saved_solid_residual=norm(s.f-view(saved_dynamic,1:ns))/norm(s.f)
        saved_air_force=(w2*s.alpha/s.w0^2)*(transpose(s.B)*result.u)
        saved_air_residual=norm(view(saved_dynamic,ns+1:length(saved_dynamic)))/max(norm(saved_air_force),eps())
        max(saved_solid_residual,saved_air_residual)<1e-7 || error("Champs de référence sauvegardés incohérents")
        checkpoint(joinpath(outdir,snapshot),(;signature,frequency=Float64(hz),u=result.u,t=result.t,
            format=:full_coupled_fields_v2))
        point=Base.structdiff(result,(;u=nothing,t=nothing))
        done[Float64(hz)]=(;point...,snapshot)
        points=[done[f] for f in sort!(collect(keys(done)))]
        checkpoint(file,(;signature,points,nodes_solid=n_nodes,nfree_solid=ns,npressure=na,
            solver=:full_coupled_gmres_deflated))
        write_transfer(joinpath(outdir,"transfer.csv"),getproperty.(points,:row))
        open(joinpath(outdir,"validation.csv"),"w") do io
            println(io,"frequency_Hz,full_dB,initial_reduced_dB,full_minus_reduced_dB,solid_residual,pressure_residual,scaled_residual,GMRES_products,seconds")
            for p in points
                println(io,join((p.row[1],p.row[6],p.coarse_row[6],p.row[6]-p.coarse_row[6],p.rs,p.ra,p.scaled,p.numops,p.seconds),','))
            end
        end
        note("Écart complet/réduit $mode à $hz Hz : $(result.row[6]-result.coarse_row[6]) dB")
    end
    finalize(fs);finalize(fa)
    return deserialize(file)
end


# Compléments de réponse couplée. La GBMS de la bibliothèque reste la base.
# Aucun paramètre physique n'est ajusté à ANSYS ni à la figure de l'article.

"""Enrichir la GBMS et la base d'air avec les champs complets du même modèle.
Les compléments sont M-orthogonalisés en deux passes. K, M, B, H et R sont
ensuite projetés sans modifier la géométrie, les pertes ou les conditions.
Les anciennes FRF restent conservées dans leur dossier d'origine.
"""
function build_corrected_air_model(mode,cfg=solid_case("ansys125_conforme";gbms_nfixed=320),
        acfg=air_case(basename(cfg.cache_dir));training_frequencies,drop_tol=1e-9)
    BLAS.set_num_threads(cfg.blas_threads)
    dir=air_directory(acfg,mode);outdir=joinpath(dir,"corrige");mkpath(outdir)
    signature=(;physical=full_coupled_signature(cfg,acfg,dir),
        training=sort!(unique(Float64.(collect(training_frequencies)))),drop_tol,
        method=:gbms_coupled_response_enrichment_v2)
    file=joinpath(outdir,"model.jls")
    if isfile(file)
        old=deserialize(file)
        old.signature==signature && return old
        old=nothing;GC.gc()
    end
    sb=deserialize(joinpath(cfg.result_dir,"basis.jls"))
    cb=deserialize(joinpath(cfg.result_dir,sb.interior_file))
    lift=deserialize(joinpath(cfg.result_dir,"constraint_lift.jls"))
    pressure=deserialize(joinpath(dir,"pressure_modes_320.jls"))
    b=(;p=sb.partition,L=lift.L,GammaL=lift.GammaL,Phi=cb.basis.vectors,
        Z=zeros(length(sb.partition.free),0),V=pressure.V)
    base=deserialize(joinpath(dir,"coupled_reduced.jls"));r=base.r
    a=deserialize(joinpath(dir,"acoustic_operators.jls"))
    eltype(a.M)<:Real || error("Cette correction attend l'air conforme réel avec rayonnement Robin")
    KU=deserialize(joinpath(cfg.cache_dir,"K.jls"));MU=deserialize(joinpath(cfg.cache_dir,"M.jls"))
    K=Symmetric(KU,:U);M=Symmetric(MU,:U)
    physical=deserialize(joinpath(dir,"coupling_physical.jls"))
    require_fsi_numbering(physical.signature);B=physical.B
    ops=deserialize(joinpath(cfg.cache_dir,"operators.jls"))
    refs=deserialize(joinpath(dir,"reference_complete","reference.jls"))
    refs.signature==signature.physical || error("Les références ne correspondent pas au modèle physique")
    fs=cholesky(Symmetric(r.Mr));fp=cholesky(Symmetric(real.(pressure.Ma)))
    Zs=zeros(size(K,1),0);Zp=zeros(size(a.H,1),0)
    for hz in signature.training
        point=only(filter(p->p.row[1]==hz,refs.points))
        snap=deserialize(joinpath(dir,"reference_complete",point.snapshot))
        snap.signature==signature.physical || error("Champ complet incompatible")
        hasproperty(snap,:format) && snap.format==:full_coupled_fields_v2 || error("Vérifier les champs physiques avant enrichissement")
        for part in (real,imag)
            Zs=append_solid_response(Zs,part.(snap.u),b,M,fs;drop_tol)
            Zp=append_pressure_response(Zp,part.(snap.t),b.V,a.M0,fp;drop_tol)
        end
        note("Compléments $mode après $hz Hz : $(size(Zs,2)) solides et $(size(Zp,2)) acoustiques")
    end
    Kr=append_solid_projection(K,b,Zs,r.Kr);Mr=append_solid_projection(M,b,Zs,r.Mr)
    rnew=merge(r,(;Kr,Mr,n=size(Kr,1),fr=vcat(r.fr,transpose(Zs)*ops.f),
        cir=vcat(r.cir,transpose(Zs)*ops.ci),cor=vcat(r.cor,transpose(Zs)*ops.co),
        method=:gbms_cb_lcc_coupled_response_enriched,coupled_solid_corrections=size(Zs,2),
        signature=merge(r.signature,(;coupled_correction=signature))))
    C=corrected_coupling(B,b,Zs,Zp,base.C)
    Ha=append_air_projection(a.H,b.V,Zp,base.Ha)
    Ma=append_air_projection(a.M,b.V,Zp,base.Ma)
    Ra=append_air_projection(a.R,b.V,Zp,base.Ra)
    all(isfinite,Kr) && isposdef(Symmetric(Mr)) && isposdef(Symmetric(Ma)) || error("Projection enrichie invalide")
    result=(;r=rnew,C,Ha,Ma,Ra,Zs,Zp,signature,
        solid_signature=r.signature,air_signature=pressure.signature,
        solid_base_dofs=r.n,pressure_base_modes=size(b.V,2),
        pressure_modes=size(Ha,1),solid_corrections=size(Zs,2),pressure_corrections=size(Zp,2),
        sound_speed=acfg.sound_speed,air_density=acfg.air_density)
    checkpoint(file,result)
    note("Modèle corrigé $mode : $(rnew.n) solides et $(size(Ha,1)) pressions réduites")
    return result
end

function corrected_air_scan(model,acfg,frequencies)
    p=coupled_pencil(model.r,model.Ha,model.Ma,model.C,acfg;Ra=model.Ra)
    return pencil_response(p;frequencies)
end

"""Contrôles distincts sur les fréquences d'enrichissement et les références
indépendantes. Le statut validé exige les deux, pas seulement un petit résidu
du modèle réduit ou le passage exact sur les champs utilisés pour l'enrichir.
"""
function corrected_air_response_cache(outdir,model,acfg,frequencies)
    file=joinpath(outdir,"response.jls");rows=Dict{Float64,NTuple{7,Float64}}()
    residual_max=0.;lu_error_max=0.;method=:unknown
    if isfile(file)
        saved=deserialize(file)
        if saved.signature==model.signature
            for row in saved.rows;rows[row[1]]=row;end
            residual_max=saved.residual_max;lu_error_max=saved.lu_error_max;method=saved.method
        end
    end
    pending=filter(f->!haskey(rows,f),Float64.(collect(frequencies)))
    if !isempty(pending)
        result=corrected_air_scan(model,acfg,pending)
        for row in result.rows;rows[row[1]]=row;end
        residual_max=max(residual_max,result.residual_max)
        lu_error_max=max(lu_error_max,result.lu_error_max)
        method=hasproperty(result,:method) ? result.method : :qz
        all_rows=[rows[f] for f in sort!(collect(keys(rows)))]
        checkpoint(file,(;signature=model.signature,rows=all_rows,residual_max,lu_error_max,method))
    else
        note("FRF corrigée compatible reprise : aucun balayage relancé")
    end
    return (;rows=[rows[Float64(f)] for f in frequencies],residual_max,lu_error_max,method)
end

function solve_corrected_air(mode,cfg=solid_case("ansys125_conforme";gbms_nfixed=320),
        acfg=air_case(basename(cfg.cache_dir));frequencies=cfg.frequencies,tolerance_db=.1,required_validation_frequencies=Float64[],tolerance_phase_deg=1.,tolerance_relative=.02)
    BLAS.set_num_threads(cfg.blas_threads)
    dir=air_directory(acfg,mode);outdir=joinpath(dir,"corrige")
    model=deserialize(joinpath(outdir,"model.jls"))
    model.signature.physical==full_coupled_signature(cfg,acfg,dir) || error("Correction périmée")
    refs=deserialize(joinpath(dir,"reference_complete","reference.jls"))
    refs.signature==model.signature.physical || error("Références périmées")
    rf=[p.row[1] for p in refs.points]
    all_frequencies=sort!(unique(vcat(Float64.(collect(frequencies)),rf)))
    saved_response=corrected_air_response_cache(outdir,model,acfg,all_frequencies)
    by_frequency=Dict(row[1]=>row for row in saved_response.rows)
    data=merge(saved_response,(;rows=[by_frequency[Float64(f)] for f in frequencies]))
    write_transfer(joinpath(outdir,"transfer.csv"),data.rows)
    checked=(;rows=[by_frequency[f] for f in rf])
    errors=[checked.rows[i][6]-refs.points[i].row[6] for i in eachindex(rf)]
    transfer(row)=complex(row[4],row[5])/complex(row[2],row[3])
    ratios=[transfer(checked.rows[i])/transfer(refs.points[i].row) for i in eachindex(rf)]
    relative_errors=abs.(ratios.-1);phase_errors=abs.(rad2deg.(angle.(ratios)))
    holdout=findall(f->!(f in model.signature.training),rf)
    training=findall(f->f in model.signature.training,rf)
    train_error=isempty(training) ? Inf : maximum(abs,errors[training])
    validation_error=isempty(holdout) ? Inf : maximum(abs,errors[holdout])
    required=Float64.(collect(required_validation_frequencies))
    coverage=all(f->f in rf && !(f in model.signature.training),required)
    independent_relative=isempty(holdout) ? Inf : maximum(relative_errors[holdout])
    independent_phase=isempty(holdout) ? Inf : maximum(phase_errors[holdout])
    passed=!isempty(holdout) && coverage && maximum(abs,errors)<=tolerance_db &&
        maximum(relative_errors)<=tolerance_relative && maximum(phase_errors)<=tolerance_phase_deg
    open(joinpath(outdir,"validation.csv"),"w") do io
        println(io,"frequency_Hz,role,full_dB,corrected_dB,error_dB,relative_TF_error,phase_error_deg")
        for i in eachindex(rf)
            role=rf[i] in model.signature.training ? "enrichment" : "independent"
            println(io,join((rf[i],role,refs.points[i].row[6],checked.rows[i][6],errors[i],relative_errors[i],phase_errors[i]),','))
        end
    end
    mesh=deserialize(joinpath(dir,"mesh.jls"))
    info=(;signature=model.signature,passed,tolerance_db,training_points=length(training),
        independent_points=length(holdout),train_error,validation_error,independent_relative,independent_phase,tolerance_relative,tolerance_phase_deg,coverage,required,frequencies=Float64.(collect(frequencies)))
    checkpoint(joinpath(outdir,"validation.jls"),info)
    open(joinpath(outdir,"response_metadata.txt"),"w") do io
        println(io,"method=GBMS CB + L-CC + coupled response corrections")
        println(io,"solid_nodes=$(model.r.nodes)\npressure_nodes=$(size(mesh.xyz,1))\nunique_nodes=$(model.r.nodes+size(mesh.xyz,1)-length(mesh.fsi_global))")
        println(io,"base_solid_dofs=$(model.solid_base_dofs)\nbase_pressure_modes=$(model.pressure_base_modes)\nsolid_corrections=$(model.solid_corrections)\npressure_corrections=$(model.pressure_corrections)")
        println(io,"training_points=$(length(training))\nindependent_reference_points=$(length(holdout))\ntraining_max_error_dB=$train_error\nindependent_max_error_dB=$validation_error\ntolerance_dB=$tolerance_db")
        println(io,"independent_relative_TF_error=$independent_relative\nindependent_phase_error_deg=$independent_phase\nrelative_tolerance=$tolerance_relative\nphase_tolerance_deg=$tolerance_phase_deg")
        println(io,"full_coupled_reference_residual_max=$(maximum(max(p.rs,p.ra,p.scaled) for p in refs.points))")
        println(io,"reduction_validation=$(passed ? "passed_at_checked_frequencies" : "not_passed")\nmesh_convergence=not_checked\nouter_boundary=$(mode=="open" ? acfg.boundary_model : :rigid)")
        println(io,"air_density_kg_m3=$(acfg.air_density)\nsound_speed_m_s=$(acfg.sound_speed)\nloss_factor=$(cfg.loss_factor)\nupdated=$(now())")
    end
    note("Correction $mode : erreur aux références indépendantes=$validation_error dB ; enrichissement=$train_error dB ; validé=$passed")
    return (;data...,info)
end


"""FRF destinée à l'étude : exige la validation indépendante de la réduction.
L'ancien calcul modal reste accessible explicitement avec validation=:initial.
La fiabilisation se lance avec solve_air_verified() depuis etude.jl.
"""
function solve_air_gbms(mode,cfg,acfg=air_case(basename(cfg.cache_dir));nmodes=320,validation=:require)
    validation==:initial && return solve_air_modal_initial(mode,cfg,acfg;nmodes)
    validation==:require || throw(ArgumentError("Politique de validation inconnue"))
    nmodes==320 || throw(ArgumentError("Choisir explicitement le modèle initial pour un autre ordre modal"))
    dir=verified_air_directory(cfg,acfg,mode)
    file=joinpath(dir,"validation.jls")
    isfile(file) || error("Fiabiliser ce cas avec etude.jl fiabilisation_air avant une étude")
    status=deserialize(file);model=deserialize(joinpath(dir,"model.jls"))
    status.passed && status.signature==model.signature || error("Contrôles indépendants non satisfaits")
    model.signature.physical==full_coupled_signature(cfg,acfg,air_directory(acfg,mode)) || error("Modèle corrigé périmé")
    band=vcat(status.required,status.signature.training)
    minimum(cfg.frequencies)>=minimum(band) && maximum(cfg.frequencies)<=maximum(band) ||
        error("Étendre le plan de validation avant de sortir de la bande contrôlée")
    return solve_corrected_air(mode,cfg,acfg;frequencies=cfg.frequencies,
        tolerance_db=status.tolerance_db,required_validation_frequencies=status.required,
        tolerance_relative=status.tolerance_relative,tolerance_phase_deg=status.tolerance_phase_deg)
end

"""Bilan de puissance des champs physiques complets, convention exp(iωt).
L'effort injecte -ω/2 Im(fᴴu), le solide dissipe ηω/2 uᴴKu, et Robin
évacue cω0²/2 tᴴRt avec p=c√ρ ω0 t. Aucun amortissement n'est ajouté.
"""
function verify_coupled_power(mode,cfg=solid_case("ansys125_conforme";gbms_nfixed=320),
        acfg=air_case(basename(cfg.cache_dir)))
    BLAS.set_num_threads(cfg.blas_threads)
    dir=air_directory(acfg,mode);refdir=joinpath(dir,"reference_complete")
    refs=deserialize(joinpath(refdir,"reference.jls"))
    refs.signature==full_coupled_signature(cfg,acfg,dir) || error("Champs physiques périmés")
    K=Symmetric(deserialize(joinpath(cfg.cache_dir,"K.jls")),:U)
    ops=deserialize(joinpath(cfg.cache_dir,"operators.jls"))
    R=deserialize(joinpath(dir,"acoustic_operators.jls")).R
    w0=2pi*1000;rows=NamedTuple[]
    for point in refs.points
        field=deserialize(joinpath(refdir,point.snapshot))
        field.format==:full_coupled_fields_v2 || error("Champs complets non vérifiés")
        w=2pi*point.row[1];u=field.u;t=field.t
        input=-w/2*imag(dot(ops.f,u))
        solid=cfg.loss_factor*w/2*real(dot(u,K*u))
        radiation=acfg.sound_speed*w0^2/2*real(dot(t,R*t))
        scale=max(w/2*norm(ops.f)*norm(u),abs(solid)+abs(radiation),1e-30)
        imbalance=input-solid-radiation
        backward=abs(imbalance)/scale
        relative=abs(imbalance)/max(abs(input),abs(solid)+abs(radiation),1e-30)
        backward<1e-7 && min(input,solid,radiation)>-1e-7*scale ||
            error("Bilan de puissance non satisfait à $(point.row[1]) Hz")
        push!(rows,(;frequency_Hz=point.row[1],input_W=input,solid_loss_W=solid,
            radiation_W=radiation,power_imbalance_W=imbalance,relative_to_dissipation=relative,
            relative_to_force_displacement_bound=backward))
    end
    file=joinpath(dir,"corrige","bilan_puissance.csv")
    open(file,"w") do io
        println(io,join(string.(keys(first(rows))),','))
        for row in rows;println(io,join(values(row),','));end
    end
    note("PASS puissance $mode : $(length(rows)) champs ; erreur normalisée max=$(maximum(r.relative_to_force_displacement_bound for r in rows))")
    return rows
end


