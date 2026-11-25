# Paramètres, chemins et petits outils communs à toute l’étude.
using LinearAlgebra, SparseArrays, Serialization, Printf, Dates


"""Emplacements de l'étude : code, STEP et résultats dans le dossier V2."""
function study_paths(; study_dir=@__DIR__)
    return (; study_dir, storage_root=study_dir,
        project=dirname(dirname(dirname(dirname(study_dir)))),
        step_file=joinpath(study_dir,"donnees","b3d.step"),
        quarter_step_file=joinpath(study_dir,"donnees","b3d_quart.step"),
        meshes=joinpath(study_dir,"maillages"),
        assemblies=joinpath(study_dir,"assemblages"),
        results=joinpath(study_dir,"resultats"),
        air=joinpath(study_dir,"air"),
        comparisons=joinpath(study_dir,"comparaisons"),
        ansys_exports=joinpath(study_dir,"exports_ansys"),
        logs=joinpath(study_dir,"journaux"))
end

"""
    solid_config(; mesh_file, cache_dir, result_dir, loss_factor=0.1, frequencies=20:5:2000, ...)

Paramètres explicites d'un cas solide. Aucun accès à ENV ni création de fichier.
Changer `result_dir` pour comparer plusieurs cas sans écraser leurs sorties.
Changer aussi `cache_dir` si le maillage, E, ν, ρ ou les contraintes changent.
"""
function solid_config(;
    study_dir=@__DIR__,
    mesh_file=joinpath(study_paths().meshes,"prismes_z","quarter_prism15.msh"),
    cache_dir=joinpath(study_paths().assemblies,"prismes_z"),
    result_dir=joinpath(study_paths().results,"prismes_z","gbms"),
    E=1.49e9, nu=0.42, density=1210.0, loss_factor=0.1,
    frequencies=20.0:5.0:2000.0, min_nodes=0, max_nodes=128000, max_elements=128000,
    reference_file=joinpath(study_dir,"donnees","reference_directe_prismes_z.csv"),
    gbms_nfixed=80, gbms_fmax=maximum(frequencies), gbms_nbar=1.5,
    gbms_mac_threshold=1.0, gbms_initial_modes=64, gbms_max_modes=256,
    gbms_eigensolver=:arnoldi, eig_tol=1e-9, gbms_factor_budget=3.0e9, assembly_chunk=1500, blas_threads=2, save_basis=true,
    plate_boundary="Ux=Uz=0 on both external plate faces; Uy free")
    all(isfinite,(E,nu,density,loss_factor,gbms_fmax,gbms_nbar,eig_tol)) ||
        throw(ArgumentError("Paramètre non fini"))
    E>0 && -1<nu<0.5 && density>0 && loss_factor>=0 || throw(ArgumentError("Matériau invalide"))
    !isempty(frequencies) && all(x->isfinite(x)&&x>0,frequencies) || throw(ArgumentError("Fréquences invalides"))
    gbms_eigensolver in (:arnoldi,:krylovkit) || throw(ArgumentError("Solveur propre GBMS inconnu"))
    gbms_nfixed>=0 && gbms_fmax>=maximum(frequencies) && gbms_nbar>0 || throw(ArgumentError("Ordres/coupure GBMS invalides"))
    0<=gbms_mac_threshold<=1 && 0<gbms_initial_modes<=gbms_max_modes && eig_tol>0 && gbms_factor_budget>0 || throw(ArgumentError("Paramètres L-CC invalides"))
    0<=min_nodes<=max_nodes && max_elements>0 && assembly_chunk>0 && blas_threads>0 || throw(ArgumentError("Tailles invalides"))
    plate_boundary=="Ux=Uz=0 on both external plate faces; Uy free" || throw(ArgumentError("Faces guidées attendues"))
    return (;mesh_file=String(mesh_file),cache_dir=String(cache_dir),result_dir=String(result_dir),
        E=Float64(E),nu=Float64(nu),density=Float64(density),loss_factor=Float64(loss_factor),
        reference_file,frequencies,min_nodes,max_nodes,max_elements,gbms_nfixed,gbms_fmax,gbms_nbar,
        gbms_mac_threshold,gbms_initial_modes,gbms_max_modes,gbms_eigensolver,eig_tol,gbms_factor_budget,assembly_chunk,blas_threads,save_basis,plate_boundary)
end



"""Paramètres du couplage acoustique ; indépendants de la session et de ENV."""
function air_config(;
    solid_mesh=joinpath(study_paths().meshes,"prismes_z","quarter_prism15.msh"),
    solid_result=joinpath(study_paths().results,"prismes_z","gbms"),
    cache_root=joinpath(study_paths().air,"prismes_z"),result_root=cache_root,solid_nodes=0,
    step_path=study_paths().step_file,input_is_quarter=false,
    element_order=2,mesh_scale=1.0,near_size=0.004,far_size=0.016,
    sound_speed=343.0,air_density=1.2043,fmax=2000.0,min_size=0.0012*mesh_scale,
    max_size=nothing,curvature_points=0,algorithm3d=1,extend_boundary=1,
    assembly_chunk=1024,integration_degree=7,boundary_model=:pml)
    element_order in (1,2) && min(mesh_scale,near_size,far_size,sound_speed,air_density,fmax,min_size)>0 || throw(ArgumentError("Maillage acoustique invalide"))
    isnothing(max_size) || 0<max_size<=sound_speed/(6*fmax) || throw(ArgumentError("Taille acoustique supérieure à c/(6*fmax)"))
    boundary_model in (:pml,:radiation) || throw(ArgumentError("Frontière acoustique inconnue"))
    return (;solid_mesh,solid_result,cache_root,result_root,solid_nodes,step_path,input_is_quarter,element_order,boundary_model,
        mesh_scale,near_size,far_size,sound_speed,air_density,fmax,min_size,max_size,curvature_points,algorithm3d,extend_boundary,assembly_chunk,integration_degree)
end




"""Réglages enregistrés du maillage conforme, quel que soit le nom du cas.
Les calculs raffinés reprennent ainsi leur budget et leur rayonnement, sans
hériter par erreur des valeurs historiques de prismes_z.
"""
function conformal_case_settings(case_name;paths=study_paths())
    file=joinpath(paths.ansys_exports,case_name,"conforme_ready.jls")
    isfile(file) || return nothing
    saved=deserialize(file)
    hasproperty(saved,:settings) || error("Certificat de maillage conforme incomplet : $file")
    settings=saved.settings
    all(k->hasproperty(settings,k),(:h_xy,:n_core,:n_plate,:near_size,:far_size,:max_nodes,:max_elements)) ||
        error("Paramètres de maillage conforme incomplets : $file")
    return settings
end

"""Un nom de cas correspond à trois dossiers locaux distincts dans V2."""
function solid_case(case_name::String="prismes_z"; paths=study_paths(), kwargs...)
    occursin(r"^[A-Za-z0-9_-]+$",case_name) || throw(ArgumentError("Nom de cas invalide"))
    level=solid_mesh_level(case_name;paths)
    defaults=(;mesh_file=joinpath(paths.meshes,case_name,"quarter_prism15.msh"),
        cache_dir=joinpath(paths.assemblies,case_name),result_dir=joinpath(paths.results,case_name,"gbms"),
        max_nodes=level.max_nodes,max_elements=level.max_elements)
    return solid_config(;merge(defaults,(;kwargs...))...)
end

# La méthode String remplace aussi l'ancienne méthode solid_case(::String)
# restée dans Main ; une méthode générique seule ne la remplacerait pas.
solid_case(case_name::AbstractString; kwargs...) = solid_case(String(case_name); kwargs...)

function air_case(case_name="prismes_z";paths=study_paths(),kwargs...)
    alias=case_name in ("prismes_z_tres_fin_air90","prismes_z_tres_fin_air80")
    solid=solid_case(alias ? "prismes_z_tres_fin" : case_name;paths)
    scale=case_name=="prismes_z_tres_fin_air90" ? 0.9 : case_name=="prismes_z_tres_fin_air80" ? 0.8 : 1.0
    defaults=(;solid_mesh=solid.mesh_file,solid_result=solid.result_dir,
        cache_root=joinpath(paths.air,case_name),mesh_scale=scale,
        step_path=paths.step_file,input_is_quarter=false)
    case_name=="ansys125_quart" &&
        (defaults=(;defaults...,step_path=paths.quarter_step_file,input_is_quarter=true))
    # Taille CIBLE acoustique c/(6*fmax), sans subdivision des arêtes réelles.
    # Le champ de proximité respecte les détails du labyrinthe.
    case_name in ("ansys125","ansys125_quart") && (defaults=(;defaults...,near_size=0.008,far_size=343/(6*2000),
        max_size=343/(6*2000),min_size=0.0012,curvature_points=0,algorithm3d=10,extend_boundary=0))
    case_name=="ansys125_conforme" && (defaults=(;defaults...,near_size=.008,far_size=343/12000,
        max_size=343/12000,min_size=.0012,curvature_points=12,algorithm3d=1,extend_boundary=0,boundary_model=:radiation))
    conformal=conformal_case_settings(case_name;paths)
    if !isnothing(conformal)
        defaults=(;defaults...,near_size=conformal.near_size,far_size=conformal.far_size,
            max_size=conformal.far_size,min_size=.0012,curvature_points=12,algorithm3d=1,
            extend_boundary=0,boundary_model=:radiation,element_order=2)
    end
    return air_config(;merge(defaults,(;kwargs...))...)
end

"""Raffinement conjoint XY et Z ; les cas fins sont destinés à Julia."""
function solid_convergence_levels()
    return (
        (;case_name="prismes_z",h_xy=0.0015,n_core=4,n_plate=2,max_nodes=128000,max_elements=128000),
        (;case_name="prismes_z_fin",h_xy=0.00125,n_core=6,n_plate=3,max_nodes=350000,max_elements=128000),
        (;case_name="prismes_z_tres_fin",h_xy=0.0010,n_core=8,n_plate=4,max_nodes=600000,max_elements=200000),
    )
end

function solid_mesh_level(case_name;paths=study_paths())
    conformal=conformal_case_settings(case_name;paths)
    if !isnothing(conformal)
        return (;case_name,h_xy=conformal.h_xy,n_core=conformal.n_core,n_plate=conformal.n_plate,
            max_nodes=conformal.max_nodes,max_elements=conformal.max_elements)
    end
    case_name=="ansys125_conforme" && return (;case_name,h_xy=.0031,n_core=4,n_plate=2,
        max_nodes=125000,max_elements=125000)
    case_name in ("ansys125","ansys125_quart") && return (;case_name,h_xy=0.0026,n_core=4,n_plate=2,
        max_nodes=125000,max_elements=125000)
    levels=solid_convergence_levels()
    index=findfirst(level->level.case_name==case_name,levels)
    return isnothing(index) ? first(levels) : levels[index]
end

"""Réglages du balayage quadratique ; les deux plafonds sont indépendants."""
function mesh_parameters(;case_name="prismes_z",h_xy=solid_mesh_level(case_name).h_xy,
        n_core=solid_mesh_level(case_name).n_core,n_plate=solid_mesh_level(case_name).n_plate,
        max_nodes=solid_mesh_level(case_name).max_nodes,max_elements=solid_mesh_level(case_name).max_elements)
    occursin(r"^[A-Za-z0-9_-]+$",case_name) || throw(ArgumentError("Nom de cas invalide"))
    h_xy>0 && n_core>0 && n_plate>0 || throw(ArgumentError("Tailles/couches positives requises"))
    paths=study_paths()
    input_is_quarter=case_name=="ansys125_quart"
    return (;step_path=input_is_quarter ? paths.quarter_step_file : paths.step_file,input_is_quarter,
        outdir=joinpath(study_paths().meshes,case_name),h_xy,n_core,n_plate,max_nodes,max_elements)
end

# Petits utilitaires partagés ; les algorithmes GBMS viennent de PeriodicStructures.
note(s) = (println("[$(Dates.format(now(),"HH:MM:SS"))] $s"); flush(stdout))
function checkpoint(path, x)
    mkpath(dirname(path))
    serialize(path * ".tmp", x)
    mv(path * ".tmp", path; force = true)
end

"""
    with_gmsh(f, api)

Posséder une session Gmsh pendant `f()`, puis la finaliser même si f échoue.
L'unique try/finally reste hors des noyaux numériques. Une session déjà
ouverte est refusée pour ne pas fermer celle d'un utilisateur du REPL.
"""
function with_gmsh(f::F, api) where {F}
    api.isInitialized() == 0 || throw(ArgumentError("A Gmsh session is already active"))
    api.initialize()
    try
        return f()
    finally
        api.finalize()
    end
end

"""Volume signé d'un tétraèdre, sans matrice temporaire ni appel à det."""
@inline function tetrahedron_volume(x, a, b, c, d)
    ax = x[b, 1] - x[a, 1]
    ay = x[b, 2] - x[a, 2]
    az = x[b, 3] - x[a, 3]
    bx = x[c, 1] - x[a, 1]
    by = x[c, 2] - x[a, 2]
    bz = x[c, 3] - x[a, 3]
    cx = x[d, 1] - x[a, 1]
    cy = x[d, 2] - x[a, 2]
    cz = x[d, 3] - x[a, 3]
    (ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)) / 6
end




# Tables Gmsh explicites : le Tet10 acoustique conserve l'ordre Gmsh,
# différent de l'ordre barycentrique historique du Tet10 natif de HomoLib.
using StaticArrays

function acoustic_tet_edges(api)
    api.isInitialized()==0 && return with_gmsh(()->acoustic_tet_edges(api),api)
    _,_,_,_,raw,_=api.model.mesh.getElementProperties(11)
    xyz=reshape(raw,3,10)
    return [only([(a,b) for a in 1:3 for b in a+1:4
        if norm((xyz[:,a]+xyz[:,b])/2-xyz[:,j])<1e-12]) for j in 5:10]
end

air_directory(cfg,mode;results=false) = joinpath(results ? cfg.result_root : cfg.cache_root,
    "air_"*mode*(cfg.element_order==2 ? "_q2" : ""))


"""Points du banc de fiabilisation à maillage fixé (20-2000 Hz).
Les références de validation ne servent pas à construire les compléments.
Pour une autre bande ou d'autres résonances, fournir un plan explicite.
"""
function coupled_validation_plan(mode)
    mode in ("open","closed") || throw(ArgumentError("Cas acoustique inconnu"))
    # Plan issu du raccord FSI corrigé : mêmes contrôles entre les maillages.
    training=mode=="open" ? [975.0,1125.0,1190.0,1280.0,1540.0,1650.0,1790.0,1920.0,1950.0,2000.0] : [915.0,1070.0,1230.0,1430.0,1545.0,1595.0,1665.0,1795.0,1830.0,1940.0,1985.0,2000.0]
    validation=mode=="open" ? [20.0,140.0,400.0,700.0,1000.0,1124.0,1126.0,1175.0,1180.0,1189.0,1191.0,1250.0,1279.0,1281.0,1320.0,1500.0,1649.0,1651.0,1750.0,1789.0,1791.0,1865.0,1919.0,1921.0,1940.0,1945.0,1949.0,1951.0,1999.0] :
        [20.0,140.0,400.0,700.0,914.0,916.0,1000.0,1069.0,1071.0,1125.0,1180.0,1229.0,1231.0,1250.0,1429.0,1431.0,1500.0,1544.0,1546.0,1594.0,1596.0,1635.0,1664.0,1666.0,1680.0,1750.0,1794.0,1796.0,1829.0,1831.0,1939.0,1941.0,1970.0,1984.0,1986.0,1999.0]
    return (;training,validation,tolerance_db=.1)
end


function saved_coupled_validation_plan(mode,acfg=air_case("ansys125_conforme"))
    file=joinpath(air_directory(acfg,mode),"corrige","plan.jls")
    return isfile(file) ? deserialize(file) : coupled_validation_plan(mode)
end


function full_coupled_signature(cfg,acfg,dir)
    return (;mesh=mtime(cfg.mesh_file),K=mtime(joinpath(cfg.cache_dir,"K.jls")),
        M=mtime(joinpath(cfg.cache_dir,"M.jls")),solid_operators=mtime(joinpath(cfg.cache_dir,"operators.jls")),
        air_operators=mtime(joinpath(dir,"acoustic_operators.jls")),
        coupling=mtime(joinpath(dir,"coupling_physical.jls")),
        loss_factor=cfg.loss_factor,sound_speed=acfg.sound_speed,air_density=acfg.air_density,
        physical_kernel=:coupled_pressure_displacement_numbered_fsi_v2)
end

"""Répertoire des réponses corrigées, seulement si leur validation est actuelle."""
function verified_air_directory(cfg,acfg,mode;required=true)
    dir=joinpath(air_directory(acfg,mode),"corrige")
    if isfile(joinpath(dir,"validation.jls")) && isfile(joinpath(dir,"model.jls"))
        status=deserialize(joinpath(dir,"validation.jls"))
        plan=saved_coupled_validation_plan(mode,acfg)
        # Ajouter des contrôles rend immédiatement l'ancien certificat périmé,
        # même si les matrices physiques et les compléments sont inchangés.
        current_plan=Set(status.signature.training)==Set(plan.training) &&
            all(f->f in status.required,plan.validation) && status.tolerance_db<=plan.tolerance_db
        if status.passed && current_plan && current_structural_energy_check(cfg) && status.signature.physical==full_coupled_signature(cfg,acfg,air_directory(acfg,mode))
            model=deserialize(joinpath(dir,"model.jls"))
            expected_boundary=mode=="open" ? acfg.boundary_model : :rigid
            actual_boundary=model.air_signature.operators.boundary_model
            status.signature==model.signature && actual_boundary==expected_boundary && return dir
        end
    end
    required && error("Réponse couplée non validée ou périmée : $mode")
    return nothing
end


solid_physics_signature(cfg)=(;mesh=mtime(cfg.mesh_file),K=mtime(joinpath(cfg.cache_dir,"K.jls")),
    M=mtime(joinpath(cfg.cache_dir,"M.jls")),E=cfg.E,nu=cfg.nu,density=cfg.density)

function current_structural_energy_check(cfg)
    file=joinpath(cfg.cache_dir,"verification_energie.jls")
    return isfile(file) && deserialize(file).signature==solid_physics_signature(cfg)
end



"""Coordonnées réellement écrites dans le MSH, dans l’ordre utilisé par K et M.
Le cache géométrique conforme possède sa propre numérotation.
"""
function msh22_mesh_nodes(path)
    open(path,"r") do io
        readline(io)=="\$MeshFormat" || error("Format MSH absent")
        split(readline(io))[1:2]==["2.2","0"] || error("MSH 2.2 ASCII attendu")
        while !eof(io)
            readline(io)=="\$Nodes" || continue
            n=parse(Int,readline(io));tags=Vector{Int}(undef,n);xyz=Matrix{Float64}(undef,n,3)
            for i in 1:n
                fields=split(readline(io));tags[i]=parse(Int,fields[1])
                for j in 1:3;xyz[i,j]=parse(Float64,fields[j+1]);end
            end
            length(unique(tags))==n || error("Tags nodaux dupliqués")
            return xyz[sortperm(tags),:]
        end
        error("Nœuds absents du MSH")
    end
end

"""Refuser le couplage conforme construit avant le raccord des numérotations."""
function require_fsi_numbering(signature)
    if hasproperty(signature,:mapping) && signature.mapping==:shared_q2_nodes_v1
        error("Ancien couplage FSI : numérotation du cache différente du MSH. Reconstruire l’interface et ses résultats avec repair_fsi_numbering() depuis etude.jl.")
    end
    return signature
end
