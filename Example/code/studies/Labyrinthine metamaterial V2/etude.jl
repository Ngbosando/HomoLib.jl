# Lanceur du quart : assemblage HomoLib, réduction et solveurs PeriodicStructures.
# Les fichiers V2 définissent les paramètres, la géométrie et les étapes de l’étude.
include(joinpath(@__DIR__,"parametres.jl"))

function load_stage(stage)
    stage in ("fiabilisation_air","reparer_fsi") && return nothing
    stage in ("interface_air","calcul_air") && Base.include(@__MODULE__,joinpath(@__DIR__,"maillage.jl"))
    stage=="calcul_air" && Base.include(@__MODULE__,joinpath(@__DIR__,"assemblage.jl"))
    file=stage in ("maillage","maillage_conforme","maillage_air","export","export_air") ? "maillage.jl" :
        stage in ("assemblage","assemblage_air","interface_air","verification_solide") ? "assemblage.jl" : stage in ("frf","frf_320","gbms_convergence","relèvement","projection_air","modes_air","frf_air","calcul_air","reference_air","correction_air","validation_air","bilan_energie_air") ? "frf.jl" :
        stage in ("ansys","gbms_comparison","comparaison_air") ? "analyse_frf_ansys.jl" :
        stage in ("comparaisons","apercu","plot","trois_courbes","plot_validation_air") ? "comparaisons.jl" :
        throw(ArgumentError("Étape inconnue : $stage"))
    Base.include(@__MODULE__,joinpath(@__DIR__,file))
end

function execute_stage(stage,case_name,mode)
    cfg=solid_case(case_name)
    if stage=="maillage_conforme"
        prepare_conformal_ansys125(;case_name)
    elseif stage=="maillage"
        isfile(cfg.mesh_file) && error("Maillage existant : choisir un nouveau cas")
        mesh_prismatic_z(;mesh_parameters(;case_name)...)
    elseif stage=="verification_solide"
        verify_structural_energy(cfg)
    elseif stage=="assemblage"
        assemble_quarter(read_existing_mesh(cfg),cfg)
    elseif stage=="calcul_air"
        acfg=air_case(case_name);scfg=solid_case(case_name;gbms_nfixed=320)
        prepare_air(mode,acfg;stage=:operators);GC.gc()
        prepare_air(mode,acfg;stage=:interface);GC.gc()
        project_air_coupling(mode,scfg,acfg);GC.gc()
        reduce_air_modes(mode,acfg;nmodes=320);GC.gc()
        solve_air_modal_initial(mode,scfg,acfg;nmodes=320)
    elseif stage=="reparer_fsi"
        repair_fsi_numbering(;case_name,mode)
    elseif stage=="fiabilisation_air"
        solve_air_verified(;case_name,mode)
    elseif stage=="bilan_energie_air"
        verify_coupled_power(mode,solid_case(case_name;gbms_nfixed=320),air_case(case_name))
    elseif stage=="reference_air"
        acfg=air_case(case_name);plan=saved_coupled_validation_plan(mode,acfg)
        solve_full_coupled_reference(mode,solid_case(case_name;gbms_nfixed=320),acfg;frequencies=plan.training)
    elseif stage=="validation_air"
        acfg=air_case(case_name);plan=saved_coupled_validation_plan(mode,acfg)
        model_file=joinpath(air_directory(acfg,mode),"corrige","model.jls")
        solve_full_coupled_reference(mode,solid_case(case_name;gbms_nfixed=320),acfg;
            frequencies=plan.validation,corrected_model_file=model_file)
    elseif stage=="correction_air"
        scfg=solid_case(case_name;gbms_nfixed=320);acfg=air_case(case_name)
        plan=saved_coupled_validation_plan(mode,acfg)
        build_corrected_air_model(mode,scfg,acfg;training_frequencies=plan.training)
        GC.gc()
        solve_corrected_air(mode,scfg,acfg;tolerance_db=plan.tolerance_db,required_validation_frequencies=plan.validation)
    elseif stage=="assemblage_air"
        prepare_air(mode,air_case(case_name);stage=:operators)
    elseif stage=="interface_air"
        prepare_air(mode,air_case(case_name);stage=:interface)
    elseif stage=="relèvement"
        prepare_constraint_lift(solid_case(case_name;gbms_nfixed=320))
    elseif stage=="projection_air"
        project_air_coupling(mode,solid_case(case_name;gbms_nfixed=320),air_case(case_name))
    elseif stage=="modes_air"
        reduce_air_modes(mode,air_case(case_name);nmodes=320)
    elseif stage=="frf_air"
        solve_air_gbms(mode,solid_case(case_name;gbms_nfixed=320),air_case(case_name);nmodes=320)
    elseif stage=="comparaison_air"
        plot_air_case(;case_name,mode)
    elseif stage=="plot_validation_air"
        plot_coupled_validation(;case_name,mode)
    elseif stage=="trois_courbes"
        plot_three_cases(;case_name)
    elseif stage=="frf_320"
        solve_quarter(solid_case(case_name;gbms_nfixed=320))
    elseif stage=="frf"
        solve_quarter(cfg)
    elseif stage=="gbms_convergence"
        converge_gbms(solid_case(case_name;gbms_nfixed=640))
    elseif stage=="gbms_comparison"
        plot_ansys_full_reference(;case_name,
            result_dir=joinpath(dirname(cfg.result_dir),"gbms_enrichi"))
        plot_ansys_full_reference(;case_name,
            result_dir=joinpath(dirname(cfg.result_dir),"gbms_enrichi"),
            show_ansys=false,show_initial=true,filename="convergence_gbms_vers_homolib_complet")
    elseif stage=="plot"
        evaluate_solid_convergence()
        plot_transmission(case_name)
    elseif stage=="apercu"
        plot_prismatic_mesh(case_name)
    elseif stage=="comparaisons"
        evaluate_solid_convergence()
        length(default_solid_levels())>=2 && plot_mesh_convergence()
    elseif stage=="ansys"
        evaluate_solid_convergence()
        path=analyse_ansys_frf()
        plot_ansys_mesh_comparison(;case_name,ansys_path=path)
    elseif stage=="export"
        export_ansys_mesh(;mesh_file=cfg.mesh_file,outdir=joinpath(study_paths().ansys_exports,case_name))
    elseif stage=="maillage_air"
        ensure_air_mesh(mode,air_case(case_name))
    elseif stage=="export_air"
        export_air_ansys(mode,air_case(case_name))
    end
end

"""Un processus par grande étape libère ses matrices avant la suivante."""
function run_step(stage,case_name="prismes_z",mode="closed")
    paths=study_paths();mkpath(paths.logs)
    logfile=joinpath(paths.logs,"$(stage)_$(case_name)_$(mode).log")
    # Indication souple au GC pour ce PC de 8 Go ; ce n’est pas une limite native.
    command=`$(Base.julia_cmd()) --project=$(paths.project) --startup-file=no --threads=2 --heap-size-hint=3G $(joinpath(@__DIR__,"etude.jl")) $stage $case_name $mode`
    note("$stage — $case_name ; journal : $logfile")
    process=open(logfile,"w") do io
        run(pipeline(ignorestatus(command);stdout=io,stderr=io))
    end
    success(process) || error("Échec : $logfile\n"*join(last(readlines(logfile),40),'\n'))
    return logfile
end

function solve_study(;case_name="prismes_z",export_meshes=false,plot=true,compare=false,
        reduction=case_name=="prismes_z" ? :enriched : :modal)
    cfg=solid_case(case_name)
    isfile(cfg.mesh_file) || error("Créer et vérifier le maillage avant la résolution")
    all(isfile(joinpath(cfg.cache_dir,n)) for n in ("K.jls","M.jls","operators.jls")) || run_step("assemblage",case_name)
    reduction in (:enriched,:modal) || throw(ArgumentError("Réduction inconnue"))
    if reduction==:enriched
        solve_gbms_convergence(;case_name,plot=plot||compare)
        export_meshes && run_step("export",case_name)
        note("Résultats validés contre HomoLib complet : $(joinpath(dirname(cfg.result_dir),"gbms_enrichi"))")
        return
    end
    # Toujours appeler le solveur : il vérifie la signature et réutilise
    # uniquement un résultat GBMS compatible, jamais un ancien résultat Krylov.
    run_step("frf",case_name)
    export_meshes && run_step("export",case_name)
    plot && run_step("plot",case_name)
    compare && run_step("comparaisons",case_name)
    note("Résultats GBMS : $(cfg.result_dir)")
end

"""Convergence de la réduction vers HomoLib complet, puis comparaison ANSYS.
Reprend les 640 modes et les compléments validés s'ils sont compatibles.
"""
function solve_gbms_convergence(;case_name="prismes_z",plot=true)
    run_step("gbms_convergence",case_name)
    plot && run_step("gbms_comparison",case_name)
end

function solve_mesh_convergence()
    for level in solid_convergence_levels()
        cfg=solid_case(level.case_name)
        isfile(cfg.mesh_file) || run_step("maillage",level.case_name)
        solve_study(;case_name=level.case_name,plot=false)
    end
    run_step("comparaisons")
end


"""Trois calculs successifs, mêmes matrices solides et mêmes conditions.
Les frontières et l'intérieur du solide sont réduits par GBMS. L'air utilise
une base propre séparée enrichie par des réponses couplées complètes.
Les deux cas avec air doivent satisfaire les contrôles indépendants avant tracé.
Les processus se terminent entre étapes afin de libérer facteurs et bases.
"""
function solve_three_cases(;case_name="ansys125_conforme",max_updates=8)
    cfg=solid_case(case_name;gbms_nfixed=320)
    isfile(cfg.mesh_file) || error("Maillage absent")
    all(isfile(joinpath(cfg.cache_dir,n)) for n in ("K.jls","M.jls","operators.jls")) || run_step("assemblage",case_name)
    run_step("frf_320",case_name)
    run_step("relèvement",case_name)
    for mode in ("closed","open")
        run_step("calcul_air",case_name,mode)
        solve_air_verified(;case_name,mode,max_updates)
        run_step("comparaison_air",case_name,mode)
    end
    run_step("trois_courbes",case_name)
    return joinpath(study_paths().comparisons,case_name,"transmission_trois_cas_corrige.png")
end

"""Fiabilisation couplée : référence complète, enrichissement, puis contrôles
indépendants. Au plus trois mises à jour ; un échec conserve les résultats
sans les déclarer validés. Tous les calculs lourds sont successifs.
"""
function solve_air_verified(;case_name="ansys125_conforme",mode="open",plan=coupled_validation_plan(mode),max_updates=3)
    cfg=solid_case(case_name;gbms_nfixed=320);acfg=air_case(case_name)
    dir=joinpath(air_directory(acfg,mode),"corrige");mkpath(dir)
    plan_file=joinpath(dir,"plan.jls")
    if isfile(plan_file)
        old=deserialize(plan_file)
        old.tolerance_db==plan.tolerance_db && all(f->f in old.training,plan.training) && (plan=old)
    end
    all(f -> 20.0 <= f <= 2000.0, vcat(plan.training,plan.validation)) || error("Choisir un plan dans la bande validée")
    ready=verified_air_directory(cfg,acfg,mode;required=false)
    if !isnothing(ready)
        status=deserialize(joinpath(ready,"validation.jls"))
        if status.tolerance_db<=plan.tolerance_db && all(f->f in status.required,plan.validation)
            power_file=joinpath(ready,"bilan_puissance.csv")
            reference_file=joinpath(air_directory(acfg,mode),"reference_complete","reference.jls")
            # Un arrêt après l'ajout de références ne doit pas laisser reprendre
            # un ancien bilan ne couvrant qu'une partie des champs.
            isfile(power_file) && mtime(power_file)>=mtime(reference_file) ||
                run_step("bilan_energie_air",case_name,mode)
            note("Modèle couplé $mode compatible et validé repris sans recalcul")
            return status
        end
    end
    checkpoint(plan_file,plan)
    run_step("verification_solide",case_name,mode)
    run_step("reference_air",case_name,mode)
    for update in 0:max_updates
        run_step("correction_air",case_name,mode)
        status=deserialize(joinpath(dir,"validation.jls"))
        # Le calcul corrigé vérifie déjà tous les champs complets sauvegardés.
        # Ne lancer un autre processus Julia que s'il manque des références.
        if !status.coverage
            run_step("validation_air",case_name,mode)
            run_step("correction_air",case_name,mode)
            status=deserialize(joinpath(dir,"validation.jls"))
        end
        if status.passed && status.coverage
            run_step("bilan_energie_air",case_name,mode)
            return status
        end
        update==max_updates && error("Tolérance couplée non atteinte ; données conservées dans $dir")
        lines=readlines(joinpath(dir,"validation.csv"))[2:end]
        rows=[split(line,',') for line in lines if !isempty(strip(line))]
        independent=filter(r->r[2]=="independent",rows)
        isempty(independent) && error("Références indépendantes absentes")
        worst=independent[argmax([max(abs(parse(Float64,r[5]))/plan.tolerance_db,parse(Float64,r[6])/.02,parse(Float64,r[7])) for r in independent])]
        hz=parse(Float64,worst[1])
        training=sort!(unique(vcat(plan.training,hz)))
        validation=filter(!=(hz),plan.validation)
        for f in (max(20.,hz-1.),min(2000.,hz+1.))
            f in training || f in validation || push!(validation,f)
        end
        plan=(;training,validation=sort!(validation),tolerance_db=plan.tolerance_db)
        checkpoint(plan_file,plan)
        note("Complément couplé $mode : ajout de $hz Hz ; nouveaux points indépendants voisins")
    end
end


"""Reprendre un cas conforme après l'erreur de numérotation FSI.
Action explicite, à lancer quand aucun autre calcul de CE cas n'écrit encore.
Les anciens couplages, réponses et références sont archivés, jamais supprimés.
K, M, les maillages et les modes acoustiques restent réutilisables.
validate=true recalcule ensuite les références physiques du raccord corrigé.
"""
function repair_fsi_numbering(;case_name="ansys125_conforme",mode="open",validate=false)
    mode in ("closed","open") || throw(ArgumentError("Cas acoustique inconnu"))
    acfg=air_case(case_name);dir=realpath(air_directory(acfg,mode))
    mesh=deserialize(joinpath(dir,"mesh.jls"))
    hasproperty(mesh,:conformal) && mesh.conformal || error("Cette reprise concerne les maillages conformes")
    physical=joinpath(dir,"coupling_physical.jls")
    current=isfile(physical) && deserialize(physical).signature.mapping==:shared_q2_msh_dofs_v2
    if !current
        names=("coupling_physical.jls","coupling_gbms.jls","coupled_reduced.jls",
            "transfer.csv","response_metadata.txt","corrige","reference_complete")
        existing=filter(name->ispath(joinpath(dir,name)),names)
        if !isempty(existing)
            archive=abspath(joinpath(dir,"archives","fsi_avant_renumerotation_"*Dates.format(now(),"yyyymmdd_HHMMSS")))
            dirname(archive)==joinpath(dir,"archives") || error("Archive hors du cas")
            mkpath(archive)
            for name in existing
                source=abspath(joinpath(dir,name));destination=abspath(joinpath(archive,name))
                dirname(source)==dir && dirname(destination)==archive || error("Déplacement hors du cas")
                mv(source,destination)
            end
            note("Ancien raccord FSI et résultats conservés dans $archive")
        end
    end
    run_step("calcul_air",case_name,mode)
    validate && solve_air_verified(;case_name,mode)
    run_step("comparaison_air",case_name,mode)
    return dir
end

"""Options numériques du maillage conforme en CLI : h_xy=0.0031 n_core=6 ..."""
function conformal_mesh_options(arguments)
    types=(;h_xy=Float64,n_core=Int,n_plate=Int,near_size=Float64,far_size=Float64,
        max_nodes=Int,max_elements=Int)
    options=Pair{Symbol,Any}[]
    for argument in arguments
        pair=split(argument,'=';limit=2)
        length(pair)==2 || throw(ArgumentError("Option attendue : nom=valeur, reçu $argument"))
        key=Symbol(pair[1])
        hasproperty(types,key) || throw(ArgumentError("Option de maillage inconnue : $key"))
        any(p->first(p)==key,options) && throw(ArgumentError("Option répétée : $key"))
        value=tryparse(getproperty(types,key),pair[2])
        !isnothing(value) && isfinite(value) && value>0 || throw(ArgumentError("Valeur positive requise : $argument"))
        push!(options,key=>value)
    end
    return (;options...)
end

function study_main(args=ARGS)
    if isempty(args)
        println("Quart guidé GBMS — solve_study() ; solve_mesh_convergence()")
    elseif first(args)=="maillage_conforme"
        case_name=length(args)>=2 ? args[2] : "ansys125_conforme"
        options=conformal_mesh_options(length(args)>=3 ? args[3:end] : String[])
        prepare_conformal_ansys125(;case_name,options...)
    elseif first(args)=="trois_cas"
        solve_three_cases(;case_name=length(args)>=2 ? args[2] : "ansys125_conforme")
    elseif first(args)=="convergence"
        solve_mesh_convergence()
    elseif first(args)=="reprendre"
        solve_study(;case_name=length(args)>=2 ? args[2] : "prismes_z")
    else
        execute_stage(first(args),length(args)>=2 ? args[2] : first(args)=="maillage_conforme" ? "ansys125_conforme" : "prismes_z",length(args)>=3 ? args[3] : "closed")
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__) && !isempty(ARGS) && !(first(ARGS) in ("reprendre","convergence","trois_cas"))
    load_stage(first(ARGS))
end
if abspath(PROGRAM_FILE)==@__FILE__
    study_main()
end

# Lancement personnel avec le bouton de VS Code ; commenter pour inclure
# seulement les fonctions. Les étapes CLI n'exécutent jamais ce bloc.
if isinteractive()
    solve_study()
end



