# Comparaison des transmissions ANSYS avec le résultat GBMS courant.
using DelimitedFiles, Statistics, CairoMakie
isdefined(@__MODULE__,:require_fsi_numbering) || include(joinpath(@__DIR__,"parametres.jl"))
isdefined(@__MODULE__,:read_transfer) || include(joinpath(@__DIR__,"comparaisons.jl"))
function read_ansys_comparison(path)
    table=readdlm(path,'\t',Float64;skipstart=1)
    size(table,2)==6 && size(table,1)>=2 ||
        error("Format de transmission ANSYS invalide : $path")
    all(isfinite,table[:,1]) && all(isfinite,table[:,3]) ||
        error("Transmission ANSYS non finie : $path")
    all(diff(table[:,1]).>0) || error("Fréquences ANSYS non strictement croissantes : $path")
    return table
end

function interpolate_curve_db(frequencies,source_frequency,source_db)
    result=fill(NaN,length(frequencies))
    for (i,frequency) in enumerate(frequencies)
        (first(source_frequency)<=frequency<=last(source_frequency)) || continue
        right=searchsortedfirst(source_frequency,frequency)
        if right<=length(source_frequency) && source_frequency[right]==frequency
            result[i]=source_db[right]
        else
            left=right-1
            weight=(frequency-source_frequency[left])/
                (source_frequency[right]-source_frequency[left])
            result[i]=muladd(weight,source_db[right]-source_db[left],source_db[left])
        end
    end
    return result
end

function plot_ansys_mesh_comparison(;case_name="prismes_z",
        ansys_path=joinpath(study_paths().ansys_exports,"analyse","FRF_transfer_Y.txt"),
        outdir=study_paths().comparisons)
    solid=solid_case(case_name)
    metadata=joinpath(dirname(solid.mesh_file),"mesh_info.txt")
    isfile(metadata) || error("Métadonnées du maillage HomoLib absentes : $metadata")
    metadata_lines=readlines(metadata)
    node_line=findfirst(line->startswith(line,"nodes="),metadata_lines)
    isnothing(node_line) && error("Nombre de nœuds absent des métadonnées : $metadata")
    node_count=parse(Int,split(metadata_lines[node_line],'=';limit=2)[2])
    reduced_path=joinpath(solid.result_dir,"reduced.jls")
    dense_path=joinpath(solid.result_dir,"transfer_dense.csv")
    isfile(reduced_path) || error("Résultat HomoLib absent : $reduced_path")
    reduced=deserialize(reduced_path)
    coarse_path=joinpath(solid.result_dir,"transfer.csv")
    if !isfile(dense_path) || mtime(dense_path)<mtime(coarse_path)
        evaluate_solid_convergence(;levels=[(reduced.nodes,solid.result_dir)])
    end
    isfile(dense_path) || error("Transmission dense HomoLib absente : $dense_path")
    reduced.nodes==node_count ||
        error("Le nombre de nœuds des résultats HomoLib ne correspond pas au maillage")
    isfile(ansys_path) || error("Transmission ANSYS absente : $ansys_path")

    ansys=read_ansys_comparison(ansys_path)
    julia=read_transfer(dense_path)
    size(julia,2)==7 && size(julia,1)>=2 ||
        error("Format de transmission HomoLib invalide : $dense_path")
    all(isfinite,julia[:,1]) && all(isfinite,julia[:,6]) ||
        error("Transmission HomoLib non finie : $dense_path")
    all(diff(julia[:,1]).>0) || error("Fréquences HomoLib non strictement croissantes : $dense_path")
    julia_db=interpolate_curve_db(ansys[:,1],julia[:,1],julia[:,6])
    all(isfinite,julia_db) ||
        error("La plage fréquentielle HomoLib ne couvre pas les fréquences ANSYS")

    mkpath(outdir)
    stem="transmission_ansys_homolib_gbms_$case_name"
    baseline_path=joinpath(outdir,"$(stem)_reference_gbms.csv")
    if !isfile(baseline_path)
        open(baseline_path,"w") do io
            println(io,"frequency_Hz,HomoLib_reference_$(node_count)_nodes_dB")
            for i in eachindex(ansys[:,1])
                println(io,"$(ansys[i,1]),$(julia_db[i])")
            end
        end
    end
    difference=ansys[:,3]-julia_db

    fig=Figure(size=(1200,700),fontsize=18,figure_padding=30)
    ax=Axis(fig[1,1],xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",
        title="Transmission GBMS / ANSYS - HomoLib $node_count nœuds")
    hlines!(ax,[0.0];color=:gray,linestyle=:dash,linewidth=1)
    lines!(ax,julia[:,1],julia[:,6];label="HomoLib GBMS",linewidth=2)
    lines!(ax,ansys[:,1],ansys[:,3];label="ANSYS",
        color=:black,linestyle=:dash,linewidth=2)
    lower=max(20.0,first(ansys[:,1]));upper=last(ansys[:,1])
    xlims!(ax,lower,upper)
    # Cadrer aussi Y sur la plage affichée, notamment pour les exports fins.
    visible=(lower .<= julia[:,1]) .& (julia[:,1] .<= upper)
    ymin=min(minimum(julia[visible,6]),minimum(ansys[:,3]))
    ymax=max(maximum(julia[visible,6]),maximum(ansys[:,3]))
    margin=max(2.0,0.05*(ymax-ymin))
    ylims!(ax,ymin-margin,ymax+margin)
    axislegend(ax;position=:rt)

    png=joinpath(outdir,stem*".png")
    pdf=joinpath(outdir,stem*".pdf")
    csv=joinpath(outdir,stem*".csv")
    save(png,fig)
    save(pdf,fig)
    open(csv,"w") do io
        println(io,"frequency_Hz,HomoLib_$(node_count)_nodes_dB,ANSYS_dB,ANSYS_minus_HomoLib_dB")
        for i in eachindex(ansys[:,1])
            println(io,join((ansys[i,1],julia_db[i],ansys[i,3],difference[i]),','))
        end
    end
    mae=mean(abs.(difference))
    rmse=sqrt(mean(abs2,difference))
    max_index=argmax(abs.(difference))
    note("Comparaison ANSYS/HomoLib, $node_count nœuds : MAE=$(round(mae,digits=3)) dB, RMSE=$(round(rmse,digits=3)) dB, écart maximal=$(round(difference[max_index],digits=3)) dB à $(ansys[max_index,1]) Hz ; $png")
    return (;fig,png,pdf,csv,baseline_path,node_count,mae,rmse,max_difference=difference[max_index],
        max_difference_frequency=ansys[max_index,1])
end


"""Lire les amplitudes et phases des exports ANSYS à virgule décimale."""
function read_ansys_acceleration(path)
    frequencies=Float64[];amplitudes=Float64[];phases=Float64[]
    for line in Iterators.drop(eachline(path),1)
        isempty(strip(line)) && continue
        fields=split(strip(line),'\t')
        length(fields)>=3 || error("Export ANSYS invalide : $path")
        values=parse.(Float64,replace.(strip.(fields[1:3]),','=>'.'))
        push!(frequencies,values[1]);push!(amplitudes,values[2]);push!(phases,values[3])
    end
    length(frequencies)>=2 && all(diff(frequencies).>0) || error("Grille ANSYS invalide")
    all(isfinite,frequencies) && all(x->isfinite(x)&&x>0,amplitudes) && all(isfinite,phases) || error("Valeurs ANSYS invalides")
    return (;frequencies,amplitudes,phases)
end

"""
    analyse_ansys_frf(; mode="solid", fine=false, paths=study_paths())

Calculer la transmission à partir des accélérations entrée/sortie ANSYS,
dans `donnees` (exports texte tabulés, amplitude et phase) :
- `mode="solid"` : FRF_IN.txt / FRF_OUT.txt ;
- `mode="closed"` : CLFRF_IN.txt / CLFRF_OUT.txt (cavité fermée) ;
- `mode="open"` : OPFRF_IN.txt / OPFRF_OUT.txt (air ouvert).

`fine=true` ajoute `_fine` aux noms d'entrée/sortie, comme pour le solide.
Chaque cas produit son propre fichier dans `exports_ansys/analyse` :
FRF_transfer_Y.txt, CLFRF_transfer_Y.txt ou OPFRF_transfer_Y.txt.
Le calcul utilise toujours 20log10(a_sortie/a_entree), en dB.
Par défaut, le graphique ANSYS est sauvegardé en PNG/PDF et les données en CSV
sous `comparaisons/ansys`. `plot=false` conserve le traitement texte seul.
`show_plot=true` affiche aussi la figure dans le panneau de tracé de VS Code.
`nodes` est facultatif : aucun nombre de nœuds n'est déduit d'un autre modèle.
Le chemin du fichier texte reste la valeur de retour, pour les comparaisons.
"""
function analyse_ansys_frf(;mode="solid",fine=false,plot=true,show_plot=isinteractive(),nodes=nothing,paths=study_paths())
    mode in ("solid","closed","open") ||
        throw(ArgumentError("Cas ANSYS inconnu : $mode (solid, closed ou open attendu)"))
    prefix=mode=="solid" ? "FRF" : mode=="closed" ? "CLFRF" : "OPFRF"
    suffix=fine ? "_fine" : ""
    input=read_ansys_acceleration(joinpath(paths.study_dir,"donnees","$(prefix)_IN$suffix.txt"))
    output=read_ansys_acceleration(joinpath(paths.study_dir,"donnees","$(prefix)_OUT$suffix.txt"))
    input.frequencies==output.frequencies || error("Grilles ANSYS entrée/sortie différentes ($mode)")
    dir=joinpath(paths.ansys_exports,"analyse");mkpath(dir)
    path=joinpath(dir,"$(prefix)_transfer_Y$suffix.txt")
    open(path,"w") do io
        println(io,"frequency_Hz\tratio\tTF_dB\tphase_deg\tain_mps2\taout_mps2")
        for i in eachindex(input.frequencies)
            ratio=output.amplitudes[i]/input.amplitudes[i]
            phase=mod(output.phases[i]-input.phases[i]+180,360)-180
            println(io,join((input.frequencies[i],ratio,20log10(ratio),phase,input.amplitudes[i],output.amplitudes[i]),'\t'))
        end
    end
    note("Transmission ANSYS $mode enregistrée : $path")
    plot && plot_ansys_transmission(path;mode,fine,nodes,show_plot,
        outdir=joinpath(paths.comparisons,"ansys"))
    return path
end

"""Comparer ANSYS, la GBMS courante et les points complets sans interpolation de référence."""
function plot_ansys_full_reference(;case_name="prismes_z",result_dir=solid_case(case_name).result_dir,
        outdir=study_paths().comparisons,show_ansys=true,show_initial=false,
        filename="comparaison_ansys_homolib_reference_complete")
    r=deserialize(joinpath(result_dir,"reduced.jls"))
    full=deserialize(joinpath(dirname(result_dir),"reference_complete","reference.jls"))
    expected=(;mesh=r.signature.mesh,K=r.signature.K,M=r.signature.M,
        operators=r.signature.operators,loss_factor=r.loss_factor)
    full.signature==expected && full.nodes==r.nodes || error("Référence complète incompatible")
    ansys=Dict{Float64,Float64}()
    for fine in (false,true)
        table=read_ansys_comparison(analyse_ansys_frf(;fine,plot=false))
        for row in eachrow(table);ansys[row[1]]=row[3];end
    end
    af=sort!(collect(keys(ansys)));ad=[ansys[f] for f in af]
    reference=Dict(row[1]=>row[6] for row in full.rows)
    model=gbms_spectral_model(r)
    # Vérification de la diagonalisation sur les points du creux et de la bande.
    for hz in (20.,1000.,1025.5,2000.)
        q=((1+im*r.loss_factor)*r.Kr-(2pi*hz)^2*r.Mr)\r.fr
        exact=20log10(abs(sum(r.cor.*q)/sum(r.cir.*q)))
        abs(gbms_spectral_response(model,hz)[3]-exact)<1e-4 || error("Tracé spectral incompatible")
    end
    frequencies=sort!(unique(vcat(collect(20.:.5:2000.),collect(990.:.05:1040.))))
    db=[gbms_spectral_response(model,f)[3] for f in frequencies]
    initial_db=nothing
    if show_initial
        initial=deserialize(joinpath(dirname(result_dir),"gbms","reduced.jls"))
        initial_physics=(;mesh=initial.signature.mesh,K=initial.signature.K,M=initial.signature.M,
            operators=initial.signature.operators,loss_factor=initial.loss_factor)
        initial_physics==expected || error("GBMS initiale incompatible")
        initial_model=gbms_spectral_model(initial)
        initial_db=[gbms_spectral_response(initial_model,f)[3] for f in frequencies]
    end
    rf=sort!(collect(keys(reference)));rd=[reference[f] for f in rf]
    max_error=maximum(abs(gbms_spectral_response(model,f)[3]-reference[f]) for f in rf)
    fig=Figure(size=(1450,820),fontsize=17,figure_padding=24)
    Label(fig[0,:],"Transmission quart guidé (maillage prismes, $(r.nodes) nœuds)";fontsize=23)
    axes=[Axis(fig[1,1];xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",title="Bande analysée"),
          Axis(fig[1,2];xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",title="Détail autour du creux")]
    for ax in axes
        show_ansys && lines!(ax,af,ad;color=:royalblue,linewidth=2,label="ANSYS (exports fournis)")
        show_initial && lines!(ax,frequencies,initial_db;color=:gray,linestyle=:solid,
            linewidth=2,label="GBMS initiale (640 modes)")
        lines!(ax,frequencies,db;color=:darkorange,linestyle=:solid,linewidth=2,
            label=hasproperty(r,:residual_vectors) ?
                "HomoLib GBMS ($(r.fixed_interface_modes) modes + $(r.residual_vectors) compléments)" :
                "HomoLib GBMS ($(r.internal_modes) modes intérieurs)")
        scatter!(ax,rf,rd;color=:black,marker=:cross,markersize=14,
            label="HomoLib complet ($(length(rf)) fréquences)")
    end
    xlims!(axes[1],20,2000);xlims!(axes[2],990,1040)
    pick=(990 .<=af).&(af.<=1040)
    dp=(990 .<=frequencies).&(frequencies.<=1040)
    rp=(990 .<=rf).&(rf.<=1040)
    ylims!(axes[2],min(minimum(ad[pick]),minimum(db[dp]),minimum(rd[rp]))-4,
        max(maximum(ad[pick]),maximum(db[dp]),maximum(rd[rp]))+4)
    axislegend(axes[1];position=:lb,labelsize=14)
    mkpath(outdir);stem=joinpath(outdir,filename)
    png=stem*".png";csv=stem*".csv";save(png,fig)
    allf=sort!(unique(vcat(af,rf)))
    open(csv,"w") do io
        println(io,"frequency_Hz,ANSYS_dB,HomoLib_GBMS_dB,HomoLib_full_dB,GBMS_minus_full_dB,ANSYS_minus_full_dB")
        for f in allf
            g=gbms_spectral_response(model,f)[3];a=get(ansys,f,missing);h=get(reference,f,missing)
            fields=(f,a,g,h,ismissing(h) ? missing : g-h,
                ismissing(a)||ismissing(h) ? missing : a-h)
            println(io,join((ismissing(x) ? "" : string(x) for x in fields),','))
        end
    end
    note("Comparaison ANSYS + HomoLib complet + GBMS : $png ; erreur réduction=$max_error dB")
    return (;png,csv,max_reduction_error_dB=max_error,nodes=r.nodes,internal_modes=r.internal_modes)
end


"""Tracer les seuls résultats ANSYS fournis, sans supposer un maillage HomoLib.
Le nombre de nœuds peut être indiqué explicitement si celui du calcul ANSYS
est connu. Les noms des exports ne permettent pas de le retrouver sûrement.
"""
function plot_ansys_transmission(path;mode="solid",fine=false,nodes=nothing,
        outdir=joinpath(study_paths().comparisons,"ansys"),show_plot=isinteractive())
    mode in ("solid","closed","open") || throw(ArgumentError("Cas ANSYS inconnu : $mode"))
    isnothing(nodes) || (nodes isa Integer && nodes>0) || throw(ArgumentError("Nombre de nœuds invalide"))
    table=read_ansys_comparison(path)
    description=mode=="solid" ? "sans air" : mode=="closed" ? "cavité d’air fermée" : "air ouvert"
    specification=isnothing(nodes) ? description : "$description, $nodes nœuds"
    fine && (specification*=" ; détail fréquentiel")
    color=mode=="solid" ? :black : mode=="closed" ? :dodgerblue3 : :darkorange2
    fig=Figure(size=(1150,700),fontsize=18,figure_padding=30)
    Label(fig[0,1],"Transmission ANSYS ($specification)";fontsize=22,font=:bold,tellwidth=false)
    ax=Axis(fig[1,1];xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",
        width=Relative(1.0),height=Relative(1.0),aspect=nothing)
    hlines!(ax,[0.];color=(:gray,.5),linestyle=:dash,linewidth=1)
    lines!(ax,table[:,1],table[:,3];color,linewidth=2)
    xlims!(ax,first(table[:,1]),last(table[:,1]))
    Label(fig[2,1],"20 log₁₀(|aᵧ,sortie| / |aᵧ,entrée|) ($(size(table,1)) fréquences exportées)";
        fontsize=15,tellwidth=false)
    colsize!(fig.layout,1,Relative(1.0))
    mkpath(outdir);stem=joinpath(outdir,splitext(basename(path))[1])
    png=stem*".png";pdf=stem*".pdf";csv=stem*".csv"
    save(png,fig);save(pdf,fig)
    open(csv,"w") do io
        println(io,"frequency_Hz,ratio,TF_dB,phase_deg,ain_mps2,aout_mps2")
        writedlm(io,table,',')
    end
    show_plot && display(fig)
    note("Graphique ANSYS $mode : $png (PDF et CSV dans le même dossier)")
    return (;fig,png,pdf,csv)
end

# Bouton VS Code : calcul et tracé du cas choisi ci-dessous.
# À l'inclusion depuis une étape CLI, seules les fonctions sont chargées.
if abspath(PROGRAM_FILE)==(@__FILE__) || (isinteractive() && isempty(ARGS))
    mode=isempty(ARGS) ? "open" : ARGS[1]
    analyse_ansys_frf(;mode,show_plot=isinteractive())
end


"""Tracer un nouveau cas conforme, puis superposer ANSYS si ses exports existent.
La comparaison est faite sur les fréquences communes exactes. Aucun ancien
calcul HomoLib d'un autre maillage n'est substitué au résultat demandé.
"""
function plot_air_case(;mode="open",case_name="ansys125_conforme",paths=study_paths(),show_plot=isinteractive(),variant=:auto)
    mode in ("open","closed") || throw(ArgumentError("Cas acoustique inconnu"))
    cfg=solid_case(case_name;paths);acfg=air_case(case_name;paths)
    dir=air_directory(acfg,mode);mesh=deserialize(joinpath(dir,"mesh.jls"))
    corrected_dir=joinpath(dir,"corrige")
    corrected=variant!=:initial && !isnothing(verified_air_directory(cfg,acfg,mode;required=false))
    variant==:corrected && !corrected && error("Validation indépendante du modèle corrigé non acquise")
    result_dir=corrected ? corrected_dir : dir
    table=read_transfer(joinpath(result_dir,"transfer.csv"))
    model=deserialize(joinpath(result_dir,corrected ? "model.jls" : "coupled_reduced.jls"))
    if !corrected && variant!=:initial
        hasproperty(model,:coupling_signature) || error("Ancienne FRF FSI sans raccord nodal vérifié : lancer reparer_fsi avant comparaison")
        require_fsi_numbering(model.coupling_signature.physical)
    end
    model.solid_signature==deserialize(joinpath(cfg.result_dir,"reduced.jls")).signature || error("Résultat solide périmé")
    a=deserialize(joinpath(dir,"acoustic_operators.jls"))
    model.air_signature.operators==a.signature || error("Résultat acoustique périmé")
    ns=model.r.nodes;na=size(mesh.xyz,1)
    total=ns+na-(hasproperty(mesh,:fsi_global) ? length(mesh.fsi_global) : 0)
    label=mode=="open" ? "air ouvert" : "cavité fermée"
    prefix=mode=="open" ? "OPFRF" : "CLFRF"
    source=joinpath(paths.study_dir,"donnees")
    has_ansys=all(isfile(joinpath(source,prefix*s*".txt")) for s in ("_IN","_OUT"))
    fig=Figure(size=has_ansys ? (1300,850) : (1300,700),fontsize=18,figure_padding=28)
    Label(fig[0,1],"Transmission quart guidé ($label, maillage prismes avec $ns nœuds solides)";fontsize=20,tellwidth=false)
    ax=Axis(fig[1,1],xlabel="Fréquence (Hz)",ylabel="Transmission (dB)")
    lines!(ax,table[:,1],table[:,6];label=corrected ? "HomoLib GBMS corrigée ($total nœuds uniques)" : "HomoLib GBMS initiale ($total nœuds uniques)",color=:dodgerblue3,linewidth=2)
    hlines!(ax,[0.];color=(:gray,.5),linestyle=:dash)
    out=joinpath(paths.comparisons,case_name);mkpath(out)
    base=joinpath(out,"transmission_$(mode)"*(has_ansys ? "_ansys_homolib" : "_homolib")*(corrected ? "_corrige" : ""))
    max_error=nothing
    if has_ansys
        ansys=read_ansys_comparison(analyse_ansys_frf(;mode,plot=false,paths))
        indices=searchsortedfirst.(Ref(table[:,1]),ansys[:,1])
        all(i->i<=size(table,1),indices) && table[indices,1]==ansys[:,1] ||
            error("Résoudre HomoLib aux fréquences ANSYS exactes avant comparaison")
        difference=table[indices,6]-ansys[:,3]
        lines!(ax,ansys[:,1],ansys[:,3];label="ANSYS ($(size(ansys,1)) fréquences)",color=:black,linestyle=:dash,linewidth=2)
        scatter!(ax,ansys[:,1],ansys[:,3];color=:black,markersize=4)
        err=Axis(fig[2,1],xlabel="Fréquence (Hz)",ylabel="HomoLib − ANSYS (dB)")
        lines!(err,ansys[:,1],difference;color=:darkorange2,linewidth=2)
        hlines!(err,[0.];color=:gray,linestyle=:dash)
        linkxaxes!(ax,err);rowsize!(fig.layout,2,Relative(.25))
        xlims!(ax,first(ansys[:,1]),last(ansys[:,1]))
        open(base*".csv","w") do io
            println(io,"frequency_Hz,HomoLib_dB,ANSYS_dB,HomoLib_minus_ANSYS_dB")
            for i in axes(ansys,1);println(io,join((ansys[i,1],table[indices[i],6],ansys[i,3],difference[i]),','));end
        end
        max_error=maximum(abs,difference)
        note("Comparaison $label : $(length(indices)) fréquences exactes ; écart maximal=$max_error dB")
    else
        xlims!(ax,first(table[:,1]),last(table[:,1]))
        cp(joinpath(result_dir,"transfer.csv"),base*".csv";force=true)
        note("$label : résultat HomoLib prêt ; exports $prefix ANSYS absents")
    end
    axislegend(ax;position=:lb,labelsize=14)
    boundary=mode=="open" ? "Rayonnement extérieur (Robin)" : "Parois acoustiques rigides"
    Label(fig[has_ansys ? 3 : 2,1],"$boundary · pression quadratique · solide commun ($ns nœuds)";fontsize=14,tellwidth=false)
    # Appliquer les bornes après tous les ajouts de blocs de mise en page.
    xlo=has_ansys ? first(ansys[:,1]) : first(table[:,1])
    xhi=has_ansys ? last(ansys[:,1]) : last(table[:,1])
    xlims!(ax,xlo,xhi)
    has_ansys && xlims!(err,xlo,xhi)
    save(base*".png",fig);save(base*".pdf",fig)
    open(base*"_provenance.txt","w") do io
        println(io,"case=$case_name\nmode=$mode\nsolid_nodes=$ns\npressure_nodes=$na\nunique_nodes=$total")
        println(io,"homolib_result=$(joinpath(result_dir,"transfer.csv"))\nansys_available=$has_ansys")
        println(io,"ANSYS node count is not encoded in its FRF text exports. Boundary values/scoping must match.")
        println(io,read(joinpath(result_dir,"response_metadata.txt"),String))
    end
    show_plot && display(fig)
    note("Figure : $base.png")
    return (;fig,png=base*".png",csv=base*".csv",has_ansys,max_error)
end
