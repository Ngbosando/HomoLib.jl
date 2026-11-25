# Études de convergence et comparaisons des cas solide/air.
# Inclusion sans calcul automatique.
using CairoMakie, DelimitedFiles, Statistics
using GeometryBasics: TriangleFace
using Gmsh: gmsh
isdefined(@__MODULE__, :require_fsi_numbering) || include(joinpath(@__DIR__, "parametres.jl"))

function spectral_response(hz, values, pin, pout, eta)
    den = (1 + eta * im) * values .- (2pi * hz)^2
    ai = -(2pi * hz)^2 * sum(pin ./ den)
    ao = -(2pi * hz)^2 * sum(pout ./ den)
    (ai, ao, 20log10(abs(ao / ai)), rad2deg(angle(ao / ai)))
end

function default_solid_levels(;paths=study_paths())
    levels=Tuple{Int,String}[]
    isdir(paths.results) || return levels
    for level in solid_convergence_levels()
        dir=solid_case(level.case_name;paths).result_dir
        file=joinpath(dir,"reduced.jls")
        isfile(file) || continue
        r=deserialize(file)
        hasproperty(r,:method) && r.method==:gbms_cb_lcc || continue
        push!(levels,(r.nodes,dir))
    end
    return sort!(levels;by=first)
end

function evaluate_solid_convergence(;
    levels = default_solid_levels(),
    frequencies = 20.0:0.5:2000.0,
    loss_factor = nothing,
)
    for (nodes, path) in levels
        isfile(joinpath(path, "reduced.jls")) || continue
        isfile(joinpath(path, "gbms_ready.txt")) || continue
        r = deserialize(joinpath(path, "reduced.jls"))
        eta =
            isnothing(loss_factor) ? (hasproperty(r, :loss_factor) ? r.loss_factor : 0.1) :
            loss_factor
        # Équilibrer la masse : les amplitudes de face et les modes internes
        # n'ont pas la même échelle. Aucun mode du modèle réduit n'est retiré.
        model=gbms_spectral_model(r)
        pin=model.pin;pout=model.pout
        old = readdlm(joinpath(path, "transfer.csv"), ',', Float64; skipstart = 1)
        err = 0.0
        for row in eachrow(old)
            err = max(err, abs(spectral_response(row[1], model.values, pin, pout, eta)[3] - row[6]))
        end
        err < 1e-5 || error("Spectral response check failed: $nodes / $err dB")
        open(joinpath(path, "transfer_dense.csv"), "w") do io
            println(io, "frequency_Hz,ain_real,ain_imag,aout_real,aout_imag,TF_dB,phase_deg")
            for hz in frequencies
                ai, ao, db, phase = spectral_response(hz, model.values, pin, pout, eta)
                println(io, join([hz, real(ai), imag(ai), real(ao), imag(ao), db, phase], ','))
            end
        end
        println("$nodes frequency grid: $frequencies; max spectral check error=$err dB")
    end
end


"""Lire une transmission enregistrée ; colonnes identiques à l'export du solveur."""
read_transfer(path) = readdlm(path, ',', Float64; skipstart=1)

"""Le nombre vient du modèle réellement résolu, pas du nom du dossier."""
function transmission_title(solid)
    nodes=deserialize(joinpath(solid.result_dir,"reduced.jls")).nodes
    return "Transmission quart guidé (maillage prismes avec $nodes nœuds)"
end

"""Tracer le CSV du cas courant, même si aucun autre maillage ou cas air n'est résolu."""
function plot_transmission(case_name="prismes_z"; solid=solid_case(case_name), outdir=solid.result_dir)
    dense=joinpath(solid.result_dir,"transfer_dense.csv")
    coarse=joinpath(solid.result_dir,"transfer.csv")
    if isfile(coarse) && (!isfile(dense) || mtime(dense)<mtime(coarse))
        reduced=deserialize(joinpath(solid.result_dir,"reduced.jls"))
        evaluate_solid_convergence(;levels=[(reduced.nodes,solid.result_dir)])
    end
    file=isfile(dense) && mtime(dense)>=mtime(coarse) ? dense : coarse
    isfile(file) || error("Transmission absente : $file")
    table=read_transfer(file)
    size(table,1)>=2 && size(table,2)==7 || error("Format de transmission invalide : $file")
    all(isfinite,table[:,1]) && all(isfinite,table[:,6]) || error("Transmission non finie : $file")
    mkpath(outdir)
    fig=Figure(size=(1150,650),fontsize=18,figure_padding=32)
    ax=Axis(fig[1,1],xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",
        title=transmission_title(solid))
    hlines!(ax,[0.0];color=:gray,linestyle=:dash,linewidth=1)
    lines!(ax,table[:,1],table[:,6];linewidth=2)
    xlims!(ax,extrema(table[:,1])...)
    png=joinpath(outdir,"transmission.png")
    pdf=joinpath(outdir,"transmission.pdf")
    save(png,fig;px_per_unit=1.5)
    save(pdf,fig)
    note("Courbe de transmission : $png")
    return (;fig,png,pdf)
end

function plot_mesh_convergence(; levels=default_solid_levels(), outdir=study_paths().comparisons,
        tables=nothing,title="Transmission quart guidé - Convergence du maillage prismes sans air",
        stem="solid_mesh_convergence",metrics_name="solid_convergence_metrics",extrema_name="solid_extrema",
        node_label="nœuds",column_label="nodes")
    if isnothing(tables)
        tables = [(n, read_transfer(joinpath(p, "transfer_dense.csv"))) for (n,p) in sort(levels;by=first) if isfile(joinpath(p, "transfer_dense.csv")) && isfile(joinpath(p,"gbms_ready.txt"))]
    end
    length(tables) >= 2 || error("Deux niveaux résolus sont nécessaires")
    mkpath(outdir)
    fig = Figure(size=(1250, 850),fontsize=18,figure_padding=30)
    ax = Axis(fig[1,1], ylabel="Transmission (dB)", title=title)
    err = Axis(fig[2,1], xlabel="Fréquence (Hz)", ylabel="Écart entre niveaux (dB)")
    metrics = NamedTuple[]
    extrema = NamedTuple[]
    for (n,t) in tables
        lines!(ax, t[:,1], t[:,6]; label="$n $node_label", linewidth=1.5)
        for i in 2:size(t,1)-1
            y = t[i,6]
            kind = y > t[i-1,6] && y >= t[i+1,6] ? "maximum" : y < t[i-1,6] && y <= t[i+1,6] ? "minimum" : nothing
            isnothing(kind) || push!(extrema, (;nodes=n, type=kind, frequency_Hz=t[i,1], TF_dB=y))
        end
    end
    for j in 2:length(tables)
        na,a = tables[j-1]; nb,b = tables[j]
        a[:,1] == b[:,1] || error("Grilles de fréquences différentes")
        delta = b[:,6] - a[:,6]
        lines!(err, a[:,1], delta; label="$na → $nb")
        for (lo,hi) in ((20,2000),(20,800),(800,1400),(1400,2000))
            pick = (lo .<= a[:,1]) .& (a[:,1] .<= hi)
            d = abs.(delta[pick]); f = a[pick,1]
            push!(metrics, (;coarse_nodes=na, fine_nodes=nb, band_start_Hz=lo, band_end_Hz=hi,
                max_abs_change_dB=maximum(d), frequency_of_max_Hz=f[argmax(d)], rms_change_dB=sqrt(mean(abs2,d))))
        end
    end
    hlines!(err, [-0.5,0.5]; color=:gray, linestyle=:dash)
    for axis in (ax,err); xlims!(axis,20,2000); axislegend(axis); end
    reference=first(tables)[2][:,1]
    all(t[:,1]==reference for (_,t) in tables) || error("Grilles de fréquences différentes")
    open(joinpath(outdir,stem*".csv"),"w") do io
        headers=vcat("frequency_Hz",["Julia_$(n)_$(column_label)_dB" for (n,_) in tables])
        println(io,join(headers,','))
        for i in eachindex(reference)
            values=vcat(reference[i],[t[i,6] for (_,t) in tables])
            println(io,join(values,','))
        end
    end
    save(joinpath(outdir,stem*".png"),fig)
    save(joinpath(outdir,stem*".pdf"),fig)
    write_named_rows(joinpath(outdir,metrics_name*".csv"),metrics)
    write_named_rows(joinpath(outdir,extrema_name*".csv"),extrema)
    return (;fig,metrics,extrema)
end

function write_named_rows(path, rows)
    isempty(rows) && return nothing
    open(path,"w") do io
        println(io,join(keys(first(rows)),','))
        for row in rows; println(io,join(values(row),',')); end
    end
    return path
end

"""Aperçu de la section et des couches suivant Z, depuis le maillage réel sauvegardé."""
function plot_prismatic_mesh(case_name="prismes_z")
    dir=joinpath(study_paths().meshes,case_name)
    mesh=deserialize(joinpath(dir,"mesh.jls"))
    wire=with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1)
        gmsh.open(joinpath(dir,"quarter_prism15.msh"))
        tags,raw,_=gmsh.model.mesh.getNodes()
        xyz=permutedims(reshape(raw,3,:)).*1000
        lookup=Dict(Int(t)=>i for (i,t) in enumerate(tags))
        segments=Point3f[]
        for (_,s) in gmsh.model.getEntities(2)
            types,_,connect=gmsh.model.mesh.getElements(2,s)
            for (kind,conn) in zip(types,connect)
                _,_,_,nn,_,primary=gmsh.model.mesh.getElementProperties(kind)
                for face in eachcol(reshape(Int.(conn),nn,:)),j in 1:primary
                    a=lookup[face[j]];b=lookup[face[mod1(j+1,primary)]]
                    push!(segments,Point3f(xyz[a,:]),Point3f(xyz[b,:]))
                end
            end
        end
        return segments
    end
    section=Point2f[]
    for tri in eachrow(mesh.section_tri),j in 1:3
        a,b=tri[j],tri[mod1(j+1,3)]
        push!(section,Point2f(mesh.section_xyz[a,1:2].*1000),Point2f(mesh.section_xyz[b,1:2].*1000))
    end
    fig=Figure(size=(1400,950))
    ax=Axis(fig[1,1],xlabel="X (mm)",ylabel="Y (mm)",aspect=DataAspect(),title="Section commune XY (triangles quadratiques)")
    linesegments!(ax,section;color=:navy,linewidth=0.35)
    ax3=Axis3(fig[1,2],xlabel="X (mm)",ylabel="Y (mm)",zlabel="Z (mm)",
        aspect=:data,azimuth=0.75,elevation=0.35,title="Quart balayage conforme suivant Z")
    linesegments!(ax3,wire;color=:navy,linewidth=0.35)
    Label(fig[0,:],"$(size(mesh.nodes,1)) nœuds • $(size(mesh.elements,1)) prismes quadratiques 15 nœuds";fontsize=22)
    save(joinpath(dir,"apercu_maillage.png"),fig;px_per_unit=1.5)
    save(joinpath(dir,"apercu_maillage.pdf"),fig)
    return fig
end

"""Aperçu du vrai maillage d'air et de sa position par rapport au solide."""
function plot_air_mesh(case_name="prismes_z",mode="closed";order=2)
    dir=air_directory(air_case(case_name;element_order=order),mode)
    air=deserialize(joinpath(dir,"mesh.jls"))
    solid=deserialize(joinpath(dirname(solid_case(case_name).mesh_file),"mesh.jls"))
    fig=Figure(size=(1500,1050),figure_padding=25)
    ax=Axis(fig[1,1],xlabel="X (mm)",ylabel="Y (mm)",aspect=DataAspect(),
        title="Plan de symétrie Z (air en bleu, contour solide en noir)")
    top=air.tri[air.boundary_groups.==3,1:3]
    mesh!(ax,Point2f.(eachrow(1000air.xyz[:,1:2])),
        [TriangleFace(t...) for t in eachrow(top)];color=(:lightskyblue,0.35))
    wire=Point2f[]
    for t in eachrow(top),j in 1:3
        push!(wire,Point2f(1000air.xyz[t[j],1:2]),Point2f(1000air.xyz[t[mod1(j+1,3)],1:2]))
    end
    linesegments!(ax,wire;color=(:steelblue,0.55),linewidth=0.35)
    edges=Dict{Tuple{Int,Int},Int}()
    for t in eachrow(solid.section_tri),j in 1:3
        edge=minmax(t[j],t[mod1(j+1,3)]);edges[edge]=get(edges,edge,0)+1
    end
    outline=Point2f[]
    for ((a,b),count) in edges
        count==1 || continue
        push!(outline,Point2f(1000solid.section_xyz[a,1:2]),Point2f(1000solid.section_xyz[b,1:2]))
    end
    linesegments!(ax,outline;color=:black,linewidth=1)
    ax3=Axis3(fig[1,2],xlabel="X (mm)",ylabel="Y (mm)",zlabel="Z (mm)",aspect=:data,
        azimuth=0.75,elevation=0.35,title="Interface fluide/solide Tet$(size(air.tet,2))")
    interface=air.tri[air.boundary_groups.==1,1:3]
    mesh!(ax3,Point3f.(eachrow(1000air.xyz)),[TriangleFace(t...) for t in eachrow(interface)];
        color=:lightskyblue)
    segments=Point3f[]
    for t in eachrow(interface),j in 1:3
        push!(segments,Point3f(1000air.xyz[t[j],:]),Point3f(1000air.xyz[t[mod1(j+1,3)],:]))
    end
    linesegments!(ax3,segments;color=(:steelblue,0.7),linewidth=0.2)
    ns,na=size(solid.nodes,1),size(air.xyz,1)
    ne=size(solid.elements,1)+size(air.tet,1)
    label=mode=="closed" ? "Cavité d’air fermée" : "Air ouvert domaine extérieur et PML"
    Label(fig[0,:],"$label $na nœuds / $(size(air.tet,1)) tétraèdres";fontsize=22)
    Label(fig[2,:],"Solide : $ns nœuds ; ensemble : $(ns+na) nœuds / $ne éléments\nMaillages indépendants : interface géométrique commune, nœuds non partagés\nPression $(order==2 ? "quadratique P2" : "linéaire P1") ; géométrie à facettes";fontsize=17,tellwidth=false,tellheight=false)
    rowsize!(fig.layout,0,45)
    rowsize!(fig.layout,1,820)
    rowsize!(fig.layout,2,75)
    rowgap!(fig.layout,20)
    resize_to_layout!(fig)
    path=joinpath(dir,"apercu_maillage.png")
    save(path,fig;px_per_unit=1.3)
    return path
end

"""Diagonalisation complète du petit modèle GBMS ; aucun mode ajouté ou retiré.
La mise à l'échelle de masse équilibre les coordonnées de face et internes.
"""
function gbms_spectral_model(r;nfixed=r.internal_modes)
    0<=nfixed<=r.internal_modes || throw(ArgumentError("Ordre intérieur indisponible"))
    idx=1:(2*r.boundary_modes_per_face+nfixed)
    K=r.Kr[idx,idx];M=r.Mr[idx,idx]
    all(>(0),diag(M)) || error("Masse réduite invalide")
    scale=1 ./sqrt.(diag(M))
    e=eigen(Symmetric(scale .*K .*transpose(scale)),Symmetric(scale .*M .*transpose(scale)))
    V=scale .*e.vectors;load=V'*r.fr[idx]
    pin=(transpose(r.cir[idx])*V)[:] .*load
    pout=(transpose(r.cor[idx])*V)[:] .*load
    return (;values=e.values,pin,pout,eta=r.loss_factor)
end

gbms_spectral_response(model,hz)=spectral_response(hz,model.values,model.pin,model.pout,model.eta)

"""Comparer ordres intérieurs et coupures au système complet, à maillage fixé.
Les ordres inférieurs sont des sous-projections de la même base sauvegardée.
"""
function scan_reduction_convergence(;case_name="prismes_z",paths=study_paths(),
        orders=(80,160,240,320,400,480,560,600,620,640),frequencies=20.:.5:2000.,outdir=paths.comparisons)
    cfg=solid_case(case_name;paths)
    current=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
    physical(r)=(;mesh=r.signature.mesh,K=r.signature.K,M=r.signature.M,
        operators=r.signature.operators,loss_factor=r.loss_factor)
    expected=physical(current)
    full=deserialize(joinpath(dirname(cfg.result_dir),"reference_complete","reference.jls"))
    full.signature==expected && full.nodes==current.nodes || error("Référence complète incompatible")
    records=Any[current]
    archive=joinpath(paths.results,case_name,"convergence_gbms")
    if isdir(archive)
        for dir in readdir(archive;join=true)
            file=joinpath(dir,"reduced.jls");isfile(file) || continue
            r=deserialize(file)
            r.method==:gbms_cb_lcc && physical(r)==expected && push!(records,r)
        end
    end
    groups=Dict{Tuple{Float64,Float64},Any}()
    for r in records
        key=(r.boundary_cutoff_Hz,Float64(r.signature.settings.mac))
        (!haskey(groups,key) || groups[key].internal_modes<r.internal_modes) && (groups[key]=r)
    end
    curves=NamedTuple[];metrics=NamedTuple[]
    for key in sort!(collect(keys(groups)))
        r=groups[key];previous=nothing;previous_dip=NaN
        levels=sort!(unique(filter(n->0<=n<=r.internal_modes,vcat(collect(orders),r.internal_modes))))
        for ni in levels
            model=gbms_spectral_model(r;nfixed=ni)
            predicted=[gbms_spectral_response(model,row[1]) for row in full.rows]
            delta=[predicted[j][3]-full.rows[j][6] for j in eachindex(full.rows)]
            phase=[mod(predicted[j][4]-full.rows[j][7]+180,360)-180 for j in eachindex(full.rows)]
            curve=[gbms_spectral_response(model,hz)[3] for hz in frequencies]
            near=950.:.05:1100.;near_db=[gbms_spectral_response(model,hz)[3] for hz in near]
            dip=argmin(near_db)
            change=isnothing(previous) ? NaN : maximum(abs.(curve-previous))
            dip_change=isnan(previous_dip) ? NaN : abs(near[dip]-previous_dip)
            worst=argmax(abs.(delta))
            metric=(;nodes=r.nodes,internal_modes=ni,boundary_modes_per_face=r.boundary_modes_per_face,
                cutoff_Hz=r.boundary_cutoff_Hz,mac_threshold=key[2],reference_points=length(full.rows),
                max_abs_error_dB=maximum(abs,delta),worst_frequency_Hz=full.rows[worst][1],
                rms_error_dB=sqrt(mean(abs2,delta)),max_abs_phase_error_deg=maximum(abs,phase),
                max_order_change_dB=change,dip_Hz=near[dip],dip_dB=near_db[dip],dip_change_Hz=dip_change)
            push!(metrics,metric);push!(curves,(;metric,frequency=collect(frequencies),db=curve))
            note("GBMS $(r.nodes) nœuds : I=$ni, B=$(r.boundary_modes_per_face)/face, coupure=$(r.boundary_cutoff_Hz) Hz ; écart complet=$(metric.max_abs_error_dB) dB ; creux=$(metric.dip_Hz) Hz")
            previous=curve;previous_dip=near[dip]
        end
    end
    mkpath(outdir);file=joinpath(outdir,"gbms_convergence_to_full_metrics.csv")
    open(file,"w") do io
        println(io,join(string.(propertynames(first(metrics))),','))
        for row in metrics;println(io,join(values(row),','));end
    end
    return (;metrics,curves,reference=full,file)
end


"""Tracer la convergence de réduction au même maillage, avec les points complets.
Les points complets ne sont pas interpolés en une fausse courbe de référence.
"""
function plot_reduction_convergence(result=scan_reduction_convergence();
        case_name="prismes_z",cutoff=3000.,orders=(160,320,480,560,640),outdir=study_paths().comparisons)
    curves=filter(c->c.metric.cutoff_Hz==cutoff && c.metric.internal_modes in orders,result.curves)
    isempty(curves) && error("Aucun ordre disponible pour ce tracé")
    sort!(curves;by=c->c.metric.internal_modes)
    nodes=first(curves).metric.nodes
    fig=Figure(size=(1350,1000))
    Label(fig[0,:],"Transmission quart guidé (Maillage prismes avec $nodes nœuds)";fontsize=23)
    ax=Axis(fig[1,1];xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",title="Même maillage et mêmes conditions (enrichissement GBMS)")
    zoom=Axis(fig[1,2];xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",title="Creux vers 1 025 Hz")
    err=Axis(fig[2,:];xlabel="Fréquence (Hz)",ylabel="GBMS − modèle complet (dB)",title="Écart sur les fréquences complètes résolues sans troncature")
    colors=(:black,:darkorange,:seagreen,:purple,:firebrick,:darkcyan)
    reference=result.reference.rows
    cfg=solid_case(case_name);r=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
    r.nodes==nodes && r.boundary_cutoff_Hz==cutoff || error("Modèle courant incompatible avec le tracé demandé")
    for (j,c) in enumerate(curves)
        color=colors[mod1(j,length(colors))]
        label="$(c.metric.internal_modes) modes intérieurs + 2 × $(c.metric.boundary_modes_per_face) modes de face"
        for a in (ax,zoom)
            lines!(a,c.frequency,c.db;color,linewidth=1.5,label)
        end
        # Les fréquences de référence comprennent des demi-hertz près du creux :
        # lire le modèle réduit à ces fréquences exactes, sans interpolation.
        model=gbms_spectral_model(r;nfixed=c.metric.internal_modes)
        delta=[gbms_spectral_response(model,row[1])[3]-row[6] for row in reference]
        scatter!(err,first.(reference),delta;color,markersize=7,label="$(c.metric.internal_modes) modes intérieurs")
    end
    for a in (ax,zoom)
        scatter!(a,first.(reference),[row[6] for row in reference];color=:black,marker=:cross,markersize=12,label="Modèle complet : $(length(reference)) fréquences")
    end
    xlims!(ax,20,2000);xlims!(zoom,1018,1033);ylims!(zoom,-125,-80)
    xlims!(err,20,2000);hlines!(err,[-0.2,0.2];color=:gray,linestyle=:dash)
    axislegend(ax;position=:lb,labelsize=12)
    axislegend(err;position=:rt,labelsize=12)
    mkpath(outdir)
    file=joinpath(outdir,"gbms_convergence_modele_complet.png")
    save(file,fig;px_per_unit=1.5)
    return (;fig,file)
end

"""Comparer les trois cas sur exactement la même grille et le même solide."""
function plot_three_cases(;case_name="ansys125_conforme",paths=study_paths(),variant=:auto)
    cfg=solid_case(case_name);acfg=air_case(case_name)
    r=deserialize(joinpath(cfg.result_dir,"reduced.jls"))
    verified=[verified_air_directory(cfg,acfg,mode;required=false) for mode in ("closed","open")]
    corrected=variant!=:initial && all(!isnothing,verified)
    if !corrected && variant!=:initial
        for mode in ("closed","open")
            model=deserialize(joinpath(air_directory(acfg,mode),"coupled_reduced.jls"))
            hasproperty(model,:coupling_signature) || error("Ancienne FRF FSI sans raccord nodal vérifié : lancer reparer_fsi")
            require_fsi_numbering(model.coupling_signature.physical)
        end
    end
    variant==:corrected && !corrected && error("Valider les deux cas couplés avant comparaison")
    response_dirs=corrected ? verified : [air_directory(acfg,mode) for mode in ("closed","open")]
    files=[joinpath(cfg.result_dir,"transfer.csv"),joinpath(response_dirs[1],"transfer.csv"),joinpath(response_dirs[2],"transfer.csv")]
    tables=read_transfer.(files)
    all(t->size(t)==size(tables[1]) && t[:,1]==tables[1][:,1],tables) || error("Grilles de fréquence différentes")
    all(t->all(isfinite,t),tables) || error("Réponse non finie")
    meshes=[deserialize(joinpath(air_directory(acfg,mode),"mesh.jls")) for mode in ("closed","open")]
    airnodes=[size(m.xyz,1) for m in meshes]
    totalnodes=[r.nodes+airnodes[i]-(hasproperty(m,:fsi_global) ? length(m.fsi_global) : 0) for (i,m) in enumerate(meshes)]
    labels=["Sans air (GBMS initiale, $(r.nodes) nœuds solides)",
        "Air fermé ($(totalnodes[1]) nœuds au total)",
        "Air ouvert ($(totalnodes[2]) nœuds au total)"]
    fig=Figure(size=(1300,780),fontsize=18,figure_padding=30)
    Label(fig[0,1],"Transmission quart guidé (maillage prismes avec $(r.nodes) nœuds solides)";fontsize=21,font=:bold,tellwidth=false)
    ax=Axis(fig[1,1],xlabel="Fréquence (Hz)",ylabel="Transmission (dB)",
        width=Relative(1.0),height=Relative(1.0),aspect=nothing)
    for (table,label,color) in zip(tables,labels,(:black,:dodgerblue3,:darkorange2))
        lines!(ax,table[:,1],table[:,6];label,color,linewidth=2)
    end
    hlines!(ax,[0.];color=(:gray,.5),linestyle=:dash)
    Legend(fig[2,1],ax;orientation=:horizontal,labelsize=15,framevisible=false,tellwidth=false)
    xlims!(ax,first(tables[1][:,1]),last(tables[1][:,1]))
    Label(fig[3,1],"GBMS (Craig–Bampton et L-CC) · pression quadratique · mêmes conditions de guidage",fontsize=14,tellwidth=false)
    colsize!(fig.layout,1,Relative(1.0))
    out=joinpath(paths.comparisons,case_name);mkpath(out)
    base=joinpath(out,"transmission_trois_cas"*(corrected ? "_corrige" : ""))
    save(base*".png",fig);save(base*".pdf",fig)
    open(base*".csv","w") do io
        println(io,"frequency_Hz,without_air_dB,closed_air_dB,open_air_dB")
        for i in axes(tables[1],1)
            println(io,join((tables[1][i,1],tables[1][i,6],tables[2][i,6],tables[3][i,6]),','))
        end
    end
    open(joinpath(out,"maillages_et_parametres.txt"),"w") do io
        println(io,"Solide commun : $(r.nodes) nœuds, $(deserialize(joinpath(cfg.cache_dir,"operators.jls")).elements) prismes Pri15")
        for (i,mode) in enumerate(("closed","open"))
            mesh=deserialize(joinpath(air_directory(acfg,mode),"mesh.jls"))
            np=hasproperty(mesh,:prisms) ? size(mesh.prisms,1) : 0
            println(io,"$mode : $(airnodes[i]) nœuds fluides, $np Pri15, $(size(mesh.tet,1)) Tet10 ; $(totalnodes[i]) nœuds uniques combinés")
        end
        println(io,"Les CSV de chaque cas contiennent aussi les accélérations complexes et la phase.")
        println(io,"coupled_correction=$corrected ; air results: $(join(response_dirs," ; "))")
        println(io,"La validation couplée concerne les deux cas avec air. Le sans-air conserve sa GBMS initiale sur ce maillage.")
        println(io,"Le contrôle QZ/LU valide la résolution réduite. La convergence vers le modèle physique complet est distincte ; voir les métadonnées de chaque cas.")
    end
    note("Comparaison des trois cas : $base.png")
    return base*".png"
end


"""Contrôle du modèle corrigé contre toutes les références physiques calculées.
Les points complets ne sont pas interpolés. Le tracé distingue les références
indépendantes des champs utilisés pour construire les compléments.
"""
function plot_coupled_validation(;case_name="ansys125_conforme",mode="open",paths=study_paths())
    acfg=air_case(case_name;paths);dir=air_directory(acfg,mode);corrected=joinpath(dir,"corrige")
    verified_air_directory(solid_case(case_name;paths),acfg,mode)
    initial=read_transfer(joinpath(dir,"transfer.csv"));now=read_transfer(joinpath(corrected,"transfer.csv"))
    status=deserialize(joinpath(corrected,"validation.jls"));model=deserialize(joinpath(corrected,"model.jls"))
    status.signature==model.signature || error("Validation du modèle périmée")
    refs=deserialize(joinpath(dir,"reference_complete","reference.jls"))
    rows=readlines(joinpath(corrected,"validation.csv"))[2:end]
    values=[split(row,',') for row in rows if !isempty(strip(row))]
    f=parse.(Float64,getindex.(values,1));err=parse.(Float64,getindex.(values,5))
    holdout=findall(r->r[2]=="independent",values);training=findall(r->r[2]=="enrichment",values)
    fig=Figure(size=(1300,900),fontsize=17,figure_padding=28)
    name=mode=="open" ? "air ouvert" : "cavité fermée"
    Label(fig[0,1],"Transmission quart guidé ($name, maillage prismes avec $(model.r.nodes) nœuds solides)";fontsize=20,tellwidth=false)
    ax=Axis(fig[1,1],xlabel="Fréquence (Hz)",ylabel="Transmission (dB)")
    lines!(ax,initial[:,1],initial[:,6];color=:gray55,linestyle=:dash,linewidth=1.8,label="Réduction initiale")
    lines!(ax,now[:,1],now[:,6];color=:dodgerblue3,linewidth=2,label="GBMS et pression corrigées")
    !isempty(training) && scatter!(ax,f[training],parse.(Float64,[values[i][3] for i in training]);color=:darkorange2,marker=:circle,markersize=8,label="Complet (champs d’enrichissement)")
    !isempty(holdout) && scatter!(ax,f[holdout],parse.(Float64,[values[i][3] for i in holdout]);color=:black,marker=:cross,markersize=12,label="Complet (références indépendantes)")
    axislegend(ax;position=:lb,labelsize=13)
    er=Axis(fig[2,1],xlabel="Fréquence (Hz)",ylabel="Corrigé − complet (dB)")
    scatter!(er,f[training],err[training];color=:darkorange2,markersize=8)
    scatter!(er,f[holdout],err[holdout];color=:black,marker=:cross,markersize=12)
    hlines!(er,[-status.tolerance_db,status.tolerance_db];color=:gray,linestyle=:dash)
    hlines!(er,[0.];color=(:gray,.5));linkxaxes!(ax,er);rowsize!(fig.layout,2,Relative(.24))
    text=status.passed ? "Contrôles indépendants satisfaits" : "Validation non acquise"
    Label(fig[3,1],"$text ($(status.independent_points) fréquences indépendantes, tolérance $(status.tolerance_db) dB)";fontsize=13,tellwidth=false)
    xlims!(ax,20,2000);xlims!(er,20,2000)
    out=joinpath(paths.comparisons,case_name);mkpath(out);base=joinpath(out,"fiabilisation_"*mode)
    save(base*".png",fig);save(base*".pdf",fig)
    cp(joinpath(corrected,"validation.csv"),base*"_references.csv";force=true)
    open(base*"_courbes.csv","w") do io
        println(io,"frequency_Hz,initial_dB,corrected_dB")
        for i in axes(now,1);println(io,join((now[i,1],initial[i,6],now[i,6]),','));end
    end
    note("Validation couplée : $base.png")
    return base*".png"
end
