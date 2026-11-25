# Maillages du quart et du modèle complet : prismes quadratiques 15 nœuds suivant Z.
using Gmsh: gmsh
using HomoLib: acoustic_reference, acoustic_coordinates
using SHA
include(joinpath(@__DIR__,"parametres.jl"))

"""Importer le quart fourni ou préparer l'ancien STEP complet.

Pour b3d_quart, seul le repère change : rotation de pi autour de Y,
centrée sur Z=-36,5 mm. Aucune fusion, prolongation de plaque ou découpe
volumique n'est appliquée aux neuf volumes fournis par l'utilisateur.
"""
function import_solid_quarter(step_path;input_is_quarter=false)
    occ=gmsh.model.occ
    # Demander explicitement les mètres, y compris pour les assemblages
    # STEP contenant plusieurs contextes d'unités.
    gmsh.option.setString("Geometry.OCCTargetUnit",input_is_quarter ? "M" : "MM")
    vols=occ.importShapes(step_path)
    occ.synchronize()
    if input_is_quarter
        quarter=[(d,t) for (d,t) in vols if d==3]
        isempty(quarter) && error("STEP du quart sans volume solide")
        b=gmsh.model.getBoundingBox(-1,-1)
        expected=(-0.0667,-0.108,-0.0365,0.0,0.058,0.0155)
        maximum(abs.(collect(b).-collect(expected)))<2e-6 ||
            error("Repère ou dimensions inattendus du nouveau quart : $b")
        occ.rotate(quarter,0.0,0.0,-0.0365,0.0,1.0,0.0,pi)
        occ.synchronize()
        return quarter
    end
    # Ancien fichier complet : conserver exactement la préparation en mm.
    bottom=[(d,t) for (d,t) in vols if d==3 && occ.getCenterOfMass(d,t)[2]<-100]
    length(bottom)==1 || error("Plaque inférieure non identifiée")
    occ.remove(bottom,true)
    plate=occ.addBox(-66.7,-108.0,-88.5,133.4,8.1,104.0)
    fused,_=occ.fuse([(3,plate)],setdiff(vols,bottom))
    box=occ.addBox(0.0,-109.0,-89.5,67.7,168.0,53.0)
    quarter,_=occ.intersect(fused,[(3,box)])
    occ.dilate(quarter,0.0,0.0,0.0,0.001,0.001,0.001)
    occ.synchronize()
    length(quarter)==1 || error("Quart déconnecté")
    return quarter
end

"""Spécimen entier du STEP original, avec le raccord de plaque autorisé.

Le modèle entier est importé directement : aucun miroir ni plan de coupe.
La plaque inférieure est prolongée de 0,1 mm pour toucher le cœur.
"""
function import_solid_full(step_path)
    occ=gmsh.model.occ
    gmsh.option.setString("Geometry.OCCTargetUnit","M")
    volumes=occ.importShapes(step_path)
    occ.synchronize()
    bottom=[(d,t) for (d,t) in volumes if d==3 && occ.getCenterOfMass(d,t)[2]<-0.100]
    length(bottom)==1 || error("Plaque inférieure du modèle complet non identifiée")
    occ.remove(bottom,true)
    plate=occ.addBox(-0.0667,-0.108,-0.0885,0.1334,0.0081,0.104)
    volumes,_=occ.fuse([(3,plate)],setdiff(volumes,bottom))
    occ.synchronize()
    length(volumes)==1 || error("Le modèle complet doit former un solide connecté")
    return volumes
end

function air_bounds(mode;full_model=false,input_is_quarter=false)
    if full_model
        return mode=="closed" ? ([-0.0667,-0.0999,-0.0885],[0.0667,0.050,0.0155]) :
            ([-0.2467,-0.288,-0.2685],[0.2467,0.238,0.1955])
    end
    return mode=="closed" ? ([0.0,input_is_quarter ? -0.100 : -0.0999,-0.0885],[0.0667,0.050,-0.0365]) :
        ([0.0,-0.288,-0.2685],[0.2467,0.238,-0.0365])
end

function prism_section(step_path,h_xy;input_is_quarter=false,full_model=false)
    occ=gmsh.model.occ
    gmsh.model.add("labyrinth_section")
    quarter=full_model ? import_solid_full(step_path) : import_solid_quarter(step_path;input_is_quarter)
    cad_volume=sum(occ.getMass(d,t) for (d,t) in quarter)
    cad_region_volumes=Dict(Int(t)=>occ.getMass(d,t) for (d,t) in quarter)
    core=Tuple{Int,Int}[]; plates=Tuple{Int,Int}[]
    core_regions=Int[];plate_regions=Int[]
    for volume in quarter
        for (d,t) in gmsh.model.getBoundary([volume],false,false,false)
            b=gmsh.model.getBoundingBox(d,t)
            abs(b[6]-b[3])<1e-6 || continue
            z=(b[3]+b[6])/2
            if abs(z+0.073)<1e-6
                push!(core,(d,t));push!(core_regions,volume[2])
            elseif abs(z+0.0885)<1e-6
                push!(plates,(d,t));push!(plate_regions,volume[2])
            end
        end
    end
    !isempty(core) && length(plates)==2 || error("Profondeurs du STEP inattendues")
    cs=occ.copy(core); ps=occ.copy(plates)
    occ.remove(quarter,true)
    occ.translate(ps,0.0,0.0,0.0155)
    sections,mapping=occ.fragment(cs,ps)
    occ.synchronize()
    source_regions=vcat(core_regions,plate_regions)
    region_by_surface=Dict{Int,Int}()
    for (source,fragments) in zip(source_regions,mapping),(dim,tag) in fragments
        dim==2 || continue
        previous=get(region_by_surface,tag,source)
        previous==source || error("Les volumes du STEP se chevauchent dans la section : $previous / $source")
        region_by_surface[tag]=source
    end
    gmsh.option.setNumber("Mesh.MeshSizeMin",h_xy)
    gmsh.option.setNumber("Mesh.MeshSizeMax",h_xy)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature",12)
    gmsh.option.setNumber("Mesh.Algorithm",6)
    gmsh.model.mesh.setSize(gmsh.model.getEntities(0),h_xy)
    gmsh.model.mesh.generate(2)
    tags,coords,_=gmsh.model.mesh.getNodes()
    xyz=permutedims(reshape(coords,3,:))
    lookup=Dict(Int(t)=>i for (i,t) in enumerate(tags))
    triangles=NTuple{3,Int}[]; plate_triangle=Bool[];triangle_regions=Int[]
    for (d,t) in sections
        d==2 || continue
        b=gmsh.model.getBoundingBox(d,t)
        isplate=b[5]<-0.0999+1e-6 || b[2]>0.050-1e-6
        tt,_,cc=gmsh.model.mesh.getElements(2,t)
        k=only(findall(==(2),tt))
        for raw in eachcol(reshape(Int.(cc[k]),3,:))
            a,b,c=(lookup[n] for n in raw)
            det=(xyz[b,1]-xyz[a,1])*(xyz[c,2]-xyz[a,2])-(xyz[b,2]-xyz[a,2])*(xyz[c,1]-xyz[a,1])
            abs(det)>1e-18 || error("Triangle de section dégénéré")
            push!(triangles,det>0 ? (a,b,c) : (a,c,b))
            push!(plate_triangle,isplate)
            push!(triangle_regions,region_by_surface[t])
        end
    end
    used=sort!(unique(collect(Iterators.flatten(triangles))))
    compact=Dict(n=>i for (i,n) in enumerate(used))
    tri=[compact[triangles[e][j]] for e in eachindex(triangles),j in 1:3]
    return (;xyz=xyz[used,:],tri,plate_triangle,triangle_regions,cad_volume,cad_region_volumes)
end

"""Balayage conforme de deux profondeurs, comme les câbles mais sans torsion."""
function swept_prism6(section,n_core,n_plate;full_model=false)
    base=section.xyz; tri=section.tri
    nb=size(base,1)
    plate_nodes=sort!(unique(vec(tri[section.plate_triangle,:])))
    np=length(plate_nodes)
    np_index=Dict(n=>i for (i,n) in enumerate(plate_nodes))
    xyz=zeros(nb*(n_core+1)+np*n_plate*(full_model ? 2 : 1),3)
    for k in 0:n_core, n in 1:nb
        row=k*nb+n
        xyz[row,:]=[base[n,1],base[n,2],-0.073+k*(full_model ? 0.073 : 0.0365)/n_core]
    end
    for k in 1:n_plate, (j,n) in enumerate(plate_nodes)
        xyz[nb*(n_core+1)+(k-1)*np+j,:]=[base[n,1],base[n,2],-0.073-k*0.0155/n_plate]
    end
    el=zeros(Int,n_core*size(tri,1)+n_plate*count(section.plate_triangle)*(full_model ? 2 : 1),6)
    row=0
    for k in 0:n_core-1, t in eachrow(tri)
        row+=1
        el[row,:]=vcat(collect(t).+k*nb,collect(t).+(k+1)*nb)
    end
    below(n,k)=k==0 ? n : nb*(n_core+1)+(k-1)*np+np_index[n]
    for k in 1:n_plate, e in findall(section.plate_triangle)
        t=view(tri,e,:);row+=1
        el[row,:]=[below(t[1],k),below(t[2],k),below(t[3],k),below(t[1],k-1),below(t[2],k-1),below(t[3],k-1)]
    end
    if full_model
        above(n,k)=k==0 ? n_core*nb+n : nb*(n_core+1)+np*n_plate+(k-1)*np+np_index[n]
        for k in 1:n_plate,(j,n) in enumerate(plate_nodes)
            xyz[above(n,k),:]=[base[n,1],base[n,2],k*0.0155/n_plate]
        end
        for k in 1:n_plate,e in findall(section.plate_triangle)
            t=view(tri,e,:);row+=1
            el[row,:]=[above(t[1],k-1),above(t[2],k-1),above(t[3],k-1),above(t[1],k),above(t[2],k),above(t[3],k)]
        end
    end
    return xyz,el
end

function prism15_from_linear(xyz,el)
    _,_,_,_,ref,_=gmsh.model.mesh.getElementProperties(18)
    refs=permutedims(reshape(ref,3,:))
    edges=Tuple{Int,Int}[]
    for j in 7:15
        candidates=[(a,b) for a in 1:5 for b in a+1:6 if norm((refs[a,:]+refs[b,:])/2-refs[j,:])<1e-12]
        push!(edges,only(candidates))
    end
    points=[Tuple(xyz[i,:]) for i in axes(xyz,1)]
    edge_nodes=Dict{Tuple{Int,Int},Int}()
    out=zeros(Int,size(el,1),15);out[:,1:6]=el
    for e in axes(el,1), (j,(a,b)) in enumerate(edges)
        na,nb=el[e,a],el[e,b]
        key=minmax(na,nb)
        mid=get!(edge_nodes,key) do
            push!(points,Tuple((xyz[na,:]+xyz[nb,:])/2))
            length(points)
        end
        out[e,6+j]=mid
    end
    return [points[i][j] for i in eachindex(points),j in 1:3],out,edge_nodes
end

function prism_boundary(el)
    faces=Dict{Tuple,Tuple{Tuple,Int}}()
    patterns=((1,3,2),(4,5,6),(1,2,5,4),(2,3,6,5),(3,1,4,6))
    for e in eachrow(el), p in patterns
        face=Tuple(e[i] for i in p)
        key=Tuple(sort(collect(face)))
        old=get(faces,key,(face,0))
        faces[key]=(old[1],old[2]+1)
        old[2]<2 || error("Face non-manifold")
    end
    return [face for (face,count) in values(faces) if count==1]
end

function mesh_prismatic_z(;step_path=study_paths().step_file,input_is_quarter=false,full_model=false,outdir,
        h_xy=0.0015,n_core=4,n_plate=2,max_nodes=128000,max_elements=128000)
    output=joinpath(outdir,full_model ? "full_prism15.msh" : "quarter_prism15.msh")
    isfile(output) && error("Maillage existant : choisir un nouveau dossier")
    mkpath(outdir)
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",2)
        section=prism_section(step_path,h_xy;input_is_quarter,full_model)
        gmsh.write(joinpath(outdir,"section_xy.msh"))
        xyz,linear=swept_prism6(section,n_core,n_plate;full_model)
        element_regions=vcat(repeat(section.triangle_regions,n_core),
            repeat(section.triangle_regions[section.plate_triangle],n_plate*(full_model ? 2 : 1)))
        xyz,el,edge_nodes=prism15_from_linear(xyz,linear)
        N,E=size(xyz,1),size(el,1)
        note("Budget quadratique : $N nœuds, $E prismes ; plafonds $max_nodes/$max_elements")
        write(joinpath(outdir,"mesh_info.txt"),"nodes=$N\nelements=$E\nelement_type=Pri15\nh_xy_m=$h_xy\ncore_layers=$n_core\nplate_extension_layers=$n_plate\nsection_nodes=$(size(section.xyz,1))\nsection_triangles=$(size(section.tri,1))\n")
        N<=max_nodes && E<=max_elements || error("Budget dépassé : section sauvegardée ; ajuster h_xy/n_core/n_plate")
        boundary=prism_boundary(linear)
        parent=collect(1:N)
        root(n)=begin
            while parent[n]!=n;parent[n]=parent[parent[n]];n=parent[n];end
            n
        end
        for e in eachrow(el), n in e[2:end];parent[root(n)]=root(e[1]);end
        length(unique(root(n) for n in 1:N))==1 || error("Maillage déconnecté")
        gmsh.clear();gmsh.model.add("labyrinth_prism15_z")
        names=full_model ? ("INPUT_FACE","OUTPUT_FACE","FREE_SURFACE") : ("INPUT_FACE","OUTPUT_FACE","SYM_X","SYM_Z","FREE_SURFACE")
        for t in eachindex(names);gmsh.model.addDiscreteEntity(2,t);end
        gmsh.model.addDiscreteEntity(3,1,collect(eachindex(names)))
        gmsh.model.mesh.addNodes(3,1,collect(1:N),vec(permutedims(xyz)))
        gmsh.model.mesh.addElementsByType(1,18,collect(1:E),vec(permutedims(el)))
        groups=Dict((t,kind)=>Int[] for t in eachindex(names) for kind in (9,16))
        for face in boundary
            ids=collect(face)
            t=all(abs(xyz[n,2]+0.108)<1e-9 for n in ids) ? 1 :
              all(abs(xyz[n,2]-0.058)<1e-9 for n in ids) ? 2 : full_model ? 3 :
              all(abs(xyz[n,1])<1e-9 for n in ids) ? 3 :
              all(abs(xyz[n,3]+0.0365)<1e-9 for n in ids) ? 4 : 5
            mid=[edge_nodes[minmax(ids[j],ids[mod1(j+1,length(ids))])] for j in eachindex(ids)]
            append!(groups[(t,length(ids)==3 ? 9 : 16)],vcat(ids,mid))
        end
        offset=E
        for t in eachindex(names)
            for (kind,nn) in ((9,6),(16,8))
                conn=groups[(t,kind)];nf=length(conn)÷nn
                isempty(conn) || gmsh.model.mesh.addElementsByType(t,kind,collect(offset+1:offset+nf),conn)
                offset+=nf
            end
            pg=gmsh.model.addPhysicalGroup(2,[t])
            gmsh.model.setPhysicalName(2,pg,names[t])
        end
        pg=gmsh.model.addPhysicalGroup(3,[1]);gmsh.model.setPhysicalName(3,pg,"LABYRINTH_SOLID")
        _,detj,_=gmsh.model.mesh.getJacobians(18,[1/3,1/3,0.0])
        minimum(detj)>0 || error("Jacobien non positif")
        volume=sum(detj)
        relative_volume_error=abs(volume/section.cad_volume-1)
        relative_volume_error<0.005 || error("Volume du maillage incohérent avec le STEP")
        gmsh.option.setNumber("Mesh.MshFileVersion",2.2)
        gmsh.write(output)
        checkpoint(joinpath(outdir,"mesh.jls"),(;nodes=xyz,elements=el,element_type=:Pri15,
            section_xyz=section.xyz,section_tri=section.tri,volume,cad_volume=section.cad_volume,
            h_xy,n_core,n_plate,relative_volume_error,input_is_quarter,full_model,element_regions,
            cad_region_volumes=section.cad_region_volumes,
            source_step=abspath(step_path),source_step_sha256=bytes2hex(open(sha256,step_path))))
        write(joinpath(outdir,"nodes.txt"),string(N))
        note("Maillage conforme : $N nœuds / $E prismes quadratiques ; volume=$volume m³")
        return (;nodes=xyz,elements=el,element_type=:Pri15,volume,outdir)
    end
end

function gmsh_export_mesh_data(mesh_file,volume_type,node_count)
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1)
        gmsh.open(mesh_file)
        tags,coords,_=gmsh.model.mesh.getNodes()
        xyz=permutedims(reshape(coords,3,:))
        node_map=Dict(Int(tag)=>i for (i,tag) in enumerate(tags))
        volume_types,_,volume_connectivity=gmsh.model.mesh.getElements(3)
        volume_types==[volume_type] || error("Type volumique inattendu dans $mesh_file")
        elements=map(tag->node_map[tag],
            permutedims(reshape(Int.(only(volume_connectivity)),node_count,:)))
        surfaces=Tuple{String,Vector{Tuple{Int32,Matrix{Int}}}}[]
        for (dim,physical_tag) in gmsh.model.getPhysicalGroups()
            dim==2 || continue
            name=gmsh.model.getPhysicalName(dim,physical_tag)
            surface_elements=Tuple{Int32,Matrix{Int}}[]
            for entity in gmsh.model.getEntitiesForPhysicalGroup(dim,physical_tag)
                types,_,connectivity=gmsh.model.mesh.getElements(dim,entity)
                for i in eachindex(types)
                    nodes_per_element=types[i]==9 ? 6 : types[i]==16 ? 8 :
                        error("Type de surface inattendu dans $mesh_file")
                    conn=permutedims(reshape(Int.(connectivity[i]),nodes_per_element,:))
                    push!(surface_elements,(types[i],map(tag->node_map[tag],conn)))
                end
            end
            if name=="SYM_X" && volume_type==18
                patches=Dict{Tuple{Float64,Float64},Vector{Tuple{Int32,Matrix{Int}}}}()
                for (element_type,connectivity) in surface_elements
                    element_type==16 || error("SYM_X solide doit être maillé en quadrangles Pri15")
                    for row in axes(connectivity,1)
                        ids=view(connectivity,row,:)
                        maximum(abs(xyz[id,1]) for id in ids)<1e-9 ||
                            error("La surface SYM_X contient un élément hors du plan X=0")
                        profile_y=sort!(unique(round.(xyz[view(connectivity,row,1:4),2];digits=12)))
                        length(profile_y)==2 || error("Panneau SYM_X sans segment de profil unique")
                        key=(profile_y[1],profile_y[2])
                        rows=get!(patches,key) do
                            Tuple{Int32,Matrix{Int}}[]
                        end
                        push!(rows,(element_type,reshape(copy(connectivity[row,:]),1,:)))
                    end
                end
                isempty(patches) && error("La surface SYM_X ne contient aucun panneau")
                intervals=sort!(collect(keys(patches)))
                used=falses(length(intervals))
                components=Tuple{Tuple{Float64,Float64},Vector{Tuple{Int32,Matrix{Int}}}}[]
                for first_interval in eachindex(intervals)
                    used[first_interval] && continue
                    stack=[first_interval]
                    used[first_interval]=true
                    component=Tuple{Int32,Matrix{Int}}[]
                    component_keys=Tuple{Float64,Float64}[]
                    while !isempty(stack)
                        current=pop!(stack)
                        key=intervals[current]
                        push!(component_keys,key)
                        append!(component,patches[key])
                        for candidate in eachindex(intervals)
                            used[candidate] && continue
                            other=intervals[candidate]
                            adjacent_y=abs(key[2]-other[1])<1e-9 || abs(other[2]-key[1])<1e-9
                            if adjacent_y
                                used[candidate]=true
                                push!(stack,candidate)
                            end
                        end
                    end
                    bounds=(minimum(key[1] for key in component_keys),
                        maximum(key[2] for key in component_keys))
                    push!(components,(bounds,component))
                end
                sort!(components;by=first)
                for (index,(_,component)) in enumerate(components)
                    push!(surfaces,("SYM_X_PATCH_$(lpad(index,2,'0'))",component))
                end
            else
                push!(surfaces,(name,surface_elements))
            end
        end
        return (;xyz,elements,surfaces)
    end
end

"""Un groupe physique par portion de face CAO, sans modifier le maillage.

Les sommets des facettes identifient leur face dans le STEP. Le test du
centre départage seulement les supports coplanaires qui se recouvrent.
On conserve les catégories de conditions limites (FSI, symétrie, etc.).
Les nœuds milieux, placés sur les cordes du maillage, ne servent pas au
rattachement géométrique. Le résultat est mis en cache dans mesh.jls ;
il est invalidé si le STEP ou le fichier de maillage change.
"""
function partition_ansys_surfaces(data,mesh_file;step_path=nothing,input_is_quarter=nothing,full_model=nothing,mode="solid")
    metadata=joinpath(dirname(mesh_file),"mesh.jls")
    original=deserialize(metadata)
    if isnothing(step_path)
        recorded=hasproperty(original,:source_step) ? original.source_step : study_paths().step_file
        local_step=joinpath(study_paths().study_dir,"donnees",basename(recorded))
        step_path=isfile(local_step) ? local_step : recorded
    end
    isnothing(input_is_quarter) && (input_is_quarter=hasproperty(original,:input_is_quarter) && original.input_is_quarter)
    isnothing(full_model) && (full_model=hasproperty(original,:full_model) && original.full_model)
    mesh_sha256=bytes2hex(open(sha256,mesh_file));step_sha256=bytes2hex(open(sha256,step_path))
    if hasproperty(original,:ansys_face_groups)
        cached=original.ansys_face_groups
        if cached.mesh_sha256==mesh_sha256 && cached.step_sha256==step_sha256 &&
                cached.mode==mode && cached.input_is_quarter==input_is_quarter &&
                (hasproperty(cached,:full_model) && cached.full_model)==full_model
            return (;data...,surfaces=cached.groups)
        end
    end
    mode in ("solid","closed","open") || throw(ArgumentError("Domaine CAO inconnu : $mode"))
    facets=Tuple{String,Int32,Vector{Int}}[]
    for (name,chunks) in data.surfaces,(typ,conn) in chunks,row in axes(conn,1)
        push!(facets,(name,typ,collect(view(conn,row,:))))
    end
    nf=length(facets);nf>0 || error("Facettes de frontière absentes")
    corners=[ids[1:(typ==9 ? 3 : 4)] for (_,typ,ids) in facets]
    lower=[minimum(data.xyz[ids,j]) for ids in corners,j in 1:3]
    upper=[maximum(data.xyz[ids,j]) for ids in corners,j in 1:3]
    centers=[sum(data.xyz[ids,j])/length(ids) for ids in corners,j in 1:3]
    groups=with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1)
        gmsh.model.add("ansys_cad_faces_"*mode)
        occ=gmsh.model.occ
        volumes=if full_model
            import_solid_full(step_path)
        elseif input_is_quarter
            import_solid_quarter(step_path;input_is_quarter)
        else
            # Même géométrie que le quart historique de b3d.step, en mètres
            # pour conserver plans/cylindres pendant le seul repérage des faces.
            source=import_solid_full(step_path)
            box=occ.addBox(0.0,-0.109,-0.0895,0.0677,0.168,0.053)
            result,_=occ.intersect(source,[(3,box)])
            occ.synchronize()
            result
        end
        if mode!="solid"
            lo,hi=air_bounds(mode;full_model,input_is_quarter)
            box=occ.addBox(lo...,(hi-lo)...)
            volumes,_=occ.cut([(3,box)],volumes)
            occ.synchronize()
        end
        cad_faces=sort!(unique(t for (d,t) in gmsh.model.getBoundary(volumes,true,false,false) if d==2))
        candidates=[Tuple{Float64,Int}[] for _ in 1:nf]
        tolerance=1e-7 # m ; sommets CAO exacts, pas une recherche de proximité arbitraire.
        for face in cad_faces
            bounds=gmsh.model.getBoundingBox(2,face)
            selected=findall(i->all(lower[i,j]>=bounds[j]-tolerance &&
                upper[i,j]<=bounds[j+3]+tolerance for j in 1:3),1:nf)
            isempty(selected) && continue
            points=[data.xyz[node,j] for i in selected for node in corners[i] for j in 1:3]
            projected,_=gmsh.model.getClosestPoint(2,face,points)
            offset=0
            for i in selected
                distance=maximum(sqrt(sum((points[offset+3*(k-1)+j]-projected[offset+3*(k-1)+j])^2
                    for j in 1:3)) for k in eachindex(corners[i]))
                offset+=3*length(corners[i])
                distance<=tolerance && push!(candidates[i],(distance,face))
            end
        end
        assigned=zeros(Int,nf)
        for i in 1:nf
            choices=candidates[i]
            if length(choices)==1
                assigned[i]=only(choices)[2]
                continue
            end
            isempty(choices) && error("Aucune face CAO pour la facette $i ($mode)")
            valid=[face for (_,face) in choices if gmsh.model.isInside(2,face,collect(view(centers,i,:)))==1]
            if isempty(valid)
                votes=[sum(gmsh.model.isInside(2,face,collect(view(data.xyz,n,:))) for n in corners[i])
                    for (_,face) in choices]
                best=maximum(votes)
                best>0 && (valid=[choices[k][2] for k in eachindex(choices) if votes[k]==best])
            end
            length(valid)==1 || error("Rattachement CAO ambigu pour la facette $i ($mode) : $valid")
            assigned[i]=only(valid)
        end
        partitions=Dict{String,Dict{Int32,Vector{Vector{Int}}}}()
        for (i,(name,typ,ids)) in enumerate(facets)
            label=name*"_CAO_"*lpad(assigned[i],4,'0')
            chunks=get!(partitions,label,Dict{Int32,Vector{Vector{Int}}}())
            push!(get!(chunks,typ,Vector{Int}[]),ids)
        end
        result=Tuple{String,Vector{Tuple{Int32,Matrix{Int}}}}[]
        for label in sort!(collect(keys(partitions)))
            chunks=Tuple{Int32,Matrix{Int}}[]
            for typ in sort!(collect(keys(partitions[label])))
                rows=partitions[label][typ]
                conn=Matrix{Int}(undef,length(rows),length(first(rows)))
                for i in eachindex(rows);conn[i,:]=rows[i];end
                push!(chunks,(typ,conn))
            end
            push!(result,(label,chunks))
        end
        sum(size(conn,1) for (_,chunks) in result for (_,conn) in chunks)==nf || error("Facettes perdues pendant le découpage des groupes")
        note("Groupes $mode : $(length(result)) portions sur $(length(unique(assigned))) faces CAO ; $nf facettes rattachées")
        result
    end
    cache=(;mesh_sha256,step_sha256,mode,input_is_quarter,full_model,groups)
    checkpoint(metadata,(;original...,ansys_face_groups=cache))
    return (;data...,surfaces=groups)
end

"""Exporter les volumes INP via Gmsh et les groupes physiques comme faces Abaqus."""
function export_ansys_mesh(;mesh_file=solid_case("ansys125").mesh_file,
        outdir=joinpath(study_paths().ansys_exports,basename(dirname(mesh_file))),expected_nodes=nothing)
    path=joinpath(outdir,splitext(basename(mesh_file))[1]*".inp")
    raw_path=path*".raw.inp"
    data=partition_ansys_surfaces(gmsh_export_mesh_data(mesh_file,18,15),mesh_file)
    N=size(data.xyz,1);E=size(data.elements,1)
    # Reprendre le maillage effectivement utilisé pour la comparaison solide.
    # L'export ne reconstruit et ne remaille pas le modèle.
    if abspath(mesh_file)==abspath(solid_case("prismes_z").mesh_file)
        N==122303 && E==31908 || error("Le maillage du cas de comparaison prismes_z a changé : $N nœuds / $E éléments")
    end
    isnothing(expected_nodes) || N==expected_nodes || error("Nombre de nœuds inattendu")
    N<=125000 && E<=125000 || error("Budget ANSYS dépassé : plafonds 125000/125000")
    with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1)
        gmsh.option.setNumber("Mesh.SaveGroupsOfNodes",1)
        # Essai demandé : écrire tous les éléments présents dans le modèle Gmsh.
        gmsh.option.setNumber("Mesh.SaveAll",1)
        gmsh.model.add("quarter_prism15_solid")
        volume=gmsh.model.addDiscreteEntity(3,1)
        gmsh.model.mesh.addNodes(3,volume,collect(1:N),vec(permutedims(data.xyz)))
        gmsh.model.mesh.addElementsByType(volume,18,collect(1:E),vec(permutedims(data.elements)))
        physical=gmsh.model.addPhysicalGroup(3,[volume])
        gmsh.model.setPhysicalName(3,physical,"SOLIDE")
        next_surface=Int32(1)
        next_element=E+1
        for (name,surface_elements) in data.surfaces
            entity=gmsh.model.addDiscreteEntity(2,next_surface)
            next_surface+=1
            for (element_type,connectivity) in surface_elements
                count=size(connectivity,1)
                gmsh.model.mesh.addElementsByType(entity,element_type,
                    collect(next_element:next_element+count-1),vec(permutedims(connectivity)))
                next_element+=count
            end
            physical=gmsh.model.addPhysicalGroup(2,[entity])
            gmsh.model.setPhysicalName(2,physical,name)
        end
        mkpath(outdir)
        gmsh.write(raw_path)
    end
    strip_inp_surface_elements!(raw_path)
    strip_inp_node_sets!(raw_path)
    label_ansys_domains!(raw_path)
    mv(raw_path,path;force=true)
    note("Export SOLIDE SEUL : $N nœuds, $E prismes Pri15 (limites 125000/125000) ; $path")
    return path
end

"""Topologie et géométrie isoparamétrique Tet4/Tet10, sans fusion par coordonnées."""
validate_air_mesh(mesh)=validate_air_mesh(mesh,Val(size(mesh.tet,2)))

function validate_air_mesh(mesh,::Val{NN}) where {NN}
    NN in (4,10) || error("Tet4/Tet10 attendus")
    xyz,tet=mesh.xyz,copy(mesh.tet)
    sort!(unique(vec(tet)))==collect(1:size(xyz,1)) || error("Nœuds acoustiques inutilisés")
    edges=NN==10 ? acoustic_tet_edges(gmsh) : Tuple{Int,Int}[]
    edge_slots=Dict(minmax(a,b)=>4+i for (i,(a,b)) in enumerate(edges))
    # Swapping vertices 2/3 requires the same permutation of midside slots.
    swap=[1,3,2,4]
    permutation=NN==4 ? swap : vcat(swap,[edge_slots[minmax(swap[a],swap[b])] for (a,b) in edges])
    NF=NN==10 ? 6 : 3
    faces=Dict{NTuple{3,Int},Tuple{NTuple{NF,Int},Int}}()
    parent=collect(1:size(xyz,1))
    function root(n)
        while parent[n]!=n; parent[n]=parent[parent[n]]; n=parent[n]; end
        return n
    end
    max_edge=0.0; inverted=0
    for e in axes(tet,1)
        a,b,c,d=tet[e,1:4]
        v=tetrahedron_volume(xyz,a,b,c,d)
        abs(v)>1e-20 || error("Tétraèdre dégénéré : $e")
        if v<0; tet[e,:]=tet[e,permutation]; inverted+=1; end
        for j in 2:NN; parent[root(tet[e,j])]=root(tet[e,1]); end
        for a in 1:3,b in a+1:4
            max_edge=max(max_edge,norm(view(xyz,tet[e,a],:)-view(xyz,tet[e,b],:)))
        end
        for p in ((1,3,2),(1,2,4),(2,3,4),(3,1,4))
            corners=ntuple(j->tet[e,p[j]],3)
            face=NN==4 ? corners : (corners...,
                (tet[e,edge_slots[minmax(p[j],p[mod1(j+1,3)])]] for j in 1:3)...)
            key=Tuple(sort(collect(corners)))
            old=get(faces,key,(face,0))
            old[2]<2 || error("Face non-manifold")
            old[2]==0 || sort(collect(old[1]))==sort(collect(face)) || error("Interface Tet10 non conforme")
            faces[key]=(old[1],old[2]+1)
        end
    end
    boundary=sort!([f for (f,count) in values(faces) if count==1])
    tri=[boundary[e][j] for e in eachindex(boundary),j in 1:NF]
    groups=zeros(Int,length(boundary)); areas=zeros(5); flux=zeros(3)
    surface=acoustic_reference(NF==6 ? :Tri6 : :Tri3;integration_degree=5)
    for (e,face) in enumerate(boundary)
        onplane(axis,value)=all(abs(xyz[n,axis]-value)<1e-8 for n in face)
        group=onplane(1,mesh.lo[1]) ? 2 : onplane(3,mesh.hi[3]) ? 3 :
            mesh.mode=="closed" && (onplane(1,mesh.hi[1]) || onplane(3,mesh.lo[3])) ? 4 :
            mesh.mode=="open" && (onplane(1,mesh.hi[1]) || onplane(2,mesh.lo[2]) ||
                onplane(2,mesh.hi[2]) || onplane(3,mesh.lo[3])) ? 5 : 1
        if hasproperty(mesh,:full_model) && mesh.full_model
            # Les deux faces Y de la cavité touchent les plaques : ce sont des FSI.
            # Les plans X/Z de la boîte fermée sont des parois d'air.
            exterior_xz=onplane(1,mesh.lo[1]) || onplane(1,mesh.hi[1]) ||
                onplane(3,mesh.lo[3]) || onplane(3,mesh.hi[3])
            exterior_y=onplane(2,mesh.lo[2]) || onplane(2,mesh.hi[2])
            group=mesh.mode=="closed" ? (exterior_xz ? 4 : 1) :
                ((exterior_xz || exterior_y) ? 5 : 1)
        end
        groups[e]=group; X=acoustic_coordinates(xyz,face,Val(NF))
        for q in eachindex(surface.w)
            J=X*transpose(surface.D[q])
            n=cross(J[:,1],J[:,2])*surface.w[q]
            areas[group]+=norm(n); flux.+=n
        end
    end
    norm(flux)<1e-9 || error("Surface acoustique non fermée : flux=$flux")
    areas[1]>0 || error("Interface fluide/solide absente")
    reference=acoustic_reference(NN==10 ? :Tet10 : :Tet4;integration_degree=7)
    volume=0.0; min_volume=Inf; min_jacobian=Inf
    for ids in eachrow(tet)
        X=acoustic_coordinates(xyz,ids,Val(NN)); local_volume=0.0
        for q in eachindex(reference.w)
            jac=det(X*transpose(reference.D[q]))
            jac>1e-20 || error("Jacobien isoparamétrique non positif : $jac")
            min_jacobian=min(min_jacobian,jac)
            local_volume+=jac*reference.w[q]
        end
        volume+=local_volume; min_volume=min(min_volume,local_volume)
    end
    cad_volume=hasproperty(mesh,:cad_volume) ? mesh.cad_volume : NaN
    relative_volume_error=isfinite(cad_volume) ? abs(volume/cad_volume-1) : NaN
    !isfinite(relative_volume_error) || relative_volume_error<0.01 || error("Écart de volume air/CAO > 1 %")
    components=length(unique(root(n) for n in axes(xyz,1)))
    return (;mesh...,tet,tri,boundary_groups=groups,boundary_areas=areas,volume,
        min_volume,min_jacobian,inverted,max_edge,components,relative_volume_error,
        element_order=NN==10 ? 2 : 1,element_type=NN==10 ? :Tet10 : :Tet4,node_ordering=:gmsh)
end

"""Maillage acoustique seul, avec groupes physiques réutilisables dans Gmsh."""
function write_pressure_mesh(mesh,path)
    gmsh.clear(); gmsh.model.add("air_"*mesh.mode)
    groups=sort!(unique(mesh.boundary_groups))
    names=("FLUID_SOLID_INTERFACE","SYM_X","SYM_Z","CAVITY_WALL","RADIATION_OUTER")
    for g in groups; gmsh.model.addDiscreteEntity(2,g); end
    gmsh.model.addDiscreteEntity(3,1,groups)
    gmsh.model.mesh.addNodes(3,1,collect(1:size(mesh.xyz,1)),vec(permutedims(mesh.xyz)))
    ne=size(mesh.tet,1)
    gmsh.model.mesh.addElementsByType(1,size(mesh.tet,2)==10 ? 11 : 4,collect(1:ne),vec(permutedims(mesh.tet)))
    offset=ne
    for g in groups
        tri=mesh.tri[mesh.boundary_groups.==g,:]
        nt=size(tri,1)
        gmsh.model.mesh.addElementsByType(g,size(mesh.tri,2)==6 ? 9 : 2,collect(offset+1:offset+nt),vec(permutedims(tri)))
        gmsh.model.addPhysicalGroup(2,[g],g)
        gmsh.model.setPhysicalName(2,g,names[g])
        offset+=nt
    end
    gmsh.model.addPhysicalGroup(3,[1],1)
    gmsh.model.setPhysicalName(3,1,"AIR_VOLUME")
    gmsh.option.setNumber("Mesh.MshFileVersion",2.2)
    gmsh.write(path)
    return path
end

function air_mesh_report(mesh,out;solid_mesh=nothing)
    solid_nodes=0; solid_elements=0
    if !isnothing(solid_mesh)
        # Le solide est lu séparément : aucun maillage existant n'est modifié.
        solid_nodes,solid_elements=with_gmsh(gmsh) do
            gmsh.option.setNumber("General.Verbosity",1)
            gmsh.open(solid_mesh)
            tags,_,_=gmsh.model.mesh.getNodes()
            _,element_tags,_=gmsh.model.mesh.getElements(3)
            return length(tags),sum(length,element_tags)
        end
    end
    nn,ne=size(mesh.xyz,1),size(mesh.tet,1)
    open(joinpath(out,"mesh_info.txt"),"w") do io
        println(io,"mode=$(mesh.mode)\nnodes=$nn\nelements=$ne\nelement_type=$(size(mesh.tet,2)==10 ? :Tet10 : :Tet4)")
        println(io,"boundary_triangles=$(size(mesh.tri,1))\ncomponents=$(mesh.components)")
        println(io,"pressure_order=$(size(mesh.tet,2)==10 ? 2 : 1)\ngeometry_order=$(hasproperty(mesh,:geometry_order) ? mesh.geometry_order : 1)")
        hasproperty(mesh,:min_jacobian) && println(io,"minimum_quadrature_jacobian=$(mesh.min_jacobian)")
        println(io,"volume_m3=$(mesh.volume)\ncad_volume_m3=$(mesh.cad_volume)")
        println(io,"relative_volume_error=$(mesh.relative_volume_error)\nminimum_tetra_volume_m3=$(mesh.min_volume)")
        println(io,"maximum_edge_m=$(mesh.max_edge)\nsolid_nodes=$solid_nodes\nsolid_elements=$solid_elements")
        println(io,"combined_nodes=$(nn+solid_nodes)\ncombined_elements=$(ne+solid_elements)")
        if hasproperty(mesh,:minimum_sicn)
            println(io,"minimum_sicn=$(mesh.minimum_sicn)\ntetrahedra_sicn_below_0_1=$(mesh.poor_quality_tets)")
        end
        for (i,name) in enumerate(("interface","sym_x","sym_z","cavity_wall","radiation_outer"))
            println(io,"area_$(name)_m2=$(mesh.boundary_areas[i])")
        end
    end
    return (;nodes=nn,elements=ne,solid_nodes,solid_elements,
        combined_nodes=nn+solid_nodes,combined_elements=ne+solid_elements)
end

"""Mailler les parois extrudées avec des pas distincts en XY et en Z.

Le contrôle isotrope de courbure imposait le rayon des petits congés à toute
la hauteur. Les surfaces à deux génératrices verticales sont maintenant
triangulées par balayage régulier. Les arcs gardent une résolution angulaire
et les lignes verticales suivent la cible acoustique c/(6*fmax).
"""
function set_extruded_air_surfaces(z_size;angular_nodes=24)
    segments=Dict{Int,Int}();surfaces=Int[]
    for (d,face) in gmsh.model.getEntities(2)
        edges=gmsh.model.getBoundary([(d,face)],false,false,false)
        length(edges)==4 || continue
        vertical=Int[];horizontal=Int[]
        for (_,edge) in edges
            b=gmsh.model.getBoundingBox(1,edge)
            if b[6]-b[3]>1e-6 && b[4]-b[1]<1e-6 && b[5]-b[2]<1e-6
                push!(vertical,edge)
            elseif b[6]-b[3]<1e-6
                push!(horizontal,edge)
            end
        end
        length(vertical)==2 && length(horizontal)==2 || continue
        local_counts=Dict{Int,Int}()
        for edge in vertical
            local_counts[edge]=max(1,ceil(Int,gmsh.model.occ.getMass(1,edge)/z_size))
        end
        for edge in horizontal
            kind=gmsh.model.getType(1,edge)
            length_xy=gmsh.model.occ.getMass(1,edge)
            if kind=="Circle"
                lo,hi=gmsh.model.getParametrizationBounds(1,edge)
                curvature=only(gmsh.model.getCurvature(1,edge,[(only(lo)+only(hi))/2]))
                local_counts[edge]=max(1,ceil(Int,length_xy*curvature/(2*pi/angular_nodes)-1e-10))
            elseif kind=="Line"
                local_counts[edge]=max(1,ceil(Int,length_xy/z_size))
            else
                empty!(local_counts);break
            end
        end
        length(local_counts)==4 || continue
        local_counts[vertical[1]]==local_counts[vertical[2]] || continue
        local_counts[horizontal[1]]==local_counts[horizontal[2]] || continue
        for (edge,count) in local_counts
            previous=get(segments,edge,count)
            previous==count || error("Discrétisations incompatibles d'une arête partagée")
            segments[edge]=count
        end
        push!(surfaces,face)
    end
    for (edge,count) in segments;gmsh.model.mesh.setTransfiniteCurve(edge,count+1);end
    for face in surfaces;gmsh.model.mesh.setTransfiniteSurface(face);end
    note("AIR complet : $(length(surfaces)) parois extrudées régulières ; résolution angulaire $angular_nodes / tour, cible Z=$z_size m")
    return length(surfaces)
end

"""Maillage acoustique indépendant ; pour une interface conforme, utiliser prepare_conformal_ansys125."""
function mesh_air(
    mode;
    root,
    mesh_scale = 1.0,
    order = 2, near_size=0.004, far_size=0.016,
    min_size=0.0012*mesh_scale,max_size=nothing,curvature_points=0,algorithm3d=1,extend_boundary=1,
    step_path = study_paths().step_file,input_is_quarter=false,full_model=false,angular_nodes=24,
    solid_interface_xyz = nothing)

    mode in ("closed", "open") || throw(ArgumentError("Expected closed/open"))
    mesh_scale>0 && order in (1,2) || throw(ArgumentError("Positive scale, order 1/2 required"))
    out = joinpath(root, "air_" * mode * (order==2 ? "_q2" : ""))
    isfile(joinpath(out,"mesh.jls")) && error("Maillage acoustique existant : choisir un nouveau cas")
    mkpath(out)
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("General.Verbosity", 3)
        gmsh.model.add("labyrinth_air_" * mode)
        occ = gmsh.model.occ
        quarter=full_model ? import_solid_full(step_path) : import_solid_quarter(step_path;input_is_quarter)
        
        lo,hi=air_bounds(mode;full_model,input_is_quarter)
        airbox = occ.addBox(lo..., (hi - lo)...)
        fluid, _ = occ.cut([(3, airbox)], quarter)
        occ.synchronize()
        isempty(fluid) && error("No air volume")
        cad_volume = sum(occ.getMass(d,t) for (d,t) in fluid)

        isnothing(solid_interface_xyz) || throw(ArgumentError(
            "Des points injectés ne rendent pas deux maillages conformes ; utiliser prepare_conformal_ansys125()."))

        gmsh.option.setNumber("Mesh.MeshSizeMin",min_size)
        gmsh.option.setNumber("Mesh.MeshSizeMax",isnothing(max_size) ? (mode=="closed" ? 0.012 : far_size)*mesh_scale : max_size)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature",curvature_points)
        # Raffinement angulaire des arcs, sans imposer un pas isotrope en Z.
        full_model && gmsh.option.setNumber("Mesh.MinCircleNodes",angular_nodes)
        gmsh.option.setNumber("Mesh.Algorithm3D",algorithm3d)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary",extend_boundary)
        if extend_boundary==0
            # Champ explicite : les petites arêtes CAO n'imposent plus leur
            # taille à tout l'air extérieur. La zone du spécimen reste fine.
            field=gmsh.model.mesh.field.add("Box")
            for (key,value) in (("VIn",near_size*mesh_scale),("VOut",far_size*mesh_scale),
                    ("XMin",full_model ? -0.068 : -0.001),("XMax",0.068),("YMin",-0.110),("YMax",0.060),
                    ("ZMin",-0.090),("ZMax",full_model ? 0.017 : -0.035),("Thickness",0.010))
                gmsh.model.mesh.field.setNumber(field,key,value)
            end
            gmsh.model.mesh.field.setAsBackgroundMesh(field)
        end
        for (d, t) in gmsh.model.getEntities(0)
            x = gmsh.model.getValue(d, t, Float64[])
            near = (full_model ? abs(x[1])<0.067 : x[1]<0.067) &&
                -0.109<x[2]<0.059 && -0.089<x[3]<(full_model ? 0.016 : -0.0355)
            gmsh.model.mesh.setSize([(d, t)], (near ? near_size : far_size) * mesh_scale)
        end
        
        full_model && set_extruded_air_surfaces(isnothing(max_size) ? far_size*mesh_scale : max_size;angular_nodes)
        # Activer l’optimisation initiale : HXT peut sinon conserver des tétraèdres aplatis.
        if full_model
            gmsh.option.setNumber("Mesh.Optimize",1)
            gmsh.option.setNumber("Mesh.OptimizeThreshold",0.3)
        end
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        note("AIR $mode : génération, hmax=$(isnothing(max_size) ? far_size*mesh_scale : max_size) m")
        gmsh.model.mesh.generate(3)
        note("AIR $mode : volumes linéaires générés ; optimisation des seuls éléments les moins réguliers")
        gmsh.option.setNumber("Mesh.OptimizeThreshold", 0.5)
        gmsh.model.mesh.optimize("", false, full_model ? 3 : 10)
        
        if order == 2
            gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
            gmsh.model.mesh.setOrder(2)
        end
        
        tags, coords, _ = gmsh.model.mesh.getNodes()
        allxyz = permutedims(reshape(coords, 3, :))
        all_lookup = Dict(Int(t) => i for (i, t) in enumerate(tags))
        tet_chunks = Matrix{Int}[]
        for (_, v) in fluid
            tt, _, cc = gmsh.model.mesh.getElements(3, v)
            k = only(findall(==(order==2 ? 11 : 4), tt))
            push!(tet_chunks, permutedims(reshape(Int.(cc[k]), order==2 ? 10 : 4, :)))
        end
        rawtet = reduce(vcat, tet_chunks)
        used = sort!(unique(vec(rawtet)))
        lookup = Dict(t => i for (i, t) in enumerate(used))
        xyz = allxyz[[all_lookup[t] for t in used], :]
        tet = map(t -> lookup[t], rawtet)
        
        note("AIR $mode : contrôle de $(size(xyz,1)) nœuds / $(size(tet,1)) volumes")
        mesh = validate_air_mesh((;xyz, tet, lo, hi, mode, mesh_scale, cad_volume, near_size, far_size,
            min_size,max_size,curvature_points,algorithm3d,extend_boundary,geometry_order=1,
            input_is_quarter,full_model,angular_nodes,source_step=abspath(step_path),source_step_sha256=bytes2hex(open(sha256,step_path))))
        write_pressure_mesh(mesh, joinpath(out, "air.msh"))
        _, quality_tags, _ = gmsh.model.mesh.getElements(3)
        quality = gmsh.model.mesh.getElementQualities(reduce(vcat, quality_tags), "minSICN")
        mesh = (;mesh..., minimum_sicn=minimum(quality), poor_quality_tets=count(<(0.1), quality))
        minimum(quality) > 0 || error("Élément quadratique inversé")
        
        checkpoint(joinpath(out, "mesh.jls"), mesh)
        note("AIR $mode : $(size(xyz,1)) nœuds, $(size(tet,1)) tétraèdres ; volume=$(mesh.volume) m³ ; écart CAO=$(100*mesh.relative_volume_error) %")
        return mesh
    end
end

"""Réexporter le maillage de pression existant, sans second fichier identique."""
function export_pressure_mesh(mode;root,order=2)
    dir=joinpath(root,"air_"*mode*(order==2 ? "_q2" : ""))
    mesh=deserialize(joinpath(dir,"mesh.jls"))
    return with_gmsh(gmsh) do
        write_pressure_mesh(mesh,joinpath(dir,"air.msh"))
    end
end


"""Optimisation volumique Gmsh ; frontières discrètes fixes, sans Netgen."""
function optimize_air_mesh(mode,cfg=air_config();iterations=10)
    dir=air_directory(cfg,mode)
    original=deserialize(joinpath(dir,"mesh.jls"))
    size(original.tet,2)==4 || throw(ArgumentError("Optimiser le Tet10 sur la CAO lors du maillage"))
    optimized=with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",3)
        gmsh.open(joinpath(dir,"air.msh"))
        _,ids,_=gmsh.model.mesh.getElements(3)
        before=gmsh.model.mesh.getElementQualities(only(ids),"minSICN")
        if mode=="closed"
            return (;original...,minimum_sicn=minimum(before),poor_quality_tets=count(<(0.1),before))
        end
        gmsh.option.setNumber("Mesh.OptimizeThreshold",0.5)
        gmsh.model.mesh.optimize("",true,iterations)
        tags,raw,_=gmsh.model.mesh.getNodes()
        xyz=permutedims(reshape(raw,3,:))
        lookup=Dict(Int(n)=>i for (i,n) in enumerate(tags))
        _,ids,conn=gmsh.model.mesh.getElements(3)
        quality=gmsh.model.mesh.getElementQualities(only(ids),"minSICN")
        if minimum(quality)<minimum(before)
            note("Qualité minimale dégradée : maillage initial conservé")
            return (;original...,minimum_sicn=minimum(before),poor_quality_tets=count(<(0.1),before))
        end
        for n in unique(vec(original.tri))
            maximum(abs,view(xyz,lookup[n],:)-view(original.xyz,n,:))<1e-12 ||
                error("Une frontière acoustique a été déplacée pendant l'optimisation")
        end
        tet=map(n->lookup[n],permutedims(reshape(Int.(only(conn)),4,:)))
        used=sort!(unique(vec(tet)))
        compact=zeros(Int,length(tags));compact[used]=eachindex(used)
        candidate=validate_air_mesh((;original...,xyz=xyz[used,:],tet=map(n->compact[n],tet),
            minimum_sicn=minimum(quality),poor_quality_tets=count(<(0.1),quality)))
        write_pressure_mesh(candidate,joinpath(dir,"air.msh"))
        return candidate
    end
    checkpoint(joinpath(dir,"mesh.jls"),optimized)
    return optimized
end

"""Créer le maillage acoustique depuis le STEP local et indiquer les tailles séparées et totales."""
function ensure_air_mesh(mode,cfg=air_config();mesh_scale=cfg.mesh_scale)
    dir=air_directory(cfg,mode)
    if !isfile(joinpath(dir,"mesh.jls"))
        mesh_air(mode;root=cfg.cache_root,mesh_scale,order=cfg.element_order,near_size=cfg.near_size,far_size=cfg.far_size,
            min_size=cfg.min_size,max_size=cfg.max_size,curvature_points=cfg.curvature_points,algorithm3d=cfg.algorithm3d,
            extend_boundary=cfg.extend_boundary,step_path=cfg.step_path,input_is_quarter=cfg.input_is_quarter,
            full_model=hasproperty(cfg,:full_model) && cfg.full_model,
            angular_nodes=hasproperty(cfg,:angular_nodes) ? cfg.angular_nodes : 24)
    end
    mesh=deserialize(joinpath(dir,"mesh.jls"))
    if hasproperty(mesh,:conformal) && mesh.conformal
        note("Maillage conforme conservé : $dir (contrôles dans exports_ansys/$(basename(cfg.cache_root)))")
        return dir
    end
    (hasproperty(mesh,:full_model) && mesh.full_model)==(hasproperty(cfg,:full_model) && cfg.full_model) ||
        error("Cache air incompatible avec le choix complet/quart")
    if hasproperty(cfg,:full_model) && cfg.full_model
        stored_angle=hasproperty(mesh,:angular_nodes) ? mesh.angular_nodes : 24
        stored_angle==cfg.angular_nodes || error("Échantillonnage angulaire différent : nouveau cas requis")
    end
    if cfg.input_is_quarter
        hasproperty(mesh,:source_step_sha256) && mesh.source_step_sha256==bytes2hex(open(sha256,cfg.step_path)) ||
            error("Le STEP du quart a changé : choisir un nouveau cas pour ne pas mélanger les maillages")
    end
    (size(mesh.tet,2)==10 ? 2 : 1)==cfg.element_order || error("Ordre du maillage incompatible")
    isapprox(mesh.mesh_scale,mesh_scale) || error("Raffinement différent : choisir un nouveau cas pour conserver le maillage existant")
    if hasproperty(mesh,:near_size)
        isapprox(mesh.near_size,cfg.near_size) && isapprox(mesh.far_size,cfg.far_size) ||
            error("Tailles de maillage modifiées : utiliser un nouveau dossier de cas")
    end
    for (name,previous_default) in ((:min_size,0.0012*mesh.mesh_scale),(:max_size,nothing),
            (:curvature_points,0),(:algorithm3d,1),(:extend_boundary,1))
        stored=hasproperty(mesh,name) ? getproperty(mesh,name) : previous_default
        isequal(stored,getproperty(cfg,name)) || error("Réglage $name différent : choisir un nouveau cas de maillage")
    end
    isfile(joinpath(dir,"air.msh")) || export_pressure_mesh(mode;root=cfg.cache_root,order=cfg.element_order)
    hasproperty(mesh,:minimum_sicn) || (mesh=optimize_air_mesh(mode,cfg))
    budget=air_mesh_report(mesh,dir;solid_mesh=isfile(cfg.solid_mesh) ? cfg.solid_mesh : nothing)
    note("Total solide+air : $(budget.combined_nodes) nœuds, $(budget.combined_elements) éléments")
    if budget.combined_nodes>125000 || budget.combined_elements>125000
        note("Le total dépasse le budget d'export Mechanical Student de 125000 nœuds/éléments. Revoir les tailles de maillage avant l'export.")
    end
    return dir
end

"""Même air pour comparer les solides ; seuls les fichiers immuables sont partagés."""
function share_air_mesh(source_case,target_case,mode;paths=study_paths())
    source=air_case(source_case;paths);target=air_case(target_case;paths)
    for field in (:step_path,:input_is_quarter,:element_order,:mesh_scale,:near_size,:far_size,:min_size,:max_size,:curvature_points,:algorithm3d,:extend_boundary,:integration_degree)
        getproperty(source,field)==getproperty(target,field) || error("Réglages acoustiques différents")
    end
    src=air_directory(source,mode);dst=air_directory(target,mode)
    src==dst && return dst
    mkpath(dst)
    for name in ("mesh.jls","acoustic_operators.jls")
        original=joinpath(src,name);copy=joinpath(dst,name)
        isfile(original) || error("Préparer le cas acoustique de référence avant le partage")
        if isfile(copy)
            Base.samefile(original,copy) || error("Un autre fichier existe déjà : $copy")
        else
            hardlink(original,copy)
        end
    end
    write(joinpath(dst,"mesh_reference.txt"),"Air identique à $(relpath(src,dst)). Liens matériels NTFS ; couplage et résultats propres à $target_case.\n")
    return dst
end


"""Réunir solide/air sans fusion de nœuds, avec groupes physiques de faces INP."""
function export_air_ansys(mode,cfg=air_case("ansys125");
        outdir=joinpath(study_paths().ansys_exports,basename(cfg.cache_root)),
        max_total_nodes=125000,max_total_elements=125000,
        max_solid_nodes=128000,max_solid_elements=128000,
        max_air_nodes=1000000,max_air_elements=1000000)
    mode in ("closed","open") || throw(ArgumentError("Expected closed/open"))
    dir=air_directory(cfg,mode)
    solid_file=cfg.solid_mesh
    air_file=joinpath(dir,"air.msh")
    isfile(solid_file) || error("Maillage solide absent : $solid_file")
    isfile(air_file) || error("Maillage fluide absent : $air_file ; préparer d'abord le maillage d'air")
    solid=partition_ansys_surfaces(gmsh_export_mesh_data(solid_file,18,15),solid_file;
        step_path=cfg.step_path,input_is_quarter=cfg.input_is_quarter,
        full_model=hasproperty(cfg,:full_model) && cfg.full_model)
    air=partition_ansys_surfaces(gmsh_export_mesh_data(air_file,11,10),air_file;
        step_path=cfg.step_path,input_is_quarter=cfg.input_is_quarter,
        full_model=hasproperty(cfg,:full_model) && cfg.full_model,mode)
    sn,se=size(solid.xyz,1),size(solid.elements,1)
    an,ae=size(air.xyz,1),size(air.elements,1)
    sn<=max_solid_nodes && se<=max_solid_elements || error("Budget solide dépassé : $sn nœuds / $se éléments")
    an<=max_air_nodes && ae<=max_air_elements || error("Budget air dépassé : $an nœuds / $ae éléments")
    sn+an<=max_total_nodes && se+ae<=max_total_elements ||
        error("Budget couplé dépassé : $(sn+an) nœuds / $(se+ae) volumes, plafonds $max_total_nodes/$max_total_elements")
    if abspath(solid_file)==abspath(solid_case("prismes_z").mesh_file)
        sn==122303 && se==31908 || error("Maillage solide différent de celui des comparaisons")
    end
    mkpath(outdir)
    combined_path=joinpath(outdir,splitext(basename(solid_file))[1]*"_$(mode)_with_air.inp")
    raw_path=combined_path*".raw.inp"
    result=with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1)
        gmsh.option.setNumber("Mesh.SaveGroupsOfNodes",1)
        # Essai demandé : écrire tous les éléments présents dans le modèle Gmsh.
        gmsh.option.setNumber("Mesh.SaveAll",1)
        gmsh.model.add("labyrinth_solid_air")
        solid_nodes=size(solid.xyz,1)
        air_nodes=size(air.xyz,1)
        solid_elements=size(solid.elements,1)
        air_elements=size(air.elements,1)
        solid_volume=gmsh.model.addDiscreteEntity(3,1)
        air_volume=gmsh.model.addDiscreteEntity(3,2)
        gmsh.model.mesh.addNodes(3,solid_volume,collect(1:solid_nodes),vec(permutedims(solid.xyz)))
        gmsh.model.mesh.addNodes(3,air_volume,collect(solid_nodes+1:solid_nodes+air_nodes),
            vec(permutedims(air.xyz)))
        gmsh.model.mesh.addElementsByType(solid_volume,18,collect(1:solid_elements),
            vec(permutedims(solid.elements)))
        gmsh.model.mesh.addElementsByType(air_volume,11,collect(solid_elements+1:solid_elements+air_elements),
            vec(permutedims(air.elements .+ solid_nodes)))
        for (dim,entity,name) in ((3,solid_volume,"SOLIDE"),(3,air_volume,"FLUIDE"))
            physical=gmsh.model.addPhysicalGroup(dim,[entity])
            gmsh.model.setPhysicalName(dim,physical,name)
        end
        next_surface_tag=Int32(1)
        next_element_tag=solid_elements+air_elements+1
        expected_surface_names=String[]
        for (name,surface_elements) in solid.surfaces
            surface_tag=next_surface_tag
            next_surface_tag+=1
            entity=gmsh.model.addDiscreteEntity(2,surface_tag)
            for (element_type,connectivity) in surface_elements
                count=size(connectivity,1)
                element_tags=collect(next_element_tag:next_element_tag+count-1)
                gmsh.model.mesh.addElementsByType(entity,element_type,element_tags,
                    vec(permutedims(connectivity)))
                next_element_tag+=count
            end
            physical=gmsh.model.addPhysicalGroup(2,[entity])
            group_name="SOLIDE_"*name
            gmsh.model.setPhysicalName(2,physical,group_name)
            push!(expected_surface_names,group_name)
        end
        for (name,surface_elements) in air.surfaces
            surface_tag=next_surface_tag
            next_surface_tag+=1
            entity=gmsh.model.addDiscreteEntity(2,surface_tag)
            for (element_type,connectivity) in surface_elements
                count=size(connectivity,1)
                element_tags=collect(next_element_tag:next_element_tag+count-1)
                gmsh.model.mesh.addElementsByType(entity,element_type,element_tags,
                    vec(permutedims(connectivity .+ solid_nodes)))
                next_element_tag+=count
            end
            physical=gmsh.model.addPhysicalGroup(2,[entity])
            group_name=startswith(name,"FLUID_SOLID_INTERFACE") ?
                replace(name,"FLUID_SOLID_INTERFACE"=>"INTERFACE_FSI";count=1) : "AIR_"*name
            gmsh.model.setPhysicalName(2,physical,group_name)
            push!(expected_surface_names,group_name)
        end
        groups=gmsh.model.getPhysicalGroups()
        names=[gmsh.model.getPhysicalName(dim,tag) for (dim,tag) in groups]
        all(name in names for name in ("SOLIDE","FLUIDE")) && any(startswith(name,"INTERFACE_FSI_CAO_") for name in names) ||
            error("Groupe physique requis absent du modèle Gmsh combiné")
        all(name in names for name in expected_surface_names) ||
            error("Un groupe physique de frontière est absent du modèle Gmsh combiné")
        gmsh.write(raw_path)
        tags,_,_=gmsh.model.mesh.getNodes()
        types,element_tags,_=gmsh.model.mesh.getElements(3)
        length(tags),types,sum(length,element_tags)
    end
    strip_inp_surface_elements!(raw_path)
    # Le writer Gmsh nomme tout Tet10 C3D10. Identifier explicitement les
    # tétraèdres acoustiques, sans changer leurs nœuds, éléments ou groupes.
    acoustic_path=raw_path*".acoustic.tmp"
    open(acoustic_path,"w") do io
        for line in eachline(raw_path)
            if startswith(uppercase(strip(line)),"*ELEMENT,")
                line=replace(line,r"(?i)(TYPE\s*=\s*)C3D10\b"=>s"\1AC3D10")
            end
            println(io,line)
        end
    end
    mv(acoustic_path,raw_path;force=true)
    strip_inp_node_sets!(raw_path)
    label_ansys_domains!(raw_path)
    mv(raw_path,combined_path;force=true)
    n_nodes,n_types,n_elements=result
    write(joinpath(outdir,"README_IMPORT.md"),
        """
        # Import ANSYS : solide et air, sans sous-corps artificiels

        Format : Abaqus INP, solide C3D15 et air AC3D10.
        Mesh.SaveAll=1 est activé dans les deux exports INP Gmsh.
        Chaque portion de face CAO possède son propre groupe physique 2D,
        identifié par le suffixe _CAO_#### (pas un groupe par triangle).
        Les facettes 2D intermédiaires sont converties en *SURFACE,
        TYPE=ELEMENT. Aucun corps de peau CPS6/CPS8 n'est exporté.
        Une section SOLIDE et une section DOMAINE_AIR identifient les deux
        domaines physiques. Les étiquettes de faces CAO ne sont pas converties
        en matériaux/corps supplémentaires. Aucun élément de coque n'est ajouté.
        Les coordonnées et connectivités du maillage restent inchangées.

        Dans External Model : mètres ; Body Grouping / Material Number = Yes.
        Material Consolidation = No pour conserver SOLIDE et DOMAINE_AIR distincts.
        Affecter les matériaux physiques au solide et à l'air après import.
        Tolérance angulaire du contrôle des frontières : 45 degrés.
        Les INP volumiques ne contiennent aucun CPS6/CPS8. Le contrôle
        verification_frontieres.txt teste la séparation FSI/extérieur par angle.
        ATTENTION : INP transfère le maillage, pas les faces CAO du STEP.
        Les *SURFACE sont des ensembles de facettes, sans découpage garanti
        des faces géométriques synthétisées par Mechanical. Les groupes
        nommés ne doivent pas servir de preuve d'un découpage de ces faces.
        Le découpage géométrique demandé n'est donc pas validé pour cet INP.

        Les nœuds solide/air restent distincts ; configurer le couplage FSI
        aux seules faces en contact, comme pour les cas précédents.

        Géométrie : $(hasproperty(cfg,:full_model) && cfg.full_model ? "modèle complet, sans plan de symétrie" : "quart").
        Maillages du cas $(basename(cfg.cache_root)), réutilisés sans modification par l'export :
        solide : $sn nœuds / $se éléments ; air $mode : $an nœuds / $ae éléments.
        Dimensionnement acoustique : c=$(cfg.sound_speed) m/s, fmax=$(cfg.fmax) Hz,
        taille CIBLE maximale=$(cfg.sound_speed/(6*cfg.fmax)) m.
        Cette valeur est une consigne du mailleur, pas un plafond strict
        de toutes les arêtes réelles. Le raffinement local est conservé.
        Budget couplé contrôlé avant export : $(sn+an) nœuds / $(se+ae) volumes,
        plafonds $max_total_nodes/$max_total_elements pour l'ensemble solide + air.
        Les éléments de contact ajoutés ensuite dans Mechanical ne figurent pas
        dans ces comptages de volumes. Conserver la marge correspondante.

        Aucun plug-in nécessaire. Les conditions, matériaux et contacts sont
        à configurer dans Mechanical. Les groupes de faces sont conservés.

        Documentation :
        https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/wb2_help/wb2h_ModelLoadapp.html
        https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/mech_obj/ds_Model_Import_or.html
        """)
    note("Export $mode : SOLIDE $sn nœuds / $se C3D15 ; AIR $an nœuds / $ae AC3D10 ; $combined_path")
    return combined_path
end

"""Faces Abaqus (ordre S1, S2, ...) dans la connectivité écrite dans l'INP.

Ne pas utiliser ici l'ordre des nœuds Gmsh : son writer le permute déjà.
Les nœuds milieux sont inclus pour vérifier les faces quadratiques entières.
Référence : Abaqus, Three-Dimensional Solid Element Library, face numbering.
"""
function abaqus_quadratic_faces(typ)
    typ=="C3D15" && return (
        (1,2,3,7,8,9), (4,5,6,10,11,12),
        (1,2,5,4,7,14,10,13), (2,3,6,5,8,15,11,14),
        (3,1,4,6,9,13,12,15))
    typ in ("C3D10","AC3D10") && return (
        (1,2,3,5,6,7), (1,4,2,8,9,5),
        (2,4,3,9,10,6), (3,4,1,10,8,7))
    throw(ArgumentError("Faces Abaqus non définies pour $typ"))
end

"""Retrouver chaque facette physique dans un unique volume par ses nœuds.

Deux lectures linéaires du fichier évitent un index de toutes les faces
intérieures. Aucun rapprochement par coordonnées : solide et air restent
distincts, même lorsque leurs nœuds occupent la même position.
"""
function inp_physical_surfaces(path)
    facets=Dict{Int,Tuple}()
    owners=Dict{Tuple,Tuple{Int,Int}}()
    groups=Dict{String,Vector{Int}}()
    mode=:other; typ=""; group=""
    for line in eachline(path)
        s=strip(line)
        (isempty(s) || startswith(s,"**")) && continue
        if startswith(s,"*")
            h=uppercase(s); mode=:other
            if startswith(h,"*ELEMENT,")
                typ=match(r"(?:^|,)\s*TYPE\s*=\s*([^,\s]+)",h).captures[1]
                mode=typ in ("CPS6","CPS8") ? :facet : :other
            elseif startswith(h,"*ELSET,")
                occursin("GENERATE",h) && error("ELSET GENERATE non prévu dans l'INP Gmsh")
                group=String(match(r"(?:^|,)\s*ELSET\s*=\s*([^,\s]+)",h).captures[1])
                get!(groups,group,Int[]); mode=:group
            end
        elseif mode==:facet
            values=parse.(Int,filter(!isempty,strip.(split(s,','))))
            length(values)==(typ=="CPS6" ? 7 : 9) || error("Facette INP incomplète")
            key=Tuple(sort!(values[2:end]))
            haskey(facets,values[1]) && error("Facette dupliquée")
            facets[values[1]]=key
            owners[key]=(0,0)
        elseif mode==:group
            append!(groups[group],parse.(Int,filter(!isempty,strip.(split(s,',')))))
        end
    end
    # Chercher les S1...S5 dans les volumes déjà permutés par le writer Gmsh.
    mode=:other
    for line in eachline(path)
        s=strip(line)
        (isempty(s) || startswith(s,"**")) && continue
        if startswith(s,"*")
            h=uppercase(s); mode=:other
            if startswith(h,"*ELEMENT,")
                typ=match(r"(?:^|,)\s*TYPE\s*=\s*([^,\s]+)",h).captures[1]
                mode=typ in ("C3D15","C3D10","AC3D10") ? :volume : :other
            end
        elseif mode==:volume
            values=parse.(Int,filter(!isempty,strip.(split(s,','))))
            length(values)==(typ=="C3D15" ? 16 : 11) || error("Volume INP incomplet")
            for (side,slots) in enumerate(abaqus_quadratic_faces(typ))
                key=Tuple(sort!([values[j+1] for j in slots]))
                haskey(owners,key) || continue
                owners[key]==(0,0) || error("Facette interne/ambiguë : deux volumes adjacents")
                owners[key]=(values[1],side)
            end
        end
    end
    all(!=((0,0)),Base.values(owners)) || error("Facette physique sans face volumique quadratique correspondante")
    components=Dict{String,Vector{Tuple{Int,Int}}}()
    covered=Set{Int}()
    for (name,ids) in groups
        any(id->haskey(facets,id),ids) || continue
        all(id->haskey(facets,id),ids) || error("ELSET $name mélangeant volumes et facettes")
        components[name]=sort!(unique([owners[facets[id]] for id in ids]))
        union!(covered,ids)
    end
    length(covered)==length(facets) || error("Facettes sans groupe physique")
    return components
end

"""Convertir les facettes physiques Gmsh en *SURFACE, TYPE=ELEMENT.

Les frontières ne doivent pas créer de corps surfaciques avec épaisseur
dans External Model. Les coordonnées et les C3D15/C3D10 restent identiques.
Les noms physiques désignent les faces. Les NSET intermédiaires portent
le suffixe _NODES ; ils sont retirés avant l'export final.
Les groupes de faces ne garantissent pas un découpage géométrique dans
Mechanical. Les sections identifient seulement les domaines solide/air.
Ce filtre est limité au format explicite produit par nos exports Gmsh.
"""
function strip_inp_surface_elements!(path)
    components=inp_physical_surfaces(path)
    volume_ids=Set{Int}();surface_ids=Set{Int}();node_sets=Set{String}()
    mode=:other
    for line in eachline(path)
        s=strip(line);isempty(s) && continue
        startswith(s,"**") && continue
        if startswith(s,"*")
            h=uppercase(s);mode=:other
            if startswith(h,"*ELEMENT,")
                match_type=match(r"(?:^|,)\s*TYPE\s*=\s*([^,\s]+)",h)
                isnothing(match_type) && error("Type d'élément INP absent")
                typ=match_type.captures[1]
                typ in ("C3D15","C3D10","CPS6","CPS8") || error("Type INP non prévu : $typ")
                mode=startswith(typ,"C3D") ? :volume : :surface
            elseif startswith(h,"*NSET,")
                m=match(r"(?:^|,)\s*NSET\s*=\s*([^,\s]+)",h)
                isnothing(m) || push!(node_sets,m.captures[1])
            end
        elseif mode in (:volume,:surface)
            id=parse(Int,strip(first(split(s,',';limit=2))))
            id in volume_ids || id in surface_ids ? error("Identifiant d'élément dupliqué : $id") : nothing
            push!(mode==:volume ? volume_ids : surface_ids,id)
        end
    end
    isempty(volume_ids) && error("Volumes INP absents")
    isempty(node_sets) && error("Sélections nodales absentes ; conserver les NSET avant retrait des surfaces")
    temp=path*".volumes.tmp"
    open(temp,"w") do io
        mode=:keep;pending="";set_kind=:unknown
        for line in eachline(path)
            s=strip(line)
            if startswith(s,"*") && !startswith(s,"**")
                mode=:keep;h=uppercase(s)
                if startswith(h,"*ELEMENT,")
                    typ=match(r"(?:^|,)\s*TYPE\s*=\s*([^,\s]+)",h).captures[1]
                    mode=startswith(typ,"C3D") ? :keep : :drop
                elseif startswith(h,"*ELSET,")
                    occursin("GENERATE",h) && error("ELSET GENERATE non pris en charge par cet export")
                    pending=line;set_kind=:unknown;mode=:elset
                end
                if startswith(h,"*NSET,")
                    m=match(r"(?:^|,)\s*NSET\s*=\s*([^,\s]+)",h)
                    if !isnothing(m) && haskey(components,m.captures[1])
                        line="*NSET, NSET="*m.captures[1]*"_NODES"
                    end
                end
                mode==:keep && println(io,line)
            elseif mode==:elset && !isempty(s) && !startswith(s,"**")
                ids=[parse(Int,strip(x)) for x in split(s,',') if !isempty(strip(x))]
                kinds=[id in volume_ids ? :volume : id in surface_ids ? :surface : :missing for id in ids]
                isempty(kinds) && continue
                all(==(first(kinds)),kinds) && first(kinds)!=:missing || error("ELSET mixte ou invalide")
                kind=first(kinds)
                set_kind in (:unknown,kind) || error("ELSET mélangeant surfaces et volumes")
                set_kind==:unknown && kind==:volume && println(io,pending)
                set_kind=kind
                kind==:volume && println(io,line)
            elseif mode==:keep
                println(io,line)
            end
        end
        for name in sort!(collect(keys(components)))
            println(io,"*SURFACE, NAME=",name,", TYPE=ELEMENT")
            for (element,side) in components[name]
                println(io,element,", S",side)
            end
        end
    end
    mv(temp,path;force=true)
    note("INP : $(length(volume_ids)) volumes, $(length(components)) groupes de faces physiques ; $(length(surface_ids)) facettes converties, aucun corps surfacique ajouté")
    return path
end


"""Construire le cas réduit en taille pour Mechanical Student, puis exporter.

La taille cible de l'air est limitée à c/(6*fmax). Le même solide est utilisé pour les
cas fermé et ouvert. Le budget porte sur la somme des deux domaines.
Ce cas possède ses propres dossiers pour ne pas réutiliser les opérateurs
ou les FRF des anciens maillages après une modification de discrétisation.
"""
function prepare_ansys125(;case_name="ansys125",paths=study_paths(),modes=("closed","open"))
    name=String(case_name)
    name in ("ansys125","ansys125_quart") || throw(ArgumentError("Cas ansys125 ou ansys125_quart attendu"))
    cfg=air_case(name;paths);level=solid_mesh_level(name)
    all(mode->mode in ("closed","open"),modes) || throw(ArgumentError("Modes closed/open attendus"))
    air_sizes=Dict{String,Tuple{Int,Int,Float64}}()
    for mode in modes
        dir=ensure_air_mesh(mode,cfg)
        mesh=deserialize(joinpath(dir,"mesh.jls"))
        cfg.max_size<=cfg.sound_speed/(6*cfg.fmax)*(1+1e-10) || error("Taille cible acoustique non respectée")
        air_sizes[mode]=(size(mesh.xyz,1),size(mesh.tet,1),mesh.max_edge)
    end
    remaining=125000-maximum(v[1] for v in values(air_sizes))
    remaining>0 || error("L'air occupe déjà tout le budget Student")
    solid_dir=dirname(cfg.solid_mesh)
    if !isfile(cfg.solid_mesh)
        mesh_prismatic_z(;step_path=cfg.step_path,input_is_quarter=cfg.input_is_quarter,
            outdir=solid_dir,h_xy=level.h_xy,
            n_core=level.n_core,n_plate=level.n_plate,max_nodes=remaining,max_elements=125000)
    end
    solid=deserialize(joinpath(solid_dir,"mesh.jls"))
    if cfg.input_is_quarter
        hasproperty(solid,:source_step_sha256) && solid.source_step_sha256==bytes2hex(open(sha256,cfg.step_path)) ||
            error("Le STEP du quart a changé : choisir un nouveau cas pour ne pas réutiliser un ancien solide")
    end
    (solid.h_xy,solid.n_core,solid.n_plate)==(level.h_xy,level.n_core,level.n_plate) ||
        error("Les paramètres du solide ont changé : utiliser un nouveau cas")
    sn,se=size(solid.nodes,1),size(solid.elements,1)
    out=joinpath(paths.ansys_exports,name);mkpath(out)
    for (an,ae,_) in values(air_sizes)
        sn+an<=125000 && se+ae<=125000 || error("Budget global 125000 dépassé : $(sn+an)/$(se+ae)")
    end
    for mode in modes;export_air_ansys(mode,cfg;outdir=out);end
    export_ansys_mesh(;mesh_file=cfg.solid_mesh,outdir=out)
    open(joinpath(out,"budget_maillages.csv"),"w") do io
        println(io,"mode,solid_nodes,air_nodes,total_nodes,solid_elements,air_elements,total_elements,air_edge_max_m,air_target_max_m")
        for mode in modes
            an,ae,edge=air_sizes[mode]
            println(io,join((mode,sn,an,sn+an,se,ae,se+ae,edge,cfg.sound_speed/(6*cfg.fmax)),','))
        end
    end
    note("Maillages Student validés : $out")
    return out
end

"""Retirer les composants nodaux de l'export solide seul, sans changer ses faces."""
function strip_inp_node_sets!(path)
    temporary=path*".nodesets.tmp"
    open(temporary,"w") do io
        skip=false
        for line in eachline(path)
            h=uppercase(strip(line))
            startswith(h,"*") && !startswith(h,"**") && (skip=startswith(h,"*NSET,"))
            skip || println(io,line)
        end
    end
    mv(temporary,path;force=true)
    return path
end

"""Identifier les deux domaines physiques sans fabriquer des sous-corps.

External Model regroupe notamment les volumes par matériau. Une étiquette
par volume CAO créait neuf corps solides ; ce n'était pas un fractionnement
de faces. Garder un seul matériau/ensemble SOLIDE et un seul pour l'air.
Cette fonction ne transporte pas la topologie CAO : *SURFACE décrit des
facettes de maillage, pas une face géométrique indépendante dans Mechanical.
"""
function label_ansys_domains!(path)
    solid_set=nothing;air_set=nothing
    for line in eachline(path)
        h=uppercase(strip(line))
        startswith(h,"*ELEMENT,") || continue
        typ=match(r"TYPE\s*=\s*([^,\s]+)",h).captures[1]
        group=match(r"ELSET\s*=\s*([^,\s]+)",h)
        isnothing(group) && error("Ensemble volumique absent")
        if typ=="C3D15"
            isnothing(solid_set) || error("Plusieurs sections solides dans l'export")
            solid_set=String(group.captures[1])
        elseif typ=="AC3D10"
            isnothing(air_set) || error("Plusieurs domaines d'air dans l'export")
            air_set=String(group.captures[1])
        else
            error("Type volumique non prévu : $typ")
        end
    end
    isnothing(solid_set) && error("Solide absent de l'export")
    open(path,"a") do io
        println(io,"*MATERIAL, NAME=SOLIDE")
        println(io,"*SOLID SECTION, ELSET=",solid_set,", MATERIAL=SOLIDE\n1.")
        if !isnothing(air_set)
            println(io,"*MATERIAL, NAME=DOMAINE_AIR")
            println(io,"*SOLID SECTION, ELSET=",air_set,", MATERIAL=DOMAINE_AIR\n1.")
        end
    end
    note("Export : une section SOLIDE ; $(isnothing(air_set) ? 0 : 1) section AIR (aucun sous-corps par volume CAO)")
    return path
end

"""Contrôler la séparation FSI/extérieur dans le regroupement par angle.

Ce test reproduit le critère implicite d'adjacence/normales, sans utiliser
les groupes nommés pour forcer un découpage. Une composante qui traverserait
une limite FSI/paroi ou FSI/rayonnement est refusée avant l'export.
"""
function check_air_boundary_partitions(mesh;angle=45.0)
    n=size(mesh.tri,1);parent=collect(1:n);normals=zeros(n,3)
    root(i)=begin
        while parent[i]!=i;parent[i]=parent[parent[i]];i=parent[i];end
        i
    end
    owners=Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    for i in 1:n
        a,b,c=mesh.tri[i,1:3]
        normal=cross(mesh.xyz[b,:]-mesh.xyz[a,:],mesh.xyz[c,:]-mesh.xyz[a,:])
        norm(normal)>1e-18 || error("Facette de frontière dégénérée")
        normals[i,:]=normal/norm(normal)
        for edge in (minmax(a,b),minmax(b,c),minmax(c,a))
            previous=get(owners,edge,(0,0))
            previous[2]==0 || error("Arête de frontière non-manifold")
            owners[edge]=previous[1]==0 ? (i,0) : (previous[1],i)
        end
    end
    for (i,j) in values(owners)
        j>0 || error("Frontière acoustique ouverte")
        dot(view(normals,i,:),view(normals,j,:))>=cosd(angle)-1e-12 && (parent[root(i)]=root(j))
    end
    classes=Dict{Int,Int}()
    for i in 1:n
        component=root(i);group=mesh.boundary_groups[i]
        previous=get(classes,component,group)
        previous==group || error("Fusion possible d'une face FSI et d'une face extérieure à $angle degrés")
        classes[component]=group
    end
    return (;facets=n,components=length(classes),angle)
end

"""Paramètres des maillages complets et chemins locaux V2."""
function full_air_config(;paths=study_paths(),case_name="ansys125_complet",
        step_path=paths.step_file,near_size=0.025,angular_nodes=16)
    solid_mesh=joinpath(paths.meshes,case_name,"full_prism15.msh")
    return merge(air_config(;solid_mesh,solid_result=joinpath(paths.results,case_name,"gbms"),step_path,input_is_quarter=false,
        cache_root=joinpath(paths.air,case_name),near_size,far_size=343/(6*2000),
        max_size=343/(6*2000),min_size=0.0012,curvature_points=0,algorithm3d=10,extend_boundary=0),
        (;full_model=true,angular_nodes))
end

"""Préparer le spécimen entier et les deux cas d'air pour le test ANSYS.

Les réglages grossiers servent ici au contrôle des frontières sous la limite
Student. Aucune FRF n'est relancée et les anciens résultats du quart restent
associés à leur maillage. Le solide et l'air ont chacun un seul volume.
"""
function prepare_full_ansys(;paths=study_paths(),step_path=paths.step_file,
        case_name="ansys125_complet",h_xy=0.006,n_core=1,n_plate=1,
        near_size=0.025,angular_nodes=16,modes=("closed","open"))
    solid_dir=joinpath(paths.meshes,case_name)
    solid_mesh=joinpath(solid_dir,"full_prism15.msh")
    if !isfile(solid_mesh)
        mesh_prismatic_z(;step_path,input_is_quarter=false,full_model=true,
            outdir=solid_dir,h_xy,n_core,n_plate,max_nodes=125000,max_elements=125000)
    end
    solid=deserialize(joinpath(solid_dir,"mesh.jls"))
    hasproperty(solid,:full_model) && solid.full_model || error("Le cache solide ne correspond pas au modèle complet")
    (solid.h_xy,solid.n_core,solid.n_plate)==(h_xy,n_core,n_plate) || error("Réglage solide différent : choisir un nouveau cas")
    solid.source_step_sha256==bytes2hex(open(sha256,step_path)) || error("STEP complet modifié")
    cfg=full_air_config(;paths,case_name,step_path,near_size,angular_nodes)
    sn,se=size(solid.nodes,1),size(solid.elements,1)
    sizes=Dict{String,Tuple{Int,Int}}()
    reports=String[]
    for mode in modes
        dir=ensure_air_mesh(mode,cfg)
        air=deserialize(joinpath(dir,"mesh.jls"))
        an,ae=size(air.xyz,1),size(air.tet,1)
        air.components==1 || error("Air complet déconnecté")
        all(air.boundary_areas[i]==0 for i in (2,3)) || error("Faces de symétrie présentes dans le modèle complet")
        sn+an<=125000 && se+ae<=125000 || error("Budget complet dépassé ($mode) : $(sn+an) nœuds / $(se+ae) éléments ; changer de cas et ajuster le maillage")
        check=check_air_boundary_partitions(air)
        push!(reports,"$mode : $(check.facets) facettes ; $(check.components) composantes à $(check.angle) degrés ; aucun mélange FSI/extérieur ; total $(sn+an) nœuds / $(se+ae) éléments")
        sizes[mode]=(an,ae)
    end
    out=joinpath(paths.ansys_exports,case_name);mkpath(out)
    export_ansys_mesh(;mesh_file=solid_mesh,outdir=out)
    for mode in modes;export_air_ansys(mode,cfg;outdir=out);end
    open(joinpath(out,"budget_maillages.csv"),"w") do io
        println(io,"mode,solid_nodes,air_nodes,total_nodes,solid_elements,air_elements,total_elements")
        for mode in modes
            an,ae=sizes[mode];println(io,join((mode,sn,an,sn+an,se,ae,se+ae),','))
        end
    end
    write(joinpath(out,"verification_frontieres.txt"),join(reports,"\n")*"\n")
    note("Modèle complet : $out")
    return out
end


# Maillages communs solide/air : section partagée, prismes puis tétraèdres
# sous le spécimen ouvert. Aucun raccord par proximité ou nœud dupliqué.
import DelaunayTriangulation
using Random

function conformal_section(step_path,h_xy;near_size=0.008,far_size=343/12000)
    original=prism_section(step_path,h_xy)
    occ=gmsh.model.occ;sources=gmsh.model.getEntities(2)
    isplate=[begin b=gmsh.model.getBoundingBox(d,t);b[5]<-0.0999+1e-6 || b[2]>0.050-1e-6 end for (d,t) in sources]
    outer=occ.addRectangle(0.,-.288,-.073,.2467,.526)
    inner=occ.addRectangle(0.,-.0999,-.073,.0667,.1499)
    faces,mapping=occ.fragment(sources,[(2,outer),(2,inner)]);occ.synchronize()
    solid=Set(t for group in mapping[1:length(sources)] for (d,t) in group if d==2)
    plates=Set(t for i in eachindex(sources) if isplate[i] for (d,t) in mapping[i] if d==2)
    inside=Set(t for (d,t) in mapping[end] if d==2)
    gmsh.model.mesh.clear()
    for (key,value) in (("Mesh.MeshSizeMin",.0012),("Mesh.MeshSizeMax",far_size),
            ("Mesh.MeshSizeFromCurvature",12),("Mesh.MeshSizeExtendFromBoundary",0),("Mesh.Algorithm",6))
        gmsh.option.setNumber(key,value)
    end
    for (d,t) in gmsh.model.getEntities(0)
        x=gmsh.model.getValue(d,t,Float64[])
        gmsh.model.mesh.setSize([(d,t)],x[1]<.068 && -.110<x[2]<.060 ? h_xy : far_size)
    end
    # Les deux ports mécaniques gardent les mêmes abscisses nodales.
    for (_,edge) in gmsh.model.getEntities(1)
        b=gmsh.model.getBoundingBox(1,edge)
        if b[4]-b[1]>.001 && b[5]-b[2]<1e-6 && (abs((b[2]+b[5])/2+.108)<1e-6 || abs((b[2]+b[5])/2-.058)<1e-6)
            gmsh.model.mesh.setTransfiniteCurve(edge,ceil(Int,(b[4]-b[1])/h_xy)+1)
        end
    end
    box=gmsh.model.mesh.field.add("Box")
    for (key,value) in (("VIn",near_size),("VOut",far_size),("XMin",-.001),("XMax",.068),
            ("YMin",-.110),("YMax",.060),("ZMin",-.075),("ZMax",-.071),("Thickness",.010))
        gmsh.model.mesh.field.setNumber(box,key,value)
    end
    constant=gmsh.model.mesh.field.add("MathEval");gmsh.model.mesh.field.setString(constant,"F",string(h_xy))
    restricted=gmsh.model.mesh.field.add("Restrict")
    gmsh.model.mesh.field.setNumber(restricted,"InField",constant)
    gmsh.model.mesh.field.setNumbers(restricted,"SurfacesList",collect(solid))
    background=gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(background,"FieldsList",[box,restricted])
    gmsh.model.mesh.field.setAsBackgroundMesh(background);gmsh.model.mesh.generate(2)
    tags,coords,_=gmsh.model.mesh.getNodes();order=sortperm(tags)
    xyz=permutedims(reshape(coords,3,:))[order,:];index=Dict(Int(tags[k])=>i for (i,k) in enumerate(order))
    triangles=NTuple{3,Int}[];S=Bool[];P=Bool[];I=Bool[]
    for (d,t) in sort(faces)
        d==2 || continue
        types,_,connect=gmsh.model.mesh.getElements(2,t)
        for (kind,raw) in zip(types,connect)
            kind==2 || error("Triangles linéaires attendus dans la section commune")
            for row in eachcol(reshape(raw,3,:))
                a,b,c=(index[Int(n)] for n in row)
                det2=(xyz[b,1]-xyz[a,1])*(xyz[c,2]-xyz[a,2])-(xyz[b,2]-xyz[a,2])*(xyz[c,1]-xyz[a,1])
                push!(triangles,det2>0 ? (a,b,c) : (a,c,b))
                push!(S,t in solid);push!(P,t in plates);push!(I,t in inside)
            end
        end
    end
    tri=[row[j] for row in triangles,j in 1:3]
    length(unique(vec(tri)))==size(xyz,1) || error("Nœud de section inutilisé")
    note("Section commune : $(size(xyz,1)) sommets, $(size(tri,1)) triangles ; hXY=$h_xy m")
    return (;xyz,tri,solid=S,plate=P,inside=I,cad_volume=original.cad_volume,h_xy,near_size,far_size)
end

"""Parois rectangulaires triangulées avec leurs arêtes imposées.
La triangulation contrainte conserve chaque segment du bord de la section.
"""
function conformal_lower_shell(section)
    points=[(section.xyz[i,1],section.xyz[i,2],-.0885) for i in axes(section.xyz,1)]
    key(p)=Tuple(round.(p;digits=13));lookup=Dict(key(p)=>i for (i,p) in enumerate(points))
    length(lookup)==length(points) || error("Sommets XY confondus")
    node(p)=get!(lookup,key(p)) do;push!(points,Tuple(p));length(points);end
    faces=[copy(section.tri)];lo=(0.,-.288,-.2685);hi=(.2467,.238,-.0885);h=section.far_size
    for (axis,value,normal) in ((3,lo[3],-1),(1,lo[1],-1),(1,hi[1],1),(2,lo[2],-1),(2,hi[2],1))
        u,v=filter(!=(axis),collect(1:3));ids=Int[]
        gu=range(lo[u],hi[u];length=ceil(Int,(hi[u]-lo[u])/h)+1)
        gv=range(lo[v],hi[v];length=ceil(Int,(hi[v]-lo[v])/h)+1)
        for a in gu,b in gv
            axis!=3 && abs(b-hi[3])<1e-10 && continue
            p=zeros(3);p[axis]=value;p[u]=a;p[v]=b;push!(ids,node(p))
        end
        axis!=3 && append!(ids,[i for i in axes(section.xyz,1) if abs(points[i][axis]-value)<1e-10])
        length(ids)==length(unique(ids)) || error("Sommet répété sur une paroi")
        uv=[(round(points[i][u];digits=13),round(points[i][v];digits=13)) for i in ids]
        bottom=sort!(findall(i->abs(uv[i][2]-lo[v])<1e-10,eachindex(uv));by=i->uv[i][1])
        right=sort!(findall(i->abs(uv[i][1]-hi[u])<1e-10 && uv[i][2]>lo[v]+1e-10,eachindex(uv));by=i->uv[i][2])
        top=sort!(findall(i->abs(uv[i][2]-hi[v])<1e-10 && uv[i][1]<hi[u]-1e-10,eachindex(uv));by=i->-uv[i][1])
        left=sort!(findall(i->abs(uv[i][1]-lo[u])<1e-10 && lo[v]+1e-10<uv[i][2]<hi[v]-1e-10,eachindex(uv));by=i->-uv[i][2])
        boundary=vcat(bottom,right,top,left);push!(boundary,first(boundary))
        dt=DelaunayTriangulation.triangulate(uv;boundary_nodes=boundary,rng=MersenneTwister(42))
        rows=NTuple{3,Int}[]
        for t in DelaunayTriangulation.each_solid_triangle(dt)
            a,b,c=ids[collect(t)];crossed=cross(collect(points[b]).-points[a],collect(points[c]).-points[a])
            abs(crossed[axis])>1e-14 || continue
            push!(rows,crossed[axis]*normal>0 ? (a,b,c) : (a,c,b))
        end
        push!(faces,[r[j] for r in rows,j in 1:3])
    end
    counts=Dict{Tuple{Int,Int},Int}()
    for face in faces,row in eachrow(face),(a,b) in ((1,2),(2,3),(3,1))
        k=minmax(row[a],row[b]);counts[k]=get(counts,k,0)+1
    end
    all(==(2),values(counts)) || error("Enveloppe du volume inférieur non fermée")
    return points,faces
end

function conformal_lower_air(section)
    points,faces=conformal_lower_shell(section)
    gmsh.clear();gmsh.model.add("conformal_lower_air")
    for i in eachindex(faces);gmsh.model.addDiscreteEntity(2,i);end
    geo=gmsh.model.geo
    vol=geo.addVolume([geo.addSurfaceLoop(collect(eachindex(faces)))]);geo.synchronize()
    gmsh.model.mesh.addNodes(3,vol,collect(eachindex(points)),[p[j] for p in points for j in 1:3])
    for (i,face) in enumerate(faces);gmsh.model.mesh.addElementsByType(i,2,Int[],vec(permutedims(face)));end
    gmsh.model.mesh.reclassifyNodes()
    for (key,value) in (("Mesh.MeshOnlyEmpty",1),("Mesh.MeshOnlyVisible",0),("Mesh.Renumber",0),
            ("Mesh.MeshSizeMin",.0012),("Mesh.MeshSizeMax",section.far_size),
            ("Mesh.MeshSizeFromCurvature",0),("Mesh.MeshSizeExtendFromBoundary",0),("Mesh.Algorithm3D",1))
        gmsh.option.setNumber(key,value)
    end
    box=gmsh.model.mesh.field.add("Box")
    for (key,value) in (("VIn",section.near_size),("VOut",section.far_size),("XMin",-.001),("XMax",.068),
            ("YMin",-.110),("YMax",.060),("ZMin",-.105),("ZMax",-.085),("Thickness",.025))
        gmsh.model.mesh.field.setNumber(box,key,value)
    end
    gmsh.model.mesh.field.setAsBackgroundMesh(box)
    gmsh.model.mesh.generate(3);gmsh.model.mesh.optimize("",false,5)
    tags,coords,_=gmsh.model.mesh.getNodes();order=sortperm(tags)
    xyz=permutedims(reshape(coords,3,:))[order,:];index=Dict(Int(tags[k])=>i for (i,k) in enumerate(order))
    base=[index[i] for i in axes(section.xyz,1)]
    maximum(abs.(xyz[base,1:2]-section.xyz[:,1:2]))<1e-12 || error("Section déplacée par le maillage extérieur")
    types,_,raw=gmsh.model.mesh.getElements(3,vol);types==[4] || error("Tet4 attendus sous le spécimen")
    tet=map(t->index[Int(t)],permutedims(reshape(only(raw),4,:)))
    # Vérifier aussi les triangles, pas uniquement les coordonnées des sommets.
    _,_,skin=gmsh.model.mesh.getElements(2,1)
    actual=Set(Tuple(sort([index[Int(n)] for n in row])) for row in eachcol(reshape(only(skin),3,:)))
    expected=Set(Tuple(sort(base[collect(row)])) for row in eachrow(section.tri))
    actual==expected || error("Gmsh a modifié la triangulation de raccord")
    note("Air inférieur : $(size(xyz,1)) sommets / $(size(tet,1)) tétraèdres linéaires")
    return (;xyz,tet,base)
end

function conformal_linear_blocks(section,mode,n_core,n_plate,lower=nothing)
    xyz=isnothing(lower) ? copy(section.xyz) : copy(lower.xyz)
    isnothing(lower) && (xyz[:,3].=-.0885)
    points=[Tuple(xyz[i,:]) for i in axes(xyz,1)];nv=size(section.xyz,1)
    z=vcat(collect(range(-.0885,-.073;length=n_plate+1)),collect(range(-.073,-.0365;length=n_core+1))[2:end])
    planes=Matrix{Int}(undef,nv,length(z));planes[:,1]=isnothing(lower) ? collect(1:nv) : lower.base
    for k in 2:length(z),i in 1:nv
        push!(points,(section.xyz[i,1],section.xyz[i,2],z[k]));planes[i,k]=length(points)
    end
    solid=NTuple{6,Int}[];air=NTuple{6,Int}[]
    for k in 1:length(z)-1,e in axes(section.tri,1)
        lower_slab=k<=n_plate
        issolid=lower_slab ? section.plate[e] : section.solid[e]
        isair=mode=="open" || section.inside[e]
        (issolid || isair) || continue
        t=section.tri[e,:];row=Tuple(vcat(planes[t,k],planes[t,k+1]))
        push!(issolid ? solid : air,row)
    end
    SP=[r[j] for r in solid,j in 1:6];AP=[r[j] for r in air,j in 1:6]
    AT=isnothing(lower) ? zeros(Int,0,4) : lower.tet
    used=sort!(unique(vcat(vec(SP),vec(AP),vec(AT))));compact=zeros(Int,length(points));compact[used]=eachindex(used)
    return (;xyz=[points[i][j] for i in used,j in 1:3],linear=(compact[SP],compact[AP],compact[AT]))
end

function conformal_edge_slots(kind,ncorner)
    _,_,_,_,raw,_=gmsh.model.mesh.getElementProperties(kind);xyz=reshape(raw,3,:)
    return [only([(a,b) for a in 1:ncorner-1 for b in a+1:ncorner
        if norm((xyz[:,a]+xyz[:,b])/2-xyz[:,j])<1e-12]) for j in ncorner+1:size(xyz,2)]
end

"""Un unique dictionnaire d'arêtes produit les nœuds milieux des trois blocs.
Il garantit les mêmes identifiants, même entre prismes et tétraèdres.
"""
function conformal_quadratic(linear)
    points=[Tuple(linear.xyz[i,:]) for i in axes(linear.xyz,1)];mids=Dict{Tuple{Int,Int},Int}()
    blocks=Matrix{Int}[]
    for (conn,kind,ncorner) in zip(linear.linear,(18,18,11),(6,6,4))
        edges=conformal_edge_slots(kind,ncorner);out=zeros(Int,size(conn,1),ncorner+length(edges));out[:,1:ncorner]=conn
        for e in axes(conn,1),(j,(a,b)) in enumerate(edges)
            key=minmax(conn[e,a],conn[e,b])
            out[e,ncorner+j]=get!(mids,key) do
                push!(points,Tuple((collect(points[key[1]]).+points[key[2]])./2));length(points)
            end
        end
        push!(blocks,out)
    end
    solid_nodes=sort!(unique(vec(blocks[1]));by=i->points[i])
    rest=sort!(setdiff(collect(eachindex(points)),solid_nodes);by=i->points[i])
    order=vcat(solid_nodes,rest);index=zeros(Int,length(points));index[order]=eachindex(order)
    xyz=[points[i][j] for i in order,j in 1:3]
    return (;xyz,blocks=Tuple(index[b] for b in blocks),solid_nodes=length(solid_nodes))
end
function conformal_face_slots(kind)
    nc=kind==18 ? 6 : 4;edges=conformal_edge_slots(kind,nc)
    slots=Dict(minmax(a,b)=>nc+i for (i,(a,b)) in enumerate(edges))
    primary=kind==18 ? ((1,3,2),(4,5,6),(1,2,5,4),(2,3,6,5),(3,1,4,6)) :
        ((1,3,2),(1,2,4),(2,3,4),(3,1,4))
    return [vcat(collect(face),[slots[minmax(face[j],face[mod1(j+1,length(face))])] for j in eachindex(face)]) for face in primary]
end

"""Contrôle topologique des faces complètes (sommets ET nœuds milieux).
Une face à deux propriétaires de matériaux différents est une vraie FSI.
Toute peau d'air non appariée doit appartenir à la boîte extérieure.
"""
function conformal_catalog(data,mode)
    xyz,blocks=data.xyz,data.blocks;kinds=(18,18,11)
    pending=Dict{Tuple,Tuple{Int,Int,Int,Vector{Int}}}();closed=Set{Tuple}()
    patches=Dict{Tuple{String,Int,Int},Vector{Vector{Int}}}()
    sidegroups=Dict{String,Vector{Tuple{Int,Int}}}()
    fsi=Int[];interface_count=0;offset=0
    onplane(ids,d,value)=all(abs(xyz[n,d]-value)<1e-9 for n in ids)
    function label(ids,b,isfsi=false)
        if b==1
            onplane(ids,2,-.108) && return isfsi ? "FSI_INPUT_FACE" : "INPUT_FACE"
            onplane(ids,2,.058) && return isfsi ? "FSI_OUTPUT_FACE" : "OUTPUT_FACE"
            isfsi && return "FSI_FREE_SURFACE"
            onplane(ids,1,0.) && return "SOLID_SYM_X"
            onplane(ids,3,-.0365) && return "SOLID_SYM_Z"
            return "FREE_SURFACE"
        end
        lo,hi=air_bounds(mode)
        onplane(ids,1,lo[1]) && return "AIR_SYM_X"
        onplane(ids,3,hi[3]) && return "AIR_SYM_Z"
        any(onplane(ids,d,value) for (d,value) in ((1,hi[1]),(2,lo[2]),(2,hi[2]),(3,lo[3]))) &&
            return mode=="open" ? "RADIATION_OUTER" : "CAVITY_WALL"
        error("Peau d'air sans correspondant solide : interface non conforme")
    end
    for (b,(conn,kind)) in enumerate(zip(blocks,kinds))
        slots=conformal_face_slots(kind)
        for row in axes(conn,1),(side,pattern) in enumerate(slots)
            ids=collect(conn[row,pattern]);ncorner=length(ids)==6 ? 3 : 4
            key=Tuple(sort(ids[1:ncorner]));key in closed && error("Face non-manifold")
            if haskey(pending,key)
                old=pop!(pending,key);push!(closed,key)
                sort(old[4])==sort(ids) || error("Nœuds milieux différents sur une face partagée")
                if old[1]!=b
                    isfsi=old[1]==1 || b==1
                    name=isfsi ? label(old[4],1,true) : "AIR_INTERIOR"
                    push!(get!(patches,(name,old[1],b),Vector{Int}[]),old[4])
                    if isfsi
                        interface_count+=1;append!(fsi,ids)
                    end
                end
            else
                pending[key]=(b,offset+row,side,ids)
            end
        end
        offset+=size(conn,1)
    end
    for (_,owner) in pending
        b,_,_,ids=owner;name=label(ids,b)
        mode=="open" && b==1 && !(name in ("SOLID_SYM_X","SOLID_SYM_Z")) &&
            error("Face solide exposée à l'air mais non appariée : $name")
        push!(get!(patches,(name,b,0),Vector{Int}[]),ids)
    end
    fsi=sort!(unique(fsi))
    airnodes=sort!(unique(vcat(vec(blocks[2]),vec(blocks[3]))))
    fsi==intersect(collect(1:data.solid_nodes),airnodes) || error("Nœud partagé sans face FSI")
    length(unique(Tuple(round.(xyz[i,:];digits=12)) for i in axes(xyz,1)))==size(xyz,1) ||
        error("Nœuds géométriquement confondus avec des identifiants différents")
    note("Conformité $mode : $interface_count faces quadratiques ; $(length(fsi)) nœuds FSI communs ; aucune face d'air orpheline")
    return (;patches,fsi,interface_count,airnodes)
end

function write_conformal_gmsh(path,data,catalog;solid_only=false,fluid_only=false)
    gmsh.clear();gmsh.model.add("labyrinth_conformal")
    active=solid_only ? [1] : fluid_only ? [b for b in (2,3) if size(data.blocks[b],1)>0] :
        [b for b in 1:3 if size(data.blocks[b],1)>0]
    boundaries=Dict(b=>Int[] for b in active);surfaces=Tuple{Int,String,Vector{Vector{Int}}}[]
    tag=0
    for ((name,a,b),faces) in sort!(collect(catalog.patches);by=p->p.first)
        a in active || b in active || continue
        # Une interface interne à un domaine reste une face de raccord Gmsh.
        tag+=1;gmsh.model.addDiscreteEntity(2,tag)
        a in active && push!(boundaries[a],tag)
        b in active && push!(boundaries[b],-tag)
        push!(surfaces,(tag,name,faces))
    end
    for b in active;gmsh.model.addDiscreteEntity(3,b,boundaries[b]);end
    nodes=sort!(unique(reduce(vcat,[vec(data.blocks[b]) for b in active])))
    gmsh.model.mesh.addNodes(3,first(active),nodes,vec(permutedims(data.xyz[nodes,:])))
    offset=0
    for b in 1:3
        conn=data.blocks[b];ne=size(conn,1)
        b in active && gmsh.model.mesh.addElementsByType(b,b==3 ? 11 : 18,collect(offset+1:offset+ne),vec(permutedims(conn)))
        offset+=ne
    end
    physical=Dict{String,Vector{Int}}();etag=offset+1
    for (surf,name,faces) in surfaces
        for nn in (6,8)
            rows=filter(f->length(f)==nn,faces);isempty(rows) && continue
            conn=[row[j] for row in rows,j in 1:nn]
            gmsh.model.mesh.addElementsByType(surf,nn==6 ? 9 : 16,collect(etag:etag+length(rows)-1),vec(permutedims(conn)))
            etag+=length(rows)
        end
        push!(get!(physical,name,Int[]),surf)
        !solid_only && startswith(name,"FSI_") && push!(get!(physical,"INTERFACE_FSI",Int[]),surf)
        name=="FSI_INPUT_FACE" && push!(get!(physical,"INPUT_FACE",Int[]),surf)
        name=="FSI_OUTPUT_FACE" && push!(get!(physical,"OUTPUT_FACE",Int[]),surf)
    end
    for (name,tags) in physical
        pg=gmsh.model.addPhysicalGroup(2,tags);gmsh.model.setPhysicalName(2,pg,name)
    end
    1 in active && (pg=gmsh.model.addPhysicalGroup(3,[1]);gmsh.model.setPhysicalName(3,pg,"SOLIDE"))
    fluid=filter(!=(1),active)
    isempty(fluid) || (pg=gmsh.model.addPhysicalGroup(3,fluid);gmsh.model.setPhysicalName(3,pg,"FLUIDE"))
    gmsh.model.mesh.reclassifyNodes()
    # Les géométries quadratiques sont droites : leurs Jacobiennes sont
    # constantes dans chaque volume (extrusion et milieux exacts des arêtes).
    minimum_jacobian=Inf;volume=0.
    for b in active
        localcoords=b==3 ? [.25,.25,.25] : [1/3,1/3,0.]
        _,dets,_=gmsh.model.mesh.getJacobians(b==3 ? 11 : 18,localcoords,b)
        minimum(dets)>1e-20 || error("Jacobien non positif")
        minimum_jacobian=min(minimum_jacobian,minimum(dets))
        volume+=sum(dets)*(b==3 ? 1/6 : 1.)
    end
    # Le writer MSH2 renumérote sinon les nœuds après reclassifyNodes().
    # Pour le solide, chaque surface appartient à un seul groupe physique.
    gmsh.option.setNumber("Mesh.PreserveNumberingMsh2",solid_only ? 1 : 0)
    gmsh.option.setNumber("Mesh.MshFileVersion",solid_only ? 2.2 : 4.1)
    gmsh.option.setNumber("Mesh.SaveAll",0);gmsh.write(path)
    return (;minimum_jacobian,volume)
end

function conformal_abaqus_blocks(data)
    result=Matrix{Int}[]
    for (b,conn) in enumerate(data.blocks)
        nc=b==3 ? 4 : 6;kind=b==3 ? 11 : 18
        pairs=b==3 ? ((1,2),(2,3),(3,1),(1,4),(2,4),(3,4)) :
            ((1,2),(2,3),(3,1),(4,5),(5,6),(6,4),(1,4),(2,5),(3,6))
        edge_slot=Dict(minmax(a,c)=>nc+i for (i,(a,c)) in enumerate(conformal_edge_slots(kind,nc)))
        order=vcat(collect(1:nc),[edge_slot[minmax(a,c)] for (a,c) in pairs])
        push!(result,conn[:,order])
    end
    return result
end

function conformal_export_groups(data,catalog,abaqus)
    wanted=Dict{Tuple,String}()
    for ((name,_,_),faces) in catalog.patches
        for ids in faces;wanted[Tuple(sort(ids))]=name;end
    end
    groups=Dict{String,Vector{Tuple{Int,Int}}}();offset=0
    for (b,conn) in enumerate(abaqus)
        typ=b==3 ? "AC3D10" : "C3D15"
        for row in axes(conn,1),(side,slots) in enumerate(abaqus_quadratic_faces(typ))
            ids=conn[row,collect(slots)];name=get(wanted,Tuple(sort(ids)),"")
            isempty(name) && continue
            label=startswith(name,"FSI_") ? (b==1 ? "SOLID_FSI" : "FLUID_FSI") : name
            push!(get!(groups,label,Tuple{Int,Int}[]),(offset+row,side))
            if b==1
                for (port,y) in (("INPUT_FACE",-.108),("OUTPUT_FACE",.058))
                    all(abs(data.xyz[n,2]-y)<1e-9 for n in ids) &&
                        push!(get!(groups,port,Tuple{Int,Int}[]),(offset+row,side))
                end
            end
        end
        offset+=size(conn,1)
    end
    return groups
end

function write_conformal_inp(path,data,catalog;solid_only=false)
    abaqus=conformal_abaqus_blocks(data);groups=conformal_export_groups(data,catalog,abaqus)
    ns=data.solid_nodes;ne=size(abaqus[1],1);na=size(abaqus[2],1)+size(abaqus[3],1)
    list(io,ids)=foreach(i->println(io,join(ids[i:min(i+9,length(ids))],',')),1:10:length(ids))
    open(path,"w") do io
        println(io,"*HEADING\nQuart guide conforme (un seul identifiant par noeud FSI)\n*NODE")
        for n in 1:(solid_only ? ns : size(data.xyz,1))
            @printf(io,"%d, %.16e, %.16e, %.16e\n",n,data.xyz[n,1],data.xyz[n,2],data.xyz[n,3])
        end
        offset=0
        for (b,conn) in enumerate(abaqus)
            (solid_only && b!=1 || isempty(conn)) && continue
            kind=b==1 ? "C3D15" : b==2 ? "AC3D15" : "AC3D10"
            set=b==1 ? "SOLIDE" : b==2 ? "AIR_PRISMES" : "AIR_TETRAEDRES"
            println(io,"*ELEMENT, TYPE=$kind, ELSET=$set")
            for row in axes(conn,1);println(io,join(vcat(offset+row,conn[row,:]),','));end
            offset+=size(conn,1)
        end
        if !solid_only
            println(io,"*ELSET, ELSET=FLUIDE");list(io,collect(ne+1:ne+na))
            println(io,"*NSET, NSET=FSI_NOEUDS_COMMUNS");list(io,catalog.fsi)
        end
        for (name,pairs) in sort!(collect(groups);by=first)
            selected=solid_only ? filter(p->p[1]<=ne,pairs) : pairs;isempty(selected) && continue
            println(io,"*SURFACE, NAME=$name, TYPE=ELEMENT")
            for (e,s) in unique(selected);println(io,"$e, S$s");end
        end
        println(io,"*MATERIAL, NAME=SOLIDE\n*SOLID SECTION, ELSET=SOLIDE, MATERIAL=SOLIDE\n1.")
        if !solid_only
            println(io,"*MATERIAL, NAME=DOMAINE_AIR")
            for b in 2:3
                isempty(abaqus[b]) && continue
                name=b==2 ? "AIR_PRISMES" : "AIR_TETRAEDRES"
                println(io,"*SOLID SECTION, ELSET=$name, MATERIAL=DOMAINE_AIR\n1.")
            end
        end
    end
    return path
end

"""CDB bloqué natif : SOLID186, FLUID220 prismatiques et FLUID221 tétraédriques.
Les quinze nœuds distincts du prisme sont placés dans les vingt positions
ANSYS en répétant K=L=S, O=P=W et A=B. Aucune coque n'est ajoutée.
"""
function write_conformal_cdb(path,data,catalog;solid_only=false)
    blocks=conformal_abaqus_blocks(data)
    ns=data.solid_nodes;n=solid_only ? ns : size(data.xyz,1)
    ne=solid_only ? size(blocks[1],1) : sum(size(b,1) for b in blocks)
    component(io,name,type,ids)=begin
        isempty(ids) && return
        println(io,"CMBLOCK,$name,$type,$(length(ids))\n(8i10)")
        for first in 1:8:length(ids)
            for id in ids[first:min(first+7,length(ids))];@printf(io,"%10d",id);end
            println(io)
        end
    end
    open(path,"w") do io
        println(io,"! SI units. Shared nodes at the complete quadratic FSI.\n/PREP7\nET,1,186\nKEYOPT,1,2,1")
        if !solid_only;println(io,"ET,2,220\nKEYOPT,2,2,0\nET,3,221\nKEYOPT,3,2,0");end
        println(io,"MP,EX,1,1.49E9\nMP,PRXY,1,.42\nMP,DENS,1,1210")
        solid_only || println(io,"MP,DENS,2,1.2043\nMP,SONC,2,343")
        println(io,"NBLOCK,6,SOLID,$n,$n\n(3i9,6e21.13)")
        for i in 1:n
            @printf(io,"%9d%9d%9d",i,0,0)
            for value in (data.xyz[i,1],data.xyz[i,2],data.xyz[i,3],0.,0.,0.);@printf(io,"%21.13E",value);end
            println(io)
        end
        @printf(io,"%9d\n",-1);println(io,"EBLOCK,19,SOLID,$ne,$ne\n(19i9)")
        offset=0
        for (b,conn) in enumerate(blocks)
            solid_only && b!=1 && continue
            for row in axes(conn,1)
                a=conn[row,:]
                nodes=b==3 ? a : a[[1,2,3,3,4,5,6,6,7,8,3,9,10,11,6,12,13,14,15,15]]
                fields=vcat(b==1 ? 1 : 2,b,0,0,0,0,0,0,length(nodes),0,offset+row,nodes)
                for first in 1:19:length(fields)
                    for value in fields[first:min(first+18,length(fields))];@printf(io,"%9d",value);end
                    println(io)
                end
            end
            offset+=size(conn,1)
        end
        @printf(io,"%9d\n",-1)
        es=size(blocks[1],1);component(io,"SOLIDE","ELEM",collect(1:es))
        solid_only || component(io,"FLUIDE","ELEM",collect(es+1:ne))
        solid_only || component(io,"FSI_NOEUDS_COMMUNS","NODE",catalog.fsi)
        for (name,d,value) in (("INPUT_FACE",2,-.108),("OUTPUT_FACE",2,.058),("SOLID_SYM_X",1,0.),("SOLID_SYM_Z",3,-.0365))
            component(io,name,"NODE",findall(i->abs(data.xyz[i,d]-value)<1e-9,1:ns))
        end
        println(io,"ALLSEL,ALL\nFINISH")
    end
    return path
end

"""Créer les deux maillages conformes et leurs exports, sans toucher à ansys125.
Les couches Z sont conservées. Le pas XY est explicite et le budget porte
sur les identifiants uniques du fichier combiné, pas sur une somme doublant
les nœuds de l'interface. Aucun calcul FRF n'est lancé par cette fonction.
"""
function prepare_conformal_ansys125(;case_name="ansys125_conforme",h_xy=.0031,n_core=4,n_plate=2,
        near_size=.008,far_size=343/12000,max_nodes=125000,max_elements=125000,paths=study_paths())
    occursin(r"^[A-Za-z0-9_-]+$",case_name) || error("Nom de cas invalide")
    min(h_xy,near_size,far_size)>0 && n_core>0 && n_plate>0 || error("Paramètres de maillage invalides")
    far_size<=343/12000*(1+1e-12) || error("Cible acoustique supérieure à c/(6fmax)")
    out=joinpath(paths.ansys_exports,case_name)
    ready=joinpath(out,"conforme_ready.jls")
    settings=(;h_xy,n_core,n_plate,near_size,far_size,max_nodes,max_elements,
        step_sha256=bytes2hex(open(sha256,paths.step_file)))
    if isfile(ready)
        old=deserialize(ready);old.settings==settings || error("Nouveaux paramètres : choisir un autre nom de cas")
        all(isfile,old.files) || error("Export conforme incomplet")
        note("Maillages conformes déjà vérifiés : $out");return old
    end
    # Un cas existant sans certificat conforme ne doit jamais être écrasé.
    for dir in (out,joinpath(paths.meshes,case_name),joinpath(paths.air,case_name))
        isdir(dir) && !isempty(readdir(dir)) && error("Dossier déjà utilisé : $dir ; choisir un nouveau nom de cas")
    end
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",3)
        section=conformal_section(paths.step_file,h_xy;near_size,far_size)
        lower=conformal_lower_air(section)
        data=Dict(mode=>conformal_quadratic(conformal_linear_blocks(section,mode,n_core,n_plate,
            mode=="open" ? lower : nothing)) for mode in ("closed","open"))
        for (mode,d) in data
            n=size(d.xyz,1);ne=sum(size(b,1) for b in d.blocks)
            note("Budget conforme $mode : $n nœuds uniques / $ne volumes")
            n<=max_nodes && ne<=max_elements || error("Budget dépassé ($mode : $n/$ne) : augmenter h_xy dans un nouveau cas")
        end
        ns=data["closed"].solid_nodes
        ns==data["open"].solid_nodes && data["closed"].blocks[1]==data["open"].blocks[1] &&
            maximum(abs.(data["closed"].xyz[1:ns,:]-data["open"].xyz[1:ns,:]))<1e-12 ||
            error("Solides différents entre les deux cas")
        solid=data["closed"]
        function ports(y)
            sort!([Tuple(round.(solid.xyz[i,[1,3]];digits=10)) for i in 1:ns if abs(solid.xyz[i,2]-y)<1e-9])
        end
        ports(-.108)==ports(.058) || error("Ports X/Z non appariés")
        catalogs=Dict(mode=>conformal_catalog(d,mode) for (mode,d) in data)
        meshdir=joinpath(paths.meshes,case_name);mkpath(meshdir);mkpath(out)
        files=String[];reports=NamedTuple[]
        solidfile=joinpath(meshdir,"quarter_prism15.msh")
        solidmetrics=write_conformal_gmsh(solidfile,solid,catalogs["closed"];solid_only=true)
        relative_volume_error=abs(solidmetrics.volume/section.cad_volume-1)
        relative_volume_error<.005 || error("Écart volumique solide/STEP supérieur à 0,5 %")
        checkpoint(joinpath(meshdir,"mesh.jls"),(;nodes=solid.xyz[1:ns,:],elements=solid.blocks[1],element_type=:Pri15,
            volume=solidmetrics.volume,cad_volume=section.cad_volume,relative_volume_error,h_xy,n_core,n_plate,
            input_is_quarter=false,full_model=false,conformal=true,source_step=paths.step_file,source_step_sha256=settings.step_sha256))
        write(joinpath(meshdir,"mesh_info.txt"),"nodes=$ns\nelements=$(size(solid.blocks[1],1))\nelement_type=Pri15\nh_xy_m=$h_xy\ncore_layers=$n_core\nplate_extension_layers=$n_plate\nconformal=true\n")
        push!(files,solidfile)
        for ext in ("inp","cdb")
            file=joinpath(out,"quarter_prism15."*ext)
            ext=="inp" ? write_conformal_inp(file,solid,catalogs["closed"];solid_only=true) :
                write_conformal_cdb(file,solid,catalogs["closed"];solid_only=true)
            push!(files,file)
        end
        for mode in ("closed","open")
            d=data[mode];catalog=catalogs[mode];airdir=joinpath(paths.air,case_name,"air_$(mode)_q2");mkpath(airdir)
            combined=joinpath(airdir,"solid_with_air.msh")
            metrics=write_conformal_gmsh(combined,d,catalog);push!(files,combined)
            afile=joinpath(airdir,"air.msh");write_conformal_gmsh(afile,d,catalog;fluid_only=true);push!(files,afile)
            map=zeros(Int,size(d.xyz,1));map[catalog.airnodes]=eachindex(catalog.airnodes)
            lo,hi=air_bounds(mode)
            checkpoint(joinpath(airdir,"mesh.jls"),(;xyz=d.xyz[catalog.airnodes,:],prisms=map[d.blocks[2]],tet=map[d.blocks[3]],
                solid_to_global=collect(1:ns),fluid_to_global=catalog.airnodes,fsi_global=catalog.fsi,
                mode,lo,hi,element_order=2,element_type=mode=="open" ? :Pri15_Tet10 : :Pri15,geometry_order=1,
                conformal=true,h_xy,n_core,n_plate,near_size,far_size,mesh_scale=1.,min_size=.0012,max_size=far_size,
                curvature_points=12,algorithm3d=1,extend_boundary=0,input_is_quarter=false,full_model=false,
                source_step=paths.step_file,source_step_sha256=settings.step_sha256))
            checkpoint(joinpath(airdir,"combined_mesh.jls"),(;d...,mode,settings,interface=catalog,metrics))
            for ext in ("inp","cdb")
                file=joinpath(out,"quarter_prism15_$(mode)_with_air."*ext)
                ext=="inp" ? write_conformal_inp(file,d,catalog) : write_conformal_cdb(file,d,catalog)
                push!(files,file)
            end
            commandfile=joinpath(out,"quarter_prism15_$(mode)_fsi.dat")
            write_conformal_fsi_commands(commandfile,d,catalog);push!(files,commandfile)
            report=(;mode,solid_nodes=ns,air_nodes=length(catalog.airnodes),shared_fsi_nodes=length(catalog.fsi),
                total_unique_nodes=size(d.xyz,1),solid_elements=size(d.blocks[1],1),
                air_prisms=size(d.blocks[2],1),air_tetrahedra=size(d.blocks[3],1),total_elements=sum(size(b,1) for b in d.blocks),
                fsi_faces=catalog.interface_count,unmatched_fsi_faces=0,minimum_jacobian=metrics.minimum_jacobian)
            push!(reports,report)
            open(joinpath(airdir,"mesh_info.txt"),"w") do io
                for (key,value) in pairs(report);println(io,"$key=$value");end
                println(io,"interface_gap_m=0\nconformal_quadratic_nodes=true\nair_target_m=$far_size")
            end
        end
        open(joinpath(out,"verification_conformite.csv"),"w") do io
            println(io,join(string.(keys(first(reports))),','))
            for report in reports;println(io,join(values(report),','));end
        end
        write(joinpath(out,"README_IMPORT.md"),"""
        # Quart guidé : maillages CONFORMES solide/air

        Les deux cas utilisent exactement le même solide ($ns nœuds).
        Section solide cible : $(1000h_xy) mm ; cœur : $n_core couches Z ; plaques : $n_plate couches.
        Les faces FSI ET tous leurs nœuds milieux ont les mêmes identifiants dans les deux domaines.
        Le nombre Student est total_unique_nodes, sans compter deux fois les nœuds partagés.
        Les vérifications figurent dans verification_conformite.csv (aucune face FSI orpheline).

        Ouvrir les fichiers combinés *_with_air.cdb dans External Model (format bloqué natif).
        Un fichier combiné par système ; ne pas importer séparément les deux domaines.
        Unités SI : mètres, kilogrammes, secondes. Conserver les nœuds communs.
        Regrouper les corps par matériau, sans fusionner les matériaux : SOLIDE (1), AIR (2).
        SOLID186 et FLUID220 représentent les prismes quadratiques à 15 nœuds distincts ;
        FLUID221 représente les tétraèdres quadratiques de l'air extérieur inférieur.
        Les identifiants des nœuds FSI sont communs : le couplage acoustique conforme natif
        peut identifier leur adjacence. Les régions physiques et les conditions acoustiques
        restent à configurer dans Mechanical. Aucun contact non conforme n'a été créé.
        Le composant FSI_NOEUDS_COMMUNS permet de contrôler visuellement ces nœuds.
        Les fichiers *_fsi.dat permettent aussi de marquer exactement les faces fluides
        par SFE, sans sélection de faces géométriques. Pour les utiliser, conserver les
        identifiants d'origine dans External Model : Renumbering Method=Offset,
        Node Offset=0 et Element Offset=0. Ces commandes ne créent aucun élément.

        Les .inp contiennent les mêmes nœuds et volumes (C3D15, AC3D15 et AC3D10),
        sans élément de peau. Le CDB fournit les types acoustiques ANSYS explicitement.
        L'interface conforme ne garantit pas le fractionnement des faces géométriques
        synthétisées par Mechanical ; elle garantit la continuité du maillage à l'interface.

        La cible de taille fluide reste c/(6*fmax) = $(1000far_size) mm ; taille cible, non
        plafond de chaque arête réelle. Le maillage suit les mêmes plans de symétrie qu'avant.
        Les courbes de l'ancien cas ansys125 n'ont pas été recalculées et restent associées
        à leur ancien maillage. Ces nouveaux maillages sont conservés dans ansys125_conforme.
        Le solveur acoustique V2 limité aux Tet10 doit être étendu aux blocs Pri15 avant
        de lancer une nouvelle FRF HomoLib sur ce cas mixte ; aucun bloc ne doit être ignoré.

        Génération : prepare_conformal_ansys125() dans maillage.jl. Aucun fichier sur D requis.
        """)
        result=(;settings,reports,files);checkpoint(ready,result)
        note("Exports conformes vérifiés : $out")
        return result
    end
end
function write_conformal_fsi_commands(path,data,catalog)
    abaqus=conformal_abaqus_blocks(data);groups=conformal_export_groups(data,catalog,abaqus)
    ns=size(abaqus[1],1);np=size(abaqus[2],1)
    open(path,"w") do io
        println(io,"! FSI sur les seules faces fluides du maillage conforme.")
        println(io,"! External Model : renumerotation Offset, Node Offset=0, Element Offset=0.")
        println(io,"! Ajouter ces commandes apres affectation des regions physiques acoustique/solide.")
        println(io,"ALLSEL,ALL")
        for (element,side) in get(groups,"FLUID_FSI",Tuple{Int,Int}[])
            native=element<=ns+np ? (1,6,2,3,5)[side] : side
            println(io,"SFE,$element,$native,FSI")
        end
        println(io,"ALLSEL,ALL")
    end
    return path
end

# Lancement personnel VS Code : nouveau cas conforme, sous le budget Student.
# Les anciens maillages ansys125 et leurs résultats ne sont pas remplacés.
if abspath(PROGRAM_FILE)==(@__FILE__) || (isinteractive() && isempty(ARGS))
    prepare_conformal_ansys125()
end
