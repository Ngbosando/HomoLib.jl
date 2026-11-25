# Assemblage K/M du solide, H/M de l’air et couplage d’interface.
# Inclusion sans calcul automatique.
using Gmsh: gmsh
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
import HomoLib
using HomoLib: acoustic_reference, acoustic_coordinates, precompute_acoustic_volume,
    precompute_acoustic_surface, assemble_acoustic, assemble_acoustic_boundary,
    assemble_fsi, match_mesh_nodes
using NearestNeighbors, StaticArrays, UUIDs, Libdl
isdefined(@__MODULE__, :require_fsi_numbering) || include(joinpath(@__DIR__, "parametres.jl"))

function nodal_dissection(elements, node_count, free)
    # Réordonner le graphe des nœuds, puis regrouper leurs composantes x/y/z.
    # Cela réduit le remplissage de Cholesky ; aucun degré de liberté physique
    # n'est supprimé par ce réordonnancement.
    ne = size(elements, 1)
    nn = size(elements, 2)
    pairs = nn * (nn - 1) * ne
    I = Vector{Int32}(undef, pairs)
    J = similar(I)
    q = 0
    for e in axes(elements, 1), a = 1:nn-1, b = a+1:nn
        i = Int32(elements[e, a])
        j = Int32(elements[e, b])
        q += 1
        I[q] = i
        J[q] = j
        q += 1
        I[q] = j
        J[q] = i
    end
    graph = SparseMatrixCSC{Bool,Int32}(sparse(I, J, trues(q), node_count, node_count, |))
    I = nothing
    J = nothing
    GC.gc()
    xadj = graph.colptr .- Int32(1)
    adj = graph.rowval .- Int32(1)
    perm = Vector{Int32}(undef, node_count)
    inverse = similar(perm)
    metis = Base.require(Base.PkgId(UUID("d00139f3-1899-568f-a2f0-47f597d42d70"), "METIS_jll"))
    code = Libdl.dlopen(metis.libmetis) do handle
        node_nd = Libdl.dlsym(handle, :METIS_NodeND)
        ccall(
            node_nd,
            Cint,
            (Ref{Int32}, Ptr{Int32}, Ptr{Int32}, Ptr{Int32}, Ptr{Int32}, Ptr{Int32}, Ptr{Int32}),
            Int32(node_count),
            xadj,
            adj,
            C_NULL,
            C_NULL,
            perm,
            inverse,
        )
    end
    code == 1 || error("METIS_NodeND failed with code=$code")
    p = Int.(perm) .+ 1
    isperm(p) || error("Invalid METIS node permutation")
    index = zeros(Int, 3node_count)
    index[free] = eachindex(free)
    dof_perm = Int[]
    sizehint!(dof_perm, length(free))
    for n in p, k = 3n-2:3n
        index[k] > 0 && push!(dof_perm, index[k])
    end
    isperm(dof_perm) || error("Invalid expanded displacement permutation")
    println(
        "METIS nodal ordering: $node_count nodes, $(length(dof_perm)) free displacement coordinates",
    )
    flush(stdout)
    dof_perm
end

"""Intégrales nodales cohérentes Tri6/Quad8, y compris les poids négatifs Quad8."""
function surface_weights(nodes,lookup,y)
    w=zeros(size(nodes,1))
    for (_,surface) in gmsh.model.getEntities(2)
        types,_,connect=gmsh.model.mesh.getElements(2,surface)
        for (kind,raw) in zip(types,connect)
            _,_,_,nn,_,_=gmsh.model.mesh.getElementProperties(kind)
            faces=reshape(Int.(raw),nn,:)
            localpoints,qw=gmsh.model.mesh.getIntegrationPoints(kind,"Gauss5")
            _,phi,_=gmsh.model.mesh.getBasisFunctions(kind,localpoints,"Lagrange")
            basis=reshape(phi,nn,length(qw))
            _,detj,_=gmsh.model.mesh.getJacobians(kind,localpoints,surface)
            jac=reshape(detj,length(qw),:)
            for e in axes(faces,2)
                ids=[lookup[n] for n in faces[:,e]]
                all(abs(nodes[n,2]-y)<1e-9 for n in ids) || continue
                w[ids] .+= basis*(qw.*jac[:,e])
            end
        end
    end
    isapprox(sum(w),0.0667*0.052;rtol=1e-8) || error("Aire de chargement incorrecte")
    return w
end

function read_existing_mesh(cfg=solid_config())
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1)
        gmsh.open(cfg.mesh_file)
        tags,coords,_=gmsh.model.mesh.getNodes()
        order=sortperm(tags);tags=tags[order]
        nodes=permutedims(reshape(coords,3,:))[order,:]
        lookup=Dict(Int(t)=>i for (i,t) in enumerate(tags))
        cfg.min_nodes<=length(tags)<=cfg.max_nodes || error("Plafond de nœuds dépassé")
        types,_,connect=gmsh.model.mesh.getElements(3)
        kind=only(types)
        family=get(Dict(18=>:Pri15,13=>:Pri18,6=>:Pri6,11=>:Tet10),kind,nothing)
        isnothing(family) && error("Type solide non pris en charge : $kind")
        _,_,_,nn,refs,_=gmsh.model.mesh.getElementProperties(kind)
        raw=permutedims(reshape(Int.(only(connect)),nn,:))
        if kind==11
            xyz=permutedims(reshape(refs,3,:))
            perm=[only(findall(i->norm(xyz[i,:]-[b,c,d]/2)<1e-10,axes(xyz,1))) for (_,b,c,d) in HomoLib._tet_nodes(Val(2))]
            raw=raw[:,perm]
        end
        elements=map(t->lookup[t],raw)
        size(elements,1)<=cfg.max_elements || error("Plafond d'éléments dépassé")
        win=surface_weights(nodes,lookup,-0.108);wout=surface_weights(nodes,lookup,0.058)
        fixed=Int[]
        for n in axes(nodes,1)
            abs(nodes[n,1])<1e-9 && push!(fixed,3n-2)
            abs(nodes[n,3]+0.0365)<1e-9 && push!(fixed,3n)
            if abs(nodes[n,2]+0.108)<1e-9 || abs(nodes[n,2]-0.058)<1e-9
                push!(fixed,3n-2);push!(fixed,3n)
            end
        end
        return (;nodes,elements,win,wout,fixed,area=sum(win),element_type=family)
    end
end

function solid_mesh_volume(nodes,elements,element_type)
    if element_type==:Tet10
        corners=findall(t->maximum(t)==2,HomoLib._tet_nodes(Val(2)))
        return sum(abs(tetrahedron_volume(nodes,(e[corners[k]] for k in 1:4)...)) for e in eachrow(elements))
    end
    return sum(abs(tetrahedron_volume(nodes,e[a],e[b],e[c],e[d])) for e in eachrow(elements) for (a,b,c,d) in ((1,2,3,4),(2,3,5,4),(3,5,6,4)))
end

function assemble_quarter(mesh, cfg = solid_config())
    BLAS.set_num_threads(cfg.blas_threads)
    mkpath(cfg.cache_dir)
    nodes = mesh.nodes
    el = mesh.elements
    nd = 3size(nodes, 1)
    free = setdiff(1:nd, mesh.fixed)
    nf = length(free)
    freeindex = zeros(Int, nd)
    freeindex[free] = 1:nf
    # Accélération 1 : assembler de petits blocs, puis fusionner des blocs
    # de tailles comparables (arbre binaire). L'ancien K += bloc global
    # recopiait les matrices de plus en plus grandes et saturait la RAM.
    # Ne conserver que le triangle supérieur : Symmetric reconstitue l'action
    # complète sans stocker deux fois les mêmes coefficients physiques.
    parts = Dict{Int,Tuple{SparseMatrixCSC{Float64,Int},SparseMatrixCSC{Float64,Int}}}()
    mat = ElasticMaterial(3; E = cfg.E, ν = cfg.nu, ρ = cfg.density)
    function chunk(rows)
        used = sort!(unique(vec(el[rows, :])))
        lookup = Dict(n => i for (i, n) in enumerate(used))
        localel = map(n -> lookup[n], el[rows, :])
        xyz = nodes[used, :]
        geom = precompute_geometric_data(mesh.element_type, 5, 3, localel, xyz, mat)
        all(j -> j[1] > 0, geom.jacobian_transformation_data) || error("Invalid Jacobian")
        asm = assemble_KMF(localel, xyz, mat, 3, geom; compute_mass = :consistent)
        dofs = freeindex[[3(n - 1) + d for n in used for d = 1:3]]
        function upper_free(A)
            dropzeros!(A)
            i, j, v = findnz(A)
            ii = dofs[i]
            jj = dofs[j]
            mask = (ii .> 0) .& (jj .> 0) .& (ii .<= jj)
            sparse(ii[mask], jj[mask], v[mask], nf, nf)
        end
        return upper_free(asm.K), upper_free(asm.M)
    end
    for first = 1:cfg.assembly_chunk:size(el, 1)
        rows = first:min(first + cfg.assembly_chunk - 1, size(el, 1))
        Kc, Mc = chunk(rows)
        level = 0
        while haskey(parts, level)
            Ka, Ma = pop!(parts, level)
            Kc = Ka + Kc
            Mc = Ma + Mc
            Ka = nothing
            Ma = nothing
            level += 1
        end
        parts[level] = (Kc, Mc)
        Kc = nothing
        Mc = nothing
        if first == 1 || first % 15000 == 1 || last(rows) == size(el, 1)
            note("Assembly $(last(rows))/$(size(el,1))")
            GC.gc()
        end
    end
    K = spzeros(nf, nf)
    M = spzeros(nf, nf)
    for level in sort!(collect(keys(parts)))
        Ka, Ma = pop!(parts, level)
        K += Ka
        M += Ma
        Ka = nothing
        Ma = nothing
        GC.gc()
    end
    all(diag(M) .> 0) || error("Nonpositive assembled mass")
    rigid_free = Float64.(mod1.(free, 3) .== 2)
    expected_mass = cfg.density * solid_mesh_volume(nodes,el,mesh.element_type)
    actual_mass = dot(rigid_free, Symmetric(M, :U) * rigid_free)
    isapprox(actual_mass, expected_mass; rtol = 1e-9) ||
        error("Assembled mass disagrees with mesh volume: $actual_mass / $expected_mass")
    note("Upper-triangle assembly: mass in rigid Y translation=$actual_mass kg")
    f = zeros(nd)
    ci = zeros(nd)
    co = zeros(nd)
    rigid = zeros(nd)
    f[2:3:end] = mesh.win
    ci[2:3:end] = mesh.win / mesh.area
    co[2:3:end] = mesh.wout / mesh.area
    rigid[2:3:end] .= 1
    checkpoint(joinpath(cfg.cache_dir, "K.jls"), K)
    K = nothing
    GC.gc()
    checkpoint(joinpath(cfg.cache_dir, "M.jls"), M)
    M = nothing
    GC.gc()
    ordering = nodal_dissection(el, size(nodes, 1), free)
    checkpoint(joinpath(cfg.cache_dir, "permutation.jls"), ordering)
    tangential_free = findall(
        d ->
            mod1(d, 3) != 2 && (
                abs(nodes[cld(d, 3), 2] + 0.108) < 1e-9 || abs(nodes[cld(d, 3), 2] - 0.058) < 1e-9
            ),
        free,
    )
    checkpoint(
        joinpath(cfg.cache_dir, "operators.jls"),
        (;
            f = f[free],
            ci = ci[free],
            co = co[free],
            rigid = rigid[free],
            nodes = size(nodes, 1),
            elements = size(el, 1),
            tangential_free,
            upper_storage = true,
        ),
    )
end


function prepare_nodal_ordering(mesh_file,cache_dir)
    mesh=read_existing_mesh(solid_config(;mesh_file,cache_dir))
    free=setdiff(1:3size(mesh.nodes,1),mesh.fixed)
    p=nodal_dissection(mesh.elements,size(mesh.nodes,1),free)
    checkpoint(joinpath(cache_dir,"permutation.jls"),p)
    return p
end

point(x, i) = SVector(x[i, 1], x[i, 2], x[i, 3])
key3(a, b, c) = Tuple(sort([a, b, c]))

"""Adapter les conditions PML historiques ; l'intégration est dans HomoLib."""
function assemble_air(mesh;chunk_size=1024,integration_degree=7)
    hasproperty(mesh,:conformal) && mesh.conformal &&
        return assemble_conformal_air(mesh;chunk_size,integration_degree)
    nn=size(mesh.tet,2);nn in (4,10) || error("Tet4/Tet10 attendus")
    data=precompute_acoustic_volume(nn==10 ? :Tet10 : :Tet4,mesh.tet,mesh.xyz;integration_degree)
    stretching=mesh.mode=="open" ? (p -> begin
        distance=SVector(max(p[1]-.1467,0.),max(-.188-p[2],p[2]-.138,0.),max(-.1685-p[3],0.))
        one(ComplexF64) .- 6im.*(distance./.1).^2
    end) : nothing
    a=assemble_acoustic(data;chunk_size,stretching)
    n=size(mesh.xyz,1)
    dir=isnothing(stretching) ? Int[] : findall(i->abs(mesh.xyz[i,1]-mesh.hi[1])<1e-8 ||
        abs(mesh.xyz[i,2]-mesh.lo[2])<1e-8 || abs(mesh.xyz[i,2]-mesh.hi[2])<1e-8 ||
        abs(mesh.xyz[i,3]-mesh.lo[3])<1e-8,1:n)
    keep=setdiff(1:n,dir);all(>(0),diag(a.M0)) || error("Masse acoustique non positive")
    restrict(A)=length(keep)==n ? A : A[keep,keep]
    H=restrict(a.H);M0=restrict(a.M0)
    return (;H,H0=isnothing(stretching) ? H : restrict(a.H0),
        M=isnothing(stretching) ? M0 : restrict(a.M),M0,keep,volume=a.volume,
        min_jacobian=a.min_jacobian,element_type=nn==10 ? :Tet10 : :Tet4,integration_degree)
end

"""Facettes Tri6/Quad8 et numérotation stable par tag pour la base du solide."""
function solid_surface(cfg=air_config())
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1);gmsh.open(cfg.solid_mesh)
        tags,coords,_=gmsh.model.mesh.getNodes();order=sortperm(tags)
        xyz=permutedims(reshape(coords,3,:))[order,:]
        lookup=Dict(Int(tags[k])=>i for (i,k) in enumerate(order))
        faces=Vector{Int}[]
        for (_,s) in gmsh.model.getEntities(2)
            groups=gmsh.model.getPhysicalGroupsForEntity(2,s)
            any(g->gmsh.model.getPhysicalName(2,g) in ("SYM_X","SYM_Z"),groups) && continue
            types,_,connect=gmsh.model.mesh.getElements(2,s)
            for (kind,raw) in zip(types,connect)
                kind in (9,16) || continue
                nn=kind==9 ? 6 : 8
                for row in eachcol(reshape(Int.(raw),nn,:))
                    push!(faces,[lookup[n] for n in row])
                end
            end
        end
        isempty(faces) && error("Facettes quadratiques du solide absentes")
        fixed=Int[]
        for i in axes(xyz,1)
            abs(xyz[i,1])<1e-9 && push!(fixed,3i-2)
            abs(xyz[i,3]+0.0365)<1e-9 && push!(fixed,3i)
            if abs(xyz[i,2]+0.108)<1e-9 || abs(xyz[i,2]-0.058)<1e-9
                push!(fixed,3i-2);push!(fixed,3i)
            end
        end
        free=setdiff(1:3size(xyz,1),fixed);index=zeros(Int,3size(xyz,1));index[free]=eachindex(free)
        return (;xyz,faces,index,node_tags=Int.(tags[order]))
    end
end

function structural_surface_catalog(solid)
    n=length(solid.faces)
    origins=Vector{SVector{3,Float64}}(undef,n);U=similar(origins);V=similar(origins);normal=similar(origins)
    inverse_metric=zeros(3,n);centers=zeros(3,n)
    for (k,ids) in enumerate(solid.faces)
        nc=length(ids)==6 ? 3 : 4
        a=point(solid.xyz,ids[1]);u=point(solid.xyz,ids[2])-a;v=point(solid.xyz,ids[nc])-a
        if nc==4
            norm(a+point(solid.xyz,ids[3])-point(solid.xyz,ids[2])-point(solid.xyz,ids[4]))<1e-9 ||
                error("Le couplage de cette étude attend des faces Quad8 parallélogrammes")
        end
        for j in 1:nc
            norm(point(solid.xyz,ids[nc+j])-(point(solid.xyz,ids[j])+point(solid.xyz,ids[mod1(j+1,nc)]))/2)<1e-9 ||
                error("Facette structurelle courbe : adapter la projection géométrique avant couplage")
        end
        nn=cross(u,v);norm(nn)>1e-20 || error("Facette structurelle dégénérée")
        origins[k]=a;U[k]=u;V[k]=v;normal[k]=nn/norm(nn)
        uu,vv,uv=dot(u,u),dot(v,v),dot(u,v);den=uu*vv-uv^2
        inverse_metric[:,k]=[vv/den,-uv/den,uu/den]
        centers[:,k]=sum(point(solid.xyz,ids[j]) for j in 1:nc)/nc
    end
    return (;origins,U,V,normal,inverse_metric,tree=KDTree(centers))
end

function project_structural_face(p,k,solid,catalog)
    a,u,v=catalog.origins[k],catalog.U[k],catalog.V[k]
    d=p-a;du,dv=dot(d,u),dot(d,v);g=catalog.inverse_metric
    b=g[1,k]*du+g[2,k]*dv;c=g[2,k]*du+g[3,k]*dv
    if length(solid.faces[k])==8
        b,c=clamp(b,0.0,1.0),clamp(c,0.0,1.0)
        return norm(p-a-b*u-c*v),HomoLib.shape_functions(HomoLib.Quad8(),2b-1,2c-1)[1]
    end
    if b<0 || c<0 || b+c>1
        distance=Inf;bestb=0.0;bestc=0.0
        for (origin,edge,b0,c0,db,dc) in ((a,u,0.,0.,1.,0.),(a,v,0.,0.,0.,1.),(a+u,v-u,1.,0.,-1.,1.))
            t=clamp(dot(p-origin,edge)/dot(edge,edge),0.0,1.0)
            error=norm(p-origin-t*edge)
            if error<distance;distance=error;bestb=b0+t*db;bestc=c0+t*dc;end
        end
        b,c=bestb,bestc
    end
    return norm(p-a-b*u-c*v),HomoLib.shape_functions(HomoLib.Tri6(),b,c)[1]
end

function locate_structural_face(p,nsurf,solid,catalog;limit=0.00075)
    best=Inf;bestk=0;bestshape=Float64[]
    for count in (32,256)
        nearby,_=knn(catalog.tree,p,min(count,length(solid.faces)),true)
        for k in nearby
            dot(catalog.normal[k],nsurf)>0.2 || continue
            distance,shape=project_structural_face(p,k,solid,catalog)
            if distance<best;best=distance;bestk=k;bestshape=shape;end
            distance<1e-11 && return k,shape,distance
        end
        best<=limit && return bestk,bestshape,best
    end
    error("Projection fluide/solide hors tolérance à $p : $(1000best) mm")
end

function surface_basis(Q,index,ids)
    return ntuple(3) do d
        [index[3ids[a]-3+d]==0 ? 0.0 : Q[index[3ids[a]-3+d],r] for a in eachindex(ids),r in axes(Q,2)]
    end
end

"""Intégrer p * (u·n) directement dans la base solide, avec la même matrice transposée en retour."""
function interface_coupling(mesh,solid,Q;integration_degree=7,projection_limit=0.00075,return_info=false)
    size(Q,1)==maximum(solid.index) || error("Base/numérotation/contraintes du solide incompatibles")
    nf=size(mesh.tri,2);nf in (3,6) || error("Tri3/Tri6 attendus sur le fluide")
    reference=acoustic_reference(nf==6 ? :Tri6 : :Tri3;integration_degree)
    catalog=structural_surface_catalog(solid)
    C=zeros(size(Q,2),size(mesh.xyz,1));trace=zeros(size(Q,2))
    cache=Dict{Int,NTuple{3,Matrix{Float64}}}()
    area=0.0;max_projection=0.0;flux=zeros(3);matched=0
    for j in axes(mesh.tri,1)
        mesh.boundary_groups[j]==1 || continue
        ids=view(mesh.tri,j,:);X=acoustic_coordinates(mesh.xyz,ids,Val(nf));empty!(cache)
        for q in eachindex(reference.w)
            N=reference.N[q];J=X*transpose(reference.D[q]);n=-cross(J[:,1],J[:,2]);measure=norm(n)
            nsurf=n/measure;p=X*N
            k,shape,projection=locate_structural_face(p,nsurf,solid,catalog;limit=projection_limit)
            max_projection=max(max_projection,projection)
            nodal=get!(cache,k) do
                surface_basis(Q,solid.index,solid.faces[k])
            end
            fill!(trace,0)
            for d in 1:3;mul!(trace,transpose(nodal[d]),shape,nsurf[d],1.0);end
            w=reference.w[q]*measure
            for a in 1:nf,r in eachindex(trace);C[r,ids[a]]+=w*N[a]*trace[r];end
            area+=w;flux.+=reference.w[q].*n
        end
        matched+=1
        matched%2000==0 && note("FSI : $matched facettes intégrées")
    end
    matched>0 || error("Aucune interface fluide/solide intégrée")
    abs(flux[2])<1e-6*area || error("Bilan des normales Y de l'interface incorrect : $(flux[2])")
    note("FSI Tri$nf → Tri6/Quad8 : $matched faces ; aire=$area m² ; projection max=$(1000max_projection) mm")
    return return_info ? (;C,area,matched,max_projection,flux) : C
end

function acoustic_operator_signature(mesh,dir,cfg)
    if hasproperty(mesh,:conformal) && mesh.conformal
        return (;mesh_mtime=mtime(joinpath(dir,"mesh.jls")),
            combined_mtime=mtime(joinpath(dir,"combined_mesh.jls")),nodes=size(mesh.xyz,1),
            prisms=size(mesh.prisms,1),tetrahedra=size(mesh.tet,1),
            integration_degree=cfg.integration_degree,boundary_model=mesh.mode=="open" ? cfg.boundary_model : :rigid,
            kernel=:conformal_hybrid_q2_v1)
    end
    return (;mesh_mtime=mtime(joinpath(dir,"mesh.jls")),nodes=size(mesh.xyz,1),
        elements=size(mesh.tet,1),element_nodes=size(mesh.tet,2),
        integration_degree=cfg.integration_degree,kernel=:isoparametric_pressure_v2)
end

"""Réutiliser les matrices indépendantes de la base solide, sans duplication sur disque."""
function acoustic_operators(mesh,dir,cfg=air_config())
    signature=acoustic_operator_signature(mesh,dir,cfg)
    file=joinpath(dir,"acoustic_operators.jls")
    if isfile(file)
        saved=deserialize(file)
        hasproperty(saved,:signature) && saved.signature==signature ||
            error("Matrices acoustiques périmées : reconstruire ce cache dans un nouveau cas")
        return saved
    end
    a=assemble_air(mesh;chunk_size=cfg.assembly_chunk,integration_degree=cfg.integration_degree)
    if hasproperty(mesh,:conformal) && mesh.conformal
        cfg.boundary_model==:radiation || mesh.mode=="closed" || error("Ce cas conforme ouvert attend une limite de rayonnement")
        common=deserialize(joinpath(dir,"combined_mesh.jls"))
        R,area=conformal_radiation(common,mesh;integration_degree=cfg.integration_degree)
        a=(;a...,R,radiation_area=area)
    end
    saved=(;a...,signature)
    checkpoint(file,saved)
    return saved
end


"""Couplage physique creux : une seule intégration, indépendante des ordres réduits.
Les deux équations utilisent B et sa transposée, donc le travail d'interface
est conservé même avec des maillages solide/fluide non conformes.
"""
function physical_interface_coupling(mesh,solid;integration_degree=7,projection_limit=0.00075,chunk_size=256,projection_points=nothing)
    nf=size(mesh.tri,2)
    reference=acoustic_reference(nf==6 ? :Tri6 : :Tri3;integration_degree)
    catalog=structural_surface_catalog(solid)
    nr=maximum(solid.index);nc=size(mesh.xyz,1)
    I=Int32[];J=Int32[];values=Float64[]
    parts=Dict{Int,SparseMatrixCSC{Float64,Int32}}()
    area=0.;flux=zeros(3);max_projection=0.;matched=0
    function flush_chunk!()
        isempty(values) && return
        block=sparse(I,J,values,nr,nc);level=0
        while haskey(parts,level)
            block+=pop!(parts,level);level+=1
        end
        parts[level]=block
        empty!(I);empty!(J);empty!(values)
    end
    for j in axes(mesh.tri,1)
        mesh.boundary_groups[j]==1 || continue
        ids=view(mesh.tri,j,:);X=acoustic_coordinates(mesh.xyz,ids,Val(nf))
        # Accumuler par facette avant les triplets : aucun grand tableau
        # (points de Gauss × faces × modes) n'est construit.
        local_entries=Dict{Tuple{Int32,Int32},Float64}()
        for q in eachindex(reference.w)
            N=reference.N[q];Jac=X*transpose(reference.D[q])
            n=-cross(Jac[:,1],Jac[:,2]);measure=norm(n);nsurf=n/measure
            sample=isnothing(projection_points) ? X*N : SVector{3}(projection_points[:,q,j])
            k,shape,distance=locate_structural_face(sample,nsurf,solid,catalog;limit=projection_limit)
            max_projection=max(max_projection,distance)
            for (b,node) in enumerate(solid.faces[k]),d in 1:3
                row=solid.index[3node-3+d]
                row==0 && continue
                coefficient=reference.w[q]*n[d]*shape[b]
                abs(coefficient)<1e-25 && continue
                for a in 1:nf
                    key=(Int32(row),Int32(ids[a]))
                    local_entries[key]=get(local_entries,key,0.)+coefficient*N[a]
                end
            end
            area+=reference.w[q]*measure;flux.+=reference.w[q].*n
        end
        for ((row,col),value) in local_entries
            push!(I,row);push!(J,col);push!(values,value)
        end
        matched+=1
        matched%chunk_size==0 && flush_chunk!()
        matched%2048==0 && note("FSI creuse : $matched facettes intégrées")
    end
    flush_chunk!();matched>0 || error("Interface FSI vide")
    abs(flux[2])<1e-6*area || error("Bilan des normales Y incorrect : $(flux[2])")
    B=pop!(parts,minimum(keys(parts)))
    for level in sort!(collect(keys(parts)));B+=pop!(parts,level);end
    dropzeros!(B)
    note("FSI : $matched faces ; aire=$area m² ; projection max=$(1000max_projection) mm")
    return (;B,area,flux,max_projection,matched)
end

"""Assembler et sauvegarder une étape, puis laisser le processus libérer la RAM."""
function prepare_air(mode,cfg=air_config();stage=:operators)
    mode in ("closed","open") || error("Cas acoustique inconnu")
    dir=air_directory(cfg,mode);mesh=deserialize(joinpath(dir,"mesh.jls"))
    if stage==:operators
        acoustic_operators(mesh,dir,cfg)
    elseif stage==:interface
        signature=(;mesh=mtime(joinpath(dir,"mesh.jls")),solid=mtime(cfg.solid_mesh),
            integration_degree=cfg.integration_degree,projection_limit=0.00075,mapping=:cad_support_v1)
        conformal=hasproperty(mesh,:conformal) && mesh.conformal
        conformal && (signature=(;mesh=mtime(joinpath(dir,"mesh.jls")),solid=mtime(cfg.solid_mesh),
            combined=mtime(joinpath(dir,"combined_mesh.jls")),integration_degree=cfg.integration_degree,mapping=:shared_q2_msh_dofs_v2))
        file=joinpath(dir,"coupling_physical.jls")
        if isfile(file)
            saved=deserialize(file)
            saved.signature==signature || error("Couplage périmé : $file")
            note("Couplage physique compatible repris")
            return file
        end
        if conformal
            common=deserialize(joinpath(dir,"combined_mesh.jls"))
            solver_xyz=msh22_mesh_nodes(cfg.solid_mesh)
            data=conformal_interface_coupling(common,mesh;solver_xyz,integration_degree=cfg.integration_degree)
        else
            solid=solid_surface(cfg)
            geometry=fsi_cad_projection(mesh,cfg)
            data=physical_interface_coupling(mesh,solid;integration_degree=cfg.integration_degree,projection_points=geometry.points)
            data=(;data...,max_fluid_chord_offset=geometry.max_fluid_chord_offset)
        end
        checkpoint(file,(;data...,signature))
    else
        error("Étape air inconnue : $stage")
    end
    return dir
end

"""Identifier le côté de chaque paroi avec sa provenance CAO.
Les triangles fluides linéaires en géométrie coupent parfois une courbe de
plus de la demi-épaisseur de la paroi. Projeter d'abord sur SON support CAO
évite de transférer la pression à la paroi opposée plus proche. L'intégrale
et les normales restent celles du maillage fluide, communes à B et Bᵀ.
"""
function fsi_cad_projection(mesh,cfg)
    isdefined(@__MODULE__,:import_solid_full) || error("Charger maillage.jl avant le couplage CAO")
    hasproperty(mesh,:ansys_face_groups) || error("Provenance CAO des facettes absente")
    cache=mesh.ansys_face_groups
    cache.step_sha256==bytes2hex(open(sha256,cfg.step_path)) || error("Le STEP a changé")
    mesh_file=joinpath(air_directory(cfg,mesh.mode),"air.msh")
    cache.mesh_sha256==bytes2hex(open(sha256,mesh_file)) || error("Le MSH a changé")
    # Le cache d'export utilise l'ordre getNodes de Gmsh (par entité),
    # le solveur l'ordre des tags du MSH. Transporter explicitement les indices.
    export_to_solver=with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1);gmsh.open(mesh_file)
        tags,coords,_=gmsh.model.mesh.getNodes()
        xyz=permutedims(reshape(coords,3,:));mapping=Int.(tags)
        sort(mapping)==collect(1:size(mesh.xyz,1)) || error("Tags acoustiques inattendus")
        maximum(abs.(xyz-mesh.xyz[mapping,:]))<1e-12 || error("Coordonnées MSH/cache différentes")
        mapping
    end
    ids_by_key=Dict(Tuple(sort(collect(mesh.tri[j,1:3])))=>j for j in axes(mesh.tri,1))
    by_face=Dict{Int,Vector{Int}}()
    for (name,chunks) in cache.groups
        startswith(name,"FLUID_SOLID_INTERFACE") || continue
        face=parse(Int,match(r"_CAO_(\d+)$",name).captures[1])
        ids=get!(by_face,face,Int[])
        for (_,connect) in chunks,row in eachrow(connect)
            j=ids_by_key[Tuple(sort(export_to_solver[row[1:3]]))]
            mesh.boundary_groups[j]==1 || error("Étiquetage FSI incohérent")
            push!(ids,j)
        end
    end
    sum(length,values(by_face))==count(==(1),mesh.boundary_groups) || error("Provenance CAO FSI incomplète")
    reference=acoustic_reference(:Tri6;integration_degree=cfg.integration_degree)
    points=zeros(3,length(reference.w),size(mesh.tri,1))
    max_fluid_chord_offset=with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity",1)
        occ=gmsh.model.occ
        source=if cache.full_model
            import_solid_full(cfg.step_path)
        elseif cache.input_is_quarter
            import_solid_quarter(cfg.step_path;input_is_quarter=true)
        else
            full=import_solid_full(cfg.step_path)
            box=occ.addBox(0.,-.109,-.0895,.0677,.168,.053)
            result,_=occ.intersect(full,[(3,box)]);occ.synchronize();result
        end
        lo,hi=air_bounds(mesh.mode;full_model=cache.full_model,input_is_quarter=cache.input_is_quarter)
        box=occ.addBox(lo...,(hi-lo)...)
        occ.cut([(3,box)],source);occ.synchronize()
        largest=0.
        for (face,triangles) in by_face
            raw=Float64[]
            for j in triangles
                X=acoustic_coordinates(mesh.xyz,view(mesh.tri,j,:),Val(6))
                for N in reference.N;append!(raw,X*N);end
            end
            projected,_=gmsh.model.getClosestPoint(2,face,raw)
            raw_matrix=reshape(raw,3,:);mapped=reshape(projected,3,:)
            for col in axes(mapped,2)
                largest=max(largest,norm(view(raw_matrix,:,col)-view(mapped,:,col)))
            end
            block=reshape(projected,3,length(reference.w),length(triangles))
            for (k,j) in enumerate(triangles);points[:,:,j]=block[:,:,k];end
        end
        largest
    end
    note("Rattachement CAO FSI : $(length(by_face)) faces ; écart corde/support max=$(1000max_fluid_chord_offset) mm")
    return (;points,max_fluid_chord_offset)
end


"""Précomputation compacte réutilisable ; les noyaux numériques sont dans HomoLib."""
function assemble_conformal_air(mesh;chunk_size=1024,integration_degree=7,precomputation=nothing)
    blocks=isnothing(precomputation) ? (
        precompute_acoustic_volume(:Pri15,mesh.prisms,mesh.xyz;integration_degree),
        precompute_acoustic_volume(:Tet10,mesh.tet,mesh.xyz;integration_degree)) : precomputation
    a=assemble_acoustic(blocks;chunk_size)
    n=size(mesh.xyz,1);all(>(0),diag(a.M0)) || error("Nœud acoustique inutilisé")
    constant_error=norm(a.H*ones(n),Inf)/max(norm(a.H,Inf),eps())
    constant_error<1e-10 || error("Partition de l'unité acoustique incorrecte")
    note("Air conforme HomoLib : $n pressions ; volume=$(a.volume) m³ ; H*1=$constant_error")
    return (;a...,keep=collect(1:n),element_type=mesh.element_type,integration_degree,constant_error)
end

"""Les étiquettes du spécimen restent ici ; l'intégration des faces est dans HomoLib."""
function conformal_surface_blocks(common,select_patch;integration_degree=7)
    faces=Dict(6=>Vector{Int}[],8=>Vector{Int}[])
    for ((name,owner,neighbor),rows) in common.interface.patches
        select_patch(name,owner,neighbor) || continue
        for ids in rows;push!(faces[length(ids)],ids);end
    end
    return Tuple(begin
        rows=faces[nn];connectivity=Matrix{Int}(undef,length(rows),nn)
        for (e,ids) in enumerate(rows);connectivity[e,:]=ids;end
        precompute_acoustic_surface(nn==6 ? :Tri6 : :Quad8,connectivity,common.xyz;integration_degree)
    end for nn in (6,8))
end

function conformal_air_index(common,mesh)
    idx=zeros(Int,size(common.xyz,1));idx[mesh.fluid_to_global]=eachindex(mesh.fluid_to_global)
    maximum(abs.(common.xyz[mesh.fluid_to_global,:]-mesh.xyz))<1e-12 || error("Ordre des nœuds fluides incohérent")
    return idx
end

"""Robin seulement sur le groupe extérieur du spécimen, jamais sur la FSI."""
function conformal_radiation(common,mesh;integration_degree=7)
    blocks=conformal_surface_blocks(common,(name,_,_)->name=="RADIATION_OUTER";integration_degree)
    data=assemble_acoustic_boundary(blocks;node_map=conformal_air_index(common,mesh),n_dofs=size(mesh.xyz,1))
    mesh.mode=="open" && data.area<=0 && error("Limite de rayonnement absente")
    abs(sum(data.R)-data.area)<1e-10*max(data.area,1) || error("Mesure Robin incohérente")
    note("Rayonnement HomoLib : aire=$(data.area) m²")
    return data.R,data.area
end

"""Sélection des faces du quart et transport explicite vers les ddl du MSH."""
function conformal_interface_coupling(common,mesh;solver_xyz,integration_degree=7,chunk_size=256)
    ns=common.solid_nodes;xyz=solver_xyz
    mapping=match_mesh_nodes(view(common.xyz,1:ns,:),solver_xyz)
    renumbered=count(i->mapping[i]!=i,eachindex(mapping))
    smap=zeros(Int,size(common.xyz,1));smap[1:ns]=mapping
    fixed=Int[]
    for i in 1:ns
        abs(xyz[i,1])<1e-9 && push!(fixed,3i-2)
        abs(xyz[i,3]+.0365)<1e-9 && push!(fixed,3i)
        if abs(xyz[i,2]+.108)<1e-9 || abs(xyz[i,2]-.058)<1e-9
            push!(fixed,3i-2);push!(fixed,3i)
        end
    end
    free=setdiff(1:3ns,fixed);sidx=zeros(Int,3ns);sidx[free]=eachindex(free)
    blocks=conformal_surface_blocks(common,(name,owner,_)->begin
        startswith(name,"FSI_") || return false
        owner==1 || error("La normale FSI doit sortir du solide")
        true
    end;integration_degree)
    data=assemble_fsi(blocks;solid_node_map=smap,pressure_node_map=conformal_air_index(common,mesh),
        solid_dof_map=sidx,solid_dofs=length(free),pressure_dofs=size(mesh.xyz,1),chunk_size)
    data.matched==common.interface.interface_count || error("Faces FSI manquantes")
    abs(data.flux[2])<1e-6*data.area || error("Bilan des normales FSI Y incorrect")
    note("FSI HomoLib : $(data.matched) faces ; aire=$(data.area) m² ; $renumbered nœuds renumérotés")
    return (;data...,max_projection=0.,conformal=true,renumbered_nodes=renumbered,solid_numbering=:msh_tag_sorted)
end

"""Contrôle indépendant des énergies élastiques et de la masse du maillage.
Les trois champs Uy = Y, Uy = X et Uy = Z ont des déformations constantes
connues et respectent les déplacements essentiels de ce quart guidé.
"""
function verify_structural_energy(cfg=solid_case("ansys125_conforme"))
    cache=joinpath(cfg.cache_dir,"verification_energie.jls")
    signature=solid_physics_signature(cfg)
    if current_structural_energy_check(cfg)
        note("Contrôles d'énergie du solide compatibles repris")
        return deserialize(cache).result
    end
    BLAS.set_num_threads(cfg.blas_threads)
    mesh=read_existing_mesh(cfg)
    free=setdiff(1:3size(mesh.nodes,1),mesh.fixed)
    K=Symmetric(deserialize(joinpath(cfg.cache_dir,"K.jls")),:U)
    M=Symmetric(deserialize(joinpath(cfg.cache_dir,"M.jls")),:U)
    volume=solid_mesh_volume(mesh.nodes,mesh.elements,mesh.element_type)
    mu=cfg.E/(2*(1+cfg.nu));lambda=cfg.E*cfg.nu/((1+cfg.nu)*(1-2cfg.nu))
    errors=Float64[]
    for axis in (2,1,3)
        u=[mod1(d,3)==2 ? mesh.nodes[cld(d,3),axis] : 0. for d in free]
        expected=.5*volume*(axis==2 ? lambda+2mu : mu)
        actual=.5*dot(u,K*u)
        gap=abs(actual/expected-1);push!(errors,gap)
        gap<1e-8 || error("Énergie élastique incorrecte pour Uy = coordonnée $axis : $gap")
        note("PASS énergie Uy = coordonnée $axis : erreur relative=$gap")
    end
    rigid=Float64.(mod1.(free,3).==2)
    mass=dot(rigid,M*rigid);mass_error=abs(mass/(cfg.density*volume)-1)
    rigid_error=norm(K*rigid,Inf)/(maximum(abs,nonzeros(parent(K)))*norm(rigid,Inf))
    mass_error<1e-9 && rigid_error<1e-11 || error("Masse ou translation rigide incorrecte")
    note("PASS solide : masse=$mass kg ; erreur masse=$mass_error ; translation rigide=$rigid_error")
    file=joinpath(study_paths().logs,"verification_energie_$(basename(cfg.cache_dir)).txt")
    open(file,"w") do io
        println(io,"nodes=$(size(mesh.nodes,1))\nelements=$(size(mesh.elements,1))\nvolume_m3=$volume\nmass_kg=$mass")
        println(io,"constant_strain_energy_relative_errors=$(join(errors,','))\nmass_relative_error=$mass_error\nrigid_translation_relative_error=$rigid_error")
    end
    result=(;errors,mass_error,rigid_error,volume,mass)
    checkpoint(cache,(;signature,result))
    return result
end


