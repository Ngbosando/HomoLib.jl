# Scalar pressure FEM and conforming fluid/structure interfaces.
# No geometry, physical groups, filenames or study parameters belong here.

"""Reference interpolation and integrated moments, reusable across meshes."""
struct AcousticReferenceData{N,D,DN}
    element_type::Symbol
    N::Vector{SVector{N,Float64}}
    D::Vector{SMatrix{D,N,Float64,DN}}
    w::Vector{Float64}
    points::Vector{SVector{D,Float64}}
    nodes::Vector{SVector{D,Float64}}
    mass::Matrix{Float64}
    gradient_products::Array{Float64,3}
end

const _acoustic_reference_cache = Dict{Tuple{Symbol,Int},Any}()
const _acoustic_reference_lock = ReentrantLock()
const _acoustic_elements = Dict(:Tet4=>(4,4,3,1/6), :Tet10=>(11,10,3,1/6),
    :Pri6=>(6,6,3,1.), :Pri15=>(18,15,3,1.), :Pri18=>(13,18,3,1.),
    :Tri3=>(2,3,2,1/2), :Tri6=>(9,6,2,1/2),
    :Quad4=>(3,4,2,4.), :Quad8=>(16,8,2,4.), :Quad9=>(10,9,2,4.))

function _acoustic_reference(api, element_type, code, ::Val{N}, ::Val{D}, degree, measure) where {N,D}
    coords,w=api.model.mesh.getIntegrationPoints(code,"Gauss$degree")
    _,values,_=api.model.mesh.getBasisFunctions(code,coords,"Lagrange")
    _,derivatives,_=api.model.mesh.getBasisFunctions(code,coords,"GradLagrange")
    _,_,_,nn,local_nodes,_=api.model.mesh.getElementProperties(code)
    nn==N || throw(DimensionMismatch("Unexpected Gmsh interpolation"))
    w .*= measure/sum(w) # Restore the constant moment of rounded quadrature tables.
    nq=length(w); rawN=reshape(values,N,nq); rawD=reshape(derivatives,3,N,nq)
    qp=reshape(coords,3,nq); xn=reshape(local_nodes,D,N)
    phi=[SVector{N,Float64}(rawN[:,q]) for q in 1:nq]
    grad=[SMatrix{D,N,Float64,D*N}(rawD[1:D,:,q]) for q in 1:nq]
    points=[SVector{D,Float64}(qp[1:D,q]) for q in 1:nq]
    nodes=[SVector{D,Float64}(xn[:,j]) for j in 1:N]
    mass=zeros(N,N); products=zeros(N,N,D*(D+1)÷2)
    for q in 1:nq, b in 1:N, a in 1:N
        mass[a,b]+=w[q]*phi[q][a]*phi[q][b]
        k=0
        for j in 1:D, i in 1:j
            k+=1
            products[a,b,k]+=w[q]*(grad[q][i,a]*grad[q][j,b]+
                (i==j ? 0. : grad[q][j,a]*grad[q][i,b]))
        end
    end
    return AcousticReferenceData{N,D,D*N}(element_type,phi,grad,w,points,nodes,mass,products)
end

"""
    acoustic_reference(element_type; integration_degree=7)

Cached Gmsh-order Lagrange interpolation and reference integrals. Gmsh is
needed only to create the reference tables, not during assembly. An existing
Gmsh session is preserved; an internally owned session is finalized on error.
Treat the returned tables as read-only. Tet10 follows Gmsh node ordering,
not HomoLib's historical barycentric Tet10 ordering.
"""
function acoustic_reference(element_type::Symbol; integration_degree::Integer=7)
    integration_degree>0 || throw(ArgumentError("Positive integration degree required"))
    spec=get(_acoustic_elements,element_type,nothing)
    isnothing(spec) && throw(ArgumentError("Unsupported acoustic element: $element_type"))
    return lock(_acoustic_reference_lock) do
        get!(_acoustic_reference_cache,(element_type,Int(integration_degree))) do
            code,n,d,measure=spec
            owned=gmsh.isInitialized()==0
            owned && gmsh.initialize()
            try
                _acoustic_reference(gmsh,element_type,code,Val(n),Val(d),integration_degree,measure)
            finally
                owned && gmsh.finalize()
            end
        end
    end
end

# Compatibility with existing Gmsh-based callers; no duplicate interpolation.
function acoustic_reference(api,code::Integer,::Val{N},degree::Integer=7) where {N}
    element_type=only(k for (k,v) in _acoustic_elements if v[1]==code && v[2]==N)
    api === gmsh || throw(ArgumentError("Use the Gmsh API loaded by HomoLib"))
    return acoustic_reference(element_type;integration_degree=degree)
end

acoustic_coordinates(x,ids,::Val{N}) where {N} =
    SMatrix{3,N,Float64,3N}(ntuple(k->x[ids[cld(k,3)],mod1(k,3)],Val(3N)))

"""Compact geometry cache: one Jacobian per affine volume, no global Gauss gradients."""
struct AcousticVolumeData{N,R}
    reference::R
    connectivity::Matrix{Int}
    xyz::Matrix{Float64}
    affine::BitVector
    inverse_transpose::Vector{SMatrix{3,3,Float64,9}}
    determinant::Vector{Float64}
end

"""Compact face geometry; normals follow the supplied face connectivity."""
struct AcousticSurfaceData{N,R}
    reference::R
    connectivity::Matrix{Int}
    xyz::Matrix{Float64}
    affine::BitVector
    normal::Vector{SVector{3,Float64}}
end

function _acoustic_mesh_arrays(connectivity,xyz,n)
    size(xyz,2)==3 || throw(DimensionMismatch("Three coordinate columns required"))
    size(connectivity,2)==n || throw(DimensionMismatch("Expected $n nodes per element"))
    all(isfinite,xyz) || throw(ArgumentError("Nonfinite coordinates"))
    all(i->1<=i<=size(xyz,1),connectivity) || throw(ArgumentError("Invalid node index"))
    any(row->!allunique(row),eachrow(connectivity)) &&
        throw(ArgumentError("Normalize repeated-node degenerate elements before precomputation"))
    x=xyz isa Matrix{Float64} ? xyz : Matrix{Float64}(xyz)
    c=connectivity isa Matrix{Int} ? connectivity : Matrix{Int}(connectivity)
    return c,x
end

function _acoustic_affine(X,ref,J,tolerance)
    point=X*ref.N[1];base=ref.points[1]
    scale=maximum(abs,X .- point)
    limit=tolerance*max(scale,eps(Float64))
    return all(a->norm(X[:,a]-point-J*(ref.nodes[a]-base),Inf)<=limit,eachindex(ref.nodes))
end

"""
    precompute_acoustic_volume(element_type, connectivity, xyz;
        integration_degree=7, geometry=:auto, affine_tolerance=1e-11)

Precompute pressure interpolation, reference moments and compact geometry.
`geometry=:auto` detects straight affine elements and integrates them using
reference tensors. `:quadrature` always evaluates isoparametric Jacobians.
Curved/warped elements automatically use that general path. No gradients for
all elements/Gauss points are retained. Rebuild after changing coordinates or
connectivity, which must remain unchanged while this object is reused.
"""
function precompute_acoustic_volume(element_type::Symbol,connectivity,xyz;
        integration_degree=7,geometry=:auto,affine_tolerance=1e-11)
    geometry in (:auto,:quadrature) || throw(ArgumentError("Unknown geometry policy"))
    affine_tolerance>0 || throw(ArgumentError("Positive affine tolerance required"))
    ref=acoustic_reference(element_type;integration_degree)
    return _precompute_acoustic_volume(ref,connectivity,xyz,geometry,affine_tolerance)
end

function _precompute_acoustic_volume(ref::AcousticReferenceData{N,3},connectivity,xyz,geometry,tol) where {N}
    c,x=_acoustic_mesh_arrays(connectivity,xyz,N);ne=size(c,1)
    affine=falses(ne);it=Vector{SMatrix{3,3,Float64,9}}(undef,ne);dj=zeros(ne)
    for e in 1:ne
        X=acoustic_coordinates(x,view(c,e,:),Val(N));J=X*transpose(ref.D[1])
        jac=det(J);jac>1e-20 || throw(ArgumentError("Nonpositive acoustic Jacobian in element $e"))
        affine[e]=geometry==:auto && _acoustic_affine(X,ref,J,tol)
        it[e]=transpose(inv(J));dj[e]=jac
    end
    return AcousticVolumeData{N,typeof(ref)}(ref,c,x,affine,it,dj)
end

function precompute_acoustic_surface(element_type::Symbol,connectivity,xyz;
        integration_degree=7,geometry=:auto,affine_tolerance=1e-11)
    geometry in (:auto,:quadrature) || throw(ArgumentError("Unknown geometry policy"))
    affine_tolerance>0 || throw(ArgumentError("Positive affine tolerance required"))
    ref=acoustic_reference(element_type;integration_degree)
    return _precompute_acoustic_surface(ref,connectivity,xyz,geometry,affine_tolerance)
end

function _precompute_acoustic_surface(ref::AcousticReferenceData{N,2},connectivity,xyz,geometry,tol) where {N}
    c,x=_acoustic_mesh_arrays(connectivity,xyz,N);ne=size(c,1);affine=falses(ne)
    normals=Vector{SVector{3,Float64}}(undef,ne)
    for e in 1:ne
        X=acoustic_coordinates(x,view(c,e,:),Val(N));J=X*transpose(ref.D[1])
        n=cross(J[:,1],J[:,2]);norm(n)>1e-20 || throw(ArgumentError("Degenerate acoustic face $e"))
        normals[e]=n;affine[e]=geometry==:auto && _acoustic_affine(X,ref,J,tol)
    end
    return AcousticSurfaceData{N,typeof(ref)}(ref,c,x,affine,normals)
end

"""Reusable local matrices for pressure volume integration."""
struct AcousticVolumeWorkspace{T}
    H::Matrix{T}
    M::Matrix{T}
    H0::Matrix{Float64}
    M0::Matrix{Float64}
end
function AcousticVolumeWorkspace(data::AcousticVolumeData{N};stretching=nothing) where {N}
    T=isnothing(stretching) ? Float64 : ComplexF64
    AcousticVolumeWorkspace(zeros(T,N,N),zeros(T,N,N),zeros(N,N),zeros(N,N))
end

function acoustic_element_matrices!(work::AcousticVolumeWorkspace,data::AcousticVolumeData{N},e;
        stretching=nothing) where {N}
    return _acoustic_element_matrices!(work,data,e,stretching)
end
function _acoustic_element_matrices!(work,data::AcousticVolumeData{N},e,stretching) where {N}
    H,M,H0,M0=work.H,work.M,work.H0,work.M0;ref=data.reference
    fill!(H,0);fill!(M,0);fill!(H0,0);fill!(M0,0)
    if isnothing(stretching) && data.affine[e]
        it=data.inverse_transpose[e];metric=transpose(it)*it;dj=data.determinant[e]
        @inbounds for b in 1:N,a in 1:b
            value=0.;k=0
            for j in 1:3,i in 1:j
                k+=1;value+=metric[i,j]*ref.gradient_products[a,b,k]
            end
            H[a,b]=H0[a,b]=dj*value
            M[a,b]=M0[a,b]=dj*ref.mass[a,b]
        end
        return sum(ref.w)*dj,dj
    end
    X=acoustic_coordinates(data.xyz,view(data.connectivity,e,:),Val(N))
    volume=0.;minjac=Inf
    for q in eachindex(ref.w)
        phi,D=ref.N[q],ref.D[q];J=X*transpose(D);jac=det(J)
        jac>1e-20 || throw(ArgumentError("Nonpositive acoustic Jacobian in element $e, point $q"))
        G=transpose(inv(J))*D;w=ref.w[q]*jac
        s=isnothing(stretching) ? SVector(1.,1.,1.) : stretching(X*phi)
        length(s)==3 && all(z->isfinite(z)&&!iszero(z),s) || throw(ArgumentError("Invalid acoustic stretch"))
        ds=prod(s);metric=ds ./ (s.*s)
        @inbounds for b in 1:N,a in 1:b
            H[a,b]+=w*(metric[1]*G[1,a]*G[1,b]+metric[2]*G[2,a]*G[2,b]+metric[3]*G[3,a]*G[3,b])
            H0[a,b]+=w*dot(view(G,:,a),view(G,:,b))
            value=w*phi[a]*phi[b];M[a,b]+=ds*value;M0[a,b]+=value
        end
        volume+=w;minjac=min(minjac,jac)
    end
    return volume,minjac
end

function _acoustic_chunk(data::AcousticVolumeData,rows,stretching)
    index_type=size(data.xyz,1)<=typemax(Int32) ? Int32 : Int
    return _acoustic_chunk(data,rows,stretching,index_type)
end
function _acoustic_chunk(data::AcousticVolumeData{N},rows,stretching,::Type{TI}) where {N,TI}
    work=AcousticVolumeWorkspace(data;stretching);n=size(data.xyz,1)
    entries=N*(N+1)÷2*length(rows);I=Vector{TI}(undef,entries);J=similar(I)
    hv=Vector{eltype(work.H)}(undef,entries);m0=Vector{Float64}(undef,entries)
    mv=isnothing(stretching) ? m0 : similar(hv)
    h0=isnothing(stretching) ? hv : similar(m0)
    k=0;volume=0.;minjac=Inf
    for e in rows
        v,jac=_acoustic_element_matrices!(work,data,e,stretching)
        volume+=v;minjac=min(minjac,jac)
        @inbounds for b in 1:N,a in 1:b
            k+=1;I[k],J[k]=minmax(data.connectivity[e,a],data.connectivity[e,b])
            hv[k]=work.H[a,b];m0[k]=work.M0[a,b]
            if !isnothing(stretching)
                mv[k]=work.M[a,b];h0[k]=work.H0[a,b]
            end
        end
    end
    H=sparse(I,J,hv,n,n);M0=sparse(I,J,m0,n,n)
    return (;H,M=isnothing(stretching) ? M0 : sparse(I,J,mv,n,n),M0,
        H0=isnothing(stretching) ? H : sparse(I,J,h0,n,n),volume,min_jacobian=minjac)
end

function _merge_acoustic_blocks(a,b,stretching)
    H=a.H+b.H;M0=a.M0+b.M0
    return (;H,M=isnothing(stretching) ? M0 : a.M+b.M,M0,
        H0=isnothing(stretching) ? H : a.H0+b.H0,volume=a.volume+b.volume,
        min_jacobian=min(a.min_jacobian,b.min_jacobian))
end
_acoustic_symmetric(A)=A+sparse(transpose(A))-spdiagm(0=>Vector(diag(A)))

"""
    assemble_acoustic(data; chunk_size=1024, stretching=nothing, progress=nothing)
    assemble_acoustic((prism_data, tetrahedron_data); ...)

Assemble unscaled geometric pressure operators H=∫grad(N)'grad(N), M=∫N'N.
The result contains H, M, real unstretched H0/M0, volume and minimum Jacobian.
No boundary condition, fluid density or sound speed is implicitly applied.
All blocks must use the same global coordinates/node count. Optional
`stretching(x)` returns three nonzero complex coordinate stretch factors.
Transpose symmetry (not Hermitian symmetry) is retained for that PML path.
"""
assemble_acoustic(data::AcousticVolumeData;kwargs...)=assemble_acoustic((data,);kwargs...)
function assemble_acoustic(blocks::Tuple;chunk_size::Integer=1024,stretching=nothing,progress=nothing)
    chunk_size>0 || throw(ArgumentError("Positive chunk size required"))
    isempty(blocks) && throw(ArgumentError("No acoustic volume blocks"))
    n=size(first(blocks).xyz,1);total=sum(size(b.connectivity,1) for b in blocks)
    total>0 || throw(ArgumentError("Empty acoustic mesh"))
    all(b->b.xyz===first(blocks).xyz || b.xyz==first(blocks).xyz,blocks) || throw(ArgumentError("Volume blocks must share coordinates"))
    parts=nothing;done=0
    for data in blocks
        for start in 1:chunk_size:size(data.connectivity,1)
            rows=start:min(start+chunk_size-1,size(data.connectivity,1))
            block=_acoustic_chunk(data,rows,stretching);level=0
            isnothing(parts) && (parts=Dict{Int,typeof(block)}())
            while haskey(parts,level);block=_merge_acoustic_blocks(pop!(parts,level),block,stretching);level+=1;end
            parts[level]=block;done+=length(rows)
            isnothing(progress) || progress(done,total)
        end
    end
    result=pop!(parts,minimum(keys(parts)))
    for level in sort!(collect(keys(parts)));result=_merge_acoustic_blocks(result,pop!(parts,level),stretching);end
    H=_acoustic_symmetric(result.H);M0=_acoustic_symmetric(result.M0)
    return (;H,M=isnothing(stretching) ? M0 : _acoustic_symmetric(result.M),M0,
        H0=isnothing(stretching) ? H : _acoustic_symmetric(result.H0),volume=result.volume,
        min_jacobian=result.min_jacobian)
end

struct AcousticSurfaceWorkspace
    Q::Matrix{Float64}
    normal_mass::Array{Float64,3}
end
AcousticSurfaceWorkspace(::AcousticSurfaceData{N}) where {N}=AcousticSurfaceWorkspace(zeros(N,N),zeros(N,N,3))

function acoustic_face_integral!(work::AcousticSurfaceWorkspace,data::AcousticSurfaceData{N},e) where {N}
    Q,normal_mass=work.Q,work.normal_mass;ref=data.reference
    fill!(Q,0);fill!(normal_mass,0)
    if data.affine[e]
        normal=data.normal[e];measure=norm(normal)
        @inbounds for b in 1:N,a in 1:N
            Q[a,b]=measure*ref.mass[a,b]
            for d in 1:3;normal_mass[a,b,d]=normal[d]*ref.mass[a,b];end
        end
        return measure*sum(ref.w),normal*sum(ref.w)
    end
    X=acoustic_coordinates(data.xyz,view(data.connectivity,e,:),Val(N));area=0.;flux=zero(SVector{3,Float64})
    for q in eachindex(ref.w)
        phi=ref.N[q];J=X*transpose(ref.D[q]);normal=cross(J[:,1],J[:,2]);measure=norm(normal)
        measure>1e-20 || throw(ArgumentError("Degenerate acoustic face $e at point $q"))
        w=ref.w[q]
        @inbounds for b in 1:N,a in 1:N
            value=w*phi[a]*phi[b];Q[a,b]+=value*measure
            for d in 1:3;normal_mass[a,b,d]+=value*normal[d];end
        end
        area+=w*measure;flux+=w*normal
    end
    return area,flux
end

"""One-face convenience integral. Reuse SurfaceData/Workspace for repeated calls."""
function acoustic_face_integral(xyz,ids,ref::AcousticReferenceData{N,2}) where {N}
    data=_precompute_acoustic_surface(ref,reshape(Int.(ids),1,N),xyz,:auto,1e-11)
    work=AcousticSurfaceWorkspace(data);area,flux=acoustic_face_integral!(work,data,1)
    return (;Q=work.Q,normal_mass=work.normal_mass,area,flux)
end

"""Assemble ∫N' N on explicitly supplied boundary faces (e.g. Robin)."""
assemble_acoustic_boundary(data::AcousticSurfaceData;kwargs...)=assemble_acoustic_boundary((data,);kwargs...)
function assemble_acoustic_boundary(blocks::Tuple;node_map=nothing,n_dofs=nothing,chunk_size=256)
    isempty(blocks) && throw(ArgumentError("No boundary blocks"))
    map=isnothing(node_map) ? collect(1:size(first(blocks).xyz,1)) : node_map
    n=isnothing(n_dofs) ? maximum(map;init=0) : n_dofs
    return _assemble_acoustic_faces(blocks,map,n,nothing,nothing,0,chunk_size)
end

"""
    assemble_fsi(faces; solid_node_map, pressure_node_map, solid_dof_map,
        solid_dofs=maximum(solid_dof_map), pressure_dofs=maximum(pressure_node_map))

Assemble B=∫Nu' n Np on conforming faces, with n pointing OUT of the solid.
Face ids refer to the coordinates of SurfaceData. Maps explicitly transport
those ids to solver-solid node ids and pressure ids; solid_dof_map transports
3*node-3+component to free displacement rows (0 means constrained).
No geometry search, penalty or hidden constraint is introduced. The same B'
must transmit structural acceleration to the pressure equation.
"""
assemble_fsi(data::AcousticSurfaceData;kwargs...)=assemble_fsi((data,);kwargs...)
function assemble_fsi(blocks::Tuple;solid_node_map,pressure_node_map,solid_dof_map,
        solid_dofs=maximum(solid_dof_map;init=0),pressure_dofs=maximum(pressure_node_map;init=0),chunk_size=256)
    isempty(blocks) && throw(ArgumentError("No FSI blocks"))
    return _assemble_acoustic_faces(blocks,pressure_node_map,pressure_dofs,
        solid_node_map,solid_dof_map,solid_dofs,chunk_size)
end

function _acoustic_face_chunk(data::AcousticSurfaceData{N},rows,pmap,np,smap,dmap,ns) where {N}
    fsi=!isnothing(smap);work=AcousticSurfaceWorkspace(data)
    I=Int[];J=Int[];values=Float64[];sizehint!(values,length(rows)*N*N*(fsi ? 3 : 1))
    sizehint!(I,length(rows)*N*N*(fsi ? 3 : 1));sizehint!(J,length(rows)*N*N*(fsi ? 3 : 1))
    area=0.;flux=zero(SVector{3,Float64})
    for e in rows
        a,f=acoustic_face_integral!(work,data,e);area+=a;flux+=f
        ids=view(data.connectivity,e,:)
        for b in 1:N
            col=pmap[ids[b]];1<=col<=np || throw(ArgumentError("Face node has no pressure dof"))
            for a in 1:N
                if fsi
                    node=smap[ids[a]];node>0 || throw(ArgumentError("Face node has no solid node"))
                    for d in 1:3
                        row=dmap[3node-3+d];row==0 && continue
                        1<=row<=ns || throw(ArgumentError("Invalid solid dof map"))
                        value=work.normal_mass[a,b,d];abs(value)<1e-25 && continue
                        push!(I,row);push!(J,col);push!(values,value)
                    end
                else
                    row=pmap[ids[a]];1<=row<=np || throw(ArgumentError("Face node has no pressure dof"))
                    push!(I,row);push!(J,col);push!(values,work.Q[a,b])
                end
            end
        end
    end
    return (;matrix=sparse(I,J,values,fsi ? ns : np,np),area,flux,matched=length(rows))
end

function _assemble_acoustic_faces(blocks,pmap,np,smap,dmap,ns,chunk_size)
    chunk_size>0 && np>=0 && ns>=0 || throw(ArgumentError("Invalid face assembly sizes"))
    fsi=!isnothing(smap);parts=nothing
    for data in blocks
        length(pmap)==size(data.xyz,1) || throw(DimensionMismatch("Pressure node map"))
        fsi && length(smap)!=size(data.xyz,1) && throw(DimensionMismatch("Solid node map"))
        fsi && any(n->n>0 && 3n>length(dmap),smap) && throw(DimensionMismatch("Solid displacement map"))
        for start in 1:chunk_size:size(data.connectivity,1)
            value=_acoustic_face_chunk(data,start:min(start+chunk_size-1,size(data.connectivity,1)),pmap,np,smap,dmap,ns)
            isnothing(parts) && (parts=Dict{Int,typeof(value)}());level=0
            while haskey(parts,level)
                old=pop!(parts,level)
                value=(;matrix=old.matrix+value.matrix,area=old.area+value.area,
                    flux=old.flux+value.flux,matched=old.matched+value.matched);level+=1
            end
            parts[level]=value
        end
    end
    if isnothing(parts)
        result=(;matrix=spzeros(fsi ? ns : np,np),area=0.,flux=zero(SVector{3,Float64}),matched=0)
    else
        result=pop!(parts,minimum(keys(parts)))
        for level in sort!(collect(keys(parts)))
            value=pop!(parts,level)
            result=(;matrix=result.matrix+value.matrix,area=result.area+value.area,
                flux=result.flux+value.flux,matched=result.matched+value.matched)
        end
    end
    dropzeros!(result.matrix)
    if fsi
        return (;B=result.matrix,result.area,result.flux,result.matched)
    end
    # The surface mass is mathematically symmetric; remove summation roundoff.
    R=(result.matrix+sparse(transpose(result.matrix)))/2
    return (;R,result.area,result.flux,result.matched)
end

"""
    match_mesh_nodes(source, target; tolerance=1e-9)

Return the bijection source-index -> target-index by coordinates, independent
of mesh tags. Spatial bins bound work to neighboring bins; ambiguous,
duplicate, missing and nonfinite coordinates are rejected. The infinity-norm
tolerance is absolute, in the coordinates' units. No nearest-node transfer is
silently substituted for an exact conforming correspondence.
"""
function match_mesh_nodes(source,target;tolerance=1e-9)
    size(source)==size(target) && size(source,2)==3 || throw(DimensionMismatch("Node coordinate arrays"))
    isfinite(tolerance) && tolerance>0 || throw(ArgumentError("Positive finite node tolerance required"))
    all(isfinite,source) && all(isfinite,target) || throw(ArgumentError("Nonfinite node coordinates"))
    bins=Dict{NTuple{3,Int},Vector{Int}}()
    key(x,i)=ntuple(d->floor(Int,x[i,d]/tolerance),3)
    for i in axes(target,1);push!(get!(bins,key(target,i),Int[]),i);end
    mapping=zeros(Int,size(source,1));used=falses(size(target,1))
    for i in axes(source,1)
        k=key(source,i);found=0
        for dz in -1:1,dy in -1:1,dx in -1:1
            candidates=get(bins,(k[1]+dx,k[2]+dy,k[3]+dz),nothing)
            isnothing(candidates) && continue
            for j in candidates
                maximum(d->abs(source[i,d]-target[j,d]),1:3)<=tolerance || continue
                found==0 || throw(ArgumentError("Ambiguous conforming node $i"))
                found=j
            end
        end
        found>0 || throw(ArgumentError("Missing conforming node $i"))
        !used[found] || throw(ArgumentError("Non-bijective conforming node map"))
        mapping[i]=found;used[found]=true
    end
    return mapping
end
