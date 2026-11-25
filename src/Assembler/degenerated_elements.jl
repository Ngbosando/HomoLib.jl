# Connectivity normalization is performed before geometric precomputation.
# Repeated node IDs describe a collapse; coincident coordinates are never merged.

const _HEX_CORNER_EDGES = ((1,2),(2,3),(3,4),(4,1),(5,6),(6,7),(7,8),(8,5),(1,5),(2,6),(3,7),(4,8))
const _HEX_GMSH_EDGES = ((1,2),(1,4),(1,5),(2,3),(2,6),(3,4),(3,7),(4,8),(5,6),(5,8),(6,7),(7,8))
const _HEX_FACES = ((1,4,3,2),(5,6,7,8),(1,2,6,5),(2,3,7,6),(3,4,8,7),(4,1,5,8))
const _QUAD_EDGES = ((1,2),(2,3),(3,4),(4,1))
const _PRI15_EDGES = ((1,2),(1,3),(1,4),(2,3),(2,5),(3,6),(4,5),(4,6),(5,6))
const _NATIVE_ELEMENT_SIZE = Dict(:Quad4=>4,:Quad8=>8,:Hex8=>8,:Hex20=>20,
    :Tri3=>3,:Tri6=>6,:Tet4=>4,:Tet10=>10,:Pri6=>6,:Pri15=>15,:Pri18=>18,:Pyr5=>5)

function _has_repeated_nodes(row)
    for a in 1:length(row)-1, b in a+1:length(row)
        row[a]==row[b] && return true
    end
    return false
end

function _reduced_face(vertices)
    face=Int[]
    for n in vertices
        (isempty(face) || last(face)!=n) && push!(face,n)
    end
    length(face)>1 && first(face)==last(face) && pop!(face)
    length(unique(face))==length(face) || throw(ArgumentError("Unsupported folded face in degenerate element"))
    return face
end

function _edge_midpoints(corners,row,edges)
    mids=Dict{Tuple{Int,Int},Int}()
    for (k,(a,b)) in enumerate(edges)
        na,nb=corners[a],corners[b]; mid=row[length(corners)+k]
        if na==nb
            mid==na || throw(ArgumentError("A collapsed edge must repeat its endpoint at the midside slot"))
        else
            mid in corners && throw(ArgumentError("Missing or invalid quadratic midside node"))
            key=minmax(na,nb)
            old=get(mids,key,mid)
            old==mid || throw(ArgumentError("Inconsistent midside nodes on a collapsed edge pair"))
            mids[key]=mid
        end
    end
    length(unique(values(mids)))==length(mids) || throw(ArgumentError("One midside node cannot represent distinct edges"))
    return mids
end

function _quadratic_connectivity(target,vertices,mids)
    if target==:Tet10
        # Existing HomoLib tetrahedra use barycentric lattice order, not Gmsh.
        return [maximum(p)==2 ? vertices[findfirst(==(2),p)] :
            mids[minmax((vertices[i] for i in findall(==(1),p))...)] for p in _tet_nodes(Val(2))]
    end
    edges=target==:Pri15 ? _PRI15_EDGES : target==:Hex20 ? _HEX_GMSH_EDGES :
        target==:Tri6 ? ((1,2),(2,3),(3,1)) : target==:Quad8 ? _QUAD_EDGES :
        throw(ArgumentError("Unsupported quadratic target $target"))
    return vcat(vertices,[mids[minmax(vertices[a],vertices[b])] for (a,b) in edges])
end

"""
    normalize_degenerate_connectivity(parent, row; ordering=:ansys)

Convert repeated-node Quad4/Quad8/Hex8/Hex20 connectivity to a native element.
Supports triangles, prisms, tetrahedra and linear pyramids. Output ordering is
HomoLib native (Gmsh for Quad8/Hex20/Pri15, barycentric lattice for Tet10).
`ordering` describes the input: `:ansys`, `:gmsh`, or `:native`.
Quadratic pyramids, dropped midside nodes and folded topology are rejected.
"""
function normalize_degenerate_connectivity(parent::Symbol,row::AbstractVector{<:Integer};ordering=:ansys)
    ordering in (:ansys,:gmsh,:native) || throw(ArgumentError("Unknown node ordering: $ordering"))
    expected=get(_NATIVE_ELEMENT_SIZE,parent,0)
    expected>0 || throw(ArgumentError("Unsupported parent element $parent"))
    length(row)==expected || throw(ArgumentError("$parent requires $expected slots"))
    all(>(0),row) || throw(ArgumentError("Node IDs must be positive; dropped nodes are unsupported"))
    input=Int.(row)
    if !(parent in (:Quad4,:Quad8,:Hex8,:Hex20))
        _has_repeated_nodes(input) && throw(ArgumentError("Collapse from $parent is not supported"))
        return (;element_type=parent,connectivity=input,source_positions=collect(1:length(input)))
    end
    nc=parent in (:Quad4,:Quad8) ? 4 : 8
    # Only legacy Hex8 uses tensor-product (lexicographic) native ordering.
    corners=parent==:Hex8 && ordering==:native ? input[[1,2,4,3,5,6,8,7]] : input[1:nc]
    quadratic=parent in (:Quad8,:Hex20)
    edges=nc==4 ? _QUAD_EDGES : ordering==:ansys ? _HEX_CORNER_EDGES : _HEX_GMSH_EDGES
    mids=quadratic ? _edge_midpoints(corners,input,edges) : Dict{Tuple{Int,Int},Int}()
    if nc==4
        vertices=_reduced_face(corners)
        length(vertices) in (3,4) || throw(ArgumentError("Unsupported quadrilateral collapse"))
        target=length(vertices)==3 ? (quadratic ? :Tri6 : :Tri3) : parent
        conn=quadratic ? _quadratic_connectivity(target,vertices,mids) : vertices
    else
        ncorner=length(unique(corners))
        if ncorner==8
            target=parent
            conn=quadratic ? _quadratic_connectivity(:Hex20,corners,mids) : corners[[1,2,4,3,5,6,8,7]]
        else
            faces=Vector{Int}[]
            facekeys=Set{Tuple}()
            for pattern in _HEX_FACES
                face=_reduced_face(corners[collect(pattern)])
                length(face)>=3 || continue
                key=Tuple(sort(face))
                key in facekeys && continue
                push!(facekeys,key);push!(faces,face)
            end
            triangles=filter(f->length(f)==3,faces)
            quads=filter(f->length(f)==4,faces)
            if ncorner==6 && length(triangles)==2 && length(quads)==3
                base=first(triangles)
                bottom=base[[1,3,2]]
                top=only(filter(f->isempty(intersect(f,bottom)),triangles))
                graph=Set(minmax(corners[a],corners[b]) for (a,b) in _HEX_CORNER_EDGES if corners[a]!=corners[b])
                upper=[only([n for n in top if minmax(n,b) in graph]) for b in bottom]
                vertices=vcat(bottom,upper)
                target=quadratic ? :Pri15 : :Pri6
            elseif ncorner==4 && length(triangles)==4 && isempty(quads)
                base=first(triangles)
                vertices=vcat(base[[1,3,2]],only(setdiff(unique(corners),base)))
                target=quadratic ? :Tet10 : :Tet4
            elseif ncorner==5 && length(triangles)==4 && length(quads)==1
                quadratic && throw(ArgumentError("Hex20 → Pyr13 is not implemented; use an explicit supported element mesh"))
                base=only(quads)
                vertices=vcat(base[[1,4,3,2]],only(setdiff(unique(corners),base)))
                target=:Pyr5
            else
                throw(ArgumentError("Unsupported hexahedral collapse ($ncorner corner nodes)"))
            end
            conn=quadratic ? _quadratic_connectivity(target,vertices,mids) : vertices
        end
    end
    length(unique(conn))==length(conn) || throw(ArgumentError("Normalized connectivity still contains repeated nodes"))
    return (;element_type=target,connectivity=conn,source_positions=[findfirst(==(n),input) for n in conn])
end

"""Expand a supported native element into repeated-node ANSYS/Gmsh parent slots."""
function expand_degenerate_connectivity(parent::Symbol,target::Symbol,row::AbstractVector{<:Integer};ordering=:ansys)
    ordering in (:ansys,:gmsh,:native) || throw(ArgumentError("Unknown node ordering: $ordering"))
    expected=get(_NATIVE_ELEMENT_SIZE,target,0)
    expected>0 && length(row)==expected || throw(ArgumentError("Invalid target connectivity for $target"))
    all(>(0),row) && !_has_repeated_nodes(row) || throw(ArgumentError("Target must have distinct positive node IDs"))
    quadratic=parent in (:Quad8,:Hex20)
    if parent in (:Quad4,:Quad8) && target in (:Tri3,:Tri6)
        quadratic==(target==:Tri6) || throw(ArgumentError("Parent and target orders differ"))
        vertices=Int.(row[1:3]);corners=vertices[[1,2,3,3]]
        targetedges=((1,2),(2,3),(3,1))
        mids=quadratic ? Dict(minmax(vertices[a],vertices[b])=>Int(row[3+i]) for (i,(a,b)) in enumerate(targetedges)) : Dict{Tuple{Int,Int},Int}()
        edges=_QUAD_EDGES
    elseif parent in (:Hex8,:Hex20) && target in (:Pri6,:Pri15,:Tet4,:Tet10,:Pyr5)
        quadratic==(target in (:Pri15,:Tet10)) || throw(ArgumentError("Parent and target orders differ"))
        if target in (:Pri6,:Pri15)
            vertices=Int.(row[1:6]);corners=vertices[[1,2,3,3,4,5,6,6]]
            mids=quadratic ? Dict(minmax(vertices[a],vertices[b])=>Int(row[6+i]) for (i,(a,b)) in enumerate(_PRI15_EDGES)) : Dict{Tuple{Int,Int},Int}()
        elseif target==:Pyr5
            vertices=Int.(row);corners=vertices[[1,2,3,4,5,5,5,5]]
            mids=Dict{Tuple{Int,Int},Int}()
        else
            vertices=target==:Tet4 ? Int.(row) : [Int(row[findfirst(==(ntuple(k->k==i ? 2 : 0,4)),_tet_nodes(Val(2)))]) for i in 1:4]
            corners=vertices[[1,2,3,3,4,4,4,4]]
            mids=Dict{Tuple{Int,Int},Int}()
            if quadratic
                for (j,p) in enumerate(_tet_nodes(Val(2)))
                    maximum(p)==2 && continue
                    ids=findall(==(1),p)
                    mids[minmax(vertices[ids[1]],vertices[ids[2]])]=Int(row[j])
                end
            end
        end
        edges=ordering==:ansys ? _HEX_CORNER_EDGES : _HEX_GMSH_EDGES
    else
        throw(ArgumentError("Unsupported expansion: $target → $parent"))
    end
    if quadratic
        return vcat(corners,[corners[a]==corners[b] ? corners[a] : mids[minmax(corners[a],corners[b])] for (a,b) in edges])
    end
    return parent==:Hex8 && ordering==:native ? corners[[1,2,4,3,5,6,8,7]] : corners
end

struct NormalizedElementBlock
    element_type::Symbol
    connectivity::Matrix{Int}
    source_rows::Vector{Int}
end

"""Group normalized rows by actual element type, preserving global node IDs."""
function normalize_degenerate_mesh(parent::Symbol,connectivity::AbstractMatrix{<:Integer};ordering=:ansys)
    types=Symbol[]
    rows=Dict{Symbol,Vector{Vector{Int}}}()
    indices=Dict{Symbol,Vector{Int}}()
    for (i,row) in enumerate(eachrow(connectivity))
        normalized=normalize_degenerate_connectivity(parent,row;ordering)
        t=normalized.element_type
        if !haskey(rows,t)
            push!(types,t);rows[t]=Vector{Int}[];indices[t]=Int[]
        end
        push!(rows[t],normalized.connectivity);push!(indices[t],i)
    end
    blocks=NormalizedElementBlock[]
    for t in types
        matrix=Matrix{Int}(undef,length(rows[t]),length(first(rows[t])))
        for (i,row) in enumerate(rows[t]);matrix[i,:]=row;end
        push!(blocks,NormalizedElementBlock(t,matrix,indices[t]))
    end
    return blocks
end

"""
    assemble_degenerate_KMF(parent, connectivity, nodes, material, dim;
                            ordering=:ansys, int_order=5,
                            compute_mass=:consistent, chunk_size=256)

Normalize a possibly mixed parent block and assemble its native element blocks.
The result has K/M/F and `blocks` with original row IDs. Global node numbering
is preserved. Set boundary/point loads on the assembled system afterwards.
Chunk matrices are merged in a binary tree to bound temporary storage and avoid
repeated additions to a growing global sparse matrix.
"""
function assemble_degenerate_KMF(parent::Symbol,connectivity::AbstractMatrix{<:Integer},
        nodes::Matrix{Float64},material::AbstractMaterial,dim::Int;
        ordering=:ansys,int_order=5,compute_mass=:consistent,chunk_size=256)
    chunk_size>0 && int_order>0 || throw(ArgumentError("Positive chunk size and integration order required"))
    size(nodes,2)==dim || throw(ArgumentError("Node coordinate dimension mismatch"))
    all(n->1<=n<=size(nodes,1),connectivity) || throw(ArgumentError("Connectivity references a missing node"))
    blocks=normalize_degenerate_mesh(parent,connectivity;ordering)
    nd=size(nodes,1)*get_dofs_per_node(material)
    zero_result=(K=spzeros(nd,nd),M=spzeros(nd,nd),F=zeros(nd))
    parts=Dict{Int,typeof(zero_result)}()
    merge(a,b)=(K=a.K+b.K,M=a.M+b.M,F=a.F+b.F)
    for block in blocks, first in 1:chunk_size:size(block.connectivity,1)
        rows=first:min(first+chunk_size-1,size(block.connectivity,1))
        conn=Matrix(view(block.connectivity,rows,:))
        geom=precompute_geometric_data(block.element_type,int_order,dim,conn,nodes,material)
        all(j->isfinite(j[1]) && j[1]>0,geom.jacobian_transformation_data) || throw(ArgumentError("Invalid Jacobian after connectivity normalization"))
        value=assemble_KMF(conn,nodes,material,dim,geom;compute_mass)
        level=0
        while haskey(parts,level)
            value=merge(pop!(parts,level),value);level+=1
        end
        parts[level]=value
    end
    result=zero_result
    for level in sort!(collect(keys(parts)))
        result=merge(result,pop!(parts,level))
    end
    return (;result...,blocks)
end
