using SparseArrays, UUIDs, Libdl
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
