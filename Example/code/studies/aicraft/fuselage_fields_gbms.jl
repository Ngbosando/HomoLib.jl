module FuselageFieldsGBMS

include("fuselage_cell.jl")
include("aircraft_article_case.jl")
include(joinpath(@__DIR__, "..", "structural_fields.jl"))
using .StructuralFields
using PeriodicStructures: fixed_interface_modes, gbms_reduce_cell
using LinearAlgebra, SparseArrays, Printf, Serialization, SHA, Random
using CairoMakie
include("fuselage_fields_plots.jl")

# =============================================================================
# 1. SHARED PHYSICAL MODEL, ARTICLE LOAD AND OBSERVATION
# =============================================================================

function build_model(; circumferential_divisions = 32)
    p = aircraft_fuselage_article_problem()
    t0 = time()
    mesh = article_aircraft_fuselage_gmsh(""; radius = p.shell.radius,
        pitch = p.substructure.length, head_length = p.junctions.P3.length,
        p1_substructures = p.periodic_structures.P1.cells,
        p4_substructures = 4, p2_substructures = p.periodic_structures.P2.cells,
        circumferential_divisions, doors = true, write_mesh = false, show_gui = false)
    nodes, elements = mesh.nodes, mesh.elements
    radius(n) = hypot(nodes[n, 2], nodes[n, 3])
    function thickness(ids)
        sum(nodes[ids, 1]) / 4 <= 4.0 + 1e-9 && return p.shell.skin_thickness
        radii = radius.(ids)
        maximum(radii) - minimum(radii) > 0.02 || return p.shell.skin_thickness
        skin = ids[abs.(radii .- p.shell.radius) .< p.stiffeners.height/2]
        isempty(skin) && return p.shell.skin_thickness
        return maximum(nodes[skin, 1]) - minimum(nodes[skin, 1]) > 1e-6 ?
            p.stiffeners.axial_thickness : p.stiffeners.circumferential_thickness
    end
    tvec = thickness.(eachrow(elements))
    mat = p.material
    K, M = assemble_shell(elements, nodes, tvec, mat.E, mat.nu, mat.rho)
    bc = aircraft_fuselage_boundary_conditions(nodes, mesh.physical_nodes;
                                               group = "LOADED_RIGHT_END", force = 1.0)
    observation = zeros(size(K, 1))
    observation[first(bc.load_dofs)] = 1
    directions = zeros(size(K, 1), 3)
    for d in 1:3
        directions[d:6:end, d] .= 1
    end
    materials = map(tvec) do t
        A, _, Ds = shell_constitutive(mat.E, mat.nu, t)
        (A = A, layers = [(zlo = -t/2, zhi = t/2, C = A/t)], shear_C = Ds/t)
    end
    @printf("[fuselage fields] %d nodes | %d DOF | free-free | opposed forces at right edge\n",
            size(nodes, 1), size(K, 1))
    return (K = K, M = M, nodes = nodes, elements = elements, force = bc.force,
            observation = observation, directions = directions, stride = 6, kind = :quad,
            eta = mat.eta, recover = identity, rigid_basis = rigid_motions(nodes, 6),
            materials = materials, params = p, load_dofs = bc.load_dofs,
            thickness = tvec, assembly_time = time() - t0, circumferential_divisions = circumferential_divisions)
end

# =============================================================================
# 2. GBMS SUPER-ELEMENTS: CB INTERIORS AND LCC INTERFACES
# =============================================================================

function orthogonal_columns(A; tolerance = 1e-10)
    decomposition = svd(A)
    keep = decomposition.S .> tolerance * maximum(decomposition.S)
    return decomposition.U[:, keep]
end

function real_internal_basis(vectors, mass)
    # Complex phases and degenerate pairs must not be discarded by real.(Phi).
    basis = orthogonal_columns(hcat(real.(vectors), imag.(vectors)))
    return basis / cholesky(Symmetric(basis' * mass * basis)).U
end

function projected_matrix(A,T;blocksize=128,label="projected matrix")
    rows,values = Int[],Float64[]
    column_pointers = Vector{Int}(undef,size(T,2)+1)
    column_pointers[1] = 1
    for first in 1:blocksize:size(T,2)
        ids = first:min(first+blocksize-1,size(T,2))
        column_pointers[first+1:last(ids)+1] .= length(values)+1
        support = sort(unique(rowvals(T[:,ids])))
        isempty(support) && continue
        physical_rows = sort(unique(rowvals(A[:,support])))
        isempty(physical_rows) && continue
        local_T = T[physical_rows,:]
        _,columns,_ = findnz(local_T)
        active = sort(unique(columns))
        isempty(active) && continue
        # Sparse-dense products avoid the large temporary sparse-sparse product.
        block = transpose(local_T[:,active]) *
            (A[physical_rows,support]*Matrix(T[support,ids]))
        for (j,column) in enumerate(ids)
            for (i,row) in enumerate(active)
                v = block[i,j]
                iszero(v) && continue
                push!(rows,row); push!(values,v)
            end
            column_pointers[column+1] = length(values)+1
        end
        if size(T,2)>2000 && (first==1 || div(first-1,blocksize)%20==0 || last(ids)==size(T,2))
            @printf("[GBMS %s] columns %d/%d\n",label,last(ids),size(T,2))
            flush(stdout)
        end
    end
    return SparseMatrixCSC(size(T,2),size(T,2),column_pointers,rows,values)
end

function fixed_interface_basis(cell,retained)
    if size(cell.MII,1) <= 600
        spectrum = eigen(Symmetric(Matrix(cell.KII)),Symmetric(Matrix(cell.MII)))
        return spectrum.vectors[:,1:retained]
    end
    modes = fixed_interface_modes(cell.KII,cell.MII;nev=retained)
    return real_internal_basis(modes.vectors,cell.MII)
end

function preserve_rigid_directions(phi,mass,missing;reference_norms)
    residual = missing-phi*(phi'*mass*missing)
    decomposition = svd(residual ./ transpose(reference_norms))
    keep = decomposition.S .> 1e-10
    added = count(keep)
    if added > 0
        augmented = hcat(phi,decomposition.U[:,keep])
        phi = augmented / cholesky(Symmetric(augmented'*mass*augmented)).U
    end
    return phi,phi'*mass*missing,added
end

function internal_basis_reference(gbms)
    blocks = map(gbms.internal_groups) do ids
        local_T = gbms.T[:,ids]
        rows = sort(unique(rowvals(local_T)))
        (;rows,vectors=Matrix(local_T[rows,:]))
    end
    return (;blocks)
end

function ring_rigid_traces(nodes)
    R = zeros(6size(nodes, 1), 6)
    center = vec(sum(nodes; dims = 1) / size(nodes, 1))
    for (i, x) in enumerate(eachrow(nodes))
        r = x - center
        R[6i-5:6i-3, 1:3] .= Matrix{Float64}(I, 3, 3)
        R[6i-5:6i-3, 4:6] .= [0 r[3] -r[2]; -r[3] 0 r[1]; r[2] -r[1] 0]
        R[6i-2:6i, 4:6] .= Matrix{Float64}(I, 3, 3)
    end
    return R
end

function build_super_elements(model; nfixed = 80, fmax = 200.0, n_bar = 4.0,
                              reduce_boundary = true, junction_modes = (350, 114),
                              mac_threshold = 1.0, internal_reference = nothing,
                              enrichment_output=nothing,snapshot_tolerance=1e-6)
    t0 = time()
    ntheta = model.circumferential_divisions
    c = build_fuselage_cell(; ntheta)
    key(nodes, n) = (round(nodes[n, 2]; digits = 7), round(nodes[n, 3]; digits = 7))
    left = sort(c.ind_BACK; by = n -> key(c.nodes, n))
    right = sort(c.ind_FRONT; by = n -> key(c.nodes, n))
    all(key(c.nodes, l) == key(c.nodes, r) for (l, r) in zip(left, right)) ||
        error("Reference-cell interfaces do not match.")
    perm = vcat(nodal_dofs(left, 6), nodal_dofs(right, 6), nodal_dofs(c.ind_I, 6))
    nb = 6length(left)
    cell = canonical_cell(c.K[perm, perm], c.M[perm, perm], collect(1:nb),
                          collect(nb+1:2nb), collect(2nb+1:length(perm)); pitch = 0.4)
    gbms = reduce_boundary ? gbms_reduce_cell(cell; nfixed = min(nfixed, length(cell.dofI)), fmax, n_bar,
                            mac_threshold, verbose = true) : nothing
    basis = if reduce_boundary
        raw = gbms.lcc.Psi_LR
        orthogonal_columns(hcat(real.(raw), imag.(raw)))
    else
        Matrix{Float64}(I, nb, nb)
    end
    StructuralFields.release_factor!(cell.KII_factor)
    additional_setup = 0.0
    if enrichment_output !== nothing
        enriched = snapshot_interface_enrichment(model,basis,c.nodes[left,:],enrichment_output;
            nfixed,junction_modes,fmax,tolerance=snapshot_tolerance,internal_reference)
        basis = enriched.basis
        additional_setup = enriched.additional_setup
    end
    node_key = Dict(key(c.nodes, n) => i for (i, n) in enumerate(left))

    ends = vcat([0.0, 4.0], collect(4.4:0.4:16.0), [17.6], collect(18.0:0.4:21.6))
    # Assign elements by axial centroid; circumferential frames remain in the
    # cell containing them. Membership of actual nodes defines shared DOFs.
    assignments = [clamp(searchsortedlast(ends, sum(model.nodes[ids, 1])/4 + 1e-9),
                         1, length(ends)-1) for ids in eachrow(model.elements)]
    parts = [findall(==(j), assignments) for j in 1:length(ends)-1]
    used_nodes = [sort(unique(vec(model.elements[ids, :]))) for ids in parts]
    memberships = zeros(Int, size(model.nodes, 1))
    for ids in used_nodes
        memberships[ids] .+= 1
    end
    boundary_nodes = findall(>(1), memberships)
    end_nodes = findall(x -> abs(x - last(ends)) < 1e-7, model.nodes[:, 1])
    boundary_nodes = sort(unique(vcat(boundary_nodes, end_nodes)))
    boundary_set = Set(boundary_nodes)
    boundary_rows, boundary_cols, boundary_vals = Int[], Int[], Float64[]
    rigid_coefficients = Matrix{Float64}[]
    boundary_sizes = Int[]
    offset = 0
    for x in sort(unique(round.(model.nodes[boundary_nodes, 1]; digits = 7)))
        nodes = filter(n -> abs(model.nodes[n, 1] - x) < 1e-7, boundary_nodes)
        trace = zeros(6length(nodes), size(basis, 2))
        for (i, n) in enumerate(nodes)
            yz = key(model.nodes, n)
            haskey(node_key, yz) || error("Unmatched GBMS interface node at $(model.nodes[n, :]).")
            j = node_key[yz]
            trace[6i-5:6i, :] .= basis[6j-5:6j, :]
        end
        # Rigid traces preserve free-free kinematics. Explicit force/observation
        # traces avoid losing a localized load under boundary compression.
        dofs = nodal_dofs(nodes, 6)
        B = orthogonal_columns(hcat(trace, ring_rigid_traces(model.nodes[nodes, :]),
                                    real.(model.force[dofs]), model.observation[dofs]))
        push!(rigid_coefficients, B' * model.rigid_basis[dofs,:])
        push!(boundary_sizes, size(B,2))
        for j in axes(B, 2), i in axes(B, 1)
            iszero(B[i, j]) && continue
            push!(boundary_rows, dofs[i]); push!(boundary_cols, offset+j); push!(boundary_vals, B[i,j])
        end
        offset += size(B, 2)
    end
    boundary_T = sparse(boundary_rows, boundary_cols, boundary_vals, size(model.K,1), offset)
    boundary_rigid = vcat(rigid_coefficients...)
    rigid_norms = vec(sqrt.(sum(abs2,model.rigid_basis;dims=1)))
    Is, Js, Vs = copy(boundary_rows), copy(boundary_cols), copy(boundary_vals)
    internal_groups = UnitRange{Int}[]
    internal_rigid = Matrix{Float64}[]
    rigid_enrichment_sizes = Int[]
    periodic_bases = NamedTuple[]
    for (part, nodes) in enumerate(used_nodes)
        masters = nodal_dofs(filter(in(boundary_set), nodes), 6)
        internal_nodes = sort(filter(n -> !(n in boundary_set), nodes);
            by=n->(round(model.nodes[n,1]-ends[part];digits=7),key(model.nodes,n)...))
        internal = nodal_dofs(internal_nodes,6)
        order = vcat(masters, internal)
        nm = length(masters)
        ni = length(internal)
        ni == 0 && continue
        localcell = canonical_cell(model.K[order, order], model.M[order, order],
            collect(1:nm), Int[], collect(nm+1:nm+ni))
        retained = part == 1 ? junction_modes[1] :
                   part == model.params.periodic_structures.P1.cells+2 ? junction_modes[2] : nfixed
        retained = min(retained,ni)
        match = findfirst(periodic_bases) do saved
            size(saved.phi) == (ni,retained) &&
            isapprox(saved.K,localcell.KII;rtol=1e-10) &&
            isapprox(saved.M,localcell.MII;rtol=1e-10)
        end
        phi = if internal_reference !== nothing
            if hasproperty(internal_reference,:blocks)
                saved = internal_reference.blocks[part]
                permutation = indexin(internal,saved.rows)
                any(isnothing,permutation) && error("Internal basis reference has unmatched physical DOFs.")
                saved.vectors[Int.(permutation),:]
            else
                ids = internal_reference.internal_groups[part]
                Matrix(internal_reference.T[internal,ids])
            end
        elseif match === nothing
            calculated = fixed_interface_basis(localcell,retained)
            ni <= 600 && push!(periodic_bases,(K=localcell.KII,M=localcell.MII,phi=calculated))
            calculated
        else
            saved = periodic_bases[match].phi
            saved / cholesky(Symmetric(saved'*localcell.MII*saved)).U
        end
        _,active_columns,_ = findnz(boundary_T[masters,:])
        relevant = sort(unique(active_columns))
        boundary_extension = -(localcell.KII_factor \
            (localcell.KIM * Matrix(boundary_T[masters, relevant])))
        missing = model.rigid_basis[internal,:]-boundary_extension*boundary_rigid[relevant,:]
        phi,rigid_coordinates,added = preserve_rigid_directions(phi,localcell.MII,missing;
                                                               reference_norms=rigid_norms)
        push!(internal_rigid,rigid_coordinates)
        push!(rigid_enrichment_sizes,size(phi,2)-retained)
        for (j, global_j) in enumerate(relevant), i in axes(boundary_extension, 1)
            v = boundary_extension[i,j]
            iszero(v) && continue
            push!(Is, internal[i]); push!(Js, global_j); push!(Vs, v)
        end
        push!(internal_groups,offset+1:offset+size(phi,2))
        for j in axes(phi, 2), i in axes(phi, 1)
            iszero(phi[i,j]) && continue
            push!(Is, internal[i]); push!(Js, offset+j); push!(Vs, phi[i,j])
        end
        offset += size(phi, 2)
        StructuralFields.release_factor!(localcell.KII_factor)
        @printf("[GBMS] part %d/%d | internal %d -> %d | basis %s | rigid additions %d\n",
                part,length(parts),ni,size(phi,2),internal_reference !== nothing || match !== nothing ? "reused" : "computed",added)
        flush(stdout)
    end
    T = sparse(Is, Js, Vs, size(model.K,1), offset)
    rigid_basis = vcat(boundary_rigid,internal_rigid...)
    rigid_error = norm(T*rigid_basis-model.rigid_basis)/norm(model.rigid_basis)
    rigid_error < 1e-7 || error("GBMS lost a rigid motion: relative reconstruction error $rigid_error.")
    empty!(Is);empty!(Js);empty!(Vs)
    GC.gc()
    Kr = projected_matrix(model.K,T;label="stiffness projection")
    GC.gc()
    Mr = projected_matrix(model.M,T;label="mass projection")
    @printf("[GBMS] retained interface DOF %d:%d | rigid reconstruction %.3e\n",
            minimum(boundary_sizes),maximum(boundary_sizes),rigid_error)
    @printf("[GBMS] %d -> %d DOF | %.2f%% DOF reduction | setup %.2fs\n",
            size(T,1), size(T,2), 100*(1-size(T,2)/size(T,1)), time()-t0+additional_setup)
    return (K = Kr, M = Mr, T = T, force = T' * model.force,
            observation = T' * model.observation, setup_time = time()-t0+additional_setup,
            rigid_basis, rigid_error, boundary_sizes, nfixed, junction_modes,rigid_enrichment_sizes,
            boundary_dof=size(boundary_T,2),internal_groups)
end

# Dynamic elimination is exact within the GBMS model. Distinct super-element
# interiors are independent; only their shared retained traces are assembled.
function prepare_gbms_solver(gbms)
    t0 = time()
    nb = gbms.boundary_dof
    bb = 1:nb
    Kbb,Mbb = gbms.K[bb,bb],gbms.M[bb,bb]
    rows,cols,_ = findnz(sparse(Kbb .!= 0)+sparse(Mbb .!= 0))
    groups = NamedTuple[]
    for ids in gbms.internal_groups
        _,pk,_ = findnz(gbms.K[ids,bb])
        _,pm,_ = findnz(gbms.M[ids,bb])
        ports = sort(unique(vcat(pk,pm)))
        for j in ports,i in ports
            push!(rows,i); push!(cols,j)
        end
        push!(groups,(;ids,ports,Kii=Matrix(gbms.K[ids,ids]),Mii=Matrix(gbms.M[ids,ids]),
            Kbi=Matrix(gbms.K[ports,ids]),Mbi=Matrix(gbms.M[ports,ids]),
            Kib=Matrix(gbms.K[ids,ports]),Mib=Matrix(gbms.M[ids,ports])))
    end
    pattern = sparse(rows,cols,ones(length(rows)),nb,nb)
    rows,cols,_ = findnz(pattern)
    slots = Dict((r,c)=>i for (i,(r,c)) in enumerate(zip(rows,cols)))
    blocks = [merge(g,(;slots=[slots[(i,j)] for i in g.ports,j in g.ports])) for g in groups]
    return (D=sparse(rows,cols,zeros(ComplexF64,length(rows)),nb,nb),
        kv=[Kbb[r,c] for (r,c) in zip(rows,cols)],
        mv=[Mbb[r,c] for (r,c) in zip(rows,cols)],blocks,
        force=gbms.force,observation=gbms.observation,nb,ndof=size(gbms.K,1),
        elapsed=time()-t0)
end

function gbms_harmonic_solution(context,frequency;eta,factor=nothing)
    stiffness = 1+im*eta
    omega2 = (2pi*frequency)^2
    @. context.D.nzval = stiffness*context.kv-omega2*context.mv
    rhs = copy(context.force[1:context.nb])
    interiors = Matrix{ComplexF64}[]
    for g in context.blocks
        Dii = stiffness*g.Kii-omega2*g.Mii
        Dbi = stiffness*g.Kbi-omega2*g.Mbi
        Dib = stiffness*g.Kib-omega2*g.Mib
        solved = lu(Dii)\hcat(Dib,context.force[g.ids])
        schur = Dbi*solved[:,1:length(g.ports)]
        for j in axes(schur,2),i in axes(schur,1)
            context.D.nzval[g.slots[i,j]] -= schur[i,j]
        end
        rhs[g.ports] .-= Dbi*solved[:,end]
        push!(interiors,solved)
    end
    if factor === nothing
        factor = lu(context.D)
    else
        finalize(factor.numeric)
        lu!(factor,context.D;reuse_symbolic=true)
    end
    q = zeros(ComplexF64,context.ndof)
    q[1:context.nb] .= factor\rhs
    for (g,solved) in zip(context.blocks,interiors)
        q[g.ids] .= solved[:,end]-solved[:,1:length(g.ports)]*q[g.ports]
    end
    return q,factor
end

function gbms_frequency_sweep(gbms,frequencies;eta,checkpoint=nothing,context=prepare_gbms_solver(gbms))
    response = zeros(ComplexF64,length(frequencies))
    steps = zeros(length(frequencies))
    factor = nothing
    for (i,f) in enumerate(frequencies)
        steps[i] = @elapsed begin
            q,factor = gbms_harmonic_solution(context,f;eta,factor)
            response[i] = dot(context.observation,q)
        end
        checkpoint === nothing || serialize(checkpoint,(;frequencies=collect(frequencies),
            completed=i,response=response[1:i],times=steps[1:i],label="GBMS super-elements"))
        if i == 1 || i % 20 == 0 || i == length(frequencies)
            @printf("[GBMS complete FRF] %d/%d | %.3f Hz | %.2f s\n",i,length(frequencies),f,sum(steps))
            flush(stdout)
        end
    end
    factor === nothing || StructuralFields.release_factor!(factor)
    return (;frequencies=collect(frequencies),response,steps,elapsed=sum(steps),dof=size(gbms.K,1))
end

# The axial interface graph is block tridiagonal. Dense local elimination
# avoids a global sparse factorization while retaining every projected DOF.
function prepare_chain_solver(gbms;T=ComplexF64)
    t0 = time()
    sizes = hasproperty(gbms,:boundary_sizes) ? gbms.boundary_sizes : [gbms.boundary_dof]
    offsets = vcat(0,cumsum(sizes))
    ranges = [offsets[j]+1:offsets[j+1] for j in eachindex(sizes)]
    nb = gbms.boundary_dof
    last(offsets)==nb || error("Interface dimensions do not sum to the boundary dimension.")
    owner = vcat((fill(j,s) for (j,s) in enumerate(sizes))...)
    for A in (gbms.K,gbms.M),column in 1:nb,p in nzrange(A,column)
        row = rowvals(A)[p]
        row<=nb || continue
        abs(owner[row]-owner[column])<=1 || iszero(nonzeros(A)[p]) ||
            error("The retained interface graph is not an axial block chain.")
    end
    diagonal = [(;K=Matrix(gbms.K[r,r]),M=Matrix(gbms.M[r,r]),work=zeros(T,length(r),length(r))) for r in ranges]
    upper = [(;K=Matrix(gbms.K[ranges[j],ranges[j+1]]),M=Matrix(gbms.M[ranges[j],ranges[j+1]]),
               work=zeros(T,sizes[j],sizes[j+1]),transfer=zeros(T,sizes[j],sizes[j+1])) for j in 1:length(ranges)-1]
    lower = [(;K=Matrix(gbms.K[ranges[j+1],ranges[j]]),M=Matrix(gbms.M[ranges[j+1],ranges[j]]),
               work=zeros(T,sizes[j+1],sizes[j])) for j in 1:length(ranges)-1]
    blocks = map(gbms.internal_groups) do ids
        _,ki,_ = findnz(gbms.K[ids,1:nb])
        _,mi,_ = findnz(gbms.M[ids,1:nb])
        ports = sort(unique(vcat(ki,mi)))
        groups = sort(unique(owner[ports]))
        length(groups)<=2 && (length(groups)<2 || last(groups)==first(groups)+1) ||
            error("A super-element spans more than two neighboring interfaces.")
        positions = [findall(p->owner[p]==j,ports) for j in groups]
        local_rows = [ports[p].-first(ranges[j]).+1 for (j,p) in zip(groups,positions)]
        (;ids,ports,groups,positions,local_rows,
          Kii=Matrix(gbms.K[ids,ids]),Mii=Matrix(gbms.M[ids,ids]),
          Kib=Matrix(gbms.K[ids,ports]),Mib=Matrix(gbms.M[ids,ports]),
          Kbi=Matrix(gbms.K[ports,ids]),Mbi=Matrix(gbms.M[ports,ids]),
          Dii=zeros(T,length(ids),length(ids)),Dib=zeros(T,length(ids),length(ports)),
          Dbi=zeros(T,length(ports),length(ids)),elimination=zeros(T,length(ids),length(ports)))
    end
    factor_type = LU{T,Matrix{T},Vector{Int}}
    return (;ranges,nb,ndof=size(gbms.K,1),diagonal,upper,lower,blocks,
        boundary_factors=Vector{factor_type}(undef,length(ranges)),
        interior_factors=Vector{factor_type}(undef,length(blocks)),elapsed=time()-t0)
end

function factor_chain!(context;stiffness,omega_squared)
    for block in context.diagonal
        @. block.work = stiffness*block.K-omega_squared*block.M
    end
    for block in context.upper
        @. block.work = stiffness*block.K-omega_squared*block.M
    end
    for block in context.lower
        @. block.work = stiffness*block.K-omega_squared*block.M
    end
    for (j,g) in enumerate(context.blocks)
        @. g.Dii = stiffness*g.Kii-omega_squared*g.Mii
        @. g.Dib = stiffness*g.Kib-omega_squared*g.Mib
        @. g.Dbi = stiffness*g.Kbi-omega_squared*g.Mbi
        context.interior_factors[j] = lu!(g.Dii)
        ldiv!(g.elimination,context.interior_factors[j],g.Dib)
        schur = g.Dbi*g.elimination
        for (i,gi) in enumerate(g.groups),(k,gk) in enumerate(g.groups)
            target = gi==gk ? context.diagonal[gi].work :
                     gi<gk ? context.upper[gi].work : context.lower[gk].work
            target[g.local_rows[i],g.local_rows[k]] .-= schur[g.positions[i],g.positions[k]]
        end
    end
    for j in eachindex(context.ranges)
        if j>1
            previous = context.upper[j-1]
            ldiv!(previous.transfer,context.boundary_factors[j-1],previous.work)
            context.diagonal[j].work .-= context.lower[j-1].work*previous.transfer
        end
        context.boundary_factors[j] = lu!(context.diagonal[j].work)
    end
    return context
end

function chain_solve(context,rhs)
    b = ndims(rhs)==1 ? reshape(rhs,:,1) : rhs
    boundary_rhs = Matrix(b[1:context.nb,:])
    interiors = [context.interior_factors[j]\b[g.ids,:] for (j,g) in enumerate(context.blocks)]
    for (g,z) in zip(context.blocks,interiors)
        boundary_rhs[g.ports,:] .-= g.Dbi*z
    end
    q = similar(boundary_rhs,context.ndof,size(b,2))
    for (j,r) in enumerate(context.ranges)
        local_rhs = boundary_rhs[r,:]
        if j>1
            local_rhs .-= context.lower[j-1].work*q[context.ranges[j-1],:]
        end
        q[r,:] .= context.boundary_factors[j]\local_rhs
    end
    for j in length(context.ranges)-1:-1:1
        q[context.ranges[j],:] .-= context.upper[j].transfer*q[context.ranges[j+1],:]
    end
    for (g,z) in zip(context.blocks,interiors)
        q[g.ids,:] .= z-g.elimination*q[g.ports,:]
    end
    return ndims(rhs)==1 ? vec(q) : q
end

function gbms_chain_sweep(gbms,frequencies;eta,checkpoint=nothing,snapshot_callback=nothing,
                          retain_displacement=false,context=prepare_chain_solver(gbms))
    response,steps = zeros(ComplexF64,length(frequencies)),zeros(length(frequencies))
    q = ComplexF64[]
    for (i,f) in enumerate(frequencies)
        steps[i] = @elapsed begin
            factor_chain!(context;stiffness=1+im*eta,omega_squared=(2pi*f)^2)
            q = chain_solve(context,gbms.force)
            response[i] = dot(gbms.observation,q)
        end
        snapshot_callback===nothing || snapshot_callback(i,f,q)
        if i==1 || i%20==0 || i==length(frequencies)
            residual = norm((1+im*eta)*(gbms.K*q)-(2pi*f)^2*(gbms.M*q)-gbms.force)/norm(gbms.force)
            residual<1e-7 || error("The reduced block-chain residual at $f Hz is $residual.")
            @printf("[GBMS block chain] %d/%d | %.3f Hz | %.2f s | residual %.3e\n",
                    i,length(frequencies),f,sum(steps),residual)
            flush(stdout)
        end
        checkpoint===nothing || serialize(checkpoint,(;frequencies=collect(frequencies),completed=i,
            response=response[1:i],times=steps[1:i],label="GBMS block chain"))
    end
    result = (;frequencies=collect(frequencies),response,steps,elapsed=sum(steps),dof=size(gbms.K,1),
               solver=:block_chain)
    return retain_displacement ? merge(result,(;displacement=q)) : result
end

# =============================================================================
# 3. LOAD-PARTICIPATING MODES OVER THE COMPLETE ANALYSIS BAND
# =============================================================================

function chain_elastic_modes(gbms;count=6,blocksize=30,tolerance=1e-6,maxiter=200,
        shift_hz=1.0,rigid_cutoff_hz=0.01,rigid_mac_threshold=0.95,progress_every=10)
    t0 = time()
    n = size(gbms.K,1)
    p = min(n,max(count+12,blocksize))
    context = prepare_chain_solver(gbms;T=Float64)
    factor_chain!(context;stiffness=1.0,omega_squared=-(2pi*shift_hz)^2)
    Q = randn(MersenneTwister(731),n,p)
    projection = if hasproperty(gbms,:rigid_basis) && size(gbms.rigid_basis,2)>0
        R = gbms.rigid_basis
        gram = cholesky(Symmetric(R'*gbms.M*R)).U
        (R/gram)'*gbms.M
    else
        zeros(0,n)
    end
    for iteration in 1:maxiter
        Q = chain_solve(context,gbms.M*Q)
        Q = Matrix(qr(Q).Q[:,1:p])
        MQ = gbms.M*Q
        C = cholesky(Symmetric(Q'*MQ)).U
        Q = Q/C
        MQ = MQ/C
        KQ = gbms.K*Q
        ritz = eigen(Symmetric(Q'*KQ))
        Q = Q*ritz.vectors
        KQ = KQ*ritz.vectors
        MQ = MQ*ritz.vectors
        values = ritz.values
        minimum(values)>=-(2pi*rigid_cutoff_hz)^2 ||
            error("Negative stiffness eigenvalue in the reduced modal solve: $(minimum(values)).")
        rigid_fraction = vec(sum(abs2,projection*Q;dims=1))
        rigid = findall(j->values[j]<=(2pi*rigid_cutoff_hz)^2 || rigid_fraction[j]>=rigid_mac_threshold,1:p)
        selected = setdiff(collect(1:p),rigid)
        length(selected)>=count || error("The modal block contains too few elastic directions.")
        selected = selected[1:count]
        residual = [norm(KQ[:,j]-values[j]*MQ[:,j])/
            max(norm(KQ[:,j]),abs(values[j])*norm(MQ[:,j]),eps()) for j in selected]
        if iteration==1 || iteration%progress_every==0
            @printf("[chain modes] iteration %d | count %d | residual %.3e | %.1f s\n",
                    iteration,count,maximum(residual),time()-t0)
            flush(stdout)
        end
        if maximum(residual)<=tolerance
            return (;frequencies=sqrt.(values[selected])/(2pi),vectors=Q[:,selected],
                values=values[selected],residual,rigid_count=length(rigid),
                excluded_frequencies=sqrt.(max.(values[rigid],0))/(2pi),
                excluded_rigid_fraction=rigid_fraction[rigid],elapsed=time()-t0,iterations=iteration,
                orthogonality=norm(Q[:,selected]'*gbms.M*Q[:,selected]-I))
        end
    end
    error("The load-participating modal spectrum did not converge in $maxiter iterations.")
end

function participating_modes(model,gbms; fmax=200.0,count=6,initial_count=384,
                             modal_options=(;tolerance=1e-5))
    t0 = time()
    requested = min(initial_count,size(gbms.K,1)-12)
    function solve_spectrum(k)
        options = merge((;blocksize=min(size(gbms.K,1),ceil(Int,1.5k)+12)),modal_options)
        return hasproperty(gbms,:boundary_sizes) ? chain_elastic_modes(gbms;count=k,options...) :
            elastic_modes(gbms.K,gbms.M;count=k,rigid_basis=gbms.rigid_basis,options...)
    end
    spectrum = solve_spectrum(requested)
    while last(spectrum.frequencies) <= fmax
        requested = min(2requested,size(gbms.K,1)-12)
        requested > length(spectrum.frequencies) || error("The modal search did not cover $fmax Hz.")
        @printf("[fuselage modes] extending search to %d modes; current upper frequency %.3f Hz\n",
                requested,last(spectrum.frequencies))
        flush(stdout)
        spectrum = solve_spectrum(requested)
    end
    keep = findall(<=(fmax),spectrum.frequencies)
    candidates = NamedTuple[]
    # Orient repeated eigenspaces along the actual force, not an arbitrary
    # sine/cosine eigenvector returned by the eigensolver.
    start = 1
    while start <= length(keep)
        stop = start
        while stop < length(keep) && isapprox(spectrum.values[keep[stop+1]],
                                             spectrum.values[keep[start]];rtol=1e-8,atol=1e-6)
            stop += 1
        end
        ids = keep[start:stop]
        V = spectrum.vectors[:,ids]
        g = V' * real.(gbms.force)
        score = sum(abs2,g)
        if score > eps(Float64)^2*sum(abs2,gbms.force)
            coefficients = g/sqrt(score)
            push!(candidates,(score=score,vector=V*coefficients,
                value=sum(abs2.(coefficients).*spectrum.values[ids])))
        end
        start = stop+1
    end
    length(candidates) >= count || error("Only $(length(candidates)) loaded elastic eigenspaces below $fmax Hz.")
    sort!(candidates;by=c->c.score,rev=true)
    chosen = candidates[1:count]
    vectors = hcat((c.vector for c in chosen)...)
    values = [c.value for c in chosen]
    residual = [norm(gbms.K*v-values[j]*(gbms.M*v))/
                max(norm(gbms.K*v),values[j]*norm(gbms.M*v),eps())
                for (j,v) in enumerate(eachcol(vectors))]
    tolerance = hasproperty(modal_options,:tolerance) ? modal_options.tolerance : 1e-6
    maximum(residual) < 2tolerance || error("Participating modal residuals are too large: $residual.")
    physical = gbms.T*vectors
    load_norm = real(dot(model.force,model.M\model.force))
    modes = merge(spectrum,(;vectors,values,frequencies=sqrt.(values)/(2pi),residual,
        selection=:load_participation,band_hz=(0.0,fmax),elapsed=time()-t0,
        orthogonality=norm(vectors'*gbms.M*vectors-I),
        searched_modes=length(keep),search_upper_hz=last(spectrum.frequencies),
        candidate_frequencies=sqrt.([c.value for c in candidates])/(2pi),
        candidate_load_percent=100 .* [c.score for c in candidates]/load_norm))
    mass = mass_participation(model.M,(;vectors=physical),model.force,model.directions)
    return modes,mass
end

# =============================================================================
# 4. PROJECTED-MATRIX VALIDATION AND REUSABLE NUMERICAL CACHES
# =============================================================================

function validate_projection(model,gbms)
    all(>(0),diag(gbms.M)) || error("The GBMS mass has a nonpositive diagonal.")
    q = [sin(j) for j in axes(gbms.K,1)]
    u = gbms.T*q
    isapprox(dot(q,gbms.K*q),dot(u,model.K*u);rtol=1e-10) || error("GBMS stiffness projection mismatch.")
    isapprox(dot(q,gbms.M*q),dot(u,model.M*u);rtol=1e-10) || error("GBMS mass projection mismatch.")
    isapprox(gbms.force,gbms.T'*model.force) || error("GBMS load projection mismatch.")
    isapprox(gbms.observation,gbms.T'*model.observation) || error("GBMS observation projection mismatch.")
    return nothing
end

function model_fingerprint(model)
    io = IOBuffer()
    serialize(io,(model.nodes,model.elements,model.K,model.M,
                  model.force,model.observation,model.eta))
    return sha256(take!(io))
end

function cached_physical_model(output;circumferential_divisions,reuse_cache)
    ast = Meta.parseall(read(@__FILE__,String))
    declarations = only(e for e in ast.args if e isa Expr && e.head === :module).args[end].args
    builder = deepcopy(only(e for e in declarations if e isa Expr && e.head === :function &&
        e.args[1] isa Expr && e.args[1].head === :call && e.args[1].args[1] === :build_model))
    Base.remove_linenums!(builder)
    sources = [joinpath(@__DIR__,"aircraft_article_case.jl"),
        joinpath(@__DIR__,"..","..","mesh","article_aircraft_fuselage.jl"),
        joinpath(@__DIR__,"..","..","mesh","wfe_article_gmsh_helpers.jl"),
        joinpath(@__DIR__,"..","..","mesh","shell_mitc4.jl"),
        joinpath(@__DIR__,"..","structural_fields.jl")]
    io = IOBuffer()
    serialize(io,(circumferential_divisions,builder,[sha256(read(path)) for path in sources]))
    signature = sha256(take!(io))
    path = joinpath(output,"physical_model.jls")
    if reuse_cache && isfile(path)
        saved = deserialize(path)
        if saved.signature == signature
            println("[fuselage] reusing the unchanged physical mesh and FE matrices")
            return saved.model
        end
    end
    model = build_model(;circumferential_divisions)
    serialize(path,(;signature,model))
    return model
end

function cached_super_elements(model,output; nfixed,n_bar,fmax,junction_modes,reuse_cache,
                               mac_threshold=1.0,enrich_boundary=true,snapshot_tolerance=1e-6)
    signature = (;version=6,physical=model_fingerprint(model),nfixed,n_bar,fmax,junction_modes,
                  mac_threshold,enrich_boundary,snapshot_tolerance)
    path = joinpath(output,"super_elements.jls")
    internal_reference = nothing
    if reuse_cache && isfile(path)
        saved = deserialize(path)
        if saved.signature == signature
            println("[fuselage] reusing verified GBMS super-elements")
            gbms = saved.gbms
            targets = fill(nfixed,length(gbms.internal_groups))
            targets[1] = junction_modes[1]
            targets[model.params.periodic_structures.P1.cells+2] = junction_modes[2]
            additions = max.(length.(gbms.internal_groups)-targets,0)
            return merge(gbms,(;rigid_enrichment_sizes=additions)),signature
        end
        if saved.signature.physical == signature.physical && saved.signature.nfixed == nfixed &&
            saved.signature.junction_modes == junction_modes
            internal_reference = internal_basis_reference(saved.gbms)
        end
        saved = nothing
        GC.gc()
    end
    gbms = build_super_elements(model;nfixed,n_bar,fmax,junction_modes,mac_threshold,internal_reference,
        enrichment_output=enrich_boundary ? output : nothing,snapshot_tolerance)
    validate_projection(model,gbms)
    serialize(path,(;signature,gbms))
    return gbms,signature
end

# =============================================================================
# 5. FE / GBMS HARMONIC FIELD AT THE ARTICLE'S 123 HZ
# =============================================================================

function compare_harmonic_field(model,gbms,frequency,output)
    full = fe_frequency_sweep(model,[frequency];label="FE harmonic field",retain_displacement=true).displacement
    reduced = gbms_chain_sweep(gbms,[frequency];eta=model.eta,retain_displacement=true).displacement
    recovered = gbms.T*reduced
    translations(u) = transpose(reshape(u,6,:))[:,1:3]
    field_error = norm(translations(recovered-full))/norm(translations(full))
    stress = shell_stresses(FuselageFieldsGBMS,model.nodes,model.elements,full,model.materials)
    reduced_stress = shell_stresses(FuselageFieldsGBMS,model.nodes,model.elements,recovered,model.materials)
    faces,owners = surface_triangles(model.elements,:quad)
    motions = (real.(translations(full)),real.(translations(recovered)))
    extent = maximum(maximum(model.nodes;dims=1)-minimum(model.nodes;dims=1))
    peak = maximum(maximum(sqrt.(sum(abs2,u;dims=2))) for u in motions)
    display_scale = 0.06extent/max(peak,eps())
    uy = (real.(full[2:6:end])*1e6,real.(recovered[2:6:end])*1e6)
    limit = max(maximum(abs,uy[1]),maximum(abs,uy[2]),eps())
    for (name,values,range,label,cells) in (
        ("full_vs_gbms_displacement",uy,(-limit,limit),"Real displacement y [um]",false),
        ("full_vs_gbms_stress",(stress.equivalent[owners]/1e6,reduced_stress.equivalent[owners]/1e6),
            (0.0,max(maximum(stress.equivalent),maximum(reduced_stress.equivalent))/1e6),
            "Peak von Mises [MPa]",true))
        fig = Figure(size=(1200,850),fontsize=15)
        mesh = nothing
        for j in 1:2
            ax = Axis3(fig[j,1];aspect=:data,
                title=@sprintf("%s | %.3f Hz | scale %.3g",j==1 ? "FE full" : "GBMS super-elements",frequency,display_scale))
            StructuralFields.draw_surface!(ax,model.nodes,faces,zeros(size(model.nodes,1));color=(:gray,0.15))
            mesh = StructuralFields.draw_surface!(ax,model.nodes+display_scale*motions[j],faces,values[j];
                cell_values=cells,colorrange=range)
        end
        Colorbar(fig[1:2,2],mesh;label)
        save(joinpath(output,name*@sprintf("_%gHz.png",frequency)),fig)
    end
    tag = @sprintf("full_FE_%gHz",frequency)
    StructuralFields.field_vtu(joinpath(output,tag),model.nodes,model.elements,:quad,
        translations(full);cell_data=stress.equivalent,frequency_hz=frequency)
    StructuralFields.phase_animation(joinpath(output,"animation",tag),
        model.nodes,model.elements,:quad,translations(full);frequency_hz=frequency,
        stress_tensor=stress.tensor,steps=48)
    serialize(joinpath(output,"harmonic_comparison.jls"),(;frequency,full,recovered,field_error))
    @printf("[fuselage fields] %.3f Hz | complete complex field relL2 %.3e\n",frequency,field_error)
    return reduced,field_error
end

# =============================================================================
# 6. COMPLETE FRF BENCHMARK AND FIELD EXPORT
# =============================================================================

function fe_frequency_sweep(model,frequencies;label="FE full",checkpoint=nothing,
                            retain_displacement=false,snapshot_callback=nothing)
    all(>(0),frequencies) || error("FE frequencies must be positive.")
    pattern = sparse(model.K .!= 0)+sparse(model.M .!= 0)
    rows,cols,_ = findnz(pattern)
    scale = 1 ./ sqrt.(Vector(diag(model.K)+(2pi*maximum(frequencies))^2*diag(model.M)))
    kv = [model.K[r,c]*scale[r]*scale[c] for (r,c) in zip(rows,cols)]
    mv = [model.M[r,c]*scale[r]*scale[c] for (r,c) in zip(rows,cols)]
    D = SparseMatrixCSC{ComplexF64,Int32}(sparse(rows,cols,ComplexF64.(kv),size(model.K)...))
    control = SparseArrays.UMFPACK.get_umfpack_control(ComplexF64,Int32)
    library = SparseArrays.LibSuiteSparse
    control[library.UMFPACK_STRATEGY+1] = library.UMFPACK_STRATEGY_SYMMETRIC
    control[SparseArrays.UMFPACK.JL_UMFPACK_IRSTEP] = 2
    rhs = scale .* model.force
    factor = nothing
    response,steps = zeros(ComplexF64,length(frequencies)),zeros(length(frequencies))
    u = ComplexF64[]
    for (i,f) in enumerate(frequencies)
        steps[i] = @elapsed begin
            @. D.nzval = (1+im*model.eta)*kv-(2pi*f)^2*mv
            if factor === nothing
                factor = lu(D;control)
            else
                finalize(factor.numeric)
                lu!(factor,D;reuse_symbolic=true)
            end
            u = scale .* (factor\rhs)
            response[i] = dot(model.observation,u)
        end
        snapshot_callback === nothing || snapshot_callback(i,f,u)
        if i==1 || i%20==0 || i==length(frequencies)
            residual = norm((1+im*model.eta)*(model.K*u)-(2pi*f)^2*(model.M*u)-model.force)/norm(model.force)
            residual < 1e-7 || error("Full FE physical residual at $f Hz is $residual.")
            @printf("[%s] %d/%d | %.3f Hz | %.2f s | residual %.3e\n",
                    label,i,length(frequencies),f,sum(steps),residual)
            flush(stdout)
        end
        checkpoint === nothing || serialize(checkpoint,(;frequencies=collect(frequencies),
            completed=i,response=response[1:i],times=steps[1:i],label))
    end
    factor === nothing || StructuralFields.release_factor!(factor)
    result = (;frequencies=collect(frequencies),response,steps,elapsed=sum(steps),dof=size(model.K,1))
    return retain_displacement ? merge(result,(;displacement=u)) : result
end

function snapshot_interface_enrichment(model,base,reference_nodes,output;
        nfixed,junction_modes,fmax,tolerance,internal_reference=nothing)
    t0 = time()
    physical = model_fingerprint(model)
    signature = (;version=2,physical,nfixed,junction_modes,fmax)
    cache = joinpath(output,"boundary_snapshots.jls")
    saved = isfile(cache) ? deserialize(cache) : nothing
    cached_cost = 0.0
    if saved !== nothing && saved.signature == signature
        snapshots = saved.snapshots
        cached_cost = saved.preparation_time
        println("[GBMS interfaces] reusing full-band CB boundary snapshots")
    else
        control_path = joinpath(output,"cb_boundary_control.jls")
        control = isfile(control_path) ? deserialize(control_path) : nothing
        if control !== nothing && control.physical == physical &&
            control.gbms.nfixed == nfixed && control.gbms.junction_modes == junction_modes
            cb = control.gbms
            cached_cost = cb.setup_time
        else
            cb = build_super_elements(model;nfixed,junction_modes,reduce_boundary=false,internal_reference)
            serialize(control_path,(;gbms=cb,physical))
        end
        control = nothing
        ntrace = size(base,1)
        key(x) = (round(x[2];digits=7),round(x[3];digits=7))
        lookup = Dict(key(x)=>i for (i,x) in enumerate(eachrow(reference_nodes)))
        planes = vcat([4.0],collect(4.4:0.4:16.0),[17.6],collect(18.0:0.4:21.6))
        rows,cols,values = Int[],Int[],Float64[]
        for (p,x) in enumerate(planes)
            nodes = findall(n->abs(model.nodes[n,1]-x)<1e-7,axes(model.nodes,1))
            dofs = nodal_dofs(nodes,6)
            # Snapshot only the retained-interface contribution. The head face
            # also contains frame DOFs internal to the adjacent regular cell.
            local_map = cb.T[dofs,1:cb.boundary_dof]
            ri,ci,vi = findnz(local_map)
            mapped = [6(lookup[key(model.nodes[n,:])]-1)+d+ntrace*(p-1) for n in nodes for d in 1:6]
            append!(rows,mapped[ri]);append!(cols,ci);append!(values,vi)
        end
        mapping = sparse(rows,cols,values,ntrace*length(planes),cb.boundary_dof)
        rows = cols = Int[]
        values = Float64[]
        frequencies = collect(20.0:2.0:fmax)
        append!(frequencies,[min(123.0,fmax),fmax])
        sort!(unique!(frequencies))
        filter!(f->20<=f<=fmax,frequencies)
        blocks = Matrix{Float64}[]
        function capture(i,f,q)
            trace = reshape(mapping*view(q,1:cb.boundary_dof),ntrace,:)
            X = hcat(real.(trace),imag.(trace))
            norms = vec(sqrt.(sum(abs2,X;dims=1)))
            keep = findall(>(eps()),norms)
            push!(blocks,X[:,keep] ./ transpose(norms[keep]))
        end
        context = prepare_chain_solver(cb)
        gbms_chain_sweep(cb,frequencies[1:1];eta=model.eta,context)
        GC.gc()
        gbms_chain_sweep(cb,frequencies;eta=model.eta,context,snapshot_callback=capture)
        snapshots = hcat(blocks...)
        serialize(cache,(;signature,snapshots,frequencies,preparation_time=time()-t0+cached_cost))
        cb = control = context = mapping = blocks = nothing
        GC.gc()
    end
    residual = snapshots-base*(base'*snapshots)
    decomposition = svd(residual)
    keep = decomposition.S .> tolerance*maximum(decomposition.S)
    basis = orthogonal_columns(hcat(base,decomposition.U[:,keep]))
    @printf("[GBMS interfaces] LCC %d + snapshot directions %d -> %d/%d\n",
            size(base,2),count(keep),size(basis,2),size(basis,1))
    flush(stdout)
    return (;basis,additional_setup=cached_cost)
end

function gbms_sparse_sweep(gbms,frequencies;eta,checkpoint=nothing,retain_displacement=false)
    model = (;K=gbms.K,M=gbms.M,force=gbms.force,observation=gbms.observation,eta)
    result = fe_frequency_sweep(model,frequencies;label="GBMS assembled sparse",checkpoint,retain_displacement)
    return merge(result,(;solver=:assembled_sparse))
end

function complete_fe_reference(model,physical,frequencies,output;reuse_cache=true)
    path = joinpath(output,"fe_reference.jls")
    saved = reuse_cache && isfile(path) ? deserialize(path) : nothing
    full,assembly_time = if saved !== nothing && saved.physical==physical &&
                           saved.full.frequencies==frequencies
        println("[fuselage] reusing the complete FE reference on the same physical model")
        saved.full,saved.assembly_time
    else
        fe_frequency_sweep(model,frequencies[1:1];label="FE warmup")
        GC.gc()
        result = fe_frequency_sweep(model,frequencies;checkpoint=joinpath(output,"fe_checkpoint.jls"))
        serialize(path,(;physical,full=result,assembly_time=model.assembly_time))
        result,model.assembly_time
    end
    fig = Figure(size=(1200,500))
    ax = Axis(fig[1,1];xlabel="Frequency [Hz]",ylabel="Mobility [dB re 1 m/s/N]",title="Fuselage | FE full")
    lines!(ax,frequencies,20log10.(max.(2pi .* frequencies .* abs.(full.response),eps()));color=:black)
    save(joinpath(output,"full_FE_frf.png"),fig)
    return full,assembly_time
end

function run_frf_comparison(model,gbms,signature,frequencies,output;reuse_cache=true)
    path = joinpath(output,"complete_frf.jls")
    if reuse_cache && isfile(path)
        saved = deserialize(path)
        if saved.signature == signature && saved.full.frequencies == frequencies
            println("[fuselage] reusing measured complete FE / GBMS FRFs")
            comparison = save_frf_results(output,saved.full,saved.reduced;
                assembly_time=saved.assembly_time,reduction_time=saved.reduction_time)
            return saved.full,saved.reduced,comparison
        end
    end
    full,assembly_time = complete_fe_reference(model,signature.physical,frequencies,output;reuse_cache)
    context = prepare_chain_solver(gbms)
    gbms_chain_sweep(gbms,frequencies[1:1];eta=model.eta,context)
    GC.gc()
    checkpoint = joinpath(output,"gbms_checkpoint.jls")
    reduced = gbms_chain_sweep(gbms,frequencies;eta=model.eta,context,checkpoint)
    reduction_time = gbms.setup_time+context.elapsed
    serialize(path,(;signature,full,reduced,assembly_time,reduction_time))
    comparison = save_frf_results(output,full,reduced;assembly_time,reduction_time)
    return full,reduced,comparison
end

function save_frf_results(output,full,reduced;assembly_time,reduction_time)
    comparison = StructuralFields.save_comparison(output,full,reduced;assembly_time,reduction_time)
    plot_frf_comparison(output,full,reduced,comparison.relative)
    return comparison
end

function main(; stress_frequency_hz = 123.0, nfixed = 80, n_bar = 4.0,
              junction_modes = (350,114), reuse_cache = true,
              frequencies = collect(20.0:0.2:200.0), modal_options = (;tolerance=1e-5),
              circumferential_divisions = 32, compare_frf = true,
              output = joinpath(@__DIR__, "figure", "fig12", "fields"))
    BLAS.set_num_threads(4)
    mkpath(output)
    model = cached_physical_model(output;circumferential_divisions,reuse_cache)
    gbms,signature = cached_super_elements(model,output;nfixed,n_bar,
        fmax=maximum(frequencies),junction_modes,reuse_cache)
    validate_projection(model,gbms)
    full,reduced,comparison = compare_frf ?
        run_frf_comparison(model,gbms,signature,frequencies,output;reuse_cache) :
        (nothing,nothing,nothing)
    reduced_u,field_error = compare_harmonic_field(model,gbms,stress_frequency_hz,output)
    modal_cache = joinpath(output,"participating_modes.jls")
    modal_signature = (;gbms=signature,options=modal_options)
    saved_modes = reuse_cache && isfile(modal_cache) ? deserialize(modal_cache) : nothing
    modes,mass = if saved_modes !== nothing && saved_modes.signature == modal_signature
        saved = saved_modes
        saved.modes,saved.mass
    else
        selected,participation = participating_modes(model,gbms;fmax=maximum(frequencies),modal_options)
        serialize(modal_cache,(;signature=modal_signature,modes=selected,mass=participation))
        selected,participation
    end
    reduced_model = merge(model,(;K=gbms.K,M=gbms.M,force=gbms.force,
        observation=gbms.observation,rigid_basis=gbms.rigid_basis,recover=q->gbms.T*q))
    fields = export_analysis(reduced_model;output,label="Fuselage GBMS super-elements (free-free)",
        stress_frequency_hz,modal_result=modes,mass_result=mass,reduced_displacement=reduced_u,
        stress_recovery=u->shell_stresses(FuselageFieldsGBMS,model.nodes,model.elements,u,model.materials))
    physical_vectors = gbms.T*modes.vectors
    physical_residuals = map(eachcol(physical_vectors),modes.values) do u,lambda
        ku,mu = model.K*u,model.M*u
        norm(ku-lambda*mu)/max(norm(ku),abs(lambda)*norm(mu),eps())
    end
    open(joinpath(output,"analysis.txt"),"a") do io
        println(io,"Physical FE DOF: ",size(model.K,1),"; article FE DOF: 32586.")
        println(io,"Physical-to-GBMS DOF reduction [%]: ",100*(1-size(gbms.K,1)/size(model.K,1)))
        println(io,"Complete retained GBMS model solved with ",reduced === nothing ? "no FRF benchmark" : reduced.solver,
                "; all retained internal and interface DOFs are counted.")
        println(io,"Article cell interfaces: 288 DOF each; interior: 384 DOF.")
        println(io,"Retained interface sizes: ",gbms.boundary_sizes)
        println(io,"Additional internal directions preserving physical rigid motions: ",gbms.rigid_enrichment_sizes)
        println(io,"Modes searched below 200 Hz: ",modes.searched_modes,
                "; modal search reaches ",modes.search_upper_hz," Hz.")
        println(io,"Complex translational displacement field error at ",stress_frequency_hz," Hz: ",field_error)
        println(io,"Existing parabolic head, doors and stiffeners retained; this is not the original ANSYS mesh.")
        println(io,"GBMS uses CB internal modes and LCC interfaces enriched with CB response snapshots.")
        println(io,"Boundary snapshots cover the same force over 20-200 Hz without using FE training data.")
        println(io,"Snapshot generation is included in preparation time; this is not a WFE propagation solve.")
        println(io,"Full physical FE modal residuals (not projected residuals): ",physical_residuals)
    end
    return (;model,gbms,fields,full,reduced,comparison)
end

end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && FuselageFieldsGBMS.main()
