#  ABSTRACT TYPE DEFINITIONS

abstract type AbstractBoundaryCondition end
abstract type StandardBC <: AbstractBoundaryCondition end
abstract type HomogenizationBC{BC_TYPE, M} <: AbstractBoundaryCondition end

# Standard Boundary Conditions
struct DirichletBC{T<:Real, VI<:AbstractVector{Int}, VV<:AbstractVector{T}, VB<:AbstractVector{Bool}} <: StandardBC
    nodes::VI
    dof_mask::VB
    values::VV
    dofs_per_node::Int
end

struct PeriodicBC{VI<:AbstractVector{Int}} <: StandardBC
    master_nodes::VI
    slave_nodes::VI
    dofs_per_node::Int
end

# Homogenization Boundary Conditions
struct DirichletHomogenizationBC{M<:AbstractMatrix{<:Real}, VI<:AbstractVector{Int}, VB<:AbstractVector{Bool}, MC<:AbstractMatrix{<:Real}} <: HomogenizationBC{:dirichlet, M}
    macro_matrix::M
    boundary_nodes::VI
    coords::MC
    dofs_per_node::Int
    dof_mask::VB
end

struct PeriodicHomogenizationBC{M<:AbstractMatrix{<:Real}, VI<:AbstractVector{Int}, MC<:AbstractMatrix{<:Real}, VB<:AbstractVector{Bool}} <: HomogenizationBC{:periodic, M}
    macro_matrix::M
    node_pairs::Tuple{VI, VI}
    coords::MC
    dofs_per_node::Int
    dof_mask::VB
end

# ─────────────────────────────────────────────────────────────
# Stokes BC types
# ─────────────────────────────────────────────────────────────

"""
    StokesDirichletBC

Dirichlet BC for Stokes using precomputed global DOF indices.
"""
struct StokesDirichletBC <: AbstractBoundaryCondition
    dofs::Vector{Int}
    vals::Vector{Float64}
end

"""
    StokesPeriodicHomogenizationBC

Periodic BC for Stokes homogenization (velocity + pressure periodicity
via Lagrange multiplier augmentation).
"""
struct StokesPeriodicHomogenizationBC <: AbstractBoundaryCondition
    velocity_pairs::Vector{Tuple{Int,Int}}
    pressure_pairs::Vector{Tuple{Int,Int}}
    sm::StokesMap
end

#  UTILITY FUNCTIONS

function get_global_dofs(nodes::AbstractVector{Int}, dofs_per_node::Int)
    num_nodes = length(nodes)
    global_dofs = Vector{Int}(undef, num_nodes * dofs_per_node)
    @inbounds for (i, node) in enumerate(nodes)
        offset = (i - 1) * dofs_per_node
        base_dof = (node - 1) * dofs_per_node
        for j in 1:dofs_per_node
            global_dofs[offset + j] = base_dof + j
        end
    end
    return global_dofs
end

get_dimension(coords::Matrix) = size(coords, 2)

#  BOUNDARY CONDITION APPLICATION 

function apply_bc_modifier!(K_in::SparseMatrixCSC, F_in::Vector{<:Number}, U_in::Vector{<:Number}, bc::DirichletBC)
    K_out, F_out = apply_dirichlet_problem!(K_in, F_in, bc)
    return K_out, F_out, U_in
end

function apply_bc_modifier!(K_in::SparseMatrixCSC, F_in::Vector{Float64}, U_in::Vector{Float64}, bc::PeriodicBC)
    K_aug, F_aug, U_aug = apply_periodic_problem!(K_in, F_in, U_in, bc)
    return K_aug, F_aug, U_aug
end

function apply_bc_modifier!(K_in::SparseMatrixCSC, F_in::Vector{Float64}, U_in::Vector{Float64}, bc::DirichletHomogenizationBC)
    F_out, U_out, free_dofs = apply_dirichlet_homogenization!(bc, K_in, F_in, U_in)
    return F_out, U_out, free_dofs
end

function apply_bc_modifier!(K_in::SparseMatrixCSC, F_in::Vector{Float64}, U_in::Vector{Float64}, bc::PeriodicHomogenizationBC)
    K_aug, F_aug, U_aug = apply_periodic_homogenization!(bc, K_in, F_in, U_in)
    return K_aug, F_aug, U_aug
end

# Stokes BC dispatches are defined in Assembler/stokes.jl (included after this file)
# since they depend on gidx() and _apply_dirichlet_sym!() defined there.

# Periodic constraint application
function apply_periodic_problem!(K::SparseMatrixCSC, f::Vector{Float64}, u::Vector{Float64}, bc::PeriodicBC)
    master, slave = bc.master_nodes, bc.slave_nodes
    n_pairs = length(master)
    m = n_pairs * bc.dofs_per_node
    n_dofs = size(K, 2)
    
    # Preallocate COO arrays
    I_C = Vector{Int}(undef, 2*m)
    J_C = Vector{Int}(undef, 2*m)
    V_C = Vector{Float64}(undef, 2*m)
    
    idx = 1
    @inbounds for i in 1:n_pairs
        m_node = master[i]
        s_node = slave[i]
        base_m = (m_node - 1) * bc.dofs_per_node
        base_s = (s_node - 1) * bc.dofs_per_node
        
        for j in 1:bc.dofs_per_node
            # Constraint: u_m - u_s = 0
            row = (i-1)*bc.dofs_per_node + j
            I_C[idx] = row; J_C[idx] = base_m + j; V_C[idx] = 1.0; idx += 1
            I_C[idx] = row; J_C[idx] = base_s + j; V_C[idx] = -1.0; idx += 1
        end
    end
    
    C = sparse(view(I_C,1:idx-1), view(J_C,1:idx-1), view(V_C,1:idx-1), m, n_dofs)
    K_aug = [K C'; C spzeros(m, m)]
    return K_aug, [f; zeros(m)], [u; zeros(m)]
end

function apply_dirichlet_problem!(K::SparseMatrixCSC, f::Vector{<:Number}, bc::DirichletBC; map=nothing)
    # Stokes DOF-map path: delegate to helper defined in stokes.jl
    if map !== nothing
        return _stokes_dirichlet_problem!(K, f, bc, map)
    end

    # Generic path (non-Stokes)
    global_dofs = get_global_dofs(bc.nodes, bc.dofs_per_node)
    values = repeat(bc.values, length(bc.nodes))

    if !isempty(bc.dof_mask)
        full_mask = repeat(bc.dof_mask, length(bc.nodes))
        global_dofs = global_dofs[full_mask]
        values = values[full_mask]
    end

    for gdof in global_dofs
        for j in axes(K, 2)
            K[gdof, j] = 0.0
        end
        K[gdof, gdof] = 1.0
        f[gdof] = values[findfirst(==(gdof), global_dofs)]
    end

    return K, f
end

function apply_dirichlet_homogenization!(bc::DirichletHomogenizationBC, K::SparseMatrixCSC, F_glob::Vector{Float64}, U_result::Vector{Float64})
    nodes = bc.boundary_nodes
    n_nodes = length(nodes)
    dofs_per_node = bc.dofs_per_node
    dim = get_dimension(bc.coords)
    
    # Precompute constrained DOFs
    constrained_dofs = get_global_dofs(nodes, dofs_per_node)
    if !isempty(bc.dof_mask)
        mask = repeat(bc.dof_mask, n_nodes)
        constrained_dofs = constrained_dofs[mask]
    end
    
    # In-place updates
    F_out = copy(F_glob)
    U_out = copy(U_result)
    
    @inbounds for cdof in constrained_dofs
        node = div(cdof - 1, dofs_per_node) + 1
        local_dof = (cdof - 1) % dofs_per_node + 1
        val = dot(@view(bc.macro_matrix[local_dof, 1:dim]), @view(bc.coords[node, 1:dim]))
        
        U_out[cdof] = val
        for i in eachindex(F_out)
            F_out[i] -= K[i, cdof] * val
        end
    end
    
    # Return free DOFs as range for efficiency
    free_dofs = setdiff(1:length(F_glob), constrained_dofs)
    return F_out, U_out, free_dofs
end

function apply_periodic_homogenization!(bc::PeriodicHomogenizationBC,
                                      K::SparseMatrixCSC{Float64,Int},
                                      F_glob::Vector{Float64},
                                      U_result::Vector{Float64})
    master_nodes, slave_nodes = bc.node_pairs
    dofs_per_node = bc.dofs_per_node
    Gmacro = bc.macro_matrix
    n_dofs = length(U_result)
    coords = bc.coords
    dim = size(coords, 2)
    Ne = size(coords, 1)

    # Identify corner nodes (nodes at min/max in all spatial dimensions)
    min_coords = minimum(coords, dims=1)
    max_coords = maximum(coords, dims=1)
    is_corner = [all(coords[i,d] ≈ min_coords[d] || coords[i,d] ≈ max_coords[d] for d in 1:dim) for i in 1:Ne]
    corners = findall(is_corner)

    # Split node pairs into regular and corner pairs
    regular_pairs = Tuple{Int,Int}[]
    corner_pairs  = Tuple{Int,Int}[]
    for (m, s) in zip(master_nodes, slave_nodes)
        if m ∈ corners || s ∈ corners
            push!(corner_pairs, (m, s))
        else
            push!(regular_pairs, (m, s))
        end
    end

    dof_mask = bc.dof_mask === nothing ? trues(dofs_per_node) : bc.dof_mask
    active_dofs = sum(dof_mask)

    # Process regular pairs with deduplication (thesis approach)
    num_regular = length(regular_pairs) * active_dofs
    C_reg = spzeros(num_regular, n_dofs)
    R_reg = zeros(num_regular)
    row = 1
    constrained_dofs = Set{Int}()

    for (m_node, s_node) in regular_pairs
        Δ = coords[m_node, :] - coords[s_node, :]
        for d in 1:dofs_per_node
            if !dof_mask[d]; continue; end
            m_gdof = (m_node-1)*dofs_per_node + d
            s_gdof = (s_node-1)*dofs_per_node + d

            if m_gdof ∉ constrained_dofs && s_gdof ∉ constrained_dofs
                C_reg[row, s_gdof] = -1.0
                C_reg[row, m_gdof] = 1.0
                R_reg[row] = dot(Gmacro[d, 1:dim], Δ)
                push!(constrained_dofs, m_gdof, s_gdof)
                row += 1
            end
        end
    end
    C_reg = C_reg[1:row-1, :]
    R_reg = R_reg[1:row-1]

    # Corner constraints (thesis approach: minimal set of pairs)
    corner_constraints = if dim == 2
        # Map corners by coordinates
        function find_corner(cx, cy)
            best = -1; best_d = Inf
            for c in corners
                d = norm(coords[c,:] .- [cx, cy])
                if d < best_d; best_d = d; best = c; end
            end
            return best
        end
        BL = find_corner(min_coords[1], min_coords[2])
        BR = find_corner(max_coords[1], min_coords[2])
        TL = find_corner(min_coords[1], max_coords[2])
        TR = find_corner(max_coords[1], max_coords[2])
        # 3 independent corner pairs (from thesis)
        [(BL, TR), (TL, BR), (BL, BR)]
    elseif dim == 3
        Tuple{Int,Int}[]
    else
        Tuple{Int,Int}[]
    end

    num_corner = length(corner_constraints) * active_dofs
    C_corner = spzeros(num_corner, n_dofs)
    R_corner = zeros(num_corner)
    c_row = 1
    for (m_node, s_node) in corner_constraints
        m_node ∈ corners && s_node ∈ corners || continue
        Δ = coords[m_node, :] - coords[s_node, :]
        for d in 1:dofs_per_node
            if !dof_mask[d]; continue; end
            m_gdof = (m_node-1)*dofs_per_node + d
            s_gdof = (s_node-1)*dofs_per_node + d
            C_corner[c_row, s_gdof] = -1.0
            C_corner[c_row, m_gdof] = 1.0
            R_corner[c_row] = dot(Gmacro[d, 1:dim], Δ)
            c_row += 1
        end
    end
    C_corner = C_corner[1:c_row-1, :]
    R_corner = R_corner[1:c_row-1]

    # Combine constraints
    C = [C_reg; C_corner]
    R = [R_reg; R_corner]

    # Penalty augmentation
    α = maximum(abs.(K))
    K_aug = [K α*C'; α*C spzeros(size(C,1), size(C,1))]
    F_aug = [F_glob; α*R]

    return K_aug, F_aug, U_result
end

#  MAIN SOLVER FUNCTION 

function solve!(
    K::SparseMatrixCSC{T,Int},
    f::Vector{T},
    u::Vector{T},
    bcs::AbstractVector{<:AbstractBoundaryCondition}) where {T<:Number}
    
    # Process boundary conditions
    K_current = copy(K)
    F_current = copy(f)
    U_current = copy(u)
    free_dofs = Colon()  # Default to all DOFs
    condensed = false
    
    @inbounds for bc in bcs
        if bc isa DirichletHomogenizationBC
            F_current, U_current, free_dofs = apply_dirichlet_homogenization!(bc, K_current, F_current, U_current)
            condensed = true
        else
            K_new, F_new, U_new = apply_bc_modifier!(K_current, F_current, U_current, bc)
            if size(K_new) != size(K_current)
                # System was augmented
                K_current, F_current, U_current = K_new, F_new, U_new
                condensed = false
            else
                K_current, F_current, U_current = K_new, F_new, U_new
            end
        end
    end

    # Solve system
    if condensed
        # Solve condensed system
        K_ff = K_current[free_dofs, free_dofs]
        F_f = F_current[free_dofs]
        U_current[free_dofs] = K_ff \ F_f
        return U_current
    else
        U_current = K_current \ F_current
        return U_current[1:length(u)]
    end
end

# ─────────────────────────────────────────────────────────────
# Stokes BC helpers
# ─────────────────────────────────────────────────────────────

"""
    _apply_dirichlet_sym!(K, F, dofs, vals)

Symmetric Dirichlet elimination (row + column zeroing).
"""
function _apply_dirichlet_sym!(
        K::SparseMatrixCSC,
        F::Vector{Float64},
        dofs::Vector{Int},
        vals::Vector{Float64})

    rows_k = rowvals(K)
    vals_k = nonzeros(K)

    for (gdof, val) in zip(dofs, vals)
        # Subtract column gdof contribution from RHS
        if val != 0.0
            for k in nzrange(K, gdof)
                row = rows_k[k]
                row != gdof && (F[row] -= vals_k[k] * val)
            end
        end
        # Zero column gdof
        for k in nzrange(K, gdof)
            vals_k[k] = 0.0
        end
        # Zero row gdof
        for col in 1:size(K, 2)
            for k in nzrange(K, col)
                if rows_k[k] == gdof
                    vals_k[k] = 0.0
                end
            end
        end
        # Set diagonal = 1, RHS = value
        K[gdof, gdof] = 1.0
        F[gdof] = val
    end
    return nothing
end

"""
    _stokes_dirichlet_problem!(K, F, bc, sm)

Apply Dirichlet BCs using the Stokes DOF map with symmetric elimination.
"""
function _stokes_dirichlet_problem!(
        K::SparseMatrixCSC,
        F::Vector{Float64},
        bc::DirichletBC,
        sm::StokesMap)

    constrained_dofs = Int[]
    constrained_vals = Float64[]

    for nd in bc.nodes
        for (comp, (mask, val)) in enumerate(zip(bc.dof_mask, bc.values))
            mask || continue
            gdof = gidx(sm, nd, comp)
            gdof > 0 || continue
            push!(constrained_dofs, gdof)
            push!(constrained_vals, val)
        end
    end

    _apply_dirichlet_sym!(K, F, constrained_dofs, constrained_vals)
    return K, F
end

# apply_bc_modifier! dispatches for Stokes BC types

function apply_bc_modifier!(
        K_in::SparseMatrixCSC, F_in::Vector{Float64},
        U_in::Vector{Float64}, bc::StokesDirichletBC)
    K_out = copy(K_in)
    F_out = copy(F_in)
    _apply_dirichlet_sym!(K_out, F_out, bc.dofs, bc.vals)
    return K_out, F_out, U_in
end

function apply_bc_modifier!(
        K_in::SparseMatrixCSC, F_in::Vector{Float64},
        U_in::Vector{Float64}, bc::StokesPeriodicHomogenizationBC)
    sm    = bc.sm
    n_dof = size(K_in, 1)

    Ic = Int[]; Jc = Int[]; Vc = Float64[]
    row = 1
    constrained_dofs = Set{Int}()

    # Velocity periodicity: v_slave − v_master = 0
    for (nm, ns) in bc.velocity_pairs
        for d in 1:sm.dim
            dof_m = gidx(sm, nm, d)
            dof_s = gidx(sm, ns, d)
            if dof_m ∉ constrained_dofs && dof_s ∉ constrained_dofs
                push!(Ic, row); push!(Jc, dof_s); push!(Vc,  1.0)
                push!(Ic, row); push!(Jc, dof_m); push!(Vc, -1.0)
                push!(constrained_dofs, dof_m, dof_s)
                row += 1
            end
        end
    end

    # Pressure periodicity: p_slave − p_master = 0
    for (nm, ns) in bc.pressure_pairs
        dof_m = gidx(sm, nm, sm.dim + 1)
        dof_s = gidx(sm, ns, sm.dim + 1)
        if dof_m ∉ constrained_dofs && dof_s ∉ constrained_dofs
            push!(Ic, row); push!(Jc, dof_s); push!(Vc,  1.0)
            push!(Ic, row); push!(Jc, dof_m); push!(Vc, -1.0)
            push!(constrained_dofs, dof_m, dof_s)
            row += 1
        end
    end

    n_lag = row - 1
    C = sparse(Ic, Jc, Vc, n_lag, n_dof)

    # Penalty augmentation
    α = maximum(abs, K_in)
    K_aug = [K_in α*C'; α*C spzeros(n_lag, n_lag)]
    F_aug = [F_in; zeros(n_lag)]
    U_aug = [U_in; zeros(n_lag)]

    return K_aug, F_aug, U_aug
end