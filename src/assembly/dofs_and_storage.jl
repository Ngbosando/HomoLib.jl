# assembly/dofs_and_storage.jl — Alias de types, utilitaires DDL, stockage des matrices élémentaires
# (extrait de assembler/assemble.jl, sans modification)

const FESD{NN,NGP,D,T} = FiniteElementShapeData{NN,NGP,D,T}
const BElem{T} = BAtElem{<:DifferentialOperatorStorage{T}}
const BJacs    = AbstractMatrix{<:Tuple}

# DOF utilities 

dofs_u_per_node(mat::ElasticMaterial)       = mat.dim
dofs_u_per_node(::ThermalMaterial)           = 0
dofs_u_per_node(mat::PiezoelectricMaterial)  = mat.dim
dofs_u_per_node(mat::PoroelasticMaterial)    = mat.dim
dofs_u_per_node(mat::StokesMaterial)         = mat.dim   # P2 velocity
dofs_u_per_node(::BeamMaterial3D)            = 6

dofs_s_per_node(::ElasticMaterial)           = 0
dofs_s_per_node(::ThermalMaterial)           = 1
dofs_s_per_node(::PiezoelectricMaterial)     = 1
dofs_s_per_node(::PoroelasticMaterial)       = 0
dofs_s_per_node(::StokesMaterial)            = 1          # P1 pressure
dofs_s_per_node(::BeamMaterial3D)            = 0

get_dofs_per_node(mat::AbstractMaterial) = dofs_u_per_node(mat) + dofs_s_per_node(mat)

function build_global_dofs(connectivity::Matrix{Int}, dofs_per_node::Int)
    Ne, NN = size(connectivity)
    gdofs = Matrix{Int}(undef, Ne, NN * dofs_per_node)
    dof_offsets = 1:dofs_per_node
    
    @inbounds for e in 1:Ne, a in 1:NN
        base = (connectivity[e, a] - 1) * dofs_per_node
        cols = (a-1)*dofs_per_node+1 : a*dofs_per_node
        gdofs[e, cols] .= base .+ dof_offsets
    end
    return gdofs
end

# DOFs field-wise (for bloc piezo)
function local_mech_dofs_fieldwise!(out::Vector{Int}, conn_row::AbstractVector{Int}, D::Int)
    NN = length(conn_row)
    @inbounds for a in 1:NN
        node = conn_row[a]
        base = (node-1)*D
        @simd for d in 1:D
            out[(a-1)*D + d] = base + d
        end
    end
    nothing
end

function local_scalar_dofs_fieldwise!(out::Vector{Int}, conn_row::AbstractVector{Int}, Nu::Int)
    NN = length(conn_row)
    @inbounds for a in 1:NN
        node = conn_row[a]
        out[a] = Nu + node
    end
    nothing
end

# DOFs / field
function local_mech_dofs!(out::Vector{Int}, conn_row, dofs_per_node::Int, D::Int)
    NN = length(conn_row)
    @inbounds for a in 1:NN
        base = (conn_row[a] - 1) * dofs_per_node
        idx_start = (a - 1) * D
        @simd for α in 1:D
            out[idx_start + α] = base + α
        end
    end
    nothing
end

function local_scal_dofs!(out::Vector{Int}, conn_row, dofs_per_node::Int, offset_u::Int, Ns::Int)
    NN = length(conn_row)
    @inbounds for a in 1:NN
        base = (conn_row[a] - 1) * dofs_per_node
        @simd for s in 1:Ns
            out[(a-1)*Ns + s] = base + offset_u + s
        end
    end
    nothing
end

function local_pressure_dofs!(dofs_buf::Vector{Int}, conn_e::AbstractVector{Int}, 
                             dofs_per_node::Int, dim::Int)
    # Extract pressure DOFs 
    for (i, node) in enumerate(conn_e)
        dofs_buf[i] = (node - 1) * dofs_per_node + dim + 1
    end
end

rows_voigt(D::Int, symmetry::Symbol) = (D==1 ? 1 : (D==2 ? 3 : 6)) + (symmetry === :out_of_plane)
vec_rows(D::Int, symmetry::Symbol)   = D + (symmetry === :out_of_plane ? 1 : 0)

nnz_K_per_elem(mat::ElasticMaterial, NN::Int)       = (mat.dim * NN)^2
nnz_K_per_elem(::ThermalMaterial, NN::Int)           = NN^2
nnz_K_per_elem(mat::PiezoelectricMaterial, NN::Int)  = (mat.dim * NN + NN)^2
nnz_K_per_elem(mat::PoroelasticMaterial, NN::Int)    = (mat.dim * NN)^2
nnz_K_per_elem(::BeamMaterial3D, NN::Int)            = (6 * NN)^2
function nnz_K_per_elem(mat::StokesMaterial, NN::Int)
    n_p = pressure_element_nnodes_from_dim(NN, mat.dim)
    n_v = mat.dim * NN
    return n_v^2 + 2 * n_v * n_p  # Kvv + Kvp + Kpv (no Kpp for Stokes)
end

nnz_M_per_elem(mat::ElasticMaterial, NN::Int, flag::Bool)       = flag ? (mat.dim * NN)^2 : 0
nnz_M_per_elem(::ThermalMaterial, NN::Int, flag::Bool)           = flag ? NN^2 : 0
nnz_M_per_elem(mat::PiezoelectricMaterial, NN::Int, flag::Bool)  = flag ? (mat.dim * NN)^2 : 0
nnz_M_per_elem(mat::PoroelasticMaterial, NN::Int, flag::Bool)    = flag ? (mat.dim * NN)^2 : 0
nnz_M_per_elem(::BeamMaterial3D, NN::Int, flag::Bool)            = flag ? (6 * NN)^2 : 0

#  K/M structures 

mutable struct ElasticElementMatrices{T<:AbstractFloat}
    Kuu::Matrix{T}
    Muu::Union{Nothing,Matrix{T}}
    CB::Matrix{T}
end

mutable struct ThermalElementMatrices{T<:AbstractFloat}
    Kss::Matrix{T}
    Css::Union{Nothing,Matrix{T}}
    κG::Matrix{T}
end

mutable struct PiezoElementMatrices{T<:AbstractFloat}
    Kuu::Matrix{T}
    Kus::Matrix{T}
    Kss::Matrix{T}
    Muu::Union{Nothing,Matrix{T}}
    CB::Matrix{T}
    eTG::Matrix{T}
    εG::Matrix{T}
end

mutable struct PoroelasticElementMatrices{T<:AbstractFloat}
    Kuu::Matrix{T}
    Muu::Union{Nothing,Matrix{T}}
    CB::Matrix{T}
end

function allocate_element_matrices(mat::ElasticMaterial, NN::Int, T::DataType=Float64)::ElasticElementMatrices{T}
    D, nstr = mat.dim, rows_voigt(mat.dim, mat.symmetry)
    ElasticElementMatrices(zeros(T, D*NN, D*NN), nothing, zeros(T, nstr, D*NN))
end

function allocate_element_matrices(mat::ThermalMaterial, NN::Int, T::DataType=Float64)::ThermalElementMatrices{T}
    D = mat.dim
    rG = vec_rows(D, mat.symmetry)
    ThermalElementMatrices(zeros(T, NN, NN), nothing, zeros(T, rG, NN))
end

function allocate_element_matrices(mat::PiezoelectricMaterial, NN::Int, T::DataType=Float64)::PiezoElementMatrices{T}
    D  = mat.dim
    nstr = rows_voigt(D, mat.symmetry)
    rG = vec_rows(D, mat.symmetry)
    PiezoElementMatrices(zeros(T, D*NN, D*NN),
            zeros(T, D*NN, NN),
            zeros(T, NN, NN),
            nothing,
            zeros(T, nstr, D*NN),
            zeros(T, nstr, NN),
            zeros(T, rG,   NN))
end

function allocate_element_matrices(mat::PoroelasticMaterial, NN::Int, T::DataType=Float64)::PoroelasticElementMatrices{T}
    D, nstr = mat.dim, rows_voigt(mat.dim, mat.symmetry)
    PoroelasticElementMatrices(zeros(T, D*NN, D*NN), nothing, zeros(T, nstr, D*NN))
end

mutable struct BeamElementMatrices{T<:AbstractFloat}
    Kbb::Matrix{T}
    Mbb::Union{Nothing,Matrix{T}}
    CB::Matrix{T}
    MH::Matrix{T}
end

function allocate_element_matrices(
        ::BeamMaterial3D,
        NN::Int,
        ::Type{T}=Float64) where {T<:AbstractFloat}

    ndof = 6 * NN

    BeamElementMatrices(
        zeros(T, ndof, ndof),
        nothing,
        zeros(T, 6, ndof),
        zeros(T, 6, ndof),
    )
end

mutable struct StokesElementMatrices{T<:AbstractFloat}
    Kvv::Matrix{T}    # velocity-velocity stiffness (D*NN × D*NN)
    Kvp::Matrix{T}    # velocity-pressure coupling (D*NN × n_p)
    CB::Matrix{T}     # scratch buffer (nstr × D*NN)
end

function allocate_element_matrices(mat::StokesMaterial, NN::Int, T::DataType=Float64; n_p_nodes::Int=0)::StokesElementMatrices{T}
    D = mat.dim
    nstr = rows_voigt(D, mat.symmetry)
    n_p = n_p_nodes > 0 ? n_p_nodes : pressure_element_nnodes_from_dim(NN, D)
    StokesElementMatrices(zeros(T, D*NN, D*NN), zeros(T, D*NN, n_p), zeros(T, nstr, D*NN))
end

# Helper to get n_p without needing shp_data
pressure_element_nnodes_from_dim(NN::Int, D::Int) = length(pressure_nodes_indices(NN, D))

allocate_mass_matrix!(ElementMatrices::ElasticElementMatrices, D::Int, NN::Int) = ElementMatrices.Muu === nothing && (ElementMatrices.Muu = zeros(eltype(ElementMatrices.Kuu), D*NN, D*NN))
allocate_mass_matrix!(ElementMatrices::ThermalElementMatrices, NN::Int)         = ElementMatrices.Css === nothing && (ElementMatrices.Css = zeros(eltype(ElementMatrices.Kss), NN, NN))
allocate_mass_matrix!(ElementMatrices::PiezoElementMatrices, D::Int, NN::Int)   = ElementMatrices.Muu === nothing && (ElementMatrices.Muu = zeros(eltype(ElementMatrices.Kuu), D*NN, D*NN))
allocate_mass_matrix!(ElementMatrices::BeamElementMatrices, NN::Int)            = ElementMatrices.Mbb === nothing && (ElementMatrices.Mbb = zeros(eltype(ElementMatrices.Kbb), 6*NN, 6*NN))

