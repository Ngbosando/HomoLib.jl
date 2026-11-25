# loads/force_types.jl — Types de forces et de tractions
# (extrait de assembler/assemble.jl, sans modification)

# Force Computation

# Struct F 
abstract type AbstractForceMatrices end

abstract type AbstractFaceForceMatrices end

struct ElasticElementForceMatrices{DNN,D,T} <: AbstractForceMatrices
    f::MVector{DNN,T}
end

struct ThermalElementForceMatrices{NN,D,T} <: AbstractForceMatrices
    f::MVector{NN,T}
end

struct PiezoElementForceMatrices{DNN,NN,D,T} <: AbstractForceMatrices
    fu::MVector{DNN,T}
    fϕ::MVector{NN,T}
end

struct ElasticFaceMatrices{DNF,NF,D,T} <: AbstractFaceForceMatrices
    f::MVector{DNF,T}
    n::MVector{D,T}
    x::MVector{D,T}
    c::MVector{D,T}
end

struct ThermalFaceMatrices{NF,D,T} <: AbstractFaceForceMatrices
    f::MVector{NF,T}
    n::MVector{D,T}
    x::MVector{D,T}
    c::MVector{D,T}
end

struct PiezoFaceMatrices{DNF,NF,D,T} <: AbstractFaceForceMatrices
    fu::MVector{DNF,T}
    fϕ::MVector{NF,T}
    n::MVector{D,T}
    x::MVector{D,T}
    c::MVector{D,T}
end

function allocate_force_element_matrices(::Union{ElasticMaterial, PoroelasticMaterial}, ::Val{NN}, ::Val{D}, ::Type{T}=Float64) where {NN,D,T}
    DNN = D*NN
    ElasticElementForceMatrices{DNN,D,T}(MVector{DNN,T}(zeros(T, DNN)))
end

function allocate_force_element_matrices(::ThermalMaterial, ::Val{NN}, ::Val{D}, ::Type{T}=Float64) where {NN,D,T}
    ThermalElementForceMatrices{NN,D,T}(MVector{NN,T}(zeros(T, NN)))
end

function allocate_force_element_matrices(::PiezoelectricMaterial, ::Val{NN}, ::Val{D}, ::Type{T}=Float64) where {NN,D,T}
    DNN = D*NN
    PiezoElementForceMatrices{DNN,NN,D,T}(MVector{DNN,T}(zeros(T, DNN)), MVector{NN,T}(zeros(T, NN)))
end

function allocate_face_element_matrices(::Union{ElasticMaterial, PoroelasticMaterial}, ::Val{NF}, ::Val{D}, ::Type{T}=Float64) where {NF,D,T}
    DNF = D*NF
    ElasticFaceMatrices{DNF,NF,D,T}( MVector{DNF,T}(zeros(T, DNF)),
                               MVector{D,T}(zeros(T,D)), MVector{D,T}(zeros(T,D)), MVector{D,T}(zeros(T,D)) )
end

function allocate_face_element_matrices(::ThermalMaterial, ::Val{NF}, ::Val{D}, ::Type{T}=Float64) where {NF,D,T}
    ThermalFaceMatrices{NF,D,T}( MVector{NF,T}(zeros(T,NF)),
                           MVector{D,T}(zeros(T,D)), MVector{D,T}(zeros(T,D)), MVector{D,T}(zeros(T,D)) )
end

function allocate_face_element_matrices(::PiezoelectricMaterial, ::Val{NF}, ::Val{D}, ::Type{T}=Float64) where {NF,D,T}
    DNF = D*NF
    PiezoFaceMatrices{DNF,NF,D,T}( MVector{DNF,T}(zeros(T,DNF)), MVector{NF,T}(zeros(T,NF)),
                             MVector{D,T}(zeros(T,D)), MVector{D,T}(zeros(T,D)), MVector{D,T}(zeros(T,D)) )
end

# Struct Traction and force evaluation definition 

abstract type AbstractTraction end
struct ConstantTraction{T<:Real} <: AbstractTraction
    value::Vector{T}
end

struct FunctionTraction{F} <: AbstractTraction
    f::F
end

evaluate(::Nothing, ::AbstractVector) = nothing
evaluate(t::ConstantTraction, ::AbstractVector) = t.value
evaluate(t::FunctionTraction, x::AbstractVector) = t.f(x...)
force_computation(x) = x === nothing ? nothing :
                       x isa AbstractVector ? ConstantTraction(x) :
                       x isa Function ? FunctionTraction(x) :
                       error("Unsupported traction: $x")

function x_from_face!(x::AbstractVector{T}, N::SVector{NF,T}, X::AbstractMatrix{T}) where {NF,T}
    D = size(X,2)
    @inbounds for d in 1:D
        s = zero(T)
        for i in 1:NF; s += N[i] * X[i,d]; end
        x[d] = s
    end
    return x
end     

