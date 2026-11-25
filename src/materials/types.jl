# materials/types.jl — Étiquettes physiques et matériaux continus
# (extrait de assembler/material_model.jl, sans modification)

# -----------------------------------------------------------------------------
# Physics and differential-operator tags
# -----------------------------------------------------------------------------

const TYPE_ELASTIC = [:elastic]
const TYPE_THERMAL = [:thermal]
const TYPE_PIEZO   = [:elastic, :electric]
const TYPE_PORO    = [:elastic, :pressure]
const TYPE_STOKES  = [:fluid, :pressure]
const TYPE_BEAM    = [:beam]

const BT_ELASTIC  = [:strain]
const BT_THERMAL  = [:temperature_gradient]
const BT_ELECTRIC = [:electric_field]
const BT_PIEZO    = [:strain, :electric_field]
const BT_STOKES   = [:velocity_gradient, :pressure]
const BT_BEAM     = [:beam_strain]

const EMPTY_PROPS = Dict{Symbol,Any}()

# -----------------------------------------------------------------------------
# Conventional continuum materials
# -----------------------------------------------------------------------------

"""
    ElasticMaterial(
        dim;
        symmetry=:isotropic,
        C=nothing,
        E=nothing,
        ν=nothing,
        ρ=0.0,
        stress=false,
        out_of_plane=false,
    )

Elastic continuum material.

- If `C` is provided in Voigt notation, it is used directly.
- Otherwise, `E` and `ν` are used to build `C`.
- In 2D:
  - `stress=true` selects plane stress;
  - `stress=false` selects plane strain;
  - `out_of_plane=true` retains the out-of-plane normal component.
"""
struct ElasticMaterial{TC<:AbstractMatrix{<:Real}} <: AbstractMaterial
    dim::Int
    symmetry::Symbol
    C::TC
    ρ::Float64
    props::Dict{Symbol,Any}
end

"""
    ThermalMaterial(
        dim;
        symmetry=:isotropic,
        κ=nothing,
        k=nothing,
        ρ=0.0,
        c=0.0,
    )

Thermal material.

- If `κ` is provided, it is used as the conductivity tensor.
- Otherwise, the isotropic tensor `κ = k I` is constructed.
"""
struct ThermalMaterial{Tκ<:AbstractMatrix{<:Real}} <: AbstractMaterial
    dim::Int
    symmetry::Symbol
    κ::Tκ
    ρ::Float64
    c::Float64
    props::Dict{Symbol,Any}
end

"""
    PiezoelectricMaterial(
        dim;
        symmetry=:isotropic,
        C,
        ε,
        e,
        ρ=0.0,
        stress=false,
        out_of_plane=false,
    )

Piezoelectric material.

- `C`: elastic tensor in Voigt notation;
- `ε`: dielectric permittivity tensor;
- `e`: piezoelectric coupling tensor;
- `ρ`: density.
"""
struct PiezoelectricMaterial{
        TC<:AbstractMatrix{<:Real},
        Tε<:AbstractMatrix{<:Real},
        Te<:AbstractMatrix{<:Real},
    } <: AbstractMaterial

    dim::Int
    symmetry::Symbol
    C::TC
    ε::Tε
    e::Te
    ρ::Float64
    props::Dict{Symbol,Any}
end

"""
    PoroelasticMaterial(
        dim;
        symmetry=:isotropic,
        C=nothing,
        E=nothing,
        ν=nothing,
        α_p=nothing,
        M=nothing,
        ρs=0.0,
        ρf=0.0,
        stress=false,
        out_of_plane=false,
    )

Poroelastic material based on Biot-type parameters.

- `C` or (`E`, `ν`) defines the elastic skeleton;
- `α_p` is the Biot coefficient;
- `M` is the storage modulus;
- `ρs` and `ρf` are the solid and fluid densities.
"""
struct PoroelasticMaterial{TC<:AbstractMatrix{<:Real}} <: AbstractMaterial
    dim::Int
    symmetry::Symbol
    C::TC
    α_p::Union{Nothing,Float64}
    M::Union{Nothing,Float64}
    ρs::Float64
    ρf::Float64
    props::Dict{Symbol,Any}
end

"""
    StokesMaterial(dim; symmetry=:isotropic, μ, ρ=1.0)

Newtonian fluid material for the Stokes equations.
"""
struct StokesMaterial <: AbstractMaterial
    dim::Int
    symmetry::Symbol
    μ::Float64
    ρ::Float64
    props::Dict{Symbol,Any}
end

