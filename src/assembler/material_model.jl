# =================
# Material system
# =================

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

# -----------------------------------------------------------------------------
# General three-dimensional beam constitutive material
# -----------------------------------------------------------------------------

"""
    BeamMaterial3D(; kwargs...)

General, geometry-independent constitutive material for a spatial beam.

The material acts on the local generalized beam-strain vector

```text
(ε₁, γ₂, γ₃, κ₁, κ₂, κ₃)
```

and on the local generalized velocity vector

```text
(v₁, v₂, v₃, ω₁, ω₂, ω₃).
```

The corresponding matrices are:

- `C`: generalized section-stiffness matrix, size `6 × 6`;
- `M`: generalized section-inertia matrix, size `6 × 6`.

No assumption is made about the global geometry. The same material can therefore
be used for straight beams, arches, frames, rings, helices or arbitrary curved
line elements.

Two construction modes are supported.

## Direct generalized matrices

```julia
BeamMaterial3D(
    C = Cbeam,
    M = Mbeam;
    ρ = ρ,
    symmetry = :general,
)
```

This is the most general mode and supports anisotropy and arbitrary couplings.

## Standard isotropic section law

```julia
BeamMaterial3D(
    E = E,
    ν = ν,
    ρ = ρ,
    A = A,
    As2 = As2,
    As3 = As3,
    I2 = I2,
    I3 = I3,
    J = J,
    Ip = Ip,
)
```

For this convenience constructor, the local section axes are assumed to be
centroidal principal axes. For a fully coupled or non-principal section, supply
`C` and `M` directly.
"""
struct BeamMaterial3D{
        TC<:AbstractMatrix{<:Real},
        TM<:AbstractMatrix{<:Real},
    } <: AbstractMaterial

    dim::Int
    symmetry::Symbol
    C::TC
    M::TM
    ρ::Float64
    props::Dict{Symbol,Any}
end

# Canonical local ordering used by BeamMaterial3D.
const BEAM_DOF_ORDER_3D = (
    :u1,
    :u2,
    :u3,
    :theta1,
    :theta2,
    :theta3,
)

const BEAM_STRAIN_ORDER_3D = (
    :epsilon1,
    :gamma2,
    :gamma3,
    :kappa1,
    :kappa2,
    :kappa3,
)

"""
    BeamMaterial3D(;
        C=nothing,
        M=nothing,
        E=nothing,
        ν=nothing,
        G=nothing,
        ρ=0.0,
        A=nothing,
        As2=nothing,
        As3=nothing,
        κ2=1.0,
        κ3=1.0,
        I2=nothing,
        I3=nothing,
        J=nothing,
        Ip=nothing,
        symmetry=nothing,
        props=Dict{Symbol,Any}(),
    )

Construct a general three-dimensional beam constitutive material.

When `C` is supplied, the generalized matrices are accepted directly.
Otherwise, an uncoupled isotropic section law is generated from the scalar
properties.

`J` is the Saint-Venant torsion constant used in stiffness.
`Ip` is the polar second moment used in rotary inertia. They are intentionally
distinct because they are not equal for a general non-circular section.
"""
function BeamMaterial3D(;
        C=nothing,
        M=nothing,
        E=nothing,
        ν=nothing,
        G=nothing,
        ρ::Real=0.0,
        A=nothing,
        As2=nothing,
        As3=nothing,
        κ2::Real=1.0,
        κ3::Real=1.0,
        I2=nothing,
        I3=nothing,
        J=nothing,
        Ip=nothing,
        symmetry::Union{Nothing,Symbol}=nothing,
        props::AbstractDict{Symbol,<:Any}=Dict{Symbol,Any}())

    ρf = Float64(ρ)
    ρf >= 0.0 || error("Beam density ρ must be non-negative.")

    user_props = Dict{Symbol,Any}(props)

    if C !== nothing
        Cbeam = Matrix{Float64}(C)
        size(Cbeam) == (6, 6) ||
            error("Beam generalized stiffness C must have size 6×6.")

        Mbeam = M === nothing ? zeros(Float64, 6, 6) : Matrix{Float64}(M)
        size(Mbeam) == (6, 6) ||
            error("Beam generalized inertia M must have size 6×6.")

        _check_symmetric_matrix(Cbeam, "Beam generalized stiffness C")
        _check_symmetric_matrix(Mbeam, "Beam generalized inertia M")

        selected_symmetry = something(symmetry, :general)

        user_props[:construction] = :direct
        user_props[:spatial_dim] = 3
        user_props[:topological_dim] = 1
        user_props[:dofs_per_node] = 6
        user_props[:dof_order] = BEAM_DOF_ORDER_3D
        user_props[:strain_order] = BEAM_STRAIN_ORDER_3D

        return BeamMaterial3D(
            3,
            selected_symmetry,
            Cbeam,
            Mbeam,
            ρf,
            user_props,
        )
    end

    # Standard isotropic section law.
    E === nothing &&
        error("Provide either a generalized matrix C or the isotropic modulus E.")
    A === nothing  && error("A is required for the isotropic beam constructor.")
    I2 === nothing && error("I2 is required for the isotropic beam constructor.")
    I3 === nothing && error("I3 is required for the isotropic beam constructor.")
    J === nothing  && error("J is required for the isotropic beam constructor.")

    Ef = Float64(E)
    Af = Float64(A)
    I2f = Float64(I2)
    I3f = Float64(I3)
    Jf = Float64(J)
    κ2f = Float64(κ2)
    κ3f = Float64(κ3)

    Ef > 0.0 || error("Beam Young modulus E must be positive.")
    Af > 0.0 || error("Beam area A must be positive.")
    I2f > 0.0 || error("Beam second moment I2 must be positive.")
    I3f > 0.0 || error("Beam second moment I3 must be positive.")
    Jf > 0.0 || error("Beam torsion constant J must be positive.")
    κ2f > 0.0 || error("Beam shear factor κ2 must be positive.")
    κ3f > 0.0 || error("Beam shear factor κ3 must be positive.")

    Gf, νf = _resolve_beam_shear_modulus(Ef, G, ν)

    As2f = As2 === nothing ? κ2f * Af : Float64(As2)
    As3f = As3 === nothing ? κ3f * Af : Float64(As3)

    As2f > 0.0 || error("Beam effective shear area As2 must be positive.")
    As3f > 0.0 || error("Beam effective shear area As3 must be positive.")

    Ipf = Ip === nothing ? I2f + I3f : Float64(Ip)
    Ipf > 0.0 || error("Beam polar mass moment Ip must be positive.")

    Cbeam = zeros(Float64, 6, 6)
    Cbeam[1, 1] = Ef * Af
    Cbeam[2, 2] = Gf * As2f
    Cbeam[3, 3] = Gf * As3f
    Cbeam[4, 4] = Gf * Jf
    Cbeam[5, 5] = Ef * I2f
    Cbeam[6, 6] = Ef * I3f

    if M === nothing
        Mbeam = zeros(Float64, 6, 6)
        Mbeam[1, 1] = ρf * Af
        Mbeam[2, 2] = ρf * Af
        Mbeam[3, 3] = ρf * Af
        Mbeam[4, 4] = ρf * Ipf
        Mbeam[5, 5] = ρf * I2f
        Mbeam[6, 6] = ρf * I3f
    else
        Mbeam = Matrix{Float64}(M)
        size(Mbeam) == (6, 6) ||
            error("Beam generalized inertia M must have size 6×6.")
        _check_symmetric_matrix(Mbeam, "Beam generalized inertia M")
    end

    selected_symmetry = something(symmetry, :isotropic)

    user_props[:construction] = :isotropic_section
    user_props[:spatial_dim] = 3
    user_props[:topological_dim] = 1
    user_props[:dofs_per_node] = 6
    user_props[:dof_order] = BEAM_DOF_ORDER_3D
    user_props[:strain_order] = BEAM_STRAIN_ORDER_3D
    user_props[:E] = Ef
    user_props[:G] = Gf
    νf !== nothing && (user_props[:ν] = νf)
    user_props[:ρ] = ρf
    user_props[:A] = Af
    user_props[:As2] = As2f
    user_props[:As3] = As3f
    user_props[:κ2] = As2f / Af
    user_props[:κ3] = As3f / Af
    user_props[:I2] = I2f
    user_props[:I3] = I3f
    user_props[:J] = Jf
    user_props[:Ip] = Ipf

    BeamMaterial3D(
        3,
        selected_symmetry,
        Cbeam,
        Mbeam,
        ρf,
        user_props,
    )
end

# -----------------------------------------------------------------------------
# Constitutive helper functions
# -----------------------------------------------------------------------------

"""
    voigt_nstr(dim, out_of_plane=false)

Number of continuum strain components in Voigt notation.
"""
function voigt_nstr(dim::Int, out_of_plane::Bool=false)
    if dim == 1
        return 1
    elseif dim == 2
        return out_of_plane ? 4 : 3
    elseif dim == 3
        return 6
    else
        error("Unsupported dim=$dim")
    end
end

"""
    C_iso(dim, symmetry, E, ν, stress=false, out_of_plane=false)

Construct the isotropic continuum elasticity matrix in Voigt notation.
"""
function C_iso(
        dim::Int,
        symmetry::Symbol,
        E::Real,
        ν::Real,
        stress::Bool=false,
        out_of_plane::Bool=false)

    Ef = Float64(E)
    νf = Float64(ν)

    Ef > 0.0 || error("Young modulus E must be positive.")
    -1.0 < νf < 0.5 ||
        error("Poisson ratio ν must satisfy -1 < ν < 0.5.")

    if dim == 1
        return reshape([Ef], 1, 1)

    elseif dim == 2
        if symmetry == :out_of_plane
            if stress
                E_mod = Ef / (1 - νf^2)
                C = zeros(4, 4)

                C[1, 1] = 1.0
                C[2, 2] = 1.0
                C[1, 2] = νf
                C[2, 1] = νf
                C[3, 3] = (1 - νf) / 2

                C[1, 4] = νf
                C[4, 1] = νf
                C[2, 4] = νf
                C[4, 2] = νf
                C[4, 4] = 1.0

                return E_mod * C
            else
                scale = Ef / ((1 + νf) * (1 - 2νf))
                C = [
                    1-νf  νf     0.0            νf
                    νf    1-νf   0.0            νf
                    0.0   0.0    (1-2νf)/2      0.0
                    νf    νf     0.0            1-νf
                ]
                return scale * C
            end
        else
            if stress
                E_mod = Ef / (1 - νf^2)
                return E_mod * [
                    1.0   νf    0.0
                    νf    1.0   0.0
                    0.0   0.0   (1-νf)/2
                ]
            else
                scale = Ef / ((1 + νf) * (1 - 2νf))
                return scale * [
                    1-νf   νf      0.0
                    νf     1-νf    0.0
                    0.0    0.0     (1-2νf)/2
                ]
            end
        end

    elseif dim == 3
        λ = Ef * νf / ((1 + νf) * (1 - 2νf))
        G = Ef / (2 * (1 + νf))

        return [
            λ+2G  λ     λ     0.0  0.0  0.0
            λ     λ+2G  λ     0.0  0.0  0.0
            λ     λ     λ+2G  0.0  0.0  0.0
            0.0   0.0   0.0   G    0.0  0.0
            0.0   0.0   0.0   0.0  G    0.0
            0.0   0.0   0.0   0.0  0.0  G
        ]
    else
        error("Unsupported dim=$dim")
    end
end

"""
    k_iso(dim, k)

Construct an isotropic conductivity tensor.
"""
function k_iso(dim::Int, k::Real)
    dim >= 1 || error("The conductivity dimension must be positive.")

    K = zeros(Float64, dim, dim)
    @inbounds for i in 1:dim
        K[i, i] = Float64(k)
    end
    K
end

function _check_symmetric_matrix(
        A::AbstractMatrix{<:Real},
        name::AbstractString;
        rtol::Real=1.0e-10,
        atol::Real=1.0e-12)

    isapprox(A, transpose(A); rtol=rtol, atol=atol) ||
        error("$name must be symmetric.")
    nothing
end

function _resolve_beam_shear_modulus(E::Float64, G, ν)
    if G === nothing && ν === nothing
        error("Provide either G or ν for the isotropic beam constructor.")
    end

    νf = ν === nothing ? nothing : Float64(ν)
    Gf = G === nothing ? E / (2 * (1 + νf)) : Float64(G)

    Gf > 0.0 || error("Beam shear modulus G must be positive.")

    if νf !== nothing
        -1.0 < νf < 0.5 ||
            error("Poisson ratio ν must satisfy -1 < ν < 0.5.")

        G_expected = E / (2 * (1 + νf))
        isapprox(Gf, G_expected; rtol=1.0e-8, atol=0.0) ||
            error("The supplied E, ν and G are inconsistent.")
    end

    Gf, νf
end

# -----------------------------------------------------------------------------
# Material constructors
# -----------------------------------------------------------------------------

function ElasticMaterial(
        dim::Int;
        symmetry::Symbol=:isotropic,
        C=nothing,
        E=nothing,
        ν=nothing,
        ρ::Real=0.0,
        stress::Bool=false,
        out_of_plane::Bool=false)

    C_built, props =
        build_C_with_props(dim, symmetry, C, E, ν, stress, out_of_plane)

    ElasticMaterial(
        dim,
        symmetry,
        C_built,
        Float64(ρ),
        props,
    )
end

function build_C_with_props(
        dim,
        symmetry,
        C,
        E,
        ν,
        stress,
        out_of_plane)

    props = Dict{Symbol,Any}()

    if dim == 2
        props[:stress] = stress
        props[:out_of_plane] = out_of_plane
    end

    if C !== nothing
        C_built = Matrix{Float64}(C)

        E !== nothing && (props[:E] = Float64(E))
        ν !== nothing && (props[:ν] = Float64(ν))
    elseif E !== nothing && ν !== nothing
        props[:E] = Float64(E)
        props[:ν] = Float64(ν)

        C_built = C_iso(
            dim,
            symmetry,
            Float64(E),
            Float64(ν),
            stress,
            out_of_plane,
        )
    else
        error("Provide either C or (E, ν) for ElasticMaterial.")
    end

    C_built, props
end

ThermalMaterial(
        dim::Int;
        symmetry::Symbol=:isotropic,
        κ=nothing,
        k=nothing,
        ρ::Real=0.0,
        c::Real=0.0) =
    ThermalMaterial(
        dim,
        symmetry,
        build_κ(dim, κ, k),
        Float64(ρ),
        Float64(c),
        Dict{Symbol,Any}(),
    )

function build_κ(dim, κ, k)
    if κ !== nothing
        return Matrix{Float64}(κ)
    elseif k !== nothing
        return k_iso(dim, Float64(k))
    else
        error("Provide κ or k for ThermalMaterial.")
    end
end

function PiezoelectricMaterial(
        dim::Int;
        symmetry::Symbol=:isotropic,
        C,
        ε,
        e,
        ρ::Real=0.0,
        stress::Bool=false,
        out_of_plane::Bool=false)

    props = Dict{Symbol,Any}()

    if dim == 2
        props[:stress] = stress
        props[:out_of_plane] = out_of_plane
    end

    PiezoelectricMaterial(
        dim,
        symmetry,
        Matrix{Float64}(C),
        Matrix{Float64}(ε),
        Matrix{Float64}(e),
        Float64(ρ),
        props,
    )
end

function PoroelasticMaterial(
        dim::Int;
        symmetry::Symbol=:isotropic,
        C=nothing,
        E=nothing,
        ν=nothing,
        α_p::Union{Nothing,Real}=nothing,
        M::Union{Nothing,Real}=nothing,
        ρs::Real=0.0,
        ρf::Real=0.0,
        stress::Bool=false,
        out_of_plane::Bool=false)

    C_built, props =
        build_C_with_props(dim, symmetry, C, E, ν, stress, out_of_plane)

    α_pf = α_p === nothing ? nothing : Float64(α_p)
    Mf = M === nothing ? nothing : Float64(M)

    α_pf !== nothing && (props[:α_p] = α_pf)
    Mf !== nothing && (props[:M] = Mf)

    PoroelasticMaterial(
        dim,
        symmetry,
        C_built,
        α_pf,
        Mf,
        Float64(ρs),
        Float64(ρf),
        props,
    )
end

StokesMaterial(
        dim::Int;
        symmetry::Symbol=:isotropic,
        μ::Real,
        ρ::Real=1.0) =
    StokesMaterial(
        dim,
        symmetry,
        Float64(μ),
        Float64(ρ),
        Dict{Symbol,Any}(),
    )

# -----------------------------------------------------------------------------
# Generic material interface
# -----------------------------------------------------------------------------

tensors_tuple(m::ElasticMaterial)       = (m.C,)
tensors_tuple(m::ThermalMaterial)       = (m.κ,)
tensors_tuple(m::PiezoelectricMaterial) = (m.C, m.ε, m.e)
tensors_tuple(m::PoroelasticMaterial)   = (m.C,)
tensors_tuple(::StokesMaterial)         = ()
tensors_tuple(m::BeamMaterial3D)        = (m.C, m.M)

type_vec(::ElasticMaterial)       = TYPE_ELASTIC
type_vec(::ThermalMaterial)       = TYPE_THERMAL
type_vec(::PiezoelectricMaterial) = TYPE_PIEZO
type_vec(::PoroelasticMaterial)   = TYPE_PORO
type_vec(::StokesMaterial)        = TYPE_STOKES
type_vec(::BeamMaterial3D)        = TYPE_BEAM

B_types_vec(::ElasticMaterial)       = BT_ELASTIC
B_types_vec(::ThermalMaterial)       = BT_THERMAL
B_types_vec(::PiezoelectricMaterial) = BT_PIEZO
B_types_vec(::PoroelasticMaterial)   = BT_ELASTIC
B_types_vec(::StokesMaterial)        = BT_STOKES
B_types_vec(::BeamMaterial3D)        = BT_BEAM

massprops(m::ElasticMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

massprops(m::ThermalMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ, :c => m.c)

massprops(m::PiezoelectricMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

massprops(m::PoroelasticMaterial) =
    Dict{Symbol,Float64}(
        :ρs => m.ρs,
        :ρf => m.ρf,
        :α_p => something(m.α_p, 0.0),
    )

massprops(m::StokesMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

massprops(m::BeamMaterial3D) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

function Base.getproperty(m::AbstractMaterial, s::Symbol)
    if s === :tensors
        return tensors_tuple(m)
    elseif s === :type
        return type_vec(m)
    elseif s === :B_types
        return B_types_vec(m)
    elseif s === :properties
        return getfield(m, :props)
    elseif s === :mass_properties
        props = getfield(m, :props)

        if !haskey(props, :massprops)
            props[:massprops] = massprops(m)
        end

        return props[:massprops]
    else
        props = getfield(m, :props)

        if haskey(props, s)
            return props[s]
        end

        return getfield(m, s)
    end
end

"""
    get_dofs_per_node(material)

Number of nodal unknowns carried by the material physics.
"""
get_dofs_per_node(m::ElasticMaterial)       = m.dim
get_dofs_per_node(::ThermalMaterial)        = 1
get_dofs_per_node(m::PiezoelectricMaterial) = m.dim + 1
get_dofs_per_node(m::PoroelasticMaterial)   = m.dim
get_dofs_per_node(m::StokesMaterial)        = m.dim + 1
get_dofs_per_node(::BeamMaterial3D)         = 6

"""
    get_nstr(material)

Number of generalized strain components.
"""
get_nstr(m::BeamMaterial3D) = size(m.C, 1)

function get_nstr(m::AbstractMaterial)
    if hasfield(typeof(m), :C)
        return size(getfield(m, :C), 1)
    end

    m.dim == 3 && return 6
    m.dim == 2 && return 3
    1
end

# -----------------------------------------------------------------------------
# Display
# -----------------------------------------------------------------------------

function Base.show(io::IO, m::AbstractMaterial)
    phys = join(getproperty(m, :type), " + ")

    println(io, "Material physics: ", phys)
    println(io, "Dimension: ", m.dim, "D")
    println(io, "Symmetry: ", m.symmetry)

    if m isa BeamMaterial3D
        println(io, "Element topology: line")
        println(io, "DOFs per node: 6")
        println(io, "Generalized strain components: ", get_nstr(m))
    elseif m.dim == 2
        props = getproperty(m, :properties)

        if get(props, :stress, false)
            if get(props, :out_of_plane, false)
                println(io, "Formulation: out-of-plane plane stress")
            else
                println(io, "Formulation: plane stress (σ₃₃=0)")
            end
        else
            if get(props, :out_of_plane, false)
                println(io, "Formulation: out-of-plane plane strain")
            else
                println(io, "Formulation: plane strain (ε₃₃=0)")
            end
        end
    end

    props = getproperty(m, :properties)

    if !isempty(props)
        println(io, "Properties:")

        for (key, value) in props
            key === :massprops && continue
            println(io, "  ", key, " = ", value)
        end
    end

    tensors = getproperty(m, :tensors)

    if !isempty(tensors)
        println(io, "Tensors:")

        for (i, tensor) in enumerate(tensors)
            println(io, "  T[$i] :: ", size(tensor))
        end
    end

    mp = getproperty(m, :mass_properties)

    if !isempty(mp)
        println(io, "Mass props:")

        for (key, value) in mp
            println(io, "  ", key, " = ", value)
        end
    end
end
