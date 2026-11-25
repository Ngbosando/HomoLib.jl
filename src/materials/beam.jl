# materials/beam.jl — Matériau de poutre 3D
# (extrait de assembler/material_model.jl, sans modification)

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

