# materials/constitutive.jl — Fonctions constitutives et constructeurs
# (extrait de assembler/material_model.jl, sans modification)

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

