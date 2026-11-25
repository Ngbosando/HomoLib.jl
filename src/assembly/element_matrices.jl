# assembly/element_matrices.jl — Calcul des matrices de rigidité élémentaires
# (extrait de assembler/assemble.jl, sans modification)

# Element stiffness Computation

"""
    compute_element_matrices_beam!(
        element_matrices,
        material,
        B_e,
        shape_data,
        jacobians,
        element;
        compute_mass=:none,
    )

Compute the linear spatial-beam element matrices

```text
Kₑ = ∫ Bᵀ C B ds
Mₑ = ∫ Hᵀ M H ds
```

where `C` and `M` are the generalized section stiffness and inertia matrices
stored in `BeamMaterial3D`.

Supported mass modes are `:none`, `:consistent` and `:lumped`. The lumped
matrix is obtained by row-summing the consistent generalized mass matrix.
"""
function compute_element_matrices_beam!(
        ElementMatrices::BeamElementMatrices,
        mat::BeamMaterial3D,
        B_e::BElem,
        shp::FESD{NN,NGP,ED},
        jacs::BJacs,
        e::Int;
        compute_mass::Symbol=:none) where {NN,NGP,ED}

    fill!(ElementMatrices.Kbb, 0.0)

    Cbeam = getfield(mat, :C)
    Mbeam = getfield(mat, :M)

    B_all = B_e.beam_strain_operator
    H_all = B_e.beam_interpolation_operator

    B_all === nothing &&
        error("The beam strain operator is missing from GeometricData.")

    H_all === nothing &&
        error("The beam interpolation operator is missing from GeometricData.")

    if compute_mass !== :none
        allocate_mass_matrix!(ElementMatrices, NN)
        fill!(ElementMatrices.Mbb, 0.0)
    end

    @inbounds for qp in 1:NGP
        dΩ = abs(jacs[qp, e][1]) * shp.weights[qp]

        B_qp = @view B_all[:, :, qp]

        mul!(ElementMatrices.CB, Cbeam, B_qp)
        mul!(
            ElementMatrices.Kbb,
            transpose(B_qp),
            ElementMatrices.CB,
            dΩ,
            1.0,
        )

        if compute_mass !== :none
            H_qp = @view H_all[:, :, qp]

            mul!(ElementMatrices.MH, Mbeam, H_qp)
            mul!(
                ElementMatrices.Mbb,
                transpose(H_qp),
                ElementMatrices.MH,
                dΩ,
                1.0,
            )
        end
    end

    if compute_mass === :lumped
        Mbb = ElementMatrices.Mbb
        row_sums = vec(sum(Mbb, dims=2))

        fill!(Mbb, 0.0)

        @inbounds for i in eachindex(row_sums)
            Mbb[i, i] = row_sums[i]
        end
    elseif compute_mass !== :none && compute_mass !== :consistent
        error(
            "Unsupported beam mass mode `$compute_mass`. " *
            "Use :none, :consistent or :lumped.",
        )
    end

    nothing
end

function compute_element_matrices_elastic!(
    ElementMatrices::Union{ElasticElementMatrices, PoroelasticElementMatrices}, mat::Union{ElasticMaterial, PoroelasticMaterial}, B_e::BElem,
    shp::FESD{NN,NGP,D}, jacs::BJacs, e::Int; compute_mass::Symbol=:none) where {NN,NGP,D}

    fill!(ElementMatrices.Kuu, 0.0)
    C = getfield(mat, :C)

    if compute_mass !== :none
        allocate_mass_matrix!(ElementMatrices, D, NN)
        fill!(ElementMatrices.Muu, 0.0)
    end

    B_voigt_e = B_e.voigt_gradient_operator

    @inbounds for qp in 1:NGP
        B_qp = @view B_voigt_e[:, :, qp]
        detJ= abs(jacs[qp, e][1])
        scaling = detJ * shp.weights[qp]
        mul!(ElementMatrices.CB, C, B_qp)
        mul!(ElementMatrices.Kuu, B_qp', ElementMatrices.CB, scaling, 1.0)
    end

    if compute_mass !== :none
        ρ = getfield(mat, :ρ)::Float64
        NNT_e = B_e.mass_template  # precomputed Σ_qp N_i·N_j·|detJ|·w
        Muu = ElementMatrices.Muu

        if compute_mass === :consistent
            @inbounds for j in 1:NN, i in 1:NN
                m = ρ * NNT_e[i, j]
                for α in 1:D
                    Muu[(i-1)*D + α, (j-1)*D + α] += m
                end
            end
        else  # :lumped — row-sum of consistent, placed on diagonal
            @inbounds for i in 1:NN
                mi = zero(eltype(Muu))
                @simd for j in 1:NN
                    mi += NNT_e[i, j]
                end
                mi *= ρ
                for α in 1:D
                    idx = (i-1)*D + α
                    Muu[idx, idx] += mi
                end
            end
        end
    end
    return nothing
end

function compute_element_matrices_thermal!(
    ElementMatrices::ThermalElementMatrices, mat::ThermalMaterial, B_e::BElem,
    shp::FESD{NN,NGP,D}, jacs::BJacs, e::Int; compute_mass::Symbol=:none) where {NN,NGP,D}

    fill!(ElementMatrices.Kss, 0.0)
    κ = getfield(mat, :κ)

    if compute_mass !== :none
        allocate_mass_matrix!(ElementMatrices, NN)
        fill!(ElementMatrices.Css, 0.0)
    end

    G_e = B_e.vector_gradient_operator

    @inbounds for qp in 1:NGP
        detJ = abs(jacs[qp, e][1])
        scaling   = detJ * shp.weights[qp]
        G    = @view G_e[:, :, qp]

        # K += G' * κ * G * scaling
        mul!(ElementMatrices.κG, κ, G)
        mul!(ElementMatrices.Kss, G', ElementMatrices.κG, scaling, 1.0)
    end

    if compute_mass !== :none
        ρc = getfield(mat, :ρ)::Float64 * getfield(mat, :c)::Float64
        NNT_e = B_e.mass_template
        Css = ElementMatrices.Css

        if compute_mass === :consistent
            @inbounds for j in 1:NN
                @simd for i in 1:NN
                    Css[i, j] += ρc * NNT_e[i, j]
                end
            end
        else  # :lumped
            @inbounds for i in 1:NN
                mi = zero(eltype(Css))
                @simd for j in 1:NN
                    mi += NNT_e[i, j]
                end
                Css[i, i] += ρc * mi
            end
        end
    end
    return nothing
end

function compute_element_matrices_piezo!(
    ElementMatrices::PiezoElementMatrices, mat::PiezoelectricMaterial, B_e::BElem,
    shp::FESD{NN,NGP,D}, jacs::BJacs, e::Int; compute_mass::Symbol=:none) where {NN,NGP,D}

    fill!(ElementMatrices.Kuu, 0.0); fill!(ElementMatrices.Kus, 0.0); fill!(ElementMatrices.Kss, 0.0)
    C, ε, eT = getfield(mat, :C), getfield(mat, :ε), transpose(getfield(mat, :e))

    if compute_mass !== :none
        allocate_mass_matrix!(ElementMatrices, D, NN)
        fill!(ElementMatrices.Muu, 0.0)
    end

    Bv_e = B_e.voigt_gradient_operator
    Gs_e = B_e.vector_gradient_operator

    @inbounds for qp in 1:NGP
        detJ = abs(jacs[qp, e][1])
        scaling = detJ * shp.weights[qp]

        Bv = @view Bv_e[:, :, qp]
        Gs = @view Gs_e[:, :, qp]

        # Stiffness sub-matrices
        mul!(ElementMatrices.CB, C, Bv)
        mul!(ElementMatrices.Kuu, Bv', ElementMatrices.CB, scaling, 1.0)

        mul!(ElementMatrices.eTG, eT, Gs)
        mul!(ElementMatrices.Kus, Bv', ElementMatrices.eTG, scaling, 1.0)

        mul!(ElementMatrices.εG, ε, Gs)
        mul!(ElementMatrices.Kss, Gs', ElementMatrices.εG, scaling, 1.0)
    end

    if compute_mass !== :none
        ρ = getfield(mat, :ρ)::Float64
        NNT_e = B_e.mass_template
        Muu = ElementMatrices.Muu

        if compute_mass === :consistent
            @inbounds for j in 1:NN, i in 1:NN
                m = ρ * NNT_e[i, j]
                for α in 1:D
                    Muu[(i-1)*D + α, (j-1)*D + α] += m
                end
            end
        else  # :lumped
            @inbounds for i in 1:NN
                mi = zero(eltype(Muu))
                @simd for j in 1:NN
                    mi += NNT_e[i, j]
                end
                mi *= ρ
                for α in 1:D
                    idx = (i-1)*D + α
                    Muu[idx, idx] += mi
                end
            end
        end
    end
    return nothing
end

function compute_element_matrices_stokes!(
    ElementMatrices::StokesElementMatrices, mat::StokesMaterial, B_e::BElem,
    shp::FESD{NN,NGP,D}, jacs::BJacs, e::Int) where {NN,NGP,D}

    fill!(ElementMatrices.Kvv, 0.0)
    fill!(ElementMatrices.Kvp, 0.0)

    μ = getfield(mat, :μ)::Float64
    n_p = size(ElementMatrices.Kvp, 2)

    # Viscous stiffness tensor C_mu (Voigt, engineering shear convention)
    # σ_ij = 2μ d_ij  →  in Voigt: σ = C_mu * d
    # C_mu = diag(2μ, 2μ, [2μ,] μ, [μ, μ])
    C_mu = if D == 2
        @SMatrix [2μ 0.0 0.0; 0.0 2μ 0.0; 0.0 0.0 μ]
    else
        @SMatrix [2μ 0.0 0.0 0.0 0.0 0.0;
                  0.0 2μ 0.0 0.0 0.0 0.0;
                  0.0 0.0 2μ 0.0 0.0 0.0;
                  0.0 0.0 0.0 μ 0.0 0.0;
                  0.0 0.0 0.0 0.0 μ 0.0;
                  0.0 0.0 0.0 0.0 0.0 μ]
    end

    B_voigt_e = B_e.voigt_gradient_operator   # nstr × (D*NN) × NGP
    Np_e      = B_e.scalar_interpolation_operator  # 1 × n_p × NGP

    @inbounds for qp in 1:NGP
        detJ = abs(jacs[qp, e][1])
        dΩ = detJ * shp.weights[qp]

        B_qp = @view B_voigt_e[:, :, qp]  # nstr × (D*NN)

        # Kvv += B' * C_mu * B * dΩ
        mul!(ElementMatrices.CB, C_mu, B_qp)
        mul!(ElementMatrices.Kvv, B_qp', ElementMatrices.CB, dΩ, 1.0)

        # Kvp[I, j] -= div(N_I) * Np_j * dΩ
        # div(N_I) = B[1,I] + B[2,I] (+ B[3,I] in 3D)
        for j in 1:n_p
            Np_j = Np_e[1, j, qp]
            for I in 1:D*NN
                div_NI = B_qp[1, I] + B_qp[2, I]
                if D == 3
                    div_NI += B_qp[3, I]
                end
                ElementMatrices.Kvp[I, j] -= div_NI * Np_j * dΩ
            end
        end
    end
    return nothing
end


