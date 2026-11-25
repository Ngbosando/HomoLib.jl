# Frequency Response Function (FRF) of a forced elastic waveguide, two ways:
#   fem_frf   — direct frequency sweep of the full FE model.
#   wfem_frf  — WFEM wave expansion on ONE periodic cell repeated `ncells` times.
# Both return the response magnitude ‖u(obs)‖ at each frequency.

using LinearAlgebra, SparseArrays
using HomoLib: solve!
using PeriodicStructures

"""
    fem_frf(K, M, bcs, obs_dofs, freqs; eta = 0.0) -> Vector{Float64}

Direct FE frequency response. At each frequency `f` (ω = 2πf) solve the damped
dynamic system `D(ω) u = 0` with the Dirichlet drive carried by `bcs`
(`D = K(1+iη) − ω² M`), and return ‖u[obs_dofs]‖. `bcs` is a vector of
`DirichletBC`; the drive is the imposed non-zero displacement in it.
"""
function fem_frf(K, M, bcs, obs_dofs, freqs::AbstractVector{<:Real}; eta::Real = 0.0)
    ndof = size(K, 1)
    Kc = K isa SparseMatrixCSC{ComplexF64} ? K : sparse(ComplexF64.(K))
    Mc = M isa SparseMatrixCSC{ComplexF64} ? M : sparse(ComplexF64.(M))
    resp = fill(NaN, length(freqs))
    for (i, f) in enumerate(freqs)
        ω = 2π * f
        D = Kc .* (1 + im * eta) .- (ω^2) .* Mc
        U = solve!(D, zeros(ComplexF64, ndof), zeros(ComplexF64, ndof), bcs)
        resp[i] = norm(U[obs_dofs])
    end
    return resp
end

"""
    wfem_frf(cell, freqs, drive, ncells, kobs, obs_idx;
             nev, phi, partial_solver, arrays, condensation) -> Vector{Float64}

WFEM forced response of a chain of `ncells` identical `cell`s, driven on the
left boundary by the displacement `drive` (length nL) with a fixed right end.
At each frequency the η-modes are split into forward (|λ|<1) and backward
(|λ|>1) sets; their amplitudes follow from the two boundary conditions, the
displacement of cell `kobs` is then formed and ‖q[obs_idx]‖ returned.
Frequencies that do not yield the full nL forward + nL backward modes stay NaN.
"""
function wfem_frf(cell, freqs::AbstractVector{<:Real}, drive, ncells::Integer,
                  kobs::Integer, obs_idx;
                  nev::Integer = 2 * length(cell.dofL),
                  phi::Real = π / 2,
                  partial_solver::Symbol = :dense,
                  arrays = nothing,
                  condensation::Symbol = :exact)
    nL = length(cell.dofL)
    arrays = arrays === nothing ? PeriodicStructures.EigenArrays(nL) : arrays
    drive_c = ComplexF64.(drive)
    resp = fill(NaN, length(freqs))
    for (i, f) in enumerate(freqs)
        f == 0 && continue
        ω = 2π * f
        DLL, DLR, DRL, DRR = PeriodicStructures.boundary_D_blocks_sparse(cell, ω; condensation = condensation)
        modes = PeriodicStructures.alvaro_modes_from_blocks(cell, ω, DLL, DLR, DRL, DRR;
                    nev = nev, phi = phi, partial_solver = partial_solver, arrays = arrays)
        # Split the 2nL modes into nL forward / nL backward by sorting on |λ|
        # (forward = nL smallest |λ|, i.e. |λ|≤1). With damping the modes pair as
        # (λ, 1/λ) off the unit circle, but a strict |λ|<1 vs >1 count can come out
        # unbalanced because of the few spurious λ≈0/∞ modes of the linearisation;
        # those are harmless here (λ^k suppresses them in the expansion below).
        length(modes) == 2nL || continue
        ord = sortperm(modes; by = md -> abs(ComplexF64(md.lambda)))
        fwd = modes[ord[1:nL]]
        bwd = modes[ord[nL+1:2nL]]
        Qp = reduce(hcat, [ComplexF64.(md.qL) for md in fwd])
        Qm = reduce(hcat, [ComplexF64.(md.qL) for md in bwd])
        λp = [ComplexF64(md.lambda) for md in fwd]
        λm = [ComplexF64(md.lambda) for md in bwd]
        Mat = [Qp                            Qm * Diagonal(λm .^ (-ncells)) ;
               Qp * Diagonal(λp .^ ncells)   Qm]
        ab = Mat \ vcat(drive_c, zeros(ComplexF64, nL))
        a = ab[1:nL]; b = ab[nL+1:end]
        qk = Qp * Diagonal(λp .^ kobs) * a .+ Qm * Diagonal(λm .^ (kobs - ncells)) * b
        resp[i] = norm(qk[obs_idx])
    end
    return resp
end

"""
    assemble_wfem_chain(cell, ncells) -> (K, M, faces, nL, nI)

Assemble the global SPARSE stiffness/mass of a chain of `ncells` identical WFEM
cells sharing interfaces (right face of cell k = left face of cell k+1). Global
DOFs are ordered `[face_0, …, face_ncells, interior_0, …, interior_{ncells-1}]`;
`faces[k]` (1-based) is the global index range of interface k-1. Built from the
cell's boundary/interior blocks `KMM = [LL LR; RL RR]`, `KMI`, `KIM`, `KII`
(and the M counterparts), so it works for raw and CMS-reduced cells alike.
"""
function assemble_wfem_chain(cell, ncells::Integer)
    nL = length(cell.dofL)
    length(cell.dofR) == nL ||
        error("assemble_wfem_chain needs nL == nR (got $nL vs $(length(cell.dofR))).")
    nI = length(cell.dofI)
    Lr = 1:nL; Rr = (nL + 1):(2nL)
    nface = ncells + 1
    ndof = nface * nL + ncells * nI
    face(k) = k * nL                       # 0-based k → offset; dofs face(k)+1 : face(k)+nL
    interior(k) = nface * nL + k * nI      # 0-based k
    KI = Int[]; KJ = Int[]; KV = ComplexF64[]
    MI = Int[]; MJ = Int[]; MV = ComplexF64[]
    function add!(Ti, Tj, Tv, B, roff, coff)
        (isempty(B) || size(B, 1) == 0 || size(B, 2) == 0) && return
        r, c, v = findnz(sparse(B))
        @inbounds for t in eachindex(v)
            push!(Ti, roff + r[t]); push!(Tj, coff + c[t]); push!(Tv, ComplexF64(v[t]))
        end
    end
    for k in 0:(ncells - 1)
        fk = face(k); fk1 = face(k + 1); ik = interior(k)
        for (Ti, Tj, Tv, AMM, AMI, AIM, AII) in
            ((KI, KJ, KV, cell.KMM, cell.KMI, cell.KIM, cell.KII),
             (MI, MJ, MV, cell.MMM, cell.MMI, cell.MIM, cell.MII))
            add!(Ti, Tj, Tv, AMM[Lr, Lr], fk,  fk)
            add!(Ti, Tj, Tv, AMM[Lr, Rr], fk,  fk1)
            add!(Ti, Tj, Tv, AMM[Rr, Lr], fk1, fk)
            add!(Ti, Tj, Tv, AMM[Rr, Rr], fk1, fk1)
            if nI > 0
                add!(Ti, Tj, Tv, AMI[Lr, :], fk,  ik)
                add!(Ti, Tj, Tv, AMI[Rr, :], fk1, ik)
                add!(Ti, Tj, Tv, AIM[:, Lr], ik,  fk)
                add!(Ti, Tj, Tv, AIM[:, Rr], ik,  fk1)
                add!(Ti, Tj, Tv, AII,        ik,  ik)
            end
        end
    end
    K = sparse(KI, KJ, KV, ndof, ndof)
    M = sparse(MI, MJ, MV, ndof, ndof)
    faces = [(k * nL + 1):(k * nL + nL) for k in 0:ncells]
    return K, M, faces, nL, nI
end

"""
    chain_frf(cell, freqs, drive, ncells, kobs, obs_idx; eta = 0.0) -> Vector{Float64}

DIRECT forced response of a chain of `ncells` cells: assemble the global sparse
model (`assemble_wfem_chain`), drive the left end with the imposed displacement
`drive` (length nL), clamp the right end, and at each frequency solve the damped
static problem `D(ω) u = 0` with `D = K(1+iη) − ω² M` by partitioned elimination
of the prescribed DOFs (sparse solve — no mode basis, no dense 2n×2n eig). Returns
‖u[obs_idx]‖ on interface `kobs`. Robust for large 3-D interfaces where the modal
`wfem_frf` is infeasible (OOM) or rank-deficient.
"""
function chain_frf(cell, freqs::AbstractVector{<:Real}, drive, ncells::Integer,
                   kobs::Integer, obs_idx; eta::Real = 0.0)
    0 <= kobs <= ncells || error("chain_frf needs 0 ≤ kobs ≤ ncells (got $kobs).")
    K, M, faces, nL, _ = assemble_wfem_chain(cell, ncells)
    ndof = size(K, 1)
    bnd = vcat(collect(faces[1]), collect(faces[end]))        # driven left + clamped right
    uf  = vcat(ComplexF64.(drive), zeros(ComplexF64, nL))
    keep = trues(ndof); keep[bnd] .= false
    fre = findall(keep)
    Kff = K[fre, fre]; Kfb = K[fre, bnd]
    Mff = M[fre, fre]; Mfb = M[fre, bnd]
    obsg = collect(faces[kobs + 1])[obs_idx]
    s = 1 + im * eta
    resp = fill(NaN, length(freqs))
    u = zeros(ComplexF64, ndof)
    for (i, f) in enumerate(freqs)
        f == 0 && continue
        ω = 2π * f
        Dff = Kff .* s .- ω^2 .* Mff
        Dfb = Kfb .* s .- ω^2 .* Mfb
        ufree = Dff \ Vector(-(Dfb * uf))
        u[bnd] .= uf
        u[fre] .= ufree
        resp[i] = norm(view(u, obsg))
    end
    return resp
end

"""
    wfem_wave_frf(cell, freqs, drive, ncells, kobs, obs_idx;
                  eta = 0.0, nev = 60, partial_solver = :arnoldi,
                  condensation = :exact) -> Vector{Float64}

TRUE WFEM (wave-expansion) forced response — Errico/Renno-Mace §2.5+§3, the
"reduced" wave method. Stays at ONE-cell size: a PARTIAL η-eigensolve returns the
`nev` least-attenuated wavemodes (propagating + near-propagating — the §2.5 model
reduction, no dense 2n×2n eig ⇒ no OOM), split into forward (|λ|<1) and backward
(|λ|>1). The field on the chain is the anchored wave expansion
`u_k = Φ⁺ (Λ⁺)ᵏ a + Φ⁻ (Λ⁻)^{k−ncells} b` (propagation factors ≤ 1, well
conditioned). The driven-left / clamped-right boundary conditions
`u_0 = drive`, `u_ncells = 0` give a `2nL×(m⁺+m⁻)` system solved in LEAST SQUARES
(the projection onto the truncated wave basis). Returns ‖u[obs_idx]‖ at interface
`kobs`. Approximate (truncated basis) — validate against `chain_frf`. Cost is
independent of `ncells` (unlike `chain_frf`).
"""
function wfem_wave_frf(cell, freqs::AbstractVector{<:Real}, drive, ncells::Integer,
                       kobs::Integer, obs_idx;
                       eta::Real = 0.0, nev::Integer = 60,
                       partial_solver::Symbol = :arnoldi, condensation::Symbol = :exact)
    nL = length(cell.dofL)
    s = 1 + im * eta
    dcell = eta == 0 ? cell : merge(cell, (KMM = s .* cell.KMM, KMI = s .* cell.KMI,
                                           KIM = s .* cell.KIM, KII = s .* cell.KII,
                                           KII_factor = nothing))
    drive_c = ComplexF64.(drive)
    rhs = vcat(drive_c, zeros(ComplexF64, nL))
    resp = fill(NaN, length(freqs))
    for (i, f) in enumerate(freqs)
        f == 0 && continue
        ω = 2π * f
        DLL, DLR, DRL, DRR = PeriodicStructures.boundary_D_blocks_sparse(dcell, ω; condensation = condensation)
        modes = PeriodicStructures.alvaro_modes_from_blocks(dcell, ω, DLL, DLR, DRL, DRR;
                    nev = nev, phi = π / 2, partial_solver = partial_solver)
        fwd = [m for m in modes if abs(ComplexF64(m.lambda)) < 1]
        bwd = [m for m in modes if abs(ComplexF64(m.lambda)) > 1]
        (isempty(fwd) || isempty(bwd)) && continue
        Qp = reduce(hcat, [ComplexF64.(m.qL) for m in fwd]); λp = [ComplexF64(m.lambda) for m in fwd]
        Qm = reduce(hcat, [ComplexF64.(m.qL) for m in bwd]); λm = [ComplexF64(m.lambda) for m in bwd]
        Mat = [Qp                          Qm * Diagonal(λm .^ (-ncells)) ;
               Qp * Diagonal(λp .^ ncells) Qm                            ]
        coef = Mat \ rhs                                   # least squares (2nL > m⁺+m⁻)
        a = coef[1:length(λp)]; b = coef[length(λp)+1:end]
        qk = Qp * Diagonal(λp .^ kobs) * a .+ Qm * Diagonal(λm .^ (kobs - ncells)) * b
        resp[i] = norm(qk[obs_idx])
    end
    return resp
end

"""
    chain_frf_force(cell, freqs, fext, ncells, kobs, obs_idx; eta = 0.0) -> Vector{Float64}

EXACT force-driven reference: assemble the `ncells` chain, apply the nodal force
`fext` (length nL) on the LEFT face, clamp the RIGHT end, sparse-solve `D u = F`
per frequency, return ‖u[obs_idx]‖ on interface `kobs`. The force-excitation twin
of `chain_frf`, used to validate `wfem_wave_force_frf`.
"""
function chain_frf_force(cell, freqs::AbstractVector{<:Real}, fext, ncells::Integer,
                         kobs::Integer, obs_idx; eta::Real = 0.0)
    K, M, faces, nL, _ = assemble_wfem_chain(cell, ncells)
    ndof = size(K, 1)
    clamp = collect(faces[end])
    keep = trues(ndof); keep[clamp] .= false
    fre = findall(keep)
    Kff = K[fre, fre]; Mff = M[fre, fre]
    Fg = zeros(ComplexF64, ndof); Fg[collect(faces[1])] .= ComplexF64.(fext)
    Ff = Fg[fre]
    obsg = collect(faces[kobs + 1])[obs_idx]
    s = 1 + im * eta
    resp = fill(NaN, length(freqs)); u = zeros(ComplexF64, ndof)
    for (i, f) in enumerate(freqs)
        f == 0 && continue
        ω = 2π * f
        Dff = Kff .* s .- ω^2 .* Mff
        u .= 0; u[fre] .= Dff \ Ff
        resp[i] = norm(view(u, obsg))
    end
    return resp
end

"""
    wfem_wave_force_frf(cell, freqs, fext, ncells, kobs, obs_idx;
                        eta = 0.0, nev = 80, partial_solver = :arnoldi,
                        condensation = :exact) -> Vector{Float64}

TRUE WFEM force-driven forced response (Errico §3 / Renno-Mace), cell-sized and
RESONANCE-capturing. Per frequency: a PARTIAL η-eigensolve gives the `nev`
least-attenuated wavemodes (no dense 2n×2n ⇒ no OOM), split forward (|λ|<1) /
backward (|λ|>1). Force wavemodes `Φ_f = (D_LL + λ D_LR) q_L`. The clamped right
end gives the reflection `R = −Φ_q⁻⁺ Φ_q⁺` (n×n, displacement). A point force at
the LEFT end drives the waves through the round trip
`[Φ_f⁺ + Φ_f⁻ (Λ⁻)^{−n} R (Λ⁺)^{n}] a⁺ = fext`; this round-trip operator is SQUARE
in the n-dim wave space, so its near-singularities reproduce the finite-chain
RESONANCES (unlike the global least-squares `wfem_wave_frf`). Response at `kobs`:
`q = Φ_q⁺ (Λ⁺)^{kobs} a⁺ + Φ_q⁻ (Λ⁻)^{kobs−n} R (Λ⁺)^{n} a⁺`.
"""
function wfem_wave_force_frf(cell, freqs::AbstractVector{<:Real}, fext, ncells::Integer,
                             kobs::Integer, obs_idx;
                             eta::Real = 0.0, nev::Integer = 80,
                             partial_solver::Symbol = :arnoldi, condensation::Symbol = :exact)
    nL = length(cell.dofL)
    s = 1 + im * eta
    dcell = eta == 0 ? cell : merge(cell, (KMM = s .* cell.KMM, KMI = s .* cell.KMI,
                                           KIM = s .* cell.KIM, KII = s .* cell.KII,
                                           KII_factor = nothing))
    fc = ComplexF64.(fext)
    resp = fill(NaN, length(freqs))
    for (i, f) in enumerate(freqs)
        f == 0 && continue
        ω = 2π * f
        DLL, DLR, DRL, DRR = PeriodicStructures.boundary_D_blocks_sparse(dcell, ω; condensation = condensation)
        modes = PeriodicStructures.alvaro_modes_from_blocks(dcell, ω, DLL, DLR, DRL, DRR;
                    nev = nev, phi = π / 2, partial_solver = partial_solver)
        fwd = [m for m in modes if abs(ComplexF64(m.lambda)) < 1]
        bwd = [m for m in modes if abs(ComplexF64(m.lambda)) > 1]
        (isempty(fwd) || isempty(bwd)) && continue
        Qp = reduce(hcat, [ComplexF64.(m.qL) for m in fwd]); λp = [ComplexF64(m.lambda) for m in fwd]
        Qm = reduce(hcat, [ComplexF64.(m.qL) for m in bwd]); λm = [ComplexF64(m.lambda) for m in bwd]
        Fp = DLL * Qp .+ (DLR * Qp) .* reshape(λp, 1, :)   # force wavemodes Φ_f⁺ = (DLL+λDLR)q
        Fm = DLL * Qm .+ (DLR * Qm) .* reshape(λm, 1, :)
        Rr = -(Qm \ Qp)                                     # clamped-right reflection (LS, n×n)
        Pp = Diagonal(λp .^ ncells)                        # forward over n cells (|.|<1)
        Pm = Diagonal(λm .^ (-ncells))                     # backward over n cells (|.|<1)
        roundtrip = Pm * Rr * Pp                            # a⁺ → backward at left end
        Mdrv = Fp .+ Fm * roundtrip                        # driving-point force operator
        ap = Mdrv \ fc                                      # least squares
        cmn = Rr * Pp * ap                                  # c⁻ at right end
        qk = Qp * Diagonal(λp .^ kobs) * ap .+ Qm * Diagonal(λm .^ (kobs - ncells)) * cmn
        resp[i] = norm(qk[obs_idx])
    end
    return resp
end
