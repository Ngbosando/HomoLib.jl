using LinearAlgebra, SparseArrays, Dates

struct RefinedSolveWorkspace
    rhs::Vector{Float64}
    z::Vector{Float64}
    residual::Vector{Float64}
    single::Vector{Float32}
end

RefinedSolveWorkspace(n::Integer) =
    RefinedSolveWorkspace(zeros(n), zeros(n), zeros(n), zeros(Float32, n))

"""
    solve_refined!(dest, F, b, workspace; tol=1e-10, maxiter=10)

Inversion corrigée avec buffers réutilisés. dest et b peuvent être identiques.
Le workspace appartient à l'appelant et ne doit pas être partagé entre tâches.
"""
function solve_refined!(dest, F, b, ws::RefinedSolveWorkspace; tol = 1e-10, maxiter = 10)
    tol > 0 && maxiter >= 0 || throw(ArgumentError("Invalid iterative refinement controls"))
    # IMPORTANT : imposer Vector et non SparseVector. Avec Julia 1.12,
    # Symmetric(CSC)*SparseVector prenait ici un chemin presque quadratique.
    # diag(CSC) est creux : la conversion doit commencer dès le calcul de s.
    length(dest) == length(b) == length(ws.rhs) == length(F.s) ||
        throw(DimensionMismatch("Solve workspace"))
    @. ws.rhs = F.s * b
    den = norm(ws.rhs)
    iszero(den) && return fill!(dest, 0)
    ws.single .= ws.rhs
    copyto!(ws.z, F.fac \ ws.single)
    for iteration = 0:maxiter
        # Facteur Float32 pour la mémoire ; résidu/corrections vérifiés en
        # Float64. On refuse une inversion qui ne respecte pas la tolérance.
        mul!(ws.residual, F.A, ws.z)
        @. ws.residual = ws.rhs - ws.residual
        rel = norm(ws.residual) / den
        if rel < tol
            @. dest = F.s * ws.z
            return dest
        end
        iteration == maxiter && error("Mixed precision inverse did not converge: residual=$rel")
        ws.single .= ws.residual
        correction = F.fac \ ws.single
        ws.z .+= correction
    end
    error("Iterative refinement did not return a solution")
end

"""Version allouante pratique pour un appel isolé ; préférer ! dans une boucle."""
function solve_refined(F, b; kwargs...)
    dest = zeros(Float64, length(b))
    solve_refined!(dest, F, b, RefinedSolveWorkspace(length(b)); kwargs...)
end

"""
    factor_refined!(B; permutation=nothing, max_factor_bytes=3e9)

Normalise B sur place, puis construit une factorisation mixte réutilisable.
Le ! signale la mutation ; B doit être le triangle supérieur du décalage SPD.
"""
function factor_refined!(B; permutation = nothing, max_factor_bytes = 3.0e9)
    println("[$(now())] Mixed Cholesky start: $(size(B,1)) DOFs, $(nnz(B)) upper nonzeros")
    flush(stdout)
    s = 1 ./ sqrt.(Vector(diag(B)))
    all(isfinite, s) || error("Invalid scaled SPD diagonal")
    for j in axes(B, 2), k in nzrange(B, j)
        B.nzval[k] *= s[B.rowval[k]] * s[j]
    end
    dropzeros!(B)
    single = SparseMatrixCSC{Float32,Int32}(B)
    C = SparseArrays.CHOLMOD.Sparse(Symmetric(single, :U))
    single = nothing
    GC.gc()
    F = SparseArrays.CHOLMOD.@cholmod_param supernodal = 2 begin
        # METIS n'est pas toujours meilleur qu'AMD. Comparer le remplissage
        # et le coût symboliques AVANT d'allouer le grand facteur numérique.
        function candidate(factor, label)
            symbolic = unsafe_load(pointer(factor))
            bytes = sizeof(Float32) * Int(symbolic.xsize)
            flops = SparseArrays.CHOLMOD.getcommon(Int32)[].fl
            println(
                "Symbolic $label: numeric values=$(round(bytes/1024^3;digits=3)) GiB; estimated operations=$flops",
            )
            flush(stdout)
            (; factor, label, bytes, flops)
        end
        # Le premier élément donne un type concret au Vector, au lieu de Any[].
        choices =
            [candidate(SparseArrays.CHOLMOD.symbolic(C; nested_dissection = false), "AMD")]
        if !isnothing(permutation)
            push!(
                choices,
                candidate(
                    SparseArrays.CHOLMOD.symbolic(
                        C;
                        perm = permutation,
                        postorder = true,
                        userperm_only = true,
                    ),
                    "nodal METIS",
                ),
            )
        end
        allowed = filter(c -> c.bytes <= max_factor_bytes, choices)
        isempty(allowed) &&
            error("Predicted factor exceeds the RAM budget; matrices and mesh preserved")
        best = allowed[argmin([c.flops for c in allowed])]
        factor = best.factor
        println("Selected ordering: $(best.label)")
        flush(stdout)
        choices = nothing
        allowed = nothing
        best = nothing
        GC.gc()
        SparseArrays.CHOLMOD.cholesky!(factor, C; check = true)
    end
    println("[$(now())] Numeric factorization complete; checking corrected inverse")
    flush(stdout)
    C = nothing
    GC.gc()
    result = (; fac = F, s, A = Symmetric(B, :U))
    rhs = result.A * ones(size(B, 1))
    elapsed = @elapsed probe = solve_refined(result, rhs ./ s)
    residual = norm(result.A * (probe ./ s) - rhs) / norm(rhs)
    residual < 1e-9 || error("Factor verification failed: $residual")
    println(
        "Factor verification: residual=$residual, corrected solve=$(round(elapsed;digits=3)) seconds",
    )
    stats = unsafe_load(pointer(F))
    println(
        "[$(now())] Mixed Cholesky ready: factor bits=32, supernodal=$(stats.is_super), ordering=$(stats.ordering), numeric entries=$(stats.xsize)",
    )
    flush(stdout)
    C = nothing
    GC.gc()
    result
end

"""Version non mutante : garde B intact. Le solveur appelle ! pour éviter la copie."""
factor_refined(B; kwargs...) = factor_refined!(copy(B); kwargs...)
