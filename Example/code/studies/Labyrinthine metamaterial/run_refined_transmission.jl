using LinearAlgebra, SparseArrays, Serialization, Printf, Dates
using Gmsh: gmsh
using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF
import HomoLib
isdefined(@__MODULE__, :solid_config) || include(joinpath(@__DIR__, "study_config.jl"))
isdefined(@__MODULE__, :with_gmsh) || include(joinpath(@__DIR__, "quarter_utils.jl"))
isdefined(@__MODULE__, :RefinedSolveWorkspace) || include(joinpath(@__DIR__, "refined_factor.jl"))
isdefined(@__MODULE__, :nodal_dissection) || include(joinpath(@__DIR__, "nodal_dissection.jl"))

function read_existing_mesh(cfg = solid_config())
    return with_gmsh(gmsh) do
        gmsh.open(cfg.mesh_file)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        nodes = permutedims(reshape(coords, 3, :))
        lookup = Dict(Int(t) => i for (i, t) in enumerate(tags))
        cfg.min_nodes <= length(tags) <= cfg.max_nodes ||
            error("Node count outside requested range")
        types, _, connect = gmsh.model.mesh.getElements(3)
        k = only(findall(==(11), types))
        raw = permutedims(reshape(Int.(connect[k]), 10, :))
        _, _, _, _, refs, _ = gmsh.model.mesh.getElementProperties(11)
        xyz = permutedims(reshape(refs, 3, :))
        perm = Int[]
        for (_, b, c, d) in HomoLib._tet_nodes(Val(2))
            push!(perm, only(findall(i -> norm(xyz[i, :] - [b, c, d] / 2) < 1e-10, axes(xyz, 1))))
        end
        elements = map(t -> lookup[t], raw[:, perm])
        function weights(y)
            w = zeros(length(tags))
            for (_, t) in gmsh.model.getEntities(2)
                tt, _, cc = gmsh.model.mesh.getElements(2, t)
                kk = findfirst(==(9), tt)
                isnothing(kk) && continue
                for f in eachcol(reshape(Int.(cc[kk]), 6, :))
                    ids = [lookup[n] for n in f]
                    all(n -> abs(nodes[n, 2] - y) < 1e-9, ids) || continue
                    a, b, c = (nodes[ids[j], :] for j = 1:3)
                    area = norm(cross(b - a, c - a)) / 2
                    for n in ids[4:6]
                        w[n] += area / 3
                    end
                end
            end
            isapprox(sum(w), 0.0667 * 0.052; rtol = 1e-8) || error("Incorrect face area")
            w
        end
        win = weights(-0.108)
        wout = weights(0.058)
        fixed = Int[]
        for n in axes(nodes, 1)
            abs(nodes[n, 1]) < 1e-9 && push!(fixed, 3n - 2)
            abs(nodes[n, 3] + 0.0365) < 1e-9 && push!(fixed, 3n)
            if abs(nodes[n, 2] + 0.108) < 1e-9 || abs(nodes[n, 2] - 0.058) < 1e-9
                push!(fixed, 3n - 2)
                push!(fixed, 3n)
            end
        end
        return (; nodes, elements, win, wout, fixed, area = sum(win))
    end
end

function assemble_quarter(mesh, cfg = solid_config())
    BLAS.set_num_threads(cfg.blas_threads)
    mkpath(cfg.cache_dir)
    nodes = mesh.nodes
    el = mesh.elements
    nd = 3size(nodes, 1)
    free = setdiff(1:nd, mesh.fixed)
    nf = length(free)
    freeindex = zeros(Int, nd)
    freeindex[free] = 1:nf
    # Accélération 1 : assembler de petits blocs, puis fusionner des blocs
    # de tailles comparables (arbre binaire). L'ancien K += bloc global
    # recopiait les matrices de plus en plus grandes et saturait la RAM.
    # Ne conserver que le triangle supérieur : Symmetric reconstitue l'action
    # complète sans stocker deux fois les mêmes coefficients physiques.
    parts = Dict{Int,Tuple{SparseMatrixCSC{Float64,Int},SparseMatrixCSC{Float64,Int}}}()
    mat = ElasticMaterial(3; E = cfg.E, ν = cfg.nu, ρ = cfg.density)
    function chunk(rows)
        used = sort!(unique(vec(el[rows, :])))
        lookup = Dict(n => i for (i, n) in enumerate(used))
        localel = map(n -> lookup[n], el[rows, :])
        xyz = nodes[used, :]
        geom = precompute_geometric_data(:Tet10, 5, 3, localel, xyz, mat)
        all(j -> j[1] > 0, geom.jacobian_transformation_data) || error("Invalid Jacobian")
        asm = assemble_KMF(localel, xyz, mat, 3, geom; compute_mass = :consistent)
        dofs = freeindex[[3(n - 1) + d for n in used for d = 1:3]]
        function upper_free(A)
            dropzeros!(A)
            i, j, v = findnz(A)
            ii = dofs[i]
            jj = dofs[j]
            mask = (ii .> 0) .& (jj .> 0) .& (ii .<= jj)
            sparse(ii[mask], jj[mask], v[mask], nf, nf)
        end
        return upper_free(asm.K), upper_free(asm.M)
    end
    for first = 1:cfg.assembly_chunk:size(el, 1)
        rows = first:min(first + cfg.assembly_chunk - 1, size(el, 1))
        Kc, Mc = chunk(rows)
        level = 0
        while haskey(parts, level)
            Ka, Ma = pop!(parts, level)
            Kc = Ka + Kc
            Mc = Ma + Mc
            Ka = nothing
            Ma = nothing
            level += 1
        end
        parts[level] = (Kc, Mc)
        Kc = nothing
        Mc = nothing
        if first == 1 || first % 15000 == 1 || last(rows) == size(el, 1)
            note("Assembly $(last(rows))/$(size(el,1))")
            GC.gc()
        end
    end
    K = spzeros(nf, nf)
    M = spzeros(nf, nf)
    for level in sort!(collect(keys(parts)))
        Ka, Ma = pop!(parts, level)
        K += Ka
        M += Ma
        Ka = nothing
        Ma = nothing
        GC.gc()
    end
    all(diag(M) .> 0) || error("Nonpositive assembled mass")
    rigid_free = Float64.(mod1.(free, 3) .== 2)
    corners = findall(t -> maximum(t) == 2, HomoLib._tet_nodes(Val(2)))
    length(corners) == 4 || error("Tet10 vertex ordering mismatch")
    expected_mass =
        cfg.density *
        sum(abs(tetrahedron_volume(nodes, (e[corners[k]] for k = 1:4)...)) for e in eachrow(el))
    actual_mass = dot(rigid_free, Symmetric(M, :U) * rigid_free)
    isapprox(actual_mass, expected_mass; rtol = 1e-9) ||
        error("Assembled mass disagrees with mesh volume: $actual_mass / $expected_mass")
    note("Upper-triangle assembly: mass in rigid Y translation=$actual_mass kg")
    f = zeros(nd)
    ci = zeros(nd)
    co = zeros(nd)
    rigid = zeros(nd)
    f[2:3:end] = mesh.win
    ci[2:3:end] = mesh.win / mesh.area
    co[2:3:end] = mesh.wout / mesh.area
    rigid[2:3:end] .= 1
    checkpoint(joinpath(cfg.cache_dir, "K.jls"), K)
    K = nothing
    GC.gc()
    checkpoint(joinpath(cfg.cache_dir, "M.jls"), M)
    M = nothing
    GC.gc()
    ordering = nodal_dissection(el, size(nodes, 1), free)
    checkpoint(joinpath(cfg.cache_dir, "permutation.jls"), ordering)
    tangential_free = findall(
        d ->
            mod1(d, 3) != 2 && (
                abs(nodes[cld(d, 3), 2] + 0.108) < 1e-9 || abs(nodes[cld(d, 3), 2] - 0.058) < 1e-9
            ),
        free,
    )
    checkpoint(
        joinpath(cfg.cache_dir, "operators.jls"),
        (;
            f = f[free],
            ci = ci[free],
            co = co[free],
            rigid = rigid[free],
            nodes = size(nodes, 1),
            elements = size(el, 1),
            tangential_free,
            upper_storage = true,
        ),
    )
end

"""Transmission du modèle réduit, sans lecture/écriture ni variable globale."""
function response(Kr, Mr, fr, cir, cor; frequencies = 20.0:5.0:2000.0, loss_factor = 0.1)
    rows = Vector{NTuple{7,Float64}}(undef, length(frequencies))
    for (i, hz) in enumerate(frequencies)
        w = 2pi * hz
        q = ((1 + loss_factor * im) * Kr - w^2 * Mr) \ fr
        ai = -w^2 * sum(cir .* q)
        ao = -w^2 * sum(cor .* q)
        tf = ao / ai
        all(isfinite, (ai, ao, tf)) || error("Nonfinite response")
        rows[i] = (hz, real(ai), imag(ai), real(ao), imag(ao), 20log10(abs(tf)), rad2deg(angle(tf)))
    end
    rows
end

function export_response(rows, n, change, cfg; nodes)
    path = joinpath(cfg.result_dir, "transfer_n$(n).csv")
    open(path * ".tmp", "w") do io
        println(io, "frequency_Hz,ain_real,ain_imag,aout_real,aout_imag,TF_dB,phase_deg")
        for row in rows
            println(io, join(row, ','))
        end
    end
    mv(path * ".tmp", path; force = true)
    cp(path, joinpath(cfg.result_dir, "transfer.csv"); force = true)
    open(joinpath(cfg.result_dir, "metadata.txt"), "w") do io
        println(
            io,
            "nodes=$nodes\nreduced_dofs=$n\nmethod=load-dependent rational Krylov (not modal GBMS)\nshift_Hz=$(cfg.shift_hz)\nfactor_precision=Float32 with Float64 iterative refinement\ninverse_relative_tolerance=$(cfg.inverse_tolerance)\nloss_factor=$(cfg.loss_factor)\nfrequency_Hz=$(cfg.frequencies)\nprevious_basis_max_change_dB=$change\nplate_boundary=$(cfg.plate_boundary)\nstatus=preliminary; mesh convergence not established\nupdated=$(now())",
        )
    end
    note("TRANSMISSION SAVED: $n vectors, change=$change dB; $path")
end

function enrich_projection(A, V, previous; block = 8)
    n = size(V, 2)
    old = size(previous, 1)
    old <= n || error("Projection cannot shrink")
    R = zeros(n, n)
    R[1:old, 1:old] = previous
    # Q ne change pas dans ses anciennes colonnes : leur projection est
    # réutilisable. Calculer seulement les colonnes ajoutées, puis utiliser
    # la symétrie pour le bloc croisé. Évite de recalculer K*Q à chaque contrôle.
    for c = old+1:block:n
        j = c:min(c + block - 1, n)
        R[:, j] = V' * (A * view(V, :, j))
    end
    R[old+1:n, 1:old] = transpose(R[1:old, old+1:n])
    (R + R') / 2
end

"""Lire un opérateur enregistré et rendre son type connu du compilateur."""
function load_upper(cache_dir, name, upper_storage)
    # Conversion sans copie si le type du cache est déjà correct.
    A = convert(SparseMatrixCSC{Float64,Int}, deserialize(joinpath(cache_dir, name)))
    B = upper_storage ? A : triu(A)
    return Symmetric(B, :U)
end

"""
    solve_quarter(cfg=solid_config())

Calculer la transmission du cas cfg ; les entrées sont explicites pour
comparer des cas dans le même REPL. Les lanceurs CLI utilisent l'adaptateur ENV.
"""
function solve_quarter(cfg = solid_config())
    BLAS.set_num_threads(cfg.blas_threads)
    mkpath(cfg.result_dir)
    shift = (2pi * cfg.shift_hz)^2
    d = deserialize(joinpath(cfg.cache_dir, "operators.jls"))
    upper_storage = hasproperty(d, :upper_storage) && d.upper_storage
    K = load_upper(cfg.cache_dir, "K.jls", upper_storage)
    M = load_upper(cfg.cache_dir, "M.jls", upper_storage)
    upper = SparseMatrixCSC{Float64,Int32}(triu(K + shift * M))
    K = nothing
    M = nothing
    GC.gc()
    permfile = joinpath(cfg.cache_dir, "permutation.jls")
    permutation = isfile(permfile) ? deserialize(permfile) : nothing
    # Une seule factorisation réelle est réutilisée pour toutes les directions.
    # Les 397 résolutions complexes finales portent seulement sur Kr et Mr.
    F = factor_refined!(upper; permutation, max_factor_bytes = cfg.factor_budget)
    upper = nothing
    GC.gc()
    M = load_upper(cfg.cache_dir, "M.jls", upper_storage)
    N = size(M, 1)
    limit = cfg.max_basis
    Q = Matrix{Float64}(undef, N, limit)
    # Accélération 3 : garder Q mais pas une seconde grande matrice M*Q.
    # Le produit M*v coûte moins cher que la pagination de cette copie en RAM.
    previous = nothing
    stable = 0
    Kr_previous = zeros(0, 0)
    Mr_previous = zeros(0, 0)
    # Réutiliser les grands vecteurs : ne pas allouer plusieurs buffers de
    # 1,4 million de composantes à chaque inversion et réorthogonalisation.
    ws = RefinedSolveWorkspace(N)
    v = zeros(N)
    mv = similar(v)
    rhs = similar(v)
    correction = similar(v)
    coeff = zeros(limit)
    for n = 1:limit
        if n == 1
            copyto!(v, d.rigid)
        else
            b = if n == 2
                d.f
            else
                mul!(rhs, M, view(Q, :, n - 1))
            end
            solve_refined!(v, F, b, ws; tol = cfg.inverse_tolerance, maxiter = cfg.inverse_maxiter)
        end
        mul!(mv, M, v)
        if n > 1
            for pass = 1:2
                old_basis = view(Q, :, 1:n-1)
                c = view(coeff, 1:n-1)
                mul!(c, adjoint(old_basis), mv)
                mul!(correction, old_basis, c)
                v .-= correction
                mul!(mv, M, v)
            end
        end
        scale = sqrt(dot(v, mv))
        isfinite(scale) && scale > 0 || error("Krylov breakdown at $n")
        @views Q[:, n] .= v ./ scale
        note("Response basis $n/$limit")
        # Les buffers sont réutilisés ; laisser le GC automatique travailler
        # pendant les itérations. Les GC explicites restent aux grosses phases.
        if n in (12, 24, 40, 60, 80, 96, 112, 128, 144, 160) || n == limit
            K = load_upper(cfg.cache_dir, "K.jls", upper_storage)
            V = view(Q, :, 1:n)
            Kr = enrich_projection(K, V, Kr_previous; block = cfg.projection_block)
            Mr = enrich_projection(M, V, Mr_previous; block = cfg.projection_block)
            Kr_previous = Kr
            Mr_previous = Mr
            K = nothing
            GC.gc()
            Kr = (Kr + Kr') / 2
            Mr = (Mr + Mr') / 2
            opnorm(Mr - I, Inf) < 1e-6 || error("Mass orthogonality failure")
            rows = response(
                Kr,
                Mr,
                V' * d.f,
                V' * d.ci,
                V' * d.co;
                frequencies = cfg.frequencies,
                loss_factor = cfg.loss_factor,
            )
            change =
                isnothing(previous) ? Inf :
                maximum(abs(rows[j][6] - previous[j][6]) for j in eachindex(rows))
            export_response(rows, n, change, cfg; nodes = d.nodes)
            checkpoint(
                joinpath(cfg.result_dir, "reduced.jls"),
                (;
                    Kr,
                    Mr,
                    fr = V' * d.f,
                    cir = V' * d.ci,
                    cor = V' * d.co,
                    n,
                    change,
                    loss_factor = cfg.loss_factor,
                    frequencies = collect(cfg.frequencies),
                ),
            )
            # Ce critère valide la réduction ; la convergence du MAILLAGE
            # se vérifie séparément en comparant plusieurs maillages.
            stable = change < cfg.convergence_db ? stable + 1 : 0
            previous = rows
            if (stable >= cfg.stable_checks || n == limit) && cfg.save_basis
                F = nothing
                K = nothing
                M = nothing
                GC.gc()
                saved_basis = n == limit ? Q : Matrix(V)
                checkpoint(
                    joinpath(cfg.result_dir, "basis.jls"),
                    (; Q = saved_basis, nodes = d.nodes, n),
                )
            end
            if stable >= cfg.stable_checks
                write(
                    joinpath(cfg.result_dir, "basis_converged.txt"),
                    "$(cfg.stable_checks) consecutive enrichments below $(cfg.convergence_db) dB; last=$change dB; $n structural coordinates.\n",
                )
                note("REFINED TRANSMISSION COMPLETE")
                return (; Kr, Mr, fr = V' * d.f, cir = V' * d.ci, cor = V' * d.co, rows, n, change)
            end
        end
    end
    error("Structural reduction has not converged; increase cfg.max_basis")
end

function solid_main(args = ARGS)
    stage = only(args)
    cfg = solid_config_from_env()
    BLAS.set_num_threads(cfg.blas_threads)
    if stage == "assemble"
        mesh = read_existing_mesh(cfg)
        note("Using $(size(mesh.nodes,1)) nodes, $(size(mesh.elements,1)) Tet10")
        assemble_quarter(mesh, cfg)
        note("ASSEMBLY SAVED")
    elseif stage == "solve"
        solve_quarter(cfg)
    else
        throw(ArgumentError("Expected assemble or solve"))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    solid_main()
end
