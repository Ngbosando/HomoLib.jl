using LinearAlgebra, SparseArrays, Serialization, Printf, Dates
using Gmsh: gmsh
using NearestNeighbors, StaticArrays
isdefined(@__MODULE__, :air_config) || include(joinpath(@__DIR__, "study_config.jl"))
isdefined(@__MODULE__, :with_gmsh) || include(joinpath(@__DIR__, "quarter_utils.jl"))
point(x, i) = SVector(x[i, 1], x[i, 2], x[i, 3])
key3(a, b, c) = Tuple(sort([a, b, c]))

function solid_surface(cfg = air_config())
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity", 1)
        gmsh.open(cfg.solid_mesh)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        xyz = permutedims(reshape(coords, 3, :))
        lookup = Dict(Int(t) => i for (i, t) in enumerate(tags))
        chunks = Matrix{Int}[]
        for (_, s) in gmsh.model.getEntities(2)
            tt, _, cc = gmsh.model.mesh.getElements(2, s)
            k = findfirst(==(9), tt)
            isnothing(k) && continue
            push!(chunks, map(t -> lookup[t], permutedims(reshape(Int.(cc[k]), 6, :))))
        end
        tri = isempty(chunks) ? zeros(Int, 0, 6) : reduce(vcat, chunks)
        fixed = Int[]
        for i in axes(xyz, 1)
            abs(xyz[i, 1]) < 1e-9 && push!(fixed, 3i - 2)
            abs(xyz[i, 3] + 0.0365) < 1e-9 && push!(fixed, 3i)
            if abs(xyz[i, 2] + 0.108) < 1e-9 || abs(xyz[i, 2] - 0.058) < 1e-9
                push!(fixed, 3i - 2)
                push!(fixed, 3i)
            end
        end
        free = setdiff(1:3size(xyz, 1), fixed)
        index = zeros(Int, 3size(xyz, 1))
        index[free] = 1:length(free)
        return (; xyz, tri, index)
    end
end

function assemble_air(mesh)
    x = mesh.xyz
    tets = mesh.tet
    N = size(x, 1)
    ne = size(tets, 1)
    pml = mesh.mode == "open"
    I = zeros(Int, 16ne)
    J = similar(I)
    hv = zeros(ComplexF64, 16ne)
    mv = similar(hv)
    m0 = zeros(16ne)
    ref = SMatrix{3,4}(-1.0, -1.0, -1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    mass = @SMatrix [2.0 1.0 1.0 1.0; 1.0 2.0 1.0 1.0; 1.0 1.0 2.0 1.0; 1.0 1.0 1.0 2.0]
    volume = 0.0
    minvol = Inf
    for e = 1:ne
        ids = view(tets, e, :)
        a, b, c, d = (point(x, n) for n in ids)
        jac = hcat(b - a, c - a, d - a)
        v = abs(det(jac)) / 6
        v > 1e-20 || error("Degenerate air tetrahedron $e")
        g = inv(jac)' * ref
        ctr = (a + b + c + d) / 4
        s = SVector(1.0 + 0im, 1.0 + 0im, 1.0 + 0im)
        if pml
            # Fixed polynomial coordinate stretch, exp(+i*omega*t).
            # The physical domain extends 80 mm from the specimen; PML is 100 mm.
            distances = (
                max(ctr[1] - 0.1467, 0.0),
                max(-0.188 - ctr[2], ctr[2] - 0.138, 0.0),
                max(-0.1685 - ctr[3], 0.0),
            )
            s = SVector(ntuple(k -> 1 - 6im * (distances[k] / 0.1)^2, 3))
        end
        ds = prod(s)
        he = v * (g' * Diagonal(ds ./ s .^ 2) * g)
        me = (v * ds / 20) * mass
        for j = 1:4, i = 1:4
            q = 16(e - 1) + 4(j - 1) + i
            I[q] = ids[i]
            J[q] = ids[j]
            hv[q] = he[i, j]
            mv[q] = me[i, j]
            m0[q] = v * mass[i, j] / 20
        end
        volume += v
        minvol = min(minvol, v)
    end
    H = sparse(I, J, hv, N, N)
    M = sparse(I, J, mv, N, N)
    M0 = sparse(I, J, m0, N, N)
    if !pml
        H = real.(H)
        M = M0
    end
    dir =
        pml ?
        findall(
            i ->
                abs(x[i, 1] - mesh.hi[1]) < 1e-8 ||
                    abs(x[i, 2] - mesh.lo[2]) < 1e-8 ||
                    abs(x[i, 2] - mesh.hi[2]) < 1e-8 ||
                    abs(x[i, 3] - mesh.lo[3]) < 1e-8,
            1:N,
        ) : Int[]
    keep = setdiff(1:N, dir)
    all(diag(M0) .> 0) || error("Unused air nodes")
    norm(H - transpose(H), Inf) < 1e-8 || error("Asymmetric air stiffness")
    note(
        "Air FE: $N nodes, $ne tets, volume=$volume m^3, min tetra volume=$minvol, outer pressure constraints=$(length(dir))",
    )
    return (; H = H[keep, keep], M = M[keep, keep], M0 = M0[keep, keep], keep, volume)
end

"""Trace normale Tri6 ; parcours par colonnes, adapté au stockage Julia."""
function normal_trace(Q, index, tri, k, normal)
    ns = size(Q, 2)
    values = zeros(6, ns)
    for z = 1:ns, r = 1:6, d = 1:3
        idx = index[3tri[k, r]-3+d]
        iszero(idx) && continue
        values[r, z] += normal[d] * Q[idx, z]
    end
    return values
end

function interface_coupling(mesh, solid, Q)
    sx = solid.xyz
    st = solid.tri
    ns = size(Q, 2)
    nt = size(st, 1)
    size(Q, 1) == maximum(solid.index) || error("Structural basis/mesh/constraints mismatch")
    A = Vector{SVector{3,Float64}}(undef, nt)
    U = similar(A)
    V = similar(A)
    normal = similar(A)
    gi = zeros(nt, 3)
    centers = zeros(3, nt)
    for j = 1:nt
        a, b, c = (point(sx, st[j, k]) for k = 1:3)
        u = b - a
        v = c - a
        nn = cross(u, v)
        A[j] = a
        U[j] = u
        V[j] = v
        normal[j] = nn / norm(nn)
        uu = dot(u, u)
        vv = dot(v, v)
        uv = dot(u, v)
        den = uu * vv - uv^2
        gi[j, 1] = vv / den
        gi[j, 2] = -uv / den
        gi[j, 3] = uu / den
        @views centers[:, j] .= (a + b + c) / 3
    end
    tree = KDTree(centers)
    function locate(p)
        for count in (16, 64, 256)
            nearby, _ = knn(tree, p, min(count, nt), true)
            for k in nearby
                d = p - A[k]
                abs(dot(d, normal[k])) < 1e-8 || continue
                du = dot(d, U[k])
                dv = dot(d, V[k])
                b = gi[k, 1] * du + gi[k, 2] * dv
                c = gi[k, 2] * du + gi[k, 3] * dv
                a = 1 - b - c
                min(a, b, c) >= -2e-7 && max(a, b, c) <= 1 + 2e-7 && return k, SVector(a, b, c), 0.0
            end
        end
        # Independently meshed curved CAD surfaces have different planar facets.
        # Use the closest point on the structural facet; bound the mismatch.
        nearby, _ = knn(tree, p, min(256, nt), true)
        bestdist = Inf
        bestk = 0
        bestbary = SVector(0.0, 0.0, 0.0)
        for k in nearby
            d = p - A[k]
            du = dot(d, U[k])
            dv = dot(d, V[k])
            b = gi[k, 1] * du + gi[k, 2] * dv
            c = gi[k, 2] * du + gi[k, 3] * dv
            a = 1 - b - c
            if min(a, b, c) >= 0
                candidate = SVector(a, b, c)
                distance = abs(dot(d, normal[k]))
                if distance < bestdist
                    bestdist = distance
                    bestk = k
                    bestbary = candidate
                end
            else
                for (origin, edge, start, stop) in (
                    (A[k], U[k], SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0)),
                    (A[k], V[k], SVector(1.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0)),
                    (A[k] + U[k], V[k] - U[k], SVector(0.0, 1.0, 0.0), SVector(0.0, 0.0, 1.0)),
                )
                    t = clamp(dot(p - origin, edge) / dot(edge, edge), 0.0, 1.0)
                    distance = norm(p - origin - t * edge)
                    if distance < bestdist
                        bestdist = distance
                        bestk = k
                        bestbary = (1 - t) * start + t * stop
                    end
                end
            end
        end
        # The minimum channel/beam width is 2.5 mm. This bound remains below
        # half that separation, preventing a transfer to the opposite wall.
        limit = 0.00075
        bestdist <= limit || error("Air/solid projection exceeds 0.75 mm at $p: $bestdist m")
        return bestk, bestbary, bestdist
    end
    x = mesh.xyz
    tri = mesh.tri
    opp = zeros(Int, size(tri, 1))
    faces = Dict(key3(tri[j, 1], tri[j, 2], tri[j, 3]) => j for j in axes(tri, 1))
    for t in eachrow(mesh.tet)
        for (a, b, c, d) in ((1, 2, 3, 4), (1, 2, 4, 3), (1, 3, 4, 2), (2, 3, 4, 1))
            j = get(faces, key3(t[a], t[b], t[c]), 0)
            j > 0 && (opp[j] = t[d])
        end
    end
    all(opp .> 0) || error("Unattached acoustic boundary triangle")
    # Six-point, positive triangle quadrature (degree four).
    quadrature = Tuple{SVector{3,Float64},Float64}[]
    for (a, b, w) in (
        (0.445948490915965, 0.108103018168070, 0.223381589678011),
        (0.091576213509771, 0.816847572980459, 0.109951743655322),
    )
        for l in (SVector(a, a, b), SVector(a, b, a), SVector(b, a, a))
            push!(quadrature, (l, w))
        end
    end
    C = zeros(ns, size(x, 1))
    matched = 0
    area = 0.0
    skipped = 0
    projected = 0
    max_projection = 0.0
    trace = zeros(ns)
    cache = Dict{Int,Matrix{Float64}}()
    for j in axes(tri, 1)
        ids = view(tri, j, :)
        a, b, c = (point(x, i) for i in ids)
        pts = (a, b, c)
        symmetry = all(p -> abs(p[1]) < 1e-8, pts) || all(p -> abs(p[3] + 0.0365) < 1e-8, pts)
        external = if mesh.mode == "closed"
            all(p -> abs(p[1] - mesh.hi[1]) < 1e-8, pts) ||
                all(p -> abs(p[3] - mesh.lo[3]) < 1e-8, pts)
        else
            all(p -> abs(p[1] - mesh.hi[1]) < 1e-8, pts) ||
                all(p -> abs(p[2] - mesh.lo[2]) < 1e-8, pts) ||
                all(p -> abs(p[2] - mesh.hi[2]) < 1e-8, pts) ||
                all(p -> abs(p[3] - mesh.lo[3]) < 1e-8, pts)
        end
        if symmetry || external
            skipped += 1
            continue
        end
        nn = cross(b - a, c - a)
        ar = norm(nn) / 2
        nf = nn / norm(nn)
        dot(nf, point(x, opp[j]) - (a + b + c) / 3) > 0 && (nf = -nf)
        nsurf = -nf # outward solid normal, opposite to outward fluid normal
        empty!(cache)
        for (l, w) in quadrature
            p = l[1] * a + l[2] * b + l[3] * c
            k, bary, projection = locate(p)
            projection > 0 && (projected += 1; max_projection = max(max_projection, projection))
            nodal = get(cache, k, nothing)
            if isnothing(nodal)
                nodal = normal_trace(Q, solid.index, st, k, nsurf)
                cache[k] = nodal
            end
            aa, bb, cc = bary
            shape = SVector(
                aa * (2aa - 1),
                bb * (2bb - 1),
                cc * (2cc - 1),
                4aa * bb,
                4bb * cc,
                4cc * aa,
            )
            mul!(trace, adjoint(nodal), shape)
            for r = 1:3
                coeff = ar * w * l[r]
                @views C[:, ids[r]] .+= coeff .* trace
            end
        end
        matched += 1
        area += ar
        j % 5000 == 0 && note("Matched interface triangles $j/$(size(tri,1))")
    end
    balance = abs(sum(view(C, 1, :))) / max(norm(view(C, 1, :)), eps())
    balance < 1e-6 || error("Uniform pressure/rigid translation flux balance failed: $balance")
    note(
        "FSI interface: $matched triangles matched, area=$area m^2, $skipped wall/symmetry triangles, rigid flux balance=$balance; $projected projected quadrature points; maximum projection=$(max_projection*1000) mm",
    )
    C
end

# Le couplage est projeté directement dans la base du solide : on ne
# construit pas un grand bloc couplé contenant tous les DDL de déplacement.
function prepare_air(mode, cfg = air_config())
    mode in ("closed", "open") || throw(ArgumentError("Expected closed/open"))
    dir = joinpath(cfg.cache_root, "air_" * mode)
    mesh = deserialize(joinpath(dir, "mesh.jls"))
    solid = solid_surface(cfg)
    q = deserialize(joinpath(cfg.solid_result, "basis.jls"))
    size(solid.xyz, 1) == q.nodes == cfg.solid_nodes || error("Wrong refinement mesh")
    C = interface_coupling(mesh, solid, q.Q)
    q = nothing
    solid = nothing
    GC.gc()
    a = assemble_air(mesh)
    C = C[:, a.keep]
    checkpoint(joinpath(dir, "assembled.jls"), (; a..., C))
    note("AIR ASSEMBLY SAVED $mode")
end

function coupled_rows_dense(
    r,
    H,
    M,
    C;
    frequencies = 20.0:5.0:2000.0,
    loss_factor = 0.1,
    rho_air = 1.2043,
    c_air = 343.2,
)
    ns = size(r.Kr, 1)
    nf = size(H, 1)
    rows = NTuple{7,Float64}[]
    for hz in frequencies
        w = 2pi * hz
        Ds = (1 + loss_factor * im) * r.Kr - w^2 * r.Mr
        Af = H - (w / c_air)^2 * M
        coupling = sqrt(rho_air) * w * C
        D = [Ds coupling; coupling' Af]
        rhs = vcat(r.fr, zeros(nf))
        scale = 1 ./ sqrt.(max.(abs.(diag(D)), 1e-15))
        D .*= scale
        D .*= transpose(scale)
        z = scale .* (D \ (scale .* rhs))
        q = view(z, 1:ns)
        ai = -w^2 * sum(r.cir .* q)
        ao = -w^2 * sum(r.cor .* q)
        tf = ao / ai
        all(isfinite, (ai, ao, tf)) || error("Nonfinite FSI transfer $hz Hz")
        push!(
            rows,
            (hz, real(ai), imag(ai), real(ao), imag(ao), 20log10(abs(tf)), rad2deg(angle(tf))),
        )
    end
    rows
end

# Après réduction acoustique, éliminer les pressions par complément de Schur.
# Les résolutions finales gardent seulement les coordonnées du solide.
# Le résultat est vérifié contre le système réduit couplé avant utilisation.
function coupled_rows(
    r,
    H,
    M,
    C;
    frequencies = 20.0:5.0:2000.0,
    loss_factor = 0.1,
    rho_air = 1.2043,
    c_air = 343.2,
)
    # Eliminate the reduced pressure unknowns spectrally. The final frequency
    # solves then have only the 96 structural coordinates. Verify against the
    # original coupled block system at five frequencies before using it.
    real_symmetric = eltype(H) <: Real && eltype(M) <: Real
    e = real_symmetric ? eigen(Symmetric((H + H') / 2), Symmetric((M + M') / 2)) : eigen(H, M)
    if !all(isfinite, e.values) || (!real_symmetric && cond(e.vectors) > 1e8)
        note("Acoustic spectral elimination ill-conditioned; using direct coupled solves")
        return coupled_rows_dense(r, H, M, C; frequencies, loss_factor, rho_air, c_air)
    end
    left = C * e.vectors
    right = real_symmetric ? left' : e.vectors \ (M \ C')
    function direct(hz)
        w = 2pi * hz
        coupling = sqrt(rho_air) * w * C
        D = [(1+loss_factor*im)*r.Kr-w^2*r.Mr coupling; coupling' H-(w/c_air)^2*M]
        s = 1 ./ sqrt.(max.(abs.(diag(D)), 1e-15))
        D .*= s
        D .*= transpose(s)
        z = s .* (D \ (s .* vcat(r.fr, zeros(size(H, 1)))))
        z[1:length(r.fr)]
    end
    spectral_scale = max(1.0, maximum(abs, e.values))
    function condensed(hz)
        w = 2pi * hz
        den = e.values .- (w / c_air)^2
        minimum(abs.(den)) < 1e-10 * spectral_scale && return direct(hz)
        D =
            (1 + loss_factor * im) * r.Kr - w^2 * r.Mr -
            rho_air * w^2 * (left .* transpose(1 ./ den)) * right
        s = 1 ./ sqrt.(max.(abs.(diag(D)), 1e-15))
        D .*= s
        D .*= transpose(s)
        s .* (D \ (s .* r.fr))
    end
    worst = 0.0
    for hz in (20.0, 375.0, 1000.0, 1475.0, 2000.0)
        q = condensed(hz)
        truth = direct(hz)
        worst = max(worst, norm(q - truth) / max(norm(truth), eps()))
    end
    if worst > 1e-6
        note("Acoustic spectral check error=$worst; using direct coupled solves")
        return coupled_rows_dense(r, H, M, C; frequencies, loss_factor, rho_air, c_air)
    end
    note("Acoustic Schur elimination checked against coupled solves: max relative error=$worst")
    rows = NTuple{7,Float64}[]
    for hz in frequencies
        w = 2pi * hz
        q = condensed(hz)
        ai = -w^2 * sum(r.cir .* q)
        ao = -w^2 * sum(r.cor .* q)
        tf = ao / ai
        all(isfinite, (ai, ao, tf)) || error("Nonfinite condensed FSI transfer $hz Hz")
        push!(
            rows,
            (hz, real(ai), imag(ai), real(ao), imag(ao), 20log10(abs(tf)), rad2deg(angle(tf))),
        )
    end
    rows
end

"""Charger un cas puis franchir une barrière de fonction après deserialize."""
function solve_air(mode, cfg = air_config())
    BLAS.set_num_threads(cfg.blas_threads)
    mode in ("closed", "open") || throw(ArgumentError("Expected closed/open"))
    dir = joinpath(cfg.cache_root, "air_" * mode)
    a = deserialize(joinpath(dir, "assembled.jls"))
    r = deserialize(joinpath(cfg.solid_result, "reduced.jls"))
    out = joinpath(cfg.result_root, "air_" * mode)
    mkpath(out)
    return solve_air_reduced(a, r, mode, cfg, dir, out)
end

function solve_air_reduced(a, r, mode, cfg, dir, out)
    size(a.C, 1) == size(r.Kr, 1) || error("FSI solid basis mismatch")
    n = size(a.H, 1)
    shift = (2pi * 100 / cfg.c_air)^2
    F = mode == "closed" ? cholesky(Symmetric(real.(a.H) + shift * a.M0)) : lu(a.H + shift * a.M)
    T = mode == "closed" ? Float64 : ComplexF64
    V = zeros(T, n, 0)
    MV = similar(V)
    previous = nothing
    stable = 0
    start = 1
    centers = (350.0, 900.0, 1500.0, 2000.0, 600.0, 1200.0, 1750.0, 200.0, 450.0, 1100.0, 1850.0)
    strategy = mode == "open" ? :multishift_ports_v1 : :block_inverse_v1
    signature = (;
        strategy,
        air_assembly = mtime(joinpath(dir, "assembled.jls")),
        solid_reduced = mtime(joinpath(cfg.solid_result, "reduced.jls")),
    )
    # Reprise de la base déjà calculée, uniquement si les assemblages et le
    # modèle solide portent la même signature : ne pas reprendre un autre cas.
    parameters = (;
        rho_air = cfg.rho_air,
        c_air = cfg.c_air,
        loss_factor = cfg.loss_factor,
        frequencies = collect(cfg.frequencies),
    )
    legacy_parameters = (;
        rho_air = 1.2043,
        c_air = 343.2,
        loss_factor = 0.1,
        frequencies = collect(20.0:5.0:2000.0),
    )
    statefile = joinpath(dir, "acoustic_iteration.jls")
    if isfile(statefile)
        saved = deserialize(statefile)
        saved.signature == signature || error("Acoustic checkpoint signature mismatch")
        old_parameters = hasproperty(saved, :parameters) ? saved.parameters : legacy_parameters
        old_parameters == parameters ||
            error("Acoustic parameters changed: use a new cache directory")
        V = saved.V
        MV = a.M0 * V
        previous = saved.previous
        stable = saved.stable
        start = saved.iteration + 1
        if mode == "open"
            center = centers[mod1(saved.iteration, length(centers))]
            F = lu!(F, a.H - (2pi * center / cfg.c_air)^2 * a.M)
            W = F \ Matrix(transpose(a.C))
        else
            W = F \ (a.M * view(V, :, size(V, 2)-saved.rank+1:size(V, 2)))
        end
        note("Resuming $mode acoustic subspace: $(size(V,2)) coordinates, iteration $start")
        saved = nothing
        GC.gc()
    else
        W = F \ Matrix(transpose(a.C))
        mode == "closed" && (W = hcat(ones(n), W))
    end
    for iteration = start:cfg.max_blocks
        for pass = 1:2
            isempty(V) || (W -= V * (MV' * W))
        end
        s = svd(W; full = false)
        rank = count(>(maximum(s.S) * 1e-9), s.S)
        rank > 0 || error("Acoustic basis stagnated")
        B = s.U[:, 1:rank]
        MB = a.M0 * B
        # Small singular directions can amplify roundoff left in the old
        # subspace. Reorthogonalize AFTER the rank-revealing SVD as well.
        for pass = 1:2
            if !isempty(V)
                coeff = V' * MB
                B -= V * coeff
                MB -= MV * coeff
            end
        end
        G = cholesky(Hermitian(B' * MB)).U
        B = B / G
        MB = MB / G
        V = hcat(V, B)
        MV = hcat(MV, MB)
        B = nothing
        MB = nothing
        s = nothing
        W = nothing
        GC.gc()
        orth = opnorm(V' * MV - I, Inf)
        if orth > 1e-8
            correction = cholesky(Hermitian(V' * MV)).U
            rdiv!(V, correction)
            rdiv!(MV, correction)
            orth = opnorm(V' * MV - I, Inf)
            note("Corrected acoustic mass orthogonality: $orth")
        end
        orth < 1e-5 || error("Acoustic mass orthogonality failed: $orth")
        # Projeter par petits blocs pour limiter les temporaires de pression.
        Hr = project_operator(a.H, V; block = cfg.projection_block)
        Mr = project_operator(a.M, V; block = cfg.projection_block)
        Cr = a.C * V
        note("Coupled solve $mode: $(size(V,2)) acoustic + $(size(r.Kr,1)) solid coordinates")
        rows = coupled_rows(
            r,
            Hr,
            Mr,
            Cr;
            frequencies = cfg.frequencies,
            loss_factor = cfg.loss_factor,
            rho_air = cfg.rho_air,
            c_air = cfg.c_air,
        )
        change =
            isnothing(previous) ? Inf :
            maximum(abs(rows[j][6] - previous[j][6]) for j in eachindex(rows))
        file = joinpath(out, "transfer_air$(size(V,2)).csv")
        open(file * ".tmp", "w") do io
            println(io, "frequency_Hz,ain_real,ain_imag,aout_real,aout_imag,TF_dB,phase_deg")
            for row in rows
                println(io, join(row, ','))
            end
        end
        mv(file * ".tmp", file; force = true)
        cp(file, joinpath(out, "transfer.csv"); force = true)
        open(joinpath(out, "metadata.txt"), "w") do io
            println(
                io,
                "solid_nodes=$(cfg.solid_nodes)\nair_pressure_dofs=$n\nsolid_reduced_dofs=$(size(r.Kr,1))\nair_reduced_dofs=$(size(V,2))\nair_case=$mode\nrho_air=$(cfg.rho_air)\nc_air=$(cfg.c_air)\nprevious_basis_max_change_dB=$change\nstatus=mesh convergence study; exterior-domain convergence not established\nupdated=$(now())",
            )
        end
        checkpoint(joinpath(out, "reduced_fsi.jls"), (; Hr, Mr, Cr, change, iteration))
        note("AIR TRANSMISSION SAVED $mode: change=$change dB")
        previous = rows
        stable = change < cfg.convergence_db ? stable + 1 : 0
        checkpoint(statefile, (; signature, parameters, V, previous, stable, iteration, rank))
        if stable >= cfg.stable_checks
            write(
                joinpath(out, "basis_converged.txt"),
                "$(cfg.stable_checks) consecutive enrichments below $(cfg.convergence_db) dB on $(length(cfg.frequencies)) frequencies. Last change=$change dB.\n",
            )
            note("AIR TRANSFER BASIS STABLE $mode")
            return (; rows, Hr, Mr, Cr, change, iteration)
        end
        if mode == "open"
            center = centers[mod1(iteration, length(centers))]
            note("Acoustic expansion around $center Hz")
            F = lu!(F, a.H - (2pi * center / cfg.c_air)^2 * a.M)
            W = F \ Matrix(transpose(a.C))
        else
            W = F \ (a.M * view(V, :, size(V, 2)-rank+1:size(V, 2)))
        end
    end
    error("Acoustic reduction not yet stable; preliminary curves saved")
end

function air_main(args = ARGS)
    stage, mode = args
    cfg = air_config_from_env()
    BLAS.set_num_threads(cfg.blas_threads)
    stage == "prepare" ? prepare_air(mode, cfg) :
    stage == "solve" ? solve_air(mode, cfg) : throw(ArgumentError("Unknown stage"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    air_main()
end
