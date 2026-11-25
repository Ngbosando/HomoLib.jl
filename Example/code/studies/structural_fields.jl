module StructuralFields

using LinearAlgebra, SparseArrays, Printf, Random, Serialization
using CairoMakie, GeometryBasics, WriteVTK

export elastic_modes, mass_participation, harmonic_solution, frequency_sweep,
       export_analysis, surface_triangles, stress_peak, tet_stresses,
       shell_stresses, nodal_dofs, canonical_cell, save_comparison, rigid_motions,
       sort_sparse_rows!, export_paraview_cache, phase_animation,
       instantaneous_equivalent_stress, displacement_display

nodal_dofs(nodes, stride) = [stride * (node - 1) + d for node in nodes for d in 1:stride]

function sort_sparse_rows!(A::SparseMatrixCSC)
    # Indexed lookup, matrix addition and LU require sorted CSC row indices.
    # Products in the current runtime can return valid values in jumbled order.
    rows, values = rowvals(A), nonzeros(A)
    for col in axes(A, 2)
        slots = nzrange(A, col)
        issorted(view(rows, slots)) && continue
        order = sortperm(view(rows, slots))
        rows[slots] = rows[slots][order]
        values[slots] = values[slots][order]
    end
    return A
end

function release_factor!(factor)
    finalize(factor.numeric)
    finalize(factor.symbolic)
    return nothing
end

function rigid_motions(nodes, stride)
    R = zeros(stride * size(nodes, 1), 6)
    center = vec(sum(nodes; dims=1) / size(nodes, 1))
    for (i, x) in enumerate(eachrow(nodes))
        b = stride * (i - 1)
        r = x - center
        R[b+1:b+3, 1:3] .= Matrix{Float64}(I, 3, 3)
        R[b+1:b+3, 4:6] .= [0 r[3] -r[2]; -r[3] 0 r[1]; r[2] -r[1] 0]
        stride == 6 && (R[b+4:b+6, 4:6] .= Matrix{Float64}(I, 3, 3))
    end
    return R
end

function canonical_cell(K, M, left, right, internal; pitch = 1.0)
    master = vcat(left, right)
    KII = K[internal, internal]
    return (K = K, M = M, dofL = left, dofR = right, dofI = internal,
            master = master, KMM = K[master, master], MMM = M[master, master],
            KMI = K[master, internal], KIM = K[internal, master], KII = KII,
            MMI = M[master, internal], MIM = M[internal, master], MII = M[internal, internal],
            KII_factor = isempty(internal) ? nothing : lu(KII), params = (L = pitch,))
end

# A block inverse iteration retains repeated eigenvalues (cyclic doublets and
# the rigid-body subspace). Only a small Rayleigh-Ritz problem is dense.
function elastic_modes(K, M; count = 6, rigid_cutoff_hz = 0.01,
                       shift_hz = 1.0, blocksize = 30, tolerance = 1e-6,
                       maxiter = 200, rigid_basis = nothing, rigid_mac_threshold = 0.95,
                       progress_every = 10)
    n = size(K, 1)
    p = min(n, max(count + 12, blocksize))
    t0 = time()
    sigma = (2pi * shift_hz)^2
    factor = lu(sparse(K + sigma * M))
    Q = randn(MersenneTwister(731), n, p)
    values = zeros(p)
    residual = fill(Inf, p)
    selected = Int[]
    rigid_projection = if rigid_basis === nothing
        zeros(0, n)
    else
        gram = cholesky(Symmetric(rigid_basis' * M * rigid_basis)).U
        (rigid_basis / gram)' * M
    end
    for iteration in 1:maxiter
        Q = factor \ (M * Q)
        # Euclidean QR before mass orthogonalization avoids loss of rank near
        # the free-free nullspace when elastic and rigid scales differ greatly.
        Q = Matrix(qr(Q).Q[:, 1:p])
        MQ = M * Q
        C = cholesky(Symmetric(Q' * MQ)).U
        Q = Q / C
        MQ = MQ / C
        KQ = K * Q
        ritz = eigen(Symmetric(Q' * KQ))
        Q = Q * ritz.vectors
        KQ = KQ * ritz.vectors
        MQ = MQ * ritz.vectors
        values = ritz.values
        any(values .< -(2pi * rigid_cutoff_hz)^2) &&
            error("Negative stiffness eigenvalue detected: $(minimum(values)).")
        rigid_fraction = vec(sum(abs2, rigid_projection * Q; dims = 1))
        rigid = findall(j -> values[j] <= (2pi * rigid_cutoff_hz)^2 ||
                            rigid_fraction[j] >= rigid_mac_threshold, eachindex(values))
        selected = setdiff(collect(eachindex(values)), rigid)
        length(selected) >= count || error("Only $(length(selected)) elastic directions in a block of $p; " *
            "$(length(rigid)) zero/quasi-rigid directions found. Inspect connectivity or increase blocksize.")
        selected = selected[1:count]
        for j in selected
            residual[j] = norm(KQ[:, j] - values[j] * MQ[:, j]) /
                          max(norm(KQ[:, j]), abs(values[j]) * norm(MQ[:, j]), eps())
        end
        if iteration == 1 || iteration % progress_every == 0
            @printf("[modes] iteration %d | f1 %.5f Hz | residual %.3e | excluded %d | %.1f s\n",
                    iteration, sqrt(values[first(selected)]) / (2pi), maximum(residual[selected]),
                    length(rigid), time()-t0)
            flush(stdout)
        end
        if maximum(residual[selected]) <= tolerance
            result = (frequencies = sqrt.(values[selected]) ./ (2pi),
                      vectors = Q[:, selected], values = values[selected],
                      residual = residual[selected], rigid_count = length(rigid),
                      excluded_frequencies = sqrt.(max.(values[rigid], 0)) ./ (2pi),
                      excluded_rigid_fraction = rigid_fraction[rigid],
                      elapsed = time() - t0, iterations = iteration,
                      orthogonality = norm(Q[:, selected]' * M * Q[:, selected] - I))
            release_factor!(factor)
            return result
        end
    end
    error("Six elastic modes did not converge; residual=$(residual[selected]). Increase blocksize/maxiter.")
end

function mass_participation(M, modes, force, directions)
    phi = modes.vectors
    generalized_mass = real.(diag(phi' * M * phi))
    total_mass = real.(diag(directions' * M * directions))
    total_mass = max.(total_mass, eps())
    coupling = phi' * M * directions
    effective_mass = abs2.(coupling) ./ generalized_mass
    percentages = 100 .* effective_mass ./ transpose(total_mass)
    # Effective mass for the actual spatial force: influence r = M\F.
    load_norm = real(dot(force, M \ force))
    load_percent = 100 .* abs2.(phi' * force) ./ generalized_mass ./ max(load_norm, eps())
    return (; generalized_mass, total_mass, effective_mass, percentages,
            cumulative = cumsum(percentages; dims = 1), load_percent)
end

function harmonic_solution(K, M, force, frequency; eta)
    frequency > 0 || error("Stress frequency must be positive.")
    eta > 0 || error("Positive damping is required for resonant stress maps.")
    factor = lu(sparse((1 + im * eta) * K - (2pi * frequency)^2 * M))
    u = factor \ force
    release_factor!(factor)
    return u
end

function frequency_sweep(K, M, force, observation, frequencies; eta, label = "FE",
                         checkpoint = nothing)
    all(>(0), frequencies) || error("Frequencies must be positive.")
    # Keep the union pattern fixed even where K and M numerically cancel.
    pattern = sparse(K .!= 0) + sparse(M .!= 0)
    rows, cols, _ = findnz(pattern)
    kv = [K[r, c] for (r, c) in zip(rows, cols)]
    mv = [M[r, c] for (r, c) in zip(rows, cols)]
    D = sparse(rows, cols, ComplexF64.(kv), size(K)...)
    response = zeros(ComplexF64, length(frequencies))
    steps = zeros(length(frequencies))
    factor = nothing
    for (i, f) in enumerate(frequencies)
        steps[i] = @elapsed begin
            @. D.nzval = (1 + im * eta) * kv - (2pi * f)^2 * mv
            if factor === nothing
                factor = lu(D)
            else
                finalize(factor.numeric)
                lu!(factor, D; reuse_symbolic = true)
            end
            response[i] = dot(observation, factor \ force)
        end
        if checkpoint !== nothing
            serialize(checkpoint, (frequencies = collect(frequencies), completed = i,
                      response = response[1:i], times = steps[1:i], label = label))
        end
        if i == 1 || i % 20 == 0 || i == length(frequencies)
            @printf("[%s] %d/%d | %.3f Hz | %.2f s\n", label, i, length(frequencies), f, sum(steps))
            flush(stdout)
        end
    end
    factor === nothing || release_factor!(factor)
    return (frequencies = collect(frequencies), response = response, steps = steps,
            elapsed = sum(steps), dof = size(K, 1))
end

function stress_peak(s)
    # Exact maximum over phase of von Mises, not von Mises(abs.(stress)).
    metric = [1.0 -0.5 -0.5 0 0 0; -0.5 1 -0.5 0 0 0;
              -0.5 -0.5 1 0 0 0; 0 0 0 3 0 0; 0 0 0 0 3 0; 0 0 0 0 0 3]
    a, b = real.(s), imag.(s)
    aa, bb, ab = dot(a, metric * a), dot(b, metric * b), dot(a, metric * b)
    return sqrt(max(0.0, (aa + bb + hypot(aa - bb, 2ab)) / 2))
end

function tet_stresses(nodes, elements, u; E, nu)
    mu = E / (2 * (1 + nu))
    lambda = E * nu / ((1 + nu) * (1 - 2nu))
    fields = zeros(ComplexF64, size(elements, 1), 6)
    for (e, ids) in enumerate(eachrow(elements))
        X = hcat(ones(4), nodes[ids, :])
        gradients = inv(X)[2:4, :]
        U = transpose(reshape(u[nodal_dofs(ids, 3)], 3, 4))
        strain = (transpose(U) * transpose(gradients))
        strain = (strain + transpose(strain)) / 2
        sigma = 2mu * strain + lambda * tr(strain) * I
        fields[e, :] .= (sigma[1, 1], sigma[2, 2], sigma[3, 3],
                          sigma[1, 2], sigma[2, 3], sigma[3, 1])
    end
    return (tensor = fields, equivalent = stress_peak.(eachrow(fields)))
end

function shell_stresses(api, nodes, elements, u, materials)
    n = size(elements, 1)
    peak = zeros(n)
    tensors = zeros(ComplexF64, n, 6)
    gp = inv(sqrt(3.0))
    gauss = ((-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp))
    for (e, ids) in enumerate(eachrow(elements))
        material = materials[e]
        rotation, xy = api.shell_local_frame(nodes[ids, :])
        q = reshape(u[nodal_dofs(ids, 6)], 6, 4)
        local_u = transpose(rotation) * q[1:3, :]
        local_r = transpose(rotation) * q[4:6, :]
        membrane = vec(local_u[1:2, :])
        plate = vec(vcat(local_u[3:3, :], local_r[2:2, :], -local_r[1:1, :]))
        _, nx0, ny0 = api.q4_shape(0.0, 0.0)
        J0 = api.q4_jacobian(xy, nx0, ny0)
        Ji0 = inv(J0)
        Kaa, Kua = zeros(4, 4), zeros(8, 4)
        samples = []
        for (xi, eta) in gauss
            _, nx, ny = api.q4_shape(xi, eta)
            J = api.q4_jacobian(xy, nx, ny)
            Ji = inv(J)
            Nx = Ji[1, 1] * nx + Ji[1, 2] * ny
            Ny = Ji[2, 1] * nx + Ji[2, 2] * ny
            Bm = api.membrane_B(Nx, Ny)
            scale = det(J0) / det(J)
            px, py = -2xi * Ji0[1, 1] * scale, -2xi * Ji0[2, 1] * scale
            qx, qy = -2eta * Ji0[1, 2] * scale, -2eta * Ji0[2, 2] * scale
            Bi = [px qx 0 0; 0 0 py qy; py qy px qx]
            Kaa .+= Bi' * material.A * Bi * det(J)
            Kua .+= Bm' * material.A * Bi * det(J)
            push!(samples, (Bm, Bi, api.bending_B(Nx, Ny), api.mitc4_shear_B(xy, xi, eta)))
        end
        incompatible = -(Kaa \ (Kua' * membrane))
        for (Bm, Bi, Bb, Bs) in samples
            strain, curvature = Bm * membrane + Bi * incompatible, Bb * plate
            shear = material.shear_C * (Bs * plate)
            for layer in material.layers, z in (layer.zlo, layer.zhi)
                sigma = layer.C * (strain + z * curvature)
                s = ComplexF64[sigma[1], sigma[2], 0, sigma[3], shear[2], shear[1]]
                value = stress_peak(s)
                if value >= peak[e]
                    peak[e] = value
                    tensors[e, :] .= s
                end
            end
        end
    end
    return (tensor = tensors, equivalent = peak)
end

function surface_triangles(elements, kind)
    faces = NTuple{3, Int}[]
    owners = Int[]
    if kind === :quad
        for (e, q) in enumerate(eachrow(elements))
            push!(faces, (q[1], q[2], q[3]), (q[1], q[3], q[4]))
            append!(owners, (e, e))
        end
    else
        boundary = Dict{NTuple{3, Int}, Tuple{NTuple{3, Int}, Int, Int}}()
        for (e, q) in enumerate(eachrow(elements))
            for t in ((q[1],q[3],q[2]), (q[1],q[2],q[4]), (q[2],q[3],q[4]), (q[3],q[1],q[4]))
                key = Tuple(sort(collect(t)))
                if haskey(boundary, key)
                    prev = boundary[key]
                    boundary[key] = (prev[1], prev[2], prev[3] + 1)
                else
                    boundary[key] = (t, e, 1)
                end
            end
        end
        for (_, (face, owner, count)) in sort!(collect(boundary); by = first)
            count == 1 || continue
            push!(faces, face)
            push!(owners, owner)
        end
    end
    return faces, owners
end

function draw_surface!(ax, nodes, faces, values; cell_values = false, colorrange = nothing,
                       color = nothing)
    vertices = Point3f[]
    colors = Float64[]
    for (i, face) in enumerate(faces), node in face
        push!(vertices, Point3f(nodes[node, :]))
        push!(colors, cell_values ? values[i] : values[node])
    end
    triangles = [TriangleFace(3i-2, 3i-1, 3i) for i in eachindex(faces)]
    limits = colorrange === nothing ? (0.0, max(maximum(colors), eps())) : colorrange
    return mesh!(ax, vertices, triangles; color = color === nothing ? colors : color, colormap = :viridis,
                 colorrange = limits, shading = NoShading)
end

function displacement_display(nodes, displacement; fraction=0.06)
    fraction > 0 || error("The displayed deformation fraction must be positive.")
    peak2, phase = 0.0, 0.0
    for u in eachrow(displacement)
        a,b = real.(u),imag.(u)
        aa,bb,ab = sum(abs2,a),sum(abs2,b),dot(a,b)
        value = (aa+bb+hypot(aa-bb,2ab))/2
        if value > peak2
            peak2 = value
            phase = atan(-2ab,aa-bb)/2
        end
    end
    extent = maximum(maximum(nodes;dims=1)-minimum(nodes;dims=1))
    scale = peak2 > 0 ? fraction*extent/sqrt(peak2) : 0.0
    return (;scale,phase,peak=sqrt(peak2),extent,fraction)
end

function field_vtu(path, nodes, elements, kind, displacement; cell_data = nothing,
                   frequency_hz = nothing, mode_index = nothing,
                   participation = nothing, load_percent = nothing,
                   collection = nothing, cells = nothing, time = nothing,
                   phase = nothing, warp_scale = nothing, instantaneous = false,
                   deformation_fraction = 0.06, predeform = true, compress = true)
    celltype = kind === :tet ? VTKCellTypes.VTK_TETRA : VTKCellTypes.VTK_QUAD
    cells === nothing && (cells = [MeshCell(celltype, collect(ids)) for ids in eachrow(elements)])
    display = instantaneous && warp_scale !== nothing ? nothing :
        displacement_display(nodes,displacement;fraction=deformation_fraction)
    scale = warp_scale === nothing ? display.scale : warp_scale
    display_phase = instantaneous ? 0.0 : display.phase
    visible_u = eltype(nodes).(scale .* real.(displacement .* cis(display_phase)))
    coordinates = predeform ? nodes+visible_u : nodes
    vtk_grid(path, transpose(coordinates), cells;compress=compress) do vtk
        if instantaneous
            vtk["displacement"] = transpose(displacement)
        else
            vtk["displacement_real"] = transpose(real.(displacement))
            vtk["displacement_imag"] = transpose(imag.(displacement))
        end
        vtk["displacement_magnitude"] = vec(sqrt.(sum(abs2, displacement; dims=2)))
        vtk["reference_position"] = transpose(nodes)
        vtk["displacement_display"] = transpose(visible_u)
        vtk["display_deformation_scale", VTKFieldData()] = [scale]
        vtk["geometry_predeformed", VTKFieldData()] = [Int(predeform)]
        vtk["display_phase_rad", VTKFieldData()] = [instantaneous && phase !== nothing ? phase : display_phase]
        frequency_hz === nothing || (vtk["frequency_Hz", VTKFieldData()] = [frequency_hz])
        mode_index === nothing || (vtk["mode_index", VTKFieldData()] = [mode_index])
        phase === nothing || (vtk["phase_rad", VTKFieldData()] = [phase])
        time === nothing || (vtk["time_s", VTKFieldData()] = [time])
        load_percent === nothing || (vtk["load_participation_percent", VTKFieldData()] = [load_percent])
        if participation !== nothing
            for (d, name) in enumerate(("X", "Y", "Z"))
                vtk["effective_mass_$(name)_percent", VTKFieldData()] = [participation[d]]
            end
        end
        stress_name = instantaneous ? "equivalent_stress_Pa" : "peak_equivalent_stress_Pa"
        cell_data === nothing || (vtk[stress_name, VTKCellData()] = cell_data)
        collection === nothing || (collection[time === nothing ? mode_index : time] = vtk)
    end
end

function instantaneous_equivalent_stress(tensor, phase)
    result = zeros(Float32,size(tensor,1))
    factor = cis(phase)
    @inbounds for e in axes(tensor,1)
        a,b,c = real(tensor[e,1]*factor),real(tensor[e,2]*factor),real(tensor[e,3]*factor)
        xy,yz,zx = real(tensor[e,4]*factor),real(tensor[e,5]*factor),real(tensor[e,6]*factor)
        result[e] = sqrt(max(0.0,((a-b)^2+(b-c)^2+(c-a)^2)/2+3(xy^2+yz^2+zx^2)))
    end
    return result
end

"Export one complete phase cycle from an existing complex field; no extra solves."
function phase_animation(path, nodes, elements, kind, displacement;
                         frequency_hz, steps=48, stress_tensor=nothing,
                         mode_index=nothing, participation=nothing, load_percent=nothing,
                         deformation_fraction=0.06)
    steps >= 12 || error("Use at least 12 frames for a phase animation.")
    frequency_hz > 0 || error("Animation frequency must be positive.")
    mkpath(dirname(path))
    celltype = kind === :tet ? VTKCellTypes.VTK_TETRA : VTKCellTypes.VTK_QUAD
    cells = [MeshCell(celltype,collect(ids)) for ids in eachrow(elements)]
    # Single precision is only used for animation files, never for solved fields.
    coordinates = Float32.(nodes)
    display = displacement_display(nodes,displacement;fraction=deformation_fraction)
    paraview_collection(path) do pvd
        for (frame,advance) in enumerate(range(0.0,2pi;length=steps))
            phase = display.phase+advance
            u = Float32.(real.(displacement .* cis(phase)))
            stress = stress_tensor === nothing ? nothing : instantaneous_equivalent_stress(stress_tensor,phase)
            field_vtu(path*@sprintf("_%03d",frame),coordinates,elements,kind,u;
                cell_data=stress,frequency_hz,mode_index,participation,load_percent,
                collection=pvd,cells,time=advance/(2pi*frequency_hz),phase,
                warp_scale=display.scale,instantaneous=true,
                deformation_fraction=deformation_fraction,compress=1)
        end
    end
    @printf("[ParaView] %s.pvd | %d frames | applied scale %.6g | peak display %.6g m\n",
        path,steps,display.scale,display.scale*display.peak)
    flush(stdout)
    return path*".pvd"
end

function field_animations(output,data,kind,stride;steps=48)
    paths = String[]
    for j in eachindex(data.modes.frequencies)
        u = transpose(reshape(data.physical_modes[:,j],stride,:))[:,1:3]
        push!(paths,phase_animation(joinpath(output,"animation","mode_$j"),
            data.nodes,data.elements,kind,u;frequency_hz=data.modes.frequencies[j],steps,
            mode_index=j,participation=data.mass.percentages[j,:],load_percent=data.mass.load_percent[j]))
    end
    u = transpose(reshape(data.displacement,stride,:))[:,1:3]
    push!(paths,phase_animation(joinpath(output,"animation","harmonic_stress"),
        data.nodes,data.elements,kind,u;frequency_hz=data.frequency,steps,
        stress_tensor=data.stress.tensor))
    return paths
end

function modal_vtu(output, nodes, elements, kind, stride, physical_modes, modes, mass)
    paraview_collection(joinpath(output, "elastic_modes")) do pvd
        for j in eachindex(modes.frequencies)
            u = transpose(reshape(physical_modes[:,j], stride, :))[:,1:3]
            field_vtu(joinpath(output, "mode_$j"), nodes, elements, kind, u;
                frequency_hz=modes.frequencies[j], mode_index=j,
                participation=mass.percentages[j,:],load_percent=mass.load_percent[j], collection=pvd)
        end
    end
    return joinpath(output, "elastic_modes.pvd")
end

function modal_plot(output,nodes,elements,kind,stride,physical_modes,modes;
                    deformation_fraction=0.06)
    faces,_ = surface_triangles(elements,kind)
    fig = Figure(size=(1550,960),fontsize=14)
    for j in eachindex(modes.frequencies)
        u = transpose(reshape(physical_modes[:,j],stride,:))[:,1:3]
        display = displacement_display(nodes,u;fraction=deformation_fraction)
        real_u = real.(u .* cis(display.phase))
        amplitude = vec(sqrt.(sum(abs2,real_u;dims=2)))
        ax = Axis3(fig[div(j-1,3)+1,mod(j-1,3)+1];aspect=:data,
            title=@sprintf("Mode %d | %.4f Hz | scale %.3g",j,modes.frequencies[j],display.scale))
        draw_surface!(ax,nodes,faces,zeros(size(nodes,1));color=(:gray,0.15))
        draw_surface!(ax,nodes+display.scale*real_u,faces,amplitude/max(display.peak,eps()))
    end
    Label(fig[3,1:3],"Undeformed: gray | Displayed peak displacement: 6% of model extent")
    participating = hasproperty(modes,:selection) && modes.selection === :load_participation
    name = participating ? "most_participating_modes.png" : "first_six_elastic_modes.png"
    save(joinpath(output,name),fig)
    return joinpath(output,name)
end

"Re-export cached fields to ParaView without assembly or another solve."
function export_paraview_cache(cache; kind, stride, output=dirname(cache),animation_steps=48)
    data = deserialize(cache)
    physical_modes = hasproperty(data, :physical_modes) ? data.physical_modes : data.modes.vectors
    size(physical_modes,1) == stride*size(data.nodes,1) ||
        error("This older cache lacks the physical mode reconstruction needed for export.")
    mkpath(output)
    pvd = modal_vtu(output, data.nodes, data.elements, kind, stride,
                    physical_modes, data.modes, data.mass)
    u = transpose(reshape(data.displacement, stride, :))[:,1:3]
    field_vtu(joinpath(output, "harmonic_stress"), data.nodes, data.elements, kind, u;
               cell_data=data.stress.equivalent, frequency_hz=data.frequency)
    animation_steps > 0 && field_animations(output,merge(data,(physical_modes=physical_modes,)),
                                           kind,stride;steps=animation_steps)
    println("[ParaView] ", pvd)
    return pvd
end

function export_analysis(model; output, label, stress_recovery,
                         stress_frequency_hz = nothing, modal_options = (;),
                         modal_result = nothing, mass_result = nothing,
                         reduced_displacement = nothing, animation_steps = 48)
    mkpath(output)
    modes = modal_result === nothing ?
        elastic_modes(model.K, model.M; rigid_basis = model.rigid_basis, modal_options...) : modal_result
    mass = mass_result === nothing ?
        mass_participation(model.M, modes, model.force, model.directions) : mass_result
    physical_modes = model.recover(modes.vectors)
    frequency = stress_frequency_hz === nothing ? first(modes.frequencies) : stress_frequency_hz
    @printf("[fields] harmonic stress at %.6f Hz\n", frequency)
    flush(stdout)
    u = reduced_displacement === nothing ?
        harmonic_solution(model.K, model.M, model.force, frequency; eta = model.eta) : reduced_displacement
    physical_u = vec(model.recover(reshape(u, :, 1)))
    stress = stress_recovery(physical_u)
    data = (;modes,mass,frequency,physical_modes,displacement=physical_u,
             stress,nodes=model.nodes,elements=model.elements)
    serialize(joinpath(output,"fields.jls"),data)
    modal_vtu(output, model.nodes, model.elements, model.kind, model.stride,
              physical_modes, modes, mass)
    @printf("[fields] six elastic modes selected in %.2f s | max residual %.3e\n",
            modes.elapsed, maximum(modes.residual))
    flush(stdout)
    faces, owners = surface_triangles(model.elements, model.kind)
    modal_plot(output,model.nodes,model.elements,model.kind,model.stride,physical_modes,modes)
    fig = Figure(size = (1200, 620))
    ax = Axis(fig[1, 1]; xlabel = "Elastic mode", ylabel = "Effective mass / total mass [%]",
              title = label * " | directional participation")
    for (d, color) in enumerate((:steelblue, :darkorange, :seagreen))
        scatterlines!(ax, 1:6, mass.percentages[:, d]; label = ("X", "Y", "Z")[d], color)
    end
    axislegend(ax)
    ylims!(ax, 0, max(0.001, 1.1maximum(mass.percentages)))
    ax2 = Axis(fig[2, 1]; xlabel = "Elastic mode", ylabel = "Effective participation [%]",
               title = "Actual force distribution (no renormalization over the six modes)")
    barplot!(ax2, 1:6, mass.load_percent; color = :steelblue)
    ylims!(ax2, 0, max(0.001, 1.1maximum(mass.load_percent)))
    save(joinpath(output, "modal_mass_participation.png"), fig)
    table = Figure(size = (1320, 410), fontsize = 14)
    headers = ["Mode", "Hz", "Residual", "X [%]", "Y [%]", "Z [%]", "Cum. X [%]", "Cum. Y [%]", "Cum. Z [%]", "Load [%]"]
    for (c, h) in enumerate(headers)
        Label(table[1, c], h; font = :bold)
    end
    for j in 1:6
        vals = [j, modes.frequencies[j], modes.residual[j], mass.percentages[j, :]...,
                mass.cumulative[j, :]..., mass.load_percent[j]]
        for (c, v) in enumerate(vals)
            Label(table[j+1, c], c == 1 ? string(j) : @sprintf("%.5g", v))
        end
    end
    save(joinpath(output, "modal_mass_table.png"), table)
    displacements = transpose(reshape(physical_u, model.stride, :))[:, 1:3]
    fig = Figure(size = (1250, 850))
    ax = Axis3(fig[1, 1]; aspect = :data,
               title = @sprintf("%s | harmonic peak equivalent stress | %.4f Hz", label, frequency))
    surface = draw_surface!(ax, model.nodes, faces, stress.equivalent[owners] ./ 1e6; cell_values = true)
    Colorbar(fig[1, 2], surface; label = "Peak equivalent stress [MPa]")
    save(joinpath(output, "harmonic_stress.png"), fig)
    field_vtu(joinpath(output, "harmonic_stress"), model.nodes, model.elements, model.kind,
              displacements; cell_data = stress.equivalent, frequency_hz=frequency)
    animation_steps > 0 && field_animations(output,data,model.kind,model.stride;steps=animation_steps)
    open(joinpath(output, "analysis.txt"), "w") do io
        println(io, label, "\nDOF: ", size(model.K, 1), "\nNodes: ", size(model.nodes, 1))
        null_modes = hasproperty(modes, :zero_thresholds_hz)
        println(io, null_modes ? "Numerical null directions excluded (rigid motions and mechanisms): " :
                    "Rigid modes excluded: ", modes.rigid_count, "\nModal time [s]: ", modes.elapsed)
        println(io, null_modes ? "Excluded near-zero frequencies [Hz]: " :
                    "Excluded rigid/quasi-rigid frequencies [Hz]: ", modes.excluded_frequencies)
        isempty(modes.excluded_rigid_fraction) ||
            println(io, "Excluded rigid-subspace mass fractions: ", modes.excluded_rigid_fraction)
        println(io, "Frequencies [Hz]: ", modes.frequencies, "\nResiduals: ", modes.residual)
        println(io, "Actual-load effective participations [%]: ",mass.load_percent)
        println(io, "Phase animation frames per mode/response: ",animation_steps)
        println(io, "Animation vectors: displacement; instantaneous stress: equivalent_stress_Pa.")
        println(io, "Animation time is seconds over one period; solved/static fields retain Float64 precision.")
        println(io, "Mass orthogonality error: ", modes.orthogonality)
        println(io, "Harmonic stress frequency [Hz]: ", frequency, "\nLoss factor: ", model.eta)
        println(io, "Peak von Mises is maximized over harmonic phase, Gauss points and shell layers.")
        println(io, "For composite skins it is a visualization measure, not a laminate failure criterion.")
        println(io, "Free-free elastic modes have near-zero uniform translational participation.")
        println(io, "Mass percentages use the full directional mass, never the six-mode subtotal.")
    end
    println("[fields] exported PNG / VTU / PVD to ", output)
    return (; modes, mass, frequency, displacement = physical_u, stress, output)
end

function save_comparison(output, full, reduced; assembly_time, reduction_time)
    f = full.frequencies
    f == reduced.frequencies || error("FE and GBMS frequency grids must match.")
    floor = max(maximum(abs.(full.response)) * 1e-12, eps())
    relative = 100 .* abs.(reduced.response - full.response) ./ max.(abs.(full.response), floor)
    fig = Figure(size = (1200, 760))
    ax = Axis(fig[1, 1]; xlabel = "Frequency [Hz]", ylabel = "Mobility [dB re 1 m/s/N]")
    for (r, label, color) in ((full, "FE full", :black), (reduced, "GBMS super-elements", :darkorange))
        lines!(ax, f, 20log10.(max.(2pi .* f .* abs.(r.response), eps())); label, color)
    end
    axislegend(ax)
    ax2 = Axis(fig[2, 1]; xlabel = "Frequency [Hz]", ylabel = "Complex FRF relative error [%]")
    lines!(ax2, f, relative; color = :firebrick)
    save(joinpath(output, "full_vs_gbms_frf_error.png"), fig)
    table = Figure(size = (1100, 240))
    headings = ["Method", "DOF", "Setup [s]", "FRF [s]", "Total [s]", "FRF time reduction [%]"]
    for (c, h) in enumerate(headings)
        Label(table[1, c], h; font = :bold)
    end
    gain = 100 * (1 - reduced.elapsed / full.elapsed)
    rows = [("FE full", full.dof, assembly_time, full.elapsed, assembly_time + full.elapsed, 0.0),
            ("GBMS", reduced.dof, assembly_time + reduction_time, reduced.elapsed,
             assembly_time + reduction_time + reduced.elapsed, gain)]
    for (r, row) in enumerate(rows), (c, v) in enumerate(row)
        Label(table[r+1, c], v isa AbstractFloat ? @sprintf("%.3f", v) : string(v))
    end
    save(joinpath(output, "full_vs_gbms_timing.png"), table)
    serialize(joinpath(output, "comparison.jls"), (; full, reduced, assembly_time, reduction_time, relative))
    @printf("[fuselage] FE %.3fs | GBMS %.3fs | FRF reduction %.3f%% | complex relL2 %.3e\n",
            full.elapsed, reduced.elapsed, gain, norm(reduced.response-full.response)/norm(full.response))
    return (; relative, gain)
end

end
