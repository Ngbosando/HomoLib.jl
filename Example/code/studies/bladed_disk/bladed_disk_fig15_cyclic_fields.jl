# Included in BladedDiskFig15Fields. All solves use the reduced cyclic model.

function recoverable_lcc_context(ring, port_nodes, cfg; interface_basis=nothing)
    ps = ExistingCase.PeriodicStructures
    cell = ring.cell
    K = sort_sparse_rows!(copy(cell.K))
    M = sort_sparse_rows!(copy(cell.M))
    pd = ps.port_cell_dofs(cell, port_nodes)
    masters = vcat(cell.dofL, cell.dofR, pd)
    rest = setdiff(cell.dofI, pd)
    local_cell = merge(canonical_cell(K, M, cell.dofL, vcat(cell.dofR, pd), rest),
                       (params=cell.params,))
    # Use the library reduction, retaining its actual fixed-interface vectors.
    cb = ps.cms_reduce_cell(local_cell; nfixed=min(cfg.nfixed, length(rest)),
                            prefer_cholesky=false)
    phi = cb.vectors
    norm(imag.(phi)) <= 1e-10 * max(norm(phi), eps()) ||
        error("The real structural cell returned a complex internal basis.")
    phi = real.(phi)
    nm, nf = length(masters), size(phi,2)
    reconstruction = zeros(size(K,1), nm+nf)
    reconstruction[masters, 1:nm] .= Matrix{Float64}(I,nm,nm)
    reconstruction[rest, 1:nm] .= -(local_cell.KII_factor \ Matrix(local_cell.KIM))
    reconstruction[rest, nm+1:end] .= phi
    StructuralFields.release_factor!(local_cell.KII_factor)
    nL, nR, np = length(cell.dofL), length(cell.dofR), length(pd)
    raw = (Kcb=real.(cb.cell.K), Mcb=real.(cb.cell.M), nL=nL, nR=nR,
           np=np, nfix=nf, N=ring.N, B=nothing, basis=:lcc)
    interface_cell = ExistingCase.alvaro_context_cell(raw, cell.params.L)
    B0 = ps.lcc_interface_basis(interface_cell; fmax=cfg.fmax, n_bar=cfg.lcc_n_bar,
                               mac_threshold=ExistingCase.ARTICLE_SETTINGS.mac_threshold)
    B0 = B0[:,1:min(size(B0,2), max(1,nL-np))]
    static_port = -(raw.Kcb[1:nL,1:nL] \ raw.Kcb[1:nL,nL+nR+1:nm])
    B = Matrix(qr(hcat(B0,static_port)).Q)[:,1:min(nL,size(B0,2)+np)]
    if interface_basis !== nothing
        size(interface_basis,1) == nL || error("Saved LCC basis does not match this sector mesh.")
        B = Matrix{Float64}(interface_basis)
        norm(B'*B-I) < 1e-7 || error("The supplied LCC basis must be orthonormal.")
    end
    raw = merge(raw,(B=B,))
    projected = ExistingCase.project_port_context(raw,cell.params.L)
    boundary = zeros(nm+nf, size(projected.K,1))
    m = size(B,2)
    boundary[1:nL,1:m] .= B
    boundary[nL+1:nL+nR,m+1:2m] .= B
    boundary[nL+nR+1:end,2m+1:end] .= Matrix{Float64}(I,np+nf,np+nf)
    cylindrical = ps.cyclic_coordinate_transform(nL,nR,length(cell.dofI),pi/ring.N)
    recovery = zeros(size(K,1),size(boundary,2))
    recovery[cell.params.dof_permutation,:] .= cylindrical * (reconstruction*boundary)
    errK = norm(recovery'*(ring.K*recovery)-projected.K)/max(norm(projected.K),eps())
    errM = norm(recovery'*(ring.M*recovery)-projected.M)/max(norm(projected.M),eps())
    max(errK,errM) < 1e-7 || error("Sector recovery projection mismatch: K=$errK M=$errM")
    return merge(raw,(L=cell.params.L, dsm=projected,
        dsm_work=ExistingCase.dsm_workspace(projected), recovery=recovery,
        projection_error=(K=errK,M=errM)))
end

function build_reduced_model(; mesh_h=nothing,
        p60_geometry=ExistingCase.p60_fig5_parameters(),
        force_scale=ExistingCase.ARTICLE_SETTINGS.force_scale,
        nfixed=20, interface_bases=nothing)
    api = ExistingCase
    t0 = time()
    cfg = api.case_config(:fig15)
    cfg = merge(cfg,(geometries=[cfg.geometries[1],cfg.geometries[2],p60_geometry], nfixed=nfixed))
    geometries, hs, _ = api.case_mesh_settings(cfg,mesh_h)
    first_ring = api.prepare_ring(geometries[1];mesh_h=hs[1],MAT=api.MAT_BENCH)
    second_ring = geometries[1] == geometries[2] && hs[1] == hs[2] ? first_ring :
        api.prepare_ring(geometries[2];mesh_h=hs[2],MAT=api.MAT_BENCH)
    rings = [first_ring,second_ring,api.prepare_ring(geometries[3];mesh_h=hs[3],MAT=api.MAT_BENCH)]
    api.validate_problem_definition(cfg,rings)
    components = [maximum(tetra_volume_components(r.sub.elements)) for r in rings]
    any(>(1),components) && @warn "Sector face connectivity has mechanisms; geometry is unchanged. Null modes will be reported separately." components
    ports = api.build_ports(cfg,rings)
    maps = api.port_maps(ports)
    events = api.excitation_events(cfg,rings,maps;force_scale)
    mesh_time = time()-t0
    interface_bases === nothing || length(interface_bases) == length(rings) ||
        error("Supply one LCC interface basis per ring.")
    contexts = NamedTuple[]
    for i in eachindex(rings)
        ti = time()
        @printf("[fig15 cyclic fields] reducing ring %d | %d sector DOF\n",i,size(rings[i].K,1))
        flush(stdout)
        context = recoverable_lcc_context(rings[i],ports[i],cfg;
            interface_basis=interface_bases === nothing ? nothing : interface_bases[i])
        push!(contexts,context)
        @printf("[fig15 cyclic fields] ring %d reduction/recovery %.2fs\n",i,time()-ti)
        flush(stdout)
    end
    assembly = api.build_fe_problem(cfg,rings,ports,maps,api.cyclic_assembly_context.(contexts),events)
    order = api.common_cyclic_order(cfg,rings)
    shift = api.final_cyclic_shift(assembly.raw_to_final,api.raw_cyclic_shift(assembly.layouts,order))
    orbits = api.cyclic_orbits(shift,order)
    counts = [size(r.sub.nodes,1) for r in rings]
    offsets = cumsum(vcat(0,[r.N*n for (r,n) in zip(rings,counts)]))
    nodes = zeros(last(offsets),3)
    elements = Matrix{Int}[]
    sectors = NamedTuple[]
    shifts = zeros(length(rings))
    for interface in cfg.interfaces
        shifts[interface.b] = shifts[interface.a] +
            rings[interface.a].sub.nodes[api.ring_node(rings[interface.a],interface.anode),3] -
            rings[interface.b].sub.nodes[api.ring_node(rings[interface.b],interface.bnode),3]
    end
    influence = zeros(assembly.dof,3)
    total_mass = zeros(3)
    for (i,r) in enumerate(rings), sector in 0:r.N-1
        rotation = api.rotation_z(2pi*sector/r.N)
        raw = offsets[i]+sector*counts[i] .+ (1:counts[i])
        nodes[raw,:] .= r.sub.nodes*rotation'
        nodes[raw,3] .+= shifts[i]
        push!(elements,r.sub.elements .+ first(raw).-1)
        dofs = assembly.raw_to_final[api.sector_raw_map(assembly.layouts[i],sector)]
        push!(sectors,(ring=i,raw=raw,dofs=dofs,rotation=rotation))
        translations = repeat(rotation'; outer=(counts[i],1))
        mass_translations = r.M*translations
        influence[dofs,:] .+= contexts[i].recovery' * mass_translations
        total_mass .+= real.(diag(translations'*mass_translations))
    end
    function recover(q)
        result = zeros(promote_type(eltype(q),Float64),3size(nodes,1),size(q,2))
        for s in sectors
            local_u = contexts[s.ring].recovery * q[s.dofs,:]
            for j in axes(q,2)
                global_u = s.rotation * reshape(local_u[:,j],3,:)
                result[nodal_dofs(s.raw,3),j] .= vec(global_u)
            end
        end
        return result
    end
    @printf("[fig15 cyclic fields] reduced DOF=%d | harmonic block=%d | interface=%s | setup %.2fs\n",
        assembly.dof,length(orbits),join(["$(size(c.B,2))/$(c.nL)" for c in contexts],"+"),time()-t0)
    flush(stdout)
    return merge(assembly,(rings=rings,contexts=contexts,cfg=cfg,ports=ports,maps=maps,
        events=events,orbits=orbits,order=order,nodes=nodes,elements=reduce(vcat,elements),
        kind=:tet,stride=3,recover=recover,eta=api.MAT_BENCH.eta,influence=influence,
        total_mass=total_mass,components=components,mesh_time=mesh_time,setup_time=time()-t0))
end

function cyclic_field_block(model,h; forced_only=false)
    T = ExistingCase.harmonic_transform(model.orbits,model.dof,h,model.order)
    force = T'*model.force
    forced_only && norm(force) <= ExistingCase.ARTICLE_SETTINGS.cyclic_force_tolerance*norm(model.force) && return nothing
    K = Matrix(T'*(model.K*T))
    M = Matrix(T'*(model.M*T))
    return (;T,K,M,force)
end

function cyclic_elastic_modes(model; count=6, tolerance=1e-5, fmax=model.cfg.fmax)
    t0 = time()
    candidates = NamedTuple[]
    eigensystems = Dict{Int,Any}()
    excluded = Float64[]
    thresholds = Float64[]
    load_norm = 0.0
    for h in 0:div(model.order,2)
        block = cyclic_field_block(model,h;forced_only=true)
        block === nothing && continue
        self_conjugate = h == 0 || 2h == model.order
        K = self_conjugate ? real.(block.K) : block.K
        M = self_conjugate ? real.(block.M) : block.M
        # Mass whitening exposes a scale-dependent roundoff bound on zero eigenvalues.
        C = cholesky(Hermitian(M)).U
        A = (C' \ K) / C
        eig = eigen(Hermitian(A))
        bound = 64eps(Float64)*opnorm(A,Inf)
        minimum(eig.values) >= -bound || error("Negative cyclic stiffness: h=$h, lambda=$(minimum(eig.values)), roundoff=$bound")
        zero = findall(<=(bound),eig.values)
        multiplicity = self_conjugate ? 1 : 2
        append!(excluded,repeat(sqrt.(abs.(eig.values[zero]))/(2pi);inner=multiplicity))
        push!(thresholds,sqrt(bound)/(2pi))
        force = self_conjugate ? real.(block.force) : block.force
        whitened_force = C' \ force
        load_norm += multiplicity*sum(abs2,whitened_force)
        coupling = eig.vectors'*whitened_force
        keep = findall(lambda->bound < lambda <= (2pi*fmax)^2,eig.values)
        # Align each degenerate eigenspace with the load; a doublet's arbitrary
        # sine/cosine orientation must not change its participation ranking.
        cluster_tol = 256eps(Float64)*maximum(abs,eig.values)
        start = 1
        while start <= length(keep)
            stop = start
            while stop < length(keep) && eig.values[keep[stop+1]]-eig.values[keep[start]] <= cluster_tol
                stop += 1
            end
            ids = keep[start:stop]
            g = coupling[ids]
            score = multiplicity*sum(abs2,g)
            if score > eps(Float64)^2*sum(abs2,whitened_force)
                coefficients = g/norm(g)
                lambda = sum(abs2.(coefficients).*eig.values[ids])
                push!(candidates,(value=lambda,score=score,harmonic=h,
                    ids=ids,coefficients=coefficients,self_conjugate=self_conjugate))
            end
            start = stop+1
        end
        eigensystems[h] = (;T=block.T,C,Y=eig.vectors)
        @printf("[fig15 cyclic modes] harmonic %d/%d | zero directions %d | %.2fs\n",h,div(model.order,2),length(zero),time()-t0)
        flush(stdout)
    end
    length(candidates) >= count || error("Only $(length(candidates)) loaded elastic eigenspaces below $fmax Hz.")
    sort!(candidates;by=c->c.score,rev=true)
    selected = candidates[1:count]
    vectors = zeros(model.dof,count)
    residual = zeros(count)
    for (j,c) in enumerate(selected)
        basis = eigensystems[c.harmonic]
        q = basis.T*(basis.C \ (basis.Y[:,c.ids]*c.coefficients))
        v = real.(q)
        v ./= sqrt(real(dot(v,model.M*v)))
        vectors[:,j] .= v
        Kv, Mv = model.K*v, model.M*v
        residual[j] = norm(Kv-c.value*Mv)/max(norm(Kv),c.value*norm(Mv),eps())
    end
    maximum(residual) <= tolerance || error("Reduced modal residual exceeds tolerance: $residual")
    orthogonality = norm(vectors'*model.M*vectors-I)
    orthogonality < 1e-7 || error("Participating mode mass orthogonality: $orthogonality")
    return (frequencies=sqrt.([c.value for c in selected])/(2pi), vectors=vectors,
        values=[c.value for c in selected],residual=residual,rigid_count=length(excluded),
        excluded_frequencies=excluded,excluded_rigid_fraction=Float64[],
        harmonics=[c.harmonic for c in selected],zero_thresholds_hz=thresholds,
        selection=:load_participation,band_hz=(0.0,Float64(fmax)),load_norm=load_norm,
        candidate_frequencies=sqrt.([c.value for c in candidates])/(2pi),
        candidate_load_percent=100 .* [c.score for c in candidates]/load_norm,
        candidate_harmonics=[c.harmonic for c in candidates],
        elapsed=time()-t0,orthogonality=orthogonality)
end

function cyclic_harmonic_field(model,frequency)
    q = zeros(ComplexF64,model.dof)
    for h in 0:model.order-1
        block = cyclic_field_block(model,h;forced_only=true)
        block === nothing && continue
        q .+= block.T*(( (1+im*model.eta)*block.K - (2pi*frequency)^2*block.M ) \ block.force)
    end
    residual = norm(((1+im*model.eta)*model.K-(2pi*frequency)^2*model.M)*q-model.force)/norm(model.force)
    residual < 1e-6 || error("Cyclic field equilibrium residual: $residual")
    return (;q,residual)
end

function reduced_field_mass(model,modes)
    phi = modes.vectors
    generalized_mass = real.(diag(phi'*model.M*phi))
    effective_mass = abs2.(phi'*model.influence)./generalized_mass
    percentages = 100effective_mass ./ transpose(model.total_mass)
    load_norm = modes.load_norm
    load_percent = 100abs2.(phi'*model.force)./generalized_mass/load_norm
    return (;generalized_mass,total_mass=model.total_mass,effective_mass,percentages,
             cumulative=cumsum(percentages;dims=1),load_percent)
end

function main(; stress_frequency_hz=nothing, mesh_h=nothing, nfixed=20, interface_bases=nothing,
        p60_geometry=ExistingCase.p60_fig5_parameters(),modal_options=(;),
        animation_steps=48,
        output=joinpath(@__DIR__,"figure","fig15","fields_cyclic_gbms_lcc"))
    BLAS.set_num_threads(4)
    model = build_reduced_model(;mesh_h,nfixed,p60_geometry,interface_bases)
    modes = cyclic_elastic_modes(model;modal_options...)
    mass = reduced_field_mass(model,modes)
    for j in eachindex(modes.frequencies)
        @printf("[fig15 participating modes] rank %d | %.6f Hz | load %.6g %% | harmonic %d\n",
            j,modes.frequencies[j],mass.load_percent[j],modes.harmonics[j])
    end
    flush(stdout)
    frequency = stress_frequency_hz === nothing ? first(modes.frequencies) : stress_frequency_hz
    harmonic = nothing
    harmonic_time = @elapsed harmonic = cyclic_harmonic_field(model,frequency)
    mat = ExistingCase.MAT_BENCH
    t0 = time()
    result = export_analysis(model;output,label="P36 + P36 + P60 | Cyclic-GBMS-LCC",
        stress_frequency_hz=frequency,modal_result=modes,mass_result=mass,
        reduced_displacement=harmonic.q,animation_steps=animation_steps,
        stress_recovery=u->tet_stresses(model.nodes,model.elements,u;E=mat.E,nu=mat.nu))
    export_fig15_regions(joinpath(output,"fields.jls");
        sector_nodes=[size(r.sub.nodes,1) for r in model.rings],
        counts=[r.N for r in model.rings],output=output)
    export_time = time()-t0
    @printf("[fig15 cyclic fields] setup %.2fs | modes %.2fs | harmonic %.2fs | export %.2fs\n",
        model.setup_time,modes.elapsed,harmonic_time,export_time)
    open(joinpath(output,"analysis.txt"),"a") do io
        println(io,"Method: Cyclic-GBMS-LCC; no full physical FE solve.")
        println(io,"Selection: six largest actual-load effective participations in ",modes.band_hz," Hz.")
        println(io,"Degenerate eigenspaces are oriented along the projected load.")
        println(io,"Stress frequency: resonance of the most load-participating elastic mode (unless explicitly overridden).")
        println(io,"Selected load participations [%]: ",mass.load_percent)
        println(io,"Examined loaded eigenspaces: ",length(modes.candidate_frequencies))
        println(io,"Interface basis: ",interface_bases === nothing ? "standard LCC + static port traces" : "supplied benchmark bases")
        println(io,"Full-band snapshot selection and previous benchmark error are not assumed here.")
        println(io,"Null directions include mechanisms; the geometry has NOT been repaired.")
        println(io,"Face-connected components per sector: ",model.components)
        println(io,"Numerical zero thresholds per harmonic [Hz]: ",modes.zero_thresholds_hz)
        println(io,"Modal residuals are reduced-system residuals, not full FE accuracy estimates.")
        println(io,"Directional mass denominators use physical sector masses; load participation uses the reduced mass inverse.")
        println(io,"Setup / modes / harmonic / export [s]: ",
            (model.setup_time,modes.elapsed,harmonic_time,export_time))
        println(io,"Harmonic equilibrium residual: ",harmonic.residual)
        println(io,"Recovery projection errors: ",[c.projection_error for c in model.contexts])
        println(io,"P60 parameters: ",p60_geometry)
    end
    return result
end
