# Same fuselage, load and observation as fuselage_fields_gbms.jl.
# GBMS reduces local interiors/interfaces; WFE wave modes propagate through
# the two periodic strips. The head, doors and exceptional end cells stay local.
module FuselageWFEGBMS

include("fuselage_fields_gbms.jl")
using .FuselageFieldsGBMS
using LinearAlgebra, SparseArrays, Serialization, Printf
import PeriodicStructures
using PeriodicStructures: periodic_dsm, reduced_dynamic_matrix
using CairoMakie
const F = FuselageFieldsGBMS
const SF = F.StructuralFields

# =============================================================================
# 1. PHYSICAL PARTITION AND CONSISTENT PERIODIC INTERFACE COORDINATES
# =============================================================================

function partition_model(model, gbms)
    ends = vcat([0.0, 4.0], collect(4.4:0.4:16.0), [17.6], collect(18.0:0.4:21.6))
    owner = [clamp(searchsortedlast(ends, sum(model.nodes[ids,1])/4+1e-9),
                   1,length(ends)-1) for ids in eachrow(model.elements)]
    parts = [findall(==(j),owner) for j in 1:length(ends)-1]
    used = [sort(unique(vec(model.elements[ids,:]))) for ids in parts]
    memberships = zeros(Int,size(model.nodes,1))
    for ids in used
        memberships[ids] .+= 1
    end
    boundary = sort(unique(vcat(findall(>(1),memberships),
        findall(x->abs(x-last(ends))<1e-7,model.nodes[:,1]))))
    planes = [filter(n->abs(model.nodes[n,1]-x)<1e-7,boundary) for x in ends[2:end]]
    sizes = gbms.boundary_sizes
    length(planes)==length(sizes)==length(gbms.internal_groups) || error("Fuselage partition mismatch.")
    offsets = vcat(0,cumsum(sizes))
    ranges = [offsets[j]+1:offsets[j+1] for j in eachindex(sizes)]
    key(n) = Tuple(round.(model.nodes[n,2:3];digits=7))
    reference = planes[2]
    B = Matrix(gbms.T[SF.nodal_dofs(reference,6),ranges[2]])
    transforms = Matrix{Float64}[]
    errors = Float64[]
    for j in eachindex(planes)
        Bj = Matrix(gbms.T[SF.nodal_dofs(planes[j],6),ranges[j]])
        if j==1 || j==length(planes)
            push!(transforms,Matrix{Float64}(I,sizes[j],sizes[j]))
            continue
        end
        mapping = Dict(key(n)=>i for (i,n) in enumerate(reference))
        order = [mapping[key(n)] for n in planes[j]]
        target = B[SF.nodal_dofs(order,6),:]
        Q = Bj' * target
        discrepancy = norm(Bj*Q-target)/norm(target)
        discrepancy < 1e-9 || error("Interface $j does not share the periodic GBMS space: $discrepancy.")
        push!(transforms,Q)
        push!(errors,discrepancy)
    end
    return (;ends,parts,used,planes,ranges,transforms,interface_error=maximum(errors))
end

function cell_blocks(K,M,nleft,nright;eta)
    nmaster = nleft+nright
    master,internal = 1:nmaster,nmaster+1:size(K,1)
    stiffness = (1+im*eta)*K
    return (dofL=collect(1:nleft),dofR=collect(nleft+1:nmaster),dofI=collect(internal),
        KMM=stiffness[master,master],MMM=M[master,master],
        KMI=stiffness[master,internal],KIM=stiffness[internal,master],
        KII=stiffness[internal,internal],MMI=M[master,internal],
        MIM=M[internal,master],MII=M[internal,internal],params=(L=0.4,))
end

# =============================================================================
# 2. LOCAL GBMS MATRICES FROM THE UNCHANGED FE ELEMENTS AND CACHED BASES
# =============================================================================

function build_wave_context(model,gbms)
    t0 = time()
    layout = partition_model(model,gbms)
    # Check local assembly against the existing global Galerkin matrices. A
    # global Gamma-Gamma block cannot serve as a cell block: it contains both neighbors.
    probe = sin.(collect(1:size(gbms.K,1)))
    ka,ma = zeros(length(probe)),zeros(length(probe))
    explicit = Dict{Int,Any}()
    periodic = nothing
    periodic_error = 0.0
    audit_frequencies = (20.0,123.0,200.0)
    for j in eachindex(layout.parts)
        rows,nodes = layout.parts[j],layout.used[j]
        lookup = Dict(n=>i for (i,n) in enumerate(nodes))
        elements = [lookup[n] for n in model.elements[rows,:]]
        K,M = F.assemble_shell(elements,model.nodes[nodes,:],model.thickness[rows],
            model.params.material.E,model.params.material.nu,model.params.material.rho)
        ports = j==1 ? [1] : [j-1,j]
        columns = vcat((collect(layout.ranges[p]) for p in ports)...,
                       collect(gbms.internal_groups[j]))
        T = Matrix(gbms.T[SF.nodal_dofs(nodes,6),columns])
        Kr,Mr = T'*(K*T),T'*(M*T)
        ka[columns] .+= Kr*probe[columns]
        ma[columns] .+= Mr*probe[columns]
        Q = zeros(size(Kr))
        offset = 0
        for p in ports
            n = length(layout.ranges[p])
            Q[offset+1:offset+n,offset+1:offset+n] .= layout.transforms[p]
            offset += n
        end
        for i in offset+1:size(Q,1)
            Q[i,i] = 1
        end
        Kr,Mr = Q'*Kr*Q,Q'*Mr*Q
        nl = j==1 ? 0 : length(layout.ranges[j-1])
        nr = length(layout.ranges[j])
        cell = cell_blocks(Kr,Mr,nl,nr;eta=model.eta)
        if j in (1,2,32,42)
            explicit[j] = cell
        elseif periodic===nothing
            periodic = cell
        else
            for f in audit_frequencies
                D = reduced_dynamic_matrix(cell,2pi*f)
                reference = reduced_dynamic_matrix(periodic,2pi*f)
                periodic_error = max(periodic_error,norm(D-reference)/norm(reference))
            end
        end
        if j==1 || j%10==0 || j==length(layout.parts)
            @printf("[WFE-GBMS setup] local part %d/%d | %.1f s\n",j,length(layout.parts),time()-t0)
            flush(stdout)
        end
    end
    assembly_errors = (norm(ka-gbms.K*probe)/norm(ka),norm(ma-gbms.M*probe)/norm(ma))
    maximum(assembly_errors)<1e-9 || error("Local matrices do not reassemble the cached GBMS: $assembly_errors.")
    periodic_error<1e-8 || error("The repeated reduced cells are not periodic: $periodic_error.")
    exposed = [1,2,31,32,41,42]
    sizes = length.(layout.ranges[exposed])
    offsets = vcat(0,cumsum(sizes))
    ranges = [offsets[i]+1:offsets[i+1] for i in eachindex(sizes)]
    force,observation = zeros(ComplexF64,last(offsets)),zeros(ComplexF64,last(offsets))
    for (p,r) in zip(exposed,ranges)
        force[r] .= layout.transforms[p]'*gbms.force[layout.ranges[p]]
        observation[r] .= layout.transforms[p]'*gbms.observation[layout.ranges[p]]
    end
    discarded = setdiff(1:size(gbms.K,1),vcat((collect(layout.ranges[p]) for p in exposed)...))
    norm(gbms.force[discarded])<1e-12 && norm(gbms.observation[discarded])<1e-12 ||
        error("An interior load/observation needs an additional exposed WFE port.")
    @printf("[WFE-GBMS] Gamma %d -> %d per periodic interface | interior 384 -> %d\n",
        288,length(periodic.dofL),length(periodic.dofI))
    @printf("[WFE-GBMS] global solve %d DOF | periodic mismatch %.3e | assembly %.3e / %.3e\n",
        last(offsets),periodic_error,assembly_errors...)
    return (;periodic,explicit,ranges,force,observation,exposed,sizes,
        ndof=last(offsets),gbms_dof=size(gbms.K,1),eta=model.eta,
        interface_error=layout.interface_error,periodic_error,assembly_errors,setup_time=time()-t0)
end

# =============================================================================
# 3. WFE WAVE SUPERELEMENTS AND COUPLED FORCED RESPONSE
# =============================================================================

function add_block!(matrix,block,indices)
    matrix[indices,indices] .+= block
end

function wave_equilibration(cell)
    n = length(cell.dofL)
    b = PeriodicStructures.boundary_blocks_dense(reduced_dynamic_matrix(cell,0.0),n)
    energy = eigen(Symmetric(real.(b.LL+b.RR)))
    # The floor limits only the coordinate scaling, not the stiffness itself.
    weights = sqrt.(max.(energy.values,1e-10*maximum(energy.values)))
    scale = energy.vectors*Diagonal(inv.(weights))*energy.vectors'
    inverse_scale = energy.vectors*Diagonal(weights)*energy.vectors'
    return (;scale,inverse_scale)
end

function recover_complete_wave_basis(cell,omega,b,mu,vectors)
    n = length(cell.dofL)
    batches = Vector{Int}[]
    for j in eachindex(mu)
        batch = findfirst(ids->all(i->!isapprox(mu[j],mu[i];rtol=1e-4,atol=1e-5),ids),batches)
        if batch===nothing
            push!(batches,[j])
        else
            push!(batches[batch],j)
        end
    end
    modes = NamedTuple[]
    alpha = ComplexF64(cis(-pi/2))
    for ids in batches
        recovered = PeriodicStructures.recover_modes_batched(cell,omega,b.LL,b.LR,b.RL,b.RR,
            mu[ids],vectors[:,ids],alpha,n)
        if length(recovered)!=length(ids)
            recovered = reduce(vcat,[PeriodicStructures.recover_modes_batched(cell,omega,b.LL,b.LR,b.RL,b.RR,
                mu[j:j],vectors[:,j:j],alpha,n) for j in ids])
        end
        append!(modes,recovered)
    end
    return modes
end

function wave_superelements(cell,omega,lengths;equilibration=wave_equilibration(cell))
    # One existing Alvaro eigensolve supplies both periodic strips. The wave
    # basis is complete in the reduced GBMS space; no further wave truncation.
    n = length(cell.dofL)
    original = PeriodicStructures.boundary_blocks_dense(reduced_dynamic_matrix(cell,omega),n)
    S,P = equilibration.scale,equilibration.inverse_scale
    b = (;LL=S'*original.LL*S,LR=S'*original.LR*S,
          RL=S'*original.RL*S,RR=S'*original.RR*S)
    mu_raw,vectors,_ = PeriodicStructures.alvaro_mu_phi_eigensystem(b.LL,b.LR,b.RL,b.RR;phi=pi/2)
    # The high-level dispersion API deduplicates by lambda, not by independent
    # eigenvector. A complete forced-response basis must keep these doublets.
    modes = recover_complete_wave_basis(cell,omega,b,mu_raw,vectors)
    length(modes)==2n || error("The complete reduced wave basis needs $(2n) modes, got $(length(modes)).")
    order = sortperm(abs.([m.lambda for m in modes]))
    right,left = modes[order[1:n]],modes[order[n+1:2n]]
    Qr,Ql = hcat((m.qL for m in right)...),hcat((m.qL for m in left)...)
    Fr,Fl = -hcat((m.fL for m in right)...),-hcat((m.fL for m in left)...)
    mu,nu = [m.lambda for m in right],[inv(m.lambda) for m in left]
    Ir,Il = inv(Qr),inv(Ql)
    identity = Matrix{ComplexF64}(I,n,n)
    zero = zeros(ComplexF64,n,n)
    coordinates = [Ir zero;zero Il]
    return map(lengths) do count
        rp,lp = Diagonal(mu.^count),Diagonal(nu.^count)
        amplitudes = [identity Ir*Ql*lp;Il*Qr*rp identity]
        forces = [-Fr -Fl*lp;Fr*rp Fl]
        scaled = forces*(amplitudes\coordinates)
        [P'*scaled[1:n,1:n]*P P'*scaled[1:n,n+1:2n]*P;
         P'*scaled[n+1:2n,1:n]*P P'*scaled[n+1:2n,n+1:2n]*P]
    end
end

function wave_workspace(context)
    empty_model = (;K=spzeros(ComplexF64,context.ndof,context.ndof),
        M=spzeros(ComplexF64,context.ndof,context.ndof),boundary_dof=context.ndof,
        boundary_sizes=context.sizes,internal_groups=UnitRange{Int}[])
    return F.prepare_chain_solver(empty_model)
end

function wave_solution(context,frequency;workspace=wave_workspace(context))
    omega = 2pi*frequency
    D = zeros(ComplexF64,context.ndof,context.ndof)
    r = context.ranges
    add_block!(D,reduced_dynamic_matrix(context.explicit[1],omega),r[1])
    add_block!(D,reduced_dynamic_matrix(context.explicit[2],omega),vcat(r[1],r[2]))
    # No frequency nudging: every component is evaluated at precisely omega.
    strip1,strip2 = wave_superelements(context.periodic,omega,(29,9);equilibration=context.equilibration)
    add_block!(D,strip1,vcat(r[2],r[3]))
    add_block!(D,reduced_dynamic_matrix(context.explicit[32],omega),vcat(r[3],r[4]))
    add_block!(D,strip2,vcat(r[4],r[5]))
    add_block!(D,reduced_dynamic_matrix(context.explicit[42],omega),vcat(r[5],r[6]))
    for (j,block) in enumerate(workspace.diagonal)
        block.K .= D[r[j],r[j]]
    end
    for j in eachindex(workspace.upper)
        workspace.upper[j].K .= D[r[j],r[j+1]]
        workspace.lower[j].K .= D[r[j+1],r[j]]
    end
    F.factor_chain!(workspace;stiffness=1,omega_squared=0)
    q = F.chain_solve(workspace,context.force)
    residual = norm(D*q-context.force)/norm(context.force)
    return (;response=dot(context.observation,q),q,residual)
end

function wave_sweep(context,frequencies;checkpoint=nothing,resume=true)
    response = zeros(ComplexF64,length(frequencies))
    steps,residuals = zeros(length(frequencies)),zeros(length(frequencies))
    start = 1
    workspace = wave_workspace(context)
    if resume && checkpoint!==nothing && isfile(checkpoint)
        saved = deserialize(checkpoint)
        if saved.frequencies==frequencies
            n = saved.completed
            response[1:n] .= saved.response
            steps[1:n] .= saved.steps
            residuals[1:n] .= saved.residuals
            start = n+1
        end
    end
    for i in start:length(frequencies)
        steps[i] = @elapsed begin
            result = wave_solution(context,frequencies[i];workspace)
            response[i],residuals[i] = result.response,result.residual
        end
        isfinite(response[i]) && residuals[i]<1e-5 || error("WFE solution failed at $(frequencies[i]) Hz.")
        if i==1 || i%20==0 || i==length(frequencies)
            @printf("[WFEM + GBMS FRF] %d/%d | %.1f Hz | %.2f s | residual %.3e\n",
                i,length(frequencies),frequencies[i],sum(steps),residuals[i])
            flush(stdout)
            checkpoint===nothing || serialize(checkpoint,(;frequencies,completed=i,
                response=response[1:i],steps=steps[1:i],residuals=residuals[1:i]))
        end
    end
    return (;frequencies,response,steps,residuals,elapsed=sum(steps),dof=context.ndof,solver=:wfe_alvaro_dsm)
end

# =============================================================================
# 4. COMPLETE FRF / ERROR PNG AND MEASURED TIMING TABLE
# =============================================================================

function save_comparison(output,full,reduced;assembly_time,reduction_time,gbms_dof)
    relative = abs.(reduced.response-full.response)./max.(abs.(full.response),eps())
    relative_l2 = norm(reduced.response-full.response)/norm(full.response)
    gain = 100*(1-reduced.elapsed/full.elapsed)
    fig = Figure(size=(1200,780),fontsize=16)
    a = Axis(fig[1,1];ylabel="Mobility [dB re 1 m/s/N]",title="Fuselage | same FE model, load and observation")
    b = Axis(fig[2,1];xlabel="Frequency [Hz]",ylabel="Relative error [%]")
    for (result,label,color) in ((full,"FE full",:black),(reduced,"WFEM + GBMS",:dodgerblue3))
        lines!(a,result.frequencies,20log10.(max.(2pi .* result.frequencies .* abs.(result.response),eps()));
            color,label,linewidth=1.6)
    end
    Legend(fig[0,1],a;orientation=:horizontal,tellwidth=false)
    lines!(b,full.frequencies,100relative;color=:firebrick3,linewidth=1.4)
    linkxaxes!(a,b)
    xlims!(a,first(full.frequencies),last(full.frequencies))
    save(joinpath(output,"full_vs_wfe_gbms_frf_error.png"),fig)
    rows = [("FE full",assembly_time,full.elapsed,assembly_time+full.elapsed,0.0),
            ("WFEM + GBMS",reduction_time,reduced.elapsed,reduction_time+reduced.elapsed,gain)]
    table = Figure(size=(1100,240),fontsize=17)
    for (j,label) in enumerate(("Method","Preparation [s]","FRF [s]","Total [s]","FRF time reduction [%]"))
        Label(table[1,j],label;font=:bold)
    end
    for (i,row) in enumerate(rows),(j,value) in enumerate(row)
        Label(table[i+1,j],j==1 ? value : @sprintf("%.2f",value))
    end
    save(joinpath(output,"full_vs_wfe_gbms_timing.png"),table)
    open(joinpath(output,"analysis.txt"),"w") do io
        println(io,"Same physical FE model and complete frequency grid; no mesh/load/observation changes.")
        println(io,"GBMS: CB interior modes + LCC interfaces enriched by the existing CB snapshots.")
        println(io,"WFEM: existing Alvaro wave modes, complete reduced wave basis, no frequency nudging.")
        println(io,"One wave spectrum per frequency supplies both DSM strips; exposed ports use block elimination.")
        println(io,"Head, door junction, first/last exceptional cells: reduced local dynamic condensation.")
        println(io,"Periodic strips: 29 and 9 identical cells; original 30/10 counts include the explicit end cells.")
        println(io,"FE DOF: ",full.dof,"; retained assembled GBMS DOF: ",gbms_dof,"; WFE coupled solve DOF: ",reduced.dof)
        println(io,"Preparation includes the cached original GBMS/snapshot preparation, not just the WFE conversion.")
        for row in rows
            @printf(io,"%-16s preparation %.3f s | FRF %.3f s | total %.3f s | FRF time reduction %.4f%%\n",row...)
        end
        @printf(io,"Complex FRF relative L2 error %.6f%% | maximum pointwise error %.6f%%\n",100relative_l2,100maximum(relative))
    end
    @printf("[WFEM + GBMS] full-band relL2 %.6f%% | maximum %.6f%% | FRF %.2f s | FE %.2f s | time reduction %.2f%%\n",
        100relative_l2,100maximum(relative),reduced.elapsed,full.elapsed,gain)
    return (;relative,relative_l2,gain,rows)
end

# =============================================================================
# 5. REUSE THE FE / GBMS CACHES, VALIDATE, THEN RUN THE COMPLETE GRID
# =============================================================================

function main(;frequencies=collect(20.0:0.2:200.0),reuse_cache=true,
              source_output=joinpath(@__DIR__,"figure","fig12","fields"),
              output=joinpath(@__DIR__,"figure","fig12","wfe_gbms"))
    BLAS.set_num_threads(4)
    mkpath(output)
    model = F.cached_physical_model(source_output;circumferential_divisions=32,reuse_cache=true)
    gbms,gbms_signature = F.cached_super_elements(model,source_output;nfixed=80,n_bar=4.0,
        fmax=200.0,junction_modes=(350,114),reuse_cache=true)
    reduction_setup = gbms.setup_time
    signature = (;version=3,gbms=gbms_signature,frequencies,closure=:equilibrated_alvaro_wave_dsm_no_nudge)
    context_path = joinpath(output,"wave_context.jls")
    cached = reuse_cache && isfile(context_path) ? deserialize(context_path) : nothing
    context = if cached!==nothing && cached.signature.gbms==gbms_signature
        cached.context
    else
        built = build_wave_context(model,gbms)
        serialize(context_path,(;signature,context=built))
        built
    end
    context = merge(context,(;equilibration=wave_equilibration(context.periodic)))
    serialize(context_path,(;signature,context))
    reference = deserialize(joinpath(source_output,"fe_reference.jls"))
    reference.physical==gbms_signature.physical || error("FE cache belongs to another physical model.")
    reference.full.frequencies==frequencies || error("FE cache does not contain the requested complete frequency grid.")
    result_path = joinpath(output,"complete_frf.jls")
    saved = reuse_cache && isfile(result_path) ? deserialize(result_path) : nothing
    reduced = if saved!==nothing && saved.signature==signature
        saved.reduced
    else
        # First compare the wave condensation with the same assembled reduced
        # problem; this isolates WFE errors from the GBMS truncation error.
        control = F.prepare_chain_solver(gbms)
        workspace = wave_workspace(context)
        errors = Float64[]
        for f in (20.0,33.2,86.8,107.0,123.0,177.8,189.6,200.0)
            F.factor_chain!(control;stiffness=1+im*model.eta,omega_squared=(2pi*f)^2)
            expected = dot(gbms.observation,F.chain_solve(control,gbms.force))
            seconds = @elapsed wave = wave_solution(context,f;workspace)
            discrepancy = abs(wave.response-expected)/max(abs(expected),eps())
            push!(errors,discrepancy)
            @printf("[WFE versus assembled GBMS] %.1f Hz | relative error %.3e | %.2f s\n",f,discrepancy,seconds)
            flush(stdout)
        end
        maximum(errors)<1e-4 || error("Wave condensation does not reproduce the same GBMS problem: $(maximum(errors)).")
        serialize(joinpath(output,"wave_validation.jls"),(;signature,errors,interface_error=context.interface_error,
            periodic_error=context.periodic_error,assembly_errors=context.assembly_errors))
        control = nothing
        gbms = nothing
        GC.gc()
        result = wave_sweep(context,frequencies;checkpoint=joinpath(output,"wfe_checkpoint.jls"),resume=false)
        serialize(result_path,(;signature,reduced=result))
        result
    end
    reduction_time = reduction_setup+context.setup_time
    comparison = save_comparison(output,reference.full,reduced;assembly_time=reference.assembly_time,
        reduction_time,gbms_dof=context.gbms_dof)
    return (;context,full=reference.full,reduced,comparison)
end

end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && FuselageWFEGBMS.main()
