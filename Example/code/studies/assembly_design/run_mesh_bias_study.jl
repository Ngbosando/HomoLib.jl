include(joinpath(@__DIR__, "AssemblyDesignStudy.jl"))
using .AssemblyDesignStudy
using Printf
using Statistics

"""
Bias of the linear mesh, measured on a spread of the design space instead of on
the two hand-written pilots. Every sampled candidate is run twice on the same
CAD, once in Tet4 and once in Tet10, so the difference is the element order and
nothing else. The result is what a Tet4 sweep of the whole space can claim.
"""

const COMPARED_QUANTITIES = [
    ("Fleche au point de charge", :pulley_displacement_mm),
    ("Deplacement maximal", :max_displacement_mm),
    ("Raideur d'assemblage", :fe_assembly_stiffness_MN_per_m),
    ("von Mises maximal", :max_von_mises_MPa),
    ("Premiere frequence propre", :first_natural_frequency_Hz),
    ("Transfert RMS", :transfer_rms_um_per_kN),
    ("Transmissibilite RMS", :transmissibility_rms),
]

"""
Sample stratified by the two rules that changed the shaft itself. A uniform draw
would answer for the average candidate, while the question is whether the linear
mesh still holds on a hollow section and on an overhung load, which are the two
shapes the earlier bias study never saw.
"""
mesh_bias_stratum(candidate) = (candidate.shaft_architecture, candidate.shaft_bore > 0.0)

function sample_cad_candidates(concepts, count::Int)
    compatible = [concept.candidate for concept in concepts
                  if cad_compatible(concept.candidate)]
    isempty(compatible) && error("The concept space holds no CAD-compatible candidate.")
    count >= length(compatible) && return compatible
    strata = unique(mesh_bias_stratum.(compatible))
    per_stratum = max(1, count ÷ length(strata))
    sampled = AssemblyCandidate[]
    for stratum in strata
        members = filter(c -> mesh_bias_stratum(c) == stratum, compatible)
        indices = unique(round.(Int, range(
            1, length(members); length = min(per_stratum, length(members)),
        )))
        append!(sampled, members[indices])
    end
    return sampled
end

function main_mesh_bias(; sample_size::Int = 30, max_candidates::Int = 20_000)
    # The campaign is the manufacturing envelope, not the size of the numerical
    # sample: sizing it on the sample would fail every candidate on budget.
    campaign = PrototypeCampaign()
    generated = generate_concept_space(
        nominal_candidate();
        campaign = PrototypeCampaign(),
        max_candidates = max_candidates,
        valid_only = true,
    )
    candidates = sample_cad_candidates(generated.concepts, sample_size)
    @printf("[bias] sampled candidates: %d\n", length(candidates))

    output_root = joinpath(@__DIR__, "output", "mesh_bias")
    mkpath(output_root)
    paired = NamedTuple[]
    for (index, candidate) in enumerate(candidates)
        @printf("[bias] candidate %d / %d : %s\n", index, length(candidates), candidate.id)
        rows = Dict{Int, Any}()
        for order in (1, 2)
            try
                run = run_candidate(
                    candidate;
                    output_root = output_root,
                    campaign = campaign,
                    element_order = order,
                )
                rows[order] = run.row
            catch error
                reason = first(split(sprint(showerror, error), '\n'))
                @printf("[bias] %s order %d rejected: %s\n", candidate.id, order, reason)
            end
        end
        haskey(rows, 1) && haskey(rows, 2) && push!(paired, (
            id = candidate.id, stratum = mesh_bias_stratum(candidate),
            linear = rows[1], quadratic = rows[2],
        ))
    end
    isempty(paired) && error("No candidate ran in both element orders.")
    @printf("[bias] paired candidates: %d\n", length(paired))

    csv_path = joinpath(output_root, "mesh_bias.csv")
    open(csv_path, "w") do io
        headers = ["id"]
        for (_, column) in COMPARED_QUANTITIES
            push!(headers, string(column, "_tet4"))
            push!(headers, string(column, "_tet10"))
            push!(headers, string(column, "_bias_pct"))
        end
        println(io, join(headers, ','))
        for pair in paired
            values = [pair.id]
            for (_, column) in COMPARED_QUANTITIES
                linear = getproperty(pair.linear, column)
                quadratic = getproperty(pair.quadratic, column)
                push!(values, string(linear))
                push!(values, string(quadratic))
                push!(values, string(100(linear - quadratic) / quadratic))
            end
            println(io, join(values, ','))
        end
    end

    println("\n[bias] Tet4 relative to Tet10, over ", length(paired), " candidates")
    println("  ", rpad("grandeur", 28), rpad("moyenne", 12), rpad("ecart-type", 12),
            rpad("min", 10), "max")
    for (label, column) in COMPARED_QUANTITIES
        biases = [100(getproperty(pair.linear, column) -
                      getproperty(pair.quadratic, column)) /
                  getproperty(pair.quadratic, column) for pair in paired]
        @printf("  %-28s%-12.2f%-12.2f%-10.2f%.2f\n", label, mean(biases),
                std(biases), minimum(biases), maximum(biases))
    end
    # Per stratum as well: the whole point of the sample is to show the linear
    # mesh holds on the shapes the first study never contained.
    for stratum in unique(pair.stratum for pair in paired)
        members = filter(pair -> pair.stratum == stratum, paired)
        @printf("
[bias] %s, arbre %s (%d candidats)
", stratum[1],
                stratum[2] ? "creux" : "plein", length(members))
        for (label, column) in COMPARED_QUANTITIES
            biases = [100(getproperty(pair.linear, column) -
                          getproperty(pair.quadratic, column)) /
                      getproperty(pair.quadratic, column) for pair in members]
            @printf("  %-28s%-12.2f%.2f
", label, mean(biases), std(biases))
        end
    end
    println("
[bias] dataset: ", csv_path)
    return (paired = paired, csv = csv_path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_mesh_bias()
end
