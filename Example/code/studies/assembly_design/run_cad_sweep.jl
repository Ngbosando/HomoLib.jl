include(joinpath(@__DIR__, "AssemblyDesignStudy.jl"))
using .AssemblyDesignStudy
using DelimitedFiles
using Printf

"""
The whole selection funnel, from the combinations the grammar can write to the
architectures nothing else dominates.

Stage one and two are analytical and cost microseconds per candidate: the
dimension chain, the kinematics, the budget, the strength, the bearing life, the
bolting, the thermal growth, the fatigue, then the interference screen that asks
whether a mode would sit inside the operating range. Stage three is CAD, mesh and
finite element, and costs seconds, so it only sees what survived. Stage four
compares the survivors on the objectives that are genuine trade-offs.

Stage three runs in Tet4: the paired study over the design families showed the
linear mesh reproduces the load point deflection, the assembly stiffness and the
natural frequencies of the quadratic one without bias, with a scatter of about
four per cent, which separates architectures that differ by tens of per cent. The
local von Mises is not converged in Tet4 and is not used as a criterion. The heavy
artefacts are removed once the row is written, since the sweep would otherwise put
gigabytes of meshes and fields on a disk that has little room left.
"""
function main_sweep(; max_candidates::Int = 20_000,
                      element_order::Int = 1,
                      limit::Int = typemax(Int),
                      resume::Bool = true,
                      export_explorer::Bool = true)
    campaign = PrototypeCampaign()
    generated = generate_concept_space(
        nominal_candidate();
        campaign = campaign,
        max_candidates = max_candidates,
        valid_only = true,
    )
    @printf(
        "[sweep] examined %d, feasible %d, clear of the operating range %d\n",
        generated.examined, generated.stage_one_passed, generated.stage_two_passed,
    )
    @printf(
        "[sweep] the critical speed screen alone removed %d of the %d feasible (%.1f %%)\n",
        generated.stage_one_passed - generated.stage_two_passed,
        generated.stage_one_passed,
        100(generated.stage_one_passed - generated.stage_two_passed) /
        max(generated.stage_one_passed, 1),
    )
    candidates = [concept.candidate for concept in generated.concepts
                  if cad_compatible(concept.candidate)]
    length(candidates) > limit && (candidates = candidates[1:limit])
    @printf("[sweep] candidates sent to the finite element stage: %d\n", length(candidates))

    output_root = joinpath(@__DIR__, "output", "cad_sweep")
    started = time()
    study = run_design_study(
        candidates;
        output_root = output_root,
        campaign = campaign,
        stop_on_error = false,
        element_order = element_order,
        keep_artifacts = false,
        resume = resume,
    )
    elapsed = time() - started
    @printf(
        "[sweep] %d solved, %d rejected, %.1f min, %.2f s per candidate\n",
        length(study.runs), length(study.failures), elapsed / 60,
        elapsed / length(candidates),
    )

    ranked = write_pareto_dataset(study.csv)
    # The counts come from the dataset and not from this invocation: a resumed
    # sweep only holds the candidates it added, while the funnel has to describe
    # everything that was solved. The gate has already read that file and judged
    # every row against all three acceptance conditions, so its counts are taken
    # rather than one of them recomputed here on its own.
    solved = ranked.solved
    confirmed = ranked.accepted
    funnel = write_selection_funnel(
        joinpath(dirname(study.csv), "selection_funnel.csv");
        combinations = grammar_combination_count(),
        examined = generated.examined,
        stage_one_passed = generated.stage_one_passed,
        stage_two_passed = generated.stage_two_passed,
        solved = solved,
        confirmed = confirmed,
        front_size = ranked.resolved_size,
        operating_speed_rpm = campaign.maximum_operating_speed_rpm,
    )
    @printf("[sweep] accepted %d of the %d solved\n", confirmed, solved)
    for (rule, refused) in sort(collect(ranked.refused); by = last, rev = true)
        refused > 0 && @printf("[sweep]   refused on %s: %d\n", rule, refused)
    end
    @printf("[sweep] Pareto front: %d architectures\n", ranked.front_size)
    println("[sweep] funnel: ", funnel)
    # The explorer copy is presentation and is rebuilt whole every time it is
    # written, so on a run split into slices it costs its own size again on each
    # one, in free space that has to exist at that moment and not merely at the
    # end. A run of two thousand died on that transient with the final dataset
    # comfortably within the disk. Off during the slices, once when the sweep is
    # actually over.
    explorer = export_explorer ? export_metaexplorer_dataset(ranked.path) : nothing
    explorer === nothing ? println("[sweep] explorer non exporte (tranche)") :
                           println("[sweep] MetaExplorer: ", explorer.csv)
    return (study = study, ranked = ranked, funnel = funnel, explorer = explorer)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_sweep()
end
