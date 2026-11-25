"""
Everything that must hold for one candidate's results to be worth writing down.

The checks are physical before they are numerical: the reactions must balance the
applied load, the transmitted force must equal it at zero frequency, the
constraint residuals must vanish and the fields must be finite. A model can be
finite, converged and still wrong, so the balances are what actually catch a
mistake in the load vector or the support chain.

Raises on the first failure with the offending figure in the message, which in a
batch is caught and logged as a rejection rather than stopping the sweep.
"""
function validate_run_result(candidate::AssemblyCandidate, cad, mesh::AssemblyMesh,
                             result::AssemblyStaticResult, frf::AssemblyFRFResult)
    size(mesh.nodes, 1) > 0 || error("The generated shaft mesh has no nodes.")
    size(mesh.elements, 1) > 0 || error("The generated shaft mesh has no tetrahedra.")
    all(isfinite, result.displacement) || error("The displacement field is not finite.")
    all(isfinite, result.von_mises) || error("The stress field is not finite.")
    result.shaft_mass > 0.0 || error("The computed shaft mass must be positive.")
    result.max_displacement > 0.0 || error("The loaded shaft has zero displacement.")
    result.max_von_mises > 0.0 || error("The loaded shaft has zero von Mises stress.")
    result.support_constraint_error < 1.0e-10 ||
        error("The bearing support constraint error is $(result.support_constraint_error) m.")
    length(frf.natural_frequencies) >= 6 ||
        error("The assembly FRF contains fewer than six modes.")
    all(isfinite, frf.receptance) || error("The assembly FRF is not finite.")
    all(>(0.0), frf.receptance) || error("The assembly FRF is not strictly positive.")
    all(isfinite, frf.transfer_receptance) ||
        error("The pulley to output transfer is not finite.")
    all(>(0.0), frf.force_transmissibility) ||
        error("The force transmissibility is not strictly positive.")
    # Static equilibrium: the belt force has nowhere to go but the two housings,
    # so the transmissibility must start at one. This checks the modal basis,
    # the mode acceleration correction and the support springs at once.
    frf.transmissibility_static_error < 5.0e-3 ||
        error("The transmitted force misses static equilibrium by " *
              "$(frf.transmissibility_static_error).")
    frf.modal_constraint_error < 1.0e-7 ||
        error("The modal bearing-constraint error is $(frf.modal_constraint_error).")
    frf.modal_residual < 1.0e-5 ||
        error("The constrained modal residual is $(frf.modal_residual).")

    applied_load = collect(candidate.pulley.radial_force)
    balance_error = norm(collect(result.reaction) .+ applied_load) / norm(applied_load)
    balance_error < 5.0e-6 ||
        error("The static force balance error is $(balance_error).")

    required_files = (
        cad.paths.fcstd,
        cad.paths.assembly_step,
        cad.paths.shaft_step,
        cad.paths.preview,
        mesh.msh_path,
        result.vtk_path,
    )
    all(isfile, required_files) || error("One or more candidate artifacts are missing.")
    return nothing
end

"""
One candidate from its parameters to its row: fabricability, CAD, mesh, static
solve, modal transfer, thermal cases, figures, dataset row.

The screens come first and raise before anything expensive is built, so an
unfabricable or CAD-incompatible candidate costs microseconds. Everything after
that writes to `output_root`: the solids and the mesh in the candidate's own
directory, the three figures under `meta_explorer/`.

With `keep_artifacts` false the solids, mesh and field file are deleted once the
row has been read from them, which is what makes a sweep of hundreds fit on a
small disk; the input file stays, so the geometry can be rebuilt later. Raises if
any stage fails, including the CAD interference gate.
"""
function run_candidate(candidate::AssemblyCandidate;
                       output_root::AbstractString = joinpath(@__DIR__, "output"),
                       campaign::PrototypeCampaign = PrototypeCampaign(),
                       element_order::Int = 2,
                       keep_artifacts::Bool = true)
    validate_candidate(candidate)
    assessment = assess_concept(candidate, campaign)
    assessment.valid || error(
        "Candidate $(candidate.id) failed the fabricability checks: " *
        join(assessment.violations, ", "),
    )
    cad_compatible(candidate) || error(
        "Candidate $(candidate.id) is conceptually valid but is not covered by the current " *
        "FreeCAD template. Select a CAD-compatible concept before meshing.",
    )
    candidate_dir = joinpath(output_root, "candidates", candidate.id)
    mkpath(candidate_dir)

    @printf("[assembly:%s] FreeCAD generation\n", candidate.id)
    cad = generate_freecad_assembly(candidate, candidate_dir)
    @printf("[assembly:%s] Gmsh shaft mesh\n", candidate.id)
    mesh = mesh_shaft(
        candidate, cad.paths.shaft_step, candidate_dir; element_order = element_order,
    )
    @printf("[assembly:%s] HomoLib static solve\n", candidate.id)
    # The housings enter the model with the mass the CAD generator produced, so
    # their own resonance is present instead of being hidden by a massless spring.
    housing = support_masses(cad.paths.volumes, candidate.density)
    finite_element_data = assemble_shaft_system(
        candidate, mesh; support_mass_a = housing.a, support_mass_b = housing.b,
    )
    result = solve_shaft_static(candidate, mesh, candidate_dir, finite_element_data)
    @printf("[assembly:%s] HomoLib modal FRF\n", candidate.id)
    frf = solve_shaft_frf(
        candidate, mesh, finite_element_data.system, result.displacement,
    )
    @printf("[assembly:%s] thermal load case\n", candidate.id)
    thermal = solve_thermal_cases(
        candidate, mesh, finite_element_data, campaign.shaft_temperature_rise,
    )
    validate_run_result(candidate, cad, mesh, result, frf)
    # A deep groove ball bearing only takes a few minutes of arc between its
    # rings before it loads their edges instead of the raceway. The limit was
    # declared by the campaign and computed by the solver but never applied,
    # which left it as a reported number rather than a rule.
    misalignment = max(result.misalignment_a, result.misalignment_b)
    misalignment <= deg2rad(campaign.maximum_bearing_misalignment_deg) || error(
        "The bearing seats tilt by $(rad2deg(misalignment)) degrees, over the " *
        "$(campaign.maximum_bearing_misalignment_deg) the bearing accepts.",
    )

    geometry_image = write_geometry_preview(
        candidate,
        cad.paths.preview,
        joinpath(output_root, "meta_explorer", "geometries"),
    )
    response_image = write_response_plot(
        candidate, frf, joinpath(output_root, "meta_explorer", "curves"),
    )
    fatigue_image = write_fatigue_plot(
        candidate, joinpath(output_root, "meta_explorer", "curves");
        campaign = campaign,
    )
    campbell_image = write_campbell_plot(
        candidate, frf, joinpath(output_root, "meta_explorer", "curves"),
    )
    row = dataset_row(
        candidate, cad, mesh, result, frf, finite_element_data,
        geometry_image, response_image, fatigue_image, campbell_image;
        campaign = campaign,
        thermal_case = thermal,
    )
    @printf(
        "[assembly:%s] nodes=%d tets=%d max|u|=%.4g mm maxVM=%.4g MPa f1=%.2f Hz total=%.2f s\n",
        candidate.id,
        size(mesh.nodes, 1),
        size(mesh.elements, 1),
        1.0e3result.max_displacement,
        1.0e-6result.max_von_mises,
        frf.natural_frequencies[1],
        row.total_time_s,
    )
    if !keep_artifacts
        # A broad sweep writes 1.9 MB per candidate in mesh and field files. The
        # row and the images are the deliverable, so the heavy artefacts go once
        # they have been read.
        for path in (mesh.msh_path, result.vtk_path, cad.paths.assembly_step,
                     cad.paths.shaft_step, cad.paths.fcstd)
            isfile(path) && rm(path)
        end
    end
    return (
        candidate = candidate,
        cad = cad,
        mesh = mesh,
        result = result,
        frf = frf,
        finite_element_data = finite_element_data,
        row = row,
    )
end

"""
Run a list of candidates and collect their rows into one dataset.

Rows are appended as they are produced rather than at the end, so an interrupted
sweep keeps everything it had computed. With `resume` the identifiers already in
the file are skipped and their figures left alone; without it the file and the
figures are wiped first. That distinction matters: wiping on resume would leave
the kept rows pointing at pictures that no longer exist.

With `stop_on_error` false a failing candidate is a result, not a crash: it is
logged to `rejected.csv` and the sweep carries on. Raises only if nothing at all
was solved and nothing was resumed.
"""
function run_design_study(candidates::AbstractVector{<:AssemblyCandidate};
                          output_root::AbstractString = joinpath(@__DIR__, "output"),
                          campaign::PrototypeCampaign = PrototypeCampaign(),
                          stop_on_error::Bool = true,
                          element_order::Int = 2,
                          keep_artifacts::Bool = true,
                          resume::Bool = false)
    isempty(candidates) && error("At least one assembly candidate is required.")
    mkpath(output_root)
    for subdirectory in ("geometries", "curves")
        generated_directory = joinpath(output_root, "meta_explorer", subdirectory)
        mkpath(generated_directory)
        # Resuming keeps the images of the rows already on disk: wiping them
        # would leave the kept rows without their pictures.
        resume && continue
        for path in readdir(generated_directory; join = true)
            isfile(path) && splitext(path)[2] in (".png", ".svg") && rm(path)
        end
    end
    meta_dir = joinpath(output_root, "meta_explorer")
    mkpath(meta_dir)
    csv_path = joinpath(meta_dir, "candidates.csv")
    # Resume: the rows already on disk are kept and their candidates skipped, so
    # a long sweep can be extended without recomputing anything.
    solved = Set{String}()
    if resume && isfile(csv_path)
        for (index, line) in enumerate(eachline(csv_path))
            index == 1 && continue
            push!(solved, first(split(line, ',')))
        end
        println("[assembly] resuming, ", length(solved), " candidates already solved")
    elseif isfile(csv_path)
        rm(csv_path)
    end
    runs = []
    rows = NamedTuple[]
    failures = NamedTuple{(:id, :reason), Tuple{String, String}}[]
    for (index, candidate) in enumerate(candidates)
        candidate.id in solved && continue
        @printf("[assembly] candidate %d / %d
", index, length(candidates))
        if stop_on_error
            run = run_candidate(
                candidate; output_root = output_root, campaign = campaign,
                element_order = element_order, keep_artifacts = keep_artifacts,
            )
            push!(runs, run)
            push!(rows, run.row)
            append_dataset_row(csv_path, run.row)
            continue
        end
        # In a batch a rejected candidate is a result, not a crash: it is logged
        # and the sweep carries on.
        try
            run = run_candidate(
                candidate; output_root = output_root, campaign = campaign,
                element_order = element_order, keep_artifacts = keep_artifacts,
            )
            push!(runs, run)
            push!(rows, run.row)
            # Appended as it goes: a six-hour sweep must not lose everything on
            # an interruption.
            append_dataset_row(csv_path, run.row)
        catch error
            reason = first(split(sprint(showerror, error), '
'))
            @printf("[assembly] %s rejected: %s
", candidate.id, reason)
            push!(failures, (id = candidate.id, reason = reason))
        end
    end
    isempty(runs) && isempty(solved) && error("Every candidate of the study failed.")
    metadata_path = write_dataset_metadata(joinpath(meta_dir, "metadata.toml"), length(rows))
    if !isempty(failures)
        failure_path = joinpath(meta_dir, "rejected.csv")
        open(failure_path, "w") do io
            println(io, "id,reason")
            for failure in failures
                println(io, failure.id, ',', replace(failure.reason, ',' => ';'))
            end
        end
        println("[assembly] rejected: ", length(failures), " -> ", failure_path)
    end
    println("[assembly] dataset: ", csv_path, "  (", length(rows), " candidates)")
    return (runs = runs, csv = csv_path, metadata = metadata_path,
            failures = failures)
end

