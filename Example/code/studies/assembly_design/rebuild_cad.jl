"""
Bring back the solids of a candidate the sweep chose not to keep.

A sweep writes the drawing, the numbers and the input, then deletes the solids:
five hundred assemblies are several gigabytes and this disk has around ten free.
Nothing is lost by that, because `candidate.toml` is the whole input to the
generator and the generator is deterministic. With `exploded` the parts are also
drawn pulled apart, which costs one more projection and is therefore asked for
rather than produced for every candidate of a sweep. Any candidate therefore comes back
as a FreeCAD document and two STEP files in a few seconds, and only the ones
actually chosen ever occupy room.

The files are rebuilt in the candidate's own directory, next to the numbers they
belong to, and can be deleted again at any time.
"""
function rebuild_candidate_cad(candidate_id::AbstractString;
                               sweep_root::AbstractString = joinpath(
                                   @__DIR__, "output", "cad_sweep",
                               ),
                               exploded::Bool = false)
    candidate_dir = joinpath(sweep_root, "candidates", candidate_id)
    isdir(candidate_dir) || error("No such candidate directory: $candidate_dir")
    config_path = joinpath(candidate_dir, "candidate.toml")
    isfile(config_path) || error("The candidate input is missing: $config_path")

    script_path = joinpath(@__DIR__, "freecad", "generate_assembly.py")
    environment = ["HOMOLIB_ASSEMBLY_CONFIG" => config_path]
    exploded && push!(environment, "HOMOLIB_ASSEMBLY_EXPLODED" => "1")
    command = addenv(Cmd([freecad_executable(), script_path]), environment...)
    elapsed = @elapsed run(command)
    products = (
        document = joinpath(candidate_dir, candidate_id * ".FCStd"),
        assembly_step = joinpath(candidate_dir, candidate_id * "_assembly.step"),
        shaft_step = joinpath(candidate_dir, candidate_id * "_shaft.step"),
        preview = joinpath(candidate_dir, candidate_id * "_freecad.svg"),
    )
    exploded && (products = merge(products, (
        exploded = joinpath(candidate_dir, candidate_id * "_exploded.svg"),
    )))
    for path in values(products)
        isfile(path) || error("FreeCAD did not rebuild: $path")
    end
    megabytes = sum(filesize(path) for path in values(products)) / 1.0e6
    @printf(
        "[cad] %s rebuilt in %.1f s, %.1f MB, in %s\n",
        candidate_id, elapsed, megabytes, candidate_dir,
    )
    return products
end

"""
Rebuild the solids of every design the study retained, read from the ranked
dataset rather than named by hand, so what is opened is what the selection
actually chose.
"""
function rebuild_selected_cad(; sweep_root::AbstractString = joinpath(
                                   @__DIR__, "output", "cad_sweep",
                               ),
                               column::AbstractString = "resolved_front")
    ranked = joinpath(sweep_root, "meta_explorer", "candidates_ranked.csv")
    isfile(ranked) || error("The ranked dataset is missing: $ranked")
    data, header = readdlm(ranked, ',', '\n'; header = true)
    columns = Dict(string(name) => index for (index, name) in enumerate(vec(header)))
    haskey(columns, column) || error("The ranked dataset has no column $column.")
    selected = [string(data[row, columns["id"]]) for row in axes(data, 1)
                if Int(data[row, columns[column]]) == 1]
    isempty(selected) && error("No candidate is flagged in $column.")
    return [rebuild_candidate_cad(id; sweep_root = sweep_root) for id in selected]
end

"""
Draw a candidate: the shaft on one sheet, the section through the assembly on the
other, as TechDraw pages written into its own FreeCAD document.

The solids have to be there, so a candidate the sweep stripped is rebuilt first.
The sheets replace any already in the document, which makes the call repeatable
while the dimensioning is being settled rather than piling up pages.

The DXF beside the document is a copy for anyone without FreeCAD. It carries the
line work and the dimensions but not the hatching of the cut faces, which the
exporter drops: the document is the drawing, the DXF is a print of it.
"""
function write_candidate_drawing(candidate_id::AbstractString;
                                 sweep_root::AbstractString = joinpath(
                                     @__DIR__, "output", "cad_sweep",
                                 ),
                                 campaign::PrototypeCampaign = PrototypeCampaign())
    candidate_dir = joinpath(sweep_root, "candidates", candidate_id)
    isdir(candidate_dir) || error("No such candidate directory: $candidate_dir")

    # The geometric tolerance on the housing bores is the misalignment the
    # bearings are allowed spread over the distance between them, so the drawing
    # needs the campaign limit. It is written back into the candidate input, which
    # is the one file both the generator and the drawing read, rather than passed
    # beside it: a sweep from before this existed then becomes drawable too.
    # The input is refreshed before anything is built, because the solids depend
    # on it too: the thread has to start early enough for the nut to reach, and
    # that allowance is part of the geometry and not of the drawing.
    reference = nominal_candidate()
    config_path = joinpath(candidate_dir, "candidate.toml")
    config = TOML.parsefile(config_path)
    config["geometry_m"]["thread_clamp_allowance"] = tolerance_stack(reference)
    # The lock nut, written into the same file for the same reason: a sweep from
    # before the catalogue existed carries a thread turned to the bearing seat
    # less a millimetre, which no nut is made for, and refreshing the input here
    # is what makes those candidates buildable rather than only drawable.
    nut = lock_nut(config["geometry_m"]["bearing_diameter"])
    config["candidate"]["lock_nut"] = nut.designation
    config["candidate"]["lock_washer"] = nut.washer
    config["geometry_m"]["tab_slot_width"] = nut.tab_width
    config["geometry_m"]["tab_slot_depth"] = nut.tab_depth
    config["geometry_m"]["lock_nut_thread"] = nut.thread
    config["geometry_m"]["lock_nut_pitch"] = nut.pitch
    config["geometry_m"]["lock_nut_width"] = nut.width
    config["geometry_m"]["lock_nut_across_flats"] = nut.across_flats
    config["geometry_m"]["lock_washer_outer"] = nut.washer_outer
    config["geometry_m"]["lock_washer_width"] = nut.washer_width
    config["limits"] = Dict(
        "bearing_misalignment_deg" => campaign.maximum_bearing_misalignment_deg,
        # What the geometric tolerances on the part are worked out from: the
        # balance grade fixes how far the driven surfaces may run out about the
        # bearing axis, and the speed sets what that grade allows.
        "balance_grade" => campaign.balance_grade,
        "maximum_operating_speed_rpm" => campaign.maximum_operating_speed_rpm,
    )
    open(config_path, "w") do io
        TOML.print(io, config; sorted = true)
    end

    # Always regenerated, and always with the exploded copies: the third sheet is
    # drawn from solids that live in the document, so a file left over from a
    # sweep would silently produce a two sheet set instead of three.
    rebuild_candidate_cad(candidate_id; sweep_root = sweep_root, exploded = true)

    script_path = joinpath(@__DIR__, "freecad", "part_drawing.py")
    command = addenv(Cmd([freecad_executable(), script_path]),
                     "HOMOLIB_DRAWING_DIR" => candidate_dir)
    elapsed = @elapsed run(command)
    products = (
        document = joinpath(candidate_dir, candidate_id * ".FCStd"),
        shaft_dxf = joinpath(candidate_dir, candidate_id * "_shaft_drawing.dxf"),
        assembly_dxf = joinpath(candidate_dir, candidate_id * "_assembly_drawing.dxf"),
        exploded_dxf = joinpath(candidate_dir, candidate_id * "_exploded_drawing.dxf"),
    )
    for path in values(products)
        isfile(path) || error("FreeCAD did not write: $path")
    end
    @printf("[drawing] %s drawn in %.1f s, in %s\n", candidate_id, elapsed, candidate_dir)
    return products
end
