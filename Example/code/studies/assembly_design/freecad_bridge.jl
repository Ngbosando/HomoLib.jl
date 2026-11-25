const FREECAD_EXECUTABLE_CANDIDATES = (
    raw"C:\Program Files\FreeCAD 1.1\bin\FreeCADCmd.exe",
    raw"C:\Program Files\FreeCAD 1.0\bin\FreeCADCmd.exe",
    raw"C:\Program Files\FreeCAD 0.21\bin\FreeCADCmd.exe",
)

"""
Path to the headless FreeCAD binary, taken from `PATH` when it is there and
otherwise from the installed versions in descending order. Raises when none is
found, since every candidate needs it and failing at the first one is clearer
than failing at the five hundredth.
"""
function freecad_executable()
    from_path = Sys.which("FreeCADCmd")
    from_path === nothing || return from_path
    for executable in FREECAD_EXECUTABLE_CANDIDATES
        isfile(executable) && return executable
    end
    error("FreeCAD was not found. Install FreeCAD or add it to PATH.")
end

"""
The entire input of the CAD generator, as a plain dictionary: the arrangement
choices as strings, the dimensions in metres, the pulley interface, and the axial
ranges already resolved from the stack layout.

Everything the generator needs is in here and nothing else is, which is what
makes a candidate reproducible from its file alone long after the sweep deleted
its solids.
"""
function candidate_config(candidate::AssemblyCandidate, output_dir::AbstractString;
                          campaign::PrototypeCampaign = PrototypeCampaign())
    ranges = shaft_ranges(candidate)
    return Dict(
        "candidate" => Dict(
            "id" => candidate.id,
            "lock_nut" => lock_nut(candidate.bearing_diameter).designation,
            "lock_washer" => lock_nut(candidate.bearing_diameter).washer,
            "bearing_reference" => candidate.bearing_reference,
            "support_family" => candidate.support_family,
            "base_family" => string(candidate.base_family),
            "bearing_arrangement" => string(candidate.bearing_arrangement),
            "shaft_architecture" => string(candidate.shaft_architecture),
            "locating_bearing" => string(candidate.locating_bearing),
            "stack_layout" => string(candidate.stack_layout),
            "torque_interface" => string(candidate.torque_interface),
            "axial_retention" => string(candidate.axial_retention),
            "retention_side" => string(candidate.retention_side),
        ),
        "geometry_m" => Dict(
            "bearing_diameter" => candidate.bearing_diameter,
            "bearing_outer_diameter" => candidate.bearing_outer_diameter,
            "bearing_width" => candidate.bearing_width,
            "shaft_length" => candidate.shaft_length,
            "shaft_bore" => candidate.shaft_bore,
            "shoulder_diameter" => candidate.shoulder_diameter,
            "shoulder_width" => candidate.shoulder_width,
            "spacer_length" => candidate.spacer_length,
            "spacer_outer_diameter" => candidate.spacer_outer_diameter,
            "axis_height" => candidate.axis_height,
            "base_width" => candidate.base_width,
            "base_thickness" => candidate.base_thickness,
            "base_margin" => candidate.base_margin,
            "support_foot_width" => candidate.support_foot_width,
            "support_foot_length" => candidate.support_foot_length,
            "support_foot_thickness" => candidate.support_foot_thickness,
            "support_web_width" => candidate.support_web_width,
            "support_outer_diameter" => candidate.support_outer_diameter,
            "mounting_hole_diameter" => candidate.mounting_hole_diameter,
            "washer_outer_diameter" => candidate.washer_outer_diameter,
            "washer_width" => candidate.washer_width,
            "nut_across_flats" => candidate.nut_across_flats,
            "nut_width" => candidate.nut_width,
            "thread_pitch" => candidate.thread_pitch,
            # How far the thread has to start before the face the nut bears on.
            # The stack it clamps is measured by other parts, so at its shortest
            # the nut arrives early; without this it lands on the plain diameter
            # in front of the thread, bottoms there and clamps nothing. The
            # figure is the chain the study already closes on, not a fresh guess
            # at which contributors matter: the same worst case the screen uses.
            "thread_clamp_allowance" => tolerance_stack(candidate),
            # The nut the drawing has to name and the CAD has to draw, chosen
            # once so both sides quote the same catalogue part.
            "lock_nut_thread" => lock_nut(candidate.bearing_diameter).thread,
            "lock_nut_pitch" => lock_nut(candidate.bearing_diameter).pitch,
            "lock_nut_width" => lock_nut(candidate.bearing_diameter).width,
            "lock_nut_across_flats" => lock_nut(candidate.bearing_diameter).across_flats,
            "lock_washer_outer" => lock_nut(candidate.bearing_diameter).washer_outer,
            "lock_washer_width" => lock_nut(candidate.bearing_diameter).washer_width,
            # The tab washer goes under the nut and is what actually stops it
            # turning, so its slot follows the nut and is not a fixed size.
            "tab_slot_width" => lock_nut(candidate.bearing_diameter).tab_width,
            "tab_slot_depth" => lock_nut(candidate.bearing_diameter).tab_depth,
            "floating_ring_clearance" => candidate.floating_ring_clearance,
        ),
        "pulley_interface_m" => Dict(
            "bore" => candidate.pulley.bore,
            "hub_length" => candidate.pulley.hub_length,
            "outer_diameter" => candidate.pulley.outer_diameter,
            "hub_outer_diameter" => candidate.pulley.hub_outer_diameter,
            "rim_radial_thickness" => candidate.pulley.rim_radial_thickness,
            "web_thickness" => candidate.pulley.web_thickness,
            "groove_count" => candidate.pulley.groove_count,
            "groove_width" => candidate.pulley.groove_width,
            "groove_depth" => candidate.pulley.groove_depth,
            "key_width" => candidate.pulley.key_width,
            "key_depth" => candidate.pulley.key_depth,
        ),
        "ranges_m" => Dict(
            name => collect(value) for (name, value) in pairs(ranges)
        ),
        # What the analysis will not tolerate, so the drawing can quote it instead
        # of inventing a number: the geometric tolerance on the housing bores is
        # this angle spread over the bearing span, and nothing else.
        "limits" => Dict(
            "bearing_misalignment_deg" => campaign.maximum_bearing_misalignment_deg,
        ),
        "paths" => Dict("output_dir" => abspath(output_dir)),
    )
end

"""
Write that input as TOML beside the products, creating the directory if needed.

The file is only rewritten when its content would change, so an unchanged
candidate keeps its timestamp and the CAD cache stays valid: rewriting an
identical file would make every downstream product look stale.
"""
function write_candidate_config(candidate::AssemblyCandidate, output_dir::AbstractString)
    mkpath(output_dir)
    path = joinpath(output_dir, "candidate.toml")
    content = sprint() do io
        TOML.print(io, candidate_config(candidate, output_dir); sorted = true)
    end
    if !isfile(path) || read(path, String) != content
        open(path, "w") do io
            write(io, content)
        end
    end
    return path
end

"""
Run the CAD generator on one candidate and return the paths it produced.

Products are reused when all of them are newer than both the input and the
generator script, which makes re-running a study cheap. Otherwise the previous
products are deleted before the run, so a rejected candidate can never be taken
for a successful one because stale files are still on disk.

The generator exits non-zero when its interference and contact gate rejects the
assembly, so this raises on a geometrically invalid candidate rather than
returning something the mesher would choke on later.
"""
function generate_freecad_assembly(candidate::AssemblyCandidate,
                                   output_dir::AbstractString)
    validate_candidate(candidate)
    config_path = write_candidate_config(candidate, output_dir)
    script_path = joinpath(@__DIR__, "freecad", "generate_assembly.py")
    paths = (
        config = config_path,
        fcstd = joinpath(output_dir, candidate.id * ".FCStd"),
        assembly_step = joinpath(output_dir, candidate.id * "_assembly.step"),
        shaft_step = joinpath(output_dir, candidate.id * "_shaft.step"),
        preview = joinpath(output_dir, candidate.id * "_freecad.svg"),
        manifest = joinpath(output_dir, candidate.id * "_manifest.json"),
        volumes = joinpath(output_dir, candidate.id * "_volumes.toml"),
    )

    products = (paths.fcstd, paths.assembly_step, paths.shaft_step, paths.preview,
                paths.manifest, paths.volumes)
    cache_is_current = all(isfile, products) &&
        all(mtime(path) >= max(mtime(config_path), mtime(script_path)) for path in products)
    if cache_is_current
        println("[FreeCAD] reuse cached CAD for ", candidate.id)
        return (paths = paths, elapsed = 0.0)
    end

    executable = freecad_executable()
    command = addenv(
        Cmd([executable, script_path]),
        "HOMOLIB_ASSEMBLY_CONFIG" => config_path,
    )
    # Remove the previous products, so a rejected candidate can never be mistaken
    # for a successful run because stale files are still on disk.
    for path in products
        isfile(path) && rm(path)
    end
    # The FreeCAD script exits with a non-zero code when the interference and
    # contact gate rejects the candidate, so this call raises on a bad assembly.
    elapsed = @elapsed run(command)
    for path in values(paths)
        isfile(path) || error("FreeCAD did not create expected file: $path")
    end
    return (paths = paths, elapsed = elapsed)
end

"""
Mass of the two bearing supports, read from the volumes the CAD script wrote.

The finite element model meshes the shaft alone, so the housings would otherwise
enter it as stiffness without inertia and their own modes would be invisible.
Reading the volume the generator actually produced keeps the mass consistent with
the geometry that was drawn, and makes it follow the support family: a pedestal
does not weigh what a flange unit weighs.
"""
function support_masses(volumes_path::AbstractString, density::Float64)
    isfile(volumes_path) || error("CAD volume table not found: $volumes_path")
    volumes = TOML.parsefile(volumes_path)["volumes_mm3"]
    read_mass(name) = begin
        haskey(volumes, name) || error("The CAD volume table has no solid $name.")
        # Cubic millimetres to cubic metres.
        return density * 1.0e-9 * Float64(volumes[name])
    end
    return (a = read_mass("SupportA"), b = read_mass("SupportB"))
end
