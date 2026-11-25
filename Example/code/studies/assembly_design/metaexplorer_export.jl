"""
Axes of the explorer, cut to the six that separate designs which have already
been accepted.

Everything the study checks as a threshold is left out: bolt safety, thread
engagement, thermal growth, residual clearance, bearing life, chain margin,
misalignment and deflection are rejection criteria, so every candidate in the
file already satisfies them and an axis showing that separates nothing.

Of what remains, most measures repeat each other, and the rank correlations over
the five hundred solved candidates say which. The complexity index is the price
written twice, at 0.88. The transfer to the shaft output, at -0.89, and the
unbalance amplitude, at -0.81, are the resonance margin written twice; the
unbalance drops out on its own account as well, since it never exceeds a fifth of
a micron. The peak transmissibility is the least redundant of the three, at 0.62,
but no rule of the study uses it. Mass, price and margin are the three that stay,
joined by the amplitude the shaft reaches at its running speed under the residual
unbalance a balanced pulley may keep: correlated to the margin at -0.79, so a
third of its ranking is its own, and it is the only figure here that a reader can
hold against a vibration standard rather than against the other candidates.

Two inputs are kept rather than five, on the same evidence: the shaft
architecture explains a third of the deflection and the base family a sixth,
while the torque interface and the axial retention explain almost none of it and
act only on the price, which is already an axis. The last two columns are named for what they say rather than for how they are
computed. ResonanceMargin is how far the nearest critical speed sits beyond the
top operating speed, counted in multiples of it: zero means a resonance inside
the range, one means the nearest one is at twice the top speed. SelectedDesign
marks the architecture that survives the resolved front, so the answer can be
pulled rather than reconstructed.
"""
const METAEXPLORER_FIELDS = [
    ("in:Architecture", "shaft_architecture_code"),
    ("in:Base", "base_family_code"),
    ("out:Mass_kg", "rotating_mass_kg"),
    ("out:Market_EUR", "market_cost_EUR"),
    ("out:Unbalance_um", "unbalance_amplitude_um"),
    ("out:ResonanceMargin", "campbell_separation"),
    ("out:SelectedDesign", "resolved_front"),
]

"""
Read a dataset into a value matrix and a name to column index map. Raises when
the file is absent or when the header does not match the width of the body, which
is what a partially written row from an interrupted sweep looks like.
"""
function read_csv_table(path::AbstractString)
    isfile(path) || error("Assembly dataset not found: $path")
    data, header = readdlm(path, ',', '\n'; header = true)
    headers = string.(vec(header))
    size(data, 2) == length(headers) || error("Invalid assembly dataset shape.")
    return data, Dict(name => index for (index, name) in enumerate(headers))
end

"""
Render one cell for the explorer. Floating point values are cut to five
significant digits: the axes are read by eye in a browser, and full precision
only widens the file and makes two identical designs look different.
"""
metaexplorer_value(value::AbstractFloat) = string(round(value; sigdigits = 5))
metaexplorer_value(value) = string(value)

"""
Drop the axes that hold the same value for every candidate.

A parallel coordinates plot spends its width on axes, and one that every design
crosses at the same height carries no information while costing as much room as a
useful one. A single-row dataset keeps everything, since with one candidate every
axis is constant and dropping them all would leave nothing to show.
"""
function active_metaexplorer_fields(data, columns, fields = METAEXPLORER_FIELDS)
    size(data, 1) == 1 && return fields
    return filter(fields) do (_, source)
        values = Set(metaexplorer_value(data[row, columns[source]]) for row in axes(data, 1))
        return length(values) > 1
    end
end

"""
Write the small settings file the explorer page reads for its title and date,
with empty scale and tick overrides so it fits every axis to the data. Overwrites
any existing file.
"""
function write_metaexplorer_settings(path::AbstractString;
                                     study_name::AbstractString = "HomoLib Assembly Design")
    generated_at = Dates.format(now(), dateformat"yyyy-mm-dd HH:MM")
    open(path, "w") do io
        print(
            io,
            "{\"studyInfo\":{\"name\":\"$study_name\",",
            "\"date\":\"Generated $generated_at\"},",
            "\"dimScales\":{},\"dimTicks\":{},\"dimMark\":{}}",
        )
    end
    return path
end

"""
Bundle a solved dataset for the explorer: the axes, and the four figures of every
candidate copied under the page root.

The images are copied rather than referenced because the page is served over HTTP
from its own directory and cannot reach outside it. That doubles their disk cost,
which is why they are rendered small. The image directory is emptied first, so a
smaller run never leaves the pictures of a larger one behind.

Raises when the page is not where it is expected, when the dataset lacks a column
an axis needs, when an image file is missing, or when no axis varies at all.
"""
function export_metaexplorer_dataset(
    source_csv::AbstractString;
    explorer_root::AbstractString = joinpath(@__DIR__, "MetaExplorer"),
    allow_missing_images::Bool = false,
)
    isfile(joinpath(explorer_root, "index.html")) ||
        error("MetaExplorer index.html not found below $explorer_root.")

    data, columns = read_csv_table(source_csv)
    required_columns = vcat(
        ["id", "geometry_image", "response_image", "fatigue_image"],
        [source for (_, source) in METAEXPLORER_FIELDS],
    )
    missing_columns = filter(name -> !haskey(columns, name), required_columns)
    isempty(missing_columns) ||
        error("Assembly dataset is missing columns: $(join(missing_columns, ", ")).")
    active_fields = active_metaexplorer_fields(data, columns)
    isempty(active_fields) && error("MetaExplorer requires at least one varying quantity.")

    # Every source is checked before a single copied one is removed. Emptying
    # the directory first and discovering a missing source in the loop destroys
    # a good bundle to build a worse one, and leaves nothing to serve: a run
    # whose sources had been deleted wiped the whole exported copy and then
    # stopped on the first file it could not find.
    image_columns = ("geometry_image", "response_image", "fatigue_image",
                     "campbell_image")
    absent = Dict(name => 0 for name in image_columns)
    for row in axes(data, 1), name in image_columns
        isfile(string(data[row, columns[name]])) || (absent[name] += 1)
    end
    missing_total = sum(values(absent))
    if missing_total > 0
        report = join(["$(count) $(name)" for (name, count) in sort(collect(absent))
                       if count > 0], ", ")
        allow_missing_images || error(
            "$missing_total image files the dataset names are not on disk " *
            "($report). Re-run the sweep to draw them again, or pass " *
            "allow_missing_images = true to bundle what is there.",
        )
        @warn "Bundling without $missing_total images ($report)."
    end

    bundle_dir = joinpath(explorer_root, "design_explorer_data", "AssemblyDesign")
    images_dir = joinpath(bundle_dir, "images")
    mkpath(images_dir)
    for path in readdir(images_dir; join = true)
        isfile(path) && rm(path)
    end
    output_csv = joinpath(bundle_dir, "data.csv")
    output_headers = vcat(
        ["Name"],
        [target for (target, _) in active_fields],
        ["imgGeometry", "imgCampbell", "imgResponse", "imgFatigue"],
    )

    open(output_csv, "w") do io
        println(io, join(output_headers, ','))
        for row in axes(data, 1)
            candidate_id = string(data[row, columns["id"]])
            geometry_source = string(data[row, columns["geometry_image"]])
            response_source = string(data[row, columns["response_image"]])
            fatigue_source = string(data[row, columns["fatigue_image"]])
            campbell_source = string(data[row, columns["campbell_image"]])
            image_root = "./design_explorer_data/AssemblyDesign/images/"
            geometry_extension = splitext(geometry_source)[2]
            geometry_name = candidate_id * "_geometry" * geometry_extension
            response_name = candidate_id * "_response.png"
            fatigue_name = candidate_id * "_fatigue.png"
            campbell_name = candidate_id * "_campbell.png"
            # A cell is left empty rather than pointing at a picture that is not
            # there: the page draws a blank where an image is missing and stays
            # usable, and a broken link would only look like a page fault.
            drawn = String[]
            for (source, target) in ((geometry_source, geometry_name),
                                     (response_source, response_name),
                                     (fatigue_source, fatigue_name),
                                     (campbell_source, campbell_name))
                if isfile(source)
                    cp(source, joinpath(images_dir, target); force = true)
                    push!(drawn, image_root * target)
                else
                    push!(drawn, "")
                end
            end

            numeric_values = [metaexplorer_value(data[row, columns[source]])
                              for (_, source) in active_fields]
            values = vcat(
                [candidate_id],
                numeric_values,
                [drawn[1], drawn[4], drawn[2], drawn[3]],
            )
            println(io, join(values, ','))
        end
    end

    settings_path = write_metaexplorer_settings(joinpath(bundle_dir, "settings.json"))
    println("[MetaExplorer] dataset: ", output_csv)
    return (
        csv = output_csv,
        settings = settings_path,
        images = images_dir,
        candidate_count = size(data, 1),
        missing_images = missing_total,
    )
end
