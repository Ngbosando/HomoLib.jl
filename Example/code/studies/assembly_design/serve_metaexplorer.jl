include(joinpath(@__DIR__, "AssemblyDesignStudy.jl"))
using .AssemblyDesignStudy

"""
Bundle the latest sweep for the explorer and serve the page locally.

The ranked dataset is used rather than the raw one, so the front and the retained
design are available as axes: without them a reader has to rebuild the selection
by eye. Falls back to the raw dataset when the ranking has not been run, which is
the state a sweep is in while it is still going.

Serves what has already been bundled. Bundling is a separate act and not a side
effect of starting a server: the export empties the copied images before it
writes them, so a server that rebundled on every start turned any trouble with
the sources into the loss of a working bundle. Pass `bundle = true` after a
sweep, or when the dataset is newer than the bundle and the page has to catch up.

Blocks on the HTTP server until interrupted. Python is used for that and for
nothing else.
"""
function main_server(; port::Int = 8765, bundle::Bool = false)
    sweep_dir = joinpath(@__DIR__, "output", "cad_sweep", "meta_explorer")
    ranked = joinpath(sweep_dir, "candidates_ranked.csv")
    dataset_csv = isfile(ranked) ? ranked : joinpath(sweep_dir, "candidates.csv")
    isfile(dataset_csv) ||
        error("No sweep dataset below $sweep_dir. Run run_cad_sweep.jl first.")
    isfile(ranked) ||
        println("[MetaExplorer] ranking not found, serving the unranked dataset")
    explorer_root = joinpath(@__DIR__, "MetaExplorer")
    bundle_csv = joinpath(explorer_root, "design_explorer_data", "AssemblyDesign",
                          "data.csv")
    if bundle
        explorer = export_metaexplorer_dataset(dataset_csv)
        println("[MetaExplorer] candidates: ", explorer.candidate_count)
    elseif isfile(bundle_csv)
        rows = countlines(bundle_csv) - 1
        println("[MetaExplorer] serving the bundle of $rows candidates as it stands")
        mtime(dataset_csv) > mtime(bundle_csv) && println(
            "[MetaExplorer] the sweep is newer than the bundle; " *
            "run with bundle = true to rebuild it",
        )
    else
        error("No bundle below $explorer_root. Run main_server(bundle = true).")
    end

    python = Sys.which("python")
    python === nothing && error("Python is required only for the local static HTTP server.")
    url = "http://127.0.0.1:$port/index.html?dataset=assembly_design"
    println("[MetaExplorer] open: ", url)
    println("[MetaExplorer] press Ctrl+C to stop the local server.")
    run(Cmd(`$python -m http.server $port --bind 127.0.0.1`; dir = explorer_root))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_server()
end

 main_server()
 