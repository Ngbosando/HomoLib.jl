isdefined(@__MODULE__, :mesh_quarter) || include(joinpath(@__DIR__, "quarter_mesh.jl"))
function mesh_plate_refinement(; outdir)
    out = outdir
    mesh = mesh_quarter(;
        step_path = raw"C:\Users\installadm\Desktop\ANSYS Inc\Projects\Labyrinthine metamaterial\b3d.step",
        h_core = 0.002,
        h_plate = 0.0028,
        repair_gap = true,
        outdir = out,
    )
    write(joinpath(out, "nodes.txt"), string(size(mesh.nodes, 1)))
    write(
        joinpath(out, "mesh_info.txt"),
        "nodes=$(size(mesh.nodes,1))\nelements=$(size(mesh.elements,1))\ncore_h_mm=2.0\nplate_h_mm=2.8\nunits=m\n",
    )
    println("PLATE REFINEMENT MESH: $(size(mesh.nodes,1)) nodes, $(size(mesh.elements,1)) Tet10")
    return mesh
end

if abspath(PROGRAM_FILE) == @__FILE__
    mesh_plate_refinement(; outdir = ENV["LAB_RESPONSE_MESH_DIR"])
end
