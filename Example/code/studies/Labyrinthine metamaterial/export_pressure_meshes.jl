using Gmsh: gmsh
using Serialization
isdefined(@__MODULE__, :with_gmsh) || include(joinpath(@__DIR__, "quarter_utils.jl"))
function export_pressure_mesh(mode; root)
    dir = joinpath(root, "air_" * mode)
    mesh = deserialize(joinpath(dir, "mesh.jls"))
    return with_gmsh(gmsh) do
        gmsh.model.add("air_pressure_" * mode)
        gmsh.model.addDiscreteEntity(3, 1)
        gmsh.model.addDiscreteEntity(2, 1)
        gmsh.model.mesh.addNodes(3, 1, collect(1:size(mesh.xyz, 1)), vec(permutedims(mesh.xyz)))
        ne = size(mesh.tet, 1)
        nt = size(mesh.tri, 1)
        gmsh.model.mesh.addElementsByType(1, 4, collect(1:ne), vec(permutedims(mesh.tet)))
        gmsh.model.mesh.addElementsByType(1, 2, collect(ne+1:ne+nt), vec(permutedims(mesh.tri)))
        gmsh.model.addPhysicalGroup(3, [1], 1)
        gmsh.model.setPhysicalName(3, 1, "AIR_VOLUME")
        gmsh.model.addPhysicalGroup(2, [1], 2)
        gmsh.model.setPhysicalName(2, 2, "AIR_BOUNDARY")
        gmsh.write(joinpath(dir, "air_pressure_only.msh"))
        println("Exported exact pressure mesh $mode: $(size(mesh.xyz,1)) nodes, $ne Tet4")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    root = get(ENV, "LAB_AIR_CACHE_ROOT", raw"D:\Logiciels\labyrinth_gbms_work")
    for mode in (isempty(ARGS) ? ["closed", "open"] : ARGS)
        export_pressure_mesh(mode; root)
    end
end
