using Gmsh: gmsh
using Serialization, LinearAlgebra, Dates
isdefined(@__MODULE__, :with_gmsh) || include(joinpath(@__DIR__, "quarter_utils.jl"))

function mesh_air(
    mode;
    root,
    mesh_scale = 1.0,
    step_path = raw"C:\Users\installadm\Desktop\ANSYS Inc\Projects\Labyrinthine metamaterial\b3d.step",
)
    mode in ("closed", "open") || throw(ArgumentError("Expected closed/open"))
    0 < mesh_scale <= 1 || throw(ArgumentError("Expected a mesh scale in (0,1]"))
    out = joinpath(root, "air_" * mode)
    mkpath(out)
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("General.Verbosity", 3)
        gmsh.model.add("labyrinth_air_" * mode)
        occ = gmsh.model.occ
        vols = occ.importShapes(step_path)
        occ.synchronize()
        bottom = [(d, t) for (d, t) in vols if d == 3 && occ.getCenterOfMass(d, t)[2] < -100]
        length(bottom) == 1 || error("Bottom plate not found")
        occ.remove(bottom, true)
        plate = occ.addBox(-66.7, -108.0, -88.5, 133.4, 8.1, 104.0)
        fused, _ = occ.fuse([(3, plate)], setdiff(vols, bottom))
        occ.synchronize()
        box = occ.addBox(0.0, -109.0, -89.5, 67.7, 168.0, 53.0)
        quarter, _ = occ.intersect(fused, [(3, box)])
        occ.synchronize()
        length(quarter) == 1 || error("Solid quarter disconnected")
        occ.dilate(quarter, 0.0, 0.0, 0.0, 0.001, 0.001, 0.001)
        occ.synchronize()
        if mode == "closed"
            lo = [0.0, -0.0999, -0.0885]
            hi = [0.0667, 0.050, -0.0365]
        else
            lo = [0.0, -0.288, -0.2685]
            hi = [0.2467, 0.238, -0.0365]
        end
        airbox = occ.addBox(lo..., (hi - lo)...)
        fluid, _ = occ.cut([(3, airbox)], quarter)
        occ.synchronize()
        isempty(fluid) && error("No air volume")
        gmsh.option.setNumber("Mesh.MeshSizeMin", 0.0012 * mesh_scale)
        gmsh.option.setNumber("Mesh.MeshSizeMax", (mode == "closed" ? 0.01 : 0.0125) * mesh_scale)
        for (d, t) in gmsh.model.getEntities(0)
            x = gmsh.model.getValue(d, t, Float64[])
            near = x[1] < 0.067 && -0.109 < x[2] < 0.059 && x[3] > -0.089
            gmsh.model.mesh.setSize([(d, t)], (near ? 0.004 : 0.0125) * mesh_scale)
        end
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.model.mesh.generate(3)
        gmsh.write(joinpath(out, "air.msh"))
        tags, coords, _ = gmsh.model.mesh.getNodes()
        allxyz = permutedims(reshape(coords, 3, :))
        all_lookup = Dict(Int(t) => i for (i, t) in enumerate(tags))
        tet_chunks = Matrix{Int}[]
        for (_, v) in fluid
            tt, _, cc = gmsh.model.mesh.getElements(3, v)
            k = only(findall(==(4), tt))
            push!(tet_chunks, permutedims(reshape(Int.(cc[k]), 4, :)))
        end
        rawtet = reduce(vcat, tet_chunks)
        used = sort!(unique(vec(rawtet)))
        lookup = Dict(t => i for (i, t) in enumerate(used))
        xyz = allxyz[[all_lookup[t] for t in used], :]
        tet = map(t -> lookup[t], rawtet)
        tri_chunks = Matrix{Int}[]
        boundaries = gmsh.model.getBoundary(fluid, true, false, false)
        for (_, s) in boundaries
            tt, _, cc = gmsh.model.mesh.getElements(2, s)
            k = findfirst(==(2), tt)
            if !isnothing(k)
                rawtri = permutedims(reshape(Int.(cc[k]), 3, :))
            else
                k = only(findall(==(9), tt))
                rawtri = permutedims(reshape(Int.(cc[k]), 6, :))[:, 1:3]
            end
            push!(tri_chunks, map(t -> lookup[t], rawtri))
        end
        tri = reduce(vcat, tri_chunks)
        serialize(
            joinpath(out, "mesh.jls"),
            (; xyz, tet, tri, lo, hi, mode, mesh_scale, volumes = fluid),
        )
        println(
            "AIR MESH $mode: $(size(xyz,1)) nodes, $(size(tet,1)) tets, $(size(tri,1)) boundary triangles, $(length(fluid)) CAD volumes",
        )
        return (; xyz, tet, tri, lo, hi, mode, mesh_scale, volumes = fluid)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    mesh_air(
        only(ARGS);
        root = get(ENV, "LAB_AIR_CACHE_ROOT", raw"D:\Logiciels\labyrinth_gbms_work"),
        mesh_scale = parse(Float64, get(ENV, "LAB_AIR_MESH_SCALE", "1")),
    )
end
