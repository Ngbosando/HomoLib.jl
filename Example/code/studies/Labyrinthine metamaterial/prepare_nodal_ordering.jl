using Gmsh: gmsh
using Serialization
isdefined(@__MODULE__, :nodal_dissection) || include(joinpath(@__DIR__, "nodal_dissection.jl"))
isdefined(@__MODULE__, :with_gmsh) || include(joinpath(@__DIR__, "quarter_utils.jl"))

function prepare_nodal_ordering(mesh_file, cache_dir)
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Verbosity", 1)
        gmsh.open(mesh_file)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        xyz = permutedims(reshape(coords, 3, :))
        lookup = Dict(Int(t) => i for (i, t) in enumerate(tags))
        tt, _, cc = gmsh.model.mesh.getElements(3)
        raw = permutedims(reshape(Int.(cc[only(findall(==(11), tt))]), 10, :))
        el = map(n -> lookup[n], raw)
        fixed = Int[]
        for n in axes(xyz, 1)
            abs(xyz[n, 1]) < 1e-9 && push!(fixed, 3n - 2)
            abs(xyz[n, 3] + 0.0365) < 1e-9 && push!(fixed, 3n)
            if abs(xyz[n, 2] + 0.108) < 1e-9 || abs(xyz[n, 2] - 0.058) < 1e-9
                push!(fixed, 3n - 2)
                push!(fixed, 3n)
            end
        end
        free = setdiff(1:3length(tags), fixed)
        d = deserialize(joinpath(cache_dir, "operators.jls"))
        length(free) == length(d.f) && length(tags) == d.nodes || error("Ordering mesh mismatch")
        p = nodal_dissection(el, length(tags), free)
        serialize(joinpath(cache_dir, "permutation.jls"), p)
        return p
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    prepare_nodal_ordering(ENV["LAB_RESPONSE_MESH"], ENV["LAB_RESPONSE_CACHE"])
end
