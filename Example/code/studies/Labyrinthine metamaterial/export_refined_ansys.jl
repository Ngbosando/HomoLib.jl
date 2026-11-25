using Gmsh: gmsh
using LinearAlgebra, Printf, Serialization
isdefined(@__MODULE__, :with_gmsh) || include(joinpath(@__DIR__, "quarter_utils.jl"))

"""Exporter le maillage demandé en SOLID187, sans lancer ANSYS."""
function export_ansys_mesh(; mesh_file, expected_nodes, outdir)
    expected = expected_nodes
    out = String(outdir)
    source = String(mesh_file)
    mkpath(out)
    return with_gmsh(gmsh) do
        gmsh.open(source)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        xyz = permutedims(reshape(coords, 3, :))
        mapid = Dict(Int(t) => i for (i, t) in enumerate(tags))
        types, _, conn = gmsh.model.mesh.getElements(3)
        raw = permutedims(reshape(Int.(conn[only(findall(==(11), types))]), 10, :))
        el = map(t -> mapid[t], raw)
        N = size(xyz, 1)
        E = size(el, 1)
        N == expected || error("Unexpected comparison mesh")
        # SOLID187 midsides: IJ, JK, KI, IL, JL, KL. Validate every edge geometrically.
        edges = ((1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4))
        ansys = zeros(Int, E, 10)
        minvol = Inf
        for e = 1:E
            ids = view(el, e, :)
            ansys[e, 1:4] = ids[1:4]
            v = tetrahedron_volume(xyz, ids[1], ids[2], ids[3], ids[4])
            v > 0 || error("Reversed tetrahedron $e")
            minvol = min(minvol, v)
            for (k, (a, b)) in enumerate(edges)
                mid = (xyz[ids[a], :] + xyz[ids[b], :]) / 2
                matches = findall(j -> norm(xyz[ids[j], :] - mid) < 1e-10, 5:10)
                length(matches) == 1 || error("Midside mapping failure $e $k")
                ansys[e, 4+k] = ids[4+only(matches)]
            end
        end
        win = zeros(N)
        wout = zeros(N)
        for (_, s) in gmsh.model.getEntities(2)
            tt, _, cc = gmsh.model.mesh.getElements(2, s)
            k = findfirst(==(9), tt)
            isnothing(k) && continue
            for t in eachcol(reshape(Int.(cc[k]), 6, :))
                ids = [mapid[n] for n in t]
                yy = xyz[ids, 2]
                w =
                    all(abs.(yy .+ 0.108) .< 1e-9) ? win :
                    all(abs.(yy .- 0.058) .< 1e-9) ? wout : nothing
                isnothing(w) && continue
                a, b, c = (xyz[ids[j], :] for j = 1:3)
                area = norm(cross(b - a, c - a)) / 2
                for n in ids[4:6]
                    w[n] += area / 3
                end
            end
        end
        isapprox(sum(win), 0.0667 * 0.052; rtol = 1e-9) &&
            isapprox(sum(wout), sum(win); rtol = 1e-9) || error("Surface load mismatch")
        groups = [
            "SYM_X" => findall(abs.(xyz[:, 1]) .< 1e-9),
            "SYM_Z" => findall(abs.(xyz[:, 3] .+ 0.0365) .< 1e-9),
            "INPUT_FACE" => findall(abs.(xyz[:, 2] .+ 0.108) .< 1e-9),
            "OUTPUT_FACE" => findall(abs.(xyz[:, 2] .- 0.058) .< 1e-9),
        ]
        open(joinpath(out, "labyrinth_$(N).cdb"), "w") do io
            println(
                io,
                "! SI: m, kg, s, Pa. Exact Julia comparison mesh.\n/PREP7\nET,1,187\nMP,EX,1,1.49E9\nMP,PRXY,1,0.42\nMP,DENS,1,1210",
            )
            println(io, "NBLOCK,6,SOLID,$N,$N\n(3i9,6e21.13)")
            for n = 1:N
                @printf(
                    io,
                    "%9d%9d%9d%21.13E%21.13E%21.13E%21.13E%21.13E%21.13E\n",
                    n,
                    0,
                    0,
                    xyz[n, 1],
                    xyz[n, 2],
                    xyz[n, 3],
                    0.0,
                    0.0,
                    0.0
                )
            end
            println(io, "N,UNBL,LOC,-1,\nEBLOCK,19,SOLID,$E,$E\n(19i9)")
            for e = 1:E
                vals = vcat([1, 1, 0, 0, 0, 0, 0, 0, 10, 0, e], ansys[e, 1:8])
                for v in vals
                    @printf(io, "%9d", v)
                end
                @printf(io, "\n%9d%9d\n", ansys[e, 9], ansys[e, 10])
            end
            @printf(io, "%9d\n", -1)
            for (name, ids) in groups
                println(io, "CMBLOCK,$name,NODE,$(length(ids))\n(8i10)")
                for (j, n) in enumerate(ids)
                    @printf(io, "%10d", n)
                    (j % 8 == 0 || j == length(ids)) && println(io)
                end
            end
            println(io, "ALLSEL,ALL\nFINISH")
        end
        open(joinpath(out, "apply_guided_bc_and_load.inp"), "w") do io
            println(
                io,
                "! Run AFTER importing labyrinth_$(N).cdb. SI units.\n/PREP7\nCMSEL,S,SYM_X\nD,ALL,UX,0\nCMSEL,S,SYM_Z\nD,ALL,UZ,0",
            )
            for face in ("INPUT_FACE", "OUTPUT_FACE")
                println(io, "CMSEL,S,$face\nD,ALL,UX,0\nD,ALL,UZ,0")
            end
            println(io, "ALLSEL,ALL\n! Consistent nodal equivalent of uniform +Y traction, 1 Pa")
            for n in findall(!iszero, win)
                @printf(io, "F,%d,FY,%.16E\n", n, win[n])
            end
            println(
                io,
                "! Material structural loss factor eta=0.1\nMP,DMPS,1,0.1\nALLSEL,ALL\nFINISH",
            )
        end
        open(joinpath(out, "surface_weights.csv"), "w") do io
            println(io, "node_id,input_area_weight_m2,output_area_weight_m2")
            for n in eachindex(win)
                (win[n] != 0 || wout[n] != 0) && @printf(io, "%d,%.16E,%.16E\n", n, win[n], wout[n])
            end
        end
        open(joinpath(out, "node_numbering.csv"), "w") do io
            println(io, "ansys_node_id,gmsh_node_tag")
            for n = 1:N
                println(io, "$n,$(tags[n])")
            end
        end
        cp(source, joinpath(out, "quarter_$(N).msh"); force = true)
        write(
            joinpath(out, "validation_export.txt"),
            "Checked $N nodes, $E SOLID187, all six midside positions per element, positive corner tetrahedron volumes, minimum volume=$minvol m^3. Input area=$(sum(win)) m^2. CDB units: metres, kg, seconds. No ANSYS solve performed.\n",
        )
        write(
            joinpath(out, "README_IMPORT.md"),
            "Import labyrinth_$(N).cdb through ANSYS External Model in SI units (metres). Mesh and material only. Named groups: SYM_X, SYM_Z, INPUT_FACE, OUTPUT_FACE. Optional apply_guided_bc_and_load.inp sets the guided face conditions and consistent nodal force for 1 Pa, without solving. Keep node numbering or adapt the supplied mapping and surface weights. Original Gmsh mesh: quarter_$(N).msh.\n",
        )
        serialize(joinpath(out, "mesh_validation.jls"), (; xyz, ansys, win, wout))
        println(
            "EXPORTED: $N nodes, $E SOLID187, min volume=$minvol, input force=$(sum(win)) N; $out",
        )
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    export_ansys_mesh(;
        mesh_file = ENV["LAB_RESPONSE_MESH"],
        expected_nodes = parse(Int, ENV["LAB_SOLID_NODES"]),
        outdir = ENV["LAB_MESH_EXPORT_OUT"],
    )
end
