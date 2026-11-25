using Gmsh: gmsh
using LinearAlgebra
import HomoLib
isdefined(@__MODULE__, :with_gmsh) || include(joinpath(@__DIR__, "quarter_utils.jl"))

"""Import the user's STEP in mm, bond the lower plate and mesh its X+/Z- quarter."""
function mesh_quarter(;
    step_path,
    h_core = 0.002,
    h_plate = 0.004,
    repair_gap = true,
    outdir,
    order = 2,
    show_mesh = false,)
    
    order == 2 || error("This study uses Tet10 exclusively")
    mkpath(outdir)
    return with_gmsh(gmsh) do
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("General.Verbosity", 3)
        gmsh.model.add("labyrinth_quarter")
        occ = gmsh.model.occ
        vols = occ.importShapes(step_path)
        occ.synchronize()
        # Known source geometry; fail rather than repair a different STEP silently.
        bb = gmsh.model.getBoundingBox(-1, -1)
        maximum(abs.(collect(bb) .- [-66.7, -108.0, -88.5, 66.7, 58.0, 15.5])) < 1e-3 ||
            error("Unexpected STEP bounds: $bb; review geometry before running")
        repair_gap || error("Source STEP has a 0.1 mm gap; repair_gap=true is required")
        bottom = [(d, t) for (d, t) in vols if d == 3 && occ.getCenterOfMass(d, t)[2] < -100]
        length(bottom) == 1 || error("Cannot identify bottom plate")
        occ.remove(bottom, true)
        plate = occ.addBox(-66.7, -108.0, -88.5, 133.4, 8.1, 104.0)
        kept = setdiff(vols, bottom)
        fused, _ = occ.fuse([(3, plate)], kept)
        occ.synchronize()
        length(fused) == 1 || error("Bond repair did not produce one solid: $fused")
        box = occ.addBox(0.0, -109.0, -89.5, 67.7, 168.0, 53.0)
        quarter, _ = occ.intersect(fused, [(3, box)])
        occ.synchronize()
        length(quarter) == 1 || error("Quarter is disconnected")
        # Geometry and all subsequent computations in SI units.
        occ.dilate(quarter, 0.0, 0.0, 0.0, 0.001, 0.001, 0.001)
        occ.synchronize()
        surfaces = gmsh.model.getEntities(2)
        plane_y(y) = [t for (d, t) in surfaces if begin
            b = gmsh.model.getBoundingBox(d, t)
            abs(b[2] - y) < 2e-7 && abs(b[5] - y) < 2e-7
        end]
        left = plane_y(-0.108)
        right = plane_y(0.058)
        length(left) == length(right) == 1 || error("Expected one outer surface on each plate")
        # Only a meshing correspondence: no periodic mechanical BC is imposed.
        tr = [1.0, 0, 0, 0, 0, 1.0, 0, 0.166, 0, 0, 1.0, 0, 0, 0, 0, 1.0]
        gmsh.model.mesh.setPeriodic(2, right, left, tr)
        gmsh.option.setNumber("Mesh.MeshSizeMin", h_core)
        gmsh.option.setNumber("Mesh.MeshSizeMax", h_plate)
        gmsh.model.mesh.setSize(gmsh.model.getEntities(0), h_plate)
        corepts = [
            (d, t) for (d, t) in gmsh.model.getEntities(0) if begin
                x = gmsh.model.getValue(d, t, Float64[])
                -0.10001 <= x[2] <= 0.05001
            end
        ]
        gmsh.model.mesh.setSize(corepts, h_core)
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
        gmsh.model.mesh.generate(3)
        gmsh.write(joinpath(outdir, "quarter_tet10.msh"))
        tags, coords, _ = gmsh.model.mesh.getNodes()
        nodes = permutedims(reshape(coords, 3, :))
        lookup = Dict(Int(t) => i for (i, t) in enumerate(tags))
        types, _, connect = gmsh.model.mesh.getElements(3)
        k = findfirst(==(11), types)
        k === nothing && error("No Tet10 elements")
        length(types) == 1 || error("Mixed volume elements unsupported")
        raw = permutedims(reshape(Int.(connect[k]), 10, :))
        _, _, _, _, refs, _ = gmsh.model.mesh.getElementProperties(11)
        xyz = permutedims(reshape(refs, 3, :))
        perm = Int[]
        for (_, b, c, d) in HomoLib._tet_nodes(Val(2))
            j = findfirst(i -> norm(xyz[i, :] - [b, c, d] / 2) < 1e-10, axes(xyz, 1))
            j === nothing && error("Tet10 reference ordering mismatch")
            push!(perm, j)
        end
        elements = map(t -> lookup[t], raw[:, perm])
        face_nodes(t) = begin
            ts, _, _ = gmsh.model.mesh.getNodes(2, t, true, false)
            sort!(unique([lookup[Int(n)] for n in ts]))
        end
        L = face_nodes(only(left))
        R = face_nodes(only(right))
        key(n) = (round(Int, nodes[n, 1] * 1e10), round(Int, nodes[n, 3] * 1e10))
        bykey = Dict(key(n) => n for n in R)
        length(L) == length(R) || error("Unpaired face meshes")
        R = [bykey[key(n)] for n in L]
        # Exact consistent integrals on planar, straight-sided Tri6 faces:
        # integral N(vertex)=0; integral N(mid-edge)=area/3.
        weights(t) = begin
            tt, _, cc = gmsh.model.mesh.getElements(2, t)
            kk = findfirst(==(9), tt)
            kk === nothing && error("No Tri6 surface")
            faces = permutedims(reshape(Int.(cc[kk]), 6, :))
            w = zeros(length(tags))
            for f in eachrow(faces)
                ids = [lookup[n] for n in f]
                a, b, c = (nodes[ids[j], :] for j = 1:3)
                area = norm(cross(b - a, c - a)) / 2
                for n in ids[4:6]
                    w[n] += area / 3
                end
            end
            w
        end
        win = weights(only(left))
        wout = weights(only(right))
        area = 0.0667 * 0.052
        isapprox(sum(win), area; rtol = 1e-8) || error("Incorrect input area")
        isapprox(sum(wout), area; rtol = 1e-8) || error("Incorrect output area")
        fixed = Int[]
        for n in axes(nodes, 1)
            abs(nodes[n, 1]) < 1e-9 && push!(fixed, 3n - 2)
            abs(nodes[n, 3] + 0.0365) < 1e-9 && push!(fixed, 3n)
        end
        # Check mesh connectivity after booleans (including the repaired joint).
        parent = collect(1:length(tags))
        root(n) = begin
            while parent[n] != n
                parent[n] = parent[parent[n]]
                n = parent[n]
            end
            n
        end
        for e in eachrow(elements), n in e[2:end]
            parent[root(n)] = root(e[1])
        end
        length(unique(root(n) for n in eachindex(parent))) == 1 || error("Disconnected FE mesh")
        show_mesh && gmsh.fltk.run()
        return (; nodes, elements, L, R, win, wout, fixed, area, h_core, h_plate)
    end
end
