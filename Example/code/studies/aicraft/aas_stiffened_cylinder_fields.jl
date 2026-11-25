module AASCylinderFields

include("aas_stiffened_cylinder.jl")
include(joinpath(@__DIR__, "..", "structural_fields.jl"))
using .AASStiffenedCylinder, .StructuralFields
using LinearAlgebra, SparseArrays, Printf, CairoMakie, WriteVTK

function skin_materials(model)
    api = AASStiffenedCylinder
    p = model.params
    a, s = p.article, p.assumptions
    Q = api.aas_reduced_lamina_stiffness(a.lamina_Ex, a.lamina_Ey, a.lamina_Gxy, a.lamina_nuxy)
    laminate = model.laminate
    z = -a.skin_thickness / 2
    layers = []
    for angle in laminate.layup_deg
        push!(layers, (zlo = z, zhi = z + laminate.ply_thickness,
                       C = api.aas_transform_lamina(Q, angle)))
        z += laminate.ply_thickness
    end
    material = (A = laminate.A, layers = layers,
                shear_C = (5/6) .* Diagonal([s.skin_Gxz, s.skin_Gyz]))
    return fill(material, size(model.skin_elements, 1))
end

function beam_axial_stress(model, u, beams, section, is_stringer)
    api = AASStiffenedCylinder
    a, s = model.params.article, model.params.assumptions
    values = zeros(size(beams, 1))
    for (e, nodes) in enumerate(eachrow(beams))
        x1, x2 = vec(model.nodes[nodes[1], :]), vec(model.nodes[nodes[2], :])
        out1, out2 = [0, x1[2], x1[3]] / a.radius, [0, x2[2], x2[3]] / a.radius
        hint = is_stringer ? normalize(-(out1 + out2)) : [-1.0, 0.0, 0.0]
        offset1 = -(is_stringer ? section.offset_y : section.offset_z) * out1
        offset2 = -(is_stringer ? section.offset_y : section.offset_z) * out2
        ex = normalize(x2 - x1)
        ey = normalize(hint - dot(hint, ex) * ex)
        R = hcat(ex, ey, cross(ex, ey))
        T = zeros(12, 12)
        for (i, offset) in ((1, offset1), (2, offset2))
            B = zeros(6, 6)
            B[1:3, 1:3] = R'; B[4:6, 4:6] = R'
            S = Matrix{Float64}(I, 6, 6)
            S[1:3, 4:6] = -api.aas_skew(offset)
            T[6i-5:6i, 6i-5:6i] .= B * S
        end
        k, _ = api.aas_beam_local_KM(norm(x2-x1), section, s.aluminum_E, s.aluminum_nu, s.aluminum_rho)
        endforce = k * T * u[nodal_dofs(nodes, 6)]
        points = is_stringer ?
            [(0.0-section.offset_y, -section.lower_width/2),
             (section.height-section.offset_y, -section.upper_width/2),
             (section.height-section.offset_y, section.upper_width/2),
             (0.0-section.offset_y, section.lower_width/2)] :
            [(y, z) for y in (-section.width/2, section.width/2) for z in (-section.height/2, section.height/2)]
        values[e] = maximum(abs(endforce[b+1] / section.A + endforce[b+5] * z / section.Iy -
                                endforce[b+6] * y / section.Iz)
                             for b in (0, 6) for (y, z) in points)
    end
    return values
end

function export_stiffener_stress(model, u, output)
    beams = vcat(model.stringer_beams, model.frame_beams)
    values = vcat(beam_axial_stress(model, u, model.stringer_beams, model.hat, true),
                  beam_axial_stress(model, u, model.frame_beams, model.frame, false))
    cells = [MeshCell(VTKCellTypes.VTK_LINE, collect(ids)) for ids in eachrow(beams)]
    vtk_grid(joinpath(output, "stiffeners_stress"), model.nodes', cells) do vtk
        vtk["peak_axial_bending_stress_Pa", VTKCellData()] = values
    end
    fig = Figure(size = (1200, 820))
    ax = Axis3(fig[1, 1]; aspect = :data, title = "Stiffeners | peak axial + bending stress")
    points = [Point3f(model.nodes[n, :]) for ids in eachrow(beams) for n in ids]
    p = linesegments!(ax, points; color = repeat(values ./ 1e6; inner = 2),
                      colorrange = (0, max(maximum(values)/1e6, eps())), colormap = :viridis)
    Colorbar(fig[1, 2], p; label = "Axial + bending stress [MPa]")
    save(joinpath(output, "stiffeners_stress.png"), fig)
    return values
end

function build_model(; params = aas_parameters())
    full = aas_build_full_model(; params)
    load = aas_load_and_observation(full)
    n = size(full.K, 1)
    directions = zeros(n, 3)
    for d in 1:3
        directions[d:6:end, d] .= 1
    end
    @printf("[AAS fields] %d nodes | %d DOF\n", size(full.nodes, 1), n)
    model = (K = full.K, M = full.M, force = load.force, directions = directions,
             nodes = full.nodes, elements = full.skin_elements, stride = 6, kind = :quad,
             eta = params.assumptions.eta, recover = identity,
             rigid_basis = rigid_motions(full.nodes, 6))
    return model, full
end

function main(; params = aas_parameters(), stress_frequency_hz = nothing, modal_options = (;),
              output = joinpath(@__DIR__, "figure", "fig8", "fields"))
    BLAS.set_num_threads(4)
    model, full = build_model(; params)
    materials = skin_materials(full)
    result = export_analysis(model; output, label = "AAS stiffened cylinder (free-free)",
        stress_frequency_hz, modal_options,
        stress_recovery = u -> shell_stresses(AASStiffenedCylinder, full.nodes, full.skin_elements, u, materials))
    beams = export_stiffener_stress(full, result.displacement, output)
    return (; result..., beam_stress = beams)
end

end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && AASCylinderFields.main()
