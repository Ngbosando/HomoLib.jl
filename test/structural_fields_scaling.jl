using Test, Serialization, LinearAlgebra, SHA
include(joinpath(@__DIR__,"..","Example","code","studies","structural_fields.jl"))
using .StructuralFields
include(joinpath(@__DIR__,"vtk_field_reader.jl"))
using .VTKFieldReader: vtk_fields

@testset "Applied visual scale and peak-phase start" begin
    nodes = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1]
    elements = reshape([1,2,3,4],1,4)
    u = zeros(ComplexF64,4,3)
    u[4,3] = 1e-9im
    original = copy(u)
    display = displacement_display(nodes,u)
    @test display.peak ≈ 1e-9
    @test display.scale ≈ 6e7
    @test maximum(abs,real.(u .* cis(display.phase))) ≈ 1e-9
    output = joinpath(@__DIR__,"output","structural_fields","scaling")
    mkpath(output)
    phase_animation(joinpath(output,"tiny_motion"),nodes,elements,:tet,u;
        frequency_hz=20.0,steps=12)
    first = vtk_fields(joinpath(output,"tiny_motion_001.vtu"))
    last = vtk_fields(joinpath(output,"tiny_motion_012.vtu"))
    @test first["geometry_predeformed"] == [1]
    @test first["display_deformation_scale"] ≈ [6e7]
    @test first["Points"] ≈ first["reference_position"]+first["displacement_display"]
    @test maximum(abs,first["Points"]-first["reference_position"]) ≈ 0.06 rtol=1e-6
    @test first["Points"] ≈ last["Points"]
    @test first["time_s"] == [0.0]
    @test last["time_s"] ≈ [0.05]
    @test maximum(abs,first["displacement"]) ≈ 1e-9 rtol=1e-6
    @test u == original
    StructuralFields.field_vtu(joinpath(output,"tiny_static"),nodes,elements,:tet,u)
    static = vtk_fields(joinpath(output,"tiny_static.vtu"))
    @test maximum(abs,static["Points"]-static["reference_position"]) ≈ 0.06
    @test maximum(abs,static["displacement_real"]) == 0
    @test maximum(abs,static["displacement_imag"]) ≈ 1e-9
end

function check_display(output,j,extent)
    first = vtk_fields(joinpath(output,"animation","mode_$(j)_001.vtu"))
    last = vtk_fields(joinpath(output,"animation","mode_$(j)_048.vtu"))
    movement = reshape(first["Points"]-first["reference_position"],3,:)
    peak = maximum(sqrt.(sum(abs2,movement;dims=1)))
    @test first["geometry_predeformed"] == [1]
    @test peak ≈ 0.06extent rtol=2e-5
    @test first["Points"] ≈ last["Points"] rtol=1e-6
end

@testset "Rescale cached production fields without another solve" begin
    for (case,kind,stride) in (("bladed_disk/figure/fig15/fields_cyclic_gbms_lcc",:tet,3),
                             ("aicraft/figure/fig8/fields",:quad,6))
        output = joinpath(@__DIR__,"..","Example","code","studies",case)
        cache = joinpath(output,"fields.jls")
        hash = sha256(read(cache))
        data = deserialize(cache)
        modes = hasproperty(data,:physical_modes) ? data.physical_modes : data.modes.vectors
        export_paraview_cache(cache;kind,stride,animation_steps=48)
        StructuralFields.modal_plot(output,data.nodes,data.elements,kind,stride,modes,data.modes)
        extent = maximum(maximum(data.nodes;dims=1)-minimum(data.nodes;dims=1))
        for j in 1:6
            check_display(output,j,extent)
        end
        harmonic = vtk_fields(joinpath(output,"animation","harmonic_stress_001.vtu"))
        movement = reshape(harmonic["Points"]-harmonic["reference_position"],3,:)
        @test maximum(sqrt.(sum(abs2,movement;dims=1))) ≈ 0.06extent rtol=2e-5
        @test harmonic["geometry_predeformed"] == [1]
        @test sha256(read(cache)) == hash
        println("[scaling verified] ",case," | peak visible movement ",0.06extent," m")
        flush(stdout)
    end
end

@testset "Separate ring stress exports retain physical fields" begin
    output = joinpath(@__DIR__,"..","Example","code","studies","bladed_disk","figure","fig15","fields_cyclic_gbms_lcc")
    data = deserialize(joinpath(output,"fields.jls"))
    offsets = cumsum([0,36*1282,36*1282,60*584])
    for (i,name) in enumerate(("P36_1","P36_2","P60"))
        nodes = offsets[i]+1:offsets[i+1]
        ids = findall(e->minimum(view(data.elements,e,:)) >= first(nodes) &&
                         maximum(view(data.elements,e,:)) <= last(nodes),axes(data.elements,1))
        u = transpose(reshape(data.displacement,3,:))[nodes,:]
        StructuralFields.field_vtu(joinpath(output,name*"_stress"),data.nodes[nodes,:],
            data.elements[ids,:].-first(nodes).+1,:tet,u;
            cell_data=data.stress.equivalent[ids],frequency_hz=data.frequency)
        fields = vtk_fields(joinpath(output,name*"_stress.vtu"))
        @test fields["geometry_predeformed"] == [1]
        @test fields["displacement_real"] ≈ vec(transpose(real.(u)))
        @test fields["displacement_imag"] ≈ vec(transpose(imag.(u)))
    end
end
