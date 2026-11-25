using Test
include(joinpath(@__DIR__, "..", "Example", "code", "studies", "structural_fields.jl"))
using .StructuralFields
output = joinpath(@__DIR__, "..", "Example", "code", "studies", "aicraft", "figure", "fig8", "fields")
pvd = export_paraview_cache(joinpath(output, "fields.jls"); kind=:quad, stride=6)
@test isfile(pvd)
contents = read(pvd, String)
@test length(collect(eachmatch(r"<DataSet\s", contents))) == 6
for j in 1:6
    @test occursin("mode_$j.vtu", contents)
    bytes = read(joinpath(output,"mode_$j.vtu"))
    header = String(bytes[1:min(length(bytes),6000)])
    @test occursin("frequency_Hz", header)
    @test occursin("displacement_real", header)
    @test occursin("effective_mass_X_percent", header)
end
for name in ("mode_1","mode_2","mode_3","mode_4","mode_5","mode_6","harmonic_stress")
    animation = read(joinpath(output,"animation",name*".pvd"),String)
    @test length(collect(eachmatch(r"<DataSet\b",animation))) == 48
end
