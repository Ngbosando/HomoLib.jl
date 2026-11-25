# Included in BladedDiskFig15Fields; postprocessing only, with no mechanical solve.
function export_fig15_regions(cache; sector_nodes, counts=(36,36,60), output=dirname(cache),update_cache=true)
    data = StructuralFields.deserialize(cache)
    sizes = collect(sector_nodes).*collect(counts)
    sum(sizes) == size(data.nodes,1) || error("Region node counts do not match the cached display mesh.")
    offsets = cumsum(vcat(0,sizes))
    names = ("P36_1","P36_2","P60")
    regions = [(name=names[i],nodes=offsets[i]+1:offsets[i+1]) for i in 1:3]
    update_cache && StructuralFields.serialize(cache,merge(data,(regions=regions,)))
    sf = StructuralFields
    fig = sf.Figure(size=(1750,680),fontsize=13)
    sf.Label(fig[0,1:3],@sprintf("P36 + P36 + P60 | peak equivalent stress | %.4f Hz",data.frequency))
    peak = maximum(data.stress.equivalent)/1e6
    limits = (log10(max(peak*1e-5,eps())),log10(max(peak,eps())))
    surface = nothing
    for (i,region) in enumerate(regions)
        ids = findall(e->first(region.nodes) <= minimum(view(data.elements,e,:)) &&
                         maximum(view(data.elements,e,:)) <= last(region.nodes),axes(data.elements,1))
        elements = data.elements[ids,:].-first(region.nodes).+1
        nodes = data.nodes[region.nodes,:]
        u = transpose(reshape(data.displacement,3,:))[region.nodes,:]
        stress = data.stress.equivalent[ids]
        sf.field_vtu(joinpath(output,region.name*"_stress"),nodes,elements,:tet,u;
            cell_data=stress,frequency_hz=data.frequency)
        faces,owners = sf.surface_triangles(elements,:tet)
        ax = sf.Axis3(fig[1,i];aspect=:data,
            title=@sprintf("%s | max %.4g MPa",replace(region.name,"_"=>" "),maximum(stress)/1e6))
        colors = log10.(max.(stress[owners]/1e6,10.0^limits[1]))
        surface = sf.draw_surface!(ax,nodes,faces,colors;cell_values=true,colorrange=limits)
    end
    ticks = collect(ceil(limits[1]):floor(limits[2]))
    labels = [@sprintf("%.4g",10.0^t) for t in ticks]
    sf.Colorbar(fig[1,4],surface;label="Peak equivalent stress [MPa] (log scale)",ticks=(ticks,labels))
    sf.save(joinpath(output,"stress_per_ring.png"),fig)
    println("[fig15 fields] stress_per_ring.png and three separate stress VTUs exported")
    return regions
end
