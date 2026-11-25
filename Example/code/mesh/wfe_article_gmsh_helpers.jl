import Gmsh: gmsh
import HomoLib: get_node_count, reshape_elements

if !isdefined(@__MODULE__, :ARTICLE_GMSH_ELEM_CODE_2D)
    const ARTICLE_GMSH_ELEM_CODE_2D = Dict(
        :Tri3 => 2, :Tri6 => 9, :Tri10 => 21, :Tri15 => 23, :Tri21 => 25,
        :Quad4 => 3, :Quad8 => 16, :Quad9 => 10, :Quad16 => 36,
        :Quad25 => 37, :Quad36 => 38,
    )
end

if !isdefined(@__MODULE__, :ARTICLE_GMSH_ELEM_CODE_1D)
    const ARTICLE_GMSH_ELEM_CODE_1D = Dict(
        :Lin2 => 1,
        :Lin3 => 8,
        :Lin4 => 26,
        :Lin5 => 27,
        :Lin6 => 28,
    )
end

if !isdefined(@__MODULE__, :article_gmsh_element_symbol)
    function article_gmsh_element_symbol(family::Symbol, order::Integer)
        return Symbol(string(family), get_node_count(family, Int(order)))
    end
end

if !isdefined(@__MODULE__, :article_gmsh_line_element_symbol)
    function article_gmsh_line_element_symbol(order::Integer)
        return Symbol("Lin", Int(order) + 1)
    end
end

if !isdefined(@__MODULE__, :article_extract_nodes_2d)
    function article_extract_nodes_2d()
        tags, coords, _ = gmsh.model.mesh.getNodes()
        tags_i = Int64.(tags)
        nodes = fill(NaN, maximum(tags_i), 2)
        for (i, tag) in enumerate(tags_i)
            nodes[tag, 1] = coords[3i - 2]
            nodes[tag, 2] = coords[3i - 1]
        end
        return nodes
    end
end

if !isdefined(@__MODULE__, :article_extract_nodes_3d)
    function article_extract_nodes_3d()
        tags, coords, _ = gmsh.model.mesh.getNodes()
        tags_i = Int64.(tags)
        nodes = fill(NaN, maximum(tags_i), 3)
        for (i, tag) in enumerate(tags_i)
            nodes[tag, 1] = coords[3i - 2]
            nodes[tag, 2] = coords[3i - 1]
            nodes[tag, 3] = coords[3i]
        end
        return nodes
    end
end

if !isdefined(@__MODULE__, :article_extract_surface_elements)
    function article_extract_surface_elements(element_type::Symbol, element_order::Integer)
        elem_code = ARTICLE_GMSH_ELEM_CODE_2D[element_type]
        types, _, conn = gmsh.model.mesh.getElements(2, -1)
        idx = findfirst(==(elem_code), types)
        isnothing(idx) &&
            error("Element $element_type (gmsh code $elem_code) not found. Available codes: $(collect(types)).")
        return Int64.(reshape_elements(conn[idx], element_type, Int(element_order)))
    end
end

if !isdefined(@__MODULE__, :article_extract_physical_curve_elements)
    function article_extract_physical_curve_elements(element_type::Symbol)
        elem_code = ARTICLE_GMSH_ELEM_CODE_1D[element_type]
        nper = parse(Int, string(element_type)[4:end])
        groups = Dict{String, Matrix{Int64}}()

        for (dim, tag) in gmsh.model.getPhysicalGroups()
            dim == 1 || continue
            name = gmsh.model.getPhysicalName(dim, tag)
            isempty(name) && (name = "Physical_$(dim)_$(tag)")

            rows = Vector{Vector{Int64}}()
            for curve_tag in gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
                types, _, conn = gmsh.model.mesh.getElements(dim, curve_tag)
                idx = findfirst(==(elem_code), types)
                isnothing(idx) && continue
                data = Int64.(conn[idx])
                for i in 1:nper:length(data)
                    push!(rows, data[i:(i + nper - 1)])
                end
            end

            edges = Matrix{Int64}(undef, length(rows), nper)
            for (i, row) in enumerate(rows)
                edges[i, :] = row
            end
            groups[name] = edges
        end

        return groups
    end
end

if !isdefined(@__MODULE__, :article_physical_node_groups)
    function article_physical_node_groups()
        groups = Dict{String, Vector{Int64}}()
        for (dim, tag) in gmsh.model.getPhysicalGroups()
            name = gmsh.model.getPhysicalName(dim, tag)
            isempty(name) && (name = "Physical_$(dim)_$(tag)")
            nodes = gmsh.model.mesh.getNodesForPhysicalGroup(dim, tag)[1]
            groups[name] = Int64.(nodes)
        end
        return groups
    end
end

if !isdefined(@__MODULE__, :article_unique_edge_rows)
    function article_unique_edge_rows(edges::Matrix{Int64})
        isempty(edges) && return edges

        rows = Vector{Vector{Int64}}()
        seen = Set{Tuple{Vararg{Int64}}}()
        for i in axes(edges, 1)
            row = collect(edges[i, :])
            key = Tuple(sort(row))
            key in seen && continue
            push!(seen, key)
            push!(rows, row)
        end

        unique_edges = Matrix{Int64}(undef, length(rows), size(edges, 2))
        for (i, row) in enumerate(rows)
            unique_edges[i, :] = row
        end
        return unique_edges
    end
end

if !isdefined(@__MODULE__, :article_compact_surface_mesh)
    function article_compact_surface_mesh(nodes, elements, physical_nodes,
                                          physical_edges = nothing)
        used = sort!(unique(vec(Int.(elements))))
        old_to_new = Dict(old => new for (new, old) in enumerate(used))
        compact_nodes = nodes[used, :]
        compact_elements = reshape([old_to_new[Int(e)] for e in vec(elements)], size(elements))

        compact_physical_nodes = Dict{String, Vector{Int64}}()
        for (name, ids) in physical_nodes
            compact_physical_nodes[name] =
                [old_to_new[Int(i)] for i in ids if haskey(old_to_new, Int(i))]
        end

        if physical_edges === nothing
            return compact_nodes, Int64.(compact_elements), compact_physical_nodes
        end

        compact_physical_edges = Dict{String, Matrix{Int64}}()
        for (name, edges) in physical_edges
            rows = Vector{Vector{Int64}}()
            for i in axes(edges, 1)
                raw = Int64.(edges[i, :])
                all(haskey(old_to_new, n) for n in raw) || continue
                push!(rows, [old_to_new[n] for n in raw])
            end

            remapped = Matrix{Int64}(undef, length(rows), size(edges, 2))
            for (i, row) in enumerate(rows)
                remapped[i, :] = row
            end
            compact_physical_edges[name] = article_unique_edge_rows(remapped)
        end

        return compact_nodes, Int64.(compact_elements), compact_physical_nodes,
               compact_physical_edges
    end
end

if !isdefined(@__MODULE__, :article_wrapped_angle_distance)
    function article_wrapped_angle_distance(theta, center)
        return atan(sin(theta - center), cos(theta - center))
    end
end

if !isdefined(@__MODULE__, :article_wfem_interface_sets)
    function article_wfem_interface_sets(nodes, physical_nodes;
                                         back_name::AbstractString = "BACK",
                                         front_name::AbstractString = "FRONT",
                                         sort_axis::Integer = 2)
        haskey(physical_nodes, back_name) ||
            error("Physical node group '$back_name' not found.")
        haskey(physical_nodes, front_name) ||
            error("Physical node group '$front_name' not found.")

        ind_BACK = sort(physical_nodes[back_name], by = i -> nodes[i, sort_axis])
        ind_FRONT = sort(physical_nodes[front_name], by = i -> nodes[i, sort_axis])
        length(ind_BACK) == length(ind_FRONT) ||
            error("BACK/FRONT node counts differ: $(length(ind_BACK)) vs $(length(ind_FRONT)).")

        boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
        ind_I = [i for i in 1:size(nodes, 1) if !(i in boundary)]
        return ind_BACK, ind_FRONT, ind_I
    end
end

if !isdefined(@__MODULE__, :article_wfem_cylindrical_interface_sets)
    function article_wfem_cylindrical_interface_sets(nodes, physical_nodes;
                                                     back_name::AbstractString = "BACK",
                                                     front_name::AbstractString = "FRONT")
        haskey(physical_nodes, back_name) ||
            error("Physical node group '$back_name' not found.")
        haskey(physical_nodes, front_name) ||
            error("Physical node group '$front_name' not found.")

        sort_key(i) = begin
            y = nodes[i, 2]
            z = nodes[i, 3]
            theta = mod(atan(z, y), 2pi)
            radius = hypot(y, z)
            (theta, radius)
        end

        ind_BACK = sort(physical_nodes[back_name], by = sort_key)
        ind_FRONT = sort(physical_nodes[front_name], by = sort_key)
        length(ind_BACK) == length(ind_FRONT) ||
            error("BACK/FRONT node counts differ: $(length(ind_BACK)) vs $(length(ind_FRONT)).")

        boundary = Set{Int}(vcat(ind_BACK, ind_FRONT))
        ind_I = [i for i in 1:size(nodes, 1) if !(i in boundary)]
        return ind_BACK, ind_FRONT, ind_I
    end
end
