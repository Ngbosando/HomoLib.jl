# materials/interface.jl — Interface générique et affichage
# (extrait de assembler/material_model.jl, sans modification)

# -----------------------------------------------------------------------------
# Generic material interface
# -----------------------------------------------------------------------------

tensors_tuple(m::ElasticMaterial)       = (m.C,)
tensors_tuple(m::ThermalMaterial)       = (m.κ,)
tensors_tuple(m::PiezoelectricMaterial) = (m.C, m.ε, m.e)
tensors_tuple(m::PoroelasticMaterial)   = (m.C,)
tensors_tuple(::StokesMaterial)         = ()
tensors_tuple(m::BeamMaterial3D)        = (m.C, m.M)

type_vec(::ElasticMaterial)       = TYPE_ELASTIC
type_vec(::ThermalMaterial)       = TYPE_THERMAL
type_vec(::PiezoelectricMaterial) = TYPE_PIEZO
type_vec(::PoroelasticMaterial)   = TYPE_PORO
type_vec(::StokesMaterial)        = TYPE_STOKES
type_vec(::BeamMaterial3D)        = TYPE_BEAM

B_types_vec(::ElasticMaterial)       = BT_ELASTIC
B_types_vec(::ThermalMaterial)       = BT_THERMAL
B_types_vec(::PiezoelectricMaterial) = BT_PIEZO
B_types_vec(::PoroelasticMaterial)   = BT_ELASTIC
B_types_vec(::StokesMaterial)        = BT_STOKES
B_types_vec(::BeamMaterial3D)        = BT_BEAM

massprops(m::ElasticMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

massprops(m::ThermalMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ, :c => m.c)

massprops(m::PiezoelectricMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

massprops(m::PoroelasticMaterial) =
    Dict{Symbol,Float64}(
        :ρs => m.ρs,
        :ρf => m.ρf,
        :α_p => something(m.α_p, 0.0),
    )

massprops(m::StokesMaterial) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

massprops(m::BeamMaterial3D) =
    Dict{Symbol,Float64}(:ρ => m.ρ)

function Base.getproperty(m::AbstractMaterial, s::Symbol)
    if s === :tensors
        return tensors_tuple(m)
    elseif s === :type
        return type_vec(m)
    elseif s === :B_types
        return B_types_vec(m)
    elseif s === :properties
        return getfield(m, :props)
    elseif s === :mass_properties
        props = getfield(m, :props)

        if !haskey(props, :massprops)
            props[:massprops] = massprops(m)
        end

        return props[:massprops]
    else
        props = getfield(m, :props)

        if haskey(props, s)
            return props[s]
        end

        return getfield(m, s)
    end
end

"""
    get_dofs_per_node(material)

Number of nodal unknowns carried by the material physics.
"""
get_dofs_per_node(m::ElasticMaterial)       = m.dim
get_dofs_per_node(::ThermalMaterial)        = 1
get_dofs_per_node(m::PiezoelectricMaterial) = m.dim + 1
get_dofs_per_node(m::PoroelasticMaterial)   = m.dim
get_dofs_per_node(m::StokesMaterial)        = m.dim + 1
get_dofs_per_node(::BeamMaterial3D)         = 6

"""
    get_nstr(material)

Number of generalized strain components.
"""
get_nstr(m::BeamMaterial3D) = size(m.C, 1)

function get_nstr(m::AbstractMaterial)
    if hasfield(typeof(m), :C)
        return size(getfield(m, :C), 1)
    end

    m.dim == 3 && return 6
    m.dim == 2 && return 3
    1
end

# -----------------------------------------------------------------------------
# Display
# -----------------------------------------------------------------------------

function Base.show(io::IO, m::AbstractMaterial)
    phys = join(getproperty(m, :type), " + ")

    println(io, "Material physics: ", phys)
    println(io, "Dimension: ", m.dim, "D")
    println(io, "Symmetry: ", m.symmetry)

    if m isa BeamMaterial3D
        println(io, "Element topology: line")
        println(io, "DOFs per node: 6")
        println(io, "Generalized strain components: ", get_nstr(m))
    elseif m.dim == 2
        props = getproperty(m, :properties)

        if get(props, :stress, false)
            if get(props, :out_of_plane, false)
                println(io, "Formulation: out-of-plane plane stress")
            else
                println(io, "Formulation: plane stress (σ₃₃=0)")
            end
        else
            if get(props, :out_of_plane, false)
                println(io, "Formulation: out-of-plane plane strain")
            else
                println(io, "Formulation: plane strain (ε₃₃=0)")
            end
        end
    end

    props = getproperty(m, :properties)

    if !isempty(props)
        println(io, "Properties:")

        for (key, value) in props
            key === :massprops && continue
            println(io, "  ", key, " = ", value)
        end
    end

    tensors = getproperty(m, :tensors)

    if !isempty(tensors)
        println(io, "Tensors:")

        for (i, tensor) in enumerate(tensors)
            println(io, "  T[$i] :: ", size(tensor))
        end
    end

    mp = getproperty(m, :mass_properties)

    if !isempty(mp)
        println(io, "Mass props:")

        for (key, value) in mp
            println(io, "  ", key, " = ", value)
        end
    end
end
