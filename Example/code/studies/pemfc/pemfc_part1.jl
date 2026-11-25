module PEMFCPart1

export AxialComponent,
       axial_stiffness,
       free_thermal_deformation,
       series_stiffness,
       parallel_stiffness,
       single_cell_stiffness,
       stack_stiffness,
       clamping_response,
       unequal_thickness_response,
       thermal_equilibrium

"""
    AxialComponent(name; young_modulus, area, length, alpha=0)

Basic axial component from Table 1 of Lin, Zhou and Wu (2009).
Units are N, mm and K: `young_modulus` is in N/mm^2, `area` in mm^2,
`length` in mm and `alpha` in K^-1.
"""
struct AxialComponent{T<:Real}
    name::Symbol
    young_modulus::T
    area::T
    length::T
    alpha::T
end

function AxialComponent(name::Symbol;
                        young_modulus::Real,
                        area::Real,
                        length::Real,
                        alpha::Real = 0.0)
    E, A, L, a = promote(young_modulus, area, length, alpha)
    E > 0 || throw(ArgumentError("young_modulus must be positive"))
    A > 0 || throw(ArgumentError("area must be positive"))
    L > 0 || throw(ArgumentError("length must be positive"))
    return AxialComponent(name, E, A, L, a)
end

"""Axial stiffness `EA/L` in N/mm (Eq. 1 and Table 1)."""
axial_stiffness(component::AxialComponent) =
    component.young_modulus * component.area / component.length

"""Unconstrained thermal deformation `alpha * delta_temperature * L` in mm."""
free_thermal_deformation(component::AxialComponent, delta_temperature::Real) =
    component.alpha * delta_temperature * component.length

function _positive_stiffness(k::Real)
    k > 0 || throw(ArgumentError("stiffness values must be positive"))
    return k
end

function _series_stiffness(stiffnesses)
    isempty(stiffnesses) && throw(ArgumentError("at least one stiffness is required"))
    compliance = zero(inv(_positive_stiffness(first(stiffnesses))))
    for k in stiffnesses
        compliance += inv(_positive_stiffness(k))
    end
    return inv(compliance)
end

function _parallel_stiffness(stiffnesses)
    isempty(stiffnesses) && throw(ArgumentError("at least one stiffness is required"))
    total = zero(_positive_stiffness(first(stiffnesses)))
    for k in stiffnesses
        total += _positive_stiffness(k)
    end
    return total
end

"""Equivalent stiffness of springs connected in series."""
series_stiffness(stiffnesses::AbstractVector{<:Real}) =
    _series_stiffness(stiffnesses)
series_stiffness(k::Real, stiffnesses::Real...) =
    _series_stiffness((k, stiffnesses...))

"""Equivalent stiffness of springs connected in parallel."""
parallel_stiffness(stiffnesses::AbstractVector{<:Real}) =
    _parallel_stiffness(stiffnesses)
parallel_stiffness(k::Real, stiffnesses::Real...) =
    _parallel_stiffness((k, stiffnesses...))

"""
    single_cell_stiffness(; k_bpp_base, k_rib_bank, k_gdl, k_pem,
                           k_bpp_sealant, k_sealant_layers)

Assemble one complete PEMFC using Eqs. (2)-(6). `k_rib_bank` is the
parallel stiffness of all ribs on one side of the MEA. `k_sealant_layers`
contains the physical sealant layers; the article benchmark has two.
"""
function single_cell_stiffness(; k_bpp_base::Real,
                               k_rib_bank::Real,
                               k_gdl::Real,
                               k_pem::Real,
                               k_bpp_sealant::Real,
                               k_sealant_layers::AbstractVector{<:Real})
    k_mea = series_stiffness(k_gdl, k_pem, k_gdl)
    k_cell_core = series_stiffness(k_rib_bank, k_mea, k_rib_bank)
    k_internal_cell = series_stiffness(k_bpp_base, k_cell_core, k_bpp_base)

    k_sealant = series_stiffness(k_sealant_layers)
    k_external_cell = series_stiffness(k_bpp_sealant, k_sealant, k_bpp_sealant)

    return (
        mea = k_mea,
        rib_bank = k_rib_bank,
        cell_core = k_cell_core,
        internal = k_internal_cell,
        sealant = k_sealant,
        external = k_external_cell,
        total = parallel_stiffness(k_internal_cell, k_external_cell),
    )
end

"""
    stack_stiffness(k_bpp_bases, k_cell_cores,
                    k_bpp_sealants, k_sealants)

Equivalent internal, external and total stiffnesses of a stack (Eqs. 12-14).
For `M` cells, the two BPP vectors contain `M + 1` entries and the cell-core
and sealant vectors contain `M` entries.
"""
function stack_stiffness(k_bpp_bases::AbstractVector{<:Real},
                         k_cell_cores::AbstractVector{<:Real},
                         k_bpp_sealants::AbstractVector{<:Real},
                         k_sealants::AbstractVector{<:Real})
    length(k_bpp_bases) == length(k_cell_cores) + 1 ||
        throw(DimensionMismatch("the internal stack needs M + 1 BPP bases for M cell cores"))
    length(k_bpp_sealants) == length(k_sealants) + 1 ||
        throw(DimensionMismatch("the external stack needs M + 1 BPP regions for M sealants"))

    k_internal = _series_stiffness(Iterators.flatten((k_bpp_bases, k_cell_cores)))
    k_external = _series_stiffness(Iterators.flatten((k_bpp_sealants, k_sealants)))
    return (
        internal = k_internal,
        external = k_external,
        total = parallel_stiffness(k_internal, k_external),
    )
end

"""
    clamping_response(k_internal, k_external, k_bolts, bolt_displacement)

Equal-thickness assembly response from Eqs. (7)-(18). `k_bolts` is the
parallel stiffness of all clamping bolts. Compression loads are returned as
positive values; `structure_displacement` follows the article and is negative.
"""
function clamping_response(k_internal::Real,
                           k_external::Real,
                           k_bolts::Real,
                           bolt_displacement::Real)
    k_stack = parallel_stiffness(k_internal, k_external)
    _positive_stiffness(k_bolts)
    bolt_displacement >= 0 || throw(ArgumentError("bolt_displacement must be non-negative"))

    z_structure = -k_bolts * bolt_displacement / (k_bolts + k_stack)
    internal_load = -k_internal * z_structure
    external_load = -k_external * z_structure
    bolt_load = k_bolts * (bolt_displacement + z_structure)

    return (
        structure_displacement = z_structure,
        internal_load = internal_load,
        external_load = external_load,
        clamping_load = internal_load + external_load,
        bolt_load = bolt_load,
    )
end

"""
    unequal_thickness_response(k_internal, k_external, k_bolts,
                               z_initial_per_cell, n_cells,
                               bolt_displacement_after_contact)

Clamping response with unequal MEA and sealant thicknesses (Eqs. 19-28).
`z_initial_per_cell = L_MEA - L_sealant`: a positive value closes the sealant
gap through the internal branch first, while a negative value closes the MEA
gap through the external branch first. Loads are returned as positive
compression values.
"""
function unequal_thickness_response(k_internal::Real,
                                    k_external::Real,
                                    k_bolts::Real,
                                    z_initial_per_cell::Real,
                                    n_cells::Integer,
                                    bolt_displacement_after_contact::Real)
    _positive_stiffness(k_internal)
    _positive_stiffness(k_external)
    _positive_stiffness(k_bolts)
    n_cells > 0 || throw(ArgumentError("n_cells must be positive"))
    bolt_displacement_after_contact >= 0 ||
        throw(ArgumentError("bolt_displacement_after_contact must be non-negative"))

    k_stack = parallel_stiffness(k_internal, k_external)
    post_contact_compression =
        k_bolts * bolt_displacement_after_contact / (k_bolts + k_stack)
    stack_gap = n_cells * z_initial_per_cell

    if z_initial_per_cell >= 0
        initial_bolt_displacement = stack_gap * (k_bolts + k_internal) / k_bolts
        internal_displacement = stack_gap + post_contact_compression
        external_displacement = post_contact_compression
    else
        initial_bolt_displacement = -stack_gap * (k_bolts + k_external) / k_bolts
        internal_displacement = post_contact_compression
        external_displacement = -stack_gap + post_contact_compression
    end

    internal_load = k_internal * internal_displacement
    external_load = k_external * external_displacement
    total_bolt_displacement = initial_bolt_displacement + bolt_displacement_after_contact

    return (
        initial_bolt_displacement = initial_bolt_displacement,
        total_bolt_displacement = total_bolt_displacement,
        internal_displacement = -internal_displacement,
        external_displacement = -external_displacement,
        internal_load = internal_load,
        external_load = external_load,
        clamping_load = internal_load + external_load,
    )
end

"""
    thermal_equilibrium(k_bolts, k_internal, k_external,
                        z_bolts, z_internal, z_external)

Compatible thermal displacement and restrained loads from Eqs. (30)-(34).
The signed loads sum to zero at equilibrium.
"""
function thermal_equilibrium(k_bolts::Real,
                             k_internal::Real,
                             k_external::Real,
                             z_bolts::Real,
                             z_internal::Real,
                             z_external::Real)
    _positive_stiffness(k_bolts)
    _positive_stiffness(k_internal)
    _positive_stiffness(k_external)

    denominator = k_bolts + k_internal + k_external
    z_stack = (k_bolts * z_bolts +
               k_internal * z_internal +
               k_external * z_external) / denominator

    return (
        stack_displacement = z_stack,
        bolt_load = k_bolts * (z_stack - z_bolts),
        internal_load = k_internal * (z_stack - z_internal),
        external_load = k_external * (z_stack - z_external),
    )
end

end
