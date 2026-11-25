module PEMFCPart2

include(joinpath(@__DIR__, "pemfc_part1.jl"))
using .PEMFCPart1: series_stiffness

export Part2Parameters,
       part2_parameters,
       temperature_cases,
       figure9_temperature_cases,
       component_stiffnesses,
       stack_model,
       equivalent_friction_diameter,
       thermal_response,
       torque_bounds,
       gdl_performance

"""
Parameters used by Lin, Zhou and Wu (2010), Part II.

Mechanical units are N, mm, MPa and K. Tightening torque is returned in N m.
The geometry and elastic data are inherited from the Part I benchmark. The
standard M8 dimensions, material strengths and GDL fit coefficients are not
tabulated in Part II; their values are reconstructed from Figs. 10-12.
"""
Base.@kwdef struct Part2Parameters{T<:Real}
    cell_counts::Vector{Int} = [5, 10, 20, 30, 40, 50]
    bolt_count::Int = 8

    E_bpp::T = 10_000.0
    E_gdl::T = 10_000.0
    E_pem::T = 190.0
    E_sealant::T = 5_500.0
    E_bolt::T = 209_000.0

    alpha_bpp::T = 7.9e-6
    alpha_gdl::T = 7.9e-6
    alpha_pem::T = 90.0e-6
    alpha_sealant::T = 77.0e-6
    alpha_bolt::T = 13.0e-6

    active_width::T = 49.70
    outer_width::T = 69.70
    bpp_thickness::T = 12.80
    bpp_base_thickness::T = 11.80
    rib_thickness::T = 1.00
    rib_width::T = 0.70
    rib_count::Int = 35
    gdl_thickness::T = 0.275
    pem_thickness::T = 0.050
    sealant_layer_thickness::T = 0.300
    end_plate_thickness::T = 10.0
    washer_thickness::T = 1.2

    bolt_nominal_diameter::T = 8.0
    bolt_minor_diameter::T = 6.647
    thread_pitch::T = 1.25
    thread_half_angle_deg::T = 30.0
    nut_outer_diameter::T = 13.0
    nut_inner_diameter::T = 8.0
    screw_friction::T = 0.20
    bearing_friction::T = 0.20
    washer_stiffness::T = 3.60e6

    gas_pressure::T = 0.15
    sealant_width::T = 10.0
    sealant_transition_factor::T = 3.0
    sealant_yield_stress::T = 3.0
    pem_yield_stress::T = 13.5

    contact_B1::T = 1.0e-8
    contact_B2::T = 1.0e9
    contact_B3::T = 0.455
    initial_permeability::T = 2.80e-11
    permeability_decay::T = 1.06e-6
end

part2_parameters() = Part2Parameters()

"""Five temperature cases printed in Part II, Table 2."""
function temperature_cases()
    return (
        (name = "Case 1", internal = 233.0, external = 233.0, bolt = 233.0),
        (name = "Case 2", internal = 313.0, external = 313.0, bolt = 313.0),
        (name = "Case 3", internal = 353.0, external = 313.0, bolt = 298.0),
        (name = "Case 4", internal = 353.0, external = 333.0, bolt = 313.0),
        (name = "Case 5", internal = 353.0, external = 353.0, bolt = 353.0),
    )
end

"""
Temperature cases that reproduce Fig. 9.

The plotted Case 3 loads satisfy Eqs. (26)-(33) for a bolt temperature of
283 K. Table 2 prints 298 K; `temperature_cases()` preserves that printed value
for the structural-design calculations in Figs. 10-12.
"""
function figure9_temperature_cases()
    cases = temperature_cases()
    return (
        cases[1],
        cases[2],
        merge(cases[3], (bolt = 283.0,)),
        cases[4],
        cases[5],
    )
end

function component_stiffnesses(p::Part2Parameters = part2_parameters())
    active_area = p.active_width^2
    sealant_area = p.outer_width^2 - active_area
    rib_area = p.rib_width * p.active_width

    k_bpp_base = p.E_bpp * active_area / p.bpp_base_thickness
    k_rib = p.E_bpp * rib_area / p.rib_thickness
    k_bpp_sealant = p.E_bpp * sealant_area / p.bpp_thickness
    k_sealant_layer = p.E_sealant * sealant_area / p.sealant_layer_thickness
    k_gdl = p.E_gdl * active_area / p.gdl_thickness
    k_pem = p.E_pem * active_area / p.pem_thickness

    k_mea = series_stiffness(k_gdl, k_pem, k_gdl)
    k_rib_bank = p.rib_count * k_rib
    k_cell_core = series_stiffness(k_rib_bank, k_mea, k_rib_bank)
    k_sealant = series_stiffness(k_sealant_layer, k_sealant_layer)

    return (
        active_area = active_area,
        sealant_area = sealant_area,
        rib_area = rib_area,
        bpp_base = k_bpp_base,
        rib = k_rib,
        rib_bank = k_rib_bank,
        bpp_sealant = k_bpp_sealant,
        sealant_layer = k_sealant_layer,
        sealant = k_sealant,
        gdl = k_gdl,
        pem = k_pem,
        mea = k_mea,
        cell_core = k_cell_core,
    )
end

function stack_model(n_cells::Integer,
                     p::Part2Parameters = part2_parameters())
    n_cells > 0 || throw(ArgumentError("n_cells must be positive"))
    k = component_stiffnesses(p)

    k_internal = inv((n_cells + 1) / k.bpp_base + n_cells / k.cell_core)
    k_external = inv((n_cells + 1) / k.bpp_sealant + n_cells / k.sealant)

    # The effective grip length contains the cell stack, two 10 mm end plates
    # and one spring washer, as in Fig. 7 and the standard M8 assembly.
    bolt_length = (n_cells + 1) * p.bpp_thickness +
                  n_cells * (2p.gdl_thickness + p.pem_thickness) +
                  2p.end_plate_thickness + p.washer_thickness
    bolt_area = pi * p.bolt_nominal_diameter^2 / 4
    k_bolt = p.E_bolt * bolt_area / bolt_length

    return (
        n_cells = n_cells,
        internal = k_internal,
        external = k_external,
        total = k_internal + k_external,
        bolt = k_bolt,
        bolt_length = bolt_length,
        components = k,
    )
end

"""Equivalent frictional diameter from Eq. (11), in mm."""
function equivalent_friction_diameter(p::Part2Parameters = part2_parameters())
    beta = deg2rad(p.thread_half_angle_deg)
    thread = p.thread_pitch / (2pi)
    screw = p.screw_friction * p.bolt_nominal_diameter / (2cos(beta))
    bearing = p.bearing_friction *
              (p.nut_outer_diameter^3 - p.nut_inner_diameter^3) /
              (3(p.nut_outer_diameter^2 - p.nut_inner_diameter^2))
    return thread + screw + bearing
end

function _thermal_deformations(model,
                               temperatures,
                               p::Part2Parameters)
    n = model.n_cells
    assembly_temperature = 293.0

    internal_length_alpha =
        (n + 1) * p.alpha_bpp * p.bpp_base_thickness +
        n * (2(p.alpha_bpp * p.rib_thickness +
               p.alpha_gdl * p.gdl_thickness) +
             p.alpha_pem * p.pem_thickness)
    external_length_alpha =
        (n + 1) * p.alpha_bpp * p.bpp_thickness +
        n * p.alpha_sealant * (2p.sealant_layer_thickness)

    return (
        internal = internal_length_alpha * (temperatures.internal - assembly_temperature),
        external = external_length_alpha * (temperatures.external - assembly_temperature),
        bolt = p.alpha_bolt * model.bolt_length *
               (temperatures.bolt - assembly_temperature),
    )
end

"""Thermal loads from Eqs. (26)-(33); branch loads are positive in tension."""
function thermal_response(n_cells::Integer,
                          temperatures,
                          p::Part2Parameters = part2_parameters();
                          washer_stiffness::Real = p.washer_stiffness)
    washer_stiffness >= 0 || throw(ArgumentError("washer_stiffness must be non-negative"))
    model = stack_model(n_cells, p)
    z = _thermal_deformations(model, temperatures, p)

    if isinf(washer_stiffness)
        kA = model.internal
        kB = model.external
    else
        denominator = p.bolt_count * washer_stiffness + model.total
        kA = p.bolt_count * washer_stiffness * model.internal / denominator
        kB = p.bolt_count * washer_stiffness * model.external / denominator
    end

    denominator = p.bolt_count * model.bolt + kA + kB
    z_whole = (p.bolt_count * model.bolt * z.bolt +
               kA * z.internal + kB * z.external) / denominator

    internal_load = kA * (z_whole - z.internal)
    external_load = kB * (z_whole - z.external)
    bolt_load = model.bolt * (z_whole - z.bolt)

    return (
        internal = internal_load,
        external = external_load,
        bolt = bolt_load,
        whole_deformation = z_whole,
        free_deformation = z,
        kA = kA,
        kB = kB,
        equilibrium_residual = internal_load + external_load +
                               p.bolt_count * bolt_load,
    )
end

function _load_per_torque(model,
                          p::Part2Parameters)
    deq = equivalent_friction_diameter(p)
    total_per_torque = p.bolt_count * 1_000 / deq
    return (
        internal = total_per_torque * model.internal / model.total,
        external = total_per_torque * model.external / model.total,
        total = total_per_torque,
    )
end

"""Lower and upper tightening-torque bounds from Eqs. (18)-(25)."""
function torque_bounds(n_cells::Integer,
                       temperatures,
                       p::Part2Parameters = part2_parameters();
                       include_thermal::Bool = true)
    model = stack_model(n_cells, p)
    thermal = include_thermal ? thermal_response(n_cells, temperatures, p) :
              (internal = 0.0, external = 0.0)
    load_per_torque = _load_per_torque(model, p)

    seal_pressure_min = (5.5 + 3.2p.gas_pressure) /
                        sqrt(1_000 * p.sealant_width / 1_000)
    seal_load_min = seal_pressure_min * model.components.sealant_area
    seal_load_max = p.sealant_transition_factor * p.sealant_yield_stress *
                    model.components.sealant_area
    internal_load_max = p.rib_count * p.pem_yield_stress *
                        model.components.rib_area

    lower = max(0.0, (seal_load_min + thermal.external) /
                     load_per_torque.external)
    upper_external = (seal_load_max + thermal.external) /
                     load_per_torque.external
    upper_internal = (internal_load_max + thermal.internal) /
                     load_per_torque.internal

    return (
        lower = lower,
        upper = min(upper_external, upper_internal),
        upper_external = upper_external,
        upper_internal = upper_internal,
        governing_upper = upper_external <= upper_internal ? :external : :internal,
        thermal = thermal,
        load_per_torque = load_per_torque,
        seal_pressure_min = seal_pressure_min,
    )
end

"""GDL pressure, contact resistivity and in-plane permeability, Eqs. (35)-(39)."""
function gdl_performance(tightening_torque::Real,
                         n_cells::Integer = 20,
                         p::Part2Parameters = part2_parameters())
    tightening_torque >= 0 || throw(ArgumentError("tightening_torque must be non-negative"))
    model = stack_model(n_cells, p)
    load_per_torque = _load_per_torque(model, p)
    internal_load = load_per_torque.internal * tightening_torque
    gas_separating_load = p.gas_pressure * model.components.active_area
    rib_area = p.rib_count * model.components.rib_area
    pressure_mpa = (internal_load - gas_separating_load) / rib_area
    pressure_mpa > 0 || throw(DomainError(pressure_mpa, "GDL contact pressure must be positive"))

    pressure_pa = 1.0e6pressure_mpa
    resistivity = p.contact_B1 * (p.contact_B2 / pressure_pa)^p.contact_B3
    permeability = p.initial_permeability * exp(-p.permeability_decay * pressure_pa)

    return (
        pressure = pressure_mpa,
        internal_load = internal_load,
        resistivity = resistivity,
        permeability = permeability,
    )
end

end
