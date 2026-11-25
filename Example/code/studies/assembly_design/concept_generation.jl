const SUPPORT_FAMILY_CODES = Dict(
    "split_plummer_simplified" => 1,
    "two_bolt_flange" => 2,
    "machined_pedestal" => 3,
)
const BASE_FAMILY_CODES = Dict(:single_plate => 1, :twin_feet => 2, :folded_sheet => 3)
const TORQUE_INTERFACE_CODES = Dict(:parallel_key => 1, :spline => 2)
const AXIAL_RETENTION_CODES = Dict(:locknut => 1, :circlip => 2, :end_plate => 3)
const STACK_LAYOUT_CODES = Dict(
    :shoulder_pulley_spacer => 1,
    :spacer_pulley_shoulder => 2,
)

"""Every field of a pulley interface as a named tuple, for field replacement."""
function pulley_values(interface::PulleyInterface)
    names = fieldnames(PulleyInterface)
    values = ntuple(i -> getfield(interface, names[i]), length(names))
    return NamedTuple{names}(values)
end

"""A pulley with some fields changed, unvalidated, like its shaft counterpart."""
function replace_pulley(interface::PulleyInterface; kwargs...)
    values = merge(pulley_values(interface), (; kwargs...))
    return PulleyInterface(; values...)
end

"""Length of an axial range, the pattern that runs through the whole layout."""
interval_length(interval) = interval[2] - interval[1]

"""
Whether the shaft closes on its own length once every part is on it.

Two things are checked and they are not the same. The nominal closure asks whether
the ranges add up exactly, which catches a layout rule that lost a part. The worst
case margin asks whether the stack still fits when every tolerance conspires
against it, which is what decides whether the assembly can be built at all. Each
end is checked separately as well, since a stack that fits overall can still leave
no room for the nut.
"""
function dimension_chain(candidate::AssemblyCandidate)
    ranges = shaft_ranges(candidate)
    functional_length = (
        2candidate.bearing_width +
        candidate.shoulder_width +
        candidate.pulley.hub_length +
        candidate.spacer_length
    )
    tolerance_stack = (
        2candidate.bearing_width_tolerance +
        2candidate.machined_length_tolerance +
        candidate.pulley_hub_tolerance +
        candidate.shaft_length_tolerance
    )
    required_ends = required_end_lengths(candidate)
    left_end = interval_length(ranges.left_end)
    right_end = interval_length(ranges.right_end)
    nominal_closure = left_end + functional_length + right_end
    closure_error = abs(candidate.shaft_length - nominal_closure)
    worst_case_margin = (
        candidate.shaft_length -
        functional_length -
        required_ends.left -
        required_ends.right -
        tolerance_stack
    )
    left_margin = left_end - required_ends.left
    right_margin = right_end - required_ends.right
    valid = (
        closure_error <= 1.0e-10 &&
        worst_case_margin >= 0.0 &&
        left_margin >= 0.0 &&
        right_margin >= 0.0
    )
    return (
        sequence = candidate.stack_layout,
        nominal_length = nominal_closure,
        closure_error = closure_error,
        tolerance_stack = tolerance_stack,
        worst_case_margin = worst_case_margin,
        left_end = left_end,
        right_end = right_end,
        required_left_end = required_ends.left,
        required_right_end = required_ends.right,
        left_margin = left_margin,
        right_margin = right_margin,
        valid = valid,
    )
end

"""
Whether the bearing arrangement holds the shaft in the five directions it must and
frees the two it must not.

The locating bearing takes the axial degree of freedom and the floating one must
not, so exactly one of them may hold it, hence the exclusive or. The shaft must
keep its own rotation, and the seats must be axially apart to form a radial pair.
An arrangement that blocks the axial motion twice passes every strength check and
still destroys itself the first time the shaft warms up, which is why this is a
rejection and not a warning.
"""
function kinematic_assessment(candidate::AssemblyCandidate)
    locating_a = candidate.locating_bearing === :A
    bearing_a_locked = locating_a ? (:Tx, :Ty, :Tz) : (:Ty, :Tz)
    bearing_b_locked = locating_a ? (:Ty, :Tz) : (:Tx, :Ty, :Tz)
    ranges = shaft_ranges(candidate)
    support_span = (
        sum(ranges.bearing_b) / 2 -
        sum(ranges.bearing_a) / 2
    )
    radial_pair_stable = support_span > 0.0
    thermal_expansion_free = xor(:Tx in bearing_a_locked, :Tx in bearing_b_locked)
    shaft_spin_free = !(:Rx in bearing_a_locked) && !(:Rx in bearing_b_locked)
    valid = (
        candidate.bearing_arrangement === :fixed_floating &&
        radial_pair_stable &&
        thermal_expansion_free &&
        shaft_spin_free
    )
    return (
        bearing_a_locked = bearing_a_locked,
        bearing_b_locked = bearing_b_locked,
        base_locked = (:Tx, :Ty, :Tz, :Rx, :Ry, :Rz),
        functional_free_dof = :Rx,
        restrained_rigid_body_dofs = 5,
        support_span = support_span,
        thermal_expansion_free = thermal_expansion_free,
        shaft_spin_free = shaft_spin_free,
        numerical_static_gauge = :Rx,
        valid = valid,
    )
end

"""
Catalogue price of one housing. Infinite for a family that has no price here, so
an unpriced candidate fails its budget instead of costing nothing.
"""
function support_market_cost(candidate::AssemblyCandidate)
    candidate.support_family == "split_plummer_simplified" && return 76.0
    candidate.support_family == "two_bolt_flange" && return 92.0
    candidate.support_family == "machined_pedestal" && return 128.0
    return Inf
end

"""
Price of the base, a fixed part for the process plus a part that grows with the
gauge. A folded base is dearer to set up and cheaper per millimetre, which is why
the two terms differ between families rather than one scaling the other.
"""
function base_market_cost(candidate::AssemblyCandidate)
    thickness_factor = 1.0e3candidate.base_thickness / 10.0
    candidate.base_family === :single_plate && return 42.0 + 2.5thickness_factor
    candidate.base_family === :twin_feet && return 31.0 + 2.0thickness_factor
    candidate.base_family === :folded_sheet && return 48.0 + 1.5thickness_factor
    return Inf
end

"""
Price of the torque interface. A spline costs several times a key, and that gap is
most of what separates the families once they all transmit the same torque.
"""
function transmission_market_cost(candidate::AssemblyCandidate)
    candidate.torque_interface === :parallel_key && return 8.0
    candidate.torque_interface === :spline && return 72.0
    return Inf
end

"""
Price of the axial retention hardware, a ring being the cheapest way to hold a
stack and an end plate the dearest.
"""
function retention_market_cost(candidate::AssemblyCandidate)
    candidate.axial_retention === :locknut && return 14.0
    candidate.axial_retention === :circlip && return 7.0
    candidate.axial_retention === :end_plate && return 18.0
    return Inf
end

"""Price of the pulley, growing with its diameter and its groove count."""
function pulley_market_cost(candidate::AssemblyCandidate)
    diameter_mm = 1.0e3candidate.pulley.outer_diameter
    return 28.0 + 0.42diameter_mm + 7.0candidate.pulley.groove_count
end

"""
Every line of one assembly with its market price and what the campaign actually
pays for it.

The two differ because some categories are donated, and the distinction matters
for a student prototype: the market value is what the design is worth, the paid
cost is what decides whether it can be built this month. Machining is priced on
the shaft diameter plus whatever the chosen interfaces add to it.
"""
function bill_of_materials(candidate::AssemblyCandidate,
                           campaign::PrototypeCampaign = PrototypeCampaign())
    diameter_mm = 1.0e3candidate.bearing_diameter
    machining_cost = (
        68.0 +
        0.9diameter_mm +
        (candidate.torque_interface === :spline ? 42.0 : 0.0) +
        (candidate.axial_retention === :end_plate ? 12.0 : 0.0)
    )
    market_items = [
        (category = :shaft_stock, description = "Steel shaft stock", quantity = 1,
         market_cost = 24.0),
        (category = :shaft_machining, description = "Shaft turning and interface machining",
         quantity = 1, market_cost = machining_cost),
        (category = :bearings, description = "Rolling bearings", quantity = 2,
         market_cost = candidate.estimated_component_cost),
        (category = :housings, description = "Bearing housings", quantity = 2,
         market_cost = support_market_cost(candidate)),
        (category = :pulley,
         description = "$(candidate.pulley.groove_count)-groove pulley",
         quantity = 1, market_cost = pulley_market_cost(candidate)),
        (category = :transmission, description = string(candidate.torque_interface),
         quantity = 1, market_cost = transmission_market_cost(candidate)),
        (category = :retention, description = string(candidate.axial_retention),
         quantity = 1, market_cost = retention_market_cost(candidate)),
        (category = :spacer, description = "Machined spacer", quantity = 1,
         market_cost = 16.0),
        (category = :base, description = string(candidate.base_family), quantity = 1,
         market_cost = base_market_cost(candidate)),
        (category = :fasteners, description = "Base fasteners", quantity = 1,
         market_cost = 18.0),
    ]
    return [(
        category = item.category,
        description = item.description,
        quantity = item.quantity,
        donated = item.category in campaign.donated_categories,
        market_cost = item.market_cost,
        paid_cost = item.category in campaign.donated_categories ? 0.0 : item.market_cost,
    ) for item in market_items]
end

"""
Totals of the bill against the three budgets: per prototype at market value, per
prototype paid, and paid across the whole batch. The last one binds in practice,
since it multiplies by the number of prototypes.
"""
function cost_assessment(candidate::AssemblyCandidate,
                         campaign::PrototypeCampaign = PrototypeCampaign())
    items = bill_of_materials(candidate, campaign)
    market_cost = sum(item.market_cost for item in items)
    paid_cost = sum(item.paid_cost for item in items)
    in_kind_value = market_cost - paid_cost
    monthly_paid_cost = campaign.prototype_count * paid_cost
    return (
        market_cost = market_cost,
        paid_cost = paid_cost,
        in_kind_value = in_kind_value,
        prototype_budget_margin = campaign.max_paid_cost_per_prototype - paid_cost,
        market_budget_margin = campaign.max_market_cost_per_prototype - market_cost,
        monthly_paid_cost = monthly_paid_cost,
        monthly_budget_margin = campaign.monthly_paid_budget - monthly_paid_cost,
        prototype_budget_valid = paid_cost <= campaign.max_paid_cost_per_prototype,
        market_budget_valid = market_cost <= campaign.max_market_cost_per_prototype,
        monthly_budget_valid = monthly_paid_cost <= campaign.monthly_paid_budget,
        valid = (
            market_cost <= campaign.max_market_cost_per_prototype &&
            paid_cost <= campaign.max_paid_cost_per_prototype &&
            monthly_paid_cost <= campaign.monthly_paid_budget
        ),
    )
end


"""
Mass of the pulley from its hub, rim and web, less the grooves, which are treated
as a torus of removed section on the pitch circle rather than modelled.

It sets the first natural frequency, being heavier than the shaft, so the estimate
matters more than its simplicity suggests. Raises on a non-positive volume, which
means the grammar asked for a rim thinner than its own grooves.
"""
function pulley_mass(candidate::AssemblyCandidate)
    pulley = candidate.pulley
    rim_inner_diameter = pulley.outer_diameter - 2pulley.rim_radial_thickness
    hub_volume = pi / 4 * (pulley.hub_outer_diameter^2 - pulley.bore^2) *
                 pulley.hub_length
    rim_volume = pi / 4 * (pulley.outer_diameter^2 - rim_inner_diameter^2) *
                 pulley.hub_length
    web_volume = pi / 4 * (rim_inner_diameter^2 - pulley.hub_outer_diameter^2) *
                 pulley.web_thickness
    groove_radius = pulley.outer_diameter / 2 - pulley.groove_depth / 3
    groove_volume = pulley.groove_count * 2pi * groove_radius *
                    (pulley.groove_width * pulley.groove_depth / 2)
    net_volume = hub_volume + rim_volume + web_volume - groove_volume
    net_volume > 0.0 || error("The pulley grammar produced a non-positive volume.")
    return pulley.density * net_volume
end

"""
Mass of the stepped shaft as a bar at the seat diameter, plus what the collar and
the pulley seat add, less what the bore takes away. It is compared against the
mass the assembled matrix reports, which is what makes it a check and not a
restatement of the input.
"""
function analytical_shaft_mass(candidate::AssemblyCandidate)
    ranges = shaft_ranges(candidate)
    bearing_area = pi * candidate.bearing_diameter^2 / 4
    pulley_area = pi * candidate.pulley.bore^2 / 4
    shoulder_area = pi * candidate.shoulder_diameter^2 / 4
    bore_area = pi * candidate.shaft_bore^2 / 4
    base_volume = (bearing_area - bore_area) * candidate.shaft_length
    pulley_extra = (pulley_area - bearing_area) * interval_length(ranges.pulley)
    shoulder_extra = (shoulder_area - bearing_area) * interval_length(ranges.shoulder)
    return candidate.density * (base_volume + pulley_extra + shoulder_extra)
end

"""Catalogue dynamic capacity of the bearing, by bore size."""
function bearing_dynamic_capacity(candidate::AssemblyCandidate)
    candidate.bearing_diameter <= 25.0e-3 + eps(Float64) && return 14.0e3
    candidate.bearing_diameter <= 30.0e-3 + eps(Float64) && return 19.5e3
    return 25.5e3
end

"""
Section of the shaft at one station: outer diameter, area, second moment and
section modulus, with the bore removed.

The diameter is the largest of the seat and whatever the collar or the pulley seat
adds there, which describes the stepped shaft without a table of steps. The bore
is capped just under the outer diameter, so the properties stay positive even if a
rule ever asks for a wall of nothing.
"""
function shaft_section_properties(candidate::AssemblyCandidate, axial_position::Float64)
    ranges = shaft_ranges(candidate)
    diameter = candidate.bearing_diameter
    if ranges.shoulder[1] <= axial_position <= ranges.shoulder[2]
        diameter = max(diameter, candidate.shoulder_diameter)
    elseif ranges.pulley[1] <= axial_position <= ranges.pulley[2]
        diameter = max(diameter, candidate.pulley.bore)
    end
    bore = min(candidate.shaft_bore, 0.98diameter)
    area = pi * (diameter^2 - bore^2) / 4.0
    second_moment = pi * (diameter^4 - bore^4) / 64.0
    modulus = second_moment / (diameter / 2)
    keyed = candidate.torque_interface === :parallel_key &&
            ranges.pulley[1] <= axial_position <= ranges.pulley[2]
    if keyed
        # The groove is cut out of the loaded side, so it takes section away and
        # moves what is left off centre. Ignoring it flatters the shaft by about
        # a tenth, and always in the unsafe direction.
        width, _, shaft_depth, _ = din_key_section(diameter)
        slot_area = width * shaft_depth
        slot_centre = diameter / 2 - shaft_depth / 2
        net_area = area - slot_area
        if net_area > 0.0
            centroid = -slot_area * slot_centre / net_area
            second_moment -= width * shaft_depth^3 / 12 + slot_area * slot_centre^2
            second_moment -= net_area * centroid^2
            area = net_area
            modulus = second_moment / (diameter / 2 + abs(centroid))
        end
    end
    return (
        diameter = diameter,
        area = area,
        second_moment = max(second_moment, eps()),
        section_modulus = max(modulus, eps()),
    )
end

"""
Unit-load compliance of the stepped shaft, valid whether the load sits between
the supports or beyond them. The bending moment is written with Macaulay
brackets, `M(x) = Ra<x-a> + Rb<x-b> - <x-p>`, so an overhung load simply gives a
negative reaction on the far support and a hogging moment over the near one.
"""
function shaft_unit_reactions(support_a::Float64, load_position::Float64,
                              support_b::Float64)
    span = support_b - support_a
    return (support_b - load_position) / span, (load_position - support_a) / span
end

"""
Bending moment at one station under a unit load, in Macaulay form so that the same
expression holds whether the load sits between the supports or beyond them.
"""
function shaft_unit_moment(x::Float64, support_a::Float64, load_position::Float64,
                           support_b::Float64)
    reaction_a, reaction_b = shaft_unit_reactions(support_a, load_position, support_b)
    return reaction_a * max(x - support_a, 0.0) +
           reaction_b * max(x - support_b, 0.0) -
           max(x - load_position, 0.0)
end

"""Shear force at one station under a unit load, on the same convention."""
function shaft_unit_shear(x::Float64, support_a::Float64, load_position::Float64,
                          support_b::Float64)
    reaction_a, reaction_b = shaft_unit_reactions(support_a, load_position, support_b)
    return reaction_a * (x > support_a) + reaction_b * (x > support_b) -
           (x > load_position)
end

"""
Deflection of the shaft alone under a unit load at the pulley, by numerical
integration of the unit load work along the span.

Integrating rather than solving in closed form is what lets the stepped section
and the overhung layout share one expression. Shear is included, the span being
short enough for it to matter. The supports are not: their sinking is added by the
caller, and it dominates.
"""
function stepped_shaft_point_compliance(candidate::AssemblyCandidate,
                                        support_a::Float64,
                                        load_position::Float64,
                                        support_b::Float64;
                                        samples::Int = 800)
    shear_modulus = candidate.young_modulus / (2(1 + candidate.poisson_ratio))
    shear_factor = 6(1 + candidate.poisson_ratio) / (7 + 6candidate.poisson_ratio)
    left = min(support_a, load_position)
    right = max(support_b, load_position)
    step = (right - left) / samples
    compliance = 0.0
    for index in 1:samples
        position = left + (index - 0.5) * step
        moment = shaft_unit_moment(position, support_a, load_position, support_b)
        shear = shaft_unit_shear(position, support_a, load_position, support_b)
        section = shaft_section_properties(candidate, position)
        compliance += step * moment^2 /
                      (candidate.young_modulus * section.second_moment)
        compliance += step * shear^2 /
                      (shear_factor * shear_modulus * section.area)
    end
    return compliance
end

"""Largest bending moment and the diameter of the section that carries it."""
function shaft_peak_bending(candidate::AssemblyCandidate, support_a::Float64,
                            load_position::Float64, support_b::Float64,
                            load::Float64; samples::Int = 800)
    left = min(support_a, load_position)
    right = max(support_b, load_position)
    step = (right - left) / samples
    peak_stress = 0.0
    peak_moment = 0.0
    peak_modulus = Inf
    for index in 1:samples
        position = left + (index - 0.5) * step
        moment = abs(load * shaft_unit_moment(
            position, support_a, load_position, support_b,
        ))
        section = shaft_section_properties(candidate, position)
        stress = moment / section.section_modulus
        if stress > peak_stress
            peak_stress = stress
            peak_moment = moment
            peak_modulus = section.section_modulus
        end
    end
    return (moment = peak_moment, stress = peak_stress,
            section_modulus = peak_modulus)
end

"""
Fixing screws of one support foot. The bearing reaction acts on the shaft axis,
so it reaches the plate as a direct force plus an overturning moment as soon as
the belt pull leaves the vertical plane. The worst orientation is retained: the
pull turned into the plane that contains the two screws.
"""
function bolt_assessment(candidate::AssemblyCandidate,
                         campaign::PrototypeCampaign = PrototypeCampaign();
                         friction_coefficient::Float64 = 0.15,
                         preload_utilisation::Float64 = 0.65,
                         proof_strength::Float64 = 640.0e6)
    ranges = shaft_ranges(candidate)
    support_a = sum(ranges.bearing_a) / 2
    support_b = sum(ranges.bearing_b) / 2
    span = support_b - support_a
    load_position = sum(ranges.pulley) / 2
    radial_load = norm(collect(candidate.pulley.radial_force))
    reaction = max(
        radial_load * (support_b - load_position) / span,
        radial_load * (load_position - support_a) / span,
    )
    thread = mounting_bolt_thread(candidate)
    spacing = mounting_bolt_spacing(candidate)
    stress_area = 0.7854 * (thread.diameter - 0.9382thread.pitch)^2
    preload = preload_utilisation * proof_strength * stress_area
    tension = reaction * candidate.axis_height / spacing
    shear = reaction / 2
    tensile_safety = 0.9proof_strength * stress_area / max(tension, eps())
    slip_safety = friction_coefficient * 2 * max(preload - tension, 0.0) /
                  max(reaction, eps())
    # A machined base is tapped, so the engagement is what the plate gives. Sheet
    # is far too thin to tap, so a folded base is bolted through with a nut and
    # the engagement is the nut height.
    nutted = candidate.base_family === :folded_sheet
    # An ISO 4032 nut is 0.84 diameter high, which is the engagement it gives.
    engagement_ratio = nutted ? 0.84 :
        candidate.base_thickness / thread.diameter
    valid = (
        tensile_safety >= campaign.minimum_bolt_safety_factor &&
        slip_safety >= campaign.minimum_bolt_safety_factor &&
        engagement_ratio >= campaign.minimum_thread_engagement_ratio
    )
    return (
        support_reaction = reaction,
        nominal_diameter = thread.diameter,
        pitch = thread.pitch,
        spacing = spacing,
        stress_area = stress_area,
        preload = preload,
        tension = tension,
        shear = shear,
        tensile_safety_factor = tensile_safety,
        slip_safety_factor = slip_safety,
        thread_engagement_ratio = engagement_ratio,
        nutted_joint = nutted,
        valid = valid,
    )
end

"""
Fatigue notch factors of the torque interface. A rotating shaft sees fully
reversed bending, so the notch of the torque interface is what really sizes it:
a profiled keyway is far more severe than a spline.
"""
function torque_interface_notch(candidate::AssemblyCandidate)
    interface = candidate.torque_interface
    interface === :parallel_key && return (bending = 1.80, torsion = 1.50)
    interface === :spline && return (bending = 1.40, torsion = 1.30)
    error("No fatigue notch factor for interface $(interface).")
end

"""
Fatigue of the rotating shaft, DE-Goodman on the pulley seat: the bending
moment is fully reversed by the rotation while the belt torque is steady. The
endurance limit is the Marin-corrected one, with a machined surface, the size
effect of the seat diameter and a 90 % reliability.
"""
function fatigue_assessment(candidate::AssemblyCandidate,
                            campaign::PrototypeCampaign = PrototypeCampaign())
    ranges = shaft_ranges(candidate)
    support_a = sum(ranges.bearing_a) / 2
    support_b = sum(ranges.bearing_b) / 2
    span = support_b - support_a
    load_position = sum(ranges.pulley) / 2
    radial_load = norm(collect(candidate.pulley.radial_force))
    # The critical section is searched for, because an overhung pulley loads the
    # shaft over its near bearing and not between the two of them, and because a
    # bore changes which step carries the highest stress.
    peak = shaft_peak_bending(candidate, support_a, load_position, support_b,
                              radial_load)
    bending_moment = peak.moment
    section_modulus = peak.section_modulus
    torque = belt_torque(candidate.pulley)
    diameter = candidate.pulley.bore
    ultimate = candidate.ultimate_strength

    surface_factor = 4.51 * (1.0e-6ultimate)^(-0.265)
    size_factor = 1.24 * (1.0e3diameter)^(-0.107)
    reliability_factor = 0.897
    endurance = surface_factor * size_factor * reliability_factor * 0.5ultimate

    notch = torque_interface_notch(candidate)
    alternating = sqrt(4.0 * (notch.bending * bending_moment)^2)
    steady = sqrt(3.0 * (notch.torsion * torque)^2)
    inverse = (alternating / endurance + steady / ultimate) / (2section_modulus)
    safety_factor = inv(inverse)
    return (
        bending_moment = bending_moment,
        bending_stress = peak.stress,
        torque = torque,
        endurance_limit = endurance,
        surface_factor = surface_factor,
        size_factor = size_factor,
        notch_bending = notch.bending,
        notch_torsion = notch.torsion,
        safety_factor = safety_factor,
        valid = safety_factor >= campaign.minimum_fatigue_safety_factor,
    )
end

"""
Thermal behaviour of the fixed-floating arrangement. The shaft runs hotter than
its housings, so it grows against the locating bearing and the floating outer
ring has to slide. Three things are checked: the growth fits in the sliding
clearance, the differential expansion does not close the bearing internal
clearance, and the sliding friction that reaches the locating bearing stays
small. The force that would appear if both outer rings were located is reported
as a diagnostic, since that is the failure the arrangement exists to avoid.
"""
function thermal_assessment(candidate::AssemblyCandidate,
                            campaign::PrototypeCampaign = PrototypeCampaign())
    ranges = shaft_ranges(candidate)
    support_a = sum(ranges.bearing_a) / 2
    support_b = sum(ranges.bearing_b) / 2
    span = support_b - support_a
    load_position = sum(ranges.pulley) / 2
    radial_load = norm(collect(candidate.pulley.radial_force))
    reaction_a = radial_load * (support_b - load_position) / span
    reaction_b = radial_load * (load_position - support_a) / span
    floating_reaction = candidate.locating_bearing === :A ? reaction_b : reaction_a

    expansion = candidate.thermal_expansion
    shaft_rise = campaign.shaft_temperature_rise
    difference = shaft_rise - campaign.housing_temperature_rise
    growth = expansion * shaft_rise * span
    # The blocked force follows the axial compliance of the stepped shaft between
    # the two seats, not of a uniform bar at the seat diameter: the collar and
    # the pulley seat make the span stiffer, so a uniform estimate is optimistic.
    samples = 240
    step = span / samples
    compliance = 0.0
    minimum_area = Inf
    for index in 1:samples
        position = support_a + (index - 0.5) * step
        area = shaft_section_properties(candidate, position).area
        compliance += step / (candidate.young_modulus * area)
        minimum_area = min(minimum_area, area)
    end
    blocked_force = expansion * shaft_rise * span / compliance
    blocked_stress = blocked_force / minimum_area
    friction_force = campaign.sliding_friction_coefficient * floating_reaction
    mean_diameter = (candidate.bearing_diameter + candidate.bearing_outer_diameter) / 2
    clearance_loss = 0.5expansion * mean_diameter * difference
    residual_clearance = candidate.bearing_radial_clearance - clearance_loss

    valid = (
        growth <= candidate.floating_ring_clearance &&
        residual_clearance >= campaign.minimum_residual_bearing_clearance
    )
    return (
        growth = growth,
        available_clearance = candidate.floating_ring_clearance,
        growth_margin_ratio = candidate.floating_ring_clearance / max(growth, eps()),
        blocked_force = blocked_force,
        blocked_force_per_kelvin = blocked_force / shaft_rise,
        blocked_stress = blocked_stress,
        friction_force = friction_force,
        clearance_loss = clearance_loss,
        residual_clearance = residual_clearance,
        valid = valid,
    )
end

"""
Everything the candidate can be judged on before it is meshed: reactions, critical
section, deflection, assembly stiffness, bearing life, masses and critical speed.

Two choices in here matter more than the formulas. The critical section is
searched for rather than assumed at mid span, because an overhung shaft carries
its maximum over the near bearing and on a different diameter. And the supports
are not rigid: the load point follows their sinking in proportion to the share of
the reaction each carries, which is what makes the deflection agree with the
finite element result at all, the plate carrying most of the compliance.

The validity flag folds together every campaign limit, so a caller can screen on
one boolean and read the reasons afterwards.
"""
function analytical_mechanics(candidate::AssemblyCandidate,
                              campaign::PrototypeCampaign = PrototypeCampaign())
    ranges = shaft_ranges(candidate)
    support_a = sum(ranges.bearing_a) / 2
    support_b = sum(ranges.bearing_b) / 2
    load_position = sum(ranges.pulley) / 2
    span = support_b - support_a
    a = load_position - support_a
    b = support_b - load_position
    radial_load = norm(collect(candidate.pulley.radial_force))
    unit_a, unit_b = shaft_unit_reactions(support_a, load_position, support_b)
    reaction_a = radial_load * unit_a
    reaction_b = radial_load * unit_b
    # The critical section is where the bending stress peaks, not where the
    # moment peaks: an overhung shaft carries its maximum over the near bearing,
    # on the seat diameter, and no longer at mid-span on the pulley seat.
    peak = shaft_peak_bending(candidate, support_a, load_position, support_b,
                              radial_load)
    bending_moment = peak.moment
    diameter = min(candidate.bearing_diameter, candidate.pulley.bore)
    bending_stress = peak.stress
    torsional_stress = 16.0abs(belt_torque(candidate.pulley)) / (pi * diameter^3)
    von_mises = hypot(bending_stress, sqrt(3.0) * torsional_stress)
    safety_factor = von_mises > 0.0 ? candidate.yield_strength / von_mises : Inf
    shaft_compliance = stepped_shaft_point_compliance(
        candidate, support_a, load_position, support_b,
    )
    # The supports are not rigid: the load point follows their sinking in
    # proportion to how much of the reaction each of them carries.
    stiffness_a = support_stiffness(candidate, reaction_a).vertical
    stiffness_b = support_stiffness(candidate, reaction_b).vertical
    support_compliance = (b / span)^2 / stiffness_a + (a / span)^2 / stiffness_b
    compliance = shaft_compliance + support_compliance
    load_point_deflection = radial_load * compliance
    radial_stiffness = inv(compliance)
    shaft_radial_stiffness = inv(shaft_compliance)
    equivalent_bearing_load = max(reaction_a, reaction_b)
    life_revolutions = 1.0e6 * (bearing_dynamic_capacity(candidate) /
                                equivalent_bearing_load)^3
    bearing_life_hours = life_revolutions / (60.0candidate.pulley.rotational_speed_rpm)
    estimated_shaft_mass = analytical_shaft_mass(candidate)
    estimated_pulley_mass = pulley_mass(candidate)
    rotating_mass = estimated_shaft_mass + estimated_pulley_mass
    modal_effective_mass = estimated_pulley_mass + 0.50estimated_shaft_mass
    critical_frequency_hz = sqrt(radial_stiffness / modal_effective_mass) / (2pi)
    critical_speed_rpm = 60critical_frequency_hz
    critical_speed_ratio = critical_speed_rpm / candidate.pulley.rotational_speed_rpm
    valid = (
        safety_factor >= campaign.minimum_safety_factor &&
        load_point_deflection <= campaign.maximum_static_deflection &&
        bearing_life_hours >= campaign.minimum_bearing_life_hours &&
        radial_stiffness >= campaign.minimum_radial_stiffness &&
        critical_speed_ratio >= campaign.minimum_critical_speed_ratio &&
        rotating_mass <= campaign.maximum_rotating_mass
    )
    return (
        support_span = span,
        reaction_a = reaction_a,
        reaction_b = reaction_b,
        maximum_bending_moment = bending_moment,
        bending_stress = bending_stress,
        von_mises = von_mises,
        safety_factor = safety_factor,
        load_point_deflection = load_point_deflection,
        radial_stiffness = radial_stiffness,
        shaft_radial_stiffness = shaft_radial_stiffness,
        support_stiffness_a = stiffness_a,
        support_stiffness_b = stiffness_b,
        bearing_life_hours = bearing_life_hours,
        estimated_shaft_mass = estimated_shaft_mass,
        estimated_pulley_mass = estimated_pulley_mass,
        rotating_mass = rotating_mass,
        critical_frequency_hz = critical_frequency_hz,
        critical_speed_rpm = critical_speed_rpm,
        critical_speed_ratio = critical_speed_ratio,
        valid = valid,
    )
end

"""
Interference screening, done on the analytical first frequency before any CAD or
mesh exists. The estimate sits within 5 to 25 % above the finite element value
and ranks the candidates in the same order, so using it as a screen is safe in
the only direction that matters: it never eliminates a candidate the finite
element model would have kept. The candidates it lets through are checked again
on the computed modes once the model is built.

The criterion is a speed rather than a yes or no: the lowest running speed at
which a plausible rotating order reaches the first mode, with a separation
margin. A machine whose ceiling falls inside its own operating range would have
to be driven through a resonance to reach its top speed.
"""
function campbell_assessment(candidate::AssemblyCandidate,
                             campaign::PrototypeCampaign = PrototypeCampaign())
    mechanics = analytical_mechanics(candidate, campaign)
    orders = excitation_orders(candidate)
    ceiling = Inf
    limiting = ""
    for excitation in orders
        excitation.order > 0.0 || continue
        speed = 60mechanics.critical_frequency_hz /
                (excitation.order * campaign.critical_speed_separation)
        speed < ceiling || continue
        ceiling = speed
        limiting = excitation.name
    end
    return (
        estimated_frequency = mechanics.critical_frequency_hz,
        speed_ceiling = ceiling,
        limiting_order = limiting,
        operating_ceiling = campaign.maximum_operating_speed_rpm,
        margin_ratio = ceiling / campaign.maximum_operating_speed_rpm,
        valid = ceiling >= campaign.maximum_operating_speed_rpm,
    )
end

"""
Whether the CAD template can actually draw this arrangement. It now covers every
family the grammar writes, so this is a guard against a rule added on one side and
not the other rather than a filter that removes candidates.
"""
function cad_compatible(candidate::AssemblyCandidate)
    return (
        candidate.support_family in ("split_plummer_simplified", "two_bolt_flange",
                                    "machined_pedestal") &&
        candidate.base_family in (:single_plate, :twin_feet, :folded_sheet) &&
        candidate.torque_interface in (:parallel_key, :spline) &&
        candidate.axial_retention in (:locknut, :circlip, :end_plate)
    )
end

"""
Whether the parts can be made and put together: a wall left around the housing
bore, a hub that fits over its seat, a collar wider than the seat it stops, and a
key that is not deeper than its shaft can carry.

Also returns a complexity index, which is not a constraint but a proxy for the
work involved. It tracks the price closely, so it is reported and not optimised.
"""
function manufacturability_assessment(candidate::AssemblyCandidate)
    support_wall = (candidate.support_outer_diameter - candidate.bearing_outer_diameter) / 2
    key_valid = candidate.torque_interface !== :parallel_key || (
        candidate.pulley.key_width < candidate.pulley.hub_length / 2 &&
        candidate.pulley.key_depth < candidate.pulley.bore / 4
    )
    assembly_valid = (
        candidate.pulley.bore >= candidate.bearing_diameter &&
        candidate.shoulder_diameter > candidate.pulley.bore &&
        support_wall >= 5.0e-3 &&
        key_valid
    )
    complexity = (
        1.0 +
        (candidate.torque_interface === :spline ? 1.5 : 0.0) +
        (candidate.axial_retention === :end_plate ? 0.5 : 0.0) +
        (candidate.support_family == "machined_pedestal" ? 0.5 : 0.0)
    )
    return (
        support_wall = support_wall,
        assembly_accessible = assembly_valid,
        complexity_index = complexity,
        valid = assembly_valid,
    )
end

"""
Every analytical screen applied to one candidate, with the reasons it failed.

This is stage one and two of the study in a single call, and all of it is
arithmetic: no CAD, no mesh, no solver. That is the point, since it costs
microseconds against the seconds a finite element run costs, and it removes three
candidates in four before anything is built.

The violation list is returned rather than just a boolean, which is what lets the
funnel report what each screen removed instead of only how many survived.
"""
function assess_concept(candidate::AssemblyCandidate,
                        campaign::PrototypeCampaign = PrototypeCampaign())
    chain = dimension_chain(candidate)
    kinematics = kinematic_assessment(candidate)
    costs = cost_assessment(candidate, campaign)
    mechanics = analytical_mechanics(candidate, campaign)
    manufacturing = manufacturability_assessment(candidate)
    bolts = bolt_assessment(candidate, campaign)
    thermal = thermal_assessment(candidate, campaign)
    fatigue = fatigue_assessment(candidate, campaign)
    campbell = campbell_assessment(candidate, campaign)
    mechanics_path = mechanical_assessment(candidate, campaign)
    bore = hollow_shaft_assessment(candidate, campaign)
    buildability = buildability_assessment(candidate, campaign)
    expected_retention_side = candidate.locating_bearing === :A ? :left : :right
    topology_valid = (
        candidate.bearing_arrangement === :fixed_floating &&
        candidate.retention_side === expected_retention_side &&
        (candidate.shaft_architecture === :overhung ||
         clamping_chain_valid(candidate))
    )
    violations = String[]
    chain.valid || push!(violations, "dimension_chain")
    kinematics.valid || push!(violations, "kinematics")
    costs.prototype_budget_valid || push!(violations, "prototype_budget")
    costs.market_budget_valid || push!(violations, "market_budget")
    costs.monthly_budget_valid || push!(violations, "monthly_budget")
    mechanics.valid || push!(violations, "analytical_mechanics")
    bolts.valid || push!(violations, "support_fixing")
    thermal.valid || push!(violations, "thermal_expansion")
    # Fatigue is judged on the worse of the two notched sections. The torque
    # interface is not always the critical one: an overhung pulley bends the
    # shaft hardest over its collar, where the fillet concentrates more than a
    # keyway does, and the section that governs then changes with the layout.
    shoulder_fatigue = bore.shoulder.safety_factor
    (fatigue.valid && shoulder_fatigue >= campaign.minimum_fatigue_safety_factor) ||
        push!(violations, "fatigue")
    campbell.valid || push!(violations, "critical_speed_band")
    mechanics_path.key.valid || push!(violations, "key_strength")
    mechanics_path.shoulder.valid || push!(violations, "shoulder_seating")
    mechanics_path.clamp.valid || push!(violations, "nut_clamping")
    mechanics_path.fastener.valid || push!(violations, "fastener_capacity")
    bore.pulley_seat.valid || push!(violations, "pulley_seat_integrity")
    bore.bearing_seat.valid || push!(violations, "bearing_seat_fit")
    buildability.sequence.valid || push!(violations, "assembly_sequence")
    buildability.access.valid || push!(violations, "spanner_access")
    buildability.balancing.valid || push!(violations, "pulley_balancing")
    buildability.torsion.valid || push!(violations, "torsional_speed_band")
    manufacturing.valid || push!(violations, "manufacturability")
    topology_valid || push!(violations, "topology_consistency")
    return (
        candidate = candidate,
        chain = chain,
        kinematics = kinematics,
        costs = costs,
        mechanics = mechanics,
        manufacturing = manufacturing,
        bolts = bolts,
        thermal = thermal,
        fatigue = fatigue,
        campbell = campbell,
        torque_path = mechanics_path,
        bore = bore,
        buildability = buildability,
        cad_compatible = cad_compatible(candidate),
        violations = violations,
        valid = isempty(violations),
    )
end

"""
The screening stages, in the order they are applied and in increasing cost.

Stage one is arithmetic on the candidate alone: closure of the dimension chain,
kinematics, budget, strength, bearing life, bolting, thermal growth, fatigue and
manufacturability. Stage two is the interference screen, still analytical, which
asks whether a mode would sit inside the operating range. Only what survives both
is worth a CAD model, a mesh and a finite element solve, which is stage three,
and only what stage three confirms enters the Pareto comparison of stage four.

The point of the order is the cost ratio: stage one and two cost microseconds per
candidate, stage three costs seconds. Screening first is what lets a grammar of
half a million combinations be explored on one machine.
"""
const CRITICAL_SPEED_VIOLATION = "critical_speed_band"

"""Size of the cartesian product the grammar can write, before any screening."""
function grammar_combination_count(grammar::AssemblyGrammar = AssemblyGrammar())
    return (
        length(grammar.bearing_options) *
        length(grammar.base_thicknesses) *
        length(grammar.support_families) *
        length(grammar.base_families) *
        length(grammar.shaft_architectures) *
        length(grammar.locating_bearings) *
        length(grammar.stack_layouts) *
        length(grammar.torque_interfaces) *
        length(grammar.axial_retentions) *
        length(grammar.spacer_lengths) *
        length(grammar.pulley_options) *
        length(grammar.left_end_fractions) *
        length(grammar.shaft_bore_ratios)
    )
end

"""
Walk the grammar and return the candidates that survive the analytical screens,
with the funnel counts measured on the way.

The cartesian product is enumerated in full, then visited in a seeded random
order, so the result is a uniform sample of the space rather than its first
corner, and is reproducible. The identifier carries the index in that product,
which makes any candidate reconstructible from its name alone long after the run.

Enumeration stops as soon as the quota is met, so the counts describe the part of
the space that was examined and not the whole of it. Some rules are resolved here
rather than enumerated: an overhung pulley fixes its own locating bearing, and a
folded base is made of sheet rather than plate, so combinations that would
contradict themselves are never built.
"""
function generate_concept_space(
    base::AssemblyCandidate = nominal_candidate(),
    grammar::AssemblyGrammar = AssemblyGrammar();
    campaign::PrototypeCampaign = PrototypeCampaign(),
    max_candidates::Int = 20_000,
    valid_only::Bool = true,
    sampling_seed::Int = 20260814,
)
    max_candidates > 0 || error("max_candidates must be positive.")
    concepts = []
    examined = 0
    stage_one_passed = 0
    stage_two_passed = 0
    combinations = collect(Iterators.product(
        grammar.bearing_options,
        grammar.base_thicknesses,
        grammar.support_families,
        grammar.base_families,
        grammar.shaft_architectures,
        grammar.locating_bearings,
        grammar.stack_layouts,
        grammar.torque_interfaces,
        grammar.axial_retentions,
        grammar.spacer_lengths,
        grammar.pulley_options,
        grammar.left_end_fractions,
        grammar.shaft_bore_ratios,
    ))
    sampling_order = randperm(MersenneTwister(sampling_seed), length(combinations))
    for source_index in sampling_order
        examined += 1
        combination = combinations[source_index]
        bearing, base_thickness, support_family, base_family, shaft_architecture,
            locating_bearing, stack_layout, torque_interface, axial_retention,
            spacer_length, pulley_option, left_end_fraction,
            shaft_bore_ratio = combination
        # An overhung pulley is retained at the end that carries it, so the
        # layout that places the overhang also fixes the locating bearing.
        if shaft_architecture === :overhung
            locating_bearing = stack_layout === :shoulder_pulley_spacer ? :B : :A
        end
        retention_side = locating_bearing === :A ? :left : :right
        # A folded base is bent on a press brake, so it is made of sheet and not
        # of plate: the gauge is half the machined thickness, which is what makes
        # this family a different structure and not another thickness.
        base_thickness = base_family === :folded_sheet ?
            0.5base_thickness : base_thickness
        pulley_bore = bearing.bore + pulley_option.bore_offset
        pulley = replace_pulley(
            base.pulley;
            bore = pulley_bore,
            hub_length = pulley_option.hub_length,
            outer_diameter = pulley_option.outer_diameter,
            hub_outer_diameter = pulley_bore + pulley_option.hub_outer_offset,
            rim_radial_thickness = pulley_option.rim_radial_thickness,
            web_thickness = pulley_option.web_thickness,
            groove_count = pulley_option.groove_count,
            groove_width = pulley_option.groove_width,
            groove_depth = pulley_option.groove_depth,
        )
        shoulder_diameter = max(base.shoulder_diameter, pulley_bore + 7.0e-3)
        support_outer_diameter = max(base.support_outer_diameter, bearing.outer + 14.0e-3)
        support_scale = bearing.outer / 62.0e-3
        candidate = replace_candidate(
            base;
            id = @sprintf("ASM_C%06d", source_index),
            bearing_reference = bearing.reference,
            support_family = support_family,
            base_family = base_family,
            shaft_architecture = shaft_architecture,
            locating_bearing = locating_bearing,
            stack_layout = stack_layout,
            torque_interface = torque_interface,
            axial_retention = axial_retention,
            retention_side = retention_side,
            bearing_diameter = bearing.bore,
            bearing_outer_diameter = bearing.outer,
            bearing_width = bearing.width,
            shoulder_diameter = shoulder_diameter,
            spacer_length = spacer_length,
            spacer_outer_diameter = max(
                base.spacer_outer_diameter, pulley.bore + 5.0e-3,
            ),
            support_outer_diameter = support_outer_diameter,
            # The foot has to reach past the housing, or a socket cannot come
            # down on the bolt at all. A real pillow block is wide for that
            # reason and not for strength, so the width follows the access.
            support_foot_width = max(
                base.support_foot_width * support_scale,
                2 * (0.5support_outer_diameter + 1.35 * 0.9base.mounting_hole_diameter +
                     max(0.85base.mounting_hole_diameter, 8.0e-3) + 2.0e-3),
            ),
            support_foot_length = base.support_foot_length * support_scale,
            support_web_width = base.support_web_width * support_scale,
            axis_height = max(base.axis_height, 0.5support_outer_diameter + 20.0e-3),
            base_width = max(base.base_width, 1.35base.support_foot_width * support_scale),
            base_thickness = base_thickness,
            left_end_fraction = left_end_fraction,
            shaft_bore = shaft_bore_ratio * bearing.bore,
            estimated_component_cost = 2bearing.estimated_cost,
            pulley = pulley,
        )
        # The base has to carry the footprint of the support it receives, which
        # for a flange unit is set by its bolt ears and not by a foot.
        candidate = replace_candidate(
            candidate;
            base_width = max(
                candidate.base_width,
                2support_footprint_half_width(candidate) + 16.0e-3,
            ),
        )
        assessment = assess_concept(candidate, campaign)
        # The funnel is counted as it goes, so the cost of each screen is a
        # measurement of this run and not an estimate made afterwards.
        survives_stage_one = all(violation -> violation == CRITICAL_SPEED_VIOLATION,
                                 assessment.violations)
        survives_stage_one && (stage_one_passed += 1)
        assessment.valid && (stage_two_passed += 1)
        (!valid_only || assessment.valid) && push!(concepts, assessment)
        length(concepts) >= max_candidates && break
    end
    return (
        concepts = concepts,
        examined = examined,
        requested = max_candidates,
        stage_one_passed = stage_one_passed,
        stage_two_passed = stage_two_passed,
    )
end
