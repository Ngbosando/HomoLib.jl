"""
Diameter of the shaft at one station, as a part sliding along it would meet.

Built from the layout rather than from the solid, because what stops a part is
the largest diameter between where it starts and where it stops, and that is a
question about the sequence of seats and not about the geometry.
"""
function shaft_profile(candidate::AssemblyCandidate)
    ranges = shaft_ranges(candidate)
    return [
        (interval = ranges.shoulder, diameter = candidate.shoulder_diameter),
        (interval = ranges.pulley, diameter = candidate.pulley.bore),
    ]
end

"""Largest diameter a part crosses on its way in, from one end to a station."""
function largest_crossed_diameter(candidate::AssemblyCandidate, target::Float64,
                                  from_left::Bool)
    ranges = shaft_ranges(candidate)
    largest = candidate.bearing_diameter
    for step in shaft_profile(candidate)
        start, stop = step.interval
        crossed = from_left ? stop <= target : start >= target
        crossed && (largest = max(largest, step.diameter))
    end
    return largest
end

"""
Whether every part can reach its seat from one end of the shaft.

A ring, a hub or a nut goes on by sliding, so it has to clear every diameter
between the end it enters by and the seat it stops on. The rule sounds obvious
and is the one that quietly fails: the collar is deliberately larger than the
pulley bore, so it stops the pulley, and if the retention is on the same side the
pulley cannot be fitted at all.

Each part is allowed either direction, and refused only when neither works. The
directions are reported, because the answer is a build order and not just a
verdict.
"""
function assembly_sequence_assessment(candidate::AssemblyCandidate)
    ranges = shaft_ranges(candidate)
    parts = [
        (name = "bearing A", bore = candidate.bearing_diameter,
         station = sum(ranges.bearing_a) / 2),
        (name = "bearing B", bore = candidate.bearing_diameter,
         station = sum(ranges.bearing_b) / 2),
        (name = "pulley", bore = candidate.pulley.bore,
         station = sum(ranges.pulley) / 2),
        (name = "spacer", bore = candidate.bearing_diameter,
         station = sum(ranges.spacer) / 2),
    ]
    directions = String[]
    blocked = String[]
    for part in parts
        from_left = largest_crossed_diameter(candidate, part.station, true)
        from_right = largest_crossed_diameter(candidate, part.station, false)
        # A part clears a station when its bore is not smaller than everything
        # it must pass, the interference of its own seat excepted.
        left_ok = part.bore >= from_left - eps()
        right_ok = part.bore >= from_right - eps()
        if left_ok
            push!(directions, part.name * " from the left")
        elseif right_ok
            push!(directions, part.name * " from the right")
        else
            push!(blocked, part.name)
        end
    end
    return (
        order = directions,
        blocked = blocked,
        valid = isempty(blocked),
    )
end

"""
Whether a spanner can reach the base bolts.

A socket comes down on the head from above and needs its own room, so a bolt
sitting under the overhang of the housing cannot be tightened however correct it
is structurally. The housing is a cylinder on the shaft axis, so it shadows every
bolt closer to the axis than its own radius, and the foot has to reach past that
shadow rather than merely be wide enough to carry the load.

This is the one rule here that is about building the machine and not about it
working, which is exactly why it is the kind that gets left out.
"""
function fastener_access_assessment(candidate::AssemblyCandidate)
    hole_radius = candidate.mounting_hole_diameter / 2
    head_radius = 0.9candidate.mounting_hole_diameter
    # A socket wall is about a third of the head radius on each side.
    socket_radius = 1.35head_radius
    crown_radius = candidate.support_outer_diameter / 2
    bolt_offset = candidate.support_family == "two_bolt_flange" ?
        support_footprint_half_width(candidate) -
            max(head_radius, hole_radius) - 3.0e-3 :
        candidate.support_foot_width / 2 - max(1.7hole_radius, 8.0e-3)
    clearance = bolt_offset - socket_radius - crown_radius
    return (
        bolt_offset = bolt_offset,
        crown_radius = crown_radius,
        socket_radius = socket_radius,
        clearance = clearance,
        valid = clearance >= 0.0,
    )
end

"""
Whether the pulley can be balanced once it is made.

The response to residual unbalance is computed elsewhere on the assumption that
the pulley is balanced to a grade; that assumption costs nothing to state and
something to honour. Correcting a grade needs material to remove and somewhere to
remove it from, so the rim has to be thick enough to take a drill without
breaking into the groove bottom.

The correction mass follows from the grade and the running speed, and is tiny at
this size; what the rule really tests is whether the rim was drawn thick enough
to be worked on at all.
"""
function balancing_assessment(candidate::AssemblyCandidate,
                              campaign::PrototypeCampaign = PrototypeCampaign())
    pulley = candidate.pulley
    speed = 2pi * pulley.rotational_speed_rpm / 60
    mass = pulley_mass(candidate)
    # ISO 1940 grade: the permissible eccentricity times the speed is the grade.
    permissible_eccentricity = campaign.balance_grade / max(speed, eps())
    correction = mass * permissible_eccentricity
    correction_radius = pulley.outer_diameter / 2 - pulley.groove_depth
    correction_mass = correction / max(correction_radius, eps())
    remaining_rim = pulley.rim_radial_thickness - pulley.groove_depth
    return (
        permissible_eccentricity = permissible_eccentricity,
        correction_mass = correction_mass,
        correction_radius = correction_radius,
        remaining_rim = remaining_rim,
        valid = remaining_rim >= campaign.minimum_balancing_rim,
    )
end

"""
Torsional mode of the rotating line, and whether an order can reach it.

The shaft is checked in bending everywhere and never in torsion, which is the
usual omission on a belt drive: the pulley is a flywheel on a torsional spring,
and the belt pulls once per turn. The mode is estimated with the driven end held,
the pulley carrying the whole inertia, and the shaft between them integrated as a
stepped tube so the bore counts, because a bore removes far more torsional
stiffness than it removes mass.

Compared against the same rotating orders as the bending modes, over the same
operating range, so the two criteria say the same kind of thing.
"""
function torsional_assessment(candidate::AssemblyCandidate,
                              campaign::PrototypeCampaign = PrototypeCampaign();
                              samples::Int = 200)
    ranges = shaft_ranges(candidate)
    load_position = sum(ranges.pulley) / 2
    output_position = candidate.retention_side === :right ?
        ranges.shaft[1] : ranges.shaft[2]
    shear_modulus = candidate.young_modulus / (2(1 + candidate.poisson_ratio))
    left = min(load_position, output_position)
    right = max(load_position, output_position)
    step = (right - left) / samples
    compliance = 0.0
    for index in 1:samples
        position = left + (index - 0.5) * step
        diameter = shaft_section_properties(candidate, position).diameter
        bore = min(candidate.shaft_bore, 0.98diameter)
        polar = pi * (diameter^4 - bore^4) / 32
        compliance += step / (shear_modulus * polar)
    end
    stiffness = inv(compliance)
    # The pulley is a ring: most of its mass sits at the rim.
    inertia = pulley_mass(candidate) *
              ((candidate.pulley.outer_diameter / 2)^2 +
               (candidate.pulley.hub_outer_diameter / 2)^2) / 2
    frequency = sqrt(stiffness / inertia) / (2pi)

    ceiling = Inf
    limiting = ""
    for excitation in excitation_orders(candidate)
        excitation.order > 0.0 || continue
        speed = 60frequency / (excitation.order * campaign.critical_speed_separation)
        speed < ceiling || continue
        ceiling = speed
        limiting = excitation.name
    end
    return (
        stiffness = stiffness,
        inertia = inertia,
        frequency = frequency,
        speed_ceiling = ceiling,
        limiting_order = limiting,
        margin_ratio = ceiling / campaign.maximum_operating_speed_rpm,
        valid = ceiling >= campaign.maximum_operating_speed_rpm,
    )
end

"""
The rules about building the machine and turning it, gathered in one verdict.

They have nothing in common physically, which is the point: what they share is
that each was left out of the first pass because none of them is about a stress.
"""
function buildability_assessment(candidate::AssemblyCandidate,
                                 campaign::PrototypeCampaign = PrototypeCampaign())
    sequence = assembly_sequence_assessment(candidate)
    access = fastener_access_assessment(candidate)
    balancing = balancing_assessment(candidate, campaign)
    torsion = torsional_assessment(candidate, campaign)
    return (
        sequence = sequence,
        access = access,
        balancing = balancing,
        torsion = torsion,
        valid = sequence.valid && access.valid && balancing.valid && torsion.valid,
    )
end
