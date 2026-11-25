"""
Chamfer radius of the bearing rings, which caps the fillet the shaft may carry.

A ring seats against a square face, so anything the shaft leaves in the corner
has to fit under the ring chamfer. That makes the catalogue radius an upper bound
on the shaft fillet, and the fillet is what sets the stress concentration: the
shoulder is squeezed between a bearing that wants it sharp and fatigue that wants
it round.
"""
function bearing_chamfer_radius(candidate::AssemblyCandidate)
    candidate.bearing_diameter <= 25.0e-3 + eps(Float64) && return 1.0e-3
    candidate.bearing_diameter <= 30.0e-3 + eps(Float64) && return 1.0e-3
    return 1.1e-3
end

"""
Stress concentration of a shouldered shaft in bending, from the Shigley fit of
the Peterson chart, `Kt = A (r/d)^b` with A and b read off the diameter ratio.

Outside the charted range the ends are held rather than extrapolated: the fit
turns on itself below a very small fillet and would return a concentration lower
than one, which is the sort of number that quietly passes a fatigue check.
"""
function shoulder_stress_concentration(diameter_ratio::Float64, radius_ratio::Float64)
    ratios = [1.10, 1.50, 2.00, 6.00]
    coefficients = [0.9440, 0.8967, 0.8114, 0.7200]
    exponents = [-0.3070, -0.3222, -0.3465, -0.3690]
    clamped = clamp(diameter_ratio, first(ratios), last(ratios))
    index = searchsortedlast(ratios, clamped)
    index = min(index, length(ratios) - 1)
    weight = (clamped - ratios[index]) / (ratios[index + 1] - ratios[index])
    a = coefficients[index] + weight * (coefficients[index + 1] - coefficients[index])
    b = exponents[index] + weight * (exponents[index + 1] - exponents[index])
    return max(1.0, a * clamp(radius_ratio, 0.005, 0.30)^b)
end

"""
Contact pressure of an interference fit, by Lamé, with the bore taken into
account.

This is the calculation a bore changes most. A solid shaft resists the ring by
its whole section; a bored one gives way inwards, so the same interference
produces less pressure and less grip. Ignoring the bore therefore overstates how
firmly the inner ring is held, which is the failure that makes a ring creep on
its seat and polish it away.

Returns the pressure, the torque the joint can transmit by friction, and the
radial expansion the ring sees, which is what eats the internal clearance.
"""
function interference_fit(candidate::AssemblyCandidate, seat_diameter::Float64,
                          hub_outer_diameter::Float64, interference::Float64,
                          seat_length::Float64)
    shaft_outer = seat_diameter / 2
    shaft_inner = candidate.shaft_bore / 2
    hub_outer = hub_outer_diameter / 2
    modulus = candidate.young_modulus
    poisson = candidate.poisson_ratio
    hub_term = (hub_outer^2 + shaft_outer^2) / (hub_outer^2 - shaft_outer^2) + poisson
    shaft_term = (shaft_outer^2 + shaft_inner^2) / (shaft_outer^2 - shaft_inner^2) - poisson
    pressure = interference / (2shaft_outer * (hub_term + shaft_term) / modulus)
    area = pi * seat_diameter * seat_length
    grip_torque = candidate.fit_friction_coefficient * pressure * area * shaft_outer
    ring_expansion = pressure * shaft_outer * hub_term / modulus
    return (
        pressure = pressure,
        grip_torque = grip_torque,
        ring_expansion = ring_expansion,
        solid_pressure = interference /
            (2shaft_outer * (hub_term + 1.0 - poisson) / modulus),
    )
end

"""
Whether the bored pulley seat holds the hub, and whether it caves in doing so.

Two failures, and a bore makes both worse. The joint has to grip: the fit alone
should carry the belt torque, since a key that takes the whole load is a key that
has already let the hub move. And the seat has to survive the pressure that grip
demands, which on a thin wall means collapsing inwards rather than yielding: the
long tube under external pressure buckles at `E (t/R)^3 / (4 (1 - nu^2))`, and
that limit falls with the cube of the wall.

The wall is also checked against yield in hoop, because a short thick seat gives
way that way before it ever buckles.
"""
function pulley_seat_assessment(candidate::AssemblyCandidate,
                                campaign::PrototypeCampaign = PrototypeCampaign())
    seat = candidate.pulley.bore
    fit = interference_fit(
        candidate, seat, candidate.pulley.hub_outer_diameter,
        candidate.hub_seat_interference, candidate.pulley.hub_length,
    )
    torque = abs(belt_torque(candidate.pulley))
    wall = (seat - candidate.shaft_bore) / 2
    mean_radius = (seat + candidate.shaft_bore) / 4
    buckling_pressure = candidate.shaft_bore <= 0.0 ? Inf :
        candidate.young_modulus * (wall / mean_radius)^3 /
        (4 * (1 - candidate.poisson_ratio^2))
    hoop_stress = candidate.shaft_bore <= 0.0 ? 0.0 :
        fit.pressure * mean_radius / wall
    return (
        pressure = fit.pressure,
        solid_pressure = fit.solid_pressure,
        grip_torque = fit.grip_torque,
        grip_safety = fit.grip_torque / max(torque, eps()),
        wall_thickness = wall,
        buckling_pressure = buckling_pressure,
        buckling_safety = buckling_pressure / max(fit.pressure, eps()),
        hoop_stress = hoop_stress,
        hoop_safety = candidate.yield_strength / max(hoop_stress, eps()),
        valid = (
            fit.grip_torque >= campaign.minimum_fit_grip_safety * torque &&
            buckling_pressure >= campaign.minimum_buckling_safety * fit.pressure &&
            hoop_stress <= candidate.yield_strength / campaign.minimum_safety_factor
        ),
    )
end

"""
Whether the bored bearing seats hold their rings without closing the clearance.

The inner ring is pressed on because the load turns relative to it; that press
expands its raceway and eats the internal clearance, and a bearing whose
clearance has gone runs hot and dies. On a hollow shaft the expansion is smaller,
which is the one place the bore helps, and the assessment reports both so the
difference can be seen rather than assumed.

What the bore costs instead is grip: the seat must still hold the ring against
the friction that drags it, and a thin wall may not.
"""
function bearing_seat_assessment(candidate::AssemblyCandidate,
                                 campaign::PrototypeCampaign = PrototypeCampaign())
    fit = interference_fit(
        candidate, candidate.bearing_diameter, candidate.bearing_outer_diameter,
        candidate.shaft_seat_interference, candidate.bearing_width,
    )
    solid = interference_fit(
        replace_candidate(candidate; shaft_bore = 0.0), candidate.bearing_diameter,
        candidate.bearing_outer_diameter, candidate.shaft_seat_interference,
        candidate.bearing_width,
    )
    # Roughly four fifths of the seat expansion reaches the raceway.
    clearance_loss = 0.8 * 2fit.ring_expansion
    residual = candidate.bearing_radial_clearance - clearance_loss
    radial_load = norm(collect(candidate.pulley.radial_force))
    creep_force = campaign.sliding_friction_coefficient * radial_load
    holding_force = candidate.fit_friction_coefficient * fit.pressure *
                    pi * candidate.bearing_diameter * candidate.bearing_width
    return (
        pressure = fit.pressure,
        solid_pressure = solid.pressure,
        pressure_ratio = fit.pressure / max(solid.pressure, eps()),
        clearance_loss = clearance_loss,
        residual_clearance = residual,
        holding_force = holding_force,
        creep_safety = holding_force / max(creep_force, eps()),
        valid = (
            residual >= campaign.minimum_residual_bearing_clearance &&
            holding_force >= campaign.minimum_fit_grip_safety * creep_force
        ),
    )
end

"""
Whether the collar fillet will crack, which is where a stepped shaft fails.

The step from journal to collar is the sharpest feature on the shaft and it sits
where the bending moment is still large, so it competes with the keyway for the
critical section. It was not checked at all before: the fatigue assessment used
the notch of the torque interface, which is the right factor in the wrong place
if the shoulder is worse.

The fillet is bounded above by the bearing chamfer, which is what makes this a
squeeze rather than a free choice: rounding the corner is the fix for fatigue and
the bearing will not allow it past its own radius.
"""
function shoulder_fatigue_assessment(candidate::AssemblyCandidate,
                                     campaign::PrototypeCampaign = PrototypeCampaign())
    ranges = shaft_ranges(candidate)
    support_a = sum(ranges.bearing_a) / 2
    support_b = sum(ranges.bearing_b) / 2
    load_position = sum(ranges.pulley) / 2
    radial_load = norm(collect(candidate.pulley.radial_force))
    station = candidate.stack_layout === :shoulder_pulley_spacer ?
        ranges.shoulder[1] : ranges.shoulder[2]
    moment = abs(radial_load * shaft_unit_moment(
        station, support_a, load_position, support_b,
    ))

    journal = candidate.bearing_diameter
    fillet = min(bearing_chamfer_radius(candidate), 0.1journal)
    concentration = shoulder_stress_concentration(
        candidate.shoulder_diameter / journal, fillet / journal,
    )
    # Notch sensitivity turns the geometric concentration into the fatigue one.
    fatigue_factor = 1 + campaign.notch_sensitivity * (concentration - 1)
    bore = min(candidate.shaft_bore, 0.98journal)
    section_modulus = pi * (journal^4 - bore^4) / (32journal)
    alternating = fatigue_factor * moment / section_modulus

    ultimate = candidate.ultimate_strength
    surface = 4.51 * (1.0e-6ultimate)^(-0.265)
    size_factor = 1.24 * (1.0e3journal)^(-0.107)
    endurance = surface * size_factor * 0.897 * 0.5ultimate
    return (
        station = station,
        moment = moment,
        fillet_radius = fillet,
        stress_concentration = concentration,
        fatigue_factor = fatigue_factor,
        alternating_stress = alternating,
        endurance_limit = endurance,
        safety_factor = endurance / max(alternating, eps()),
        valid = endurance >= campaign.minimum_fatigue_safety_factor * alternating,
    )
end

"""
Everything the bore changes, in one verdict.

Grouped because they share the same cause and are read together: a bore that is
too large shows up here four times over, as a seat that will not grip, a wall
that caves in, a ring that creeps and a fillet that cracks. Reading them apart
would let a design be fixed on one and fail on the next.
"""
function hollow_shaft_assessment(candidate::AssemblyCandidate,
                                 campaign::PrototypeCampaign = PrototypeCampaign())
    pulley_seat = pulley_seat_assessment(candidate, campaign)
    bearing_seat = bearing_seat_assessment(candidate, campaign)
    shoulder = shoulder_fatigue_assessment(candidate, campaign)
    return (
        pulley_seat = pulley_seat,
        bearing_seat = bearing_seat,
        shoulder = shoulder,
        valid = pulley_seat.valid && bearing_seat.valid && shoulder.valid,
    )
end
