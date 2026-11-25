"""
DIN 6885 sheet 1 key section for a seat diameter: width, height, and the depth
each of the two grooves takes.

The generator carries the same table on its own side, in Python, because the two
run in different languages; they are written out in full on both sides rather
than approximated, since a rounded depth changes the section modulus of the shaft
and the crushing area of the key at once.
"""
function din_key_section(seat_diameter::Float64)
    table = (
        (22.0e-3, 6.0e-3, 6.0e-3, 3.5e-3),
        (30.0e-3, 8.0e-3, 7.0e-3, 4.0e-3),
        (38.0e-3, 10.0e-3, 8.0e-3, 5.0e-3),
        (44.0e-3, 12.0e-3, 8.0e-3, 5.0e-3),
        (50.0e-3, 14.0e-3, 9.0e-3, 5.5e-3),
        (58.0e-3, 16.0e-3, 10.0e-3, 6.0e-3),
        (65.0e-3, 18.0e-3, 11.0e-3, 7.0e-3),
    )
    for (limit, width, height, shaft_depth) in table
        seat_diameter <= limit + eps() &&
            return (width, height, shaft_depth, height - shaft_depth + 0.3e-3)
    end
    # Past the table the largest section is held rather than extrapolated: a key
    # invented beyond the standard is a key nobody can buy.
    return (18.0e-3, 11.0e-3, 7.0e-3, 4.3e-3)
end

"""
Lengths a parallel key is actually supplied in, DIN 6885 sheet 1.

A key is bought, not machined to an arbitrary length, so a hub 44 mm long carries
a 40 mm key and not a 44 mm one. The reduction matters because every strength
check divides by that length: using the hub length instead overstates the key by
up to a tenth.
"""
const KEY_LENGTH_SERIES = 1.0e-3 .* [
    6, 8, 10, 12, 14, 16, 18, 20, 22, 25, 28, 32, 36, 40, 45, 50,
    56, 63, 70, 80, 90, 100, 110, 125, 140, 160,
]

"""
Longest standard key that fits the seat, chamfers left free at both ends.

Returns zero when nothing in the series fits, which the caller reads as a seat
too short to be keyed at all rather than as a key of no length.
"""
function standard_key_length(seat_length::Float64; chamfer::Float64 = 1.0e-3)
    usable = seat_length - 2chamfer
    fitting = filter(<=(usable), KEY_LENGTH_SERIES)
    return isempty(fitting) ? 0.0 : maximum(fitting)
end

"""
Whether the key can carry the belt torque, and whether it exists at all.

Three questions in the order they are cheapest to answer. The seat has to hold a
standard key: a hub shorter than the smallest one cannot be keyed. The key has to
be long enough to be worth fitting, which the trade takes as at least the seat
diameter, since a shorter one loads its ends and works loose. Then it has to pass
both strength checks.

Shear cuts the key across its width. Crushing presses its flank into the hub
groove, on the shallower of the two engagements, which is the hub side. Crushing
governs in practice, because the engaged depth is about a third of the width, and
it is the check a design usually fails.

The tangential force is taken at the seat radius and not at the bearing journal:
the key sits on the pulley seat, which is the larger diameter.
"""
function key_assessment(candidate::AssemblyCandidate,
                        campaign::PrototypeCampaign = PrototypeCampaign())
    pulley = candidate.pulley
    torque = abs(belt_torque(pulley))
    seat_diameter = pulley.bore
    length = standard_key_length(pulley.hub_length)
    tangential_force = 2torque / seat_diameter
    minimum_length = campaign.minimum_key_length_ratio * seat_diameter

    fits = length > 0.0
    shear_stress = fits ? tangential_force / (pulley.key_width * length) : Inf
    bearing_pressure = fits ? tangential_force / (pulley.key_depth * length) : Inf
    return (
        standard_length = length,
        minimum_length = minimum_length,
        tangential_force = tangential_force,
        shear_stress = shear_stress,
        bearing_pressure = bearing_pressure,
        shear_safety = campaign.key_shear_allowable / max(shear_stress, eps()),
        bearing_safety = campaign.key_bearing_allowable / max(bearing_pressure, eps()),
        valid = candidate.torque_interface !== :parallel_key || (
            fits && length >= minimum_length &&
            shear_stress <= campaign.key_shear_allowable &&
            bearing_pressure <= campaign.key_bearing_allowable
        ),
    )
end

"""
Diameters the shaft collar has to sit between to bear on a bearing correctly.

The collar must reach over the inner ring far enough to push it, and must stop
short of the outer ring and of the seal, which turn relative to it. Catalogues
tabulate both limits per bearing; they are taken here as a quarter of the radial
section in from each ring, which reproduces a 6205 to within two per cent and is
conservative at both ends for larger sizes, so a collar this rule accepts is one
the catalogue accepts as well.
"""
function bearing_shoulder_limits(candidate::AssemblyCandidate)
    section = candidate.bearing_outer_diameter - candidate.bearing_diameter
    return (
        minimum = candidate.bearing_diameter + 0.25section,
        maximum = candidate.bearing_outer_diameter - 0.25section,
    )
end

"""
Whether the collar bears on the ring it should, and whether its face survives it.

The diameters of all three parts that seat on a ring are checked against the two
catalogue limits, then the collar face against contact pressure under the clamping force, over the annulus it really touches:
from the journal out to the collar, not the whole collar disc.

A collar too small fails on pressure, one too large fouls the outer ring and the
seal, and the two limits close on each other as the bearing grows. That is what
makes this rule bite rather than decorate.
"""
function shoulder_assessment(candidate::AssemblyCandidate,
                             clamping_force::Float64,
                             campaign::PrototypeCampaign = PrototypeCampaign())
    limits = bearing_shoulder_limits(candidate)
    inner_radius = candidate.bearing_diameter / 2
    outer_radius = min(candidate.shoulder_diameter, limits.maximum) / 2
    area = pi * max(outer_radius^2 - inner_radius^2, 0.0)
    pressure = area > 0.0 ? clamping_force / area : Inf
    # The collar is not the only part that pushes on an inner ring: the spacer
    # does it from the other side and the washer from under the nut, and all
    # three foul the outer ring or the seal past the same diameter.
    spacer_clears = candidate.spacer_outer_diameter <= limits.maximum
    washer_clears = lock_nut(candidate.bearing_diameter).washer_outer <= limits.maximum
    return (
        minimum_diameter = limits.minimum,
        maximum_diameter = limits.maximum,
        contact_area = area,
        contact_pressure = pressure,
        pressure_safety = campaign.shoulder_bearing_allowable / max(pressure, eps()),
        clears_outer_ring = candidate.shoulder_diameter <= limits.maximum,
        reaches_inner_ring = candidate.shoulder_diameter >= limits.minimum,
        spacer_clears_outer_ring = spacer_clears,
        washer_clears_outer_ring = washer_clears,
        valid = (
            candidate.shoulder_diameter >= limits.minimum &&
            candidate.shoulder_diameter <= limits.maximum &&
            spacer_clears && washer_clears &&
            pressure <= campaign.shoulder_bearing_allowable
        ),
    )
end

"""
Clamping force the nut has to deliver, and whether the thread can deliver it.

The stack is held by friction before it is held by anything else: the pulley, the
spacer and the inner ring are squeezed against the collar, and that friction is
what stops the hub turning on the shaft. Sizing on the key alone produces
assemblies that fret and then fail, because the key only takes load once the
joint has already slipped.

The required force follows from the torque and the mean radius of the annulus in
contact. What the thread can give is bounded twice: by its stress area at a
fraction of yield, and by the shear of the engaged length, which is what actually
strips.

The engagement is judged on the load and not on a ratio. The usual rule of four
fifths of a diameter exists to develop the full strength of a bolt, which a shaft
nut is never asked to do: it carries the clamp and nothing more, and holding it
to the bolt rule rejects every shaft nut ever fitted with a tab washer.

Required and available forces are returned separately, because a candidate can
fail by asking too much or by offering too little thread, and the two carry
different fixes.
"""
function nut_clamp_assessment(candidate::AssemblyCandidate,
                              campaign::PrototypeCampaign = PrototypeCampaign())
    pulley = candidate.pulley
    torque = abs(belt_torque(pulley))
    ranges = shaft_ranges(candidate)
    inner_radius = pulley.bore / 2
    outer_radius = min(pulley.hub_outer_diameter, candidate.shoulder_diameter) / 2
    mean_radius = (inner_radius + outer_radius) / 2
    required = torque * campaign.minimum_slip_safety_factor /
               (campaign.hub_friction_coefficient * mean_radius)

    major_diameter = candidate.bearing_diameter - 1.0e-3
    stress_area = 0.7854 * (major_diameter - 0.9382candidate.thread_pitch)^2
    available = campaign.thread_preload_utilisation * candidate.yield_strength * stress_area

    thread_length = ranges.thread[2] - ranges.thread[1]
    engaged = min(lock_nut(candidate.bearing_diameter).width,
                  max(thread_length - candidate.thread_runout_allowance, 0.0))
    # Thread stripping: the cylinder at the major diameter over the engaged
    # length, with the usual six tenths for the fraction of it the thread form
    # actually presents to shear.
    shear_area = pi * major_diameter * engaged * 0.6
    shear_allowable = 0.577candidate.yield_strength / campaign.minimum_slip_safety_factor
    stripping_capacity = shear_area * shear_allowable
    return (
        required_force = required,
        available_force = available,
        stripping_capacity = stripping_capacity,
        clamp_safety = available / max(required, eps()),
        stripping_safety = stripping_capacity / max(required, eps()),
        friction_radius = mean_radius,
        thread_length = thread_length,
        engaged_length = engaged,
        engagement_ratio = engaged / major_diameter,
        valid = candidate.axial_retention !== :locknut || (
            available >= required &&
            stripping_capacity >= required &&
            thread_length >= lock_nut(candidate.bearing_diameter).width +
                             candidate.thread_runout_allowance
        ),
    )
end

"""
Metric coarse threads a fastener can be chosen from, with their stress areas.

Sizing picks from this list rather than solving for a diameter, because a screw
is bought: a computed 6.3 mm is an M8 in the drawer, and rounding down is what
produces the joints that fail.
"""
const METRIC_THREADS = [
    (diameter = 4.0e-3, pitch = 0.70e-3), (diameter = 5.0e-3, pitch = 0.80e-3),
    (diameter = 6.0e-3, pitch = 1.00e-3), (diameter = 8.0e-3, pitch = 1.25e-3),
    (diameter = 10.0e-3, pitch = 1.50e-3), (diameter = 12.0e-3, pitch = 1.75e-3),
    (diameter = 16.0e-3, pitch = 2.00e-3),
]

thread_stress_area(thread) =
    0.7854 * (thread.diameter - 0.9382thread.pitch)^2

"""
Smallest standard thread whose stress area carries the load, or nothing.

Returning nothing rather than the largest thread is deliberate: a caller has to
decide what an unsatisfiable load means, and silently handing back the biggest
screw in the list would let a design pass on a fastener that does not exist.
"""
function smallest_thread_for(load::Float64, allowable::Float64)
    load <= 0.0 && return first(METRIC_THREADS)
    for thread in METRIC_THREADS
        thread_stress_area(thread) * allowable >= load && return thread
    end
    return nothing
end

"""
The one screw that is not a base bolt: the end plate screw.

It is sized from what it carries and then checked against the room available,
which is the opposite of drawing a screw and asking whether it holds. An end
plate screw carries the axial clamp in tension, sunk in the shaft end.

A candidate is refused when that screw does not fit inside the shaft end. That is
a geometric verdict on the design and not on an arbitrary diameter, which is what
makes it worth screening on.
"""
function fastener_assessment(candidate::AssemblyCandidate,
                             clamping_force::Float64,
                             campaign::PrototypeCampaign = PrototypeCampaign();
                             proof_strength::Float64 = 640.0e6)
    preload_allowable = campaign.thread_preload_utilisation * proof_strength
    if candidate.axial_retention === :end_plate
        thread = smallest_thread_for(
            campaign.minimum_bolt_safety_factor * clamping_force, preload_allowable,
        )
        # The screw is sunk in the shaft end, so it has to leave a wall there too.
        room = 0.5candidate.bearing_diameter
        fits = thread !== nothing && thread.diameter <= room
        return (
            family = :end_plate,
            screw_diameter = thread === nothing ? 0.0 : thread.diameter,
            required_preload = clamping_force,
            available_wall = room,
            torque_capacity = 0.0,
            safety = fits ? thread_stress_area(thread) * preload_allowable /
                            max(clamping_force, eps()) : 0.0,
            valid = fits,
        )
    end
    return (
        family = :none, screw_diameter = 0.0, required_preload = 0.0,
        available_wall = 0.0, torque_capacity = 0.0, safety = Inf, valid = true,
    )
end

"""
Every rule that sizes the torque path and the clamp, in one verdict.

They are evaluated together because they share one unknown: the clamping force.
It is set by the non-slip condition, then it loads the collar face and the end
plate screw, so assessing them apart would let each assume a different force.
"""
function mechanical_assessment(candidate::AssemblyCandidate,
                               campaign::PrototypeCampaign = PrototypeCampaign())
    clamp = nut_clamp_assessment(candidate, campaign)
    # A stack held by a ring or a plate is squeezed by whatever retains it, so
    # the collar sees the same force whichever retention family is fitted.
    clamping_force = max(clamp.required_force, 0.0)
    key = key_assessment(candidate, campaign)
    shoulder = shoulder_assessment(candidate, clamping_force, campaign)
    fastener = fastener_assessment(candidate, clamping_force, campaign)
    return (
        key = key,
        shoulder = shoulder,
        clamp = clamp,
        fastener = fastener,
        clamping_force = clamping_force,
        valid = key.valid && shoulder.valid && clamp.valid && fastener.valid,
    )
end
