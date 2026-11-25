Base.@kwdef struct PulleyInterface
    bore::Float64 = 35.0e-3
    hub_length::Float64 = 44.0e-3
    outer_diameter::Float64 = 110.0e-3
    hub_outer_diameter::Float64 = 55.0e-3
    rim_radial_thickness::Float64 = 10.0e-3
    web_thickness::Float64 = 7.0e-3
    groove_count::Int = 3
    groove_width::Float64 = 9.0e-3
    groove_depth::Float64 = 4.0e-3
    density::Float64 = 7200.0
    key_width::Float64 = 10.0e-3
    key_depth::Float64 = 3.3e-3
    radial_force::NTuple{3, Float64} = (0.0, 0.0, -1200.0)
    belt_tension_ratio::Float64 = 5.0
    rotational_speed_rpm::Float64 = 1200.0
end

Base.@kwdef struct AssemblyCandidate
    id::String = "ASM_000001"
    bearing_reference::String = "bearing_30x62x16"
    support_family::String = "split_plummer_simplified"
    base_family::Symbol = :single_plate
    shaft_architecture::Symbol = :between_bearings
    bearing_arrangement::Symbol = :fixed_floating
    locating_bearing::Symbol = :B
    stack_layout::Symbol = :shoulder_pulley_spacer
    torque_interface::Symbol = :parallel_key
    axial_retention::Symbol = :locknut
    retention_side::Symbol = :right
    bearing_diameter::Float64 = 30.0e-3
    bearing_outer_diameter::Float64 = 62.0e-3
    bearing_width::Float64 = 16.0e-3
    shaft_length::Float64 = 160.0e-3
    shaft_bore::Float64 = 0.0
    shoulder_diameter::Float64 = 40.0e-3
    shoulder_width::Float64 = 8.0e-3
    spacer_length::Float64 = 12.0e-3
    spacer_outer_diameter::Float64 = 38.0e-3
    axis_height::Float64 = 65.0e-3
    base_width::Float64 = 190.0e-3
    base_thickness::Float64 = 10.0e-3
    base_margin::Float64 = 22.0e-3
    # Wide enough that a socket reaches the bolts past the housing, which is
    # what sets the foot of a pillow block rather than its strength.
    support_foot_width::Float64 = 134.0e-3
    support_foot_length::Float64 = 34.0e-3
    support_foot_thickness::Float64 = 10.0e-3
    support_web_width::Float64 = 40.0e-3
    support_outer_diameter::Float64 = 86.0e-3
    mounting_hole_diameter::Float64 = 10.5e-3
    washer_outer_diameter::Float64 = 46.0e-3
    washer_width::Float64 = 3.0e-3
    locking_washer_width::Float64 = 1.5e-3
    nut_across_flats::Float64 = 46.0e-3
    nut_width::Float64 = 18.0e-3
    thread_pitch::Float64 = 1.5e-3
    # C45 normalise, EN 10083-2, dans la bande 16 < d <= 40 qui couvre les
    # sections de cet arbre. Les valeurs precedentes, 355 et 550, sont celles
    # d un S355 : un acier de construction, pas un acier d arbre. Nommer une
    # nuance sur le cartouche sans que le calcul l ait utilisee revient a
    # certifier ce qu on n a pas verifie.
    ultimate_strength::Float64 = 580.0e6
    thermal_expansion::Float64 = 12.0e-6
    bearing_radial_clearance::Float64 = 13.0e-6
    # Interference actually cut into the geometry by the CAD generator, as
    # diametral overlaps. Read here so the fit calculation and the solid agree.
    shaft_seat_interference::Float64 = 12.0e-6
    hub_seat_interference::Float64 = 15.0e-6
    fit_friction_coefficient::Float64 = 0.12
    floating_ring_clearance::Float64 = 1.0e-3
    left_end_fraction::Float64 = 0.5
    shaft_length_tolerance::Float64 = 0.20e-3
    bearing_width_tolerance::Float64 = 0.12e-3
    machined_length_tolerance::Float64 = 0.10e-3
    pulley_hub_tolerance::Float64 = 0.20e-3
    minimum_assembly_clearance::Float64 = 6.0e-3
    thread_runout_allowance::Float64 = 2.0e-3
    mesh_size::Float64 = 6.0e-3
    young_modulus::Float64 = 210.0e9
    poisson_ratio::Float64 = 0.30
    density::Float64 = 7850.0
    yield_strength::Float64 = 305.0e6
    estimated_component_cost::Float64 = 44.0
    pulley::PulleyInterface = PulleyInterface()
end

Base.@kwdef struct ShapeGrammarDerivation
    start_symbol::Symbol = :shaft_pulley_assembly
    rules::Vector{Symbol} = Symbol[]
end

Base.@kwdef struct AssemblyGrammar
    bearing_options::Vector{NamedTuple} = [
        (reference = "bearing_25x52x15", bore = 25.0e-3,
         outer = 52.0e-3, width = 15.0e-3, estimated_cost = 18.0,
         dynamic_capacity = 14.0e3),
        (reference = "bearing_30x62x16", bore = 30.0e-3,
         outer = 62.0e-3, width = 16.0e-3, estimated_cost = 22.0,
         dynamic_capacity = 19.5e3),
        (reference = "bearing_35x72x17", bore = 35.0e-3,
         outer = 72.0e-3, width = 17.0e-3, estimated_cost = 29.0,
         dynamic_capacity = 25.5e3),
    ]
    base_thicknesses::Vector{Float64} = [8.0e-3, 10.0e-3, 12.0e-3]
    support_families::Vector{String} = [
        "split_plummer_simplified",
        "two_bolt_flange",
        "machined_pedestal",
    ]
    base_families::Vector{Symbol} = [:single_plate, :twin_feet, :folded_sheet]
    locating_bearings::Vector{Symbol} = [:A, :B]
    shaft_architectures::Vector{Symbol} = [:between_bearings, :overhung]
    stack_layouts::Vector{Symbol} = [
        :shoulder_pulley_spacer,
        :spacer_pulley_shoulder,
    ]
    torque_interfaces::Vector{Symbol} = [:parallel_key, :spline]
    axial_retentions::Vector{Symbol} = [:locknut, :circlip, :end_plate]
    spacer_lengths::Vector{Float64} = [8.0e-3, 12.0e-3, 16.0e-3]
    pulley_options::Vector{NamedTuple} = [
        (family = :compact_two_groove, bore_offset = 5.0e-3,
         hub_length = 38.0e-3, outer_diameter = 100.0e-3,
         hub_outer_offset = 22.0e-3, rim_radial_thickness = 9.0e-3,
         web_thickness = 6.0e-3, groove_count = 2,
         groove_width = 9.0e-3, groove_depth = 4.0e-3),
        (family = :standard_three_groove, bore_offset = 10.0e-3,
         hub_length = 44.0e-3, outer_diameter = 110.0e-3,
         hub_outer_offset = 20.0e-3, rim_radial_thickness = 10.0e-3,
         web_thickness = 7.0e-3, groove_count = 3,
         groove_width = 9.0e-3, groove_depth = 4.0e-3),
        (family = :heavy_two_groove, bore_offset = 5.0e-3,
         hub_length = 50.0e-3, outer_diameter = 130.0e-3,
         hub_outer_offset = 22.0e-3, rim_radial_thickness = 13.0e-3,
         web_thickness = 9.0e-3, groove_count = 2,
         groove_width = 11.0e-3, groove_depth = 5.0e-3),
    ]
    left_end_fractions::Vector{Float64} = [0.40, 0.50, 0.60]
    # Fraction of the bearing seat diameter drilled out of the shaft. Zero keeps
    # the solid bar; the others move material away from the neutral axis, which
    # is a change of arrangement rather than one more thickness.
    shaft_bore_ratios::Vector{Float64} = [0.0, 0.35, 0.55]
end

"""
What one prototyping campaign allows and demands: the budgets it can spend, the
margins every candidate must clear, the operating range it has to cover, and the
allowables of the torque path.

It sits beside the candidate rather than inside it because the same design can be
acceptable to one campaign and not to another, and because changing a limit must
not change a geometry.
"""
Base.@kwdef struct PrototypeCampaign
    prototype_count::Int = 6
    max_market_cost_per_prototype::Float64 = 900.0
    max_paid_cost_per_prototype::Float64 = 900.0
    monthly_paid_budget::Float64 = 5400.0
    minimum_safety_factor::Float64 = 2.0
    maximum_static_deflection::Float64 = 0.20e-3
    minimum_bearing_life_hours::Float64 = 10_000.0
    minimum_radial_stiffness::Float64 = 5.0e6
    minimum_critical_speed_ratio::Float64 = 1.50
    maximum_rotating_mass::Float64 = 12.0
    minimum_bolt_safety_factor::Float64 = 2.0
    minimum_thread_engagement_ratio::Float64 = 0.80
    maximum_bearing_misalignment_deg::Float64 = 0.06
    shaft_temperature_rise::Float64 = 40.0
    housing_temperature_rise::Float64 = 25.0
    sliding_friction_coefficient::Float64 = 0.20
    minimum_residual_bearing_clearance::Float64 = 2.0e-6
    minimum_fatigue_safety_factor::Float64 = 2.0
    # Torque path. The allowables are the handbook figures for steel under a
    # static, shock free load; crushing is the one that governs a key.
    key_shear_allowable::Float64 = 90.0e6
    key_bearing_allowable::Float64 = 110.0e6
    minimum_key_length_ratio::Float64 = 1.0
    shoulder_bearing_allowable::Float64 = 150.0e6
    hub_friction_coefficient::Float64 = 0.15
    minimum_slip_safety_factor::Float64 = 1.5
    minimum_nut_engagement_ratio::Float64 = 0.80
    minimum_fit_grip_safety::Float64 = 1.2
    minimum_buckling_safety::Float64 = 3.0
    notch_sensitivity::Float64 = 0.85
    # ISO 1940 G6.3, the grade a machined pulley is normally balanced to.
    balance_grade::Float64 = 6.3e-3
    minimum_balancing_rim::Float64 = 4.0e-3  # indicatif, non bloquant
    thread_preload_utilisation::Float64 = 0.65
    # Variable speed drive: the machine is specified over a range, not at one
    # point, so a mode may not sit inside that range whatever the running speed.
    maximum_operating_speed_rpm::Float64 = 3000.0
    critical_speed_separation::Float64 = 1.15
    donated_categories::Set{Symbol} = Set((:bearings, :housings, :pulley))
end

"""
The candidate written as the ordered list of grammar rules that produced it: one
symbol per arrangement choice, then one for the diameters. Two candidates share a
symbol exactly when they share that rule, which is what makes the trace usable to
group results by rule rather than by number.
"""
function shape_derivation(candidate::AssemblyCandidate)
    return ShapeGrammarDerivation(rules = [
        Symbol("support_", candidate.support_family),
        Symbol("base_", candidate.base_family),
        Symbol("locate_", lowercase(string(candidate.locating_bearing))),
        Symbol("stack_", candidate.stack_layout),
        Symbol("torque_", candidate.torque_interface),
        Symbol("retain_", candidate.axial_retention),
        Symbol("pulley_", candidate.pulley.groove_count, "_groove"),
        Symbol(
            "shaft_",
            round(Int, 1.0e3candidate.bearing_diameter), "_",
            round(Int, 1.0e3candidate.pulley.bore), "_",
            round(Int, 1.0e3candidate.shoulder_diameter),
        ),
    ])
end

derivation_trace(candidate::AssemblyCandidate) =
    join(string.(shape_derivation(candidate).rules), " > ")

"""Every field as a named tuple, so a candidate can be rebuilt field by field."""
function candidate_values(candidate::AssemblyCandidate)
    names = fieldnames(AssemblyCandidate)
    values = ntuple(i -> getfield(candidate, names[i]), length(names))
    return NamedTuple{names}(values)
end

"""
A copy with some fields changed. Nothing is validated here, deliberately: the
grammar builds candidates in several passes and intermediate states are allowed
to be inconsistent, so validation belongs at the end of the chain.
"""
function replace_candidate(candidate::AssemblyCandidate; kwargs...)
    values = merge(candidate_values(candidate), (; kwargs...))
    return AssemblyCandidate(; values...)
end

"""
Axial layout of the shaft.

`between_bearings` keeps the pulley inside the bearing pair, the classical simply
supported shaft. `overhung` moves both bearings together and hangs the pulley off
the retention end: the belt pull then acts as a cantilever, the near bearing takes
more than the load and the far one is pulled the other way. That is a change of
load path, not a change of dimension.
"""
function shaft_ranges(candidate::AssemblyCandidate)
    x0 = 0.0
    functional_length = (
        2candidate.bearing_width +
        candidate.shoulder_width +
        candidate.pulley.hub_length +
        candidate.spacer_length
    )
    available_end_length = candidate.shaft_length - functional_length
    left_end_length = candidate.left_end_fraction * available_end_length

    if candidate.shaft_architecture === :overhung
        # Both bearings sit side by side and the pulley hangs off one end. The
        # stack layout picks that end, so the two layouts are two mirrored
        # arrangements rather than the same shaft written twice.
        if candidate.stack_layout === :shoulder_pulley_spacer
            # bearing A, spacer, bearing B, collar, pulley, retention end.
            bearing_a = (left_end_length, left_end_length + candidate.bearing_width)
            cursor = bearing_a[2]
            spacer = (cursor, cursor + candidate.spacer_length)
            cursor = spacer[2]
            bearing_b = (cursor, cursor + candidate.bearing_width)
            cursor = bearing_b[2]
            shoulder = (cursor, cursor + candidate.shoulder_width)
            cursor = shoulder[2]
            pulley = (cursor, cursor + candidate.pulley.hub_length)
            return (
                shaft = (x0, candidate.shaft_length),
                left_end = (x0, bearing_a[1]),
                bearing_a = bearing_a,
                shoulder = shoulder,
                pulley = pulley,
                spacer = spacer,
                bearing_b = bearing_b,
                right_end = (pulley[2], candidate.shaft_length),
                thread = (pulley[2], candidate.shaft_length),
            )
        end
        # retention end, pulley, collar, bearing A, spacer, bearing B.
        pulley = (left_end_length, left_end_length + candidate.pulley.hub_length)
        cursor = pulley[2]
        shoulder = (cursor, cursor + candidate.shoulder_width)
        cursor = shoulder[2]
        bearing_a = (cursor, cursor + candidate.bearing_width)
        cursor = bearing_a[2]
        spacer = (cursor, cursor + candidate.spacer_length)
        cursor = spacer[2]
        bearing_b = (cursor, cursor + candidate.bearing_width)
        return (
            shaft = (x0, candidate.shaft_length),
            left_end = (x0, pulley[1]),
            bearing_a = bearing_a,
            shoulder = shoulder,
            pulley = pulley,
            spacer = spacer,
            bearing_b = bearing_b,
            right_end = (bearing_b[2], candidate.shaft_length),
            thread = (x0, pulley[1]),
        )
    end

    bearing_a_start = left_end_length
    bearing_a_end = bearing_a_start + candidate.bearing_width
    cursor = bearing_a_end

    if candidate.stack_layout === :shoulder_pulley_spacer
        shoulder = (cursor, cursor + candidate.shoulder_width)
        cursor = shoulder[2]
        pulley = (cursor, cursor + candidate.pulley.hub_length)
        cursor = pulley[2]
        spacer = (cursor, cursor + candidate.spacer_length)
        cursor = spacer[2]
    elseif candidate.stack_layout === :spacer_pulley_shoulder
        spacer = (cursor, cursor + candidate.spacer_length)
        cursor = spacer[2]
        pulley = (cursor, cursor + candidate.pulley.hub_length)
        cursor = pulley[2]
        shoulder = (cursor, cursor + candidate.shoulder_width)
        cursor = shoulder[2]
    else
        error("Unsupported shaft stack layout: $(candidate.stack_layout).")
    end

    bearing_b = (cursor, cursor + candidate.bearing_width)
    bearing_b_end = bearing_b[2]
    shaft_end = candidate.shaft_length
    thread = candidate.retention_side === :right ?
        (bearing_b_end, shaft_end) : (x0, bearing_a_start)

    return (
        shaft = (x0, shaft_end),
        left_end = (x0, bearing_a_start),
        bearing_a = (bearing_a_start, bearing_a_end),
        shoulder = shoulder,
        pulley = pulley,
        spacer = spacer,
        bearing_b = bearing_b,
        right_end = (bearing_b_end, shaft_end),
        thread = thread,
    )
end

"""
Bearing lock nuts of the KM series, ISO 2982: thread, pitch, across the flats,
width, and the tab washer that goes under each.

Carried here rather than left to the CAD because the axial chain has to reserve
the room the real nut takes. The end of the shaft used to be turned to the bore
of the bearing less one millimetre, which is sound geometry and a thread no
catalogue lists: the nut for it is a special, at a hundred euros against five.
"""
const LOCK_NUTS = (
    (designation = "KM4", thread = 20.0e-3, pitch = 1.0e-3,
     across_flats = 32.0e-3, width = 6.0e-3,
     washer = "MB4", washer_outer = 30.0e-3, washer_width = 1.0e-3,
     tab_width = 4.0e-3, tab_depth = 0.75e-3),
    (designation = "KM5", thread = 25.0e-3, pitch = 1.5e-3,
     across_flats = 38.0e-3, width = 7.0e-3,
     washer = "MB5", washer_outer = 36.0e-3, washer_width = 1.25e-3,
     tab_width = 4.0e-3, tab_depth = 1.0e-3),
    (designation = "KM6", thread = 30.0e-3, pitch = 1.5e-3,
     across_flats = 45.0e-3, width = 7.0e-3,
     washer = "MB6", washer_outer = 42.0e-3, washer_width = 1.25e-3,
     tab_width = 5.0e-3, tab_depth = 1.0e-3),
)

"""
Largest catalogue nut whose thread the far bearing can still be passed over.

The bearing is threaded on from the end the nut is at, so it travels the whole
length of the thread to reach its seat: a crest at the bore of the bearing stops
it, and a crest above it wrecks the thread. The nut therefore follows what fits
through the bearing and not the diameter of the seat, which is why a thirty
millimetre seat takes a KM5 and not the KM6 that carries the same number.
"""
function lock_nut(bearing_diameter::Float64)
    ceiling = bearing_diameter - 1.0e-3
    fits = [item for item in LOCK_NUTS if item.thread <= ceiling]
    isempty(fits) &&
        error("No catalogue lock nut passes a bore of $(1.0e3bearing_diameter) mm.")
    return fits[argmax([item.thread for item in fits])]
end

"""
Shaft length each end must keep free: the retention hardware on its own side, and
the room a hand needs on the other to slide the stack on.

The retention figure is what the chosen family occupies, thread run-out included
for a nut. An unknown family returns an infinite requirement, so it fails the
dimension chain instead of silently passing with no allowance at all.
"""
function required_end_lengths(candidate::AssemblyCandidate)
    retention_length = if candidate.axial_retention === :locknut
        # A shaft nut is not left to friction: it is held by a tab washer, whose
        # tab is bent up against a flat of the nut and which therefore takes its
        # own thickness of shaft beyond the nut.
        nut = lock_nut(candidate.bearing_diameter)
        nut.washer_width + nut.width +
        candidate.thread_runout_allowance + candidate.locking_washer_width
    elseif candidate.axial_retention === :circlip
        6.0e-3
    elseif candidate.axial_retention === :end_plate
        10.0e-3
    else
        Inf
    end
    assembly_length = candidate.minimum_assembly_clearance
    return candidate.retention_side === :left ?
        (left = retention_length, right = assembly_length) :
        (left = assembly_length, right = retention_length)
end

"""
The retention chain has to compress the pulley stack against the shaft collar.
The collar sits next to bearing A in the `shoulder_pulley_spacer` order and next
to bearing B in the `spacer_pulley_shoulder` one, so the nut must be fitted at
the opposite shaft end. Otherwise the nut closes on the collar directly and the
pulley, the spacer and one inner ring stay free on the shaft.
"""
function clamping_chain_valid(candidate::AssemblyCandidate)
    collar_side = candidate.stack_layout === :shoulder_pulley_spacer ? :left : :right
    return candidate.retention_side !== collar_side
end

"""
Refuse a candidate that is not a shaft at all, before anything is drawn or meshed.

Positive dimensions, a filename-safe identifier, rings that fit around their bore,
a wall left under the bore of a hollow shaft, and the topology rules that make the
clamping chain closable: retention on the locating side, and for an overhung
pulley the locating bearing on the side that carries it.

Returns the candidate so it can be used inline. Raises with the offending
quantity, which is what turns a grammar mistake into a readable message rather
than a Gmsh crash ten steps later.
"""
function validate_candidate(candidate::AssemblyCandidate)
    dimensions = (
        candidate.bearing_diameter,
        candidate.bearing_outer_diameter,
        candidate.bearing_width,
        candidate.shaft_length,
        candidate.shoulder_diameter,
        candidate.shoulder_width,
        candidate.spacer_length,
        candidate.axis_height,
        candidate.base_width,
        candidate.base_thickness,
        candidate.mesh_size,
        candidate.pulley.bore,
        candidate.pulley.hub_length,
        candidate.pulley.outer_diameter,
        candidate.pulley.hub_outer_diameter,
        candidate.pulley.rim_radial_thickness,
        candidate.pulley.web_thickness,
        candidate.pulley.groove_width,
        candidate.pulley.groove_depth,
        candidate.pulley.density,
        candidate.pulley.rotational_speed_rpm,
    )
    all(>(0.0), dimensions) || error("All candidate dimensions must be positive.")
    occursin(r"^[A-Za-z0-9_-]+$", candidate.id) ||
        error("Candidate id must contain only letters, digits, underscores, or hyphens.")
    candidate.bearing_outer_diameter > candidate.bearing_diameter ||
        error("Bearing outer diameter must exceed its bore.")
    candidate.shoulder_diameter > max(candidate.bearing_diameter, candidate.pulley.bore) ||
        error("The shaft shoulder must retain both the bearing and pulley interfaces.")
    candidate.pulley.bore >= candidate.bearing_diameter ||
        error("The pulley bore must not be smaller than the bearing seats for this assembly order.")
    candidate.pulley.hub_outer_diameter > candidate.pulley.bore ||
        error("The pulley hub outer diameter must exceed its bore.")
    candidate.pulley.outer_diameter > candidate.pulley.hub_outer_diameter ||
        error("The pulley rim must be larger than its hub.")
    1 <= candidate.pulley.groove_count <= 5 ||
        error("The pulley must contain between one and five grooves.")
    required_groove_width = candidate.pulley.groove_count * candidate.pulley.groove_width
    required_groove_width <= 0.82candidate.pulley.hub_length ||
        error("The pulley face is too short for the requested grooves.")
    2candidate.pulley.rim_radial_thickness <
        candidate.pulley.outer_diameter - candidate.pulley.hub_outer_diameter ||
        error("The pulley rim leaves no room for its web.")
    candidate.pulley.groove_depth < candidate.pulley.rim_radial_thickness ||
        error("The pulley groove is deeper than the rim.")
    candidate.spacer_outer_diameter > candidate.pulley.bore ||
        error("The spacer must overlap the pulley bore, otherwise it clamps the shaft step.")
    candidate.thread_pitch > 0.0 ||
        error("The retention thread pitch must be positive.")
    candidate.thermal_expansion > 0.0 ||
        error("The thermal expansion coefficient must be positive.")
    candidate.bearing_radial_clearance > 0.0 ||
        error("The bearing radial internal clearance must be positive.")
    candidate.floating_ring_clearance > 0.0 ||
        error("The floating outer ring needs an axial clearance to slide in.")
    ranges = shaft_ranges(candidate)
    isapprox(candidate.shaft_length, 160.0e-3; atol = 1.0e-9, rtol = 0.0) ||
        error("This project requires a 160 mm shaft.")
    candidate.bearing_arrangement === :fixed_floating ||
        error("The shaft requires one locating bearing and one floating bearing.")
    candidate.locating_bearing in (:A, :B) ||
        error("The locating bearing must be :A or :B.")
    candidate.retention_side in (:left, :right) ||
        error("The retention side must be :left or :right.")
    expected_retention_side = candidate.locating_bearing === :A ? :left : :right
    candidate.retention_side === expected_retention_side ||
        error("Axial retention must be placed on the locating-bearing side.")
    candidate.shaft_bore >= 0.0 ||
        error("The shaft bore cannot be negative.")
    if candidate.shaft_bore > 0.0
        # The thinnest wall is under the threaded end, where the bar is already
        # turned down by roughly two pitches before the bore is drilled.
        wall = (candidate.bearing_diameter - 2candidate.thread_pitch -
                candidate.shaft_bore) / 2
        wall >= 3.0e-3 || error(
            "The hollow shaft leaves a wall of $(1.0e3wall) mm at the threaded end.",
        )
    end
    candidate.shaft_architecture in (:between_bearings, :overhung) ||
        error("Unsupported shaft architecture.")
    if candidate.shaft_architecture === :overhung
        # The nut sits beyond the overhung pulley and clamps it on the collar,
        # so the retention and the locating bearing are both on that side. Which
        # side that is follows the stack layout, which places the overhang.
        overhang_bearing = candidate.stack_layout === :shoulder_pulley_spacer ? :B : :A
        candidate.locating_bearing === overhang_bearing ||
            error("The bearing nearest the overhung pulley has to be the locating one.")
    else
        clamping_chain_valid(candidate) ||
            error("The retention must clamp the pulley stack against the shaft collar.")
    end
    candidate.stack_layout in (:shoulder_pulley_spacer, :spacer_pulley_shoulder) ||
        error("Unsupported shaft stack layout.")
    candidate.torque_interface in (:parallel_key, :spline) ||
        error("Unsupported torque-transmission interface.")
    candidate.axial_retention in (:locknut, :circlip, :end_plate) ||
        error("Unsupported axial-retention family.")
    0.25 <= candidate.left_end_fraction <= 0.75 ||
        error("The left-end fraction must lie in [0.25, 0.75].")
    required_ends = required_end_lengths(candidate)
    ranges.left_end[2] - ranges.left_end[1] >= required_ends.left ||
        error("The left shaft end is too short for assembly and retention.")
    ranges.right_end[2] - ranges.right_end[1] >= required_ends.right ||
        error("The right shaft end is too short for assembly and retention.")
    candidate.poisson_ratio > -1.0 && candidate.poisson_ratio < 0.5 ||
        error("Poisson ratio must lie in (-1, 0.5).")
    norm(collect(candidate.pulley.radial_force)) > 0.0 ||
        error("The pulley load must be non-zero.")
    return candidate
end

"""
Torque carried by the belt. With a tension ratio `r = T1 / T2`, the radial pull
on the shaft is `T1 + T2` and the transmitted torque is `(T1 - T2) * R`, so the
torque follows directly from the radial load that is already imposed.
"""
function belt_torque(pulley::PulleyInterface)
    ratio = pulley.belt_tension_ratio
    ratio > 1.0 || return 0.0
    radial = norm(collect(pulley.radial_force))
    return radial * (ratio - 1.0) / (ratio + 1.0) * pulley.outer_diameter / 2
end

"""Nominal bolt diameter and ISO coarse pitch of the support fixing screws."""
function mounting_bolt_thread(candidate::AssemblyCandidate)
    nominal = candidate.mounting_hole_diameter - 0.5e-3
    pitches = (
        (6.0e-3, 1.00e-3), (8.0e-3, 1.25e-3), (10.0e-3, 1.50e-3),
        (12.0e-3, 1.75e-3), (14.0e-3, 2.00e-3), (16.0e-3, 2.00e-3),
        (20.0e-3, 2.50e-3),
    )
    for (diameter, pitch) in pitches
        nominal <= diameter + 1.0e-6 && return (diameter = diameter, pitch = pitch)
    end
    return (diameter = nominal, pitch = 2.5e-3)
end

"""
Half width one support occupies on the base. A pedestal is as wide as its foot;
a flange unit is as wide as the ears its two bolts sit on, which reach past the
housing and therefore need a wider base than the foot would.
"""
function support_footprint_half_width(candidate::AssemblyCandidate)
    hole_radius = candidate.mounting_hole_diameter / 2
    head_radius = 0.9candidate.mounting_hole_diameter
    candidate.support_family == "two_bolt_flange" || return candidate.support_foot_width / 2
    # The bolt must clear the housing by a socket and not merely by a head, or
    # nothing can be put on it once the unit is bolted down.
    hole_y = candidate.support_outer_diameter / 2 + 1.35head_radius + 2.0e-3
    return hole_y + max(head_radius, hole_radius) + 3.0e-3
end

"""Transverse bolt spacing, mirroring the hole pattern cut by the CAD script."""
function mounting_bolt_spacing(candidate::AssemblyCandidate)
    hole_radius = candidate.mounting_hole_diameter / 2
    if candidate.support_family == "two_bolt_flange"
        # A flange unit has no foot: its two bolts sit past the housing, so the
        # plate spans further between them than it does under a pedestal. The
        # figure is the one the CAD template uses to place the ears.
        head_radius = 0.9candidate.mounting_hole_diameter
        return candidate.support_outer_diameter + 2(1.35head_radius + 2.0e-3)
    end
    return candidate.support_foot_width - 2max(1.7hole_radius, 8.0e-3)
end

"""
Ball complement of a deep groove bearing, estimated from its bore and outer
diameter: the ball diameter is close to 30 % of the radial section and the balls
sit on the pitch circle. For a 6205 (25x52x15) this gives 8.1 mm and 9 balls,
against 7.94 mm and 9 balls in the catalogue.
"""
function bearing_ball_geometry(candidate::AssemblyCandidate)
    section = candidate.bearing_outer_diameter - candidate.bearing_diameter
    ball_diameter = 0.30section
    pitch_diameter = (candidate.bearing_outer_diameter + candidate.bearing_diameter) / 2
    count = max(7, floor(Int, pi * pitch_diameter / (1.6ball_diameter)))
    return (
        ball_diameter = ball_diameter,
        pitch_diameter = pitch_diameter,
        count = count,
    )
end

"""
Rotating excitation orders the assembly can plausibly see, as multiples of the
shaft speed. The shaft orders are always there: residual unbalance is order one,
a belt pull that is not quite in plane and a hub that is not quite square give
order two, and order three is kept as the usual tail of the two.

The four others are the ball passage orders of the bearing that was actually
selected, so the excitation follows the design instead of being assumed: cage,
ball spin, outer race and inner race. Naming them costs no hypothesis on how
strong they are, which is the whole point of judging an assembly on where its
modes sit rather than on how much it answers.
"""
function excitation_orders(candidate::AssemblyCandidate)
    ball = bearing_ball_geometry(candidate)
    ratio = ball.ball_diameter / ball.pitch_diameter
    count = ball.count
    return [
        (name = "unbalance 1x", order = 1.0),
        (name = "misalignment 2x", order = 2.0),
        (name = "shaft 3x", order = 3.0),
        (name = "cage FTF", order = 0.5(1 - ratio)),
        (name = "ball spin 2xBSF", order = ratio > 0 ? (1 - ratio^2) / ratio : 0.0),
        (name = "outer race BPFO", order = 0.5count * (1 - ratio)),
        (name = "inner race BPFI", order = 0.5count * (1 + ratio)),
    ]
end

"""
Radial stiffness of a deep groove ball bearing, from the Palmgren deflection
`d[mm] = 4.36e-4 (F^2 / (Db[mm] Z^2))^(1/3)`. The deflection grows as `F^(2/3)`,
so the tangent stiffness used for the vibration model is `1.5 F / d`.
"""
function bearing_radial_stiffness(candidate::AssemblyCandidate, load::Float64)
    balls = bearing_ball_geometry(candidate)
    ball_mm = 1.0e3balls.ball_diameter
    # A ball bearing is as stiff as it is squeezed, whichever side the load comes
    # from: an overhung pulley reverses the reaction on the far bearing without
    # softening it, so the magnitude is what enters the Palmgren deflection. The
    # floor keeps a nearly unloaded seat from being reported as infinitely stiff,
    # which it is not, and keeps the assembled matrix finite.
    magnitude = max(abs(load), 1.0)
    deflection_mm = 4.36e-4 * cbrt(magnitude^2 / (ball_mm * balls.count^2))
    return 1.5magnitude / (1.0e-3deflection_mm)
end

"""
Stiffness of everything between the outer ring and the ground: the housing web,
in compression under a vertical pull and in bending under a horizontal one, then
the base plate seen as a beam of the foot width spanning the two fixing screws.
"""
function support_structure_stiffness(candidate::AssemblyCandidate)
    modulus = candidate.young_modulus
    height = candidate.axis_height
    # Three millimetres either side of the ring: the load spreads into the
    # housing wall before it reaches the foot, and this is that spread and not a
    # washer, whatever the name of the field it used to be taken from.
    seat_length = candidate.bearing_width + 6.0e-3
    web = candidate.support_web_width
    housing_axial = modulus * web * seat_length / height
    housing_inertia = seat_length * web^3 / 12
    housing_bending = 3modulus * housing_inertia / height^3
    span = mounting_bolt_spacing(candidate)
    # A patch load on a plate spreads sideways, so the strip that resists it is
    # wider than the housing that applies it. Taking the housing width alone is
    # a lower bound, and a misleading one once the bolts are far apart: the span
    # enters as a cube while the width the load reaches enters linearly. Half the
    # span is the conservative end of the usual spread.
    effective_width = seat_length + span / 2
    plate_inertia = effective_width * candidate.base_thickness^3 / 12
    plate = 48modulus * plate_inertia / span^3
    return (
        housing_vertical = housing_axial,
        housing_horizontal = housing_bending,
        plate = plate,
    )
end

"""
Stiffness seen by the shaft at one bearing seat: the bearing in series with the
housing and the base plate. The bearing term is linearised on the static
reaction, since its deflection is not proportional to the load.
"""
function support_stiffness(candidate::AssemblyCandidate, reaction::Float64)
    bearing = bearing_radial_stiffness(candidate, reaction)
    structure = support_structure_stiffness(candidate)
    series(values...) = inv(sum(inv, values))
    return (
        bearing = bearing,
        vertical = series(bearing, structure.housing_vertical, structure.plate),
        horizontal = series(bearing, structure.housing_horizontal, structure.plate),
        housing_vertical = structure.housing_vertical,
        housing_horizontal = structure.housing_horizontal,
        plate = structure.plate,
    )
end

"""The default candidate, validated. Every grammar rule starts from this one."""
nominal_candidate() = validate_candidate(AssemblyCandidate())

