import itertools
import json
import math
import os
import sys
import tomllib
from pathlib import Path

import FreeCAD as App
import Import
import Part
import TechDraw


M_TO_MM = 1000.0

# Isometric projection direction: equal angles with the three model axes, that is
# 45 deg of yaw and 35.26 deg of elevation. The shaft axis is x and the machine
# vertical axis is z. TechDraw takes the direction pointing from the part towards
# the viewer, so a positive z component is what puts the eye above the machine;
# a negative one shows the underside and hides the keyway behind the base plate.
PREVIEW_DIRECTION = (1.0, -1.0, 1.0)


def config_argument():
    environment_path = os.environ.get("HOMOLIB_ASSEMBLY_CONFIG")
    if environment_path:
        return Path(environment_path).resolve()
    for argument in reversed(sys.argv[1:]):
        if argument.lower().endswith(".toml"):
            return Path(argument).resolve()
    raise RuntimeError("A candidate TOML path is required.")


def load_config(path):
    with path.open("rb") as stream:
        return tomllib.load(stream)


def mm(value):
    return M_TO_MM * float(value)


def vector(x, y, z):
    return App.Vector(float(x), float(y), float(z))


def cylinder_x(radius, length, x0, axis_height):
    return Part.makeCylinder(
        radius,
        length,
        vector(x0, 0.0, axis_height),
        vector(1.0, 0.0, 0.0),
    )


def add_feature(document, name, label, shape, color):
    if shape.isNull() or not shape.isValid():
        raise RuntimeError(f"Invalid FreeCAD shape for {name}.")
    feature = document.addObject("Part::Feature", name)
    feature.Label = label
    feature.Shape = shape.removeSplitter()
    return feature


def key_section(seat_diameter):
    """DIN 6885 form A parallel key: width, height, shaft depth, hub depth."""
    table = (
        (22.0, 6.0, 6.0, 3.5),
        (30.0, 8.0, 7.0, 4.0),
        (38.0, 10.0, 8.0, 5.0),
        (44.0, 12.0, 8.0, 5.0),
        (50.0, 14.0, 9.0, 5.5),
        (58.0, 16.0, 10.0, 6.0),
        (65.0, 18.0, 11.0, 7.0),
    )
    for limit, width, height, shaft_depth in table:
        if seat_diameter <= limit:
            # The hub groove carries the rest of the key plus a radial clearance.
            return width, height, shaft_depth, height - shaft_depth + 0.3
    raise RuntimeError(f"No DIN 6885 key is tabulated for a {seat_diameter} mm seat.")


SPLINE_TOOTH_COUNT = 6
# Side fit: the flanks drive and carry the clearance, which is what lets a spline
# be assembled at all. The minor cylinders keep their own small clearance.
SPLINE_SIDE_CLEARANCE = 0.04
SPLINE_MINOR_CLEARANCE = 0.05


def spline_geometry(pulley):
    """Straight-sided spline on the pulley seat: radii and tooth thickness."""
    major_radius = mm(pulley["bore"]) / 2.0
    tooth_height = max(0.05 * major_radius, 1.2)
    minor_radius = major_radius - tooth_height
    tooth_width = math.pi * (major_radius + minor_radius) / (2.0 * SPLINE_TOOTH_COUNT)
    return major_radius, minor_radius, tooth_width


def spline_teeth(x0, length, pulley, axis_height, side_clearance):
    """The teeth alone, trimmed on the major cylinder."""
    major_radius, _, tooth_width = spline_geometry(pulley)
    width = tooth_width + 2.0 * side_clearance
    teeth = None
    for index in range(SPLINE_TOOTH_COUNT):
        tooth = Part.makeBox(
            length,
            width,
            major_radius + side_clearance,
            vector(x0, -width / 2.0, axis_height),
        )
        tooth.rotate(
            vector(x0, 0.0, axis_height),
            vector(1.0, 0.0, 0.0),
            360.0 * index / SPLINE_TOOTH_COUNT,
        )
        teeth = tooth if teeth is None else teeth.fuse(tooth)
    return teeth.common(
        cylinder_x(major_radius + side_clearance, length, x0, axis_height)
    )


def spline_shaft_seat(x0, length, pulley, axis_height):
    _, minor_radius, _ = spline_geometry(pulley)
    return cylinder_x(minor_radius, length, x0, axis_height).fuse(
        spline_teeth(x0, length, pulley, axis_height, 0.0)
    ).removeSplitter()


def spline_hub_cut(x0, length, pulley, axis_height):
    _, minor_radius, _ = spline_geometry(pulley)
    return cylinder_x(
        minor_radius + SPLINE_MINOR_CLEARANCE, length, x0, axis_height,
    ).fuse(
        spline_teeth(x0, length, pulley, axis_height, SPLINE_SIDE_CLEARANCE)
    ).removeSplitter()


# ISO 4755, thread undercuts for external metric ISO threads. Per pitch: the
# amount taken off the nominal diameter for the groove, the minimum flat g1, the
# maximum total length g2, and the fillet. Without one of these a threading tool
# has nowhere to run out and the thread cannot be cut to depth against the
# shoulder, so the part cannot be made as drawn.
THREAD_UNDERCUTS = {
    0.50: (0.8, 0.8, 1.50, 0.2), 0.60: (1.0, 0.9, 1.80, 0.4),
    0.70: (1.1, 1.1, 2.10, 0.4), 0.75: (1.2, 1.2, 2.25, 0.4),
    0.80: (1.3, 1.3, 2.40, 0.4), 1.00: (1.6, 1.6, 3.00, 0.6),
    1.25: (2.0, 2.0, 3.75, 0.6), 1.50: (2.4, 2.5, 4.50, 0.8),
    1.75: (2.6, 3.0, 5.25, 1.0), 2.00: (3.0, 3.4, 6.00, 1.0),
    2.50: (3.6, 4.4, 7.50, 1.2), 3.00: (4.4, 5.2, 9.00, 1.6),
    3.50: (5.0, 6.2, 10.50, 1.6), 4.00: (5.7, 7.0, 12.00, 2.0),
}
# Lead in on the free end. A rolling die needs fifteen to twenty degrees to the
# axis to start without breaking its first tooth; a cutting die is happy with it
# too, so the shallower angle is used and serves both.
THREAD_LEAD_ANGLE = 20.0


def thread_undercut(major_diameter, pitch):
    """Groove diameter, flat, total length and fillet for a pitch, from ISO 4755.

    The nearest tabulated pitch is used rather than an interpolation: the table
    is a list of the pitches that exist, and a value between two of them would
    describe a thread nobody cuts.
    """
    nearest = min(THREAD_UNDERCUTS, key=lambda value: abs(value - pitch))
    drop, flat, length, fillet = THREAD_UNDERCUTS[nearest]
    return major_diameter - drop, flat, length, fillet


# Bearing lock nuts, ISO 2982 / the KM series. Thread, pitch, across the flats,
# and width. A thread that is not one of these is not a nut anybody stocks: the
# shaft end used to be turned to `bearing bore minus one`, which is sound
# geometry and a thread no catalogue lists, so the nut for it is a special at a
# hundred euros against five for a KM.
LOCK_NUTS = {
    "KM4": (20.0, 1.0, 32.0, 6.0),
    "KM5": (25.0, 1.5, 38.0, 7.0),
    "KM6": (30.0, 1.5, 45.0, 7.0),
    "KM7": (35.0, 1.5, 52.0, 8.0),
    "KM8": (40.0, 1.5, 58.0, 9.0),
}


def lock_nut(bearing_diameter):
    """Largest catalogue nut whose thread the far bearing can still pass over.

    The bearing is threaded on from the end the nut is at, so it has to travel
    the whole length of the thread to reach its seat: a crest at the bore of the
    bearing stops it dead, and a crest above it wrecks the thread. The nut is
    therefore chosen by what will fit through the bearing and not by the diameter
    of the seat, which is why a thirty millimetre seat takes a KM5 and not the
    KM6 that carries the same number.
    """
    ceiling = bearing_diameter - 1.0
    fits = {name: item for name, item in LOCK_NUTS.items() if item[0] <= ceiling}
    if not fits:
        raise RuntimeError(
            "No catalogue lock nut passes a %.1f mm bearing bore." % bearing_diameter)
    name = max(fits, key=lambda key: fits[key][0])
    return name, fits[name]


def thread_geometry(geometry):
    """Simplified thread: the crest cylinder, kept meshable for the FE model.

    Modelled at the major diameter and not at the pitch diameter, so the outline
    the drawing projects is the crest a micrometer would find on the blank. The
    nut is bored to the same diameter, which leaves the pair tangent: they touch,
    as a thread does, without an overlap the interference check would call a
    clash.
    """
    if "lock_nut_thread" in geometry:
        # Chosen on the Julia side, where the dimension chain has to reserve the
        # room for it, and read back here rather than chosen a second time: two
        # tables that agree today are two tables that can stop agreeing.
        return mm(geometry["lock_nut_thread"]), mm(geometry["lock_nut_pitch"])
    _, (major_diameter, pitch, _, _) = lock_nut(mm(geometry["bearing_diameter"]))
    return major_diameter, pitch


def retention_seat_face(ranges, candidate):
    """Face the washer bears on: the last part of the stack on the retention side."""
    if candidate["retention_side"] == "right":
        return max(mm(ranges["bearing_b"][1]), mm(ranges["pulley"][1]))
    return min(mm(ranges["bearing_a"][0]), mm(ranges["pulley"][0]))


def thread_range(geometry, ranges, candidate):
    """Threaded length, starting early enough that the nut can always reach.

    The thread used to begin exactly at the face the nut bears on, which leaves
    no travel at all. The stack the nut clamps is measured by the pulley hub, the
    spacer, the bearing and the washer, so at its shortest that face arrives
    before the thread does; the nut, bored to the crest, cannot pass the plain
    diameter behind it and bottoms out clamping nothing. The allowance is the
    worst case of that chain, computed where the chain is.
    """
    washer_width = mm(geometry["washer_width"])
    allowance = mm(geometry["thread_clamp_allowance"])
    face = retention_seat_face(ranges, candidate)
    if candidate["retention_side"] == "right":
        requested = face + washer_width - allowance
        # The ISO 4755 relief precedes the first full thread.  Starting the
        # thread only from the nut-travel allowance put the 4.5 mm relief back
        # inside the bearing-B seat (x=121.16 instead of the required face at
        # x=124).  Keep the complete bearing land, then place the relief.
        major, pitch = thread_geometry(geometry)
        _, _, relief_length, _ = thread_undercut(major, pitch)
        full_thread = max(requested, face + relief_length)
        return full_thread, mm(ranges["shaft"][1])
    return mm(ranges["shaft"][0]), face - washer_width + allowance


def build_shaft(geometry, pulley, ranges, candidate, axis_height):
    bearing_radius = mm(geometry["bearing_diameter"]) / 2.0
    pulley_radius = mm(pulley["bore"]) / 2.0
    shoulder_radius = mm(geometry["shoulder_diameter"]) / 2.0
    shaft_x0, shaft_x1 = [mm(value) for value in ranges["shaft"]]
    shoulder_x0, shoulder_x1 = [mm(value) for value in ranges["shoulder"]]
    pulley_x0, pulley_x1 = [mm(value) for value in ranges["pulley"]]

    parts = [cylinder_x(bearing_radius, shaft_x1 - shaft_x0, shaft_x0, axis_height)]
    parts.append(cylinder_x(
        shoulder_radius,
        shoulder_x1 - shoulder_x0,
        shoulder_x0,
        axis_height,
    ))
    if candidate["torque_interface"] == "spline":
        parts.append(spline_shaft_seat(
            pulley_x0, pulley_x1 - pulley_x0, pulley, axis_height,
        ))
    else:
        parts.append(cylinder_x(
            pulley_radius,
            pulley_x1 - pulley_x0,
            pulley_x0,
            axis_height,
        ))
    shaft = parts[0].multiFuse(parts[1:]).removeSplitter()

    if candidate["torque_interface"] == "parallel_key":
        key_width, _, shaft_depth, _ = key_section(2.0 * pulley_radius)
        key_width -= SHAFT_KEYWAY_INTERFERENCE
        keyway = Part.makeBox(
            pulley_x1 - pulley_x0,
            key_width,
            shaft_depth + 1.0,
            vector(
                pulley_x0,
                -key_width / 2.0,
                axis_height + pulley_radius - shaft_depth,
            ),
        )
        shaft = shaft.cut(keyway)

    # Groove for the retaining ring that blocks the far inner ring.
    circlip = shaft_circlip_geometry(geometry, ranges, candidate)
    groove_ring = cylinder_x(
        circlip["seat_radius"] + 5.0, circlip["groove_width"], circlip["groove_x0"],
        axis_height,
    ).cut(cylinder_x(
        circlip["seat_radius"] - circlip["groove_depth"],
        circlip["groove_width"] + 2.0,
        circlip["groove_x0"] - 1.0,
        axis_height,
    ))
    shaft = shaft.cut(groove_ring)

    protected_chamfer_stations = set()
    if candidate["axial_retention"] == "locknut":
        # Turn the retention end down to the thread, so the nut has something to grip.
        thread_x0, thread_x1 = thread_range(geometry, ranges, candidate)
        if thread_x1 - thread_x0 > 0.0:
            crest_diameter, pitch = thread_geometry(geometry)
            turned_ring = cylinder_x(
                bearing_radius + 5.0, thread_x1 - thread_x0, thread_x0, axis_height,
            ).cut(cylinder_x(
                crest_diameter / 2.0, thread_x1 - thread_x0 + 2.0, thread_x0 - 1.0,
                axis_height,
            ))
            shaft = shaft.cut(turned_ring)
            shaft = cut_thread_undercut(
                shaft, geometry, crest_diameter, pitch, thread_x0,
                bearing_radius, axis_height,
            )
            shaft = shaft.cut(thread_lead_chamfer(
                crest_diameter, pitch, thread_x0, thread_x1, bearing_radius,
                axis_height,
            ))
            # Only where a drawing is made. Two thousand meshed helices
            # buy the study nothing and cost it hours.
            if os.environ.get("HOMOLIB_ASSEMBLY_THREAD"):
                shaft = cut_real_thread(shaft, crest_diameter, pitch,
                                        thread_x0, thread_x1, axis_height)
            # The ISO 4755 runout already owns the transition at the face
            # behind the retaining stack.  A second generic C0.5 at that same
            # station shortens the cylindrical bearing seat.
            protected_chamfer_stations.add(
                retention_seat_face(ranges, candidate)
            )
    elif candidate["axial_retention"] == "circlip":
        # Groove for the ring that locates the stack, in place of a thread.
        ring = retention_ring_geometry(geometry, ranges, candidate)
        shaft = shaft.cut(cylinder_x(
            ring["seat_radius"] + 5.0, ring["groove_width"], ring["groove_x0"],
            axis_height,
        ).cut(cylinder_x(
            ring["seat_radius"] - ring["groove_depth"],
            ring["groove_width"] + 2.0,
            ring["groove_x0"] - 1.0,
            axis_height,
        )))
    elif candidate["axial_retention"] == "end_plate":
        # Tapped hole in the end face, which is what the end plate is pulled onto.
        radius, depth, face_x, direction = end_screw_geometry(geometry, ranges, candidate)
        hole_x0 = face_x if direction > 0 else face_x - depth
        shaft = shaft.cut(cylinder_x(radius, depth, hole_x0, axis_height))
    shaft = chamfer_shaft(
        shaft, shaft_x1 - shaft_x0, axis_height,
        protected_chamfer_stations,
    )
    bore_radius = mm(geometry["shaft_bore"]) / 2.0
    if bore_radius > 0.0:
        # A hollow shaft is drilled through, so the bore runs past both ends.
        shaft = shaft.cut(cylinder_x(
            bore_radius, shaft_x1 - shaft_x0 + 2.0, shaft_x0 - 1.0, axis_height,
        ))
    return shaft.removeSplitter()


def cut_thread_undercut(shaft, geometry, crest_diameter, pitch, thread_x0,
                        clearance_radius, axis_height):
    """Take the ISO 4755 groove out behind the thread, so the tool can run out.

    The groove sits between the plain diameter and the start of the full thread,
    which is where the tool has to leave the work. Its shoulder side is a ramp
    rather than a wall: the standard asks for thirty degrees at least, and a
    rolling die breaks its first tooth on anything squarer.
    """
    groove_diameter, flat, length, _ = thread_undercut(crest_diameter, pitch)
    start = thread_x0 - length
    ramp = max(length - flat, 0.1)
    shoulder_radius = mm(geometry["bearing_diameter"]) / 2.0
    core = Part.makeCone(
        shoulder_radius, groove_diameter / 2.0, ramp,
        vector(start, 0.0, axis_height), vector(1.0, 0.0, 0.0),
    ).fuse(cylinder_x(groove_diameter / 2.0, length - ramp, start + ramp, axis_height))
    return shaft.cut(
        cylinder_x(clearance_radius + 5.0, length, start, axis_height).cut(core)
    ).removeSplitter()


def thread_lead_chamfer(crest_diameter, pitch, thread_x0, thread_x1,
                        clearance_radius, axis_height):
    """Cone taken off the free end so a die can start on the thread.

    Long enough to reach past the root of the thread, because a lead that stops
    at the crest leaves a full first turn for the die to climb.

    Which way the cone points follows the end the thread is cut at. Written for
    the right hand end only it fell outside the part altogether on a shaft
    retained at the left, and half the families went out with no lead at all.
    """
    depth = 0.6495 * pitch + 0.2
    run = depth / math.tan(math.radians(THREAD_LEAD_ANGLE))
    inboard = 1.0 if thread_x0 > thread_x1 else -1.0
    # The cone has to occupy the same span as the ring it is subtracted from,
    # widest where the thread is and narrowest at the free face; built the other
    # way round it lies outside that span and the cut takes the end off the shaft.
    base = thread_x1 + inboard * run
    return cylinder_x(clearance_radius + 5.0, run, min(base, thread_x1),
                      axis_height).cut(
        Part.makeCone(
            crest_diameter / 2.0, crest_diameter / 2.0 - depth, run,
            vector(base, 0.0, axis_height), vector(-inboard, 0.0, 0.0),
        )
    )


def cut_real_thread(shaft, crest_diameter, pitch, thread_x0, thread_x1,
                    axis_height):
    """The helical groove itself, for the candidates that get drawn.

    The sweep leaves the thread as the plain cylinder at the crest: a helix
    multiplies the facets of a mesh many times over and not one number the study
    computes depends on the flanks. A drawing does depend on them, so the real
    thread is cut only where a drawing is made, which is what the flag decides.

    Profile to ISO 68-1: sixty degrees included, cut to h3 = 0,6134 P below the
    crest. Built about the z axis because that is where makeHelix puts it, then
    laid along x.
    """
    radius = crest_diameter / 2.0
    depth = 0.6134 * pitch
    first, last = sorted((thread_x0, thread_x1))
    # A turn of run out at each end, so the groove leaves through open air
    # rather than stopping on the surface it is cutting.
    height = (last - first) + 2.0 * pitch
    helix = Part.makeHelix(pitch, height, radius)
    over = 0.15 * pitch
    tip = (radius - depth, 0.0, 0.0)
    top = (radius + over, 0.0, pitch / 2.0 + over * 0.577)
    bottom = (radius + over, 0.0, -pitch / 2.0 - over * 0.577)
    profile = Part.Face(Part.makePolygon([vector(*tip), vector(*top),
                                          vector(*bottom), vector(*tip)]))
    # makePipeShell already closes the sweep into a solid when asked; taking
    # its faces and rebuilding a shell around them produced a shape the
    # kernel would cut with and that removed about half the metal, leaving
    # the face count of a plain cylinder.
    groove = Part.Wire(helix).makePipeShell([profile.OuterWire], True, True)
    groove.rotate(vector(0.0, 0.0, 0.0), vector(0.0, 1.0, 0.0), 90.0)
    groove.translate(vector(first - pitch, 0.0, axis_height))
    broken = shaft.cut(groove)
    return broken.removeSplitter() if broken.isValid() else shaft


# ISO 13715. A lead in big enough for a bearing to find its seat, and a small
# flat at every internal corner: a turning tool has a nose radius, so a perfect
# internal right angle cannot be cut at all, and a bearing pressed onto a square
# corner sits on the corner instead of the seat.
# On a shaft the entry chamfer is thirty degrees to the axis and its depth is a
# tenth of the diameter -- forty five degrees is the figure for a bore. A
# symmetric chamfer cannot say that: the kernel takes one distance and gives
# forty five, which is what this part had. So the lead in is cut as the cone it
# is, and only the internal corners are still broken by the kernel.
ENTRY_ANGLE_DEG = 30.0
ENTRY_DEPTH_RATIO = 0.10
CORNER_CHAMFER = 0.5


def lead_in(diameter):
    """Radial depth and axial length of the entry chamfer of a shaft end."""
    depth = ENTRY_DEPTH_RATIO * diameter
    return depth, depth / math.tan(math.radians(ENTRY_ANGLE_DEG))


# How far the cutting tool reaches past the part. A tool that stops exactly on
# the surface it is cutting leaves the two coincident faces the mesher will not
# take: the kernel returns a solid, it reports valid, it measures right to the
# hundredth, and the mesh fails. That is the fault this whole module is written
# around, and building the tool flush reintroduced it on a fifth of the
# population. The tool overshoots and only the cone -- the face that is actually
# the chamfer -- is exact.
TOOL_REACH = 1.0


def milled_reach(shaft, station, length):
    """How far a shaft end is clear of anything milled into it.

    The turned profile is circles and the guard that reads it sees only those. A
    keyway and the slot for the washer tab are flat walls, invisible to that
    guard, and a cone long enough to reach one crosses it in a hyperbola and
    leaves a sliver a few tenths across. The kernel calls the result valid, it
    measures right, and the mesher refuses it -- on this population a lead in of
    a tenth of the diameter reached a slot that began three millimetres from the
    face. So the flats are measured too, and the end keeps its square corner
    when there is no room for the cone.
    """
    at_start = abs(station) < 1.0e-6
    clear = length
    for face in shaft.Faces:
        if face.Surface.__class__.__name__ != "Plane":
            continue
        # A wall of a slot, not the end disc or a turned shoulder: those stand
        # square across the axis and this one runs along it.
        if abs(face.normalAt(0.0, 0.0).x) > 0.01:
            continue
        box = face.BoundBox
        edge = box.XMin if at_start else length - box.XMax
        if edge > 1.0e-6:
            clear = min(clear, edge)
    return clear


def cut_lead_in(shaft, station, radius, length, axis_height):
    """Turn the lead in on one end, as the cone it is, cut with an oversize tool."""
    depth, axial = lead_in(2.0 * radius)
    if depth >= radius or axial + 2.0 * TOOL_REACH >= length:
        return shaft
    slope = math.tan(math.radians(ENTRY_ANGLE_DEG))
    # Where the cone has grown clear of the shaft, so the tool leaves the part
    # through open air instead of along its own surface.
    grown = radius + TOOL_REACH * slope
    reach = axial + TOOL_REACH
    if abs(station) < 1.0e-6:
        start, first, second = 0.0, radius - depth, grown
    else:
        start, first, second = length - reach, grown, radius - depth
    cone = Part.makeCone(first, second, reach,
                         vector(start, 0.0, axis_height), vector(1.0, 0.0, 0.0))
    barrel = Part.makeCylinder(
        grown + TOOL_REACH, reach + TOOL_REACH,
        vector(start - TOOL_REACH if abs(station) < 1.0e-6 else start,
               0.0, axis_height),
        vector(1.0, 0.0, 0.0))
    try:
        broken = shaft.cut(barrel.cut(cone)).removeSplitter()
    except Exception:
        return shaft
    return broken if broken.isValid() and broken.Volume < shaft.Volume else shaft


def turned_corners(shaft, length, at_end):
    """Where a chamfer goes: the circular corners of a turned profile.

    Returned as station and radius rather than as edges, because an edge belongs
    to the shape it was read from and every chamfer replaces that shape. Two
    numbers survive the rebuild and find the same corner again.
    """
    corners = []
    for edge in shaft.Edges:
        if edge.Curve.__class__.__name__ != "Circle":
            continue
        # Whole circles only. An arc is a corner some other feature has already
        # taken a piece out of -- a keyway that starts at the shoulder it is
        # driven from, a slot that runs to the end of a thread -- and breaking
        # what is left of it puts the chamfer face and that feature's wall on the
        # same line. The kernel returns a valid solid and the mesher will not
        # take it, which is the only place the fault shows.
        if not edge.isClosed():
            continue
        station = edge.BoundBox.XMin
        ends = min(abs(station), abs(station - length)) < 1.0e-6
        if ends == at_end:
            corners.append((round(station, 4), round(edge.Curve.Radius, 4)))
    return sorted(set(corners))


def room_to_chamfer(station, corners, size):
    """Whether a corner has room, along the axis and up the step, to be broken.

    Two measurements, and both are needed. Along the axis: a circlip groove is a
    millimetre and a quarter wide and the relief behind a thread is not much
    more, so breaking both corners of a feature that narrow leaves nothing
    between them and the groove stops being able to hold the ring it was cut for.
    Up the step: a chamfer taller than the shoulder it stands on runs past the
    top of it, and the face then folds through the one beside it.

    Neither shows up as an invalid shape. The kernel returns a solid, it reports
    valid, it measures right, and the mesher refuses it for overlapping facets —
    which is the only place the fault appears at all. So the guard is geometric
    and applied before the cut rather than checked after it.

    Both features that this keeps the general break away from carry their own
    edge condition from their own standard, which is the right answer anyway.
    """
    stations = sorted(set(place for place, _ in corners))
    gaps = [abs(station - other) for other in stations
            if abs(station - other) > 1.0e-6]
    if gaps and min(gaps) < 4.0 * size:
        return False
    radii = [radius for place, radius in corners if abs(place - station) < 1.0e-6]
    return len(radii) < 2 or max(radii) - min(radii) >= 2.0 * size


def chamfer_shaft(shaft, length, axis_height, protected_stations=()):
    """Break the ends and every internal corner of a turned part.

    One corner at a time. The kernel refuses a chamfer on a corner it cannot
    resolve, and it refuses the whole call along with it, so a batch loses every
    good corner to one bad one: the slot for the tab of the washer breaks the
    circle at the end of the thread into arcs, and the batch that carried it also
    carried the lead in at the far end of the shaft, which vanished with it.

    A corner the kernel will not take is left square and stated in the note above
    the title block instead, which is what that note is for; it is not a reason
    to have no solid.
    """
    # The whole plan is read off the turned profile first, before anything is
    # cut. Read pass by pass instead, the second pass sees the corners the first
    # one made and breaks those: a lead in leaves a new circle where its cone
    # meets the plain diameter, and chamfering that leaves a ribbon half a
    # millimetre wide between two cones. The solid is valid, it measures right,
    # and the mesher refuses the ribbon for overlapping facets.
    #
    # The room each corner needs is judged against the whole profile too, and not
    # against the corners of its own pass: a lead in of a millimetre and a half
    # on a shaft whose retaining groove starts a millimetre from the face cuts
    # the groove away.
    profile = (turned_corners(shaft, length, True)
               + turned_corners(shaft, length, False))
    # Every corner is chosen from the shape as it was read, and the ends are cut
    # only once that choice is made. Cutting them first and reading again is the
    # trap this function was written around: the lead in leaves a new circle
    # where its cone meets the plain diameter, the second pass finds that circle
    # and breaks it, and the half millimetre ribbon between the two cones is a
    # solid the kernel calls valid and the mesher refuses. Doing it in that order
    # cost a fifth of the population before the reading order was put back.
    plan = [(CORNER_CHAMFER, station, radius)
            for station, radius in turned_corners(shaft, length, False)
            if room_to_chamfer(station, profile, CORNER_CHAMFER)
            and not any(abs(station - protected) < 1.0e-4
                        for protected in protected_stations)]

    # The ends are cones and not chamfers, so they are cut here rather than
    # planned. The room each one needs is judged against its axial length, which
    # is far greater than the depth the old symmetric chamfer used.
    for station, radius in turned_corners(shaft, length, True):
        _, axial = lead_in(2.0 * radius)
        if (room_to_chamfer(station, profile, axial)
                and axial + TOOL_REACH < milled_reach(shaft, station, length)):
            shaft = cut_lead_in(shaft, station, radius, length, axis_height)

    for size, station, radius in plan:
        edges = [edge for edge in shaft.Edges
                 if edge.Curve.__class__.__name__ == "Circle"
                 and abs(edge.BoundBox.XMin - station) < 1.0e-4
                 and abs(edge.Curve.Radius - radius) < 1.0e-4]
        if not edges:
            continue
        try:
            broken = shaft.makeChamfer(size, edges)
        except Exception:
            continue
        # Kept only if it is still a solid and material actually went away. A
        # corner the kernel will not take is left square and covered by the note
        # above the title block, which is what that note is for.
        if broken.isValid() and broken.Volume < shaft.Volume:
            shaft = broken
    return shaft.removeSplitter()


def shaft_circlip_geometry(geometry, ranges, candidate):
    """Retaining ring locking the inner ring that the retention chain cannot reach.

    The nut clamps the stack that runs from the retention end to the shaft
    collar, so the bearing sitting beyond the collar needs its own shaft groove.
    """
    seat_radius = mm(geometry["bearing_diameter"]) / 2.0
    groove_width = 1.3
    if candidate["retention_side"] == "right":
        face_x = mm(ranges["bearing_a"][0])
        groove_x0 = face_x - groove_width
        ring_x0 = face_x - 1.2
        bearing_name = "BearingA"
    else:
        face_x = mm(ranges["bearing_b"][1])
        groove_x0 = face_x
        ring_x0 = face_x
        bearing_name = "BearingB"
    return {
        "seat_radius": seat_radius,
        "groove_x0": groove_x0,
        "groove_width": groove_width,
        "groove_depth": 1.0,
        "ring_x0": ring_x0,
        "ring_width": 1.2,
        "ring_outer_radius": seat_radius + 2.0,
        "bearing": bearing_name,
    }


def build_shaft_circlip(geometry, ranges, candidate, axis_height):
    data = shaft_circlip_geometry(geometry, ranges, candidate)
    ring = cylinder_x(
        data["ring_outer_radius"], data["ring_width"], data["ring_x0"], axis_height,
    )
    return ring.cut(cylinder_x(
        data["seat_radius"] - data["groove_depth"],
        data["ring_width"] + 2.0,
        data["ring_x0"] - 1.0,
        axis_height,
    )).removeSplitter()


def end_screw_geometry(geometry, ranges, candidate):
    """Central screw pulling the end plate against the shaft face."""
    shaft_diameter = mm(geometry["bearing_diameter"])
    # A hollow shaft is tapped in its own bore, so the screw fills the hole
    # instead of floating in it.
    radius = max(3.0, 0.16 * shaft_diameter, mm(geometry["shaft_bore"]) / 2.0)
    depth = 2.2 * radius * 2.0
    if candidate["retention_side"] == "left":
        return radius, depth, mm(ranges["shaft"][0]), 1.0
    return radius, depth, mm(ranges["shaft"][1]), -1.0


def key_top_radius(pulley):
    radius = mm(pulley["bore"]) / 2.0
    _, height, shaft_depth, _ = key_section(2.0 * radius)
    return radius - shaft_depth + height


def build_key(pulley, ranges, axis_height):
    """Key filling the seat, so the collar and the spacer trap it axially."""
    x0, x1 = [mm(value) for value in ranges["pulley"]]
    radius = mm(pulley["bore"]) / 2.0
    width, height, shaft_depth, _ = key_section(2.0 * radius)
    return Part.makeBox(
        x1 - x0,
        width,
        height,
        vector(x0, -width / 2.0, axis_height + radius - shaft_depth),
    )


def bearing_radii(geometry):
    outer_radius = mm(geometry["bearing_outer_diameter"]) / 2.0
    # The ring bore is smaller than the seat: that is the press fit.
    bore_radius = (mm(geometry["bearing_diameter"]) - SHAFT_SEAT_INTERFERENCE) / 2.0
    race_width = max(2.0, 0.14 * (outer_radius - bore_radius))
    inner_outer_radius = bore_radius + max(2.5, 0.30 * (outer_radius - bore_radius))
    return bore_radius, inner_outer_radius, outer_radius - race_width, outer_radius


def build_bearing(center_x, geometry, axis_height):
    width = mm(geometry["bearing_width"])
    bore_radius, inner_top, outer_bottom, outer_radius = bearing_radii(geometry)
    x0 = center_x - width / 2.0
    outer = cylinder_x(outer_radius, width, x0, axis_height)
    cavity = cylinder_x(outer_bottom, width + 2.0, x0 - 1.0, axis_height)
    outer_race = outer.cut(cavity)
    inner_outer = cylinder_x(inner_top, width, x0, axis_height)
    inner_bore = cylinder_x(bore_radius, width + 2.0, x0 - 1.0, axis_height)
    bearing = outer_race.fuse(inner_outer.cut(inner_bore))

    # Rolling elements, so that the part reads as a bearing and not as two rings.
    ball_diameter = 0.94 * (outer_bottom - inner_top)
    pitch_radius = 0.5 * (inner_top + outer_bottom)
    ball_count = max(7, int(math.pi * pitch_radius / (0.62 * ball_diameter)))
    for index in range(ball_count):
        angle = 2.0 * math.pi * index / ball_count
        centre = vector(
            center_x,
            pitch_radius * math.cos(angle),
            axis_height + pitch_radius * math.sin(angle),
        )
        bearing = bearing.fuse(Part.makeSphere(ball_diameter / 2.0, centre))
    return bearing.removeSplitter()


def cut_mounting_holes(support, center_x, geometry, candidate, foot_thickness):
    hole_radius = mm(geometry["mounting_hole_diameter"]) / 2.0
    for x, y in mounting_hole_positions(center_x, geometry, candidate):
        hole = Part.makeCylinder(
            hole_radius,
            foot_thickness + 2.0,
            vector(x, y, -1.0),
            vector(0.0, 0.0, 1.0),
        )
        support = support.cut(hole)
    return support.removeSplitter()


def housing_seat(geometry, locating = True):
    """Bore length and seat margin that hold the outer ring without hitting the nut.

    The floating margin is the axial clearance the outer ring slides in, and it
    is the same value the thermal assessment checks the growth against.
    """
    seat_margin = (max(mm(geometry["washer_width"]), 3.0) if locating
                   else mm(geometry["floating_ring_clearance"]))
    return mm(geometry["bearing_width"]) + 2.0 * seat_margin, seat_margin


def cut_outer_ring_seat(support, center_x, geometry, axis_height, locating,
                        inboard_sign):
    """Fixed side: bore shoulder inboard, circlip groove outboard. Floating: plain bore."""
    _, _, outer_bottom, _ = bearing_radii(geometry)
    bore_radius = (mm(geometry["bearing_outer_diameter"]) +
                   HOUSING_BORE_CLEARANCE) / 2.0
    width = mm(geometry["bearing_width"])
    housing_length, seat_margin = housing_seat(geometry, locating)
    x0 = center_x - housing_length / 2.0
    support = support.cut(
        cylinder_x(bore_radius, housing_length + 2.0, x0 - 1.0, axis_height)
    )
    if not locating:
        # The floating outer ring must be free to slide, so the bore stays plain.
        return support.removeSplitter()

    # Restore the inboard shoulder, which abuts the outer ring only.
    shoulder_x0 = (center_x + inboard_sign * width / 2.0
                   if inboard_sign > 0 else x0 - 1.0)
    shoulder_length = seat_margin + 1.0
    shoulder = cylinder_x(bore_radius, shoulder_length, shoulder_x0, axis_height).cut(
        cylinder_x(outer_bottom, shoulder_length + 2.0, shoulder_x0 - 1.0, axis_height)
    )
    support = support.fuse(shoulder)

    # Outboard circlip groove.
    groove_x0 = (center_x - width / 2.0 - 1.3 if inboard_sign > 0
                 else center_x + width / 2.0)
    groove = cylinder_x(bore_radius + 1.5, 1.3, groove_x0, axis_height).cut(
        cylinder_x(bore_radius, 3.3, groove_x0 - 1.0, axis_height)
    )
    return support.cut(groove).removeSplitter()


def build_circlip(center_x, geometry, axis_height, inboard_sign):
    _, _, outer_bottom, _ = bearing_radii(geometry)
    bore_radius = mm(geometry["bearing_outer_diameter"]) / 2.0
    width = mm(geometry["bearing_width"])
    x0 = (center_x - width / 2.0 - 1.2 if inboard_sign > 0
          else center_x + width / 2.0)
    ring = cylinder_x(bore_radius + 1.2, 1.2, x0, axis_height)
    return ring.cut(
        cylinder_x(outer_bottom, 3.2, x0 - 1.0, axis_height)
    ).removeSplitter()


def support_axial_length(center_x, geometry, pulley_range, locating, neighbour_x):
    """Foot length, kept clear of the pulley rim and of the other support."""
    housing_length, _ = housing_seat(geometry, locating)
    requested = mm(geometry["support_foot_length"])
    pulley_x0, pulley_x1 = [mm(value) for value in pulley_range]
    if center_x < pulley_x0:
        limit = 2.0 * (pulley_x0 - 1.0 - center_x)
    else:
        limit = 2.0 * (center_x - pulley_x1 - 1.0)
    # An overhung shaft brings the two bearings close together, so the feet have
    # to share the span between them instead of growing through each other.
    limit = min(limit, abs(neighbour_x - center_x) - 1.0)
    return max(housing_length, min(requested, limit))


def split_plummer_support(center_x, geometry, axis_height, axial_length, locating):
    foot_width = mm(geometry["support_foot_width"])
    foot_thickness = mm(geometry["support_foot_thickness"])
    web_width = mm(geometry["support_web_width"])
    outer_radius = mm(geometry["support_outer_diameter"]) / 2.0
    housing_length, _ = housing_seat(geometry, locating)
    x0 = center_x - axial_length / 2.0
    housing_x0 = center_x - housing_length / 2.0
    foot = Part.makeBox(
        axial_length,
        foot_width,
        foot_thickness,
        vector(x0, -foot_width / 2.0, 0.0),
    )
    web = Part.makeBox(
        housing_length,
        web_width,
        max(axis_height - foot_thickness, 1.0),
        vector(housing_x0, -web_width / 2.0, foot_thickness),
    )
    crown = cylinder_x(outer_radius, housing_length, housing_x0, axis_height)
    return foot.fuse(web).fuse(crown)


def machined_pedestal_support(center_x, geometry, axis_height, axial_length, locating):
    foot_width = mm(geometry["support_foot_width"])
    foot_thickness = mm(geometry["support_foot_thickness"])
    web_width = mm(geometry["support_web_width"])
    outer_radius = mm(geometry["support_outer_diameter"]) / 2.0
    housing_length, _ = housing_seat(geometry, locating)
    x0 = center_x - axial_length / 2.0
    housing_x0 = center_x - housing_length / 2.0
    foot = Part.makeBox(
        axial_length,
        foot_width,
        foot_thickness,
        vector(x0, -foot_width / 2.0, 0.0),
    )
    lower_block = Part.makeBox(
        housing_length,
        web_width,
        max(axis_height - foot_thickness, 1.0),
        vector(housing_x0, -web_width / 2.0, foot_thickness),
    )
    housing = cylinder_x(outer_radius, housing_length, housing_x0, axis_height)
    support = foot.fuse(lower_block).fuse(housing)
    boss_radius = max(4.0, 0.08 * foot_width)
    boss_y = min(web_width / 2.0 + boss_radius, foot_width / 2.0 - boss_radius)
    for y in (-boss_y, boss_y):
        boss = Part.makeCylinder(
            boss_radius,
            housing_length,
            vector(housing_x0, y, axis_height + 0.48 * outer_radius),
            vector(1.0, 0.0, 0.0),
        )
        support = support.fuse(boss)
    return support


def two_bolt_flange_support(center_x, geometry, axis_height, locating):
    """Flange unit: a housing on a narrow pillar, bolted through two side ears.

    There is no foot running along the shaft, so the unit uses less material and
    stands on a wider bolt pattern than a pedestal does.
    """
    foot_thickness = mm(geometry["support_foot_thickness"])
    web_width = mm(geometry["support_web_width"])
    outer_radius = mm(geometry["support_outer_diameter"]) / 2.0
    housing_length, _ = housing_seat(geometry, locating)
    hole_y, lug_reach = flange_lug_reach(geometry)
    housing_x0 = center_x - housing_length / 2.0
    pillar_width = max(0.6 * web_width, 12.0)
    ears = Part.makeBox(
        housing_length,
        2.0 * lug_reach,
        foot_thickness,
        vector(housing_x0, -lug_reach, 0.0),
    )
    pillar = Part.makeBox(
        housing_length,
        pillar_width,
        max(axis_height - foot_thickness, 1.0),
        vector(housing_x0, -pillar_width / 2.0, foot_thickness),
    )
    housing = cylinder_x(outer_radius, housing_length, housing_x0, axis_height)
    # The ears are tapered towards the bolts, which is what makes the unit
    # lighter than the pedestal it replaces.
    for sign in (-1.0, 1.0):
        wedge = Part.makeBox(
            housing_length + 2.0,
            lug_reach - hole_y,
            foot_thickness,
            vector(housing_x0 - 1.0, sign * hole_y if sign > 0 else -lug_reach, 0.0),
        )
        keep = Part.makeCylinder(
            max(lug_reach - hole_y, 1.0),
            foot_thickness,
            vector(center_x, sign * hole_y, 0.0),
            vector(0.0, 0.0, 1.0),
        )
        ears = ears.cut(wedge.cut(keep))
    return ears.fuse(pillar).fuse(housing).removeSplitter()


def build_support(center_x, geometry, candidate, axis_height, locating, inboard_sign,
                  pulley_range, neighbour_x):
    family = candidate["support_family"]
    axial_length = support_axial_length(
        center_x, geometry, pulley_range, locating, neighbour_x,
    )
    if family == "split_plummer_simplified":
        support = split_plummer_support(
            center_x, geometry, axis_height, axial_length, locating)
    elif family == "two_bolt_flange":
        support = two_bolt_flange_support(center_x, geometry, axis_height, locating)
    elif family == "machined_pedestal":
        support = machined_pedestal_support(
            center_x, geometry, axis_height, axial_length, locating)
    else:
        raise RuntimeError(f"Unsupported CAD support family: {family}")
    support = cut_outer_ring_seat(
        support, center_x, geometry, axis_height, locating, inboard_sign,
    )
    foot_thickness = mm(geometry["support_foot_thickness"])
    return cut_mounting_holes(support, center_x, geometry, candidate, foot_thickness)


def build_spacer(geometry, pulley, ranges, axis_height):
    x0, x1 = [mm(value) for value in ranges["spacer"]]
    # The spacer has to reach past the pulley bore, otherwise the nut clamps the
    # shaft step instead of the pulley and the hub stays free.
    outer_radius = max(
        mm(geometry["spacer_outer_diameter"]) / 2.0,
        mm(pulley["bore"]) / 2.0 + 2.5,
        key_top_radius(pulley) + 1.0,
    )
    inner_radius = mm(geometry["bearing_diameter"]) / 2.0 + 0.10
    outer = cylinder_x(outer_radius, x1 - x0, x0, axis_height)
    inner = cylinder_x(inner_radius, x1 - x0 + 2.0, x0 - 1.0, axis_height)
    return outer.cut(inner).removeSplitter()


def groove_cut(center_x, groove_width, groove_depth, outer_radius, axis_height):
    points = [
        vector(center_x - groove_width / 2.0, 0.0, axis_height + outer_radius + 1.0),
        vector(center_x, 0.0, axis_height + outer_radius - groove_depth),
        vector(center_x + groove_width / 2.0, 0.0, axis_height + outer_radius + 1.0),
    ]
    points.append(points[0])
    profile = Part.Face(Part.makePolygon(points))
    return profile.revolve(
        vector(0.0, 0.0, axis_height),
        vector(1.0, 0.0, 0.0),
        360.0,
    )


def build_pulley(pulley, ranges, candidate, axis_height):
    x0, x1 = [mm(value) for value in ranges["pulley"]]
    face_width = x1 - x0
    bore_radius = mm(pulley["bore"]) / 2.0 + 0.12
    hub_radius = mm(pulley["hub_outer_diameter"]) / 2.0
    outer_radius = mm(pulley["outer_diameter"]) / 2.0
    rim_inner_radius = outer_radius - mm(pulley["rim_radial_thickness"])
    web_width = mm(pulley["web_thickness"])
    hub = cylinder_x(hub_radius, face_width, x0, axis_height)
    rim_outer = cylinder_x(outer_radius, face_width, x0, axis_height)
    rim_inner = cylinder_x(rim_inner_radius, face_width + 2.0, x0 - 1.0, axis_height)
    rim = rim_outer.cut(rim_inner)
    web_x0 = (x0 + x1 - web_width) / 2.0
    web = cylinder_x(rim_inner_radius, web_width, web_x0, axis_height)
    pulley_shape = hub.fuse(rim).fuse(web)
    if candidate["torque_interface"] == "spline":
        bore = spline_hub_cut(x0 - 1.0, face_width + 2.0, pulley, axis_height)
    else:
        bore = cylinder_x(bore_radius, face_width + 2.0, x0 - 1.0, axis_height)
    pulley_shape = pulley_shape.cut(bore)
    count = int(pulley["groove_count"])
    groove_width = mm(pulley["groove_width"])
    groove_depth = mm(pulley["groove_depth"])
    pitch = face_width / (count + 1)
    for index in range(count):
        center = x0 + (index + 1) * pitch
        pulley_shape = pulley_shape.cut(
            groove_cut(center, groove_width, groove_depth, outer_radius, axis_height)
        )
    if candidate["torque_interface"] == "parallel_key":
        width, _, _, hub_depth = key_section(mm(pulley["bore"]))
        # The cut starts at the axis: the corners of a rectangular key stand
        # outside the shaft cylinder, and they must clear the hub as well.
        keyway = Part.makeBox(
            face_width + 2.0,
            width - HUB_KEYWAY_INTERFERENCE,
            bore_radius + hub_depth,
            vector(x0 - 1.0, -(width - HUB_KEYWAY_INTERFERENCE) / 2.0, axis_height),
        )
        pulley_shape = pulley_shape.cut(keyway)
    return pulley_shape.removeSplitter()





def annular_washer(x0, width, outer_radius, inner_radius, axis_height):
    outer = cylinder_x(outer_radius, width, x0, axis_height)
    inner = cylinder_x(inner_radius, width + 2.0, x0 - 1.0, axis_height)
    return outer.cut(inner).removeSplitter()


def hex_prism(x0, width, across_flats, hole_radius, axis_height):
    circumradius = across_flats / math.sqrt(3.0)
    points = [
        vector(
            x0,
            circumradius * math.cos(math.radians(30.0 + 60.0 * index)),
            axis_height + circumradius * math.sin(math.radians(30.0 + 60.0 * index)),
        )
        for index in range(6)
    ]
    points.append(points[0])
    outer = Part.Face(Part.makePolygon(points)).extrude(vector(width, 0.0, 0.0))
    inner = cylinder_x(hole_radius, width + 2.0, x0 - 1.0, axis_height)
    return outer.cut(inner).removeSplitter()


def retention_face_radius(geometry, pulley, candidate):
    """Radius the clamping washer or sleeve must reach to sit on its seat.

    An overhung pulley is clamped by the nut itself, so the washer has to
    overlap the hub face instead of disappearing inside the pulley bore.
    """
    if candidate.get("shaft_architecture") != "overhung":
        return mm(geometry["bearing_diameter"]) / 2.0
    return max(mm(pulley["bore"]) / 2.0 + 2.5, key_top_radius(pulley) + 1.0)


def build_locknut_retention(geometry, pulley, ranges, candidate, axis_height):
    side = candidate["retention_side"]
    washer_width = mm(geometry["washer_width"])
    nut_width = mm(geometry["nut_width"])
    outer_radius = max(
        mm(geometry["washer_outer_diameter"]) / 2.0,
        retention_face_radius(geometry, pulley, candidate) + 1.5,
    )
    washer_bore_radius = mm(geometry["bearing_diameter"]) / 2.0 + 0.15
    major_diameter, _ = thread_geometry(geometry)
    # A shaft nut is sized on its thread, not on the bearing, so that it clears
    # the housing bore instead of colliding with it.
    if "lock_nut_across_flats" in geometry:
        across_flats = mm(geometry["lock_nut_across_flats"])
        nut_width = mm(geometry["lock_nut_width"])
    else:
        _, (_, _, across_flats, nut_width) = lock_nut(mm(geometry["bearing_diameter"]))
    thread_x0, thread_x1 = thread_range(geometry, ranges, candidate)
    # The nut sits on the washer, not at the start of the thread. The thread now
    # begins earlier than that face by the tolerance the stack can lose, which is
    # travel for the nut and not a place to draw it: putting it there buries it
    # in the washer by exactly that allowance.
    if side == "right":
        washer_x = retention_seat_face(ranges, candidate)
        nut_x = washer_x + washer_width
        available = thread_x1 - nut_x
    else:
        washer_x = retention_seat_face(ranges, candidate) - washer_width
        nut_x = washer_x - nut_width
        available = washer_x - thread_x0
    actual_nut_width = min(nut_width, available)
    if actual_nut_width <= 0.0:
        raise RuntimeError("The threaded end is too short for the locknut.")
    washer = annular_washer(
        washer_x, washer_width, outer_radius, washer_bore_radius, axis_height
    )
    # Bored to the crest, like the shaft: the two are then tangent, which reads
    # as contact and not as a clash.
    nut = hex_prism(
        nut_x, actual_nut_width, across_flats, major_diameter / 2.0, axis_height
    )
    return [("Washer", "Rondelle", washer), ("Nut", "Écrou de blocage", nut)]


def flange_lug_reach(geometry):
    """Distance from the axis to the bolt of a flange unit, and the lug edge."""
    hole_radius = mm(geometry["mounting_hole_diameter"]) / 2.0
    _, head_radius, _ = mounting_bolt_geometry(geometry)
    # Matches the Julia rule: a socket has to come down on the bolt.
    hole_y = mm(geometry["support_outer_diameter"]) / 2.0 + 1.35 * head_radius + 2.0
    return hole_y, hole_y + max(head_radius, hole_radius) + 3.0


def mounting_hole_positions(center_x, geometry, candidate):
    """Screw pattern of one support, which follows its family.

    A pedestal bolts through its foot, so the head bears on the foot and has to
    clear the web that rises from it: a pattern sized only on the foot width
    puts the head into the web as soon as the web is wide. A flange unit has no
    foot, so its two bolts go through ears that reach past the housing.
    """
    if candidate["support_family"] == "two_bolt_flange":
        hole_y, _ = flange_lug_reach(geometry)
        return [(center_x, -hole_y), (center_x, hole_y)]
    hole_radius = mm(geometry["mounting_hole_diameter"]) / 2.0
    foot_width = mm(geometry["support_foot_width"])
    web_width = mm(geometry["support_web_width"])
    _, head_radius, _ = mounting_bolt_geometry(geometry)
    hole_y = foot_width / 2.0 - max(1.7 * hole_radius, 8.0)
    hole_y = max(hole_y, web_width / 2.0 + head_radius + 1.0)
    if hole_y + hole_radius + 1.0 > foot_width / 2.0:
        raise RuntimeError(
            "The support foot is too narrow to carry its screws clear of the web."
        )
    return [(center_x, -hole_y), (center_x, hole_y)]


def mounting_bolt_geometry(geometry):
    """Clearance hole in the foot, tapped hole in the plate, and the bolt itself."""
    hole_radius = mm(geometry["mounting_hole_diameter"]) / 2.0
    shank_radius = hole_radius - 0.25
    head_radius = 0.9 * mm(geometry["mounting_hole_diameter"])
    head_height = 0.7 * mm(geometry["mounting_hole_diameter"])
    return shank_radius, head_radius, head_height


def build_mounting_bolt(center_x, hole_y, geometry, candidate, axis_height):
    shank_radius, head_radius, head_height = mounting_bolt_geometry(geometry)
    foot_thickness = mm(geometry["support_foot_thickness"])
    base_thickness = mm(geometry["base_thickness"])
    # Sheet is too thin to tap, so a folded base is bolted through and the bolt
    # carries its own nut underneath.
    nutted = candidate["base_family"] == "folded_sheet"
    nut_height = 1.68 * shank_radius if nutted else 0.0
    shank = Part.makeCylinder(
        shank_radius,
        foot_thickness + base_thickness + nut_height,
        vector(center_x, hole_y, -base_thickness - nut_height),
        vector(0.0, 0.0, 1.0),
    )
    head = Part.makeCylinder(
        head_radius,
        head_height,
        vector(center_x, hole_y, foot_thickness),
        vector(0.0, 0.0, 1.0),
    )
    bolt = shank.fuse(head)
    if nutted:
        nut = Part.makeCylinder(
            head_radius,
            nut_height,
            vector(center_x, hole_y, -base_thickness - nut_height),
            vector(0.0, 0.0, 1.0),
        )
        bolt = bolt.fuse(nut)
    return bolt.removeSplitter()


def build_end_plate_retention(geometry, pulley, ranges, candidate, axis_height):
    side = candidate["retention_side"]
    shaft_radius = mm(geometry["bearing_diameter"]) / 2.0
    plate_radius = max(mm(geometry["washer_outer_diameter"]) / 2.0, 1.35 * shaft_radius)
    plate_width = 6.0
    sleeve_outer_radius = max(
        shaft_radius + 4.0,
        retention_face_radius(geometry, pulley, candidate) + 1.5,
    )
    sleeve_inner_radius = shaft_radius + 0.12
    face = retention_seat_face(ranges, candidate)
    if side == "left":
        plate_x = -plate_width
        sleeve_x0 = 0.0
        sleeve_x1 = face
    else:
        plate_x = mm(ranges["shaft"][1])
        sleeve_x0 = face
        sleeve_x1 = plate_x
    screw_radius, screw_depth, face_x, direction = end_screw_geometry(
        geometry, ranges, candidate,
    )
    plate = cylinder_x(plate_radius, plate_width, plate_x, axis_height)
    plate = plate.cut(cylinder_x(
        screw_radius + 0.25, plate_width + 2.0, plate_x - 1.0, axis_height,
    ))
    sleeve = annular_washer(
        sleeve_x0,
        sleeve_x1 - sleeve_x0,
        sleeve_outer_radius,
        sleeve_inner_radius,
        axis_height,
    )
    head_width = 1.4 * screw_radius
    head_x = plate_x - head_width if direction > 0 else plate_x + plate_width
    shank_x = face_x - screw_depth if direction < 0 else face_x - plate_width
    screw = cylinder_x(
        screw_radius, plate_width + 0.9 * screw_depth, shank_x, axis_height,
    ).fuse(cylinder_x(1.8 * screw_radius, head_width, head_x, axis_height))
    return [
        ("EndPlate", "Plaque d'about", plate),
        ("RetentionSleeve", "Douille de retenue", sleeve),
        ("EndScrew", "Vis de plaque d'about", screw.removeSplitter()),
    ]


def retention_ring_geometry(geometry, ranges, candidate):
    """Groove and ring that locate the stack when the shaft carries no thread."""
    seat_radius = mm(geometry["bearing_diameter"]) / 2.0
    washer_width = mm(geometry["washer_width"])
    groove_width = 1.5
    face = retention_seat_face(ranges, candidate)
    if candidate["retention_side"] == "right":
        washer_x0 = face
        groove_x0 = face + washer_width
    else:
        washer_x0 = face - washer_width
        groove_x0 = washer_x0 - groove_width
    return {
        "seat_radius": seat_radius,
        "groove_x0": groove_x0,
        "groove_width": groove_width,
        "groove_depth": max(0.045 * 2.0 * seat_radius, 1.0),
        "washer_x0": washer_x0,
        "washer_width": washer_width,
    }


def build_circlip_retention(geometry, pulley, ranges, candidate, axis_height):
    """Retaining ring on a plain shaft end, with the washer it bears through.

    The ring alone is too small to reach the face it has to hold, so it pushes on
    a washer, exactly as a catalogue retaining ring is used.
    """
    ring = retention_ring_geometry(geometry, ranges, candidate)
    seat_radius = ring["seat_radius"]
    outer_radius = max(
        mm(geometry["washer_outer_diameter"]) / 2.0,
        retention_face_radius(geometry, pulley, candidate) + 1.5,
    )
    washer = annular_washer(
        ring["washer_x0"], ring["washer_width"], outer_radius, seat_radius + 0.15,
        axis_height,
    )
    retaining_ring = annular_washer(
        ring["groove_x0"], ring["groove_width"], seat_radius + 2.2,
        seat_radius - ring["groove_depth"], axis_height,
    )
    return [
        ("Washer", "Rondelle", washer),
        ("RetentionRing", "Anneau d'arrêt", retaining_ring),
    ]


def build_retention(geometry, pulley, ranges, candidate, axis_height):
    family = candidate["axial_retention"]
    if family == "locknut":
        return build_locknut_retention(geometry, pulley, ranges, candidate, axis_height)
    if family == "circlip":
        return build_circlip_retention(geometry, pulley, ranges, candidate, axis_height)
    if family == "end_plate":
        return build_end_plate_retention(geometry, pulley, ranges, candidate, axis_height)
    raise RuntimeError(f"Unsupported CAD retention family: {family}")


def cut_base_tapped_holes(base, geometry, candidate, bearing_centers):
    """Tapped holes facing the support feet, drawn at the bolt diameter."""
    shank_radius, _, _ = mounting_bolt_geometry(geometry)
    thickness = mm(geometry["base_thickness"])
    for center_x in bearing_centers:
        for x, y in mounting_hole_positions(center_x, geometry, candidate):
            base = base.cut(Part.makeCylinder(
                shank_radius,
                thickness + 2.0,
                vector(x, y, -thickness - 1.0),
                vector(0.0, 0.0, 1.0),
            ))
    return base.removeSplitter()


def build_base(geometry, ranges, candidate, bearing_centers):
    shaft_x0, shaft_x1 = [mm(value) for value in ranges["shaft"]]
    margin = mm(geometry["base_margin"])
    width = mm(geometry["base_width"])
    thickness = mm(geometry["base_thickness"])
    x0 = shaft_x0 - margin
    length = shaft_x1 - shaft_x0 + 2.0 * margin
    family = candidate["base_family"]
    if family == "single_plate":
        plate = Part.makeBox(
            length,
            width,
            thickness,
            vector(x0, -width / 2.0, -thickness),
        )
        return cut_base_tapped_holes(plate, geometry, candidate, bearing_centers)
    if family == "twin_feet":
        rail_width = max(20.0, 0.18 * width)
        rail_offset = width / 2.0 - rail_width
        left_rail = Part.makeBox(
            length,
            rail_width,
            thickness,
            vector(x0, -rail_offset - rail_width / 2.0, -thickness),
        )
        right_rail = Part.makeBox(
            length,
            rail_width,
            thickness,
            vector(x0, rail_offset - rail_width / 2.0, -thickness),
        )
        cross_width = mm(geometry["support_foot_length"]) + 10.0
        base = left_rail.fuse(right_rail)
        for center_x in bearing_centers:
            cross_member = Part.makeBox(
                cross_width,
                width,
                thickness,
                vector(center_x - cross_width / 2.0, -width / 2.0, -thickness),
            )
            base = base.fuse(cross_member)
        return cut_base_tapped_holes(
            base.removeSplitter(), geometry, candidate, bearing_centers,
        )
    if family == "folded_sheet":
        # Press-brake part: a thin web with both long edges turned up, which is
        # what makes such a base usable at a thickness a plate would never use.
        web = Part.makeBox(
            length,
            width,
            thickness,
            vector(x0, -width / 2.0, -thickness),
        )
        # The flange stops short of the housing, so it stiffens the web without
        # reaching the crown that overhangs it.
        flange_height = min(
            5.0 * thickness,
            max(mm(geometry["axis_height"]) -
                mm(geometry["support_outer_diameter"]) / 2.0 - 3.0, 2.0 * thickness),
        )
        for sign in (-1.0, 1.0):
            # The fold is on the edge itself, so the flange rises outside the
            # footprint the supports bolt onto.
            edge = width / 2.0 - thickness if sign > 0 else -width / 2.0
            flange = Part.makeBox(
                length,
                thickness,
                flange_height + thickness,
                vector(x0, edge, -thickness),
            )
            web = web.fuse(flange)
        return cut_base_tapped_holes(
            web.removeSplitter(), geometry, candidate, bearing_centers,
        )
    raise RuntimeError(f"Unsupported CAD base family: {family}")


# ISO fits actually cut into the geometry, as diametral deviations in mm. The
# inner ring is pressed on the shaft because the load rotates relative to it,
# the outer ring is a transition fit so it can slide, and the key is a driven
# fit in the hub. The gate below checks these overlaps instead of forbidding
# them, so a declared fit is not confused with a modelling mistake.
SHAFT_SEAT_INTERFERENCE = 0.012      # inner ring on shaft, k6
HOUSING_BORE_CLEARANCE = 0.020       # outer ring in housing, H7
HUB_KEYWAY_INTERFERENCE = 0.015      # key in hub keyway, P9
SHAFT_KEYWAY_INTERFERENCE = 0.010    # key in shaft keyway, N9

INTERFERENCE_TOLERANCE_MM3 = 1.0e-3
CONTACT_TOLERANCE_MM = 1.0e-4


def declared_fits(geometry, pulley, ranges, candidate):
    """Pairs whose overlap is a fit, with the volume the fit is worth."""
    seat_length = mm(geometry["bearing_width"])
    ring_diameter = mm(geometry["bearing_diameter"])
    ring_volume = math.pi * ring_diameter * seat_length * SHAFT_SEAT_INTERFERENCE / 2.0
    fits = {
        ("BearingA", "Shaft"): ring_volume,
        ("BearingB", "Shaft"): ring_volume,
    }
    if candidate["torque_interface"] == "parallel_key":
        x0, x1 = [mm(value) for value in ranges["pulley"]]
        _, height, shaft_depth, hub_depth = key_section(mm(pulley["bore"]))
        fits[("Key", "Pulley")] = (x1 - x0) * hub_depth * HUB_KEYWAY_INTERFERENCE
        fits[("Key", "Shaft")] = (x1 - x0) * shaft_depth * SHAFT_KEYWAY_INTERFERENCE
    return fits


def interference_report(objects, fits):
    """Overlap between two solids: zero, unless a fit is declared for the pair."""
    clashes = []
    for first, second in itertools.combinations(objects, 2):
        volume = first.Shape.common(second.Shape).Volume
        expected = fits.get((first.Name, second.Name),
                            fits.get((second.Name, first.Name)))
        if expected is not None:
            # A declared fit has to be present and of the right magnitude.
            if 0.25 * expected <= volume <= 4.0 * expected:
                continue
            clashes.append({
                "first": first.Name,
                "second": second.Name,
                "volume_mm3": round(volume, 4),
                "expected_fit_mm3": round(expected, 4),
            })
        elif volume > INTERFERENCE_TOLERANCE_MM3:
            clashes.append({
                "first": first.Name,
                "second": second.Name,
                "volume_mm3": round(volume, 4),
            })
    return clashes


def required_contacts(candidate):
    """Pairs that carry the assembly loads and must therefore actually touch."""
    locating = "BearingA" if candidate["locating_bearing"] == "A" else "BearingB"
    contacts = [
        ("Pulley", "Shaft"),
        ("BearingA", "Shaft"),
        ("BearingB", "Shaft"),
        ("SupportA", "Base"),
        ("SupportB", "Base"),
    ]
    if candidate.get("shaft_architecture") == "overhung":
        # Both bearings sit together and the pulley hangs beyond them, so the
        # spacer separates the two rings and the nut clamps the pulley.
        contacts.extend([("Spacer", "BearingA"), ("Spacer", "BearingB")])
        if candidate["axial_retention"] in ("locknut", "circlip"):
            contacts.append(("Washer", "Pulley"))
    else:
        contacts.append(("Spacer", "Pulley"))
    contacts += [
        ("HousingCirclip", locating),
        ("ShaftCirclip", "Shaft"),
        ("ShaftCirclip", "BearingA" if candidate["retention_side"] == "right"
         else "BearingB"),
    ]
    if (candidate["torque_interface"] == "parallel_key" and
            candidate.get("shaft_architecture") != "overhung"):
        contacts.append(("Key", "Spacer"))
    if candidate["axial_retention"] == "locknut":
        contacts.extend([("Nut", "Shaft"), ("Nut", "Washer")])
    if candidate["axial_retention"] == "circlip":
        contacts.extend([("RetentionRing", "Shaft"), ("RetentionRing", "Washer")])
    if candidate["axial_retention"] == "end_plate":
        contacts.extend([
            ("EndScrew", "Shaft"),
            ("EndScrew", "EndPlate"),
            ("EndPlate", "RetentionSleeve"),
            ("RetentionSleeve", "Pulley"
             if candidate.get("shaft_architecture") == "overhung"
             else ("BearingA" if candidate["locating_bearing"] == "A"
                   else "BearingB")),
        ])
    if candidate["torque_interface"] == "parallel_key":
        contacts.extend([("Key", "Shaft"), ("Key", "Pulley")])
    contacts.extend([("Bolt1", "Base"), ("Bolt1", "SupportA")])
    return contacts


def contact_report(objects, candidate):
    by_name = {obj.Name: obj for obj in objects}
    open_joints = []
    for first, second in required_contacts(candidate):
        if first not in by_name or second not in by_name:
            open_joints.append({"first": first, "second": second, "gap_mm": None})
            continue
        gap = by_name[first].Shape.distToShape(by_name[second].Shape)[0]
        if gap > CONTACT_TOLERANCE_MM:
            open_joints.append({
                "first": first,
                "second": second,
                "gap_mm": round(gap, 4),
            })
    return open_joints


def check_assembly(objects, candidate, fits):
    clashes = interference_report(objects, fits)
    if clashes:
        details = ", ".join(
            f"{clash['first']}/{clash['second']}={clash['volume_mm3']} mm3"
            for clash in clashes
        )
        raise RuntimeError(f"The generated assembly interpenetrates: {details}.")
    open_joints = contact_report(objects, candidate)
    if open_joints:
        details = ", ".join(
            f"{joint['first']}/{joint['second']}={joint['gap_mm']} mm"
            for joint in open_joints
        )
        raise RuntimeError(f"The generated assembly has open load paths: {details}.")
    return {"interferences": clashes, "open_contacts": open_joints}


def export_part_volumes(path, objects):
    """Volume of every solid, so the analysis can weigh the parts it did not mesh.

    The finite element model meshes the shaft alone and represents the housings
    by their stiffness, which leaves them without inertia. Their volume is known
    here exactly, since the solids were just built, so it is written out rather
    than estimated again on the analysis side from the same dimensions.
    """
    lines = ["# Volumes of the generated solids, in cubic millimetres.",
             "[volumes_mm3]"]
    for solid in objects:
        lines.append(f'{solid.Name} = {solid.Shape.Volume:.6f}')
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def export_manifest(path, config, files, objects, checks):
    manifest = {
        "candidate": config["candidate"],
        "units": {"cad": "mm", "analysis": "m"},
        "files": files,
        "analysis_regions_m": config["ranges_m"],
        "objects": [obj.Name for obj in objects],
        "pulley_generated": True,
        "assembly_checks": checks,
    }
    path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")


def screen_direction(direction, model_direction):
    """Image of a model direction in the SVG frame of the TechDraw fragment."""
    probe = Part.makeLine(
        vector(0.0, 0.0, 0.0),
        vector(*model_direction).multiply(100.0),
    )
    points = []
    for group in TechDraw.project(probe, direction):
        if group is None:
            continue
        edges = group.Edges if hasattr(group, "Edges") else group
        for edge in edges:
            points.extend((vertex.X, vertex.Y) for vertex in edge.Vertexes)
    if len(points) < 2:
        raise RuntimeError("TechDraw could not project the reference direction.")
    start, end = points[0], points[-1]
    # The TechDraw SVG fragment is emitted with transform="scale(1, -1)".
    return (end[0] - start[0], -(end[1] - start[1]))


def rotate_point(point, angle):
    cosine, sine = math.cos(angle), math.sin(angle)
    return (
        point[0] * cosine - point[1] * sine,
        point[0] * sine + point[1] * cosine,
    )


def preview_rotation(direction):
    """Angle drawing the machine vertical axis upwards, as in a standard view."""
    machine_up = screen_direction(direction, (0.0, 0.0, 1.0))
    # SVG y points downwards, so the model +z axis must end up along (0, -1).
    return -0.5 * math.pi - math.atan2(machine_up[1], machine_up[0])


def visible_projected_edges(compound, direction):
    """Visible edges of the projection: sharp, smooth, sewn, outline and isoparam.

    TechDraw.projectToSVG only emits the silhouettes, so internal features such
    as the keyway or the bolt holes never reach the drawing. The edges are taken
    from projectEx and stroked here instead.
    """
    groups = TechDraw.projectEx(compound, direction)
    edges = []
    for group in groups[:5]:
        if group is None:
            continue
        edges.extend(group.Edges if hasattr(group, "Edges") else group)
    return edges


def edges_to_svg_paths(edges, deflection):
    """Flatten the projected edges, already flipped into the SVG y-down frame."""
    paths = []
    for edge in edges:
        try:
            points = edge.discretize(Deflection=deflection)
        except Exception:
            continue
        if len(points) < 2:
            continue
        drawn = " L ".join(f"{point.x:.4f} {-point.y:.4f}" for point in points)
        paths.append(f'<path d="M {drawn}"/>')
    return "\n".join(paths)


# Where a part seats and the line it travels along to get there. The origin is a
# point on the datum the part mounts to -- the shaft axis for everything carried
# on the shaft, the top face of the frame for what bolts to it -- and the
# direction is the way the part is offered up. Both are written into the document
# as a local coordinate system, one per part, so the assembly is described by
# things a reader can select and measure rather than by numbers buried in a
# script. The exploded view is then nothing more than a slide along each Z.
#
# The shaft is the datum and does not move. What is threaded onto it leaves by
# the end it can clear: the pulley cannot pass the collar, so it and everything
# behind it come off the retention end, while the far bearing and its ring come
# off the free end. The housings lift off the bearings they close on, the key
# rises out of its slot, and the frame drops away underneath.
ASSEMBLY_AXES = {
    "Shaft": ((0.0, 0.0, 0.0), 0),
    "BearingA": ((-1.0, 0.0, 0.0), 1),
    "SupportA": ((-1.0, 0.0, 0.0), 2),
    "ShaftCirclip": ((-1.0, 0.0, 0.0), 3),
    "Pulley": ((1.0, 0.0, 0.0), 1),
    "Spacer": ((1.0, 0.0, 0.0), 2),
    "BearingB": ((1.0, 0.0, 0.0), 3),
    "SupportB": ((1.0, 0.0, 0.0), 4),
    "HousingCirclip": ((1.0, 0.0, 0.0), 5),
    "Washer": ((1.0, 0.0, 0.0), 6),
    "Nut": ((1.0, 0.0, 0.0), 7),
    "RetentionRing": ((1.0, 0.0, 0.0), 5),
    "RetentionSleeve": ((1.0, 0.0, 0.0), 6),
    "EndPlate": ((1.0, 0.0, 0.0), 7),
    "EndScrew": ((1.0, 0.0, 0.0), 8),
    "Key": ((0.0, 0.0, 1.0), 1),
    "Base": ((0.0, 0.0, -1.0), 1),
}


def assembly_axis(name):
    """Direction a part is fitted along, and its place in the sequence.

    An unknown part is lifted clear rather than left sitting inside the assembly,
    so a family added to the grammar produces a readable drawing before anyone
    remembers to name its axis here.
    """
    if name.startswith("Bolt"):
        # Out through the top, head first: the head sits on the housing foot and
        # the shank runs down into the tapped frame, so nothing is driven in from
        # underneath. Same rank as the key, which sits between them along the
        # shaft and cannot foul them; queueing them behind it only made the
        # drawing thirty millimetres taller for nothing.
        return (0.0, 0.0, 1.0), 2
    return ASSEMBLY_AXES.get(name, ((0.0, 0.0, 1.0), 9))


def build_datums(document, objects, axis_height):
    """A local coordinate system per part, at its seat, Z along its fitting axis.

    Written into the document rather than kept in this script: they are what an
    assembly is, they can be selected and measured in FreeCAD, and the exploded
    view is derived from them instead of restating them. Parts carried on the
    shaft take their origin on the shaft axis at their own station; what bolts to
    the frame takes it on the top face of the frame under itself.
    """
    datums = []
    for solid in objects:
        direction, rank = assembly_axis(solid.Name)
        centre = solid.Shape.BoundBox.Center
        # What bolts to the frame seats on its top face; everything else seats on
        # the shaft axis, at its own station along it.
        on_frame = solid.Name == "Base" or solid.Name.startswith("Bolt")
        seat = (vector(centre.x, centre.y, 0.0) if on_frame
                else vector(centre.x, 0.0, axis_height))
        system = document.addObject("App::LocalCoordinateSystem", solid.Name + "Datum")
        system.Label = f"Repere {solid.Label}"
        system.Placement = App.Placement(
            seat,
            App.Rotation(App.Vector(0.0, 0.0, 1.0), App.Vector(*direction))
            if any(direction) else App.Rotation(),
        )
        system.Visibility = False
        datums.append(system)
    return datums


def reach_along(shape, direction):
    """How far a shape extends along a direction, as a first and a last value."""
    box = shape.BoundBox
    values = [x * direction[0] + y * direction[1] + z * direction[2]
              for x in (box.XMin, box.XMax)
              for y in (box.YMin, box.YMax)
              for z in (box.ZMin, box.ZMax)]
    return min(values), max(values)


def exploded_shapes(objects, geometry, pulley, ranges):
    """Every solid slid along its own datum Z, one queue per direction.

    Spaced by a constant *clear gap* and not a constant step: a constant step is
    what reads as uneven, because a three millimetre washer and a forty
    millimetre pulley then leave wildly different holes around them. Parts are
    laid out in fitting order, so the one that goes on first stays nearest the
    shaft and a reader walking in from the outside walks the assembly sequence.

    Almost everything travels along the shaft, including the housings, which is
    what makes the drawing a single line rather than a heap: only the key, which
    lifts out of its slot, and the frame and its bolts, which drop away
    underneath, leave that line. Nothing is nudged afterwards to clear anything
    else on the sheet -- a pass like that was tried and it drove the far parts out
    to seven hundred millimetres, because two rectangles can overlap on paper
    while the parts inside them are perfectly legible.
    """
    datum = next(solid for solid in objects if solid.Name == "Shaft")
    gap = 0.15 * datum.Shape.BoundBox.XLength

    queues = {}
    for solid in objects:
        direction, rank = assembly_axis(solid.Name)
        if rank:
            queues.setdefault(direction, {}).setdefault(rank, []).append(solid)

    travel = {}
    for direction, ranked in queues.items():
        frontier = reach_along(datum.Shape, direction)[1]
        for rank in sorted(ranked):
            edge = frontier
            for solid in ranked[rank]:
                first, last = reach_along(solid.Shape, direction)
                shift = max(frontier + gap - first, 0.0)
                travel[solid.Name] = shift
                edge = max(edge, last + shift)
            frontier = edge

    return [
        solid.Shape.translated(vector(*(
            travel.get(solid.Name, 0.0) * component
            for component in assembly_axis(solid.Name)[0]
        )))
        for solid in objects
    ]

def save_preview(objects, path, shapes = None):
    compound = Part.makeCompound(
        [obj.Shape for obj in objects] if shapes is None else shapes
    )
    direction = vector(*PREVIEW_DIRECTION)
    projected_edges = visible_projected_edges(compound, direction)
    if not projected_edges:
        raise RuntimeError("TechDraw produced an empty assembly projection.")
    bounds = Part.makeCompound(projected_edges).BoundBox
    angle = preview_rotation(direction)
    # The fragment is flipped by TechDraw and then rotated by the enclosing group,
    # so the view box is measured on the corners that the browser really draws.
    corners = [
        rotate_point((x, y), angle)
        for x in (bounds.XMin, bounds.XMax)
        for y in (-bounds.YMax, -bounds.YMin)
    ]
    drawn_x = [corner[0] for corner in corners]
    drawn_y = [corner[1] for corner in corners]
    drawn_width = max(drawn_x) - min(drawn_x)
    drawn_height = max(drawn_y) - min(drawn_y)
    padding = 0.06 * max(drawn_width, drawn_height, 1.0)
    view_x = min(drawn_x) - padding
    view_y = min(drawn_y) - padding
    view_width = drawn_width + 2.0 * padding
    view_height = drawn_height + 2.0 * padding
    # The canvas keeps the aspect ratio of the drawing so nothing is letterboxed.
    canvas_width = 1400.0
    canvas_height = canvas_width * view_height / view_width
    fragment = edges_to_svg_paths(projected_edges, deflection = 0.02)
    svg = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{canvas_width:.0f}" '
        f'height="{canvas_height:.0f}" '
        f'viewBox="{view_x} {view_y} {view_width} {view_height}" '
        'preserveAspectRatio="xMidYMid meet">\n'
        f'<rect x="{view_x}" y="{view_y}" width="{view_width}" '
        f'height="{view_height}" fill="#f7f9fa"/>\n'
        f'<g transform="rotate({math.degrees(angle)})" fill="none" '
        'stroke="#263238" stroke-width="0.55" stroke-linecap="round" '
        'stroke-linejoin="round">\n'
        f'{fragment}\n'
        '</g>\n'
        '</svg>\n'
    )
    path.write_text(svg, encoding="utf-8")
    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError(f"FreeCAD did not render the preview image: {path}")


def main():
    config_path = config_argument()
    config = load_config(config_path)
    candidate = config["candidate"]
    candidate_id = candidate["id"]
    geometry = config["geometry_m"]
    pulley = config["pulley_interface_m"]
    ranges = config["ranges_m"]
    output_dir = Path(config["paths"]["output_dir"]).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    axis_height = mm(geometry["axis_height"])
    bearing_a_range = [mm(value) for value in ranges["bearing_a"]]
    bearing_b_range = [mm(value) for value in ranges["bearing_b"]]
    bearing_a_center = sum(bearing_a_range) / 2.0
    bearing_b_center = sum(bearing_b_range) / 2.0

    document = App.newDocument(candidate_id)
    shaft = add_feature(
        document, "Shaft", "Arbre étagé",
        build_shaft(geometry, pulley, ranges, candidate, axis_height),
        (0.72, 0.74, 0.76),
    )
    pulley_feature = add_feature(
        document, "Pulley", f"Poulie à {int(pulley['groove_count'])} gorges",
        build_pulley(pulley, ranges, candidate, axis_height),
        (0.18, 0.30, 0.42),
    )
    bearings = [
        add_feature(
            document, "BearingA", "Roulement A",
            build_bearing(bearing_a_center, geometry, axis_height),
            (0.78, 0.68, 0.34),
        ),
        add_feature(
            document, "BearingB", "Roulement B",
            build_bearing(bearing_b_center, geometry, axis_height),
            (0.78, 0.68, 0.34),
        ),
    ]
    # The locating bearing is blocked in its housing; the floating one must slide.
    locating_is_a = candidate["locating_bearing"] == "A"
    supports = [
        add_feature(
            document, "SupportA", "Palier A (fixe)" if locating_is_a
            else "Palier A (libre)",
            build_support(
                bearing_a_center, geometry, candidate, axis_height, locating_is_a,
                1.0, ranges["pulley"], bearing_b_center,
            ),
            (0.31, 0.43, 0.51),
        ),
        add_feature(
            document, "SupportB", "Palier B (fixe)" if not locating_is_a
            else "Palier B (libre)",
            build_support(
                bearing_b_center, geometry, candidate, axis_height,
                not locating_is_a, -1.0, ranges["pulley"], bearing_a_center,
            ),
            (0.31, 0.43, 0.51),
        ),
    ]
    housing_circlip = add_feature(
        document, "HousingCirclip", "Circlip de bague extérieure",
        build_circlip(
            bearing_a_center if locating_is_a else bearing_b_center,
            geometry,
            axis_height,
            1.0 if locating_is_a else -1.0,
        ),
        (0.55, 0.57, 0.60),
    )
    shaft_circlip = add_feature(
        document, "ShaftCirclip", "Circlip de bague intérieure",
        build_shaft_circlip(geometry, ranges, candidate, axis_height),
        (0.55, 0.57, 0.60),
    )
    spacer = add_feature(
        document, "Spacer", "Entretoise",
        build_spacer(geometry, pulley, ranges, axis_height),
        (0.42, 0.55, 0.48),
    )
    base = add_feature(
        document, "Base", "Bâti",
        build_base(geometry, ranges, candidate, (bearing_a_center, bearing_b_center)),
        (0.36, 0.38, 0.40),
    )
    retention = [
        add_feature(document, name, label, shape, (0.48, 0.50, 0.52))
        for name, label, shape in build_retention(geometry, pulley, ranges, candidate, axis_height)
    ]
    transmission = []
    if candidate["torque_interface"] == "parallel_key":
        transmission.append(add_feature(
            document, "Key", "Clavette parallèle",
            build_key(pulley, ranges, axis_height),
            (0.70, 0.47, 0.20),
        ))

    bolts = []
    for center_x in (bearing_a_center, bearing_b_center):
        for x, y in mounting_hole_positions(center_x, geometry, candidate):
            index = len(bolts) + 1
            bolts.append(add_feature(
                document, f"Bolt{index}", f"Vis de fixation {index}",
                build_mounting_bolt(x, y, geometry, candidate, axis_height),
                (0.48, 0.50, 0.52),
            ))

    document.recompute()
    objects = ([base] + supports + bearings +
               [shaft, pulley_feature, spacer, housing_circlip, shaft_circlip] +
               retention + transmission + bolts)
    # Group the solids so the document holds an assembly rather than seventeen
    # loose bodies. The container carries no placement of its own: every part is
    # already built where it belongs, and a transform here would move the model
    # away from the coordinates the analysis and the drawings are written in.
    container = document.addObject("App::Part", "Assembly")
    container.Label = candidate_id
    container.Group = objects
    document.recompute()
    checks = check_assembly(
        objects, candidate, declared_fits(geometry, pulley, ranges, candidate),
    )
    fcstd_path = output_dir / f"{candidate_id}.FCStd"
    assembly_step = output_dir / f"{candidate_id}_assembly.step"
    shaft_step = output_dir / f"{candidate_id}_shaft.step"
    preview_path = output_dir / f"{candidate_id}_freecad.svg"
    manifest_path = output_dir / f"{candidate_id}_manifest.json"
    volumes_path = output_dir / f"{candidate_id}_volumes.toml"

    # The exploded state is kept in the document and not only rendered, because
    # the sheet that shows it has to be able to point at the parts. Copies rather
    # than moved originals, so both states live side by side and the assembled
    # sheets stay assembled. Only when the candidate was asked for by name: a
    # sweep of thousands has no use for a second set of solids.
    exploded = None
    if os.environ.get("HOMOLIB_ASSEMBLY_EXPLODED"):
        container.Group = objects + build_datums(document, objects, axis_height)
        document.recompute()
        exploded = document.addObject("App::Part", "Exploded")
        exploded.Label = f"{candidate_id} exploded"
        copies = []
        for solid, shape in zip(
                objects, exploded_shapes(objects, geometry, pulley, ranges)):
            copy = document.addObject("Part::Feature", f"{solid.Name}Apart")
            copy.Label = solid.Label
            copy.Shape = shape
            copies.append(copy)
        exploded.Group = copies
        exploded.Visibility = False
        document.recompute()

    document.saveAs(str(fcstd_path))
    # Import.export writes the product tree: a root and one named component per
    # part, tied together by NEXT_ASSEMBLY_USAGE_OCCURRENCE. Part.export puts the
    # same solids into a single anonymous product, which is why the file opened
    # as a heap of bodies with no names and nothing to pick.
    Import.export(objects, str(assembly_step))
    Import.export([shaft], str(shaft_step))
    save_preview(objects, preview_path)
    # The exploded drawing is only worth its render time when someone asks for a
    # particular candidate, so a sweep of thousands does not pay for it.
    if exploded is not None:
        save_preview(
            objects,
            output_dir / f"{candidate_id}_exploded.svg",
            [copy.Shape for copy in exploded.Group],
        )
    export_part_volumes(volumes_path, objects)
    export_manifest(
        manifest_path,
        config,
        {
            "fcstd": str(fcstd_path),
            "assembly_step": str(assembly_step),
            "shaft_step": str(shaft_step),
            "preview": str(preview_path),
            "volumes": str(volumes_path),
        },
        objects,
        checks,
    )
    App.closeDocument(candidate_id)
    print(f"[FreeCAD] generated {candidate_id} in {output_dir}")


def invoked_as_freecad_script():
    """True only when this file, rather than an importer, is the CLI script."""
    source = Path(__file__).resolve()
    for argument in sys.argv[1:]:
        try:
            candidate = Path(argument)
            if candidate.suffix.lower() == ".py" and candidate.resolve() == source:
                return True
        except (OSError, ValueError):
            continue
    return __name__ == "__main__"


# FreeCADCmd imports a script under its filename instead of ``__main__``.  The
# argv check preserves direct CLI execution while keeping this generator safe to
# import from the shaft-only updater.
if invoked_as_freecad_script():
    try:
        main()
    except Exception as error:
        sys.stderr.write(f"[FreeCAD] ERROR: {error}\n")
        sys.stderr.flush()
        sys.exit(1)
