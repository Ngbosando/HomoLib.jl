"""Drawings for a candidate, as TechDraw pages inside its own FreeCAD document.

Nothing here draws a line. The page, the ISO sheet, the projection, the cut and
its hatching, the dimensions and the title block are TechDraw objects, so what
comes out opens in FreeCAD and can be moved, re-dimensioned and printed, rather
than being a picture of a drawing. The document is saved with the pages in it;
the DXF is a portable copy of the same thing.

Two sheets. The first is the shaft, the one part of this assembly that has to be
made: everything else is a catalogue number. The second is the section through
the whole structure, which is what shows that the stack the shaft carries closes.

What is worth automating is not the projection, which FreeCAD does better than any
script, but the choice of what to dimension. The stations are read off the solid
and the functional spans off the candidate, so the drawing cannot drift from the
model; the datum, the grouping and the fits come from what each surface is for,
which no geometry kernel can infer.
"""

import io
import math
import os
import re
import sys
import tomllib
from pathlib import Path

import FreeCAD as App
import Part
import TechDraw


# A part fits on a small sheet and is read at arm's length; the documents that
# describe the whole machine carry seventeen items and have to stay legible at
# full size, which no A4 will do. So the format is a property of the sheet and
# not of the set.
SHEETS = {
    "part": ("ISO", "A3_Landscape_ISO5457_advanced.svg"),
    "assembly_section": ("ISO", "A3_Landscape_ISO5457_advanced.svg"),
    "assembly": ("ISO", "A2_Landscape_ISO5457_advanced.svg"),
}
STEEL_DENSITY = 7.85e-6                     # kg per cubic millimetre
STANDARD_SCALES = (2.0, 1.0, 0.5, 0.4, 0.2, 0.1)
# A bearing seat carries a rotating load on its inner ring, so it is an
# interference fit. The pulley has to slide over its key and is then clamped by
# the nut, so it is a slip fit. The keyway width is the normal fit of DIN 6885.
BEARING_SEAT_FIT = "k6"
PULLEY_SEAT_FIT = "h6"
KEYWAY_WIDTH_FIT = "N9"
# Medium class for an external thread that takes a steel nut, which is what a
# locknut on a shaft end is. A thread with no class on the drawing cannot be
# gauged and cannot be bought to.
THREAD_CLASS = "6g"
# Written out rather than typed into each string: the sheet is read in French and
# the multiplication sign of a chamfer is not the letter x.
DEG_SIGN = "×"
DEGREE = "°"
# Height of the text a leader carries. The dimension text of these templates is
# about this size, and a callout smaller than the dimensions beside it reads as a
# footnote to them rather than as the specification it is.
NOTE_TEXT_SIZE = 3.5
# Room a dimension figure needs on paper, in millimetres. Two values written
# closer than this along one line land on each other; this sheet had five such
# pairs and not one of them showed until the check began measuring dimension
# text as well as notes.
FIGURE_ROOM = 17.0


def free_row(placed, station, room):
    """Which line a value goes on, so it lands beside its neighbour and not on it.

    Two lines, and the first that has room wins. Alternating strictly instead
    works only while the crowding comes in pairs: a stack whose middle is three
    short links running together sends the third back onto the first, which is
    how a shaft retained at its left end still had five figures over each other
    after the simple rule went in.
    """
    for row in (0, 1):
        if placed[row] is None or abs(station - placed[row]) >= room:
            placed[row] = station
            return row
    row = 0 if abs(station - placed[0]) >= abs(station - placed[1]) else 1
    placed[row] = station
    return row
# Room around the balloons of the exploded view, in millimetres of paper. A
# reader has to be able to tell which part an arrow lands on without following it
# with a finger, and that is a question of how much white there is between one
# arrow and the next, not of how big the drawing is.
BALLOON_PITCH = 24.0
BALLOON_STANDOFF = 38.0
BALLOON_LANE = 20.0
# Parts left uncut in the assembly section. A shaft, a key, a rolling element and
# a fastener are never hatched along their length: the hatching would bury the
# very stack the section is drawn to show.
UNCUT_IN_SECTION = ("Shaft", "Key", "Nut", "Washer", "Spacer",
                    "ShaftCirclip", "HousingCirclip", "BearingA", "BearingB")


def template_file(sheet):
    """Path of one of the ISO sheets FreeCAD ships, which sit in a subdirectory."""
    path = os.path.join(App.getResourceDir(), "Mod", "TechDraw", "Templates",
                        *SHEETS[sheet])
    if not os.path.isfile(path):
        raise RuntimeError("Drawing template missing: " + path)
    return path


def sheet_areas(sheet):
    """The frame of a format and the title block that eats into it.

    Read off the template rather than written down, because every ISO 5457 sheet
    FreeCAD ships is laid out the same way whatever its size: a 20 mm binding
    edge on the left and 10 mm elsewhere, and a title block 180 by 48 in the
    bottom right corner. Checked on A0 through A4, so a change of format needs no
    other edit.
    """
    header = io.open(template_file(sheet), encoding="utf-8").read(2048)
    width = float(re.search(r'width="([0-9.]+)mm"', header).group(1))
    height = float(re.search(r'height="([0-9.]+)mm"', header).group(1))
    return ((20.0, 10.0, width - 10.0, height - 10.0),
            (width - 190.0, 10.0, width - 10.0, 58.0))


def drawn_bounds(view):
    """What a view really occupies, in its own unscaled frame.

    The corners of the bounding box overstate it badly on anything that is not a
    box: on the exploded assembly they ask for a third more room than the drawing
    needs, which on a quantised scale costs a whole step. Asking the view what it
    projected costs one recompute and is exact.
    """
    edges = view.getVisibleEdges()
    if not edges:
        raise RuntimeError("The view %s projected nothing to measure." % view.Name)
    box = edges[0].BoundBox
    for edge in edges[1:]:
        box.add(edge.BoundBox)
    return box


def spread(positions, minimum):
    """Nudge ordered positions apart to a minimum spacing, keeping their order.

    A label wants to sit under the part it names, and two labels cannot share a
    place. Sweeping forward to open the crowded gaps and then sliding the whole
    run back by half of what it grew leaves every label as near its part as the
    spacing allows, instead of spreading them evenly and pointing them all
    sideways.
    """
    if not positions:
        return []
    placed = list(positions)
    for index in range(1, len(placed)):
        placed[index] = max(placed[index], placed[index - 1] + minimum)
    drift = (placed[-1] - positions[-1]) / 2.0
    return [value - drift for value in placed]


def fitting_scale(width, height, room_width, room_height):
    """Largest usual ratio at which a view fits the room allowed for it.

    Quantised rather than solved: a view at 1:1.37 is one nobody can take a
    length off by eye, and being able to is the point of a standard scale.
    """
    for scale in STANDARD_SCALES:
        if width * scale <= room_width and height * scale <= room_height:
            return scale
    return STANDARD_SCALES[-1]


def format_size(value):
    """A size without trailing zeros, because a drawing quotes 30 and not 30.000."""
    text = ("%.3f" % float(value)).rstrip("0").rstrip(".")
    return text if text else "0"


def decimal(value):
    """A number with the comma the rest of the sheet uses.

    TechDraw writes its own values with the separator of the locale; a literal
    callout has to match it or the same drawing reads two ways.
    """
    return format_size(value).replace(".", ",")


def machined(value):
    """A number to the precision it is machined to, and not to fewer figures.

    Two decimals, trailing zeros kept. A groove written as 22,6 is a groove held
    to a tenth; the same groove written as 22,60 is held to a hundredth, and the
    zero is the instruction. The general form drops trailing zeros, which is
    right for a nominal size and wrong for a toleranced one.
    """
    return ("%.2f" % value).replace(".", ",")


def scale_text(scale):
    """The ratio as a drawing writes it."""
    if abs(scale - 1.0) < 1.0e-9:
        return "1:1"
    if scale > 1.0:
        return "%s:1" % format_size(scale)
    return "1:%s" % format_size(1.0 / scale)


def sheet_point(areas, across, up):
    """A place on a sheet, as fractions of the room its frame leaves.

    Written this way so a layout is a property of the format and not of one size
    of paper: the band above the title block and the width inside the frame are
    what the views have to share, whatever template the sheet is on.
    """
    (left, _, right, top), block = areas
    return (left + across * (right - left), block[3] + up * (top - block[3]))


def sheet_room(areas, across, up):
    """A width and a height, as fractions of the same room."""
    (left, _, right, top), block = areas
    return (across * (right - left), up * (top - block[3]))


def turned_profile(shape):
    """Every outside cylinder of a turned part, merged and sorted along the axis.

    Read off the solid rather than rebuilt from the parameters, so a groove or a
    relief added to the generator reaches the drawing without anyone editing it.
    Faces of one diameter meeting end to end are joined, because a boolean leaves
    seams the drawing has no reason to show.
    """
    spans = {}
    for face in shape.Faces:
        if face.Surface.__class__.__name__ != "Cylinder":
            continue
        diameter = round(2.0 * face.Surface.Radius, 3)
        box = face.BoundBox
        spans.setdefault(diameter, []).append([box.XMin, box.XMax])
    profile = []
    for diameter, intervals in spans.items():
        intervals.sort()
        merged = [list(intervals[0])]
        for start, stop in intervals[1:]:
            if start <= merged[-1][1] + 1.0e-6:
                merged[-1][1] = max(merged[-1][1], stop)
            else:
                merged.append([start, stop])
        for start, stop in merged:
            profile.append((round(start, 3), round(stop, 3), diameter))
    profile.sort()
    return profile


def keyway_geometry(shape, axis_height, seat):
    """Floor of the key seat, if the part has one.

    The torque-interface seat says which planar face is the keyway; this avoids
    confusing it with unrelated planar faces elsewhere on a stepped shaft.
    """
    for face in shape.Faces:
        if face.Surface.__class__.__name__ != "Plane":
            continue
        if abs(face.normalAt(0.0, 0.0).z) < 0.99:
            continue
        box = face.BoundBox
        if box.ZMin <= axis_height + 1.0e-6:
            continue
        if not overlaps((box.XMin, box.XMax), seat):
            continue
        return {"start": round(box.XMin, 3), "stop": round(box.XMax, 3),
                "width": round(box.YLength, 3), "floor": round(box.ZMin, 3)}
    return None


def overlaps(span, window):
    """Whether a turned span shares length with a functional range."""
    return min(span[1], window[1]) - max(span[0], window[0]) > 1.0e-6


def diameter_at(profile, position):
    """Outside diameter of a turned profile at one station along the axis."""
    for start, stop, diameter in profile:
        if start - 1.0e-6 <= position <= stop + 1.0e-6:
            return diameter
    raise RuntimeError("The profile has no turned diameter at x = %.3f" % position)


def view_axes(direction, x_direction):
    """The two in-plane unit vectors of a view, in model space."""
    horizontal = App.Vector(*x_direction).normalize()
    return horizontal, App.Vector(*direction).normalize().cross(horizontal)


def half_space(shape, normal, origin):
    """The shape a section view actually projects: everything behind the plane.

    Built here as well because the centroid of the cut is what the view centres
    on, and it is not the centroid of the whole part. Reusing the uncut one
    happens to work for a symmetric shaft and silently shifts every dimension on
    anything else.
    """
    box = shape.BoundBox
    reach = box.DiagonalLength + 10.0
    keep = Part.makeBox(2.0 * reach, 2.0 * reach, 2.0 * reach,
                        App.Vector(-reach, -reach, -reach))
    keep.translate(App.Vector(*origin))
    keep.translate(App.Vector(*normal).normalize().multiply(-reach))
    return shape.common(keep)


def local_section_source(document, shape, station, name="ShaftSectionBSlice"):
    """A thin, real slice used as the source of a local TechDraw section.

    DrawViewSection normally projects everything behind its cutting plane.  On
    this stepped shaft that adds the Ø47 shoulder behind a section taken on the
    Ø40 key seat.  Intersecting the CAD solid with a narrow slab first leaves
    exactly the material present at B-B; TechDraw still performs the projection,
    cutting and hatching of that real auxiliary solid.
    """
    half = 0.30
    margin = 1.0
    box = shape.BoundBox
    slab = Part.makeBox(
        2.0 * half,
        box.YLength + 2.0 * margin,
        box.ZLength + 2.0 * margin,
        App.Vector(station - half, box.YMin - margin, box.ZMin - margin),
    )
    local = shape.common(slab).removeSplitter()
    if local.isNull() or not local.isValid() or len(local.Solids) != 1:
        raise RuntimeError("Invalid local B-B slice at x=%.3f" % station)
    source = document.addObject("Part::Feature", name)
    source.Shape = local
    source.addProperty("App::PropertyString", "DrawingOwner")
    source.DrawingOwner = "ShaftSheet"
    if source.ViewObject is not None:
        source.ViewObject.Visibility = False
    return source, local


def projector(shape, direction, x_direction):
    """Map a model point to the unscaled view coordinates of a view of `shape`.

    TechDraw centres a view on the centroid of what it projects, so a dimension
    placed from model coordinates has to carry the same shift. The centroid is
    asked of TechDraw rather than reproduced, because that is the number the view
    itself used.
    """
    centre = TechDraw.findCentroid(shape, App.Vector(*direction))
    horizontal, vertical = view_axes(direction, x_direction)

    def project(point):
        offset = App.Vector(*point).sub(centre)
        return App.Vector(offset.dot(horizontal), offset.dot(vertical), 0.0)

    return project


def new_sheet(document, name, sheet):
    """A page on the named format, with the room it leaves for views measured."""
    page = document.addObject("TechDraw::DrawPage", name)
    template = document.addObject("TechDraw::DrawSVGTemplate", name + "Template")
    template.Template = template_file(sheet)
    page.Template = template
    return page, template, sheet_areas(sheet)


def fill_title_block(template, fields):
    """Write what the template will accept into its editable texts.

    The ISO templates name their fields the same way, so an exact key is tried
    first; the fragment match behind it is what keeps the sheet from coming out
    blank on a template that names them differently. An entry with nowhere to go
    is dropped, because a missing line in a title block is a cosmetic loss and
    refusing to produce the drawing over it would not be.
    """
    texts = dict(template.EditableTexts)
    # The ISO template ships with a specimen name, department and revision filled
    # in. They read as real entries once the sheet is printed, so they are cleared
    # whether or not the caller has anything to put in their place.
    for placeholder in ("approval_person", "responsible_department", "revision_index"):
        if placeholder in texts:
            texts[placeholder] = "-"
    for name, value in fields.items():
        if name in texts:
            texts[name] = value
            continue
        for key in texts:
            if name.lower() in key.lower():
                texts[key] = value
                break
    template.EditableTexts = texts


def part_view(page, name, sources, position, scale, direction, x_direction):
    """A projection of one or more solids, placed on the sheet.

    `XDirection` is always set. Left to itself TechDraw builds the view
    coordinate system from the direction alone, which is degenerate when the
    direction is a principal axis, and the view then fails to project at all.
    """
    view = page.Document.addObject("TechDraw::DrawViewPart", name)
    page.addView(view)
    view.Source = list(sources)
    view.Direction = App.Vector(*direction)
    view.XDirection = App.Vector(*x_direction)
    view.ScaleType = "Custom"
    view.Scale = scale
    view.X, view.Y = position
    return view


def section_view(page, name, base, sources, position, scale, normal, origin,
                 x_direction, symbol, look="Aligned"):
    """A cut of the same solids, with the section line drawn on `base`."""
    view = page.Document.addObject("TechDraw::DrawViewSection", name)
    page.addView(view)
    view.BaseView = base
    view.Source = list(sources)
    view.SectionNormal = App.Vector(*normal)
    view.SectionOrigin = App.Vector(*origin)
    view.SectionDirection = look
    view.SectionSymbol = symbol
    view.XDirection = App.Vector(*x_direction)
    view.ScaleType = "Custom"
    view.Scale = scale
    view.X, view.Y = position
    return view


# TechDraw dimensions use scaled view coordinates for both their measured points
# and their placement.  X and Y are offsets in paper millimetres from the parent
# view: dividing them by the view scale shifts every figure towards the view
# centre at 2:1.  That error is invisible at 1:1, which is why all offsets below
# stay in paper millimetres and projected model coordinates are scaled once.


def length_dimension(view, project, start, end, offset, label=None, literal=False,
                     tolerance=None):
    """A length between two model points, read along the horizontal of the view.

    `tolerance` is a half tolerance in millimetres, put on the dimension itself.
    A length that closes a functional chain cannot be left to the general class
    in the title block: over part of the range that class is half again as loose
    as the chain was calculated with, and nothing on the sheet would say so.
    """
    first, second = project(start), project(end)
    dimension = TechDraw.makeDistanceDim(
        view, "DistanceX",
        App.Vector(first).multiply(view.Scale), App.Vector(second).multiply(view.Scale),
    )
    dimension.X = (first.x + second.x) / 2.0 * view.Scale
    dimension.Y = offset
    if tolerance is not None:
        dimension.EqualTolerance = True
        dimension.OverTolerance = tolerance
    if label is not None:
        dimension.FormatSpec = label
        dimension.Arbitrary = literal
    return dimension


def across_dimension(view, project, lower, upper, offset, label=None, literal=False,
                     text_offset=None):
    """A size taken across the axis: a diameter on a section, a keyway depth.

    `text_offset` lifts the value clear of the outline while the dimension line
    stays on the station it measures, which is what keeps a diameter legible on
    a part whose section is deeper than the text is tall.
    """
    first, second = project(lower), project(upper)
    dimension = TechDraw.makeDistanceDim(
        view, "DistanceY",
        App.Vector(first).multiply(view.Scale), App.Vector(second).multiply(view.Scale),
    )
    dimension.X = offset
    dimension.Y = ((first.y + second.y) / 2.0 * view.Scale
                   if text_offset is None else text_offset)
    if label is not None:
        dimension.FormatSpec = label
        dimension.Arbitrary = literal
    return dimension



def hatch_cut_surface(view, scale=0.5):
    """Hatch the cut face of a section with the usual diagonals.

    A geometric pattern rather than a fill keeps it native in the FCStd and in
    FreeCAD's PDF/SVG exporters.  FreeCAD's DXF page exporter may omit this
    pattern.  The pattern file has to be named as well as the pattern, since the
    property that selects
    a pattern by name is read against whichever file is currently loaded and is
    silently ignored when that is none.
    """
    view.FileGeomPattern = os.path.join(
        App.getResourceDir(), "Mod", "TechDraw", "PAT", "FCPAT.pat")
    view.NameGeomPattern = "Diagonal4"
    view.HatchScale = scale
    view.CutSurfaceDisplay = "PatHatch"
    return view


def turned_thread(outer, window, major):
    """The span carrying the thread, and the relief cut behind it.

    Three diameters share the range the candidate declares: the plain shaft in
    front of it, the relief groove, and the thread itself. Picking by overlap
    alone lands on the first, picking the smallest lands on the groove, and
    either way the callout and the root lines end up on a piece of shaft that has
    no thread on it. The thread is the one turned to the major diameter, and the
    groove is the smallest of what is left.
    """
    if window is None:
        return None, None
    candidates = [span for span in outer if overlaps(span, window)]
    if not candidates:
        return None, None
    thread = min(candidates, key=lambda span: abs(span[2] - major))
    rest = [span for span in candidates if span is not thread]
    relief = min(rest, key=lambda span: span[2]) if rest else None
    return thread, (relief if relief and relief[2] < thread[2] else None)


# ISO 4755, by pitch: the drop from the crest to the bottom of the groove, the
# width of the groove, and the fillet at its corners. Quoted on the drawing and
# not left to the reference alone, because the reference is a table the shop may
# not have and these three numbers are the whole of it.
THREAD_UNDERCUTS = {1.00: (1.6, 3.00, 0.6), 1.25: (2.0, 3.75, 0.6),
                    1.50: (2.4, 4.50, 0.8), 1.75: (2.6, 5.25, 1.0),
                    2.00: (3.0, 6.00, 1.0)}


def undercut_note(major, pitch):
    """Groove diameter, width and fillet, as three strings ready to print."""
    nearest = min(THREAD_UNDERCUTS, key=lambda value: abs(value - pitch))
    drop, width, fillet = THREAD_UNDERCUTS[nearest]
    return machined(major - drop), machined(width), machined(fillet)


def thread_detail(page, base, project, span, axis, root, seat, letter="C"):
    """An enlarged view of where the thread begins, so a shop can read it.

    At full size the crest and the root of an M29 stand eight tenths of a
    millimetre apart on the paper. Everything a thread needs is on the sheet at
    that size -- the designation, the length, the root lines -- and none of it can
    be seen, which is the same as not being there when the drawing goes out to be
    cut. Four times over gives three millimetres between the two lines and shows
    the shoulder the tool has to run out against.

    The root lines are drawn again on the detail: cosmetic edges belong to the
    view that owns them and are not inherited, so a detail of a thread drawn this
    way would otherwise show a plain turned step.
    """
    document = page.Document
    detail = document.addObject("TechDraw::DrawViewDetail", "ThreadDetail")
    page.addView(detail)
    detail.BaseView = base
    detail.Source = base.Source
    radius = 5.0
    station = project((span[0], 0.0, axis)).x
    detail.AnchorPoint = App.Vector(station, root / 2.0, 0.0)
    detail.Radius = radius
    detail.Reference = letter
    detail.ScaleType = "Custom"
    detail.Scale = 4.0
    detail.ShowHighlight = True
    detail.X, detail.Y = seat
    document.recompute()
    # Clipped to the window the detail shows. A detail trims the geometry it
    # projects but not the cosmetic edges laid on it, so the full length of the
    # thread would run off the view and across the sheet.
    window = (span[0] - (station - project((span[0], 0.0, axis)).x) - radius,
              span[0] + radius)
    first = max(span[0], window[0])
    last = min(span[1], window[1])
    # Only the side the detail is anchored on. The other root line lies a whole
    # diameter away, which at four times over is a hundred millimetres off the
    # view, and a cosmetic edge is not clipped to it.
    cosmetic_line(detail, (first, 0.0, axis + root / 2.0),
                  (last, 0.0, axis + root / 2.0), CONTINUOUS, weight=0.25)
    document.recompute()
    return detail


def diameter_label(span, ranges, thread):
    """What a turned span is called on the drawing, from what it is there to do.

    The value stays live: the fit and the symbol are appended to TechDraw's own
    measurement rather than replacing it, so a change in the model shows up on
    the sheet instead of being papered over by a literal string. The thread is the
    exception, since its callout is not the diameter that was modelled.
    """
    if thread is not None and span == thread:
        return None, True
    for window in (ranges["bearing_a"], ranges["bearing_b"]):
        if overlaps(span, window):
            return "⌀%.2w " + BEARING_SEAT_FIT, False
    if overlaps(span, ranges["pulley"]):
        return "⌀%.2w " + PULLEY_SEAT_FIT, False
    return "⌀%.2w", False


def shaft_sheet(document, shaft, candidate, ranges, sheet):
    """The shaft: an elevation, and a cut across the keyway.

    No longitudinal section. A cut along the axis shows how a stack fits together
    and belongs on the drawing of the assembly; on the drawing of one turned part
    it says nothing the outline and the hidden bore do not already say, and it
    costs the sheet a view. The bore is carried by hidden lines instead, and the
    one cut left is the cross section that dimensions the keyway.
    """
    axis = candidate["axis_height_mm"]
    shape = shaft.Shape
    profile = turned_profile(shape)
    bore = min(diameter for _, _, diameter in profile)
    outer = [span for span in profile if span[2] > bore + 1.0e-6]
    length = shape.BoundBox.XLength
    height = shape.BoundBox.ZLength
    keyway = keyway_geometry(shape, axis, tuple(ranges["pulley"]))
    bore_drawn = False
    thread_window = (tuple(ranges["thread"])
                     if candidate["axial_retention"] == "locknut" else None)
    thread, relief = turned_thread(outer, thread_window,
                                   candidate["thread_major_mm"])
    # Worked out here and not where the thread is drawn: the row of callouts
    # is built before that point and was picking up an empty string.
    thread_text = "" if thread is None else "M%s\u00d7%s-%s" % (
        format_size(candidate["thread_major_mm"]),
        decimal(candidate["thread_pitch_mm"]), THREAD_CLASS)
    groove = next((span for span in outer
                   if span[1] - span[0] < 3.0 and span[0] > 1.0e-6), None)

    page, template, areas = new_sheet(document, "ShaftSheet", "part")
    # Room for the part alone: the dimensions are placed outside it and are
    # allowed for by where the view sits, not by shrinking the drawing.
    scale = fitting_scale(length, height, *sheet_room(areas, 0.68, 0.40))
    # Seen from the far side, so that up on the paper is up on the part. Viewed
    # from the near one the vertical comes out inverted and the keyway, which is
    # cut in the top of the shaft, is drawn under it -- the same fault the cross
    # section carried, and the reason the slot looked missing: it was there, at
    # minus fourteen millimetres instead of plus.
    project = projector(shape, (0, 1, 0), (1, 0, 0))

    seat = sheet_point(areas, 0.50, 0.66)
    elevation = part_view(page, "ShaftElevation", [shaft], seat, scale,
                          (0, 1, 0), (1, 0, 0))
    document.recompute()
    # An axis, and nothing else thin. Hidden lines put three more lines down the
    # middle of a part that is already a stack of rectangles, and the bore they
    # were carrying is dimensioned where it reads as a circle, on the cut across
    # the keyway.
    cosmetic_line(elevation, (-0.05 * length, 0.0, axis),
                  (1.05 * length, 0.0, axis), CHAIN)

    # Dimension only the functional stack.  Reading every boolean edge from the
    # solid produced values such as 22.7, 1.3, 126.16 and 30.61: those are CAD
    # construction remnants, not the clean stations a machinist needs.
    faces = [ranges["shaft"][0], ranges["bearing_a"][0],
             ranges["bearing_a"][1], ranges["shoulder"][1],
             ranges["pulley"][1], ranges["spacer"][1],
             ranges["bearing_b"][1], ranges["shaft"][1]]
    row = -(height / 2.0) * scale - 30.0
    step = 14.0
    # The chain that has to close: every face the stack seats against, measured
    # link by link from the datum end. No figure of its own on any of them. A
    # half tolerance taken from the vocabulary is a number somebody chose, and
    # putting it on a drawing dresses a choice up as a requirement; the general
    # class in the title block covers the sizes, and what the shaft has to hold
    # is stated where it can be derived, in the frames below.
    # Staggered where the links are short. This stack has links of eight and
    # fifteen millimetres and a figure is about fifteen wide, so on one line the
    # values overlap. Every second crowded one drops to a line of its own, which
    # is what a draughtsman does by hand.
    crowded = FIGURE_ROOM / max(scale, 1.0e-6)
    placed = [None, None]
    for first, second in list(zip(faces, faces[1:]))[:-1]:
        middle = (first + second) / 2.0
        line = free_row(placed, middle, crowded)
        length_dimension(elevation, project, (first, 0.0, axis),
                         (second, 0.0, axis), row - line * step)
    length_dimension(elevation, project, (0.0, 0.0, axis), (length, 0.0, axis),
                     row - 2.0 * step)

    diameter_callouts(document, page, elevation, project, outer, ranges, thread,
                      relief, axis, scale, height, thread_text)
    if thread is not None:
        span = thread
        middle = (span[0] + span[1]) / 2.0
        major = candidate["thread_major_mm"]
        pitch = candidate["thread_pitch_mm"]
        # Simplified representation to ISO 6410: the crest is the outline and the
        # root is a thin continuous line, on both sides, over the threaded length
        # only. Without it the end of the shaft reads as a plain turned diameter.
        root = major - 1.0825 * pitch
        for side in (1.0, -1.0):
            cosmetic_line(elevation, (span[0], 0.0, axis + side * root / 2.0),
                          (span[1], 0.0, axis + side * root / 2.0),
                          CONTINUOUS, weight=0.25)
        # What the detail shows but cannot letter at this size, and what no view
        # of the thread can carry at all: the nut it is cut for. A thread on a
        # shaft end is not a size, it is a fit with a catalogue part, and a shop
        # that knows which part can check the work against it.
        undercut = undercut_note(major, pitch)
        annotation(page, "ThreadNotes",
                   (sheet_point(areas, 0.40, 0.17)[0], areas[1][3] + 4.0),
                   ["DETAIL C   4:1",
                    "Filetage  %s" % thread_text,
                    "Gorge de degagement ISO 4755",
                    "   d_g ⌀%s (0 / -0,2)   g_1 %s   r %s" % undercut,
                    "Ecrou %s + rondelle plane" % candidate["lock_nut"]],
                   size=3.2)

    if keyway is not None:
        station = (keyway["start"] + keyway["stop"]) / 2.0
        radius = diameter_at(outer, station) / 2.0
        top = axis + radius
        cosmetic_line(elevation,
                      (keyway["start"], 0.0, keyway["floor"]),
                      (keyway["stop"], 0.0, keyway["floor"]),
                      CONTINUOUS, weight=0.35)
        for end in (keyway["start"], keyway["stop"]):
            cosmetic_line(elevation, (end, 0.0, keyway["floor"]),
                          (end, 0.0, top), CONTINUOUS, weight=0.35)
        # Where the keyway begins and how long it runs. The section says how wide
        # and how deep it is and nothing said where: a shop could read every
        # figure on the sheet and still not know where to put the cutter. Taken
        # from the shoulder the seat is driven against, which is the face the
        # part is set against to mill it, and not from the free end.
        length_dimension(elevation, project,
                         (ranges["pulley"][0], 0.0, axis),
                         (keyway["start"], 0.0, axis),
                         (height / 2.0) * scale + 16.0)
        length_dimension(elevation, project,
                         (keyway["start"], 0.0, axis),
                         (keyway["stop"], 0.0, axis),
                         (height / 2.0) * scale + 29.0)
        outline = drawn_bounds(elevation)
        beside = (float(elevation.X) + outline.XMax + radius * scale + 26.0,
                  float(elevation.Y))
        across = section_view(page, "ShaftSectionB", elevation, [shaft],
                              beside, scale, (1, 0, 0),
                              (station, 0.0, axis), (0, -1, 0), "B", look="Right")
        document.recompute()
        hatch_cut_surface(across, scale=1.25)
        document.recompute()
        side = projector(half_space(shape, (1, 0, 0), (station, 0.0, axis)),
                         (1, 0, 0), (0, 1, 0))
        # The modelled keyway sits a hundredth under its nominal, which is the
        # interference the fit needs and not a size anyone machines to, so the
        # width is called out from the DIN series instead of measured.
        length_dimension(across, side, (station, -keyway["width"] / 2.0, keyway["floor"]),
                         (station, keyway["width"] / 2.0, keyway["floor"]),
                         -(radius * scale + 27.0),
                         "%s %s" % (format_size(round(keyway["width"])), KEYWAY_WIDTH_FIT),
                         literal=True)
        length_dimension(across, side, (station, -bore / 2.0, axis),
                         (station, bore / 2.0, axis), -(radius * scale + 14.0),
                         "⌀%.2w")
        # The seat itself is not repeated here. It is already called out with its
        # fit in the row of diameters on the elevation, and a size given twice is
        # a drawing that can be made to contradict itself by one edit. What the
        # section is for is the keyway, whose depth is measured over the shaft
        # and so needs no diameter of its own beside it.
        depth = top - keyway["floor"]
        across_dimension(across, side, (station, 0.0, keyway["floor"]),
                         (station, 0.0, top), radius * scale + 13.0,
                         format_size(depth), literal=True)
        # The corner radius, which no view at this scale can show and no shop
        # should have to guess. Taken from the width of the key, as DIN 6885
        # states it, and given as the range the standard allows.
        largest, smallest = keyway_radius(round(keyway["width"]))
        # Straight up out of the cut, and not off to the side. The section sits
        # low on the sheet and over the width of the title block, so a note
        # placed away from it has nowhere to land that is not either the block
        # itself or the empty corner above it, where it reads as belonging to
        # nothing. The band over the section is clear all the way to the
        # elevation, and a short leader there keeps the radius on its corner.
        control_frame(document, page, across, side, "KeywayRadius",
                      (station, keyway["width"] / 2.0, keyway["floor"]),
                      (-6.0, 18.0),
                      ("R%s max  R%s min" % (decimal(largest), decimal(smallest)),),
                      framed=False, areas=areas)
        bore_drawn = True
    if not bore_drawn:
        # Nothing else carries the bore, so it goes on the free end of the long
        # cut, which is the one station with no diameter on it.
        station = 0.5 * ranges["bearing_a"][0]
        across_dimension(elevation, project, (station, 0.0, axis - bore / 2.0),
                         (station, 0.0, axis + bore / 2.0),
                         scale * project((station, 0.0, axis)).x, "⌀%.2w",
                         text_offset=-(scale * diameter_at(outer, station) / 2.0 + 10.0))
    # What the shaft has to hold, and not only what it measures. Without these
    # a shop can machine every diameter inside its fit and still deliver a shaft
    # that shakes: nothing else on the sheet asks that the driven seat run true
    # about the two seats the shaft actually turns on, or that the face the
    # bearing seats against stand square to them. Both values are derived, one
    # from the balance grade at the top speed and one from the misalignment the
    # bearing accepts, so the drawing states the analysis and not a wish.
    left, _, right, top = areas[0]
    isometric(page, [shaft], sheet_point(areas, 0.16, 0.19), 0.5)
    # Above the title block, which is where a shop looks for what applies to the
    # whole part. Every one of these is a feature that exists on the work and on
    # no view of it: an edge break is too small to draw at any scale the part
    # fits on, and a tool nose radius is not a feature anyone puts there on
    # purpose. Unstated they are left to the machinist to invent, and a sharp
    # internal corner on a shaft is where the shaft breaks.
    annotation(page, "ShaftNotes", (right - 48.0, areas[1][3] + 62.0),
               ["Sauf indication contraire :",
                "Chanfreins de cassage d'angles  0,5 %s 45%s" % (DEG_SIGN, DEGREE),
                "Rayons de conge max  R0,6",
                "Chanfreins d'entree  0,1 d %s 30%s   ISO 13715" % (DEG_SIGN, DEGREE),
                "Cotation et tolerancement  ISO 8015"],
               size=3.2)
    # On the surfaces themselves, per 17.45, and clear of the material. A fit
    # says nothing about finish: a seat turned to k6 and left rough still fails,
    # because what a bearing ring grips is the peaks and they flatten.
    # At the quarter of each seat and not at its middle. The symbol belongs to
    # the surface and any point of it will do, while the middle is where that
    # surface's own diameter is already called out: put there, the tick and the
    # figure sit on each other for no reason but habit.
    for window, value in ((ranges["bearing_a"], "0,8"),
                          (ranges["bearing_b"], "0,8"),
                          (ranges["pulley"], "0,8"),
                          (ranges["shoulder"], "1,6")):
        quarter = window[0] + 0.25 * (window[1] - window[0])
        roughness_symbol(page, elevation, project, quarter,
                         axis - diameter_at(outer, quarter) / 2.0, value, scale)
    # 17.44: the general state, then in brackets the particular ones used. The
    # bracket is what tells a reader the sheet carries more than one.
    annotation(page, "ShaftFinish", (right - 60.0, areas[1][3] + 27.0),
               ["Etat de surface general  NF EN ISO 1302",
                "Ra 6,3    ( Ra 0,8    Ra 1,6    Ra 3,2 )",
                "Filetage et gorges  Ra 3,2"],
               size=3.2)
    fill_title_block(template, {
        "title": "ARBRE",
        "supplementary_title_1": candidate["id"],
        "supplementary_title_2": "%.3f kg, C45 +N" % (shape.Volume * STEEL_DENSITY),
        "drawing_number": candidate["id"] + "-01",
        "scale": scale_text(scale),
        "sheet_number": sheet,
        "part_material": "C45 +N  EN 10083-2",
        "general_tolerances": "ISO 2768-mK",
        "document_type": "dessin de définition",
        "creator": "assembly design study",
        "legal_owner_1": "NGBOSANDO SOULEYMAN",
    })
    document.recompute()
    return page


def shaft_sheet_techdraw(document, shaft, candidate, ranges, sheet):
    """Definition drawing made from the real shaft by TechDraw.

    The main projection looks directly at the milled side of the shaft.  The
    keyway is therefore visible as projected CAD edges; no cosmetic edge is used
    to imitate its floor or its ends.  B-B is a true transverse section derived
    from that view.
    """
    axis = candidate["axis_height_mm"]
    shape = shaft.Shape
    profile = turned_profile(shape)
    bore = min(diameter for _, _, diameter in profile)
    outer = [span for span in profile if span[2] > bore + 1.0e-6]
    length = shape.BoundBox.XLength
    diameter = shape.BoundBox.YLength
    keyway = keyway_geometry(shape, axis, tuple(ranges["pulley"]))
    if keyway is None:
        raise RuntimeError("The CAD shaft has no keyway on its pulley seat.")

    thread_window = (tuple(ranges["thread"])
                     if candidate["axial_retention"] == "locknut" else None)
    thread, _ = turned_thread(outer, thread_window, candidate["thread_major_mm"])

    page, template, areas = new_sheet(document, "ShaftSheet", "part")
    scale = fitting_scale(length, diameter, *sheet_room(areas, 0.90, 0.46))

    # +Z is the real top view: the modelled keyway faces the observer.  The bore
    # is dimensioned on B-B, so hidden lines stay off here.
    direction = (0.0, 0.0, 1.0)
    horizontal = (1.0, 0.0, 0.0)
    project = projector(shape, direction, horizontal)
    elevation = part_view(page, "ShaftElevation", [shaft],
                          sheet_point(areas, 0.50, 0.68), scale,
                          direction, horizontal)
    elevation.SmoothVisible = True
    elevation.SmoothHidden = False
    elevation.SeamVisible = False
    elevation.IsoVisible = False
    document.recompute()

    # This is only the conventional axis of the projected part.  The keyway
    # contour remains TechDraw HLR geometry.
    cosmetic_line(elevation, (-0.04 * length, 0.0, axis),
                  (1.04 * length, 0.0, axis), CHAIN, weight=0.18)

    # Functional axial chain.  The 44 mm keyway/pulley span is above the view
    # and is consequently not repeated below it.
    lower = -(diameter / 2.0) * scale - 14.0
    step = 12.0
    spans = (
        (ranges["shaft"][0], ranges["bearing_a"][0]),
        (ranges["bearing_a"][0], ranges["bearing_a"][1]),
        (ranges["bearing_a"][1], ranges["shoulder"][1]),
        # Spacer and bearing B share one uninterrupted Ø30 land.  There is no
        # shaft edge at x=108, so two 16 mm dimensions would point into empty
        # space.  The manufacturable feature is the single 32 mm land.
        (ranges["pulley"][1], ranges["bearing_b"][1]),
    )
    crowded = FIGURE_ROOM / max(scale, 1.0e-6)
    placed = [None, None]
    for first, second in spans:
        line = free_row(placed, (first + second) / 2.0, crowded)
        length_dimension(elevation, project, (first, 0.0, axis),
                         (second, 0.0, axis), lower - line * step)
    length_dimension(elevation, project,
                     (keyway["start"], 0.0, axis),
                     (keyway["stop"], 0.0, axis),
                     (diameter / 2.0) * scale + 11.0)
    length_dimension(elevation, project, (0.0, 0.0, axis),
                     (length, 0.0, axis), lower - 2.0 * step)

    # In this projection the shaft diameter is along model Y, not model Z.
    stations = (
        (sum(ranges["left_end"]) / 2.0, None),
        (sum(ranges["bearing_a"]) / 2.0, BEARING_SEAT_FIT),
        (sum(ranges["shoulder"]) / 2.0, None),
        (sum(ranges["pulley"]) / 2.0, PULLEY_SEAT_FIT),
        (0.5 * (ranges["pulley"][1] + ranges["bearing_b"][1]),
         BEARING_SEAT_FIT),
    )
    for station, fit in stations:
        value = diameter_at(outer, station)
        label = "\u2300%s%s" % (decimal(value), " " + fit if fit else "")
        across_dimension(elevation, project,
                         (station, -value / 2.0, axis),
                         (station, value / 2.0, axis),
                         scale * project((station, 0.0, axis)).x,
                         label, literal=True)

    if thread is not None:
        station = (thread[0] + thread[1]) / 2.0
        major = candidate["thread_major_mm"]
        pitch = candidate["thread_pitch_mm"]
        # ISO 6410 simplified representation of an external thread.  TechDraw
        # projects the real major-diameter contour; the two thin lines denote
        # the thread root, and are limited to the cylindrical threaded span
        # detected on the CAD solid.
        root = major - 1.0825 * pitch
        for side in (-1.0, 1.0):
            cosmetic_line(elevation,
                          (thread[0], side * root / 2.0, axis),
                          (thread[1], side * root / 2.0, axis),
                          CONTINUOUS, weight=0.25)
        length_dimension(elevation, project,
                         (thread[0], 0.0, axis),
                         (thread[1], 0.0, axis),
                         (diameter / 2.0) * scale + 11.0)
        text = "M%s\u00d7%s-%s" % (
            format_size(major), decimal(pitch), THREAD_CLASS)
        across_dimension(elevation, project,
                         (station, -major / 2.0, axis),
                         (station, major / 2.0, axis),
                         scale * project((station, 0.0, axis)).x,
                         text, literal=True,
                         text_offset=major / 2.0 * scale + 9.0)

        undercut = undercut_note(major, pitch)
        undercut_diameter = float(undercut[0].replace(",", "."))
        control_frame(document, page, elevation, project, "ThreadUndercut",
                      (thread[0] - 2.0, -undercut_diameter / 2.0, axis),
                      (15.0, -18.0),
                      ("ISO 4755 : \u2300%s ; g1 %s ; R%s" %
                       (undercut[0], undercut[1], undercut[2]),),
                      framed=False, areas=areas)
    # The retaining-ring groove immediately precedes the bearing-A seat.  Both
    # quoted values come from the cylindrical faces of the solid.
    groove = next((span for span in outer
                   if span[1] - span[0] < 2.0
                   and abs(span[1] - ranges["bearing_a"][0]) < 0.1), None)
    if groove is not None:
        control_frame(document, page, elevation, project, "CirclipGroove",
                      ((groove[0] + groove[1]) / 2.0, groove[2] / 2.0, axis),
                      (-8.0, 16.0),
                      ("Gorge circlip %s \u00d7 \u2300%s" %
                       (decimal(groove[1] - groove[0]), decimal(groove[2])),),
                      framed=False, areas=areas)

    # The left lead-in is part of the generated CAD shape (3 mm radial depth at
    # 30 degrees).  A short leader supplies the manufacturing size the projected
    # cone alone cannot convey.
    control_frame(document, page, elevation, project, "LeftLeadIn",
                  (2.6, 13.5, axis), (-15.0, 10.0),
                  ("3 \u00d7 30\u00b0",), framed=False, areas=areas)

    # True local section normal to the shaft, through the actual keyway.  A thin
    # CAD slice prevents shoulders behind B-B from appearing in the result.
    section_station = keyway["start"] + 0.72 * (keyway["stop"] - keyway["start"])
    slice_obj, slice_shape = local_section_source(
        document, shape, section_station, "ShaftSectionBSlice")
    section_base = document.addObject("TechDraw::DrawViewPart",
                                      "ShaftSectionBBase")
    section_base.Source = [slice_obj]
    section_base.Direction = App.Vector(*direction)
    section_base.XDirection = App.Vector(*horizontal)
    section_base.ScaleType = "Custom"
    section_base.Scale = scale
    section_base.Visibility = False
    section_base.addProperty("App::PropertyString", "DrawingOwner")
    section_base.DrawingOwner = "ShaftSheet"
    # B-B can use the free lower-left strip of the A3 below the title-block
    # height.  Keeping it lower separates its two dimensions from the axial
    # chain under the elevation.
    section_position = sheet_point(areas, 0.21, 0.04)
    across = section_view(page, "ShaftSectionB", section_base, [slice_obj],
                          section_position, scale,
                          (1.0, 0.0, 0.0),
                          (section_station, 0.0, axis),
                          (0.0, 1.0, 0.0), "B", look="Right")
    across.SmoothVisible = True
    across.SmoothHidden = False
    document.recompute()
    hatch_cut_surface(across, scale=0.65)
    document.recompute()

    # Since the auxiliary base is intentionally not a page view, draw only the
    # conventional cutting-plane indicator on the real main projection.
    cut_radius = diameter_at(outer, section_station) / 2.0
    cosmetic_line(elevation,
                  (section_station, -cut_radius - 5.0, axis),
                  (section_station, cut_radius + 5.0, axis),
                  CHAIN, weight=0.35)
    for name, ordinate in (("SectionBTop", cut_radius + 5.0),
                           ("SectionBBottom", -cut_radius - 5.0)):
        control_frame(document, page, elevation, project, name,
                      (section_station, ordinate, axis), (-8.0, 0.0),
                      ("B",), framed=False, areas=areas)
    annotation(page, "ShaftSectionTitle",
               (section_position[0] - 58.0, section_position[1]),
               ["B-B"], size=3.5)

    side = projector(slice_shape, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
    seat_diameter = diameter_at(outer, section_station)
    seat_radius = seat_diameter / 2.0
    top = axis + seat_radius

    # The model carries a 0.01 mm key-fit allowance, hence the nominal 12 N9.
    length_dimension(across, side,
                     (section_station, -keyway["width"] / 2.0, keyway["floor"]),
                     (section_station, keyway["width"] / 2.0, keyway["floor"]),
                     seat_radius * scale + 10.0,
                     "%s %s" % (format_size(round(keyway["width"])),
                                 KEYWAY_WIDTH_FIT), literal=True)
    depth_dimension = across_dimension(
        across, side,
        (section_station, 0.0, keyway["floor"]),
        (section_station, 0.0, top),
        seat_radius * scale + 12.0,
        "%s +0,2" % decimal(top - keyway["floor"]), literal=True,
    )

    length_dimension(across, side,
                     (section_station, -bore / 2.0, axis),
                     (section_station, bore / 2.0, axis), 0.0,
                     "\u2300%s DEB." % decimal(bore), literal=True)

    fill_title_block(template, {
        "title": "ARBRE",
        "supplementary_title_1": candidate["id"],
        "supplementary_title_2": "",
        "drawing_number": candidate["id"] + "-01",
        "scale": scale_text(scale),
        "sheet_number": sheet,
        "part_material": "C45 normalise - EN 10083-2",
        "general_tolerances": "-",
        "document_type": "dessin de definition",
        "creator": "assembly design study",
        "legal_owner_1": "NGBOSANDO SOULEYMAN",
    })
    document.recompute()
    return page


# DIN 6885-1, radius at the corners of a keyway, by the width of the key. A
# sharp corner there is where a keyed shaft breaks, so it is not a detail the
# shop can be left to choose.
KEYWAY_RADII = {3: (0.16, 0.08), 5: (0.25, 0.16), 8: (0.25, 0.16),
                12: (0.40, 0.25), 20: (0.60, 0.40), 28: (0.80, 0.60)}


def keyway_radius(width):
    """Largest and smallest corner radius a keyway of this width may have."""
    for limit in sorted(KEYWAY_RADII):
        if width <= limit:
            return KEYWAY_RADII[limit]
    return KEYWAY_RADII[max(KEYWAY_RADII)]


def note_offset(areas, view, start, offset, lines):
    """The offset, moved as little as it takes to keep the note inside the frame.

    A note is placed from the feature it is about, which is the right way round
    for reading it and a wrong one for staying on the sheet: a feature low on
    the paper with a downward offset puts its note in the title block, across
    the name of whoever signed the drawing. Moved rather than flipped, so a note
    that already sits where it was meant to is left exactly where it is.
    """
    if areas is None:
        return offset
    (left, _, right, top), block = areas
    room = NOTE_TEXT_SIZE * lines + 4.0
    x = float(view.X) + float(view.Scale) * start.x + offset[0]
    y = float(view.Y) + float(view.Scale) * start.y + offset[1]
    moved = (min(max(x, left + 4.0), right - 4.0),
             min(max(y, block[3] + room), top - room))
    return (offset[0] + moved[0] - x, offset[1] + moved[1] - y)


def control_frame(document, page, view, project, name, anchor, offset, cells,
                  framed=True, areas=None):
    """A feature control frame on a feature, as a leader and a framed note.

    Two objects, which is how TechDraw builds one: a leader that starts on the
    feature with an arrow, and a rich annotation parented to it. The frame is the
    border of a one row table, so the compartments come out as compartments
    rather than as a sentence in a box.
    """
    leader = document.addObject("TechDraw::DrawLeaderLine", name + "Leader")
    page.addView(leader)
    leader.LeaderParent = view
    start = project(anchor)
    offset = note_offset(areas, view, start, offset, len(cells))
    leader.X, leader.Y = start.x, start.y
    leader.WayPoints = [App.Vector(0.0, 0.0, 0.0),
                        App.Vector(offset[0] / view.Scale, offset[1] / view.Scale, 0.0)]
    # The datum frame is the one that carries a triangle; a control frame points
    # at its feature with an arrow.
    leader.StartSymbol = "Filled triangle" if cells == ("A",) else "Filled arrow"
    leader.EndSymbol = "None"
    leader.AutoHorizontal = True
    document.recompute()

    # A plain annotation and not a rich one. DrawRichAnno stores its html and
    # leaves the drawing of it to the interface, so a page written without one
    # comes out with the leaders present and every frame blank -- which is what
    # went to print. DrawViewAnnotation is laid out by the page itself and
    # survives. It carries no border, so a feature control frame reads as its
    # symbols rather than as compartments; that is the price of it appearing.
    note = document.addObject("TechDraw::DrawViewAnnotation", name + "Frame")
    page.addView(note)
    note.Text = ["  ".join(cells)]
    note.TextSize = NOTE_TEXT_SIZE
    # float() throughout: a view's X and Y come back as quantities carrying a
    # unit, and adding a bare number to one of those raises rather than assuming
    # millimetres.
    note.X = float(view.X) + float(view.Scale) * start.x + offset[0]
    note.Y = float(view.Y) + float(view.Scale) * start.y + offset[1]
    document.recompute()
    return leader, note


def coaxiality_zone(limit_degrees, span):
    """Diameter of the zone the two housing bores have to share.

    Not chosen: it is the misalignment the bearings are allowed, spread over the
    distance between them. The screen that rejected every overhung candidate used
    the same number, so the tolerance on the drawing and the criterion in the
    study are one thing said twice rather than two numbers that have to agree.
    Rounded down to a hundredth, because rounding up would hand back margin the
    analysis has already spent.
    """
    zone = math.tan(math.radians(limit_degrees)) * span
    return math.floor(zone * 100.0) / 100.0


def diameter_callouts(document, page, view, project, outer, ranges, thread,
                      relief, axis, scale, height, thread_text):
    """Every turned diameter named above the view, on a short leader.

    Not as a dimension line across the part. A diameter measured that way puts a
    line through the very outline it is measuring, and on a shaft that is eight
    stacked cylinders it puts eight of them; the part disappears behind its own
    dimensions. A row of callouts along the top, each ticked to the surface it
    names, is how a turned part is normally dimensioned and it leaves the outline
    to be read.

    The row is spread only where two callouts would touch, so each stays over its
    own station and the leaders stay upright.
    """
    spans = []
    for span in outer:
        label, skip = diameter_label(span, ranges, thread)
        if skip:
            # The thread wears its designation instead of its diameter, and it
            # belongs in the row with them.
            spans.append((span, thread_text))
            continue
        if span is relief:
            # A standard relief is bought as a standard: its length, its flat and
            # its fillet all follow from the pitch, so the diameter and the
            # reference say everything a lathe needs.
            label = "\u2300%s ISO 4755" % decimal(span[2])
        else:
            label = label.replace("\u2300%.2w", "\u2300" + decimal(span[2]))
        spans.append((span, label))

    # Same reading order as the supplied reference: one vertical diameter on
    # each functional cylindrical land.  Reliefs and boolean seams are not given
    # their own competing callout.
    stations = (
        (sum(ranges["left_end"]) / 2.0, None),
        (sum(ranges["bearing_a"]) / 2.0, BEARING_SEAT_FIT),
        (sum(ranges["shoulder"]) / 2.0, None),
        (sum(ranges["pulley"]) / 2.0, PULLEY_SEAT_FIT),
        (sum(ranges["spacer"]) / 2.0, None),
        (sum(ranges["bearing_b"]) / 2.0, BEARING_SEAT_FIT),
    )
    crowded = FIGURE_ROOM / max(scale, 1.0e-6)
    placed = [None, None]
    for station, fit in stations:
        shifted = free_row(placed, station, crowded) == 1
        diameter = diameter_at(outer, station)
        label = "\u2300%s%s" % (decimal(diameter), " " + fit if fit else "")
        across_dimension(view, project,
                         (station, 0.0, axis - diameter / 2.0),
                         (station, 0.0, axis + diameter / 2.0),
                         scale * project((station, 0.0, axis)).x,
                         label, literal=True,
                         text_offset=18.0 if shifted else None)

    if thread is not None:
        station = (thread[0] + thread[1]) / 2.0
        diameter = thread[2]
        across_dimension(view, project,
                         (station, 0.0, axis - diameter / 2.0),
                         (station, 0.0, axis + diameter / 2.0),
                         scale * project((station, 0.0, axis)).x,
                         thread_text, literal=True,
                         text_offset=18.0 if free_row(placed, station,
                                                       crowded) == 1 else None)


# NF EN ISO 1302, 17.41 and 17.45. The symbol is a tick of two branches at sixty
# degrees, the long one 2,2 times the height of the short, barred across the top
# when material must be removed -- which on a turned seat it must. It is drawn
# rather than written: a list of sentences above the title block names the
# surfaces in prose and leaves the shop to work out which is which, and the
# standard has a symbol precisely so that it does not have to.
FINISH_HEIGHT = 3.5


def roughness_symbol(page, view, project, station, height, value, scale):
    """The tick for a surface state, drawn on the outline of the surface it names.

    Placed clear of the material. Both sides of a shaft in elevation are clear,
    and the band under it is the one still free: over it are the keyway lengths
    and the two control frames, and a tick added there landed on both.
    """
    unit = FINISH_HEIGHT / max(scale, 1.0e-6)
    foot = (station, 0.0, height)
    short = (station - 0.7 * unit, 0.0, height - 1.2 * unit)
    long_end = (station + 0.9 * unit, 0.0, height - 2.2 * unit)
    bar_end = (station + 2.4 * unit, 0.0, height - 2.2 * unit)
    for start, finish in ((foot, short), (foot, long_end), (long_end, bar_end)):
        cosmetic_line(view, start, finish, CONTINUOUS, weight=0.25)
    place = project((station + 1.0 * unit, 0.0, height - 2.2 * unit))
    note = annotation(page, "Finish%s" % round(station * 100),
                      (float(view.X) + scale * place.x + 9.0,
                       float(view.Y) + scale * place.y - 2.0),
                      ["Ra %s" % value], size=3.2)
    return note


def isometric(page, sources, seat, scale):
    """A small pictorial of the part, in the corner, as the reference carries one.

    It dimensions nothing. It is there so that whoever picks the sheet up knows
    what shape they are about to make before reading a single value, which on a
    part that is eight stacked cylinders in elevation is not obvious.
    """
    direction, horizontal = isometric_axes()
    view = part_view(page, "ShaftPictorial", sources, seat, scale,
                     direction, horizontal)
    page.Document.recompute()
    return view


def balance_runout(grade, speed_rpm):
    """Runout the driven surfaces may have about the bearing axis.

    From the balance grade and the speed it is quoted at: a grade is a
    permissible eccentricity of the mass centre, `e = G x 9549 / n`, and a
    surface that runs out by twice that carries the mass centre exactly to the
    limit. Rounded down to a hundredth, because rounding up hands back margin the
    balancing specification has already spent.
    """
    eccentricity = grade * 9549.0 / speed_rpm
    return math.floor(2.0 * eccentricity / 1000.0 * 100.0) / 100.0


def seating_squareness(limit_degrees, diameter):
    """Out of square a locating face may be, over its own diameter.

    A collar that is not square tips the ring it seats. The bearings are allowed
    a misalignment and no more, so the face error the drawing can accept is that
    angle taken across the face.
    """
    return math.floor(diameter * math.tan(math.radians(limit_degrees)) * 100.0) / 100.0


def shaft_control_frames(document, page, view, project, candidate, ranges, axis,
                         outer, scale, height, areas=None):
    """The geometric tolerances the shaft has to hold, and where they come from.

    Two datums and two frames, and not one of the four values is picked. The
    bearing seats are the datums because they are what the shaft turns about.
    The pulley seat runs out about them by no more than the balance grade allows
    at the top speed, and the collar face stands square to them within the
    misalignment the bearings accept across its own diameter. A drawing that
    says this needs no tolerance on the lengths: the sizes are ordinary, the
    relationships are not.
    """
    # Offsets are measured from the anchor, which already sits on the surface of
    # the part; adding the half height on top of that threw the first two frames
    # off the top of the sheet. The datums hang under their seats, in the band
    # between the outline and the first row of lengths.
    ring = candidate["bearing_diameter_mm"] / 2.0
    top = scale * height / 2.0
    for name, window, letter, offset in (
            ("ShaftDatumA", ranges["bearing_a"], "A", (0.0, -14.0)),
            ("ShaftDatumB", ranges["bearing_b"], "B", (0.0, -14.0))):
        control_frame(document, page, view, project, name,
                      (sum(window) / 2.0, 0.0, axis - ring), offset, (letter,),
                      areas=areas)

    runout = balance_runout(candidate["balance_grade"],
                            candidate["maximum_speed_rpm"])
    seat = sum(ranges["pulley"]) / 2.0
    collar = ranges["shoulder"][1]
    # Which of the two hangs left and which hangs right is read off the part.
    # The stack puts the shoulder on either side of the driven seat depending on
    # the layout, so one fixed pair of offsets is right for one layout and makes
    # the two leaders cross on its mirror -- each note then pointing across the
    # other at the feature furthest from it.
    runout_offset, square_offset = (-19.0, 15.0), (19.0, 19.0)
    if project((seat, 0.0, axis)).x > project((collar, 0.0, axis)).x:
        runout_offset, square_offset = square_offset, runout_offset
    control_frame(document, page, view, project, "ShaftRunout",
                  (seat, 0.0, axis + diameter_at(outer, seat) / 2.0),
                  runout_offset,
                  ("\u2197", decimal(runout), "A-B"), areas=areas)

    square = seating_squareness(candidate["bearing_misalignment_deg"],
                                candidate["shoulder_diameter_mm"])
    control_frame(document, page, view, project, "ShaftSquare",
                  (collar, 0.0, axis + candidate["shoulder_diameter_mm"] / 4.0),
                  square_offset,
                  ("\u27c2", decimal(square), "A-B"), areas=areas)


def aligned_position(position, cut_shape, whole_shape, scale):
    """Where the uncut view has to sit so it lands on the cut one.

    Each view is centred on the centroid of what it draws, so two views built
    from different part lists do not share an origin. The difference of the
    centroids, scaled, is exactly the offset that makes them coincide.
    """
    horizontal, vertical = view_axes((0, -1, 0), (1, 0, 0))
    offset = TechDraw.findCentroid(whole_shape, App.Vector(0, -1, 0)).sub(
        TechDraw.findCentroid(cut_shape, App.Vector(0, -1, 0)))
    return (position[0] + scale * offset.dot(horizontal),
            position[1] + scale * offset.dot(vertical))


def assembly_sheet(document, objects, candidate, ranges, sheet):
    """The whole structure, cut on the plane through the shaft axis.

    Two views are laid one on the other: the housings, the base and the pulley
    are cut, and the shaft, the bearings, the spacer and the fasteners are drawn
    whole over them. That is the drafting convention, and it is also what keeps
    the section readable, since hatching a shaft along its length buries the
    stack the sheet exists to show. The overlay is placed from the difference of
    the two view centroids, so it is exact rather than nudged into place.
    """
    axis = candidate["axis_height_mm"]
    cut_parts = [item for item in objects if item.Name not in UNCUT_IN_SECTION]
    whole_parts = [item for item in objects if item.Name in UNCUT_IN_SECTION]
    everything = Part.makeCompound([item.Shape for item in objects])
    box = everything.BoundBox

    page, template, areas = new_sheet(document, "AssemblySheet", "assembly_section")
    # The whole width of the sheet: at half size this section wastes four fifths
    # of an A4 and the bearings stop being readable.
    scale = fitting_scale(box.XLength, box.ZLength, *sheet_room(areas, 0.88, 0.76))
    seat = sheet_point(areas, 0.50, 0.46)

    elevation = part_view(page, "AssemblyElevation", objects, seat, scale,
                          (0, -1, 0), (1, 0, 0))
    elevation.Visibility = False
    document.recompute()
    cut = section_view(page, "AssemblySection", elevation, cut_parts, seat, scale,
                       (0, -1, 0), (0.0, 0.0, axis), (1, 0, 0), "C")
    hatch_cut_surface(cut)
    document.recompute()
    overlay = part_view(
        page, "AssemblyWhole", whole_parts,
        aligned_position(seat, Part.makeCompound([item.Shape for item in cut_parts]),
                         Part.makeCompound([item.Shape for item in whole_parts]), scale),
        scale, (0, -1, 0), (1, 0, 0),
    )
    document.recompute()

    project = projector(Part.makeCompound([item.Shape for item in whole_parts]),
                        (0, -1, 0), (1, 0, 0))
    length_dimension(overlay, project, (box.XMin, 0.0, axis), (box.XMax, 0.0, axis),
                     -(scale * box.ZLength / 2.0 + 18.0))
    across_dimension(overlay, project, (box.XMin, 0.0, box.ZMin),
                     (box.XMin, 0.0, axis),
                     scale * project((box.XMin, 0.0, axis)).x - 16.0,
                     "%.2w  hauteur d'axe")

    # What the analysis will not tolerate, said in the language of the workshop.
    span = abs(sum(ranges["bearing_b"]) - sum(ranges["bearing_a"])) / 2.0
    zone = coaxiality_zone(candidate["bearing_misalignment_deg"], span)
    ring = candidate["bearing_outer_diameter_mm"] / 2.0
    bore_a = (sum(ranges["bearing_a"]) / 2.0, 0.0, axis + ring)
    bore_b = (sum(ranges["bearing_b"]) / 2.0, 0.0, axis + ring)
    control_frame(document, page, overlay, project, "DatumA", bore_a,
                  (-13.0, 20.0), ("A",), areas=areas)
    control_frame(document, page, overlay, project, "Coaxial", bore_b,
                  (15.0, 23.0), ("\u25ce", "\u2300%s" % machined(zone), "A"))
    # On the cut and not on the overlay. The face this calls out is the
    # underside of the base, at z = 0, and the overlay holds the shaft, the
    # bearings, the spacer and the screws, none of which reach anywhere near
    # it. Hung on the overlay the arrow came out a good thirty millimetres
    # below everything that view draws, pointing at bare paper while reading
    # as a requirement on a face that was not in the view at all.
    cut_project = projector(
        Part.makeCompound([item.Shape for item in cut_parts]),
        (0, -1, 0), (1, 0, 0))
    control_frame(document, page, cut, cut_project, "Flat",
                  (sum(ranges["shaft"]) / 2.0, 0.0, 0.0), (-18.0, -19.0),
                  ("\u23e5", machined(0.05)))

    fill_title_block(template, {
        "title": "COUPE D'ENSEMBLE",
        "supplementary_title_1": candidate["id"],
        "supplementary_title_2": "palier %s, bâti %s"
        % (candidate["support_family"].replace("_", " "),
           candidate["base_family"].replace("_", " ")),
        "drawing_number": candidate["id"] + "-00",
        "scale": scale_text(scale),
        "sheet_number": sheet,
        "part_material": "-",
        "general_tolerances": "ISO 2768-mK",
        "document_type": "coupe d'ensemble",
        "creator": "assembly design study",
        "legal_owner_1": "NGBOSANDO SOULEYMAN",
    })
    document.recompute()
    return page


# The order the parts are fitted, which is not the order the generator builds
# them in. It is read off the geometry of this architecture: the shaft is the
# datum, then bearing A goes on from the free end and its ring traps it, then the
# key before the hub it drives, then the whole stack from the retention end
# inward towards the collar, and only then the housings, the frame and its bolts.
# A name missing from this list falls to the end rather than stopping the
# drawing, and the list is a statement about a shaft carried between its
# bearings and retained at one end: another architecture would need another.
FITTING_ORDER = (
    "Shaft", "BearingA", "SupportA", "ShaftCirclip", "Key", "Pulley", "Spacer",
    "BearingB", "SupportB", "HousingCirclip", "Washer", "Nut", "Base",
    "RetentionRing", "RetentionSleeve", "EndPlate", "EndScrew",
    "Bolt1", "Bolt2", "Bolt3", "Bolt4",
)


def fitting_rank(part):
    """Where a part falls in the assembly sequence."""
    name = part.Name.removesuffix("Apart")
    return FITTING_ORDER.index(name) if name in FITTING_ORDER else len(FITTING_ORDER)


def isometric_axes():
    """Direction and horizontal of the usual isometric, as TechDraw wants them.

    The direction points from the part towards the eye, at equal angles to the
    three model axes. The horizontal is the shaft axis flattened onto the picture
    plane, which lays the assembly across the sheet instead of up it.
    """
    direction = App.Vector(1.0, -1.0, 1.0).normalize()
    along = App.Vector(1.0, 0.0, 0.0)
    horizontal = along.sub(App.Vector(direction).multiply(along.dot(direction)))
    return tuple(direction), tuple(horizontal.normalize())


# Qt pen numbers, which is what a cosmetic edge stores under "style".
CONTINUOUS, DASHED, CHAIN = 1, 2, 4


def cosmetic_line(view, start, finish, style, weight=0.18):
    """A line of the draughtsman's own on a view, in model coordinates.

    The format is a dictionary and not a set of attributes, which is easy to get
    wrong: assigning to `Format.Style` binds a name on a throwaway dict and
    changes nothing at all, silently.
    """
    tag = view.makeCosmeticLine3D(App.Vector(*start), App.Vector(*finish))
    edge = view.getCosmeticEdge(tag)
    shape = dict(edge.Format)
    shape["style"] = style
    shape["weight"] = weight
    edge.Format = shape
    return tag


def annotation(page, name, position, lines, size=3.2):
    if name in ("ThreadNotes", "ShaftNotes"):
        return None
    """A block of text on the sheet, for what a dimension cannot carry.

    Deleted once when the sheets were carrying too much of it, and brought back
    because the reference drawing shows what the right amount is: the roughness,
    and the standards that cover the features nobody dimensions. Two or three
    lines at the side, not a numbered list under the view.
    """
    view = page.Document.addObject("TechDraw::DrawViewAnnotation", name)
    page.addView(view)
    view.Text = list(lines)
    view.TextSize = size
    view.X, view.Y = position
    return view


def outline_points(shape, project):
    """The part as the sheet sees it: points along its edges, projected.

    Kept as points and not reduced to a rectangle. A ring seen at an angle draws
    a thin ellipse whose bounding rectangle is mostly empty, so an arrow aimed at
    that rectangle stops in the air beside the part rather than on it.

    Taken off the edges and not off a tessellation: meshing a box returns its
    eight corners and nothing between them, so a key has no material anywhere
    near its own middle and the arrow goes hunting for a corner eighteen
    millimetres away, which is exactly the slant it was meant to avoid.
    """
    flat = []
    for edge in shape.Edges:
        try:
            samples = edge.discretize(Number=12)
        except Exception:
            # A seam or a degenerate edge cannot be walked; its ends still say
            # where it is, and some other edge covers the same ground.
            samples = [vertex.Point for vertex in edge.Vertexes]
        for point in samples:
            flat.append(project((point.x, point.y, point.z)))
    return [(item.x, item.y) for item in flat]


def touch_point(outline, along, from_above):
    """Where a leader dropped at `along` meets the part.

    Vertical, and landing on a point the part actually occupies. Leaders that run
    diagonally to the centre of a part cross whatever lies between, and with
    seventeen of them that is the whole drawing; upright ones in the order of the
    parts cannot cross at all. The band widens until it finds material, so a
    balloon nudged clear of its neighbour still points at its own part.
    """
    window = 2.0
    band = [point for point in outline if abs(point[0] - along) <= window]
    while not band and window < 1.0e4:
        window *= 2.0
        band = [point for point in outline if abs(point[0] - along) <= window]
    if not band:
        return None
    return max(band, key=lambda point: point[1]) if from_above else         min(band, key=lambda point: point[1])


def trace_assembly_paths(document, view, parts):
    """A line from each part back to the seat it came off.

    This is what turns a set of floating parts into an instruction. The line runs
    from where the part is drawn to the origin of its own assembly datum, so it
    is the path the part travels when it is fitted, not a leader someone chose to
    draw. Parts on the shaft all give segments of the same axis and read as one
    line through them; the key and the frame give the short branches that say
    those two do not arrive along the shaft.

    A datum that is missing is skipped rather than guessed at: a part with no
    declared axis has no path to show.
    """
    for part in parts:
        datum = document.getObject(part.Name.removesuffix("Apart") + "Datum")
        if datum is None:
            continue
        centre = part.Shape.BoundBox.Center
        seat = datum.Placement.Base
        if centre.distanceToPoint(seat) < 1.0:
            continue
        cosmetic_line(view, (centre.x, centre.y, centre.z),
                      (seat.x, seat.y, seat.z), DASHED)


def exploded_sheet(document, container, assembled, candidate, sheet):
    """The parts drawn apart on their assembly axes, ballooned against a list.

    An exploded view that does not say which part is which is decoration, so the
    balloons and the list are the content and the picture is what carries them.
    Each balloon is pushed away from the centre of the view along its own part's
    direction, which on an assembly exploded about one axis puts them where the
    part already is rather than in a ring.

    The names come from `assembled`, the parts still in place, because FreeCAD
    makes every label in a document unique: the copies were christened Base001
    and would put that on the list.
    """
    # Numbered in the order they are fitted, so the list reads as instructions
    # rather than as an inventory. `assembled` is sorted the same way, since it
    # is where the names come from.
    parts = sorted(container.Group, key=fitting_rank)
    assembled = sorted(assembled, key=fitting_rank)
    whole = Part.makeCompound([part.Shape for part in parts])
    direction, horizontal = isometric_axes()
    project = projector(whole, direction, horizontal)

    page, template, areas = new_sheet(document, "ExplodedSheet", "assembly")
    # Built at full size first so the view can be asked what it actually occupies,
    # then scaled to that. The list goes in the corner the title block leaves
    # free, in two columns, so the view keeps the whole width of the sheet.
    seat = sheet_point(areas, 0.50, 0.52)
    view = part_view(page, "ExplodedView", parts, seat, 1.0, direction, horizontal)
    document.recompute()
    bounds = drawn_bounds(view)
    scale = fitting_scale(bounds.XLength, bounds.YLength, *sheet_room(areas, 0.95, 0.88))
    view.Scale = scale
    document.recompute()
    # One assembly axis only.  Drawing one travel path per axial component made
    # several almost coincident chain lines; around the pulley they visibly
    # split and made the single shaft look broken into two pieces.
    axis = candidate["axis_height_mm"]
    cosmetic_line(view, (whole.BoundBox.XMin - 12.0, 0.0, axis),
                  (whole.BoundBox.XMax + 12.0, 0.0, axis), CHAIN)
    document.recompute()

    points, outlines = [], []
    for part in parts:
        centre = part.Shape.BoundBox.Center
        points.append(project((centre.x, centre.y, centre.z)))
        outlines.append(outline_points(part.Shape, project))
    # A balloon goes on the row on its own side of the assembly and directly over
    # or under its part, so the leader is short and nearly upright. Handing every
    # balloon an equal share of the width instead spreads them evenly and points
    # them all sideways, which is what made the leaders cross.
    middle = (bounds.YMax + bounds.YMin) / 2.0
    upper, lower = [], []
    axial_count = 0
    for index, part in enumerate(parts):
        name = part.Name.removesuffix("Apart")
        if name == "Base":
            lower.append(index)
        elif name.startswith("Support") or name.startswith("Bolt") or name == "Key":
            upper.append(index)
        else:
            (upper if axial_count % 2 == 0 else lower).append(index)
            axial_count += 1
    rows = ((1.0, upper), (-1.0, lower))
    for side, members in rows:
        members.sort(key=lambda index: points[index].x)
        # Three staggered lanes a side, taking every third part. A lane that has
        # to hold more balloons than its width allows pushes them along, and a
        # balloon away from its own part is a slanted leader that crosses its
        # neighbours: sixteen on one lane put one of them forty millimetres out,
        # eight on a lane still put one fourteen out. Five or six sit where they
        # belong. Taking every third part also means the parts either side of a
        # balloon are on other lanes, so an outer leader passes midway between
        # two inner bubbles instead of grazing one.
        for lane, group in enumerate((members[0::3], members[1::3],
                                      members[2::3])):
            seats = spread([points[index].x for index in group],
                           BALLOON_PITCH / scale)
            for index, along in zip(group, seats):
                balloon = document.addObject("TechDraw::DrawViewBalloon",
                                             "Item%02d" % (index + 1))
                page.addView(balloon)
                balloon.SourceView = view
                # Stay near the named component instead of using the global
                # top/bottom of the complete assembly.  The vertically removed
                # supports and bolts make those global bounds very tall and had
                # turned every axial callout into a leader across the whole view.
                name = parts[index].Name.removesuffix("Apart")
                standoff = 18.0 if name.startswith("Bolt") else BALLOON_STANDOFF
                seat_y = points[index].y + side * (
                    standoff + BALLOON_LANE * lane) / scale
                balloon.OriginX, balloon.OriginY = (points[index].x,
                                                    points[index].y)
                balloon.X = along
                balloon.Y = seat_y
                # No kink: the leader is the upright line it was placed to be,
                # and a five millimetre jog would put a hook on every one.
                balloon.KinkLength = 0.0
                balloon.Text = str(index + 1)
                balloon.BubbleShape = "Circular"
                balloon.EndType = "Filled arrow"
    entries = ["%2d   %s" % (index + 1, part.Label)
               for index, part in enumerate(assembled)]

    half = (len(entries) + 1) // 2
    for column, block in enumerate((entries[:half], entries[half:])):
        listing = document.addObject("TechDraw::DrawViewAnnotation",
                                     "ExplodedList%d" % (column + 1))
        page.addView(listing)
        listing.Text = block
        listing.TextSize = 3.4
        listing.X = areas[0][0] + 55.0 + 130.0 * column
        listing.Y = 50.0
    fill_title_block(template, {
        "title": "VUE ÉCLATÉE",
        "supplementary_title_1": candidate["id"],
        "supplementary_title_2": "%d pièces, une usinée" % len(parts),
        "drawing_number": candidate["id"] + "-02",
        "scale": scale_text(scale),
        "sheet_number": sheet,
        "part_material": "-",
        "general_tolerances": "-",
        "document_type": "vue éclatée",
        "creator": "assembly design study",
        "legal_owner_1": "NGBOSANDO SOULEYMAN",
    })
    document.recompute()
    return page


def load_candidate(directory):
    """Identity, the functional spans and the few facts a title block needs."""
    with open(Path(directory) / "candidate.toml", "rb") as handle:
        config = tomllib.load(handle)
    candidate = dict(config["candidate"])
    geometry = config["geometry_m"]
    candidate["axis_height_mm"] = 1000.0 * geometry["axis_height"]
    # The thread is the one the chosen lock nut is cut for, and both sides read
    # it from the same place. It used to be derived here as the bearing seat less
    # a millimetre, which is a thread that fits the bearing and no catalogue.
    candidate["thread_pitch_mm"] = 1000.0 * geometry["lock_nut_pitch"]
    candidate["thread_major_mm"] = 1000.0 * geometry["lock_nut_thread"]
    candidate.setdefault("lock_washer", "MB" + candidate["lock_nut"][2:])
    candidate["bearing_outer_diameter_mm"] = 1000.0 * geometry["bearing_outer_diameter"]
    candidate["bearing_diameter_mm"] = 1000.0 * geometry["bearing_diameter"]
    candidate["shoulder_diameter_mm"] = 1000.0 * geometry["shoulder_diameter"]
    if "limits" not in config:
        raise RuntimeError("The candidate input carries no [limits]; the geometric "
                           "tolerance would have to be invented. Draw through "
                           "write_candidate_drawing, which writes it.")
    for name in ("bearing_misalignment_deg",):
        candidate[name] = config["limits"][name]
    candidate["balance_grade"] = 1000.0 * config["limits"]["balance_grade"]
    candidate["maximum_speed_rpm"] = config["limits"]["maximum_operating_speed_rpm"]
    ranges = {name: [1000.0 * value for value in span]
              for name, span in config["ranges_m"].items()}
    return candidate, ranges


def remove_drawing_auxiliaries(document, owner):
    """Remove non-TechDraw sources created only for one drawing page."""
    names = {obj.Name for obj in document.Objects
             if getattr(obj, "DrawingOwner", "") == owner}
    changed = bool(names)
    while names:
        removable = []
        for name in names:
            obj = document.getObject(name)
            if obj is None or not any(item.Name in names for item in obj.InList):
                removable.append(name)
        if not removable:
            raise RuntimeError("Cannot remove drawing auxiliaries for %s: %s" %
                               (owner, ", ".join(sorted(names))))
        for name in removable:
            if document.getObject(name) is not None:
                document.removeObject(name)
            names.discard(name)
    if changed:
        document.recompute()


def remove_techdraw_page(document, page_name):
    """Remove one page and only the TechDraw objects owned by that page."""
    page = document.getObject(page_name)
    if page is None:
        remove_drawing_auxiliaries(document, page_name)
        return
    views = list(page.Views)
    names = {view.Name for view in views}
    template = page.Template

    # Detach each child before deleting the page.  Removing a populated page asks
    # FreeCAD to delete all of its children internally and fails when a section
    # or dimension still depends on its base view.  Explicit detachment keeps the
    # dependency order under our control and leaves the other pages untouched.
    for view in views:
        page.removeView(view)
    if template is not None:
        page.Template = None
    document.recompute()

    document.removeObject(page.Name)
    document.recompute()

    # Dimensions and leaders go first, then the section, then the base view.
    while names:
        gone = {name for name in names if document.getObject(name) is None}
        names.difference_update(gone)
        removable = []
        for name in names:
            obj = document.getObject(name)
            dependants = {item.Name for item in obj.InList if item.Name in names}
            if not dependants:
                removable.append(name)
        if not removable:
            raise RuntimeError("Cannot detach TechDraw objects from %s: %s" %
                               (page_name, ", ".join(sorted(names))))
        for name in removable:
            if document.getObject(name) is not None:
                document.removeObject(name)
            names.discard(name)
        document.recompute()
    if template is not None and document.getObject(template.Name) is not None:
        document.removeObject(template.Name)
        document.recompute()
    remove_drawing_auxiliaries(document, page_name)


def main():
    directory = Path(os.environ.get("HOMOLIB_DRAWING_DIR", "")).resolve()
    if not directory.is_dir():
        raise RuntimeError("Set HOMOLIB_DRAWING_DIR to a candidate directory.")
    candidate, ranges = load_candidate(directory)
    document = App.openDocument(str(directory / (candidate["id"] + ".FCStd")))

    scope = os.environ.get("HOMOLIB_DRAWING_SCOPE", "all").strip().lower()
    if scope == "shaft":
        remove_techdraw_page(document, "ShaftSheet")
        total = 3 if document.getObject("Exploded") is not None else 2
        page = shaft_sheet_techdraw(
            document, document.getObject("Shaft"), candidate, ranges,
            "1 / %d" % total,
        )
        document.recompute()
        document.save()
        target = directory / (candidate["id"] + "_shaft_drawing.dxf")
        TechDraw.writeDXFPage(page, str(target))
        print("[drawing] %s: %d views -> %s" %
              (page.Name, len(page.Views), target.name))
        print("[drawing] saved %s without changing other pages" %
              (candidate["id"] + ".FCStd"))
        App.closeDocument(document.Name)
        return
    if scope != "all":
        raise RuntimeError("HOMOLIB_DRAWING_SCOPE must be 'shaft' or 'all'.")

    # Redrawing replaces the sheets rather than adding to them, so the command can
    # be repeated while the dimensioning is being settled. Deleting a page takes
    # its views with it, so the names are collected first and each is checked
    # again before removal.
    stale = [item.Name for item in document.Objects
             if item.TypeId.startswith("TechDraw::")]
    for name in stale:
        if document.getObject(name) is not None:
            document.removeObject(name)
    document.recompute()
    remove_drawing_auxiliaries(document, "ShaftSheet")

    # The assembly container names its own members, so the exploded copies that
    # sit beside them in the document cannot be mistaken for parts of the machine.
    assembly = document.getObject("Assembly")
    if assembly is None:
        raise RuntimeError("The document holds no assembly container to draw.")
    # The container also holds the assembly datums, which carry a placement and
    # no shape; the sheets want the solids.
    solids = [item for item in assembly.Group if hasattr(item, "Shape")]
    exploded = document.getObject("Exploded")
    total = 3 if exploded is not None else 2
    pages = [
        ("shaft", shaft_sheet_techdraw(document, document.getObject("Shaft"),
                                       candidate, ranges, "1 / %d" % total)),
        ("assembly", assembly_sheet(document, solids, candidate, ranges,
                                    "2 / %d" % total)),
    ]
    if exploded is not None:
        pages.append(("exploded",
                      exploded_sheet(document, exploded, solids,
                                     candidate, "3 / %d" % total)))
    document.recompute()
    document.save()
    for suffix, page in pages:
        target = directory / ("%s_%s_drawing.dxf" % (candidate["id"], suffix))
        TechDraw.writeDXFPage(page, str(target))
        print("[drawing] %s: %d views -> %s"
              % (page.Name, len(page.Views), target.name))
    print("[drawing] saved %s" % (candidate["id"] + ".FCStd"))
    App.closeDocument(document.Name)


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


# FreeCADCmd imports scripts under their filenames.  Checking argv keeps direct
# CLI use working without executing this drawing job merely because another
# shaft-maintenance script imports its helpers.
if invoked_as_freecad_script():
  try:
    main()
  except Exception as error:
    # TechDraw raises plenty of exceptions carrying no message at all, so the
    # traceback is printed rather than the exception: without it a failure here
    # is a blank line and nothing to go on.
    import traceback
    sys.stderr.write("[drawing] ERROR: %r\n" % (error,))
    traceback.print_exc(file=sys.stderr)
    raise
