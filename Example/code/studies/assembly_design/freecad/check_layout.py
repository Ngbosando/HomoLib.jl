"""What overlaps what on a finished sheet.

A drawing can be right in every value and unreadable on paper: a note block
landing on the view it belongs to, a leader dropping its note into the title
block, a dimension pushed off the frame. None of that shows in the DXF export or
in a listing of values, and all of it shows the moment somebody prints the
sheet. Boxes here are the honest ones: a view is asked what it projected, and a
block of text is measured from its own lettering.

Text is measured at 0.62 of the type size per character, which is where this
font sits, and lines at 1.25 of it. A block is centred on its position, which is
how TechDraw lays an annotation out.
"""
import io
import math
import os

import FreeCAD as App

WIDE = 0.62
TALL = 1.25
# Anything closer than this reads as touching even when the boxes clear.
BREATH = 1.5
# How far a note may sit from the arrow that points at its feature. A leader
# longer than this stops reading as a note on the part and starts reading as a
# note on the sheet, which is the same as saying nothing: the reader has to
# trace a line across the paper to find out what it is about. Two frames left
# at the top edge of an A3, a good forty millimetres clear of the shaft, passed
# a check that only asked whether the arrow landed on the part.
REACH = 22.0
# A dimension carries text too, and until now none of it was measured: the check
# boxed the notes and the views and let every figure on the sheet overlap freely.
# The rendered value is not readable from a console session, so the box is the
# width of a typical figure at the dimension type size, which finds two values
# written over each other without pretending to a precision it does not have.
DIMENSION_TEXT = 7

directory = os.environ["HOMOLIB_DRAWING_DIR"]
name = os.path.basename(directory.rstrip("/\\"))


def sheet_frame(page):
    """The frame and the title block of the page, in millimetres of paper."""
    width = float(page.Template.Width)
    height = float(page.Template.Height)
    return ((20.0, 10.0, width - 10.0, height - 10.0),
            (width - 190.0, 10.0, width - 10.0, 58.0))


def text_box(item):
    """The rectangle a block of lettering covers, centred on its position."""
    text = item.Text
    lines = list(text) if isinstance(text, (list, tuple)) else [str(text)]
    size = float(getattr(item, "TextSize", 3.5))
    width = max(len(line) for line in lines) * size * WIDE
    height = len(lines) * size * TALL
    # A balloon is placed from the view it points into and an annotation from
    # the corner of the sheet, so one of the two has to be carried back to
    # paper before the boxes can be compared at all.
    parent = getattr(item, "SourceView", None)
    origin = (float(parent.X), float(parent.Y)) if parent is not None else (0.0, 0.0)
    x, y = origin[0] + float(item.X), origin[1] + float(item.Y)
    return (x - width / 2.0, y - height / 2.0, x + width / 2.0, y + height / 2.0)


def view_edges(item):
    """Every drawn edge of a view, as rectangles of paper.

    The outline of a view is not the room it occupies. An assembly section is a
    wide box with a great deal of white inside it, and testing a note against
    that box reports a clash with air. What a reader actually collides with is
    the lines, so the lines are what a note is tested against.
    """
    x, y = float(item.X), float(item.Y)
    out = []
    for edge in item.getVisibleEdges():
        box = edge.BoundBox
        out.append((x + box.XMin, y + box.YMin, x + box.XMax, y + box.YMax))
    return out


def view_box(item):
    """The rectangle a view covers, from what it actually projected."""
    edges = item.getVisibleEdges()
    if not edges:
        return None
    box = edges[0].BoundBox
    for edge in edges[1:]:
        box.add(edge.BoundBox)
    # What comes back is already in millimetres of paper, scale applied. Taking
    # it for model geometry and scaling it again made a four times detail report
    # a box four times too big, and put a clash on a note that clears it.
    x, y = float(item.X), float(item.Y)
    return (x + box.XMin, y + box.YMin, x + box.XMax, y + box.YMax)


def clash(first, second, gap=BREATH):
    """How far two rectangles overlap, or nothing when they clear each other."""
    across = min(first[2], second[2]) - max(first[0], second[0]) + gap
    up = min(first[3], second[3]) - max(first[1], second[1]) + gap
    return (across, up) if across > 0.0 and up > 0.0 else None


def outside(box, frame):
    """How far a rectangle sticks out of the frame, if it does."""
    out = (max(0.0, frame[0] - box[0]), max(0.0, frame[1] - box[1]),
           max(0.0, box[2] - frame[2]), max(0.0, box[3] - frame[3]))
    return out if any(value > 0.0 for value in out) else None


document = App.openDocument(os.path.join(directory, name + ".FCStd"))
out = []
for page in document.Objects:
    if page.TypeId != "TechDraw::DrawPage":
        continue
    frame, block = sheet_frame(page)
    boxes = []
    leaders = []
    lines = {}
    for item in page.Views:
        kind = item.TypeId.rsplit("::", 1)[-1]
        if kind == "DrawSVGTemplate":
            continue
        if kind == "DrawLeaderLine":
            # Where the arrow actually lands. A leader is placed by coordinate
            # and not hung on an edge, so nothing but a check like this says
            # whether it points at the feature it names or at bare paper.
            host = item.LeaderParent
            scale = float(host.Scale)
            tip = (float(host.X) + scale * float(item.X),
                   float(host.Y) + scale * float(item.Y))
            leaders.append((item.Name, host.Name, tip))
            continue
        if kind == "DrawViewDimension":
            host = item.References2D[0][0] if item.References2D else None
            if host is None:
                continue
            size = float(getattr(item, "FontSize", 3.5))
            width = DIMENSION_TEXT * size * WIDE
            x = float(host.X) + float(item.X)
            y = float(host.Y) + float(item.Y)
            boxes.append((item.Name, "cote",
                          (x - width / 2.0, y - size * TALL / 2.0,
                           x + width / 2.0, y + size * TALL / 2.0),
                          host.Name))
            continue
        if kind in ("DrawViewAnnotation", "DrawViewBalloon"):
            parent = getattr(item, "SourceView", None)
            boxes.append((item.Name, "texte", text_box(item),
                          parent.Name if parent is not None else ""))
            continue
        elif kind in ("DrawViewPart", "DrawViewSection", "DrawViewDetail"):
            # A view the page does not print cannot be collided with. The
            # assembly builds one it hides, to hang the section on.
            if not getattr(item, "Visibility", True):
                continue
            box = view_box(item)
            if box is not None:
                boxes.append((item.Name, "vue", box, ""))
                lines[item.Name] = view_edges(item)
    faults = []
    close = []
    for index, (name_a, kind_a, box_a, owner_a) in enumerate(boxes):
        over = outside(box_a, frame)
        if over is not None:
            faults.append("  HORS CADRE  %-22s depasse de %.1f %.1f %.1f %.1f"
                          % (name_a, over[0], over[1], over[2], over[3]))
        if kind_a == "texte":
            hit = clash(box_a, block, 0.0)
            if hit is not None:
                faults.append("  CARTOUCHE   %-22s recouvre sur %.1f x %.1f"
                              % (name_a, hit[0], hit[1]))
        for name_b, kind_b, box_b, owner_b in boxes[index + 1:]:
            if kind_a == "vue" and kind_b == "vue":
                continue
            # A balloon lies on the view it points into. That is what a balloon
            # is for, and reporting it would bury the overlaps that matter.
            if name_a in (owner_b,) or name_b in (owner_a,):
                continue
            if "cote" in (kind_a, kind_b) and "vue" in (kind_a, kind_b):
                continue
            drawn_a, drawn_b = lines.get(name_a), lines.get(name_b)
            if drawn_a is not None or drawn_b is not None:
                # Against the lines of the view, never against its outline.
                edges = drawn_a if drawn_a is not None else drawn_b
                other = box_b if drawn_a is not None else box_a
                hit = next((c for c in (clash(edge, other) for edge in edges)
                            if c is not None), None)
            else:
                hit = clash(box_a, box_b)
            if hit is not None:
                real = (hit[0] - BREATH, hit[1] - BREATH)
                if real[0] > 0.0 and real[1] > 0.0:
                    faults.append("  RECOUVRE    %-22s et %-22s sur %.1f x %.1f"
                                  % (name_a, name_b, real[0], real[1]))
                else:
                    close.append("  frolement   %-22s et %-22s a %.1f mm"
                                 % (name_a, name_b,
                                    max(-real[0], -real[1], 0.0)))
    drawn = {name: box for name, kind, box, _ in boxes if kind == "vue"}
    lettered = {name: box for name, kind, box, _ in boxes if kind == "texte"}
    landed = []
    for name_a, host, tip in leaders:
        box = drawn.get(host)
        if box is None:
            continue
        if not (box[0] <= tip[0] <= box[2] and box[1] <= tip[1] <= box[3]):
            faults.append("  DANS LE VIDE %-21s pointe en %.1f %.1f, hors de %s"
                          % (name_a, tip[0], tip[1], host))
        else:
            note = lettered.get(name_a.replace("Leader", "") + "Frame")
            across = 0.0 if note is None else max(note[0] - tip[0],
                                                  tip[0] - note[2], 0.0)
            up = 0.0 if note is None else max(note[1] - tip[1],
                                              tip[1] - note[3], 0.0)
            span = math.hypot(across, up)
            if span > REACH:
                faults.append("  AU LOIN     %-21s note a %.0f mm de sa fleche"
                              % (name_a, span))
            else:
                landed.append("  repere %-20s pointe en %6.1f %6.1f  dans %s,"
                              " note a %2.0f mm"
                              % (name_a, tip[0], tip[1], host, span))
    # Header first. Written the other way round the leaders of a page came out
    # above its own title, under the title of the page before it.
    out.append("=== %s : %d elements, %d defauts"
               % (page.Name, len(boxes), len(faults)))
    out.extend(close)
    out.extend(landed)
    for item_name, kind, box, _ in sorted(boxes, key=lambda row: row[2][0]):
        out.append("  %-6s %-22s x %6.1f a %6.1f   y %6.1f a %6.1f"
                   % (kind, item_name, box[0], box[2], box[1], box[3]))
    out.extend(faults)
App.closeDocument(document.Name)
io.open(os.path.join(directory, "mise_en_page.txt"), "w",
        encoding="utf-8").write("\n".join(out) + "\n")
