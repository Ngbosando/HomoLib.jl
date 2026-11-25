"""Check a drawn candidate: the profile its shaft measures, and what its sheets say.

Run against the rebuilt document so the numbers on the drawing can be checked
against the solid they were taken from rather than against the intent.
"""
import io
import os
import sys

import FreeCAD as App

REPORT = []


def print(*parts):
    REPORT.append(" ".join(str(part) for part in parts))


def main():
    directory = os.environ["HOMOLIB_DRAWING_DIR"]
    name = os.path.basename(directory)
    document = App.openDocument(os.path.join(directory, name + ".FCStd"))
    shaft = next(item for item in document.Objects
                 if hasattr(item, "Shape") and item.Label.startswith("Arbre"))
    shape = shaft.Shape
    box = shape.BoundBox
    axis = (box.ZMin + box.ZMax) / 2.0
    print("MASSE %.4f kg" % (shape.Volume * 7850.0e-9))
    print("LONGUEUR %.2f" % box.XLength)
    step = 0.25
    station = box.XMin + 0.05
    previous = None
    while station < box.XMax:
        # Measured off the bounding box of the section and not off its vertices:
        # a full circle carries one vertex, at its seam, and that seam sits at
        # whatever angle the kernel left it, so sampling vertices reports a
        # radius that depends on how the solid was built.
        section = shape.slice(App.Vector(1, 0, 0), station)
        radius = 0.0
        for wire in section:
            limits = wire.BoundBox
            radius = max(radius, limits.ZMax - axis, axis - limits.ZMin)
        diameter = round(2.0 * radius, 2)
        if previous is None or abs(diameter - previous[0]) > 0.02:
            if previous is not None:
                print("  O%-7.2f %8.2f -> %8.2f" % (previous[0], previous[1],
                                                    station - step))
            previous = (diameter, station - step if previous else box.XMin)
        station += step
    print("  O%-7.2f %8.2f -> %8.2f" % (previous[0], previous[1], box.XMax))
    # The slot for the tab of the washer, measured where it actually is rather
    # than where it was asked for: width across the thread and depth under it.
    # Looked for at whichever end carries the thread, and not at the right hand
    # one: a shaft retained at the left has its slot at x = 0, and a probe that
    # only reads the far end reports no slot on a shaft that has one.
    section = []
    for end in (box.XMax - 3.0, box.XMin + 3.0):
        section = shape.slice(App.Vector(1, 0, 0), end)
        if any(edge.Curve.__class__.__name__ == "Line"
               for wire in section for edge in wire.Edges):
            break
    if section:
        # The slot is the only thing on this section that is not round, so it is
        # measured where the outline stops being round: the flat pair of walls
        # four millimetres apart, and the floor between them.
        walls = [edge for wire in section for edge in wire.Edges
                 if edge.Curve.__class__.__name__ == "Line"]
        floors = [edge for edge in walls
                  if abs(edge.Vertexes[0].Point.z - edge.Vertexes[-1].Point.z) < 1.0e-6]
        if floors:
            floor = max(edge.Vertexes[0].Point.z for edge in floors)
            width = max(abs(edge.Vertexes[0].Point.y - edge.Vertexes[-1].Point.y)
                        for edge in floors)
            print("RAINURE largeur %.2f  fond a O%.2f  profondeur %.2f"
                  % (width, 2.0 * (floor - axis),
                     max(wire.BoundBox.ZMax for wire in section) - floor))
    # What the sheets say in words, listed beside what the solid measures: the
    # two have to agree, and a note that quotes a groove the shape does not have
    # is the failure this tool exists to catch.
    print("")
    for page in [item for item in document.Objects
                 if item.isDerivedFrom("TechDraw::DrawPage")]:
        print("--- " + page.Name)
        for view in page.Views:
            if view.isDerivedFrom("TechDraw::DrawViewAnnotation"):
                print("  [%s] %s" % (view.Name, " | ".join(view.Text)))
    App.closeDocument(document.Name)
    io.open(os.path.join(directory, "controle.txt"), "w",
            encoding="utf-8").write(chr(10).join(REPORT))


main()
sys.exit(0)
