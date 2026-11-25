"""Whether the keyway is actually drawn on the elevation, and not only measured.

A slot on the top of a shaft seen from the front projects as its two end walls
and its floor. If none of those edges is in the view, the sheet dimensions a
feature it never shows, and a shop is told how wide and how deep without being
shown what or where.
"""
import io
import os

import FreeCAD as App

directory = os.environ["HOMOLIB_DRAWING_DIR"]
name = os.path.basename(directory.rstrip("/\\"))
document = App.openDocument(os.path.join(directory, name + ".FCStd"))
shaft = document.getObject("Shaft")
shape = shaft.Shape
axis = shape.BoundBox.ZLength  # placeholder, real axis read from the flats below

flats = []
for face in shape.Faces:
    if face.Surface.__class__.__name__ != "Plane":
        continue
    if abs(face.normalAt(0.0, 0.0).z) < 0.99:
        continue
    box = face.BoundBox
    flats.append((box.XMin, box.XMax, box.YLength, box.ZMin))
flats.sort()
out = ["faces plates horizontales du solide (rainures) :"]
for start, stop, width, floor in flats:
    out.append("   x %8.3f a %8.3f   largeur %6.2f   fond z %7.3f"
               % (start, stop, width, floor))

# A document straight from the generator carries the solids and no sheets, so
# the elevation is absent. Reading it anyway raised, the file from the run
# before stayed on disk, and it was read back as though it were current.
view = document.getObject("ShaftElevation")
edges = view.getVisibleEdges() if view is not None else []
out.append("")
out.append("vue de face : %d aretes visibles" % len(edges))
# Les aretes d une vue sont deja en millimetres de papier, centrees sur la vue.
# Les comparer a des abscisses modele donne des correspondances fortuites.
scale = float(view.Scale) if view is not None else 1.0
middle = (shape.BoundBox.XMin + shape.BoundBox.XMax) / 2.0
def paper(model):
    return (model - middle) * scale
for start, stop, width, floor in flats:
    a, b = paper(start), paper(stop)
    near = [e for e in edges if a - 1.0 <= e.BoundBox.XMin <= b + 1.0
            and e.BoundBox.XMax <= b + 1.0]
    out.append("   entaille x %.1f a %.1f (papier %.1f a %.1f) : %d aretes"
               % (start, stop, a, b, len(near)))
    for e in near[:4]:
        out.append("      %-14s longueur %6.2f   x %7.2f a %7.2f   y %7.2f a %7.2f"
                   % (e.Curve.__class__.__name__, e.Length,
                      e.BoundBox.XMin, e.BoundBox.XMax,
                      e.BoundBox.YMin, e.BoundBox.YMax))
App.closeDocument(document.Name)
io.open(os.path.join(directory, "rainure.txt"), "w",
        encoding="utf-8").write("\n".join(out) + "\n")
