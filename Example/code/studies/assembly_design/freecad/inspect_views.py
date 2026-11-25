"""What a view actually draws, feature by feature.

A section can be right in every dimension and still show the wrong thing: a
keyway on the wrong side of the axis, a bore read as a notch, a slot missing
from the elevation altogether. None of that appears in a list of dimensions, so
the edges themselves are grouped and placed relative to the axis of the part.
"""
import io
import os

import FreeCAD as App

directory = os.environ["HOMOLIB_DRAWING_DIR"]
name = os.path.basename(directory.rstrip("/\\"))
document = App.openDocument(os.path.join(directory, name + ".FCStd"))
out = []
for view in document.Objects:
    if view.TypeId not in ("TechDraw::DrawViewPart", "TechDraw::DrawViewSection"):
        continue
    if not getattr(view, "Visibility", True):
        continue
    edges = view.getVisibleEdges()
    if not edges:
        continue
    box = edges[0].BoundBox
    for edge in edges[1:]:
        box.add(edge.BoundBox)
    middle = (box.YMin + box.YMax) / 2.0
    out.append("=== %s : %d aretes, x %.1f a %.1f, y %.1f a %.1f (milieu %.1f)"
               % (view.Name, len(edges), box.XMin, box.XMax,
                  box.YMin, box.YMax, middle))
    kinds = {}
    for edge in edges:
        kind = edge.Curve.__class__.__name__
        eb = edge.BoundBox
        side = "haut" if eb.YMin > middle + 0.2 else (
            "bas" if eb.YMax < middle - 0.2 else "axe")
        kinds.setdefault((kind, side), []).append(edge.Length)
    for (kind, side), lengths in sorted(kinds.items()):
        out.append("   %-10s %-5s  %2d aretes, longueurs %.2f a %.2f"
                   % (kind, side, len(lengths), min(lengths), max(lengths)))
App.closeDocument(document.Name)
io.open(os.path.join(directory, "vues.txt"), "w",
        encoding="utf-8").write("\n".join(out) + "\n")
