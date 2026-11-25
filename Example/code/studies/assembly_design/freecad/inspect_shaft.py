"""The small features of a shaft, which is where a mesh fails.

A solid the kernel calls valid can still carry a face a few microns across or an
edge shorter than the mesher's own tolerance. Neither shows in a volume, a
diameter or a bounding box, and the mesher reports them only as overlapping
facets on two surface numbers that mean nothing outside its own run. So the
faces and edges are listed by size, smallest first, with where they sit.
"""
import io
import os

import FreeCAD as App

directory = os.environ["HOMOLIB_DRAWING_DIR"]
name = os.path.basename(directory.rstrip("/\\"))
document = App.openDocument(os.path.join(directory, name + ".FCStd"))
shaft = document.getObject("Shaft")
shape = shaft.Shape
out = ["solide valide : %s, volume %.3f mm3, %d faces, %d aretes"
       % (shape.isValid(), shape.Volume, len(shape.Faces), len(shape.Edges))]

faces = sorted(enumerate(shape.Faces), key=lambda pair: pair[1].Area)
out.append("--- plus petites faces")
for index, face in faces[:8]:
    box = face.BoundBox
    out.append("  face %3d  aire %10.4f mm2  x %8.3f a %8.3f  type %s"
               % (index, face.Area, box.XMin, box.XMax,
                  face.Surface.__class__.__name__))

edges = sorted(enumerate(shape.Edges), key=lambda pair: pair[1].Length)
out.append("--- plus courtes aretes")
for index, edge in edges[:8]:
    box = edge.BoundBox
    out.append("  arete %3d  longueur %8.4f mm  x %8.3f a %8.3f  type %s"
               % (index, edge.Length, box.XMin, box.XMax,
                  edge.Curve.__class__.__name__))

App.closeDocument(document.Name)
io.open(os.path.join(directory, "solide.txt"), "w",
        encoding="utf-8").write("\n".join(out) + "\n")
