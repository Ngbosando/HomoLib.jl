"""Every piece of lettering on a sheet, by page, by view and by position.

Written to answer two questions the DXF export cannot. It carries only part of
the text, so a repetition seen there may be an artefact of the export and one
absent from it may still be on the drawing; and it carries no page coordinates,
so a note that has drifted off its view and into the title block looks in the
export exactly like a note that landed where it was meant to.
"""
import io
import os

import FreeCAD as App

SKIP = ("DrawViewPart", "DrawViewSection", "DrawViewDetail", "DrawProjGroup",
        "DrawProjGroupItem", "DrawSVGTemplate")

directory = os.environ["HOMOLIB_DRAWING_DIR"]
name = os.path.basename(directory.rstrip("/\\"))
document = App.openDocument(os.path.join(directory, name + ".FCStd"))
out = []
for page in document.Objects:
    if page.TypeId != "TechDraw::DrawPage":
        continue
    out.append("=== %s" % page.Name)
    for item in page.Views:
        kind = item.TypeId.rsplit("::", 1)[-1]
        if kind in SKIP:
            box = getattr(item, "Shape", None)
            reach = ""
            if hasattr(item, "getVisibleEdges"):
                pass
            out.append("  %-20s %-14s %7.1f %7.1f  [vue, echelle %.2f]"
                       % (kind, "", float(item.X), float(item.Y),
                          float(getattr(item, "Scale", 1.0))))
            continue
        owner = getattr(item, "References2D", None)
        host = owner[0][0].Name if owner else ""
        if hasattr(item, "FormatSpec"):
            shown = "%-12s %s" % (item.FormatSpec, item.Type)
        elif hasattr(item, "Text"):
            shown = " / ".join(item.Text)
        else:
            shown = item.Name
        out.append("  %-20s %-14s %7.1f %7.1f  %s"
                   % (kind, host, float(item.X), float(item.Y), shown))
App.closeDocument(document.Name)
io.open(os.path.join(directory, "textes.txt"), "w",
        encoding="utf-8").write("\n".join(out) + "\n")
