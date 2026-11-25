"""Refresh only the shaft solids in an existing candidate FreeCAD document.

This is used when a shaft feature is corrected without rebuilding or relaying
out the assembly and exploded TechDraw pages.  The assembled shaft and its
exploded copy receive the same generated shape; no part placement or page
position is changed.
"""

import os
import sys
import tomllib
from pathlib import Path

import FreeCAD as App

import generate_assembly as assembly


def main():
    directory = Path(os.environ.get("HOMOLIB_DRAWING_DIR", "")).resolve()
    if not directory.is_dir():
        raise RuntimeError("Set HOMOLIB_DRAWING_DIR to a candidate directory.")

    with open(directory / "candidate.toml", "rb") as stream:
        config = tomllib.load(stream)
    candidate = config["candidate"]
    geometry = config["geometry_m"]
    ranges = config["ranges_m"]
    pulley = config["pulley_interface_m"]
    identifier = candidate["id"]

    document = App.openDocument(str(directory / (identifier + ".FCStd")))
    try:
        shape = assembly.build_shaft(
            geometry, pulley, ranges, candidate,
            assembly.mm(geometry["axis_height"]),
        )
        if shape.isNull() or not shape.isValid() or len(shape.Solids) != 1:
            raise RuntimeError("The regenerated shaft is not one valid solid.")

        shaft = document.getObject("Shaft")
        if shaft is None:
            raise RuntimeError("The FreeCAD document has no Shaft object.")
        shaft.Shape = shape

        apart = document.getObject("ShaftApart")
        if apart is not None:
            placement = apart.Placement
            apart.Shape = shape.copy()
            apart.Placement = placement

        document.recompute()
        document.save()
        print("[shaft] refreshed Shaft%s in %s without changing page layouts" %
              (" and ShaftApart" if apart is not None else "", identifier))
    finally:
        App.closeDocument(document.Name)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        import traceback
        sys.stderr.write("[shaft] ERROR: %r\n" % (error,))
        traceback.print_exc(file=sys.stderr)
        raise
