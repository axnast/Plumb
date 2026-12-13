#!/usr/bin/env python3
"""Generate the C3-style STEP corpus from OCCT (OCP), written by OCCT itself.

Writes AP214 STEP solids (via STEPControl_Writer) plus ``manifest.jsonl``
with the OCCT ``BRepGProp`` volume/area of each shape, so
``crates/io/src/step_read.rs`` tests can compare our import against OCCT's
own measurements. This is the counterpart of ``gen_cases.py`` (which writes
JSON case specs): the .step files here are whatever OCCT's STEP writer
actually emits (SURFACE_CURVE/SEAM_CURVE wrappers, VERTEX_LOOP poles, ...),
which is exactly what the Plumb reader must handle.

Usage (requires OCP, e.g. build123d's bindings)::

    python eval/gen_c3.py [--out eval/c3]

Units are millimetres; the STEP schema is pinned to AP214IS and units to MM
via Interface_Static so the output does not depend on viewer defaults.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_StepModelType, STEPControl_Writer
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt


def _mass(shape, volume: bool) -> float:
    props = GProp_GProps()
    if volume:
        BRepGProp.VolumeProperties_s(shape, props)
    else:
        BRepGProp.SurfaceProperties_s(shape, props)
    return props.Mass()


def _boolean(op_class, a, b):
    op = op_class(a, b)
    op.Build()
    if not op.IsDone():
        raise RuntimeError(f"boolean {op_class.__name__} failed")
    shape = op.Shape()
    # ShapeUpgrade / sewing are unnecessary: BRepAlgoAPI results from
    # primitives are solids OCCT's writer accepts as-is.
    return shape


def shapes():
    """(name, shape, description) for every corpus entry, in manifest order."""
    box = BRepPrimAPI_MakeBox(gp_Pnt(-10.0, -15.0, -20.0), 20.0, 30.0, 40.0).Shape()
    cylinder = BRepPrimAPI_MakeCylinder(2.0, 5.0).Shape()
    cone = BRepPrimAPI_MakeCone(1.0, 2.0, 3.0).Shape()
    sphere = BRepPrimAPI_MakeSphere(2.0).Shape()
    torus = BRepPrimAPI_MakeTorus(3.0, 1.0).Shape()

    # box - vertical through-hole (r=3) along z through the 20x20x20 box.
    hole_box = BRepPrimAPI_MakeBox(gp_Pnt(-10.0, -10.0, -10.0), 20.0, 20.0, 20.0).Shape()
    hole_cyl = BRepPrimAPI_MakeCylinder(
        gp_Ax2(gp_Pnt(0.0, 0.0, -15.0), gp_Dir(0.0, 0.0, 1.0)), 3.0, 30.0
    ).Shape()
    box_minus_cyl = _boolean(BRepAlgoAPI_Cut, hole_box, hole_cyl)

    # sphere(r=10) n box([-6,6]^3): box corners (dist ~10.39) lie outside the
    # sphere while face centres (dist 6) and edge midpoints (dist ~8.49) lie
    # inside, so the intersection keeps the box faces (clipped by sphere
    # circles) plus eight spherical corner patches bounded by circle arcs
    # meeting on the box edges. (A [-5,5]^3 box would lie wholly inside the
    # sphere and the intersection would just be the box.)
    inter_sphere = BRepPrimAPI_MakeSphere(10.0).Shape()
    inter_box = BRepPrimAPI_MakeBox(gp_Pnt(-6.0, -6.0, -6.0), 12.0, 12.0, 12.0).Shape()
    sphere_intersect_box = _boolean(BRepAlgoAPI_Common, inter_sphere, inter_box)

    return [
        ("box", box, "BRepPrimAPI_MakeBox 20x30x40 at (-10,-15,-20)"),
        ("cylinder", cylinder, "BRepPrimAPI_MakeCylinder r=2 h=5"),
        ("cone", cone, "BRepPrimAPI_MakeCone r1=1 r2=2 h=3 (frustum)"),
        ("sphere", sphere, "BRepPrimAPI_MakeSphere r=2"),
        ("torus", torus, "BRepPrimAPI_MakeTorus R=3 r=1"),
        ("box_minus_cylinder", box_minus_cyl, "box 20^3 minus cylinder r=3 through-hole along z"),
        ("sphere_intersect_box", sphere_intersect_box, "sphere r=10 intersect box [-6,6]^3"),
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate the OCCT STEP C3 corpus")
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "c3")
    args = parser.parse_args()

    # Pin schema/units for reproducibility (OCCT defaults vary by viewer).
    Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
    Interface_Static.SetCVal_s("write.step.unit", "MM")
    Interface_Static.SetIVal_s("write.step.version", 214)

    args.out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for name, shape, description in shapes():
        path = args.out / f"{name}.step"
        writer = STEPControl_Writer()
        status = writer.Transfer(shape, STEPControl_StepModelType.STEPControl_ManifoldSolidBrep)
        if status != IFSelect_RetDone:
            raise RuntimeError(f"Transfer failed for {name}: {status}")
        status = writer.Write(str(path))
        if status != IFSelect_RetDone:
            raise RuntimeError(f"Write failed for {name}: {status}")
        record = {
            "file": f"{name}.step",
            "description": description,
            "schema": "AP214IS",
            "unit": "MM",
            "volume": _mass(shape, volume=True),
            "area": _mass(shape, volume=False),
        }
        manifest.append(record)
        print(f"{record['file']}: volume={record['volume']!r} area={record['area']!r}")

    manifest_path = args.out / "manifest.jsonl"
    with manifest_path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in manifest:
            handle.write(json.dumps(record, sort_keys=True))
            handle.write("\n")
    print(f"wrote {len(manifest)} step file(s) + {manifest_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
