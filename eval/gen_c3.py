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

import math

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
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
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec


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


def _ax2(origin, axis=(0.0, 0.0, 1.0), ref=(1.0, 0.0, 0.0)):
    return gp_Ax2(gp_Pnt(*origin), gp_Dir(*axis), gp_Dir(*ref))


def _box_at(center, dx, dy, dz):
    corner = (center[0] - dx / 2.0, center[1] - dy / 2.0, center[2] - dz / 2.0)
    return BRepPrimAPI_MakeBox(gp_Pnt(*corner), dx, dy, dz).Shape()


def _cylinder(base_center, radius, height, axis=(0.0, 0.0, 1.0), ref=(1.0, 0.0, 0.0)):
    return BRepPrimAPI_MakeCylinder(_ax2(base_center, axis, ref), radius, height).Shape()


def _sphere(center, radius):
    return BRepPrimAPI_MakeSphere(_ax2(center), radius).Shape()


def _cone(base_center, r1, r2, height):
    return BRepPrimAPI_MakeCone(_ax2(base_center), r1, r2, height).Shape()


def _torus(center, major, minor):
    return BRepPrimAPI_MakeTorus(_ax2(center), major, minor).Shape()


def _transformed(shape, rotation_axis=None, angle_degrees=0.0, translation=(0.0, 0.0, 0.0)):
    """Rotate (about an axis through the origin) then translate a copy."""
    result = shape
    if rotation_axis is not None:
        trsf = gp_Trsf()
        axis = gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(*rotation_axis))
        trsf.SetRotation(axis, math.radians(angle_degrees))
        result = BRepBuilderAPI_Transform(result, trsf, True).Shape()
    if translation != (0.0, 0.0, 0.0):
        trsf = gp_Trsf()
        trsf.SetTranslation(gp_Vec(*translation))
        result = BRepBuilderAPI_Transform(result, trsf, True).Shape()
    return result


def _cast(shape, kind):
    # OCP 8 exposes TopoDS.Edge/ Face; older bindings suffixed the statics.
    caster = getattr(TopoDS, kind, None) or getattr(TopoDS, f"{kind}_s")
    return caster(shape)


def _unique_subshapes(shape, top_abs_kind, kind):
    """Distinct sub-shapes (by IsSame), in explorer order.

    OCP 8 no longer exports the TopTools indexed-map containers, and a
    plain TopExp_Explorer revisits each edge once per adjacent face.
    """
    out = []
    explorer = TopExp_Explorer(shape, top_abs_kind)
    while explorer.More():
        sub = _cast(explorer.Current(), kind)
        if not any(sub.IsSame(other) for other in out):
            out.append(sub)
        explorer.Next()
    return out


def _filleted_box(radius=2.0):
    box = _box_at((0.0, 0.0, 0.0), 20.0, 20.0, 20.0)
    maker = BRepFilletAPI_MakeFillet(box)
    for edge in _unique_subshapes(box, TopAbs_EDGE, "Edge"):
        maker.Add(radius, edge)
    maker.Build()
    if not maker.IsDone():
        raise RuntimeError("filleting the box failed")
    return maker.Shape()


def _chamfered_box(distance=2.0):
    box = _box_at((0.0, 0.0, 0.0), 20.0, 20.0, 20.0)
    edges = _unique_subshapes(box, TopAbs_EDGE, "Edge")
    # edge -> one adjacent face (chamfer distances are measured on it)
    adjacent_face = {}
    for face in _unique_subshapes(box, TopAbs_FACE, "Face"):
        for edge in _unique_subshapes(face, TopAbs_EDGE, "Edge"):
            for candidate in edges:
                if edge.IsSame(candidate):
                    adjacent_face.setdefault(id(candidate), (candidate, face))
    maker = BRepFilletAPI_MakeChamfer(box)
    for edge, face in adjacent_face.values():
        maker.Add(distance, distance, edge, face)
    maker.Build()
    if not maker.IsDone():
        raise RuntimeError("chamfering the box failed")
    return maker.Shape()


def _solid_count(shape):
    explorer = TopExp_Explorer(shape, TopAbs_SOLID)
    count = 0
    while explorer.More():
        count += 1
        explorer.Next()
    return count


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
        # -- Phase-8 analytic-subset expansion (booleans / transforms / dress-up)
        (
            "box_union_cylinder",
            _boolean(BRepAlgoAPI_Fuse, _box_at((0, 0, 0), 20, 20, 20), _cylinder((0, 0, -15), 5, 30)),
            "box 20^3 fuse cylinder r=5 h=30 along z (protrudes both faces)",
        ),
        (
            "box_intersect_cylinder",
            _boolean(BRepAlgoAPI_Common, _box_at((0, 0, 0), 20, 20, 20), _cylinder((0, 0, -15), 8, 30)),
            "box 20^3 intersect cylinder r=8 h=30 along z",
        ),
        (
            "sphere_minus_box",
            # A box centred inside the sphere would leave several disjoint
            # caps (its corners poke through the sphere); this offset box
            # (x >= 0, wider than the sphere) leaves one solid.
            _boolean(BRepAlgoAPI_Cut, _sphere((0, 0, 0), 10), _box_at((5, 0, 0), 10, 20, 20)),
            "sphere r=10 minus box 10x20x20 centred (5,0,0) (x>=0 half)",
        ),
        (
            "cylinder_intersect_sphere",
            _boolean(BRepAlgoAPI_Common, _cylinder((0, 0, -10), 5, 20), _sphere((0, 0, 2), 7)),
            "cylinder r=5 h=20 intersect sphere r=7 at (0,0,2) (lens)",
        ),
        (
            "cylinder_minus_sphere",
            # Offset sphere: a coaxial r=7 sphere would contain whole
            # cylinder cross-sections and sever it into two solids.
            _boolean(BRepAlgoAPI_Cut, _cylinder((0, 0, -10), 5, 20), _sphere((4, 0, 2), 6)),
            "cylinder r=5 h=20 minus sphere r=6 at (4,0,2)",
        ),
        (
            "cone_intersect_box",
            _boolean(BRepAlgoAPI_Common, _cone((0, 0, -8), 2, 9, 16), _box_at((2, 0, 0), 16, 16, 12)),
            "cone frustum r1=2 r2=9 h=16 intersect box 16x16x12 centred (2,0,0)",
        ),
        (
            # A centred slab would split the torus into two disjoint solids;
            # the side box leaves one connected (C-shaped) solid.
            "torus_minus_box",
            _boolean(BRepAlgoAPI_Cut, _torus((0, 0, 0), 6, 2), _box_at((4, 0, 0), 8, 20, 20)),
            "torus R=6 r=2 minus box 8x20x20 centred (4,0,0)",
        ),
        (
            "torus_intersect_box",
            _boolean(BRepAlgoAPI_Common, _torus((0, 0, 0), 6, 2), _box_at((0, 0, 1), 20, 20, 4)),
            "torus R=6 r=2 intersect box 20x20x4 centred (0,0,1)",
        ),
        (
            "sphere_union_box",
            _boolean(BRepAlgoAPI_Fuse, _sphere((8, 0, 0), 6), _box_at((0, 0, 0), 12, 12, 12)),
            "sphere r=6 at (8,0,0) fuse box 12^3",
        ),
        (
            "box_minus_sphere",
            _boolean(BRepAlgoAPI_Cut, _box_at((0, 0, 0), 24, 24, 24), _sphere((6, 0, 0), 10)),
            "box 24^3 minus sphere r=10 at (6,0,0) (pokes out +x face)",
        ),
        (
            "cone_minus_cylinder",
            _boolean(BRepAlgoAPI_Cut, _cone((0, 0, -8), 3, 10, 16), _cylinder((2, 0, -12), 3, 24)),
            "cone frustum r1=3 r2=10 h=16 minus cylinder r=3 at x=2 along z",
        ),
        (
            # Oblique cylinder/box-face intersections are ellipses: this is
            # the corpus case that exercises ELLIPSE master curves (the
            # filleted box below writes only lines/circles).
            "tilted_cylinder_intersect_box",
            _boolean(
                BRepAlgoAPI_Common,
                _box_at((0, 0, 0), 20, 20, 20),
                _cylinder(
                    (-15.0 / math.sqrt(2.0), 0.0, -15.0 / math.sqrt(2.0)),
                    5.0,
                    30.0,
                    axis=(1.0, 0.0, 1.0),
                    ref=(0.0, 1.0, 0.0),
                ),
            ),
            "box 20^3 intersect cylinder r=5 h=30 along (1,0,1) (ellipse edges)",
        ),
        (
            "rotated_box",
            _transformed(_box_at((0, 0, 0), 20, 14, 10), (1, 1, 1), 37.0, (5, -3, 2)),
            "box 20x14x10 rotated 37 deg about (1,1,1), translated (5,-3,2)",
        ),
        (
            "tilted_cylinder",
            _transformed(_cylinder((0, 0, -8), 4, 16), (1, 0, 0), 45.0, (3, 2, 1)),
            "cylinder r=4 h=16 rotated 45 deg about x, translated (3,2,1)",
        ),
        (
            "rotated_torus",
            _transformed(_torus((0, 0, 0), 6, 2), (1, 0, 0), 60.0, (-4, 5, 0)),
            "torus R=6 r=2 rotated 60 deg about x, translated (-4,5,0)",
        ),
        (
            "translated_cone",
            _transformed(_cone((0, 0, -5), 2, 6, 10), (0, 1, 0), 30.0, (7, -2, 3)),
            "cone frustum r1=2 r2=6 h=10 rotated 30 deg about y, translated (7,-2,3)",
        ),
        (
            "filleted_box",
            _filleted_box(2.0),
            "box 20^3, all 12 edges filleted r=2 (cylindrical fillets + spherical corners)",
        ),
        (
            "chamfered_box",
            _chamfered_box(2.0),
            "box 20^3, all 12 edges chamfered 2x2",
        ),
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
        # The corpus is single-solid by construction: a multi-solid result
        # (e.g. torus minus a centred slab) would need a different STEP
        # product structure than the reader's MANIFOLD_SOLID_BREP subset.
        if _solid_count(shape) != 1:
            raise RuntimeError(f"{name}: expected exactly one solid, got {_solid_count(shape)}")
        if _mass(shape, volume=True) <= 0.0 or _mass(shape, volume=False) <= 0.0:
            raise RuntimeError(f"{name}: non-positive volume/area")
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
