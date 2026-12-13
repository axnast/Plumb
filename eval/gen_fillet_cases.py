#!/usr/bin/env python3
"""Generate the Phase 6 fillet gate corpus against OpenCascade (OCP).

Each case rebuilds one solid in OCC, finds the target straight edge by its
endpoint coordinates, fillets it with ``BRepFilletAPI_MakeFillet``, and
records the resulting volume. The recorded spec is sufficient to rebuild
the same solid in Rust (see ``crates/ops/tests/fillet_gate.rs``):

- ``box_edge``:  ``size`` (centred box, like ``box_brep``), ``edge`` endpoints.
- ``wedge`` / ``lprism_reflex``: ``profile`` (XY polygon) extruded ``depth``
  along +Z, ``edge`` endpoints.
- ``slanted_prism``: ``profile`` extruded ``prism_depth`` and translated by
  ``prism_offset``, intersected with a centred ``slab_size`` box rotated
  ``slab_angle_rad`` about X through the origin, ``edge`` endpoints.

Edge selection mapping: OCC edges are matched purely geometrically
(endpoints within 1e-6, order-insensitive), exactly the predicate the Rust
checker uses (edge midpoint proximity plus endpoint agreement). OCC has no
stable edge names/indices across builds, so coordinates are the contract.

Usage::

    python eval/gen_fillet_cases.py [--out corpus/fillet/cases.json]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from importlib import metadata
from pathlib import Path

from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakePrism
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

ROOT = Path(__file__).resolve().parent.parent
PROTOCOL_VERSION = 1
ENDPOINT_TOL = 1e-6

SQRT2 = math.sqrt(2.0)
SQRT3 = math.sqrt(3.0)
WEDGE_PROFILE = [[0.0, 0.0], [2.0, 0.0], [1.0, SQRT3]]
L_PROFILE = [
    [0.0, 0.0],
    [3.0, 0.0],
    [3.0, 1.0],
    [1.0, 1.0],
    [1.0, 3.0],
    [0.0, 3.0],
]
SQUARE_PROFILE = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]


def volume(shape) -> float:
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    return props.Mass()


def box_centered(size):
    sx, sy, sz = size
    return BRepPrimAPI_MakeBox(gp_Pnt(-sx / 2, -sy / 2, -sz / 2), sx, sy, sz).Shape()


def prism(profile, depth):
    polygon = BRepBuilderAPI_MakePolygon()
    for x, y in profile:
        polygon.Add(gp_Pnt(float(x), float(y), 0.0))
    polygon.Close()
    face = BRepBuilderAPI_MakeFace(polygon.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0.0, 0.0, float(depth))).Shape()


def transform(shape, trsf):
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


def build_solid(spec: dict):
    kind = spec["kind"]
    if kind == "box_edge":
        return box_centered(spec["size"])
    if kind in ("wedge", "lprism_reflex"):
        return prism(spec["profile"], spec["depth"])
    if kind == "slanted_prism":
        body = prism(spec["profile"], spec["prism_depth"])
        offset = gp_Trsf()
        ox, oy, oz = spec["prism_offset"]
        offset.SetTranslation(gp_Vec(float(ox), float(oy), float(oz)))
        body = transform(body, offset)
        slab = box_centered(spec["slab_size"])
        rotation = gp_Trsf()
        rotation.SetRotation(
            gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0)),
            float(spec["slab_angle_rad"]),
        )
        slab = transform(slab, rotation)
        op = BRepAlgoAPI_Common(body, slab)
        op.Build()
        if not op.IsDone():
            raise RuntimeError("slanted prism intersection failed")
        return op.Shape()
    raise ValueError(f"unsupported kind {kind!r}")


def _pt(p):
    return (round(p.X(), 9), round(p.Y(), 9), round(p.Z(), 9))


def find_edge(shape, a, b):
    """Find the straight OCC edge with endpoints ``a``/``b`` (any order)."""
    wanted = {tuple(float(v) for v in a), tuple(float(v) for v in b)}
    explorer = TopExp_Explorer(shape, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge(explorer.Current())
        curve = BRepAdaptor_Curve(edge)
        if str(curve.GetType()).endswith("GeomAbs_Line"):
            p0 = _pt(curve.Value(curve.FirstParameter()))
            p1 = _pt(curve.Value(curve.LastParameter()))
            for cand, other in ((p0, p1), (p1, p0)):
                if all(abs(cand[i] - a[i]) <= ENDPOINT_TOL and
                       abs(other[i] - b[i]) <= ENDPOINT_TOL for i in range(3)):
                    return edge
        explorer.Next()
    raise RuntimeError(f"edge {a} -> {b} not found")


def run_case(spec: dict) -> dict:
    shape = build_solid(spec)
    before = volume(shape)
    edge = find_edge(shape, spec["edge"]["a"], spec["edge"]["b"])
    maker = BRepFilletAPI_MakeFillet(shape)
    maker.Add(float(spec["radius"]), edge)
    filleted = maker.Shape()
    after = volume(filleted)
    case = dict(spec)
    case["occ_volume_before"] = before
    case["occ_volume"] = after
    case["occ_valid"] = bool(BRepCheck_Analyzer(filleted).IsValid())
    case["occ_is_done"] = bool(maker.IsDone())
    mid = [(float(spec["edge"]["a"][i]) + float(spec["edge"]["b"][i])) / 2.0
           for i in range(3)]
    case["edge"] = {**spec["edge"], "midpoint": mid}
    if not case["occ_valid"] or not after > 0.0:
        raise RuntimeError(f"{spec['name']}: OCC fillet invalid or non-positive volume")
    print(f"{spec['name']:28s} before={before:.12g} occ={after:.12g} "
          f"valid={case['occ_valid']} is_done={case['occ_is_done']}")
    return case


def case_specs() -> list[dict]:
    cube = [2.0, 2.0, 2.0]
    dz = 2.0 * SQRT2
    specs = [
        {"name": "box_edge_r04", "kind": "box_edge", "size": cube,
         "radius": 0.4, "edge": {"a": [1.0, 1.0, -1.0], "b": [1.0, 1.0, 1.0]}},
        {"name": "box_edge_r015", "kind": "box_edge", "size": cube,
         "radius": 0.15, "edge": {"a": [1.0, 1.0, -1.0], "b": [1.0, 1.0, 1.0]}},
        {"name": "box_edge_horizontal_r03", "kind": "box_edge", "size": cube,
         "radius": 0.3, "edge": {"a": [-1.0, 1.0, 1.0], "b": [1.0, 1.0, 1.0]}},
        {"name": "wedge_60_r03", "kind": "wedge", "profile": WEDGE_PROFILE,
         "depth": 2.0, "radius": 0.3,
         "edge": {"a": [2.0, 0.0, 0.0], "b": [2.0, 0.0, 2.0]}},
        {"name": "wedge_60_r05", "kind": "wedge", "profile": WEDGE_PROFILE,
         "depth": 2.0, "radius": 0.5,
         "edge": {"a": [2.0, 0.0, 0.0], "b": [2.0, 0.0, 2.0]}},
        {"name": "lprism_reflex_r04", "kind": "lprism_reflex", "profile": L_PROFILE,
         "depth": 2.0, "radius": 0.4,
         "edge": {"a": [1.0, 1.0, 0.0], "b": [1.0, 1.0, 2.0]}},
        {"name": "lprism_reflex_r025", "kind": "lprism_reflex", "profile": L_PROFILE,
         "depth": 2.0, "radius": 0.25,
         "edge": {"a": [1.0, 1.0, 0.0], "b": [1.0, 1.0, 2.0]}},
        {"name": "slanted_prism_r04", "kind": "slanted_prism",
         "profile": SQUARE_PROFILE, "prism_depth": 10.0,
         "prism_offset": [0.0, 0.0, -5.0], "slab_size": [8.0, 8.0, 4.0],
         "slab_angle_rad": math.pi / 4.0, "radius": 0.4,
         "edge": {"a": [1.0, 1.0, 1.0 - dz], "b": [1.0, 1.0, 1.0 + dz]}},
        {"name": "slanted_prism_r015", "kind": "slanted_prism",
         "profile": SQUARE_PROFILE, "prism_depth": 10.0,
         "prism_offset": [0.0, 0.0, -5.0], "slab_size": [8.0, 8.0, 4.0],
         "slab_angle_rad": math.pi / 4.0, "radius": 0.15,
         "edge": {"a": [1.0, 1.0, 1.0 - dz], "b": [1.0, 1.0, 1.0 + dz]}},
    ]
    return specs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path,
                        default=ROOT / "corpus" / "fillet" / "cases.json")
    args = parser.parse_args()
    try:
        ocp_version = metadata.version("cadquery-ocp")
    except metadata.PackageNotFoundError:
        ocp_version = "unknown"
    cases = [run_case(spec) for spec in case_specs()]
    payload = {
        "protocol_version": PROTOCOL_VERSION,
        "ocp_version": ocp_version,
        "cases": cases,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {len(cases)} cases to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
