#!/usr/bin/env python3
"""OpenCascade oracle for Plumb differential tests.

Reads JSON-lines requests on stdin, writes JSON-lines responses on stdout.
Primitives are centred at the origin. See README.md for the protocol.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from importlib import metadata

try:
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepPrimAPI import (
        BRepPrimAPI_MakeBox,
        BRepPrimAPI_MakeCone,
        BRepPrimAPI_MakeCylinder,
        BRepPrimAPI_MakeSphere,
        BRepPrimAPI_MakeTorus,
    )
    from OCP.GProp import GProp_GProps
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer
    from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
except ImportError as exc:  # pragma: no cover - dependency error path
    print(f"error: cannot import OCP ({exc}); see oracle/README.md", file=sys.stderr)
    raise SystemExit(2) from exc


PROTOCOL_VERSION = "1"


def _vec(values: list[float]) -> tuple[float, float, float]:
    if len(values) != 3:
        raise ValueError("expected a 3-element vector")
    return (float(values[0]), float(values[1]), float(values[2]))


def _rotation_matrix(axis: list[float], angle: float) -> list[list[float]]:
    x, y, z = _vec(axis)
    norm = math.sqrt(x * x + y * y + z * z)
    if norm == 0.0:
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    x, y, z = x / norm, y / norm, z / norm
    c, s = math.cos(angle), math.sin(angle)
    t = 1.0 - c
    return [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]


def _transform(shape, transform: dict | None):
    if not transform:
        return shape
    r = _rotation_matrix(transform.get("axis", [0.0, 0.0, 1.0]), float(transform.get("angle", 0.0)))
    s = float(transform.get("scale", 1.0))
    t = _vec(transform.get("translation", [0.0, 0.0, 0.0]))
    trsf = gp_Trsf()
    trsf.SetValues(
        r[0][0] * s, r[0][1] * s, r[0][2] * s, t[0],
        r[1][0] * s, r[1][1] * s, r[1][2] * s, t[1],
        r[2][0] * s, r[2][1] * s, r[2][2] * s, t[2],
    )
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


def _params(spec: dict) -> dict:
    params = spec.get("params", {})
    if not isinstance(params, dict):
        raise ValueError("params must be an object")
    return params


def make_solid(spec: dict):
    kind = spec.get("type")
    p = _params(spec)
    if kind == "box":
        dx, dy, dz = float(p["dx"]), float(p["dy"]), float(p["dz"])
        shape = BRepPrimAPI_MakeBox(gp_Pnt(-dx / 2, -dy / 2, -dz / 2), dx, dy, dz).Shape()
    elif kind == "cylinder":
        r, h = float(p["r"]), float(p["h"])
        axis = gp_Ax2(gp_Pnt(0.0, 0.0, -h / 2), gp_Dir(0.0, 0.0, 1.0))
        shape = BRepPrimAPI_MakeCylinder(axis, r, h).Shape()
    elif kind == "cone":
        r1, r2, h = float(p["r1"]), float(p["r2"]), float(p["h"])
        axis = gp_Ax2(gp_Pnt(0.0, 0.0, -h / 2), gp_Dir(0.0, 0.0, 1.0))
        shape = BRepPrimAPI_MakeCone(axis, r1, r2, h).Shape()
    elif kind == "sphere":
        shape = BRepPrimAPI_MakeSphere(float(p["r"])).Shape()
    elif kind == "torus":
        axis = gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0))
        shape = BRepPrimAPI_MakeTorus(axis, float(p["R"]), float(p["r"])).Shape()
    else:
        raise ValueError(f"unsupported primitive type: {kind!r}")
    return _transform(shape, spec.get("transform"))


def _boolean(a, b, kind: str):
    if kind == "union":
        op = BRepAlgoAPI_Fuse(a, b)
    elif kind == "subtract":
        op = BRepAlgoAPI_Cut(a, b)
    elif kind == "intersect":
        op = BRepAlgoAPI_Common(a, b)
    else:
        raise ValueError(f"unsupported boolean: {kind!r}")
    op.Build()
    if not op.IsDone():
        raise RuntimeError(f"boolean {kind} failed")
    return op.Shape()


def _count(shape, kind) -> int:
    explorer = TopExp_Explorer(shape, kind)
    count = 0
    while explorer.More():
        count += 1
        explorer.Next()
    return count


def measure(shape) -> dict:
    volume_props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume_props)
    area_props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, area_props)
    return {
        "volume": volume_props.Mass(),
        "area": area_props.Mass(),
        "valid": bool(BRepCheck_Analyzer(shape).IsValid()),
        "solids": _count(shape, TopAbs_SOLID),
        "faces": _count(shape, TopAbs_FACE),
        "edges": _count(shape, TopAbs_EDGE),
    }


def handle(request: dict) -> dict:
    if request.get("op") == "version":
        try:
            version = metadata.version("cadquery-ocp")
        except metadata.PackageNotFoundError:  # pragma: no cover
            version = "unknown"
        return {"ok": True, "protocol": PROTOCOL_VERSION, "ocp": version}
    if request.get("op") != "props":
        raise ValueError(f"unsupported op: {request.get('op')!r}")

    a = make_solid(request["a"])
    b_spec = request.get("b")
    if b_spec:
        b = make_solid(b_spec)
        kind = request.get("boolean")
        if not kind:
            raise ValueError("b requires a boolean kind")
        shape = _boolean(a, b, kind)
    else:
        shape = a

    result = measure(shape)
    result["ok"] = True
    return result


def self_test() -> int:
    cases = [
        (
            {"type": "box", "params": {"dx": 10, "dy": 20, "dz": 30}},
            6000.0,
            2 * (10 * 20 + 10 * 30 + 20 * 30),
        ),
        (
            {"type": "cylinder", "params": {"r": 5, "h": 10}},
            math.pi * 25 * 10,
            2 * math.pi * 25 + 2 * math.pi * 5 * 10,
        ),
        (
            {"type": "sphere", "params": {"r": 3}},
            4.0 / 3.0 * math.pi * 27,
            4 * math.pi * 9,
        ),
        (
            {"type": "torus", "params": {"R": 10, "r": 2}},
            2 * math.pi**2 * 10 * 4,
            4 * math.pi**2 * 10 * 2,
        ),
    ]
    failures = 0
    for spec, volume, area in cases:
        measured = measure(make_solid(spec))
        dv = abs(measured["volume"] - volume) / max(abs(volume), 1e-12)
        da = abs(measured["area"] - area) / max(abs(area), 1e-12)
        ok = dv < 1e-6 and da < 1e-6 and measured["valid"]
        print(
            f"{spec['type']:8s} volume rel={dv:.3e} area rel={da:.3e} "
            f"valid={measured['valid']} {'ok' if ok else 'FAIL'}"
        )
        failures += 0 if ok else 1
    print(f"self-test: {'ok' if failures == 0 else f'{failures} failure(s)'}")
    return 0 if failures == 0 else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Plumb OpenCascade oracle")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        return self_test()

    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        started = time.perf_counter()
        request_id = None
        try:
            request = json.loads(line)
            request_id = request.get("id")
            response = handle(request)
        except Exception as exc:  # noqa: BLE001 - protocol boundary
            response = {"ok": False, "error": str(exc)}
        response["id"] = request_id
        response["elapsed_ms"] = (time.perf_counter() - started) * 1000.0
        print(json.dumps(response), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
