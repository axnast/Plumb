#!/usr/bin/env python3
"""Hand-authored C2 torture corpus with analytic expected volumes.

Every case has a closed-form volume (box overlaps, coaxial cylinder/box,
sphere identities), so the corpus does not depend on the oracle for its
expected values. Cases tagged ``must-reject`` describe invalid input that
Plumb must reject while building the primitive.

Usage::
    python eval/gen_torture.py --out eval/corpus/torture/cases.json
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


def spec(kind: str, params: dict, translation=(0.0, 0.0, 0.0)) -> dict:
    return {
        "type": kind,
        "params": params,
        "transform": {
            "translation": list(translation),
            "axis": [0.0, 0.0, 1.0],
            "angle": 0.0,
            "scale": 1.0,
        },
    }


def box(dx, dy, dz, at=(0.0, 0.0, 0.0)):
    return spec("box", {"dx": dx, "dy": dy, "dz": dz}, at)


def case(cid, tags, a, b, boolean, volume):
    return {
        "id": cid,
        "tags": tags,
        "request": {"op": "props", "a": a, "b": b, "boolean": boolean},
        "expected": {"volume": volume, "valid": True},
    }


def overlap1d(a_lo, a_hi, b_lo, b_hi):
    return max(0.0, min(a_hi, b_hi) - max(a_lo, b_lo))


def box_box_volume(a_size, a_at, b_size, b_at, boolean):
    vol = 1.0
    for size_a, at_a, size_b, at_b in zip(a_size, a_at, b_size, b_at):
        vol *= overlap1d(at_a - size_a / 2, at_a + size_a / 2, at_b - size_b / 2, at_b + size_b / 2)
    va = a_size[0] * a_size[1] * a_size[2]
    vb = b_size[0] * b_size[1] * b_size[2]
    return {"union": va + vb - vol, "intersect": vol, "subtract": va - vol}[boolean]


def build() -> list[dict]:
    cases: list[dict] = []

    def add(cid, tags, a, b, boolean, volume):
        cases.append(case(cid, tags, a, b, boolean, volume))

    # identical (20): same box, all three operations cycle.
    for i in range(20):
        size = (2.0 + 0.3 * i, 3.0, 2.5)
        at = (0.4 * i, 0.0, 0.0)
        big = size[0] * size[1] * size[2]
        for boolean, vol in (("union", big), ("intersect", big), ("subtract", 0.0)):
            add(f"C2/identical-{i}-{boolean}", ["identical"], box(*size, at), box(*size, at), boolean, vol)
    cases = cases[:20]

    # disjoint (20)
    for i in range(20):
        size = (2.0, 2.0, 2.0)
        at_b = (12.0 + i, 0.0, 0.0)
        boolean = ("union", "intersect", "subtract")[i % 3]
        vol = box_box_volume(size, (0, 0, 0), size, at_b, boolean)
        add(f"C2/disjoint-{i}", ["disjoint"], box(*size), box(*size, at_b), boolean, vol)

    # nested (20)
    for i in range(20):
        outer, inner = (6.0, 6.0, 6.0), (3.0, 3.0, 3.0)
        at_b = (0.25 * i, 0.0, 0.0)
        boolean = ("subtract", "intersect", "union")[i % 3]
        vol = box_box_volume(outer, (0, 0, 0), inner, at_b, boolean)
        add(f"C2/nested-{i}", ["nested"], box(*outer), box(*inner, at_b), boolean, vol)

    # coplanar (30): shared z range, offset in x/y.
    for i in range(30):
        a_size, b_size = (4.0, 4.0, 2.0), (3.0, 5.0, 2.0)
        at_b = (0.3 * i - 4.0, 0.2 * i - 2.5, 0.0)
        boolean = ("intersect", "union", "subtract")[i % 3]
        vol = box_box_volume(a_size, (0, 0, 0), b_size, at_b, boolean)
        add(f"C2/coplanar-{i}", ["coplanar"], box(*a_size), box(*b_size, at_b), boolean, vol)

    # vertex-to-vertex (20): boxes touching at one corner.
    for i in range(20):
        size = (2.0, 3.0, 4.0)
        at_b = (size[0], size[1], size[2])
        boolean = ("intersect", "union", "subtract")[i % 3]
        vol = box_box_volume(size, (0, 0, 0), size, at_b, boolean)
        add(f"C2/vertex-{i}", ["vertex-vertex"], box(*size), box(*size, at_b), boolean, vol)

    # tangent spheres (20): externally tangent pairs.
    for i in range(20):
        r = 1.5 + 0.1 * i
        sphere_v = 4.0 / 3.0 * math.pi * r**3
        boolean = ("union", "intersect", "subtract")[i % 3]
        vol = {"union": 2 * sphere_v, "intersect": 0.0, "subtract": sphere_v}[boolean]
        add(
            f"C2/tangent-{i}",
            ["tangent"],
            spec("sphere", {"r": r}),
            spec("sphere", {"r": r}, (2 * r, 0.0, 0.0)),
            boolean,
            vol,
        )

    # coaxial cylinder/box (20): box contains the cylinder cross-section over
    # the overlapping z range.
    for i in range(20):
        r, h = 2.0, 6.0
        half = 1.0 + 0.2 * (i % 5)  # box half-height 1..1.8 < h/2=3
        cyl = spec("cylinder", {"r": r, "h": h})
        blk = box(10.0, 10.0, 2 * half)
        inter = math.pi * r * r * 2 * half
        cyl_v = math.pi * r * r * h
        box_v = 10.0 * 10.0 * 2 * half
        boolean = ("intersect", "subtract", "union")[i % 3]
        vol = {"intersect": inter, "subtract": cyl_v - inter, "union": cyl_v + box_v - inter}[boolean]
        add(f"C2/coaxial-{i}", ["coaxial"], cyl, blk, boolean, vol)

    # thin-wall (20): thin box slab cutting a block.
    for i in range(20):
        thick = 0.05 * (i % 4 + 1)
        a_size = (4.0, 4.0, 4.0)
        b_size = (thick, 6.0, 6.0)
        at_b = (1.0, 0.0, 0.0)
        boolean = ("subtract", "intersect", "union")[i % 3]
        vol = box_box_volume(a_size, (0, 0, 0), b_size, at_b, boolean)
        add(f"C2/thin-wall-{i}", ["thin-wall"], box(*a_size), box(*b_size, at_b), boolean, vol)

    # near-coincident offsets (20): box shifted by 1e-6-ish slivers.
    for i in range(20):
        delta = (1e-6, 5e-6, 1e-5, 1e-4)[i % 4]
        size = (2.0, 2.0, 2.0)
        at_b = (2.0 + delta, 0.0, 0.0)  # faces separated by delta, no overlap
        boolean = ("union", "intersect", "subtract")[i % 3]
        vol = box_box_volume(size, (0, 0, 0), size, at_b, boolean)
        add(f"C2/near-coincident-{i}", ["near-coincident"], box(*size), box(*size, at_b), boolean, vol)

    # sliver overlaps (20): one box overlapping the other by a sliver.
    for i in range(20):
        delta = (1e-4, 1e-3, 1e-2)[i % 3]
        size = (3.0, 3.0, 3.0)
        at_b = (3.0 - delta, 0.0, 0.0)
        boolean = ("intersect", "union")[i % 2]
        vol = box_box_volume(size, (0, 0, 0), size, at_b, boolean)
        add(f"C2/sliver-{i}", ["sliver"], box(*size), box(*size, at_b), boolean, vol)

    # must-reject (10): invalid dimensions must fail on the Plumb side.
    bad_specs = [
        spec("box", {"dx": 0.0, "dy": 2.0, "dz": 2.0}),
        spec("box", {"dx": 2.0, "dy": -1.0, "dz": 2.0}),
        spec("cylinder", {"r": 0.0, "h": 2.0}),
        spec("cylinder", {"r": 2.0, "h": -1.0}),
        spec("cone", {"r1": 0.0, "r2": 1.0, "h": 2.0}),
        spec("cone", {"r1": 1.0, "r2": 2.0, "h": 0.0}),
        spec("sphere", {"r": 0.0}),
        spec("sphere", {"r": -2.0}),
        spec("torus", {"R": 0.0, "r": 1.0}),
        spec("torus", {"R": 3.0, "r": 0.0}),
    ]
    for i, bad in enumerate(bad_specs):
        entry = case(f"C2/must-reject-{i}", ["must-reject"], bad, box(2.0, 2.0, 2.0), "union", 0.0)
        entry["expected"] = {"error": "invalid dimension"}
        cases.append(entry)

    return cases


TARGETS = {
    "coplanar": 30,
    "vertex-vertex": 20,
    "tangent": 20,
    "coaxial": 20,
    "thin-wall": 20,
    "near-coincident": 20,
    "nested": 20,
    "disjoint": 20,
    "identical": 20,
    "sliver": 20,
    "must-reject": 10,
}


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate the C2 torture corpus")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "corpus" / "torture" / "cases.json",
    )
    args = parser.parse_args()
    existing: list[dict] = []
    if args.out.exists():
        existing = json.loads(args.out.read_text(encoding="utf-8"))
    counts: dict[str, int] = {}
    for entry in existing:
        for tag in entry.get("tags", []):
            counts[tag] = counts.get(tag, 0) + 1
    have_ids = {entry["id"] for entry in existing}
    added = 0
    for entry in build():
        tag = entry["tags"][0]
        if entry["id"] in have_ids or counts.get(tag, 0) >= TARGETS[tag]:
            continue
        existing.append(entry)
        counts[tag] = counts.get(tag, 0) + 1
        added += 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(existing, indent=1) + "\n", encoding="utf-8")
    print(f"appended {added} C2 cases ({len(existing)} total) to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
