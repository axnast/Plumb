#!/usr/bin/env python3
"""Deterministic case generator for the Plumb evaluation protocol.

A case is fully determined by ``SHA256("<namespace>/<index>")``, so the corpus
is reproducible in any language and on any platform. See ``docs/EVAL_PROTOCOL.md``.

Usage::

    python eval/gen_cases.py --namespace C1 --count 2000 --out eval/corpus/C1.jsonl
    python eval/gen_cases.py --namespace C5 --count 400 --ids
    python eval/gen_cases.py --verify eval/heldout/manifest.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

GENERATOR_VERSION = 1

# Primitive families that the Phase 2/3 oracle protocol knows about.
PRIMITIVES = ("box", "cylinder", "sphere", "cone", "torus")
BOOLEANS = ("union", "subtract", "intersect")

# Configuration modes. The first ten are adversarial placements; 10 and 11 are
# free random poses. Each cycle of 12 indices therefore samples one of each.
MODES = (
    "identical",
    "disjoint",
    "nested",
    "coaxial",
    "coplanar",
    "tangent",
    "vertex-to-vertex",
    "offset-1e-7",
    "offset-1e-6",
    "offset-1e-5",
    "rotated",
    "random",
)

OFFSETS = {"offset-1e-7": 1e-7, "offset-1e-6": 1e-6, "offset-1e-5": 1e-5}


class Stream:
    """A tiny deterministic byte stream: SHA256 in counter mode."""

    def __init__(self, seed: bytes) -> None:
        self._seed = seed
        self._counter = 0
        self._buffer = b""

    def u64(self) -> int:
        if len(self._buffer) < 8:
            block = hashlib.sha256(
                self._seed + self._counter.to_bytes(8, "big")
            ).digest()
            self._counter += 1
            self._buffer += block
        value = int.from_bytes(self._buffer[:8], "big")
        self._buffer = self._buffer[8:]
        return value

    def unit(self) -> float:
        """Uniform in [0, 1)."""
        return self.u64() / 2**64

    def between(self, low: float, high: float) -> float:
        return low + (high - low) * self.unit()

    def choice(self, values):
        return values[self.u64() % len(values)]

    def sign(self) -> float:
        return -1.0 if self.u64() & 1 else 1.0

    def unit_vector(self) -> list[float]:
        # Marsaglia's method, rejection-sampled from the same stream.
        while True:
            x = self.between(-1.0, 1.0)
            y = self.between(-1.0, 1.0)
            z = self.between(-1.0, 1.0)
            norm = math.sqrt(x * x + y * y + z * z)
            if 0.1 < norm <= 1.0:
                return [x / norm, y / norm, z / norm]


def case_id(namespace: str, index: int) -> str:
    return f"{namespace}/{index:06d}"


def stream_for(namespace: str, index: int) -> Stream:
    return Stream(hashlib.sha256(case_id(namespace, index).encode("utf-8")).digest())


def random_primitive(stream: Stream, kind: str) -> dict:
    """A primitive centred at the origin, in millimetres."""
    if kind == "box":
        params = {
            "dx": round(stream.between(1.0, 50.0), 6),
            "dy": round(stream.between(1.0, 50.0), 6),
            "dz": round(stream.between(1.0, 50.0), 6),
        }
    elif kind == "cylinder":
        params = {
            "r": round(stream.between(1.0, 20.0), 6),
            "h": round(stream.between(1.0, 40.0), 6),
        }
    elif kind == "cone":
        params = {
            "r1": round(stream.between(0.5, 15.0), 6),
            "r2": round(stream.between(0.5, 15.0), 6),
            "h": round(stream.between(1.0, 30.0), 6),
        }
    elif kind == "sphere":
        params = {"r": round(stream.between(1.0, 20.0), 6)}
    elif kind == "torus":
        major = round(stream.between(5.0, 30.0), 6)
        params = {
            "R": major,
            "r": round(stream.between(0.5, 0.4 * major), 6),
        }
    else:  # pragma: no cover - guarded by PRIMITIVES
        raise ValueError(f"unknown primitive {kind!r}")
    return {"type": kind, "params": params}


def identity_transform() -> dict:
    return {
        "translation": [0.0, 0.0, 0.0],
        "axis": [0.0, 0.0, 1.0],
        "angle": 0.0,
        "scale": 1.0,
    }


def random_transform(stream: Stream) -> dict:
    return {
        "translation": [
            round(stream.between(-40.0, 40.0), 6),
            round(stream.between(-40.0, 40.0), 6),
            round(stream.between(-40.0, 40.0), 6),
        ],
        "axis": [round(c, 12) for c in stream.unit_vector()],
        "angle": round(stream.between(-math.pi, math.pi), 12),
        "scale": 1.0,
    }


def translated(x: float, y: float, z: float) -> dict:
    transform = identity_transform()
    transform["translation"] = [x, y, z]
    return transform


def max_dimension(spec: dict) -> float:
    params = spec["params"]
    candidates = [
        params.get("dx"),
        params.get("dy"),
        params.get("dz"),
        params.get("h"),
        2.0 * params.get("r", 0.0),
        2.0 * params.get("R", 0.0) + 2.0 * params.get("r", 0.0),
    ]
    return max(value for value in candidates if value is not None)


def build_case(namespace: str, index: int) -> dict:
    stream = stream_for(namespace, index)
    mode = MODES[index % len(MODES)]

    # Choice of a is always free, so failures are not concentrated in one type.
    kind = stream.choice(PRIMITIVES)
    a = random_primitive(stream, kind)
    a["transform"] = random_transform(stream)
    kind_b = stream.choice(PRIMITIVES)
    b = random_primitive(stream, kind_b)
    b["transform"] = random_transform(stream)
    boolean = stream.choice(BOOLEANS)
    notes = mode

    if mode == "identical":
        b = json.loads(json.dumps(a))
        boolean = stream.choice(("union", "subtract", "intersect"))
    elif mode == "disjoint":
        span = max_dimension(a) + max_dimension(b)
        b["transform"] = translated(span * 2.0, 0.0, 0.0)
    elif mode == "nested":
        b = json.loads(json.dumps(a))
        b["type"] = a["type"]
        b["params"] = {
            key: round(value * 0.5, 6) for key, value in a["params"].items()
        }
        b["transform"] = json.loads(json.dumps(a["transform"]))
        boolean = stream.choice(("subtract", "intersect"))
    elif mode == "coaxial":
        a = random_primitive(stream, "cylinder")
        a["transform"] = identity_transform()
        b = random_primitive(stream, stream.choice(("cylinder", "cone")))
        b["transform"] = translated(
            0.0, 0.0, round(stream.between(-10.0, 10.0), 6)
        )
    elif mode == "coplanar":
        a = random_primitive(stream, "box")
        b = random_primitive(stream, "box")
        b["transform"] = translated(
            round(stream.between(-0.9, 0.9) * a["params"]["dx"], 6),
            round(stream.between(-0.9, 0.9) * a["params"]["dy"], 6),
            0.0,
        )
    elif mode == "tangent":
        a = random_primitive(stream, "sphere")
        b = random_primitive(stream, "sphere")
        distance = a["params"]["r"] + b["params"]["r"]
        b["transform"] = translated(distance, 0.0, 0.0)
    elif mode == "vertex-to-vertex":
        a = random_primitive(stream, "box")
        b = random_primitive(stream, "box")
        b["transform"] = translated(
            (a["params"]["dx"] + b["params"]["dx"]) / 2.0,
            (a["params"]["dy"] + b["params"]["dy"]) / 2.0,
            (a["params"]["dz"] + b["params"]["dz"]) / 2.0,
        )
    elif mode in OFFSETS:
        delta = OFFSETS[mode]
        a = random_primitive(stream, "box")
        b = json.loads(json.dumps(a))
        direction = stream.choice(("x", "y", "z"))
        shift = {"x": [0.0, 0.0, 0.0], "y": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 0.0]}
        shift[direction] = [
            a["params"]["dx"] + delta,
            a["params"]["dy"] + delta,
            a["params"]["dz"] + delta,
        ]
        b["transform"] = translated(*shift[direction])
    elif mode == "rotated":
        # Same primitive, small rotation: exercises near-tangent curved surface
        # intersections without leaving the supported coordinate range.
        b = json.loads(json.dumps(a))
        axis = stream.unit_vector()
        b["transform"] = {
            "translation": [
                round(stream.between(-5.0, 5.0), 6),
                round(stream.between(-5.0, 5.0), 6),
                round(stream.between(-5.0, 5.0), 6),
            ],
            "axis": [round(c, 12) for c in axis],
            "angle": round(stream.between(-0.35, 0.35), 12),
            "scale": 1.0,
        }
    # "random": leave the free random poses in place.

    return {
        "id": case_id(namespace, index),
        "generator": GENERATOR_VERSION,
        "mode": mode,
        "notes": notes,
        "a": a,
        "b": b,
        "boolean": boolean,
    }


def case_ids(namespace: str, count: int) -> list[str]:
    return [case_id(namespace, index) for index in range(count)]


def case_list_hash(namespace: str, count: int) -> str:
    payload = "\n".join(case_ids(namespace, count)) + "\n"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def heldout_manifest(count: int = 400, torture: int = 40, abc: int = 50) -> dict:
    return {
        "protocol": "1.0",
        "namespace": "C5",
        "generator": "eval/gen_cases.py",
        "generator_version": GENERATOR_VERSION,
        "count": count + torture + abc,
        "synthetic": {
            "namespace": "C5",
            "count": count,
            "case_list_sha256": case_list_hash("C5", count),
        },
        "torture": {
            "source": "corpus/torture/cases.json",
            "count": torture,
            "selection": "first 40 cases in file order after Phase 8 freeze",
        },
        "abc": {
            "source": "eval/manifests/C3-manifest.json",
            "count": abc,
            "selection": "SHA256(filename) in the top 20% of the frozen C3 manifest",
        },
        "sealed": "2026-12-08",
        "rules": [
            "Do not generate, read or debug C5 cases before the Phase 8 gate.",
            "Verify case_list_sha256 before the run.",
            "Run once, publish regardless of outcome; rerunning burns the split.",
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Plumb deterministic case generator")
    parser.add_argument("--namespace", default="C1")
    parser.add_argument("--count", type=int, default=2000)
    parser.add_argument("--out", type=Path, help="write JSON-lines cases here")
    parser.add_argument("--ids", action="store_true", help="print case ids only")
    parser.add_argument(
        "--case-list-hash",
        action="store_true",
        help="print SHA256 of the case-id list",
    )
    parser.add_argument(
        "--write-heldout-manifest",
        type=Path,
        help="write eval/heldout/manifest.json from the frozen rule",
    )
    parser.add_argument(
        "--verify",
        type=Path,
        help="verify the synthetic case-list hash in a held-out manifest",
    )
    args = parser.parse_args()

    if args.verify:
        manifest = json.loads(args.verify.read_text(encoding="utf-8"))
        synthetic = manifest["synthetic"]
        actual = case_list_hash(synthetic["namespace"], synthetic["count"])
        expected = synthetic["case_list_sha256"]
        ok = actual == expected
        print(f"{'ok' if ok else 'MISMATCH'} {actual}")
        return 0 if ok else 1

    if args.write_heldout_manifest:
        manifest = heldout_manifest()
        args.write_heldout_manifest.parent.mkdir(parents=True, exist_ok=True)
        args.write_heldout_manifest.write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )
        print(f"wrote {args.write_heldout_manifest}")
        return 0

    if args.case_list_hash:
        print(case_list_hash(args.namespace, args.count))
        return 0

    if args.ids:
        for identifier in case_ids(args.namespace, args.count):
            print(identifier)
        return 0

    if args.out is None:
        parser.error("one of --out, --ids, --case-list-hash, --verify or "
                     "--write-heldout-manifest is required")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="\n") as handle:
        for index in range(args.count):
            handle.write(json.dumps(build_case(args.namespace, index), sort_keys=True))
            handle.write("\n")
    print(f"wrote {args.count} case(s) to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
