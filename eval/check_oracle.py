#!/usr/bin/env python3
"""Run the hand-authored torture cases against the OpenCascade oracle.

The oracle is optional for contributors (results are cached), but this script is
used in the nightly differential job. Cases tagged ``must-reject`` describe
Plumb-side validation and are skipped: OCCT happily accepts out-of-range input.

Usage::

    python eval/check_oracle.py
    python eval/check_oracle.py --cases corpus/torture/cases.json --rel-tol 1e-9
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cases",
        type=Path,
        default=ROOT / "corpus" / "torture" / "cases.json",
    )
    parser.add_argument(
        "--oracle",
        type=Path,
        default=ROOT / "oracle" / "ocp_oracle.py",
    )
    parser.add_argument(
        "--python",
        default=sys.executable,
        help="interpreter that has the OCP bindings installed",
    )
    parser.add_argument("--rel-tol", type=float, default=1e-6)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    cases = json.loads(args.cases.read_text(encoding="utf-8"))
    process = subprocess.Popen(
        [args.python, str(args.oracle)],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
        encoding="utf-8",
    )
    assert process.stdin is not None and process.stdout is not None

    measured = 0
    skipped = 0
    failures = 0
    for case in cases:
        if "must-reject" in case.get("tags", []):
            skipped += 1
            continue
        expected = case.get("expected", {})
        if "error" in expected:
            skipped += 1
            continue

        request = {"id": case["id"], **case["request"]}
        process.stdin.write(json.dumps(request) + "\n")
        process.stdin.flush()
        response = json.loads(process.stdout.readline())
        measured += 1

        problems: list[str] = []
        if not response.get("ok"):
            problems.append(response.get("error", "oracle failed"))
        else:
            expected_volume = expected.get("volume")
            if expected_volume is not None:
                actual = response["volume"]
                scale = max(abs(expected_volume), 1e-12)
                relative = abs(actual - expected_volume) / scale
                if relative > args.rel_tol:
                    problems.append(
                        f"volume {actual:.12g} vs {expected_volume:.12g} "
                        f"(rel {relative:.2e} > {args.rel_tol:.0e})"
                    )
            for key in ("valid", "solids"):
                if key in expected and response.get(key) != expected[key]:
                    problems.append(
                        f"{key} {response.get(key)!r} != {expected[key]!r}"
                    )

        if problems:
            failures += 1
            print(f"FAIL {case['id']}: {'; '.join(problems)}")
        else:
            volume = response.get("volume")
            suffix = f" volume={volume:.9g}" if volume is not None else ""
            print(f"ok   {case['id']}{suffix}")

    process.stdin.close()
    process.wait()
    print(
        f"oracle check: {measured} measured, {skipped} skipped, "
        f"{failures} failure(s)"
    )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
