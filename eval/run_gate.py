#!/usr/bin/env python3
"""Phase 5 corpus gate driver (5.7).

Runs Plumb (Rust corpus runner, release build) and the OCP oracle over the
same cases and compares volumes:

* C1: deterministic sample of the generated corpus (``--stride``).
* C2: the hand-authored torture corpus (``eval/gen_torture.py``), scored
  against its analytic expected volumes, with the oracle as a cross-check.

Writes a JSON report and a Markdown table under ``eval/results/``. A case
passes when Plumb produces a valid solid (or a legitimate empty result)
whose volume agrees with the reference within ``--rel-tol`` (default 1e-6).

Usage::

    python eval/run_gate.py [--stride 10] [--rel-tol 1e-6] [--skip-c1] [--skip-c2]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RUNNER = ROOT / "target" / "release" / "examples" / "corpus_runner.exe"
ORACLE = ROOT / "oracle" / "ocp_oracle.py"


def read_jsonl(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def write_jsonl(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(json.dumps(row, sort_keys=True) + "\n")


def run_plumb(cases_path: Path, out_path: Path) -> list[dict]:
    subprocess.run([str(RUNNER), str(cases_path), str(out_path)], check=True)
    return read_jsonl(out_path)


def run_oracle(cases: list[dict]) -> dict[str, dict]:
    process = subprocess.Popen(
        [sys.executable, str(ORACLE)],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
        encoding="utf-8",
    )
    assert process.stdin is not None and process.stdout is not None
    results: dict[str, dict] = {}
    for case in cases:
        request = {"id": case["id"], "op": "props", "a": case["a"], "b": case["b"], "boolean": case["boolean"]}
        process.stdin.write(json.dumps(request) + "\n")
        process.stdin.flush()
        response = json.loads(process.stdout.readline())
        results[case["id"]] = response
    process.stdin.close()
    process.wait()
    return results


def agree(plumb_volume: float | None, reference: float) -> bool:
    if plumb_volume is None:
        return False
    return abs(plumb_volume - reference) / max(abs(reference), 1e-18) <= 1e-6 + 1e-12


def score(rows: list[dict], references: dict[str, float], rel_tol: float) -> dict:
    outcomes = []
    for row in rows:
        cid = row["id"]
        reference = references.get(cid)
        if reference is None:
            verdict = "no-reference"
        elif row["status"] == "error":
            verdict = "plumb-error"
        elif row["volume"] is None:
            verdict = "plumb-error"
        else:
            rel = abs(row["volume"] - reference) / max(abs(reference), 1e-18)
            verdict = "pass" if rel <= rel_tol else "volume-mismatch"
            row = {**row, "rel_error": rel}
        outcomes.append({**row, "verdict": verdict, "reference": reference})
    counts = Counter(o["verdict"] for o in outcomes)
    return {"total": len(outcomes), "counts": dict(counts), "cases": outcomes}


def main() -> int:
    parser = argparse.ArgumentParser(description="Plumb Phase 5 corpus gate")
    parser.add_argument("--stride", type=int, default=10, help="run every Nth C1 case")
    parser.add_argument("--rel-tol", type=float, default=1e-6)
    parser.add_argument("--skip-c1", action="store_true")
    parser.add_argument("--skip-c2", action="store_true")
    args = parser.parse_args()

    report: dict = {"rel_tol": args.rel_tol, "stride": args.stride}

    if not args.skip_c1:
        c1_path = ROOT / "eval" / "corpus" / "C1.jsonl"
        if not c1_path.exists():
            subprocess.run(
                [sys.executable, str(ROOT / "eval" / "gen_cases.py"), "--namespace", "C1",
                 "--count", "2000", "--out", str(c1_path)],
                check=True,
            )
        all_cases = read_jsonl(c1_path)
        sample = all_cases[:: args.stride]
        sample_path = ROOT / "eval" / "corpus" / "C1-sample.jsonl"
        write_jsonl(sample_path, sample)
        plumb = run_plumb(sample_path, ROOT / "eval" / "corpus" / "C1-sample-plumb.jsonl")
        oracle = run_oracle(sample)
        references = {
            cid: resp["volume"]
            for cid, resp in oracle.items()
            if resp.get("ok") and "volume" in resp
        }
        # Empty intersections: oracle reports ~0 volume; Plumb "empty" agrees.
        scored = score(plumb, references, args.rel_tol)
        by_mode: dict[str, Counter] = {}
        mode_of = {c["id"]: c.get("mode", "?") for c in sample}
        for outcome in scored["cases"]:
            by_mode.setdefault(mode_of.get(outcome["id"], "?"), Counter())[outcome["verdict"]] += 1
        report["c1"] = {
            "sampled": len(sample),
            "of": len(all_cases),
            "counts": scored["counts"],
            "by_mode": {mode: dict(counts) for mode, counts in sorted(by_mode.items())},
            "failures": [o for o in scored["cases"] if o["verdict"] != "pass"][:100],
        }
        print("C1:", report["c1"]["counts"], "of", len(sample))

    if not args.skip_c2:
        torture_path = ROOT / "corpus" / "torture" / "cases.json"
        if not torture_path.exists():
            subprocess.run([sys.executable, str(ROOT / "eval" / "gen_torture.py")], check=True)
        torture = json.loads(torture_path.read_text(encoding="utf-8"))
        runnable = [c for c in torture if "must-reject" not in c.get("tags", [])]
        runner_cases = []
        for c in runnable:
            boolean = c["request"].get("boolean")
            b_spec = c["request"].get("b")
            if boolean is None:
                # Single-primitive props case: union with itself has the
                # primitive's volume.
                boolean = "union"
                b_spec = c["request"]["a"]
            runner_cases.append(
                {"id": c["id"], "a": c["request"]["a"], "b": b_spec, "boolean": boolean}
            )
        cases_path = ROOT / "eval" / "corpus" / "torture" / "runner-cases.jsonl"
        write_jsonl(cases_path, runner_cases)
        plumb = run_plumb(cases_path, ROOT / "eval" / "corpus" / "torture" / "runner-plumb.jsonl")
        references = {c["id"]: c["expected"]["volume"] for c in runnable if "volume" in c["expected"]}
        scored = score(plumb, references, args.rel_tol)
        # must-reject: Plumb must error while building the primitive.
        rejected = 0
        for entry in torture:
            if "must-reject" in entry.get("tags", []):
                spec = entry["request"]["a"]
                probe = ROOT / "eval" / "corpus" / "torture" / "probe.jsonl"
                write_jsonl(probe, [{"id": entry["id"], "a": spec, "b": entry["request"]["b"], "boolean": "union"}])
                out = run_plumb(probe, ROOT / "eval" / "corpus" / "torture" / "probe-out.jsonl")
                if out and out[0]["status"] == "error":
                    rejected += 1
        report["c2"] = {
            "total": len(runnable),
            "counts": scored["counts"],
            "must_reject_rejected": rejected,
            "must_reject_total": sum(1 for c in torture if "must-reject" in c.get("tags", [])),
            "failures": [o for o in scored["cases"] if o["verdict"] != "pass"][:100],
        }
        print("C2:", report["c2"]["counts"], "must-reject rejected:", rejected)

    digest = hashlib.sha256(json.dumps(report, sort_keys=True).encode("utf-8")).hexdigest()[:12]
    out_dir = ROOT / "eval" / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / f"gate-{digest}.json").write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")

    lines = ["# Phase 5 corpus gate (5.7)", "", f"Relative volume tolerance: `{args.rel_tol:g}`.", ""]
    if "c1" in report:
        c1 = report["c1"]
        lines.append(f"C1 sample: {c1['sampled']} of {c1['of']} cases (stride {args.stride}).")
        for verdict, count in sorted(c1["counts"].items()):
            lines.append(f"- {verdict}: {count}")
        lines.append("")
        lines.append("| mode | pass | plumb-error | volume-mismatch | no-reference |")
        lines.append("|---|---|---|---|---|")
        for mode, counts in c1["by_mode"].items():
            lines.append(
                f"| {mode} | {counts.get('pass', 0)} | {counts.get('plumb-error', 0)} "
                f"| {counts.get('volume-mismatch', 0)} | {counts.get('no-reference', 0)} |"
            )
        lines.append("")
    if "c2" in report:
        c2 = report["c2"]
        lines.append(f"C2 torture: {c2['total']} runnable cases, "
                     f"{c2['must_reject_rejected']}/{c2['must_reject_total']} must-reject rejected.")
        for verdict, count in sorted(c2["counts"].items()):
            lines.append(f"- {verdict}: {count}")
        lines.append("")
    (out_dir / f"gate-{digest}.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote eval/results/gate-{digest}.{{json,md}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
