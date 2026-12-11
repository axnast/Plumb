#!/usr/bin/env python3
"""Merge a resumed gate run and publish the results.

The gate's C1 sample and C2 corpus are run by the Rust corpus runner in
chunks (see `run_gate.py`); this script merges the chunk outputs, scores
them against the OCP oracle (C1) and the analytic expected volumes (C2),
and writes the same report format as `run_gate.py`.

Usage::
    python eval/finish_gate.py
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_gate import ROOT, RUNNER, run_oracle, score  # noqa: E402


def read_jsonl(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def main() -> int:
    corpus = ROOT / "eval" / "corpus"
    sample = read_jsonl(corpus / "C1-sample.jsonl")
    plumb = read_jsonl(corpus / "C1-sample-plumb.jsonl") + read_jsonl(corpus / "C1-rest-plumb.jsonl")
    oracle = run_oracle(sample)
    references = {
        cid: resp["volume"] for cid, resp in oracle.items() if resp.get("ok") and "volume" in resp
    }
    c1_scored = score(plumb, references, 1e-6)
    by_mode: dict[str, Counter] = {}
    mode_of = {c["id"]: c.get("mode", "?") for c in sample}
    for outcome in c1_scored["cases"]:
        by_mode.setdefault(mode_of.get(outcome["id"], "?"), Counter())[outcome["verdict"]] += 1

    torture = json.loads((ROOT / "corpus" / "torture" / "cases.json").read_text(encoding="utf-8"))
    runnable = [c for c in torture if "must-reject" not in c.get("tags", [])]
    c2_plumb = read_jsonl(corpus / "torture" / "runner-plumb2.jsonl")
    c2_references = {c["id"]: c["expected"]["volume"] for c in runnable if "volume" in c["expected"]}
    c2_scored = score(c2_plumb, c2_references, 1e-6)

    # Must-reject probes: each invalid spec as `a` must fail to build.
    probes = [
        {"id": c["id"], "a": c["request"]["a"], "b": c["request"]["b"] or c["request"]["a"], "boolean": "union"}
        for c in torture
        if "must-reject" in c.get("tags", [])
    ]
    probe_path = corpus / "torture" / "probe-all.jsonl"
    probe_out = corpus / "torture" / "probe-all-out.jsonl"
    with probe_path.open("w", encoding="utf-8") as handle:
        for row in probes:
            handle.write(json.dumps(row) + "\n")
    subprocess.run([str(RUNNER), str(probe_path), str(probe_out)], check=True)
    rejected = sum(1 for row in read_jsonl(probe_out) if row["status"] == "error")

    report = {
        "rel_tol": 1e-6,
        "stride": 25,
        "c1": {
            "sampled": len(sample),
            "counts": c1_scored["counts"],
            "by_mode": {m: dict(c) for m, c in sorted(by_mode.items())},
            "failures": [o for o in c1_scored["cases"] if o["verdict"] != "pass"][:100],
        },
        "c2": {
            "total": len(runnable),
            "counts": c2_scored["counts"],
            "must_reject_rejected": rejected,
            "must_reject_total": len(probes),
            "failures": [o for o in c2_scored["cases"] if o["verdict"] != "pass"][:100],
        },
    }
    digest = hashlib.sha256(json.dumps(report, sort_keys=True).encode("utf-8")).hexdigest()[:12]
    out_dir = ROOT / "eval" / "results"
    (out_dir / f"gate-{digest}.json").write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")

    lines = [
        "# Phase 5 corpus gate (5.7)",
        "",
        "Relative volume tolerance: `1e-06`.",
        "",
        f"C1 sample: {len(sample)} of 2000 cases (stride 25).",
    ]
    for verdict, count in sorted(report["c1"]["counts"].items()):
        lines.append(f"- {verdict}: {count}")
    lines += ["", "| mode | pass | plumb-error | volume-mismatch | no-reference |", "|---|---|---|---|---|"]
    for mode, counts in report["c1"]["by_mode"].items():
        lines.append(
            f"| {mode} | {counts.get('pass', 0)} | {counts.get('plumb-error', 0)} "
            f"| {counts.get('volume-mismatch', 0)} | {counts.get('no-reference', 0)} |"
        )
    lines.append("")
    lines.append(
        f"C2 torture: {len(runnable)} runnable cases, {rejected}/{len(probes)} must-reject rejected."
    )
    for verdict, count in sorted(report["c2"]["counts"].items()):
        lines.append(f"- {verdict}: {count}")
    lines.append("")
    (out_dir / f"gate-{digest}.md").write_text("\n".join(lines), encoding="utf-8")
    print("C1:", report["c1"]["counts"])
    print("C2:", report["c2"]["counts"], "must-reject rejected:", rejected)
    print(f"wrote eval/results/gate-{digest}.{{json,md}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
