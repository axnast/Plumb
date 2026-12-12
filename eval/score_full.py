#!/usr/bin/env python3
"""Score a full-corpus (2000 case) gate run from sharded runner output.

Merges eval/corpus/full-shard-{0..5}.jsonl (produced by corpus_runner with
--stride 6 --offset k), queries the OCP oracle in parallel over subsets,
re-runs the C2 torture runner cases, and writes the same report format as
run_gate.py under eval/results/gate-<digest>.{json,md}.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_gate import ROOT, run_oracle, score  # noqa: E402

SHARDS = 6


def read_jsonl(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def oracle_subset(cases: list[dict]) -> dict[str, dict]:
    return run_oracle(cases)


def main() -> int:
    corpus = ROOT / "eval" / "corpus"
    all_cases = read_jsonl(corpus / "C1.jsonl")
    plumb: list[dict] = []
    for shard in range(SHARDS):
        plumb.extend(read_jsonl(corpus / f"full-shard-{shard}.jsonl"))
    by_id = {row["id"]: row for row in plumb}
    missing = [c["id"] for c in all_cases if c["id"] not in by_id]
    print(f"merged {len(plumb)} C1 rows; missing from shards: {len(missing)}")
    if missing:
        print("first missing:", missing[:5])

    subsets = [all_cases[i::SHARDS] for i in range(SHARDS)]
    oracle: dict[str, dict] = {}
    with ThreadPoolExecutor(max_workers=SHARDS) as pool:
        for part in pool.map(oracle_subset, subsets):
            oracle.update(part)
    references = {
        cid: resp["volume"]
        for cid, resp in oracle.items()
        if resp.get("ok") and "volume" in resp
    }
    print(f"oracle references: {len(references)}")
    scored = score(plumb, references, 1e-6)
    by_mode: dict[str, Counter] = {}
    mode_of = {c["id"]: c.get("mode", "?") for c in all_cases}
    for outcome in scored["cases"]:
        by_mode.setdefault(mode_of.get(outcome["id"], "?"), Counter())[outcome["verdict"]] += 1

    report: dict = {
        "rel_tol": 1e-6,
        "stride": 1,
        "c1": {
            "sampled": len(plumb),
            "of": len(all_cases),
            "counts": scored["counts"],
            "by_mode": {mode: dict(counts) for mode, counts in sorted(by_mode.items())},
            "failures": [o for o in scored["cases"] if o["verdict"] != "pass"][:500],
        },
    }
    print("C1:", report["c1"]["counts"], "of", len(plumb))
    for mode, counts in sorted(by_mode.items()):
        print(f"  {mode}: {dict(counts)}")

    # C2 torture, re-run with the same runner binary.
    torture = json.loads((ROOT / "corpus" / "torture" / "cases.json").read_text(encoding="utf-8"))
    runnable = [c for c in torture if "must-reject" not in c.get("tags", [])]
    runner_cases = []
    for c in runnable:
        boolean = c["request"].get("boolean")
        b_spec = c["request"].get("b")
        if boolean is None:
            boolean = "union"
            b_spec = c["request"]["a"]
        runner_cases.append({"id": c["id"], "a": c["request"]["a"], "b": b_spec, "boolean": boolean})
    cases_path = corpus / "torture" / "runner-cases.jsonl"
    cases_path.parent.mkdir(parents=True, exist_ok=True)
    cases_path.write_text(
        "".join(json.dumps(c, sort_keys=True) + "\n" for c in runner_cases), encoding="utf-8"
    )
    runner = ROOT / "target" / "release" / "examples" / "corpus_runner.exe"
    out_path = corpus / "torture" / "runner-plumb-full.jsonl"
    subprocess.run([str(runner), str(cases_path), str(out_path)], check=True)
    c2_plumb = read_jsonl(out_path)
    c2_references = {c["id"]: c["expected"]["volume"] for c in runnable if "volume" in c["expected"]}
    c2_scored = score(c2_plumb, c2_references, 1e-6)
    rejected = 0
    must_reject = [e for e in torture if "must-reject" in e.get("tags", [])]
    for entry in must_reject:
        spec = entry["request"]["a"]
        probe = corpus / "torture" / "probe.jsonl"
        probe.write_text(
            json.dumps({"id": entry["id"], "a": spec, "b": entry["request"]["b"], "boolean": "union"}) + "\n",
            encoding="utf-8",
        )
        out = corpus / "torture" / "probe-out.jsonl"
        subprocess.run([str(runner), str(probe), str(out)], check=True, capture_output=True)
        rows = read_jsonl(out)
        if rows and rows[0]["status"] == "error":
            rejected += 1
    report["c2"] = {
        "total": len(runnable),
        "counts": c2_scored["counts"],
        "must_reject_rejected": rejected,
        "must_reject_total": len(must_reject),
        "failures": [o for o in c2_scored["cases"] if o["verdict"] != "pass"][:100],
    }
    print("C2:", report["c2"]["counts"], "must-reject rejected:", rejected)

    digest = hashlib.sha256(json.dumps(report, sort_keys=True).encode("utf-8")).hexdigest()[:12]
    out_dir = ROOT / "eval" / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / f"gate-{digest}.json").write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")

    lines = ["# Phase 5 corpus gate (5.7) — full C1 run", "", "Relative volume tolerance: `1e-06`.", ""]
    c1 = report["c1"]
    lines.append(f"C1 full corpus: {c1['sampled']} of {c1['of']} cases (stride 1).")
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
