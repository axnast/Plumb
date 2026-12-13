#!/usr/bin/env python3
"""Phase 8 C5 held-out gate driver (harness only; run once, when authorised).

Mirrors ``eval/score_full.py``: shard the corpus through ``corpus_runner``
with ``--stride/--offset``, query the OCP oracle in parallel over subsets,
score Plumb volumes against oracle references at relative tolerance 1e-6
(the ``eval/run_gate.py`` / ``score_full.py`` convention), and write a report
under ``eval/results/c5-<corpus-sha256[:12]>.{json,md}``.

Protocol constraints (``docs/EVAL_PROTOCOL.md`` section 6, ``docs/C5.md``):

* This script refuses to do anything at all unless
  ``PLUMB_C5_GATE_AUTHORIZED=1`` is set in the environment. The check runs
  before any corpus or manifest file is read.
* Before running, the corpus file's SHA256 and case count are verified
  against its manifest (``eval/corpus/C5.manifest.json``, written by
  ``eval/gen_c5.py`` at generation time). Any mismatch aborts the run.
  For the default C5 corpus the file SHA256 must additionally match the
  pinned hash recorded below.
* Results files are never overwritten: if either output already exists the
  run aborts before the kernel or oracle is invoked.
* The run is performed once at the Phase 8 gate and published regardless of
  outcome. Do not tune on C5; see ``docs/C5.md``.

Scope: this harness scores the 400-case synthetic (C5-namespace) corpus
produced by ``eval/gen_c5.py``. It does not evaluate the torture (40) or ABC
(50) portions of the 490-case held-out split (protocol section 1), and it
does not measure the C3 thresholds; those are recorded as unevaluated below
rather than invented.

Thresholds are the pre-registered Phase 8 row of ``docs/EVAL_PROTOCOL.md``
section 3, encoded verbatim -- no new thresholds are introduced here.

Usage (Phase 8 gate only)::

    $env:PLUMB_C5_GATE_AUTHORIZED = "1"          # PowerShell
    python eval/c5_gate.py

Dry-run validation against a development corpus (not a gate run)::

    $env:PLUMB_C5_GATE_AUTHORIZED = "1"
    python eval/c5_gate.py --corpus <some-C1-sample.jsonl> \
        --results-dir <scratch-dir> --work-dir <scratch-dir>
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_gate import ROOT, run_oracle, score  # noqa: E402

AUTH_ENV_VAR = "PLUMB_C5_GATE_AUTHORIZED"
SHARDS = 6
REL_TOL_DEFAULT = 1e-6  # run_gate.py / score_full.py convention (protocol section 3, Phase 5 row: OCC agreement within 1e-6)

DEFAULT_CORPUS = ROOT / "eval" / "corpus" / "C5.jsonl"
HELDOUT_MANIFEST = ROOT / "eval" / "heldout" / "manifest.json"

# SHA256 of the generated synthetic corpus file, as recorded in
# eval/corpus/C5.manifest.json ("sha256" field, written by eval/gen_c5.py).
# Protocol section 6.1: the corpus is hash-verified before the run.
# Applies only when the default C5 corpus path is used.
PINNED_C5_SHA256 = "d1ea7a2c0a2a9040e1704d5be411f4d8f060d7323d31c74a1dd95c2f6f1b2736"

# docs/EVAL_PROTOCOL.md section 3, Phase 8 row (verbatim values):
#   "C3 import >= 95% of the analytic subset, >= 99% of imported valid,
#    boolean vs OCC >= 95%, C5 published"
PHASE8_THRESHOLDS = {
    "c3_import_of_analytic_subset_min": 0.95,
    "c3_imported_valid_min": 0.99,
    "boolean_vs_occ_min": 0.95,
    "c5_published": True,
}
THRESHOLDS_SOURCE = "docs/EVAL_PROTOCOL.md section 3, Phase 8 row"


class Abort(Exception):
    """Harness integrity failure: abort before scoring, write nothing."""


def refuse_unauthorised() -> int:
    print(
        "Refusing to run: the C5 held-out corpus is sealed "
        "(docs/EVAL_PROTOCOL.md section 6).\n"
        f"Set {AUTH_ENV_VAR}=1 only when the Phase 8 gate has been "
        "explicitly declared.\n"
        "No corpus or manifest files were read.",
        file=sys.stderr,
    )
    return 2


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def count_lines(path: Path) -> int:
    with path.open(encoding="utf-8") as handle:
        return sum(1 for line in handle if line.strip())


def heldout_synthetic_count() -> int | None:
    """Expected synthetic count from the committed held-out manifest (metadata only)."""
    if not HELDOUT_MANIFEST.exists():
        return None
    try:
        manifest = json.loads(HELDOUT_MANIFEST.read_text(encoding="utf-8"))
        if not isinstance(manifest, dict):
            raise Abort(f"held-out manifest is not a JSON object: {HELDOUT_MANIFEST}")
        synthetic = manifest.get("synthetic") or {}
        count = synthetic.get("count") if isinstance(synthetic, dict) else None
        return int(count) if count is not None else None
    except (json.JSONDecodeError, TypeError, ValueError) as error:
        raise Abort(f"held-out manifest unreadable ({HELDOUT_MANIFEST}): {error}") from error


def verify_manifest(corpus: Path, manifest_path: Path | None, *, is_default_c5: bool) -> dict:
    """Verify corpus SHA256 + case count against its manifest. Abort on mismatch.

    Only hash/count metadata is inspected here; no case is parsed.
    """
    if not corpus.exists():
        raise Abort(
            f"corpus not found: {corpus} "
            "(at the gate, generate it first with: python eval/gen_c5.py)"
        )
    actual_sha256 = sha256_file(corpus)
    actual_count = count_lines(corpus)

    verification: dict = {
        "corpus_sha256": actual_sha256,
        "case_count": actual_count,
        "manifest_path": None,
        "manifest_sha256": None,
        "manifest_case_count": None,
        "case_list_sha256": None,
        "case_list_sha256_match": None,
        "verified_against_manifest": False,
        "pinned_sha256_applied": False,
        "pinned_sha256_match": None,
    }
    if is_default_c5:
        expected_count = heldout_synthetic_count()
        if expected_count is None:
            expected_count = 400  # protocol section 1: 400 C1-style synthetic cases
        verification["expected_case_count"] = expected_count
        if actual_count != expected_count:
            raise Abort(
                f"case count mismatch for default C5 corpus: {actual_count} != "
                f"{expected_count} (protocol section 1 / held-out manifest synthetic.count)"
            )
        verification["pinned_sha256_applied"] = True
        verification["pinned_sha256_match"] = actual_sha256 == PINNED_C5_SHA256
        if not verification["pinned_sha256_match"]:
            raise Abort(
                f"C5 corpus SHA256 {actual_sha256} != pinned {PINNED_C5_SHA256}"
            )

    if manifest_path is None or not manifest_path.exists():
        if is_default_c5:
            raise Abort(
                f"manifest not found: {manifest_path} "
                "(at the gate, generate corpus + manifest first with: python eval/gen_c5.py)"
            )
        verification["manifest_path"] = str(manifest_path) if manifest_path else None
        return verification

    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise Abort(f"manifest is not valid JSON ({manifest_path}): {error}") from error
    if not isinstance(manifest, dict):
        raise Abort(f"manifest is not a JSON object: {manifest_path}")
    manifest_sha256 = manifest.get("sha256")
    # Held-out-manifest shape carries the count under synthetic.count and a
    # case_list_sha256 (hash of the id list, not of the file bytes); the
    # generation manifest (gen_c5.py) carries file sha256 + count directly.
    expected_count = manifest.get("count")
    synthetic = manifest.get("synthetic") or {}
    if isinstance(synthetic, dict) and synthetic.get("count") is not None:
        expected_count = synthetic["count"]

    verification["manifest_path"] = str(manifest_path)
    verification["manifest_sha256"] = manifest_sha256
    verification["manifest_case_count"] = expected_count
    verification["case_list_sha256"] = manifest.get("case_list_sha256") or (
        synthetic.get("case_list_sha256") if isinstance(synthetic, dict) else None
    )

    # A present-but-empty manifest verifies nothing; do not claim otherwise.
    # (For the default C5 path the generation manifest always carries the
    # file sha256, and the pinned hash above guards the file itself.)
    if manifest_sha256 is None and expected_count is None and not verification["case_list_sha256"]:
        raise Abort(
            f"manifest carries no sha256/count/case_list_sha256 expectation: {manifest_path}"
        )
    if is_default_c5 and manifest_sha256 is None:
        raise Abort(
            f"manifest for the default C5 corpus carries no sha256 field: {manifest_path} "
            "(expected the gen_c5.py generation manifest, eval/corpus/C5.manifest.json)"
        )
    try:
        expected_count_int = int(expected_count) if expected_count is not None else None
    except (TypeError, ValueError) as error:
        raise Abort(f"manifest case count is not an integer: {expected_count!r}") from error
    if manifest_sha256 is not None and manifest_sha256 != actual_sha256:
        raise Abort(
            f"manifest SHA256 mismatch: corpus {actual_sha256} != manifest {manifest_sha256}"
        )
    if expected_count_int is not None and expected_count_int != actual_count:
        raise Abort(
            f"manifest case-count mismatch: corpus {actual_count} != manifest {expected_count}"
        )
    verification["verified_against_manifest"] = True
    verification["expected_case_count"] = actual_count
    return verification


def git_sha() -> str:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=ROOT,
            capture_output=True, text=True, timeout=10, check=True,
        )
        return out.stdout.strip() or "unknown"
    except Exception:
        return "unknown-uncommitted-placeholder"


def resolve_runner(override: Path | None) -> Path:
    # An explicit --runner is authoritative: never silently fall back to a
    # default binary the operator did not ask for.
    if override is not None:
        if override.exists():
            return override
        raise Abort(f"corpus_runner --runner override not found: {override}")
    candidates: list[Path] = []
    target_dir = os.environ.get("CARGO_TARGET_DIR")
    bases = [Path(target_dir)] if target_dir else [ROOT / "target"]
    for base in bases:
        candidates.append(base / "release" / "examples" / "corpus_runner.exe")
        candidates.append(base / "release" / "examples" / "corpus_runner")
    for candidate in candidates:
        if candidate.exists():
            return candidate
    raise Abort(
        "corpus_runner not found (looked in: "
        + ", ".join(str(c) for c in candidates)
        + "). Build it first, e.g.: "
        "cargo build --release --example corpus_runner"
    )


def default_work_dir() -> Path:
    target_dir = os.environ.get("CARGO_TARGET_DIR")
    base = Path(target_dir) if target_dir else ROOT / "target"
    return base / "c5-gate-work"


def read_jsonl(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def oracle_subset(cases: list[dict]) -> dict[str, dict]:
    return run_oracle(cases)


def main() -> int:
    parser = argparse.ArgumentParser(description="Plumb Phase 8 C5 held-out gate (authorised runs only)")
    parser.add_argument("--corpus", type=Path, default=DEFAULT_CORPUS,
                        help="corpus JSON-lines file (default: eval/corpus/C5.jsonl)")
    parser.add_argument("--manifest", type=Path, default=None,
                        help="manifest JSON (default: <corpus-stem>.manifest.json beside the corpus)")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "eval" / "results",
                        help="directory for c5-<hash12>.{json,md} reports")
    parser.add_argument("--work-dir", type=Path, default=None,
                        help="scratch dir for shard outputs (default: $CARGO_TARGET_DIR/c5-gate-work or target/c5-gate-work)")
    parser.add_argument("--shards", type=int, default=SHARDS,
                        help="number of corpus_runner shards (--stride N --offset k)")
    parser.add_argument("--rel-tol", type=float, default=REL_TOL_DEFAULT)
    parser.add_argument("--runner", type=Path, default=None,
                        help="path to corpus_runner binary (default: $CARGO_TARGET_DIR/release/examples/)")
    args = parser.parse_args()
    if args.shards < 1:
        parser.error("--shards must be >= 1")

    # Authorisation gate first: no corpus/manifest file is read before this.
    if os.environ.get(AUTH_ENV_VAR) != "1":
        return refuse_unauthorised()

    print(
        "WARNING (protocol section 6): authorised Phase 8 gate run. "
        "Run once, publish regardless of outcome, do not tune on C5."
    )

    corpus = args.corpus
    is_default_c5 = corpus.resolve() == DEFAULT_CORPUS.resolve()
    manifest_path = args.manifest
    if manifest_path is None:
        manifest_path = corpus.with_name(corpus.stem + ".manifest.json")

    try:
        verification = verify_manifest(corpus, manifest_path, is_default_c5=is_default_c5)
        runner = resolve_runner(args.runner)
    except Abort as error:
        print(f"ABORT: {error}", file=sys.stderr)
        return 1

    corpus_sha256 = verification["corpus_sha256"]
    hash12 = corpus_sha256[:12]
    json_out = args.results_dir / f"c5-{hash12}.json"
    md_out = args.results_dir / f"c5-{hash12}.md"
    # Never overwrite an existing result -- and check before burning the run.
    if json_out.exists() or md_out.exists():
        print(f"ABORT: refusing to overwrite existing results: {json_out} / {md_out}",
              file=sys.stderr)
        return 1

    try:
        all_cases = read_jsonl(corpus)
    except (json.JSONDecodeError, UnicodeDecodeError) as error:
        print(f"ABORT: corpus is not valid JSON-lines ({corpus}): {error}", file=sys.stderr)
        return 1
    if len(all_cases) != verification["case_count"]:
        print("ABORT: parsed case count differs from verified line count", file=sys.stderr)
        return 1
    if any(not isinstance(case, dict) or "id" not in case for case in all_cases):
        print("ABORT: corpus case without an id", file=sys.stderr)
        return 1
    corpus_ids = [case["id"] for case in all_cases]
    duplicate_corpus_ids = [cid for cid, n in Counter(corpus_ids).items() if n > 1]
    if duplicate_corpus_ids:
        print(f"ABORT: corpus has duplicate case ids: {duplicate_corpus_ids[:5]}", file=sys.stderr)
        return 1
    expected_case_list_sha256 = verification["case_list_sha256"]
    if expected_case_list_sha256:
        # Manifest case-list hash: SHA256 of ids in file order, one per line
        # (gen_cases.case_list_hash). Verified here, before any kernel/oracle run.
        actual_case_list_sha256 = hashlib.sha256(
            ("\n".join(str(cid) for cid in corpus_ids) + "\n").encode("utf-8")
        ).hexdigest()
        verification["case_list_sha256_match"] = (
            actual_case_list_sha256 == expected_case_list_sha256
        )
        if not verification["case_list_sha256_match"]:
            print(
                "ABORT: case-list SHA256 mismatch: corpus ids "
                f"{actual_case_list_sha256} != manifest {expected_case_list_sha256}",
                file=sys.stderr,
            )
            return 1

    work_dir = (args.work_dir or default_work_dir()) / f"run-{hash12}-shards{args.shards}"
    work_dir.mkdir(parents=True, exist_ok=True)

    # Sharded Plumb run, mirroring score_full.py's shard merge.
    plumb: list[dict] = []
    for shard in range(args.shards):
        shard_out = work_dir / f"c5-shard-{shard}.jsonl"
        try:
            subprocess.run(
                [str(runner), str(corpus), str(shard_out),
                 "--stride", str(args.shards), "--offset", str(shard)],
                check=True,
            )
            shard_rows = read_jsonl(shard_out)
        except (subprocess.CalledProcessError, OSError, json.JSONDecodeError) as error:
            print(f"ABORT: corpus_runner shard {shard} failed ({shard_out}): {error}",
                  file=sys.stderr)
            return 1
        if any(not isinstance(row, dict) or "id" not in row for row in shard_rows):
            print(f"ABORT: shard {shard} output row without an id: {shard_out}", file=sys.stderr)
            return 1
        plumb.extend(shard_rows)
    by_id = {row["id"]: row for row in plumb}
    missing = [c["id"] for c in all_cases if c["id"] not in by_id]
    duplicate_ids = [cid for cid, n in Counter(row["id"] for row in plumb).items() if n > 1]
    duplicates = len(duplicate_ids)
    unknown_ids = [cid for cid in by_id if cid not in set(corpus_ids)]
    print(f"merged {len(plumb)} rows; missing from shards: {len(missing)}; "
          f"duplicate ids: {duplicates}; unknown ids: {len(unknown_ids)}")
    if missing or duplicates or unknown_ids or len(plumb) != len(all_cases):
        print("ABORT: shard merge incomplete; results not written.", file=sys.stderr)
        print("first missing:", missing[:5], file=sys.stderr)
        print("duplicate ids:", duplicate_ids[:5], file=sys.stderr)
        print("unknown ids:", unknown_ids[:5], file=sys.stderr)
        return 1

    # OCCT oracle in parallel over subsets (score_full.py pattern).
    subsets = [all_cases[i:: args.shards] for i in range(args.shards)]
    oracle: dict[str, dict] = {}
    try:
        with ThreadPoolExecutor(max_workers=args.shards) as pool:
            for part in pool.map(oracle_subset, subsets):
                oracle.update(part)
    except Exception as error:  # oracle subprocess died / bad JSON: abort, write nothing
        print(f"ABORT: oracle run failed: {error}", file=sys.stderr)
        return 1
    references = {
        cid: resp["volume"]
        for cid, resp in oracle.items()
        if resp.get("ok") and "volume" in resp
    }
    print(f"oracle references: {len(references)}")
    scored = score(plumb, references, args.rel_tol)

    by_mode: dict[str, Counter] = {}
    mode_of = {c["id"]: c.get("mode", "?") for c in all_cases}
    for outcome in scored["cases"]:
        by_mode.setdefault(mode_of.get(outcome["id"], "?"), Counter())[outcome["verdict"]] += 1

    counts = scored["counts"]
    total = scored["total"]
    passes = counts.get("pass", 0)
    with_reference = sum(1 for o in scored["cases"] if o.get("reference") is not None)
    pass_with_reference = sum(
        1 for o in scored["cases"] if o.get("reference") is not None and o["verdict"] == "pass"
    )
    pass_rate_overall = passes / total if total else None
    occ_agreement = pass_with_reference / with_reference if with_reference else None

    boolean_check = (
        occ_agreement is not None and occ_agreement >= PHASE8_THRESHOLDS["boolean_vs_occ_min"]
    )
    is_gate_run = bool(
        is_default_c5
        and verification["verified_against_manifest"]
        and verification["case_count"] == verification.get("expected_case_count")
    )
    if is_gate_run:
        verdict = "pass" if boolean_check else "fail"
    else:
        verdict = "not-a-phase-8-gate-run"

    report: dict = {
        "gate": "C5-heldout-synthetic",
        "is_phase8_gate_run": is_gate_run,
        "verdict": verdict,
        "protocol_version": "1.0",
        "thresholds_source": THRESHOLDS_SOURCE,
        "thresholds": PHASE8_THRESHOLDS,
        "rel_tol": args.rel_tol,
        "shards": args.shards,
        "git_sha": git_sha(),
        "platform": sys.platform,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "corpus": {
            "path": str(corpus),
            "sha256": corpus_sha256,
            "case_count": verification["case_count"],
            "expected_case_count": verification.get("expected_case_count"),
            "is_default_c5_path": is_default_c5,
        },
        "manifest_verification": verification,
        "runner": str(runner),
        "c5": {
            "sampled": len(plumb),
            "of": len(all_cases),
            "counts": counts,
            "by_mode": {mode: dict(c) for mode, c in sorted(by_mode.items())},
            "failures": [o for o in scored["cases"] if o["verdict"] != "pass"],
        },
        "metrics": {
            "pass_rate_overall": pass_rate_overall,
            "with_reference": with_reference,
            "pass_with_reference": pass_with_reference,
            "occ_agreement_with_reference": occ_agreement,
        },
        "threshold_checks": {
            # Phase 8 row (protocol section 3). The C3 checks are not measured
            # by this synthetic-boolean harness and are recorded as null.
            "boolean_vs_occ_ge_0.95": boolean_check if occ_agreement is not None else None,
            "c3_import_of_analytic_subset_ge_0.95": None,
            "c3_imported_valid_ge_0.99": None,
            "c5_published": True,
            "notes": (
                "C3 checks belong to the C3 harness (docs/C5.md). "
                "'c5_published' is satisfied by writing this report, "
                "whatever the verdict (protocol sections 5 and 6.3)."
            ),
        },
    }
    print("C5:", counts, "of", len(plumb), "| verdict:", verdict)
    for mode, mode_counts in sorted(by_mode.items()):
        print(f"  {mode}: {dict(mode_counts)}")

    lines = [
        "# Phase 8 C5 held-out gate -- synthetic corpus",
        "",
        "> Sealed corpus (protocol section 6): run once at the Phase 8 gate, "
        "published regardless of outcome. Do not tune on these results.",
        "",
        f"Relative volume tolerance: `{args.rel_tol:g}`.",
        f"Verdict: **{verdict}**"
        + ("" if is_gate_run else " (dry run against a non-C5 corpus; not a gate result)"),
        "",
        "## Thresholds (protocol section 3, Phase 8 row)",
        "",
        "| check | threshold | result |",
        "|---|---|---|",
        f"| boolean vs OCC | >= {PHASE8_THRESHOLDS['boolean_vs_occ_min']} | "
        f"{occ_agreement if occ_agreement is None else round(occ_agreement, 6)} |",
        f"| C3 import of analytic subset | >= {PHASE8_THRESHOLDS['c3_import_of_analytic_subset_min']} | not measured by this harness |",
        f"| C3 imported valid | >= {PHASE8_THRESHOLDS['c3_imported_valid_min']} | not measured by this harness |",
        f"| C5 published | {PHASE8_THRESHOLDS['c5_published']} | this report |",
        "",
        f"Corpus: {corpus_sha256} ({verification['case_count']} cases, "
        f"manifest verified: {verification['verified_against_manifest']}).",
        "",
        f"C5 synthetic corpus: {len(plumb)} of {len(all_cases)} cases "
        f"({args.shards} corpus_runner shards, --stride {args.shards}).",
    ]
    for verdict_name, count in sorted(counts.items()):
        lines.append(f"- {verdict_name}: {count}")
    lines.append("")
    lines.append("| mode | pass | plumb-error | volume-mismatch | no-reference |")
    lines.append("|---|---|---|---|---|")
    for mode, mode_counts in report["c5"]["by_mode"].items():
        lines.append(
            f"| {mode} | {mode_counts.get('pass', 0)} | {mode_counts.get('plumb-error', 0)} "
            f"| {mode_counts.get('volume-mismatch', 0)} | {mode_counts.get('no-reference', 0)} |"
        )
    lines.append("")
    lines.append(f"Failures: {len(report['c5']['failures'])} (see JSON report).")
    lines.append("")

    args.results_dir.mkdir(parents=True, exist_ok=True)
    try:
        with json_out.open("x", encoding="utf-8") as handle:
            handle.write(json.dumps(report, indent=1) + "\n")
        with md_out.open("x", encoding="utf-8") as handle:
            handle.write("\n".join(lines))
    except FileExistsError:
        print(f"ABORT: refusing to overwrite existing results: {json_out} / {md_out}",
              file=sys.stderr)
        return 1
    print(f"wrote {json_out} and {md_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
