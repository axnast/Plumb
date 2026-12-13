#!/usr/bin/env python3
"""Generate the C5 synthetic held-out corpus (generation only).

This mirrors ``eval/gen_cases.py`` for namespace ``C5``: each case is
``gen_cases.build_case("C5", index)``, which in turn derives its stream via
``gen_cases.stream_for("C5", index)`` i.e. ``SHA256("C5/<index>")``.

Count and protocol version come from the committed held-out manifest
(``eval/heldout/manifest.json``, see ``docs/EVAL_PROTOCOL.md`` §1/§6):
400 synthetic C5 cases (490 total held-out including torture + ABC, which
this script does not generate). The synthetic case-list hash in that
manifest is verified before anything is written.

Generation + hashing ONLY. Per protocol §6 this script must not be used to
run the kernel/oracle on C5, score it, or tune anything; the single
evaluated run belongs to the Phase 8 gate.

Usage::

    python eval/gen_c5.py
    python eval/gen_c5.py --date 2026-12-13
    python eval/gen_c5.py --verify-manifest eval/corpus/C5.manifest.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

# gen_cases.py lives beside this file; make the import work from any CWD.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from gen_cases import GENERATOR_VERSION, build_case, case_list_hash, stream_for  # noqa: E402,F401

NAMESPACE = "C5"
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_HELDOUT_MANIFEST = REPO_ROOT / "eval" / "heldout" / "manifest.json"
DEFAULT_OUT = REPO_ROOT / "eval" / "corpus" / "C5.jsonl"
DEFAULT_MANIFEST_OUT = REPO_ROOT / "eval" / "corpus" / "C5.manifest.json"
# Frozen fallback (protocol §1 / gen_cases.heldout_manifest) if the committed
# manifest is absent; normally the manifest is the source of truth.
FALLBACK_SYNTHETIC_COUNT = 400


def load_heldout_manifest(path: Path) -> dict:
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    return {
        "protocol": "1.0",
        "namespace": NAMESPACE,
        "count": 490,
        "synthetic": {"namespace": NAMESPACE, "count": FALLBACK_SYNTHETIC_COUNT},
    }


def git_sha() -> str:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT, capture_output=True, text=True, timeout=10, check=True,
        )
        return out.stdout.strip() or "unknown"
    except Exception:
        return "unknown-uncommitted-placeholder"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_manifest(manifest_path: Path) -> int:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    corpus = Path(manifest.get("file", "eval/corpus/C5.jsonl"))
    if not corpus.is_absolute():
        corpus = REPO_ROOT / corpus
    actual = sha256_file(corpus)
    expected = manifest.get("sha256")
    ok = actual == expected
    print(f"{'ok' if ok else 'MISMATCH'} {actual} {corpus}")
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate C5 held-out corpus (generation only)")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--manifest-out", type=Path, default=DEFAULT_MANIFEST_OUT)
    parser.add_argument("--heldout-manifest", type=Path, default=DEFAULT_HELDOUT_MANIFEST)
    parser.add_argument("--date", help="generation date YYYY-MM-DD (default: today, UTC)")
    parser.add_argument("--verify-manifest", type=Path,
                        help="only verify manifest sha256 against its corpus file")
    args = parser.parse_args()

    if args.verify_manifest:
        return verify_manifest(args.verify_manifest)

    heldout = load_heldout_manifest(args.heldout_manifest)
    synthetic = heldout["synthetic"]
    if synthetic.get("namespace", NAMESPACE) != NAMESPACE:
        print(f"MISMATCH namespace {synthetic.get('namespace')!r} != {NAMESPACE!r}", file=sys.stderr)
        return 1
    count = int(synthetic["count"])  # 400 per committed manifest / protocol §1

    computed_list_hash = case_list_hash(NAMESPACE, count)
    expected_list_hash = synthetic.get("case_list_sha256")
    if expected_list_hash is not None and computed_list_hash != expected_list_hash:
        print(f"MISMATCH case_list_sha256 {computed_list_hash} != {expected_list_hash}",
              file=sys.stderr)
        return 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="\n") as handle:
        for index in range(count):
            # build_case internally uses stream_for(NAMESPACE, index).
            handle.write(json.dumps(build_case(NAMESPACE, index), sort_keys=True))
            handle.write("\n")

    generation_date = args.date or datetime.now(timezone.utc).date().isoformat()
    try:
        rel_file = str(args.out.relative_to(REPO_ROOT)).replace("\\", "/")
    except ValueError:
        rel_file = str(args.out)
    manifest = {
        "protocol": heldout.get("protocol", "1.0"),
        "generator_version": GENERATOR_VERSION,
        "generator": "eval/gen_c5.py",
        "generator_module": "eval/gen_cases.py",
        "generator_git_sha": git_sha(),
        "namespace": NAMESPACE,
        "count": count,
        "total_heldout_count": heldout.get("count"),
        "file": rel_file,
        "sha256": sha256_file(args.out),
        "case_list_sha256": computed_list_hash,
        "heldout_manifest": "eval/heldout/manifest.json",
        "generation_date": generation_date,
        "notes": "Generated only; not evaluated, scored, or tuned (protocol section 6).",
    }
    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    args.manifest_out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {count} case(s) to {args.out}")
    print(f"sha256 {manifest['sha256']}")
    print(f"wrote manifest to {args.manifest_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
