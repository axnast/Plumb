"""Launch the six full-corpus gate shards in parallel, then score.

Shards: corpus_runner eval/corpus/C1.jsonl eval/corpus/full-shard-{k}.jsonl
--stride 6 --offset k for k in 0..6. After all shards finish, runs
eval/score_full.py (merges shards, OCC oracle in parallel, re-runs C2).

Usage: python eval/launch_full_gate.py [--no-score]
Requires target/release/examples/corpus_runner.exe built from current HEAD;
the script records git HEAD into eval/corpus/full-gate-head.txt.
"""

import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RUNNER = ROOT / "target" / "release" / "examples" / "corpus_runner.exe"
CORPUS = ROOT / "eval" / "corpus"


def main() -> int:
    if not RUNNER.exists():
        print(f"runner missing: {RUNNER} (build: cargo build --release --example corpus_runner -p plumb-ops)")
        return 1
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True
    ).stdout.strip()
    (CORPUS / "full-gate-head.txt").write_text(head + "\n", encoding="utf-8")
    print(f"gate HEAD: {head}")
    procs = []
    start = time.time()
    for k in range(6):
        # Runner writes JSONL itself and progress lines to stdout; stdout
        # must NOT share the JSONL path (two writers lose rows).
        log = open(CORPUS / f"full-shard-{k}.stdout", "w", encoding="utf-8")
        p = subprocess.Popen(
            [str(RUNNER), str(CORPUS / "C1.jsonl"), str(CORPUS / f"full-shard-{k}.jsonl"),
             "--stride", "6", "--offset", str(k)],
            stdout=log, stderr=subprocess.STDOUT,
        )
        procs.append(p)
        print(f"shard {k} pid {p.pid}")
    rc_all = 0
    for k, p in enumerate(procs):
        rc = p.wait()
        print(f"shard {k} rc={rc} elapsed={time.time() - start:.0f}s")
        rc_all |= (rc != 0)
    print(f"shards done in {time.time() - start:.0f}s, rc={rc_all}")
    if "--no-score" in sys.argv:
        return rc_all
    score = subprocess.run([sys.executable, str(ROOT / "eval" / "score_full.py")], cwd=ROOT)
    return rc_all or score.returncode


if __name__ == "__main__":
    raise SystemExit(main())
