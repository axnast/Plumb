# Corpora

Two kinds of test data live here:

- `torture/` — hand-authored worst cases with known answers, grown to the C2
  counts in `docs/EVAL_PROTOCOL.md` before the Phase 5 gate.
- `failures/` — the permanent regression corpus. Every bug gets a case before
  it is fixed, and cases are never deleted.

Procedurally generated corpora (C1, C5) are produced by `eval/gen_cases.py` and
are not committed. The full protocol, thresholds and held-out rules are in
`docs/EVAL_PROTOCOL.md`.
