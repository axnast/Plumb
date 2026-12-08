# Failure corpus

Every correctness bug becomes a permanent, replayable case here **before** it is
fixed. Cases are append-only; a case is never deleted or edited, only superseded
by a new one that references it.

## Format

```json
{
  "id": "F/0001",
  "found": "2026-12-08",
  "commit": "<git sha that failed>",
  "stage": "boolean",
  "tags": ["coplanar"],
  "tolerance": { "tol_len": 1e-6, "tol_ang": 1e-9 },
  "request": { "a": { "...": "..." }, "b": null, "boolean": null },
  "expected": { "volume": 1000.0, "valid": true },
  "actual": { "volume": 999.9999994, "valid": false, "error": "..." },
  "oracle": { "volume": 1000.0, "ocp": "7.8.1.1.post1" },
  "replay": "cargo run -p xtask -- replay corpus/failures/F-0001.json",
  "notes": "Why it fails and what the fix must preserve."
}
```

Rules:

1. Add the case and watch the whole suite fail before writing the fix.
2. The validator result and the tolerance values are mandatory fields.
3. If OCC disagrees with the hand-computed answer, record both and say which
   wins (C2 hand-computed values win).
4. Replays run on every PR in CI.

See `template.json` for a starting point.
