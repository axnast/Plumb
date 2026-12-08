# Torture corpus

Hand-authored worst cases for the operations under development. Unlike the
procedural C1 corpus, every case here has a deliberate reason to exist and an
expected answer (or a required rejection).

`cases.json` is the seed set. It must grow to the counts listed in
`docs/EVAL_PROTOCOL.md` §1 (C2, 220 cases) before the Phase 5 gate. Categories:

| Tag | Count at Phase 5 | Why |
|---|---|---|
| `coplanar` | 30 | coincident faces are the classic boolean failure |
| `vertex-vertex` | 20 | point contact, no shared edge |
| `tangent` | 20 | touching surfaces with no intersection curve |
| `coaxial` | 20 | shared axes, periodic seams |
| `thin-wall` | 20 | aspect ratios that defeat tolerances |
| `near-coincident` | 20 | offsets straddling `TOL_LEN` |
| `nested` | 20 | one solid strictly inside another |
| `disjoint` | 20 | empty results must still be valid |
| `identical` | 20 | subtraction to empty, union idempotence |
| `sliver` | 20 | long thin faces and edges |
| `must-reject` | 10 | out of range or degenerate input |

## Case format

```json
{
  "id": "C2/coplanar-01",
  "tags": ["coplanar"],
  "request": {
    "op": "props",
    "a": { "type": "box", "params": { "dx": 10, "dy": 10, "dz": 10 },
           "transform": { "translation": [0, 0, 0], "axis": [0, 0, 1],
                          "angle": 0.0, "scale": 1.0 } },
    "b": { "type": "box", "params": { "dx": 10, "dy": 10, "dz": 10 },
           "transform": { "translation": [5, 0, 0], "axis": [0, 0, 1],
                          "angle": 0.0, "scale": 1.0 } },
    "boolean": "union"
  },
  "expected": { "volume": 1500.0, "valid": true }
}
```

`expected.volume` is the hand-computed closed form. When a case is compared to
OCC instead, use `expected.oracle` and record the OCP version.

## Rules

- Cases are append-only. Never edit an existing case; add a new one.
- Every case must state why it is hard in `tags` or `notes`.
- A case that fails is promoted to `corpus/failures/` and replayed on every PR.
