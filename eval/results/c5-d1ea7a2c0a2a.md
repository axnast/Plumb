# Phase 8 C5 held-out gate -- synthetic corpus

> Sealed corpus (protocol section 6): run once at the Phase 8 gate, published regardless of outcome. Do not tune on these results.

Relative volume tolerance: `1e-06`.
Verdict: **pass**

## Thresholds (protocol section 3, Phase 8 row)

| check | threshold | result |
|---|---|---|
| boolean vs OCC | >= 0.95 | 0.985 |
| C3 import of analytic subset | >= 0.95 | not measured by this harness |
| C3 imported valid | >= 0.99 | not measured by this harness |
| C5 published | True | this report |

Corpus: d1ea7a2c0a2a9040e1704d5be411f4d8f060d7323d31c74a1dd95c2f6f1b2736 (400 cases, manifest verified: True).

C5 synthetic corpus: 400 of 400 cases (6 corpus_runner shards, --stride 6).
- pass: 394
- plumb-error: 3
- volume-mismatch: 3

| mode | pass | plumb-error | volume-mismatch | no-reference |
|---|---|---|---|---|
| coaxial | 32 | 2 | 0 | 0 |
| coplanar | 33 | 0 | 0 | 0 |
| disjoint | 34 | 0 | 0 | 0 |
| identical | 34 | 0 | 0 | 0 |
| nested | 33 | 0 | 1 | 0 |
| offset-1e-5 | 33 | 0 | 0 | 0 |
| offset-1e-6 | 33 | 0 | 0 | 0 |
| offset-1e-7 | 33 | 0 | 0 | 0 |
| random | 33 | 0 | 0 | 0 |
| rotated | 30 | 1 | 2 | 0 |
| tangent | 33 | 0 | 0 | 0 |
| vertex-to-vertex | 33 | 0 | 0 | 0 |

Failures: 6 (see JSON report).
