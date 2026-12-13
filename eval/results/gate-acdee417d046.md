# Phase 5 corpus gate (5.7) — full C1 run

Relative volume tolerance: `1e-06`.

C1 full corpus: 2000 of 2000 cases (stride 1).
- pass: 1981
- plumb-error: 8
- volume-mismatch: 11

| mode | pass | plumb-error | volume-mismatch | no-reference |
|---|---|---|---|---|
| coaxial | 166 | 1 | 0 | 0 |
| coplanar | 167 | 0 | 0 | 0 |
| disjoint | 166 | 1 | 0 | 0 |
| identical | 167 | 0 | 0 | 0 |
| nested | 166 | 0 | 1 | 0 |
| offset-1e-5 | 166 | 0 | 0 | 0 |
| offset-1e-6 | 166 | 0 | 0 | 0 |
| offset-1e-7 | 167 | 0 | 0 | 0 |
| random | 161 | 0 | 5 | 0 |
| rotated | 155 | 6 | 5 | 0 |
| tangent | 167 | 0 | 0 | 0 |
| vertex-to-vertex | 167 | 0 | 0 | 0 |

C2 torture: 210 runnable cases, 10/10 must-reject rejected.
- pass: 210
