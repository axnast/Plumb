# Phase 5 corpus gate (5.7)

Relative volume tolerance: `1e-06`.

C1 sample: 80 of 2000 cases (stride 25).
- pass: 67
- plumb-error: 11
- volume-mismatch: 2

| mode | pass | plumb-error | volume-mismatch | no-reference |
|---|---|---|---|---|
| coaxial | 0 | 7 | 0 | 0 |
| coplanar | 7 | 0 | 0 | 0 |
| disjoint | 7 | 0 | 0 | 0 |
| identical | 7 | 0 | 0 | 0 |
| nested | 5 | 0 | 2 | 0 |
| offset-1e-5 | 6 | 0 | 0 | 0 |
| offset-1e-6 | 6 | 0 | 0 | 0 |
| offset-1e-7 | 7 | 0 | 0 | 0 |
| random | 5 | 1 | 0 | 0 |
| rotated | 3 | 3 | 0 | 0 |
| tangent | 7 | 0 | 0 | 0 |
| vertex-to-vertex | 7 | 0 | 0 | 0 |

C2 torture: 210 runnable cases, 10/10 must-reject rejected.
- pass: 210
