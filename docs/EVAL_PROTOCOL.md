# Evaluation protocol v1.0

**Frozen at `v0.0.1` (2026-12-08).** The SHA of this file at the `v0.0.1` tag is
the protocol commitment. Amendments require a new version (`v1.1`, …), a new
ADR, and a public note; the held-out split cannot be reused after an amendment
that follows a held-out run.

This is a pre-registration, not a report. Results are published whether they
pass or fail.

## 1. Corpora

| ID | Content | Size | Used for |
|---|---|---|---|
| **C1-synth** | deterministic random primitive pairs (box, cylinder, cone, sphere, torus), random dimensions and poses, including coaxial, coplanar, tangent and 1e-7/1e-6/1e-5 offset configurations | 2000 | development, phase gates |
| **C2-torture** | hand-authored: 30 coplanar, 20 vertex-to-vertex, 20 tangent, 20 coaxial, 20 thin-wall, 20 near-coincident, 20 nested, 20 disjoint, 20 identical, 20 sliver, 10 must-reject | 220 | development, phase gates |
| **C3-abc** | curated 250 ABC STEP models; exact file list and SHA256 manifest; fetch script; models not redistributed | 250 | Phase 8 |
| **C4-regression** | every bug, permanently; grows monotonically | ∞ | every PR |
| **C5-heldout** | 400 C1-style cases from the `C5` seed namespace + 40 torture variants + 50 ABC files selected by `SHA256(filename)` top-20% | 490 | **Phase 8 only** |

C1 cases are generated from `eval/gen_cases.py`; a case is fully determined by
`SHA256("C1/<index>")`, so the corpus is reproducible in any language. C5 uses
the same generator with the `C5` namespace.

The C5 manifest (`eval/heldout/manifest.json`) commits the generator commit, the
seed namespace, the count, the selection rule and the SHA256 of the case list.
The list itself is never checked out or read during development. At the Phase 8
gate it is generated, hash-verified, run **once**, and published.

ABC licensing will be checked before download; if redistribution or use is
blocked, C3 is replaced by a documented alternative and the protocol is amended
before any Phase 8 run.

## 2. Metrics

- **Predicate agreement** `= 1 − disagreements / N` (must be exactly 1);
  fallback rate; ns/op.
- **Surface residual**: max and mean `‖S₁(u,v) − S₂(s,t)‖` for intersection
  points.
- **Branch recall** `= matched components / reference components`. Completeness
  is a two-sided Hausdorff distance between our intersection set and the
  oracle's, sampled by arclength, plus component count and total length within
  1%.
- **Validity rate** = valid results / attempts, with a Wilson 95% confidence
  interval and a failure-stage taxonomy.
- **Volume/area relative error** `= |x − x_ref| / max(|x_ref|, TOL_LEN³)`.
- **Watertightness**: every undirected mesh edge exactly twice, consistent
  orientation, mesh Euler matches the B-rep.
- **Tessellation error**: max mesh-to-surface distance and sagitta bound.
- **Boolean success**: validator passes; volume agreement with OCC; p50/p95 wall
  time; failure stage.
- **Import success**, **rebuild determinism** (output hash), **DOF diagnosis
  correctness**.

## 3. Pass thresholds

| Phase | Threshold |
|---|---|
| 1 | 1e7 predicate cases, **0** disagreements, fallback < 1e-3 on random input |
| 2 | residual ≤ `TOL_LEN/10`, branch recall 100% on C1/C2, Hausdorff ≤ `TOL_LEN` |
| 3 | 100% valid primitives, volume/area rel ≤ **1e-9**, watertight 100% |
| 5 | C2 100% at gate, C1 ≥ 99%, OCC volume agreement ≥ 99% within 1e-6, zero panics |
| 6 | 100% of listed fillet cases, OCC volume within 1e-5 |
| 7 | bracket/flange/gear rebuild deterministically; DOF diagnosis 100% on the crafted set |
| 8 | C3 import ≥ 95% of the analytic subset, ≥ 99% of imported valid, boolean vs OCC ≥ 95%, C5 published |

Thresholds are deliberately ambitious. They are frozen before coding, not
adjusted after seeing results.

## 4. Oracle

- OpenCascade via pinned `cadquery-ocp` (Python OCP), separate process,
  JSON-lines protocol (`oracle/ocp_oracle.py`).
- Every result records the OCP/OCCT version, platform and protocol version.
- Results are cached in `eval/oracle_cache/<case-hash>.json` so normal CI does
  not need OCCT.
- OCC is a reference, not an oracle of truth: disagreements are investigated,
  and hand-computed volumes win for C2 cases.

## 5. Reporting

Every run writes `eval/results/<date>-<git-sha>.json` containing the protocol
version, git SHA, oracle version, platform, seeds, metrics and per-case
failures. A generated markdown table is committed. All runs are reported; no
cherry-picking, no silent exclusions. Failures include the serialised case.

## 6. Held-out rules

1. C5 is generated only from the committed manifest and is hash-verified before
   the run.
2. No C5 seed is used for development, debugging or threshold tuning.
3. C5 is run once at the Phase 8 gate and the result is published regardless of
   outcome.
4. If the kernel is modified after the run and C5 is rerun, the split is
   declared burned and the fact is disclosed. The new result is reported
   alongside the original.
5. Any correctness bug found by C5 becomes a C4 regression case, like every
   other bug.

## 7. Threats to validity

- OCC may itself fail or disagree; C2 uses hand-computed values.
- Synthetic corpora can miss real-world distributions; C3 mitigates this.
- Timing depends on hardware; report hardware and use relative comparisons.
- The analytic subset of ABC may be small; the imported fraction is reported
  honestly.
