# Tolerance policy

**Status: frozen at `v0.0.1`.** Changes require a new ADR in
`docs/DECISIONS.md` and a protocol note.

Almost every kernel bug traces back to tolerance. Plumb therefore has exactly
**two** geometric tolerances and one set of rules for when two things are "the
same". There are no per-module epsilons.

## 1. Constants

Units are millimetres; all coordinates are `f64`.

| Constant | Value | Meaning |
|---|---|---|
| `TOL_LEN` | `1e-6` mm | linear tolerance (1 nanometre) |
| `TOL_ANG` | `1e-9` rad | angular tolerance (~5.7e-8 degrees) |
| `TOL_LEN_MAX` | `1e-5` mm | hard cap after tolerant merging (10×) |
| `TOL_SAGITTA` | `TOL_LEN / 4` | maximum chord error when tessellating |
| supported range | `1e-3 … 1e7` mm | coordinates outside this range are rejected |

Rationale:

- `f64` epsilon at `1e8` mm is ~`1.5e-8`, two orders below `TOL_LEN`, so an
  absolute 1 µm tolerance is meaningful across the supported range.
- `TOL_ANG` is ~7 orders above normalised-cross-product noise (~`1e-16`) and
  corresponds to a 1 µm displacement at a 1 m lever arm.
- **No relative scaling.** Relative tolerance was rejected (ADR-0004): it makes
  identical geometry behave differently at different scales and makes results
  harder to reproduce.

## 2. The "same" rules (normative)

| Question | Rule |
|---|---|
| same point | `‖p − q‖ ≤ TOL_LEN` |
| same direction | `‖u × v‖ ≤ sin(TOL_ANG)` and `u · v > 0` |
| same line | same direction plus point-to-line distance `≤ TOL_LEN` |
| same plane | normals within `TOL_ANG` and `|d₁ − d₂| ≤ TOL_LEN` |
| same circle | centres `≤ TOL_LEN`, normals within `TOL_ANG`, `|r₁ − r₂| ≤ TOL_LEN` |
| point on curve | distance `≤ TOL_LEN` and parameter inside `[t₀ − δt, t₁ + δt]` |
| point on surface | distance `≤ TOL_LEN` and `(u,v)` inside the trim domain |
| point on face | on surface **and** inside the `uv` region; boundary is a separate flag |
| edge on surface | every adaptive sample `≤ TOL_LEN`; midpoint chord deviation `≤ TOL_SAGITTA` |
| coincident faces | same surface within `(TOL_LEN, TOL_ANG)` over the overlap, same or opposite orientation |
| tangent surfaces | `|sin θ| ≤ TOL_ANG` at contact; the exact predicate sign still decides crossing vs touching |
| degenerate | length `< TOL_LEN`, area `< TOL_LEN²`, angular span `< TOL_ANG` |
| zero volume | `|V| < TOL_LEN³` |

`OnBoundary` is never silently treated as inside or outside. Classification
returns `Inside`, `OnBoundary` or `Outside`, and callers must choose.

## 3. Rules

1. **Predicates never take a tolerance.** `orient2d`, `orient3d`, `incircle`
   and `insphere` return an exact sign. Tolerance only classifies input and
   merges output.
2. **No epsilon literals outside `plumb_math::tol`.** `cargo xtask
   lint-tolerances` rejects them. A genuine numerical constant (Newton damping,
   iteration cap) must be annotated `// numeric-const: <reason>`.
3. **Parameter tolerances are derived.** For a surface `S`, use
   `TOL_LEN / σ_min(∂S/∂u, ∂S/∂v)`; for a curve, `TOL_LEN / ‖C′(t)‖`. Periodic
   parameters wrap. A fixed parametric epsilon is a bug.
4. **Tolerance is explicit.** Every operation takes `&Tol`. No globals, no
   thread-locals.
5. **Merging is deterministic.** Union-find over a spatially sorted candidate
   list. The merged position is the **lower canonical ID's position**, never an
   average. The cluster diameter is capped at `2·TOL_LEN`. Every merge and
   tolerance raise is logged.
6. **Post-boolean tolerance may rise only to `TOL_LEN_MAX`.** If a result needs
   more, the operation fails with a diagnostic; it does not quietly loosen.
7. **Supported range.** Inputs outside `1e-3 … 1e7` mm return `OutOfRange`
   rather than producing meaningless results.

## 4. Tolerance propagation

Tolerances are per entity: `Face.tol`, `Edge.tol`, `Vertex.tol`. Construction
starts at `TOL_LEN`. Tolerant merging may raise a vertex to at most
`TOL_LEN_MAX`; the validator rejects anything above it and rejects vertices
whose tolerance exceeds the distance to their incident geometry.

The difference between two entity tolerances is not allowed to silently absorb
a gap larger than `TOL_LEN_MAX`. Where it would, the operation fails.

## 5. Seams, poles and periodic parameters

- Periodic `u` is normalised to `[0, 2π)`. Differences wrap through the shorter
  arc.
- A face crossing the seam is split at `u = 0`; the seam is one edge with two
  coedges.
- Poles use a degenerate loop with an explicitly flagged pole vertex. No other
  zero-length edge is legal.
- "Point on surface" near a pole uses the surface distance; parameter
  comparisons are undefined at the pole and must not be used.

## 6. What not to do

- Do not add a second linear tolerance "just for booleans".
- Do not compare floats with `==` to decide topology.
- Do not average merged vertices.
- Do not use `f64::EPSILON` as a distance.
- Do not use a fixed `1e-9` in `uv` space.
- Do not widen a tolerance to make a failing test pass; fix the cause or fail
  the operation.

## 7. Verification

- `crates/math/src/tol.rs` unit-tests every rule at the boundary.
- The tolerance lint runs in CI.
- Phase 3's validator checks tolerance caps and incidence.
- Every tolerance-related bug gets a case in `corpus/failures/` with the
  tolerance values recorded.
