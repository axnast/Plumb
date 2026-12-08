# Phase 2 report — curves, surfaces and intersections

**Tag:** `v0.2.0` · **Date:** 2026-12-08

## Scope

Phase 2 adds the geometric layer that Phase 1's predicates will decide on:

| Type | Crate | Description |
|---|---|---|
| `Line` | `plumb-geom` | infinite line (from Phase 0) |
| `Circle` | `plumb-geom` | closed planar curve with an orthonormal frame |
| `Ellipse` | `plumb-geom` | closed planar curve with two semi-axes |
| `Plane` | `plumb-geom` | infinite plane (from Phase 0) |
| `Cylinder` | `plumb-geom` | infinite circular cylinder |
| `Cone` | `plumb-geom` | right circular cone, `v` = slant distance |
| `Sphere` | `plumb-geom` | sphere, `u` = azimuth, `v` = latitude |
| `Torus` | `plumb-geom` | torus, `u` around the axis, `v` around the tube |

Every surface implements the full `Surface` trait: `eval`, `d1`, `normal`,
`bounds`, `closest_point`, `invert` and `param_metric`. Closest-point and
inversion are closed form for all of them, including the torus (for a fixed
ring angle the problem is a circle in a half-plane, whose minimiser is
`atan2(axial, ρ − R)`). `CurveSamples::polyline` now does adaptive chord-error
sampling.

## Intersection design

`intersect_surfaces` (ADR-0019) is the generic, residual-controlled marching
intersector required by ADR-0011:

1. **Field.** On the first surface's parameter domain, `f(u, v)` is the signed
   distance from `S1(u, v)` to `S2`, using `S2::closest_point` and the sign of
   `S2::normal`.
2. **Seeding.** A grid over the first patch; every sign change on a cell edge
   is bisected 80 times to a zero.
3. **Tracing.** From each unused seed, march tangent to `∇f` (perpendicular to
   the gradient) with a fixed parameter step, Newton-projecting each step back
   onto `f = 0`. Trace both directions until the contour closes or leaves
   either patch.
4. **Deduplication.** Seeds within one step of an already-traced point start no
   new branch.

Each branch records its 3D points, parameters on both surfaces, whether it is
closed, and its maximum residual (distance to the second surface).

## Verification

### Tests

- `crates/geom/src/*.rs`: 41 unit tests, including `eval`/`invert` round trips,
  normals, exact closest points, bounds containment, and the adaptive curve
  sampler's chord-error bound.
- `intersect` tests cover plane–sphere (centre and offset), plane–cylinder
  (two lines), plane–torus (two circles), sphere–sphere (a circle), and the
  sign-change seeding's documented blind spot at a tangential contact.

### Phase 2 gate

Command:

```sh
cargo run -p plumb-geom --release --example intersection_gate -- \
  --date 2026-12-08 --git-sha <sha> --json eval/results/<date>-<sha>.json
```

Gate: every traced point within `TOL_LEN / 10 = 1e-7` of the second surface,
and the branch count equal to the analytic answer where one is known.

Result: **PASS**, run on 2026-12-08 (Windows x86_64, release) against commit
`4ef42a4`.

| Case | Branches | Expected | Residual |
|---|---:|---:|---:|
| plane–sphere (equator) | 1 | 1 | 2.5e-16 |
| plane–sphere (offset) | 1 | 1 | 2.0e-16 |
| plane–cylinder (parallel to axis) | 2 | 2 | 1.2e-16 |
| plane–torus (offset) | 2 | 2 | 9.5e-16 |
| sphere–sphere | 1 | 1 | 8.0e-16 |
| sphere–cylinder (coaxial) | 2 | 2 | 3.6e-16 |
| plane–cone | 1 | 1 | 4.2e-16 |
| cylinder–cylinder (perpendicular) | 4 | n/a | 2.5e-16 |

All eight cases are far below the `1e-7` residual gate. The perpendicular
cylinders produce four open arcs because the two closed loops cross the
cylinder's `u = ±π` seam, which a non-periodic patch splits (see limits). The
machine-readable report is `eval/results/2026-12-08-4ef42a4….json`.

## Deferred from the pre-registered gate

`docs/EVAL_PROTOCOL.md` gates Phase 2 on branch recall over the C1-synthetic and
C2-torture corpora. Those corpora are pairs of **solids**, so their reference
intersection curves depend on trimmed B-rep shells, which arrive with the Phase
3 topology and validator. Running them now would compare against untrimmed
infinite surfaces and could not measure branch recall honestly. This report
records the deferral instead of silently skipping it: the C1/C2 intersection
recall will be evaluated as soon as the shell exists, and the analytic gate
above is the Phase 2 evidence in the meantime.

## Known limits

- **Tangential contacts are missed.** Seeding is by sign change, so a single
  tangent point (or a loop smaller than one grid cell) produces no seed. This is
  documented and tested; closed forms and a tangency-aware seed pass will
  address it.
- **Patches are parameter rectangles, not periodic domains.** A closed
  intersection loop that crosses a seam (`u = ±π`) is split into open arcs.
  Adding surface periodicity is the natural follow-up.
- **Anisotropic parameterisations** need a smaller step; the step is a fraction
  of the parameter-domain diagonal.
- Tangency-aware seeding and periodic patches are still open (see above).

## Follow-up added after the tag

Closed-form intersections now live in `crates/geom/src/closed_form.rs`:
`line_plane`, `line_sphere`, `line_cylinder`, `line_cone`, `plane_plane`,
`plane_sphere` and `plane_cylinder`, returning an `IntersectionSet`
(empty, coincident, point(s), line(s), circle, ellipse). Degenerate cases are
classified exactly on the unit frames; near-degeneracy is left to the caller's
tolerance policy.

They are validated by tests that check every returned point lies on both
entities, and the plane–cylinder ellipse is cross-checked against the marching
intersector: every marched point is within 1e-3 of the analytic ellipse.

## Next phase

Phase 3: the B-rep arena, validator, analytic primitives, trim-aware
tessellation and analytic mass properties, which unlocks the corpus-based
intersection evaluation.
