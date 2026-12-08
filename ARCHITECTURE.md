# Architecture

## 1. Purpose and non-goals

Plumb is a boundary-representation (B-rep) CAD kernel for analytic geometry:
planes, cylinders, cones, spheres, tori, and the curves that bound them. It is
built to be **robust first**: a slow correct answer beats a fast invalid solid.

Non-goals for v1.0: NURBS (Phase 9), mesh editing, CAM, rendering, constraints
beyond the 2D sketcher, and multi-user collaboration.

Success is measured against a pre-registered protocol
(`docs/EVAL_PROTOCOL.md`), not against feature checklists.

## 2. Quality attributes, in order

1. **Robustness** — no crashes, no invalid solids, no silently wrong topology.
2. **Correctness** — results agree with closed form and with OpenCascade within
   the published tolerances.
3. **Coverage** — analytic surface types and operations, added one at a time.
4. **Performance** — budgeted in §9, never at the cost of 1–3.

## 3. Crate graph

```
math ← geom ← topo ← ops ← {sketch, io, wasm, xtask}
```

- `math` is dependency-free apart from optional `serde`. It owns the tolerance
  policy and (from Phase 1) the exact predicates.
- `geom` knows curves, surfaces and intersections, but **not** topology IDs. Its
  intersection output is standalone geometry, which keeps `topo` able to depend
  on it without a cycle.
- `topo` owns the arena B-rep, the validator, primitives, tessellation and mass
  properties.
- `ops` owns booleans, chamfers, fillets and healing. It never mutates an input
  solid.
- `sketch`, `io`, `wasm` are front ends. `wasm` is the only crate that knows
  JavaScript exists.

Dependency direction is checked in CI.

## 4. B-rep data model

Arena allocation with typed indices; append-only within a solid. Operations
rebuild topology through a `BrepBuilder` rather than deleting in place, so
generational keys buy nothing.

```
Solid { shells, faces, loops, coedges, edges, vertices, surfaces, curves, points, tol }
Shell { faces, orientation }
Face  { surface, loops, same_sense, tol, provenance }
Loop  { coedges }
Coedge{ edge, next, prev, partner, sense, pcurve }
Edge  { curve, v0, v1, t0, t1, tol }
Vertex{ point, tol }
```

Every output entity carries `Provenance { input_solid, input_face }`, used for
debugging and for topological naming.

**Seam and pole convention** (fixed before primitives are written):

- every periodic surface has a seam at `u = 0`; faces crossing the seam are
  split there; one seam edge has two coedges whose pcurves differ by `2π`;
- sphere/cone poles use a degenerate loop and an explicitly flagged pole vertex;
- the validator uses the generalised Euler–Poincaré formula

  `V − E + F − H = 2(S − G)`, with `H = L − F` holes and `G` total genus.

A box gives `8 − 12 + 6 − 0 = 2`; a torus with one face, one seam and one vertex
gives `1 − 2 + 1 − 0 = 0`.

## 5. Exactness and tolerance

Two layers, never mixed:

1. **Exact layer.** Adaptive-precision `orient2d`, `orient3d`, `incircle`,
   `insphere` return an exact sign. They take no epsilon. All topology
   decisions (orientation, arrangement, point-in-polygon, sidedness) use them.
2. **Interpretation layer.** The tolerance policy (`docs/TOLERANCE.md`) decides
   whether input is degenerate, whether a point is "on" an entity, and how
   output is merged. It is passed explicitly as `&Tol`; there are no globals.

The exact layer lives in `crates/math/src/predicates.rs`: a floating-point
filter with a permanent bound, falling back to zero-eliminated expansions
(error-free transformations). The `*_detailed` variants expose whether the
fallback ran; the fallback rate is evaluated against the pre-registered gate.

Parameter-space tolerances are derived from the 3D tolerance through the
surface Jacobian. No module may invent its own epsilon.

## 6. Operation pipeline

From Phase 3 onward, every operation follows the same shape:

```
validate input → operate on a builder → tolerant merge → validate output
   → tessellate / mass properties → return
```

If validation fails, booleans retry with a deterministic perturbation sequence
and then log the case to `corpus/failures/`. The library never panics; `wasm`
converts structured errors to JavaScript exceptions.

## 7. Tessellation and mass properties

Tessellation is trim-aware: per-edge samples are computed once and shared by
both adjacent faces, so meshes are watertight by construction. Face interiors
are triangulated in `uv` with a constrained Delaunay triangulation and refined
by a sagitta bound (`TOL_LEN / 4`).

Mass properties are **analytic**, not mesh-based: the divergence theorem with
per-surface kernels and exact polygon moments, falling back to adaptive
quadrature on curved trims. A tessellated box cannot hit 1e-9 relative volume;
the analytic path can, and the Phase 3 gate requires it.

## 8. Determinism and error model

- No hash-map iteration in output paths; sorted vectors or `BTreeMap`.
- Fixed ray directions, fixed perturbation order, canonical merge IDs.
- Same input + same `Tol` ⇒ same output on the same target.
- Cross-target (native/wasm) golden comparisons use tolerances, never bitwise
  equality, because `sin/cos/atan2` may differ by ulps between libms.
- `KernelError` carries stage, entity reference, tolerance and a retryability
  flag; errors are serialisable so failing cases can be replayed.

## 9. Performance budgets (v1.0)

| Operation | Budget |
|---|---|
| predicate (filtered) | 20–50 ns |
| boolean, 100-face solids, native | < 100 ms |
| tessellation | < 10 ms per 1k triangles |
| viewer | 60 fps at 1e5 triangles |
| WASM bundle | < 5 MB gzip (target < 3 MB) |

## 10. Testing strategy

- unit tests per module;
- proptest properties (predicate vs exact arithmetic, round-trips, invariance);
- golden/snapshot tests for topology and meshes (per target);
- differential tests against OpenCascade through the `oracle/` process;
- fuzzing (`cargo-fuzz`) for parsers, predicates and booleans;
- the growing failure corpus, replayed on every PR;
- the pre-registered evaluation protocol at each phase gate.

## 11. Roadmap

Phase 0 setup → 1 math/robustness → 2 geometry → 3 topology → 4 viewer/IO →
5 booleans → 6 fillets/chamfers → 7 sketch/features → 8 hardening/v1.0 →
9 stretch (NURBS, SSI, offsets, shells, draft).

Each phase ends with tests, docs, a report and a tag. A surface type is added
only when every test for the previous types is green.
