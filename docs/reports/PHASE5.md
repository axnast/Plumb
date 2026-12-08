# Phase 5 report (in progress) — booleans

**Date:** 2026-12-08 · **Status:** in progress, tracked as sub-phases.

| Sub-phase | Content | Status |
|---|---|---|
| 5.1 | Planar boolean engine: BSP union/difference/intersection, stitching, validator | done |
| 5.2 | Seam-aware parameterisation: `Surface::periods`, `unwrap_uv` | done |
| 5.3 | Exact mass kernels: boundary-integral face moments, exact circular trims | done |
| 5.4 | Curved-face tessellation refiner with shared boundary samples | partial: refiner done, seam stitching open |
| 5.5 | Curved B-rep primitives (cylinder first, then cone/sphere/torus) | partial: cylinder validates with exact mass, tessellation seam open |
| 5.6 | Curved booleans: SSI-based face splitting and classification | pending |
| 5.7 | Pre-registered corpus gate: C1/C2 through the OCP oracle | pending |

## What is implemented

### `intersect_solids` (convex path)

For two convex, planar-faced B-reps: clip every face polygon against every face
plane of the other solid with exact `orient3d` side tests, group the survivors
by plane, and take the convex hull of each group (the result is convex). Then
weld, stitch and validate.

### `boolean_solids(a, b, op, tol)` (BSP path)

The classic BSP CSG algorithm, for general planar-faced solids:

1. Each solid becomes oriented polygons.
2. A BSP tree is built over each polygon set.
3. `Union`, `Difference` and `Intersection` are the standard combinations of
   `clip_to` and `invert`.
4. The output polygon soup is welded within `Tol::len`, T-junctions are
   resolved by inserting any welded vertex lying on an edge, edges are shared
   between faces and coedges are paired.
5. The result is validated; anything invalid is an error, never a solid
   (ADR-0007).

Vertex sides against splitting planes use the exact `orient3d` predicate; only
the split points are floating point, and they are merged by tolerance.

## Verification

`plumb-ops` unit tests (the validator and the analytic mass properties are the
checks):

| Case | Expected | Result |
|---|---|---|
| union of two 2³ boxes offset by 1 in x | 12 | exact to 1e-9 |
| difference of the same pair | 4 | exact to 1e-9 |
| intersection of the same pair | 4 | exact to 1e-9 |
| union of disjoint 2³ boxes | 16 | exact to 1e-9 |
| difference 4³ box − concentric 2³ box | 56 | exact to 1e-9 |
| union/intersection of identical 2×3×4 boxes | 24 | exact to 1e-9 |
| `V(A∪B) + V(A∩B) = V(A) + V(B)` over four box pairs | identity | holds to 1e-9 |
| `V(A−B) = V(A) − V(A∩B)` over four box pairs | identity | holds to 1e-9 |
| rotated box ∩ box: BSP vs convex engine | agree | agree to 1e-9 relative |
| face-touching boxes: intersection | no volume | empty or rejected; union = 16 |
| thin overlap (1e-4): intersection and union | 4e-4, 16 − 4e-4 | exact to 1e-9 relative |

Every result passes the validator (references, incidence, orientation, Euler
with components and genus, positive volume), and the tessellated results of the
convex path are watertight. The rotated-box case is checked by two independent
implementations (BSP and the convex hull path) against each other.

A robustness note: split points are rounded, so a vertex within `Tol::len` of a
splitting plane is classified coplanar instead of by its exact sign. Without
that, a polygon could be re-split by its own plane indefinitely; the exact
predicate still decides every vertex farther than the tolerance from the plane.

## Not done yet

- **Curved faces.** The boolean works on planar-faced solids; cylinder, cone,
  sphere and torus faces need the curved-face tessellator and curved mass
  kernels first.

  Progress: 5.2 and 5.3 are done. `Surface::periods` and `unwrap_uv` handle
  seams, and mass properties now use the boundary-integral form of the face
  integrals (Green's theorem in parameter space), so a circular trim is
  integrated exactly instead of by chord error. A unit test on a two-face disk
  "lens" confirms area `2πr²` to 1e-14 with zero volume. Curved-face
  tessellation (5.4) and the cylinder B-rep (5.5) are next.

  5.4/5.5 progress: the curved-face refiner is implemented and tested
  (boundary segments are never split, interior midpoints are shared, the
  sagitta bound is asserted on a cylinder). `cylinder_brep` is built with the
  seam convention (two vertices, three edges, three faces) and **validates with
  exact mass**: volume `πr²h` and area `2πr² + 2πrh` below 1e-12 relative. Its
  tessellation still has one unbalanced directed edge at the seam, so that test
  is `#[ignore]`d with the reason rather than passed. The open item is the
  lateral face's seam stitching between its double seam use and the cap's
  circular edge.
- **Corpus gate.** The pre-registered Phase 5 gate (C1 ≥ 99%, C2 100%, OCC
  volume agreement within 1e-6) needs the C1/C2 solid corpus and the OCP
  oracle in the loop; it is not claimed here.
- **Performance.** The BSP path is O(n log n)-ish per tree but the welding and
  T-junction passes are quadratic; fine for primitives, not yet for large
  models.
- **Tolerant merging.** Coincident-but-not-welded geometry beyond `Tol::len`
  is rejected rather than merged; the tolerant merge stage is Phase 8 work.
