# Phase 5 report (in progress) — booleans

**Date:** 2026-12-08 · **Status:** union, difference and intersection work for
planar-faced solids; curved faces and the pre-registered corpus gate pending.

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

  Progress: `Surface::periods` and `unwrap_uv` are implemented (u-periodic for
  sphere, cylinder, cone; both parameters for the torus) and the loop samplers
  in mass properties and tessellation now unwrap at seams. The remaining
  blocker is exact mass integration for curved trims: polygonising a circle at
  chord error `e` has relative area error of order `e · perimeter / area`, so
  reaching `1e-9` by sampling alone would need ~10⁵ points and quadratic ear
  clipping. The planned fix is the boundary-integral form of the face
  integrals (Green's theorem in parameter space), which integrates the exact
  circle arcs instead of their chords.
- **Corpus gate.** The pre-registered Phase 5 gate (C1 ≥ 99%, C2 100%, OCC
  volume agreement within 1e-6) needs the C1/C2 solid corpus and the OCP
  oracle in the loop; it is not claimed here.
- **Performance.** The BSP path is O(n log n)-ish per tree but the welding and
  T-junction passes are quadratic; fine for primitives, not yet for large
  models.
- **Tolerant merging.** Coincident-but-not-welded geometry beyond `Tol::len`
  is rejected rather than merged; the tolerant merge stage is Phase 8 work.
