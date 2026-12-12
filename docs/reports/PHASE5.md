# Phase 5 report (in progress) — booleans

**Date:** 2026-12-08 · **Status:** in progress, tracked as sub-phases.

| Sub-phase | Content | Status |
|---|---|---|
| 5.1 | Planar boolean engine: BSP union/difference/intersection, stitching, validator | done |
| 5.2 | Seam-aware parameterisation: `Surface::periods`, `unwrap_uv` | done |
| 5.3 | Exact mass kernels: boundary-integral face moments, exact circular trims | done |
| 5.4 | Curved-face tessellation refiner with shared boundary samples | done |
| 5.5 | Curved B-rep primitives (cylinder first, then cone/sphere/torus) | done: cylinder, cone, sphere, torus valid with exact mass; sphere tessellation near poles still open |
| 5.6 | Curved booleans: SSI-based face splitting and classification | done: arrangement engine, cylinder∩box and cylinder−box at 1e-6; faces with holes supported |
| 5.7 | Pre-registered corpus gate: C1/C2 through the OCP oracle | executed (see below): C2 criterion met, C1 criterion **not met**, no `v0.5.0` tag |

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

### `boolean_solids` on curved faces (arrangement, 5.6)

When either solid has a non-planar face, the BSP is replaced by a surface
arrangement (`plumb_ops::arrangement`):

1. each face's loop is sampled in 3D and in its surface's parameter space,
   seam-unwrapped with `wrap_delta`;
2. every overlapping face pair is intersected with the marching intersector;
3. each branch is split at its crossings with both face loops and the pieces
   inside both are kept, so the two faces of a seam share exactly the same
   points;
4. per face, the pieces are chained and the face region is split along them
   (`split_polygon`), or, for a closed curve entirely inside the face, into
   its interior;
5. every region is classified against the other solid with `locate_point`
   and kept according to the operation;
6. the kept pieces keep their source surfaces and are stitched by the same
   welder/T-junction pass as the planar path, then validated.

Gates (the volume is checked against the analytic value):

| Case | Expected | Result |
|---|---|---|
| cylinder (r=1, h=2) ∩ box (10×10×3 centred) | π·1.5 | passes at 1e-6 relative |
| cylinder − box | π·0.5 | passes at 1e-6 relative |

The seam edges are chords of the exact intersection curve (the faces keep
their exact surfaces); the chord error is set by the marching step.

## Not done yet

- **Holes in a face (done).** A closed intersection curve inside a face now
  emits the complement as a multi-loop face; stitch, mass (holes subtract)
  and tessellation (bridged holes) all support it. Regression test:
  cylinder-through-box union. Remaining hole-adjacent limit: a face with more
  than one closed intersection curve at once still returns
  `UnsupportedArrangement`.
- **Sphere tessellation at the poles.** The sphere B-rep (eight octant faces)
  validates with exact mass, and the cone tessellation is watertight, but
  sphere tessellation near the poles is not yet watertight: refinement around
  the duplicated pole point produces overlapping slivers at fine tolerances.
  Torus tessellation is watertight.
- **Curved-face refiner quality (found by the Phase 8 hardening sweep,
  `primitive_tessellation_sweep`).** Watertightness alone masks wrong
  geometry on doubly-periodic faces: the torus mesh is watertight at 1e-3
  but its signed volume is ~24% of exact; a rotated cylinder explodes to
  ~1M triangles at 1e-3 (vs ~1k axis-aligned) with volume ~73% of exact;
  sphere meshes contain degenerate triangles at both 1e-3 and 1e-4
  (`Mesh::validate` errs). Root cause is the zip-triangulation + edge-bisection
  refiner on faces whose parameter domain wraps in both directions (and on
  rotated frames generally). A structured-grid triangulation for periodic
  parameter rectangles is the known remedy; until then, treat curved-face
  tessellation volumes with suspicion and prefer the B-rep mass kernels.
- **Exact seam curves.** The seam is a chord polyline rather than an exact
  circle/ellipse edge; accuracy is set by the march step (`MARCH_STEP`).

## Corpus gate (5.7, executed 2026-12-11)

The gate driver (`eval/run_gate.py`, OCP oracle installed locally) ran Plumb
against OpenCascade over a stride-25 C1 sample (80 of 2000 cases, all 12 modes)
and the full C2 torture corpus (210 runnable analytic cases + 10 must-reject),
comparing volumes at relative tolerance 1e-6. Full tables and per-case records
are in `eval/results/gate-c1c1ca9cbda5.{json,md}` (earlier runs:
`gate-9bf313cad6df.*`, `gate-45ae2d5d0c38.*`, `gate-b7769e9aca73.*`,
`gate-22862ac90de8.*`). Face-with-hole support and the seam/loop sampling
alignment landed between runs, taking C2 from 203 to 210/210.

- **C1 sample: 67 pass, 11 Plumb errors, 2 volume mismatches (83.8%).**
  Required: ≥ 99%. **Not met.**
- **C2: 210/210 pass (100%), must-reject 10/10 rejected.** **Met.**

Failure classes in the C1 sample: coaxial mode fails entirely (0/7, invalid
stitches at rim seams in cylinder–cylinder/cone pairs even after seam-point
absorption), 3 rotated-mode invalid stitches, 2 unsupported region shapes,
2 classification ambiguities (every ray grazes), and 2 nested volume
mismatches (concentric sphere/torus shells: classification keeps a wrong
subset of faces). The pre-registered gate is therefore **not passed** (C1
criterion) and no `v0.5.0` tag is cut. Closing it needs the coaxial seam
closure fixed (entry/exit points at rim seams still leave a handful of
unpaired edges), classification ambiguity fallbacks, and the sphere-pole
tessellation work recorded above. The full 2,000-case C1 run also remains:
at current speed (seconds per curved case in release) it is a multi-hour
job, and the remaining defects above must close first.
- **Performance.** The BSP path is O(n log n)-ish per tree but the welding and
  T-junction passes are quadratic; fine for primitives, not yet for large
  models.
- **Tolerant merging.** Coincident-but-not-welded geometry beyond `Tol::len`
  is rejected rather than merged; the tolerant merge stage is Phase 8 work.
