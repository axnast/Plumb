# Phase 6 report — fillets and chamfers (dress-up)

**Date:** 2026-12-13 (retroactive report at HEAD `16fd5cb`) · **Status:** implemented for the configurations below; multi-edge fillet chains and corner patches remain open limits (see Known limits). This report was written after the fact from the code and git history at this HEAD; numbers cited are from commit messages, test files, or commands run for this report.

## What shipped

Commit subjects are the evidence trail (in chronological order):

| Commit | Subject |
|---|---|
| `6cbb7c7` | feat(ops): add convex-solid edge chamfer (Phase 6 first slice) |
| `64f7c47` | Phase 6/7: convex edge fillet and revolve feature |
| `23a60f0` | Phase 6: concave (reflex) edge rounds via signed tool assembly |
| `df873c8` | Phase 6: fillet OCC gate corpus and differential test (9/9 within 1e-5) |
| `55a0101` | Phase 6: cylinder rim fillets via torus patch assembly |
| `86712ed` | Phase 6: cylinder rim chamfers via cone frustum assembly |
| `e0dfd04` | Phase 6: cone rim chamfers and fillets (plane+cone full-circle rims) |
| `e0f8c56` | Phases 6-8: slanted-end fillets, sketch features, STEP cone/sphere/torus |
| `f1410fd` | Phase 6: fillet/chamfer fuzz sweep (207 attempts, zero invalid results) |
| `a8f055d` | Phase 6: sequential multi-edge chamfers with variable distances |
| `5acfefd` | Phase 6: analytic dress-up gate (shaft/cone exact; box corner limit pinned) |

### Straight edges: `fillet_edge` (`crates/ops/src/fillet.rs`)

- Convex straight edges between two planar faces are replaced by a true
  cylindrical face tangent to both (`64f7c47`). A direct arrangement
  difference with a removal tool was tried first and abandoned (module
  docs): tangent seams have no sign change to seed the marching
  intersector. The result is instead assembled from exact face pieces
  (adjacent faces clipped at the tangent lines, endpoint faces with the
  corner replaced along the arc, other faces unchanged, plus the tool's
  cylindrical face) and stitched.
- Reflex (concave) edges get the mirror treatment (`23a60f0`): the same
  prism shape is *added*, with the cylinder centre on the empty (notch)
  side. Coplanar endpoint fragments split by boolean fixtures are
  merged before assembly.
- Slanted ends (`e0f8c56`): endpoint faces may be slanted at any
  dihedral to the edge. A slanted end plane cuts the fillet cylinder in
  a conic (an ellipse), sampled as a polyline bounding both the end
  face and the cylinder face; a plane perpendicular to the edge gives
  the circular arc as the special case.
- Errors are explicit (`FilletError`): `NonPlanarFace`,
  `NonStraightEdge`, `NonConvex` (neither convex nor reflex),
  `DegenerateEdge` (including a flat 180-degree edge), `InvalidRadius`,
  `RadiusTooLarge`, `MultiLoopFace`, `InvalidResult`.

### Circular rims: cylinder and cone

A full circular rim edge between one planar cap and one cylindrical or
conical face whose axis is perpendicular to the cap plane through the
circle centre is dispatched before the straight path:

- Fillet: a torus patch (`55a0101` cylinder, generalised to cones in
  `e0dfd04`). The arc centre is solved in the meridian cross-section
  from the signed distances to both faces (`R ± r` for a cylinder,
  shifted by the generatrix angle for a cone); one formula covers
  external rims, bore rims, and reflex shoulder bases. There are no
  endpoint caps because the edge is closed.
- Chamfer: a cone frustum through the two tangent circles
  (`86712ed` cylinder, `e0dfd04` cone; a cylinder patch instead when
  both tangent circles have the same radius). Distance along the cone
  generatrix counts on a conical face. Both convex rim signs (external
  and bore) remove material; the reflex shoulder case is rejected
  `NonConvex`.

Rim shapes outside this configuration (non-perpendicular or
non-coaxial) keep the straight path's `NonPlanarFace` error.

### Straight-edge chamfers: `chamfer_edge` (`crates/ops/src/chamfer.rs`)

For a convex planar solid the chamfer is one half-space clip
(`6cbb7c7`): the plane through the offset lines in the two adjacent
faces cuts every face (Sutherland–Hodgman), and the cut becomes the
chamfer face, so corner patches where the chamfer meets neighbouring
faces fall out of the clip. Convexity is checked against every face
plane; non-convex solids are **rejected** (`ChamferError::NonConvex`) —
chamfers are convex-only, for straight edges and rims alike.

### Sequential multi-edge chamfers: `chamfer_edges` / `chamfer_edges_variable`

`a8f055d` adds the shipped multi-edge chamfer API in
`crates/ops/src/chamfer.rs`. `chamfer_edges` applies one distance pair
to every edge; `chamfer_edges_variable` takes a per-edge
`(edge, d_face1, d_face2)` triple. Both:

- take edge ids of the *input* B-rep, capture endpoint coordinates and
  curve geometry up front, and re-locate each following edge in the
  intermediate result after every step (endpoint match within
  `tol.len * 10`, curve geometry as tie-break for closed edges, and a
  shortened-remainder match for edges truncated at a shared corner);
- are sequential only, in list order — no simultaneous blending and no
  corner patch where chamfers meet, so interacting chamfers may be
  order-dependent (documented on both functions);
- return an empty-slice call as a clone of the input, and propagate any
  per-step failure with no partial result.

### Fillet chains: not shipped at this HEAD

There is **no** `fillet_edges` / `fillet_edges_variable` in
`crates/ops/src/fillet.rs` at `16fd5cb` (grep for
`pub fn fillet_edges` finds nothing; only `fillet_edge` exists and is
re-exported from `crates/ops/src/lib.rs`). Sequential multi-edge fillet
chains are therefore not claimed here. What does exist is test-level
chaining: `dressup_gate2.rs` applies `fillet_edge` one edge at a time,
re-finding each edge geometrically — and pins exactly where that stops
(Verification below).

## Verification

### OCC fillet gate (`df873c8`)

`crates/ops/tests/fillet_gate.rs`
(`phase6_fillet_gate_matches_occ_volumes`) reads
`corpus/fillet/cases.json` (generated by `eval/gen_fillet_cases.py`
using OCCT `BRepFilletAPI_MakeFillet`), rebuilds each solid in Plumb,
locates the target edge geometrically, fillets it, and compares against
the OCC volume at relative tolerance `1e-5` (`VOLUME_REL_TOL`); the
un-filleted volume is checked against the recorded OCC pre-fillet
volume too. The corpus at this HEAD contains 9 cases (counted for this
report with a Python `json.load` over `cases["cases"]`): three
`box_edge`, two `wedge`, two `lprism_reflex`, two `slanted_prism`. The
commit subject records **9/9 within 1e-5**.

Command (not re-run for this report — the ops library is slow; result
as recorded in `df873c8` and the test's own tolerance):

```console
$ cargo test --release -p plumb-ops --test fillet_gate
```

A maximum relative difference of 6.2e-7 was supplied by the spawning
session for this report; that figure does not appear in the code, docs,
corpus, or git log at this HEAD, so the verifiable claim recorded here
is the protocol result: 9/9 within 1e-5.

### Fuzz sweep (`f1410fd`)

`crates/ops/tests/fillet_fuzz.rs`
(`fillet_chamfer_fuzz_panic_freedom_and_no_invalid_ok`) is a
deterministic seeded sweep (recorded in the commit: **207 attempts,
zero invalid results**). It generates boxes, cylinders, wedges, quad
prisms, L/U prisms with reflex edges, and oblique swept prisms,
rotates about half of them, and tries *every* edge of each solid with
both `fillet_edge` and `chamfer_edge` at log-uniform parameters in
`[0.01, 3] × feature_size`. Every `Ok` must pass `validate`, yield a
finite positive volume, and move volume in the classified direction
(convex fillet/chamfer removes, reflex round adds); `Err` is acceptable
for any reason and is histogrammed per error variant. No panics and no
invalid `Ok` results were found.

### Analytic dress-up gate (`5acfefd`)

`crates/ops/tests/dressup_gate2.rs` checks composed single-edge chains
against values computed in-test from the profile/cross-section geometry
(Pappus), not by re-running the op. The commit records the shaft and
cone cases matching *"at ~1e-15"*:

| Test | Case | Result |
|---|---|---|
| `stepped_shaft_shoulders_and_outer_rims_match_analytic_volume` | Stepped shaft: both reflex shoulders filleted, then all four outer flange rims chamfered; expected = analytic shaft volume + 2 shoulder additions − 4 rim removals | matches analytic expectation (commit: ~1e-15; test gate `SHAFT_REL_TOL = 1e-6`) |
| `cone_frustum_both_rim_fillets_match_pappus_loss` | Cone frustum (r 5→3, h 10), both rim fillets; expected loss is the Pappus kite-minus-sector volume at each rim | matches (commit: ~1e-15; test gate `CONE_REL_TOL = 1e-5`) |
| `box_sequential_fillets_stop_at_first_corner_junction` | Box edges filleted sequentially, each re-found by its original segment | first 4 mutually disjoint edges succeed with strictly decreasing volume; the 5th (first to share a corner with an earlier fillet) fails `DegenerateEdge` — **no corner patches**. The limit is pinned as the assertion, not asserted around |
| `negative_cases_return_errors_not_panics` | Oversize shoulder fillet radius 3.5 (annulus is 3 wide); chamfer on the reflex shoulder | `RadiusTooLarge` and `NonConvex` respectively; no panic |

Commands (test names verified to exist at this HEAD by grep; not
re-run for this report):

```console
$ cargo test --release -p plumb-ops --test dressup_gate2
$ cargo test --release -p plumb-ops --test fillet_fuzz -- --nocapture
```

## Known limits

- **No fillet corner patches, and no shipped `fillet_edges` chain API.**
  A fillet whose endpoint face is an earlier fillet's cylindrical face
  is rejected `DegenerateEdge`: the box test pins the boundary at 4
  disjoint edges succeeding and the 5th (corner-sharing) edge failing.
  Tangent/endcap intersections must lie on the boundary edges incident
  to the edge endpoints, all endpoint faces at one end must be
  coplanar, and the removal/addition prism must not reach any face
  beyond the adjacent and endpoint faces (`crates/ops/src/fillet.rs`
  module docs).
- **Chamfers are convex-only** (straight and rim): a reflex edge is
  `NonConvex`. Their sequential chains (`chamfer_edges*`) also have no
  corner patches — successive clips define the corner, and the result
  may depend on edge order.
- **Rims are restricted**: full-circle edges between one planar cap and
  one coaxial cylinder/cone with axis normal to the cap. Other curved
  edges keep `NonPlanarFace` (fillet) / `NonPlanarFace` or `NonConvex`
  (chamfer).
- Straight fillets require exactly two adjacent planar single-loop
  faces and a convex-or-reflex dihedral; flat (180°) edges are
  degenerate. Radii reaching outside an adjacent face are
  `RadiusTooLarge`, not clamped.
