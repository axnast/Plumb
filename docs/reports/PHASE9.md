# Phase 9 report — structured-grid tessellation, mesh-volume audit, viewer

**Date:** 2026-12-13 (retroactive report at HEAD `fc23f95`) · **Status:** hardening ongoing. Structured-grid and sphere-pole tessellation, the primitive mesh-volume audit, fused mass integration, and the WASM viewer paths below are implemented at this HEAD; a partial-period torus-patch defect is pinned as a known defect, stitch performance work is in flight with no verified numbers at this HEAD, and one supplied timing figure could not be verified (flagged below). Numbers cited are from commit messages, code comments, or test files at this HEAD unless marked unverified.

## What shipped

Commit subjects are the evidence trail (in chronological order; `4b86307`
carries a Phase 8 subject but lands the sphere-pole half of this work):

| Commit | Subject |
|---|---|
| `0aec62c` | Phase 9: viewer primitives, booleans and STL export via WASM |
| `671bde9` | Phase 9: structured-grid tessellation for periodic faces |
| `f7d4636` | Phase 9: wasm rebuild script; bundle refreshed locally (gitignored) |
| `7e87864` | Phase 9: mesh signed-volume accuracy audit for primitives |
| `dc061d5` | Phase 9: fuse mass-per-sample integrations (bit-identical, ~1.6x faster) |
| `4b86307` | Phase 8: sphere pole structured grid tessellation |
| `fc23f95` | Phase 9: arrangement-shape tessellation audit tests |

### Structured-grid tessellation: full-period faces (`crates/topo/src/tessellate.rs`)

`tessellate` tries, for single-loop curved faces, `structured_grid` first and
`sphere_pole_grid` second, falling back to the zip + refiner path
(`tessellate.rs:129-137`). `structured_grid` (docs at `tessellate.rs:919-935`)
handles faces whose unwrapped loop is a **full-period parameter rectangle**:
a torus face (both parameters periodic), a torus patch (e.g. a rim fillet),
or a cylinder/cone lateral (`u` a full period within 0.999–1.001× the period,
`v` bounded or full). Detection is purely from the unwrapped loop: full
period in the periodic dimension(s) and every loop point on the rectangle
perimeter, with all four corners present and no pole/apex (degenerate
parameter metric) on the loop — otherwise it returns `None` and the existing
path keeps the face. Boundary segments shared with neighbouring faces are
preserved exactly: grid lines include all sample parameters of external
(non-seam) sides, with fan/zip transition strips where the two external
sides sample their shared edges differently; periodic seam sides use
near-uniform lines snapped to nearby boundary samples and weld via the
caller's `snap_coincident`. Spacing targets the full `tol.len` sagitta
(boundary sampling already holds external sides to `tol/4`). Grids over
4,000,000 points are refused (`None`, falling back) rather than built.
`671bde9` records the effect (commit claim): torus signed volume within 0.2%
(was 24–99% off); rotated cylinder 1020 triangles (was ~1M) at 0.01% volume
error.

### Sphere pole grid (`4b86307`, `tessellate.rs:1202-1229`)

`sphere_pole_grid` handles the complementary shape: a sphere face whose loop
is a **partial-period parameter rectangle with one collapsed pole edge** (a
sphere octant in azimuth/latitude). It builds a regular `(nu × nv)` grid up
to the last latitude line, then a fan from a single shared pole vertex (the
loop's pole point), instead of the collapsed row the zip + refiner path
mishandles. The three external sides (equator and two meridians) are B-rep
edges shared with neighbouring octants, so their exact sample parameters and
3D points are preserved via a frame strip zipping the dense boundary loop
onto an inset sparse-interior rectangle; at very coarse tolerances (sparse
grid too small to inset) the dense product grid is used directly. The code
comment notes why: a dense × dense product grid would need every boundary
sample in both directions at once (~1M triangles for an r=2 sphere at tol
1e-4). Full-period sphere faces, faces with no pole side, and non-rectangle
loops return `None`. `4b86307` records (commit claim): octant faces
watertight and valid at 1e-3/1e-4, signed volume within 0.1%.

### Mesh-volume audit: <1% on primitives (`crates/topo/src/primitives.rs`)

`mesh_signed_volume_matches_analytic_within_one_percent`
(`primitives.rs:1000-1070`) asserts, at both audit tolerances (1e-3 and
1e-4), that box, cylinder, both cone orientations and torus — plus rotated
variants of each — tessellate watertight, validate as meshes, and land
within 1% signed-volume error of analytic values. The test comment records
the worst observed case in its release probe: the torus at 1e-3, relative
error 0.17%. `sphere_mesh_signed_volume_within_one_percent_at_the_poles`
(`primitives.rs:1073-1119`) asserts the same <1% gate for the r=2 sphere
(density recorded in-comment: 20k triangles, rel. err 9.1e-4 at 1e-3; 193k,
9.7e-5 at 1e-4) and a rotated r=3 sphere at 1e-3. Note the history:
`7e87864` originally pinned the sphere pole defect at 36–52% error "pending
pole tessellation work"; that pin is superseded at this HEAD by `4b86307` —
the <1% sphere assertion above is the current truth, and the earlier figure
must not be quoted as current.

### Fused mass integration (`dc061d5`, `crates/topo/src/mass.rs`)

Volume, area and moment nested integrals previously recomputed the surface
point and derivatives per node (up to 5×); `integrate_h` evaluates them
together — one `eval` + `d1` per quadrature node, shared panels, nodes and
accumulation order. The code docs state this is exact: every accumulator
performs precisely the same floating-point operations in the same order as
the separate loops, so results are **bit-identical**, with the adaptive
panel count retained (panels clamped 8–256, panel width at most π/4).
`dc061d5` records "~1.6x faster" and a profile in which `mass_properties`
inside stitch's `validate` dominated arrangement booleans (550-case suite:
110s → 63s) — a commit-recorded measurement, not re-run for this report.

### Stitch performance: in flight, no numbers verified at HEAD

Stitch (`crates/ops/src/bsp.rs:563-737`, `stitch` + `Welder` +
`resolve_t_junctions`) is the polygon-to-B-rep assembly every boolean,
fillet and chamfer result passes through, and it ends with a full
`validate` of the stitched B-rep. At this HEAD what exists in the code is:
a spatial-hash `Welder` (cell = tolerance, deterministic lookup order) and,
in `resolve_t_junctions_once`, a spatial grid (cell = 256×tol) gathering
T-junction candidates when the welded set exceeds 8192 ids, with candidate
sort/dedup so hash order cannot leak into output; junction insertion
iterates to a fixed point with a 64-pass safety valve. **No timing figures
for stitch itself appear in `bsp.rs` at this HEAD, and no stitch-speedup
commit is in the Phase 9 log.** Stitch performance work is stated to be in
flight by a parallel agent; this report therefore claims no stitch numbers.
The only verified performance figure adjacent to stitch is the `dc061d5`
mass-fusion profile above (the cost was `mass_properties` called from
stitch's `validate`, not the stitch algorithm itself).

### Viewer: primitives, booleans, dress-up via WASM (`crates/wasm/src/lib.rs`, `web/src/`)

- `primitive_mesh`/`primitive_stl` (spec JSON: `box`/`cylinder`/`cone`/
  `sphere`/`torus`), `boolean_mesh`/`boolean_stl`/`boolean_volume` (two
  primitive specs, `union|subtract|intersect`, optional B translation and
  axis-angle rotation; volume is the exact analytic `mass_properties`
  volume, not a mesh volume) — `0aec62c`. Requests are hand-parsed strict
  JSON (missing/malformed fields are errors, never defaults; no serde).
  Results are validated before tessellation and tessellated **coarsely**
  for preview: `COARSE_REL_TOL = 2e-3` of the largest model dimension,
  never finer than `Tol::STANDARD` (`wasm lib.rs:157-160, 380-397`).
- Dress-up (`dressup_mesh`/`dressup_stl`, docs `wasm/src/lib.rs:566-577,
  956-971`): applies the single-edge `fillet_edge`/`chamfer_edge` ops
  sequentially to a primitive, re-finding each target edge geometrically
  (straight edges by original supporting line, rims by centre/radius)
  after each step re-indexes the topology. Eligible edges: box fillet =
  its four upright (Z-parallel) edges only (incident fillets would need
  corner patches the kernel does not build); box chamfer = all twelve;
  cylinder/cone = both rim edges; sphere/torus have no eligible edges and
  are rejected. Fillet skips edges it cannot dress and errors only if none
  dressed; chamfer propagates failure. Both ops run at `Tol::STANDARD`;
  only the final tessellation is coarse.
- Web side (`web/src/kernel.ts`, `fallback.ts`, `main.ts`): hybrid loading
  — WASM where exports exist, TypeScript fallback otherwise (fallback
  renders boxes only; a boolean fallback shows solid A approximated, no
  real CSG attempted). Dress-up has **no** TypeScript fallback: a stale
  WASM build surfaces an explicit "needs a rebuilt WASM kernel" error
  rather than a wrong shape. `f7d4636` adds `web/scripts/build-wasm.mjs`
  (locates/installs documentation for the matching wasm-bindgen CLI,
  builds for wasm32, verifies exports); the rebuilt bundle itself is
  gitignored/local.

### Perf caveat: box fillet cost in the viewer

The `dressup_mesh` docs state the mechanism (`wasm/src/lib.rs:967-971`): a
straight-edge fillet assembles its end arcs from sampled segments at
standard tolerance (hundreds per fillet), so filleting a box takes
noticeably longer — and tessellates far denser — than a chamfer or a rim
fillet; the B-rep assembly is at standard tolerance even though the preview
mesh is coarse.

**Unverified figure (flagged, not asserted):** a "7.7s" box-fillet viewer
probe time was supplied to this report as coming from these docs. It does
not exist there at this HEAD — grep for `7.7` / "seconds" over
`crates/wasm/src/lib.rs` (and `7.7s` over the full tree and git history)
finds no such text; the only timing language in the docs is the qualitative
cost note above. This report therefore does **not** claim a 7.7s figure.
If a probe measured it, the probe output is not in the tree at `fc23f95`.

## Verification

Not re-run for this report (docs-only). Test names verified to exist at
this HEAD (results as recorded in commit subjects / in-test comments):

```console
$ cargo test --release -p plumb-topo primitive_tessellation_sweep
$ cargo test --release -p plumb-topo mesh_signed_volume_matches_analytic_within_one_percent
$ cargo test --release -p plumb-topo arrangement_shape_tests
```

- Arrangement-shape audit (`fc23f95`, `arrangement_shape_tests`,
  `tessellate.rs:1854-2305`): hand-built sphere-octant (Case A), hollow
  tube (Case C) and torus wedge (Case B) solids, each first validated
  against analytic mass (<1e-6), then tessellated at 1e-3/1e-4 asserting
  watertight + mesh-valid + signed volume within 1%.
- Primitive sweep/audit (`primitives.rs`): the <1% assertions above,
  including rotated variants.

## Known limits

- **KNOWN DEFECT — partial-period torus wedge.** `structured_grid` requires
  a full period in `u`, so a torus patch spanning only part of a period
  (e.g. the arrangement shape ops would produce for a torus clipped by
  three planes: azimuthal wedge `0 ≤ u ≤ π/2`, slab `|z| ≤ r·sin(π/4)`)
  falls back to the zip + refiner path, which mishandles partial-period
  torus rectangles. Pinned at this HEAD as the ignored test
  `case_b_torus_patch_wedge_tessellates` (`tessellate.rs:2295-2304`) with
  probe numbers (2026-12-13, in the `#[ignore]` reason): full solid 363k
  triangles, not watertight, +7.1% volume at 1e-3; 1.48M triangles, −26%
  at 1e-4; outer patch alone 332k triangles at 1e-3, inner patch degenerate
  triangles. The wedge solid itself validates and its exact mass matches
  analytic (`case_b_torus_patch_wedge_validates`, not ignored) — the defect
  is tessellation-only. Desired behaviour once a patch path covers
  partial-period torus rectangles: watertight, valid, within 1% at both
  audit tolerances. **Not fixed at this HEAD.**
- **Other faces keep the zip + refiner path**, including
  full-period sphere faces and any loop that fails the rectangle/perimeter
  detection; structured grids over 4M points are refused and fall back.
- **Stitch performance is unverified at this HEAD** (see above): spatial
  hashing exists in `bsp.rs`, but no timing numbers are in the tree and
  stitch-speedup work is in flight elsewhere. The verified adjacent gain
  is mass fusion (~1.6×, bit-identical, `dc061d5`).
- **Viewer dress-up caveats:** sphere/torus dress-up unsupported; box
  fillets limited to the four upright edges (no corner patches); straight
  fillet assembly at standard tolerance is the slow path (qualitative doc
  note — the supplied 7.7s figure is unverified, see above); preview
  meshes are coarse (2e-3 relative), so viewer output is not kernel-
  tolerance geometry. The TypeScript fallback cannot dress up at all and
  approximates booleans as solid A.
