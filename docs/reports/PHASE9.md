# Phase 9 report — structured-grid tessellation, mesh-volume audit, viewer

**Date:** 2026-12-13 (retroactive report originally at HEAD `fc23f95`; refreshed 2026-12-14 at HEAD `686608c`) · **Status:** hardening ongoing. Structured-grid and sphere-pole tessellation, the primitive mesh-volume audit, fused mass integration, the WASM viewer paths, the stitch junction-grid speedup (`e991d63`), and the partial-period torus-wedge fix (`5d0ce34`) below are implemented at this HEAD. One supplied timing figure (7.7s box fillet) still could not be verified (flagged below). Numbers cited are from commit messages, code comments, or test files at HEAD `686608c` unless marked unverified.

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
| `e991d63` | Phase 9: stitch junction grid built once + stamp-array cell dedup (bit-identical) |
| `5d0ce34` | Phase 9: partial-period structured grid for rectangle faces (torus wedge fixed) |

### Structured-grid tessellation: full-period faces (`crates/topo/src/tessellate.rs`)

`tessellate` tries, for single-loop curved faces, `structured_grid` first and
`sphere_pole_grid` second, falling back to the zip + refiner path.
`structured_grid` (`tessellate.rs:941` at HEAD) handles faces whose unwrapped
loop is a **full-period parameter rectangle**:
a torus face (both parameters periodic), a torus patch (e.g. a rim fillet),
or a cylinder/cone lateral (`u` a full period within 0.999–1.001× the period,
`v` bounded or full). Detection is purely from the unwrapped loop: full
period in the periodic dimension(s) and every loop point on the rectangle
perimeter, with all four corners present and no pole/apex (degenerate
parameter metric) on the loop — otherwise it returns `None` and the existing
path keeps the face. Partial-period rectangles (no full-period span) are
delegated by `structured_grid` to `partial_rectangle_grid`
(`tessellate.rs:1239`, added by `5d0ce34`; see below), except
**v-full-only rectangles, which remain on the zip + refiner fallback**.
Boundary segments shared with neighbouring faces are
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

### Partial-period rectangle grid: torus wedge FIXED (`5d0ce34`, `partial_rectangle_grid`)

`5d0ce34` removes the full-period-`u` requirement for partial rectangles:
when `u` is not a full period, `structured_grid` delegates to
`partial_rectangle_grid`, which builds a frame + inset-sparse-interior grid
mirroring `sphere_pole_grid` (exact external boundary sample parameters are
preserved on every side, since a partial rectangle has no seam side of its
own). A **v-full-only** rectangle (seam in `v` rather than `u`) still returns
`None` and keeps the zip + refiner fallback — that remains a known limit
(see Known limits). The commit records (commit claim, `5d0ce34` message):
torus wedge tessellation **363k tris / not watertight → 5.5k tris /
watertight, volume rel. err 5.5e-4 @1e-3; full-period path byte-identical**.
The previously ignored test `case_b_torus_patch_wedge_tessellates`
(`tessellate.rs:2691` at HEAD) is now un-ignored and asserts watertight,
valid, within 1% at both audit tolerances, with a sane coarse-tolerance
triangle count.

### Sphere pole grid (`4b86307`)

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

### Stitch performance: junction grid landed (`e991d63`, `crates/ops/src/bsp.rs`)

Stitch (`bsp.rs:563`, `stitch` + `Welder` + `resolve_t_junctions`) is the
polygon-to-B-rep assembly every boolean, fillet and chamfer result passes
through, and it ends with a full `validate` of the stitched B-rep.
`git log --oneline --grep="stitch"` finds the speedup commit
`e991d63` ("Phase 9: stitch junction grid built once + stamp-array cell
dedup (bit-identical)"). It adds `JunctionGrid` (`bsp.rs:811`): the
T-junction spatial grid is built once and reused across rings/passes
(welder points are immutable after welding), the per-edge `BTreeSet`
candidate dedup is replaced by generation stamps, and the outer ring is
no longer resolved twice. Bit-identity is the safety claim: the commit
message records **corpus volumes byte-identical**.

Recorded timings (corpus cases; before → after):

| Case | Before | After |
|---|---|---|
| C1/000550 | 154.5s | 81.7s |
| C1/000675 | 20.1s | 15.7s |
| C1/001750 | 61.6s | 42.8s |
| C1/000467 | 23.5s | 18.0s |

Provenance: the 000550 pair, the byte-identical claim, and "total subset
−39%" are verbatim in the `e991d63` commit message (verified via
`git show e991d63`). The 000675 / 001750 / 000467 pairs were supplied with
this refresh from the stitch agent report; they do not appear in the
commit message, the tree, or `git log --all` message search at HEAD —
flagged here as agent-reported, not in-repo verified. The earlier
adjacent gain remains the `dc061d5` mass-fusion profile above (the cost
was `mass_properties` called from stitch's `validate`).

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
probe time was supplied to this report as coming from these docs. Re-grep
at HEAD `686608c` still finds no evidence: `git grep '7\.7' HEAD` excluding
this report hits only STEP corpus binaries and unrelated reference numbers
in `eval/results/*.json`; `git log --all -S '7.7s'` hits only `0f0a085`
(the commit that created this report). The only timing language in the
viewer docs is the qualitative cost note above. This report therefore
does **not** claim a 7.7s figure. If a probe measured it, the probe output
is not in the tree or git history at `686608c`.

## Verification

Not re-run for this report (docs-only). Test names verified to exist at
this HEAD (results as recorded in commit subjects / in-test comments):

```console
$ cargo test --release -p plumb-topo primitive_tessellation_sweep
$ cargo test --release -p plumb-topo mesh_signed_volume_matches_analytic_within_one_percent
$ cargo test --release -p plumb-topo arrangement_shape_tests
```

- Arrangement-shape audit (`fc23f95`, `arrangement_shape_tests`,
  `tessellate.rs:2258` at HEAD): hand-built sphere-octant (Case A), hollow
  tube (Case C) and torus wedge (Case B) solids, each first validated
  against analytic mass (<1e-6), then tessellated at 1e-3/1e-4 asserting
  watertight + mesh-valid + signed volume within 1%. Case B's wedge test
  (`case_b_torus_patch_wedge_tessellates`, `tessellate.rs:2691`) is
  un-ignored since `5d0ce34`.
- Stitch commit verified in-repo: `git log --oneline --grep="stitch"`
  lists `e991d63`; its message records the 000550 timing pair,
  byte-identical corpus volumes, and total-subset −39%.
- C3 cross-reference (no C3 figures were in the earlier version of this
  report, so none needed correcting here): `345807f` ("Phase 8: correct
  C3 manifest reference for cylinder_minus_sphere (OCCT recomputed)")
  flips that file `MassMismatch → Imports`; `docs/C3.md` at HEAD records
  **C3 now 25/25** imported, validator-valid, and mass within 1e-6 of OCCT.
- Primitive sweep/audit (`primitives.rs`): the <1% assertions above,
  including rotated variants.

## Known limits

- **FIXED — partial-period torus wedge (`5d0ce34`).** Previously
  `structured_grid` required a full period in `u`, so a torus patch
  spanning only part of a period (azimuthal wedge `0 ≤ u ≤ π/2`, slab
  `|z| ≤ r·sin(π/4)`) fell back to the zip + refiner path, which produced
  363k triangles, not watertight, +7.1% volume at 1e-3 (1.48M tris, −26%
  at 1e-4). `partial_rectangle_grid` now covers partial-period rectangles:
  **5.5k tris, watertight, volume rel. err 5.5e-4 @1e-3** (commit claim),
  full-period path byte-identical, and
  `case_b_torus_patch_wedge_tessellates` is un-ignored.
- **Remaining limit — v-full-only rectangles.** A partial-period rectangle
  whose seam is in `v` (full period in `v`, bounded in `u`) still returns
  `None` from `structured_grid` and keeps the zip + refiner fallback
  (`tessellate.rs`, `if v_full { return None; }` in the `!u_full` branch).
- **Other faces keep the zip + refiner path**, including
  full-period sphere faces and any loop that fails the rectangle/perimeter
  detection; structured grids over 4M points are refused and fall back.
- **Stitch timings partially in-repo verified** (see Stitch section):
  000550/bit-identical/−39% are in the `e991d63` commit message; the
  000675, 001750 and 000467 pairs are agent-reported only. The verified
  adjacent gain is mass fusion (~1.6×, bit-identical, `dc061d5`).
- **Viewer dress-up caveats:** sphere/torus dress-up unsupported; box
  fillets limited to the four upright edges (no corner patches); straight
  fillet assembly at standard tolerance is the slow path (qualitative doc
  note — the supplied 7.7s figure is unverified, see above); preview
  meshes are coarse (2e-3 relative), so viewer output is not kernel-
  tolerance geometry. The TypeScript fallback cannot dress up at all and
  approximates booleans as solid A.

## Manual browser check (done via the in-app browser)

Executed end-to-end in a real Chromium browser against `vite preview`
of the built site with the WASM bundle rebuilt from HEAD:

- Kernel label "Rust · WASM · v0.4.0"; no console errors.
- Box 60x40x30, Boolean "Primitive A only", **Fillet** r=5: four upright
  edges rounded, triangles 2756, volume **71328.3 mm³ (mesh)** vs exact
  71356.19 (rel 3.9e-4, within the documented coarse preview).
- **Chamfer** d=5: all twelve edges cut, volume **66250.0 mm³** exactly
  (matches the native probe).
- **Download STL** with dress-up active produced `plumb-chamfer.stl`.
- Fallback path (same build served without `wasm/`): kernel label
  "TypeScript fallback · v0.4.0-ts" and clicking Fillet shows the red
  error "Edge dress-up needs the Rust/WASM kernel — the TypeScript
  fallback cannot fillet/chamfer."

Original click path (kept for re-runs):

1. Rebuild WASM (`web/scripts/build-wasm.mjs` or `npm run build:wasm`),
   `npm run build`, serve `web/dist`. Kernel label must read
   "Rust · WASM".
2. Boolean = "Primitive A only", Primitive A = Box 60/40/30. Click
   **Fillet** in "Edge dress-up": status shows "Working…", then four
   upright corners rounded, volume ≈ 71356 mm³, triangles ≈ 2756.
   Click **Chamfer**: all 12 edges cut, ≈ 66250 mm³. Click the active
   button again to turn dress-up off.
3. With Fillet active, **Download** yields `plumb-fillet.stl`.
4. Fallback path: serve without `wasm/plumb_wasm.js` (label becomes
   "TypeScript fallback"), click **Fillet** → red error "Edge dress-up
   needs the Rust/WASM kernel — the TypeScript fallback cannot
   fillet/chamfer." and triangles/volume "—".

## Phase 9 exit-criteria status

Exit criteria below are this report's synthesis of the Phase 9 work items
described above, assessed at HEAD `686608c`:

| Criterion | Status | Evidence |
|---|---|---|
| Full-period structured-grid tessellation (torus/cylinder/cone) | Done | `671bde9`; `structured_grid` (`tessellate.rs:941`) |
| Sphere-pole grid (octants watertight, <1% volume) | Done | `4b86307`; `sphere_pole_grid`; sphere <1% audit (`primitives.rs:1073`) |
| Partial-period rectangle grid (torus wedge) | Done | `5d0ce34`: 363k→5.5k tris, rel. err 5.5e-4 @1e-3, watertight; test un-ignored (`tessellate.rs:2691`) |
| Primitive + arrangement mesh-volume audit <1% | Done | `7e87864` + `fc23f95` (`primitives.rs:1000`, `tessellate.rs:2258`) |
| Fused mass integration, bit-identical | Done | `dc061d5` (~1.6×, commit-recorded) |
| Stitch performance speedup, bit-identical output | Done | `e991d63` (`JunctionGrid`, `bsp.rs:811`): volumes byte-identical; 000550 154.5→81.7s in commit message; three further case pairs agent-reported only |
| WASM viewer primitives/booleans/STL + dress-up | Done, with caveats | `0aec62c`; box fillet = 4 upright edges only, coarse preview, no TS dress-up fallback (see Known limits) |
| C3 corpus cross-reference current | Done (cross-ref) | `345807f`: C3 now 25/25 imported/valid/mass-correct (`docs/C3.md`); no stale C3 numbers were in this report |
| v-full-only partial rectangles on structured path | Done | Sphere pole-to-pole + torus v-full wedges watertight <1e-3 vol err (case D/E tests in `tessellate.rs`) |
| Non-rectangle / >4M-point faces on structured path | Hardening ongoing | Refused → zip + refiner fallback by design |
| Viewer box-fillet timing quantified in-repo | Hardening ongoing | 7.7s figure unverified — no tree/git evidence at `686608c` (see above) |
| Hardening generally (fallback faces, dress-up corners, coarse preview) | Ongoing | Known limits above; Phase 9 status line remains "hardening ongoing" |
