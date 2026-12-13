# Phase 8 report — STEP writer/reader, C3 corpus, sealed C5 harness

**Date:** 2026-12-13 (retroactive report at HEAD `fc23f95`) · **Status:** implemented with blockers listed (see Known limits: one C3 mass blocker remains open, and the C5 gate has **not** been evaluated). This report was written after the fact from the code and git history at this HEAD; numbers cited are from `docs/C3.md`, `docs/C5.md`, commit messages, test files, or commands run for this report.

## What shipped

Commit subjects are the evidence trail (in chronological order):

| Commit | Subject |
|---|---|
| `ce1fbdc` | Phase 8: STEP AP214 writer for planar/cylindrical subsets |
| `898e241` | Phase 8: STEP AP214 reader for planar/cylindrical subsets |
| `e0f8c56` | Phases 6-8: slanted-end fillets, sketch features, STEP cone/sphere/torus |
| `db8b017` | Phase 8: STEP reader OCCT wrappers, C3 corpus, writer bound orientation fix |
| `04685cc` | Phase 8: deterministic boolean fuzz harness (897 ops, zero panics/invalid) |
| `4212a01` | Phase 8: STEP ellipse curves in writer and reader |
| `68616e4` | Phase 7 generalised sweep; Phase 8 C3 corpus expansion to 25 cases |
| `4e1a090` | Phase 8: C5 held-out generator (generation only, not evaluated) |
| `917713c` | Phase 8: STEP B-spline and hyperbola master-curve import via subdivision |
| `13b6cb0` | Phase 5/8: junction polish on all incident surfaces, complement-region mass, centroid factor fix |
| `3dbca95` | Phase 8: named solids in STEP writer (PlumbSolidN) |
| `01ba945` | Phase 8: sealed C5 gate harness (refuses unauthorized runs) |
| `c853abe` | Phase 8: B-spline surface STEP import as welded planar facets |
| `16fd5cb` | Phase 8: seam-slit loop splitting in mass integration; C3 docs refreshed |
| `791888d` | Phase 8: decode doubled backslash in STEP string literals |
| `192bd34` | Phase 8: opt-in tolerant vertex welding in BrepBuilder; lint annotation (see provenance note under Tolerant welding) |

### STEP writer: analytic subset + named solids (`crates/io/src/step.rs`, `docs/STEP.md`)

`write_step` writes a STEP Part 21 file declaring AP214 (`AUTOMOTIVE_DESIGN`)
for closed manifold solids whose faces are `Plane`, `Cylinder`, `Cone`,
`Sphere` or `Torus` and whose edges are `Line`, `Circle` or `Ellipse`
(module docs, `step.rs:1-8`; entity mapping in `docs/STEP.md`). Anything
outside that subset reachable from a shell is rejected with
`StepError::Unsupported` *before anything is written* (the file is assembled
fully in memory first); degenerate geometry, dangling indices, empty
shells/faces/loops and a non-positive/non-finite tolerance are the other
`StepError` variants. `Tol::STANDARD` gives the file uncertainty of 1e-6 mm;
units are millimetres; the `FILE_NAME` timestamp is a fixed placeholder, so
output is byte-for-byte deterministic for a given B-rep.

Named solids (`3dbca95`): each shell's `CLOSED_SHELL` and
`MANIFOLD_SOLID_BREP` carry deterministic 1-based names `PlumbSolid1`,
`PlumbSolid2`, … in shell order (`step.rs:663` and the two-solid round-trip
test asserting both names and shell order). The product root is shared
(`plumb 1`); no colours/presentation entities are written, and shell
orientation is not encoded separately (faces carry it; shells are assumed
outward-oriented). Pcurves are not written (`docs/STEP.md` Known limits), so
consumers re-derive edge-on-surface geometry from the 3D edges.

### STEP reader: analytic subset (`crates/io/src/step_read.rs`)

`read_step(input, tol)` tokenises the ISO-10303-21 `DATA` section (nested
lists, `.T.`/`.F.`, `''`-escaped strings, `*`/`$` omitted arguments, complex
instances, `/* */` comments — module docs, `step_read.rs:1-44`) and interprets
only what is reachable from a `MANIFOLD_SOLID_BREP`, falling back to bare
`CLOSED_SHELL`s; several solids become several shells of one `Brep`.
Product/representation/unit scaffolding is ignored; named entities carry no
meaning on import and units are assumed millimetres (not converted).
Vertices are welded by coordinate proximity within `tol.len` (the reader's
own welding, distinct from `BrepBuilder` welding below). The imported B-rep
must pass `plumb_topo::validate` or the read fails with
`StepReadError::Invalid`; other variants are `Parse`, `Unsupported` and
`DanglingReference`.

OCCT-shaped files (`db8b017`): `SURFACE_CURVE`/`SEAM_CURVE` wrappers unwrap
to their master (3D) curve, ignoring the pcurve list; `EDGE_CURVE` sense
relations and the `FACE_BOUND` orientation reversal rule are applied as
documented in the module docs. A `VERTEX_LOOP` beside an `EDGE_LOOP` bound
is dropped; as the *sole* bound of a spherical face (OCCT's untrimmed whole
sphere) the face is expanded to the eight octant faces of the same sphere,
provided the vertex lies on the sphere within tolerance. Ellipse edges
(`4212a01`) use the scaled `atan2` eccentric-angle form in both directions.

### B-spline curve and hyperbola import via subdivision (`917713c`)

`B_SPLINE_CURVE` / `B_SPLINE_CURVE_WITH_KNOTS` master curves (optionally
rational) and `HYPERBOLA` master curves — which OCCT writes for intersection
edges — have no kernel curve type, so the reader subdivides them into line
chains: general-degree de Boor evaluation (including rational weights) for
B-splines, analytic branch sampling
(`centre + branch·a·cosh t·x + b·sinh t·y`, `docs/C3.md` blocker 2) for
hyperbolas, recursive subdivision until midpoint deviation is at most
`tol.len / 4`, **capped at 4096 segments per edge**
(`MAX_SEGMENTS_PER_EDGE`, `step_read.rs:824-827`). Endpoints remain the
original STEP vertices; interior samples become new welded vertices spliced
into loops with shared segment edges (module docs, `step_read.rs:11-18`).

### B-spline surface import as welded planar facets (`c853abe`)

`B_SPLINE_SURFACE_WITH_KNOTS` (optionally rational, simple or
complex-entity form) likewise has no kernel surface type. A face is imported
only under a **rectangle gate** (module docs, `step_read.rs:18-35`; `docs/C3.md`
blocker 1): a single outer boundary that is a parameter-rectangle — every
boundary vertex inverts onto the rectangle, every boundary edge runs along
one side, and the corners are present. Such a face becomes a structured grid
of planar quad facets (recursive cell subdivision until deviation from the
bilinear corner patch is at most `tol.len / 4`, **capped at 4096 cells per
face**, `MAX_BSPLINE_FACE_CELLS`, `step_read.rs:837-840`). Grid lines include
every boundary-edge endpoint parameter, and each boundary edge is re-chained
into line segments between consecutive grid-line parameters *before* any
face loop is built (`Reader::prepare_bspline_face`), so neighbouring faces
expand the same refined chain and the shell stays watertight. A B-spline face
that is not rectangle-aligned, has holes, or whose boundary edge cannot be
re-chained is `Unsupported` with the surface entity named. The faceted
result is an approximation within the stated deviation bound, not the exact
surface (`c853abe` records: planar patch exact; curved patch within 4e-6 of
a fine-grid reference — commit claim, not re-run for this report).

### String literal decoding (`791888d`)

The tokenizer decodes ISO 10303-21 escapes mirroring the writer's
`fmt_step_string` (`step.rs:360-372`): `''` → `'` and `\\` → `\`. A lone
backslash before any other character is kept literally, so `\X\...` hex
escapes pass through raw and undecoded; unterminated strings remain `Parse`
errors (`step_read.rs:261-297`). The writer escapes both `'` and `\` when
writing (round-trip test `step_string_escapes_apostrophes_and_backslashes`).

### Tolerant weld builder API (`crates/topo/src/brep.rs`)

`BrepBuilder::with_merge_tolerance(merge_tol)` opts `add_vertex` into
welding at add time (module docs, `brep.rs:263-349`): with the default
`0.0` (or any non-positive/non-finite value) every call appends a new vertex
— historical behaviour bit-for-bit. When enabled, a point within
`max(merge_tol, tol)` (inclusive, on squared distance) of an existing kept
vertex welds onto the **nearest** candidate, ties to the lowest `VertexId`;
the kept vertex (point and tolerance) is returned unchanged and the incoming
point discarded. There is no retroactive merge, no transitive chaining
through discarded points, no averaging, and `finish()` never merges. The
scan is linear in kept vertices per call when enabled and skipped entirely
when not. Choosing the radius is the caller's responsibility: the builder
does not widen tolerances or move curves, so `validate` still checks
endpoint gaps against stored tolerances.

**Provenance flag (unverified attribution):** the welding code is present
and tested at this HEAD in `brep.rs`, but its git provenance does not match
its commit subject — the `192bd34` diff touches only `crates/topo/src/mass.rs`
(a tolerance-lint annotation on `SLIT_MIN_SIGNED_AREA`), while the welding
implementation itself landed inside `bc45dba` ("Phase 7: PointOnObject
sketch constraint"). The API behaviour above is verified from the code at
HEAD; which change was *intended* to introduce it is not.

### C3 corpus: final numbers at this HEAD (`docs/C3.md`, `eval/c3/`)

25 single-solid OCCT-written (AP214IS, mm) files + `manifest.jsonl` of OCCT
`BRepGProp` volume/area (manifest line count re-verified for this report:
25). "Mass-correct" = volume and area within 1e-6 relative of the manifest.

| Metric | Result |
|---|---|
| Imported (any outcome) | 25/25 (100%) |
| Imported and validator-valid | 25/25 imported (100%) |
| Imported, valid, **and** mass within 1e-6 of OCCT | **24/25 (96.0%)** |
| Primitives / transformed / fillet / chamfer mass-correct | 11/11 (100%) |
| Boolean-origin files imported | 14/14 (100%) |
| Boolean-origin files mass-correct | 13/14 (92.9%) |

The single failure is `cylinder_minus_sphere.step`: it imports and validates,
total volume matches OCCT at 5.7e-7 (within tolerance), but total **area**
misses by **1.3e-5** — entirely on the spherical face, whose loop has
zero-area pole-slit excursions handled by the pole detour (`docs/C3.md`
blocker 4). The seam-slit split in mass integration (`16fd5cb`: slit loops
split at the repeated vertex into outer/hole arcs integrated in their own
windows; sphere/torus faces excluded there) made the cylindrical lateral
face exact; closing the remaining area gap needs the sphere pole-slit area
path in `mass.rs`, not reader changes. **That work is in flight by a parallel
agent and is not fixed at this HEAD** — the corpus test still assigns this
file the `MassMismatch` outcome (imports-and-validates asserted, never
skipped). This report does not claim it fixed.

This corpus is *not* the protocol's C3-abc (250 curated ABC models). Per
`docs/C3.md`, the Phase 8 thresholds ("C3 import ≥ 95% of the analytic
subset, ≥ 99% of imported valid") apply to the ABC analytic subset, which
this corpus approximates but does not replace; the rates above therefore do
not by themselves pass or fail Phase 8.

### C5 sealed harness (`eval/c5_gate.py`, `docs/C5.md`) — NOT evaluated

**C5 has not been evaluated at this HEAD.** No gate result is claimed or
implied anywhere in this report; the harness and generator exist, sealed,
and that is all.

- Generator (`4e1a090`, generation only): `eval/gen_c5.py` produces the
  400-case synthetic corpus from the committed held-out manifest with hash
  verification per protocol §6; the generated corpus/manifest are local
  artifacts. The full held-out split is 490 cases (400 synthetic + 40
  torture + 50 ABC); the harness scores only the synthetic 400.
- Harness (`01ba945`): `eval/c5_gate.py` **refuses to run** unless
  `PLUMB_C5_GATE_AUTHORIZED=1` is set — before reading any corpus or manifest
  file (exit 2). It then verifies the corpus SHA256 (pinned
  `d1ea7a2c…2736` for the default path) and case count against its manifest
  and the held-out manifest's `synthetic.count` (400), shards through
  `corpus_runner --stride 6`, queries the OCP oracle, scores at relative
  volume tolerance 1e-6, and writes `eval/results/c5-<hash12>.{json,md}` with
  exclusive creation — results are never overwritten, and a second run
  cannot silently replace the first. Non-default corpora are labelled
  `not-a-phase-8-gate-run`.
- Thresholds, encoded verbatim in `PHASE8_THRESHOLDS` (`eval/c5_gate.py:77-83`;
  protocol §3, Phase 8 row): C3 import of analytic subset ≥ 0.95, C3 imported
  valid ≥ 0.99, boolean vs OCC ≥ 0.95, C5 published. The harness measures
  only the boolean-vs-OCC check (and satisfies "published" by writing the
  report, pass or fail); the C3 checks are recorded as unevaluated by this
  harness, not estimated.

## Verification

Not re-run for this report (docs-only; the io test suite is slow). The
following test names exist at this HEAD and are the commands behind the
numbers above (results as recorded in `docs/C3.md` and the commit subjects
cited, not re-measured here):

```console
$ cargo test --release -p plumb-io
$ cargo test --release -p plumb-io occt_c3_corpus_imports_with_occt_mass
```

- `occt_c3_corpus_imports_with_occt_mass` iterates `manifest.jsonl`
  dynamically, asserts manifest/directory agreement and corpus size < 32,
  and assigns each file `Imports` (24) or `MassMismatch` (1,
  `cylinder_minus_sphere`); no file is skipped (`docs/C3.md`).
- Reader/writer round-trips (`docs/STEP.md`): box, cylinder, cone frustums,
  sphere, torus, slanted-cap cylinder and filleted slanted-end prism
  round-trip with volume/area matching analytic values to better than 1e-9
  relative; `3dbca95` records the two-solid named round-trip validating at
  <1e-9.
- Boolean fuzz harness (`04685cc`, `crates/ops/tests/boolean_fuzz.rs`):
  deterministic seeded sweep, 897 ops, zero panics/invalid (commit record).

**Stale-doc flag:** `docs/STEP.md`'s "second slice" limits text (lines
~268-273) still describes B-spline master curves as `Unsupported`. That
predates `917713c`/`c853abe`; at this HEAD the reader module docs
(`step_read.rs:1-44`) and `docs/C3.md` are authoritative for the subdivided /
faceted import paths described above. The discrepancy is in the docs, not
the code.

## Known limits

- **`cylinder_minus_sphere.step` area blocker (open):** imports and
  validates, volume within 1e-6, area off 1.3e-5 on the spherical face's
  pole-slit excursions. Sphere pole-slit area path in `mass.rs` is work in
  flight; not fixed at this HEAD (see above).
- **B-spline surfaces are rectangle-gated and faceted:** only
  single-outer-boundary parameter-rectangle faces import, as planar facet
  grids capped at 4096 cells/face within `tol.len/4` deviation of the
  bilinear corner patch. Non-rectangular, holed, or un-rechainable
  B-spline faces are `Unsupported` naming the surface entity.
- **B-spline/hyperbola curves are subdivided approximations:** line chains
  at `tol.len/4` midpoint deviation, capped at 4096 segments/edge; the
  exact curve type is not preserved in the kernel B-rep.
- **Writer subset:** no pcurves, no colours/presentation, shell orientation
  not encoded (assumed outward); several shells become several
  `MANIFOLD_SOLID_BREP`s (disjoint solids, not solid-with-void).
- **Reader subset:** plane/cylinder/cone/sphere/torus surfaces and
  line/circle/ellipse master curves (bare or behind `SURFACE_CURVE`/
  `SEAM_CURVE` wrappers, pcurves ignored); sole-`VERTEX_LOOP` faces that are
  not whole spheres and open shells are `Unsupported`. Units are assumed
  millimetres (not converted); imported B-reps must pass `validate`.
- **Phase gates not evaluated here:** the protocol C3-abc thresholds
  (≥95% import, ≥99% valid) are not measured by the 25-file analytic corpus,
  and the C5 gate (≥95% boolean vs OCC, publish regardless) has **not been
  run** — the harness is sealed pending explicit authorisation.
