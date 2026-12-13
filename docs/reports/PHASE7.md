# Phase 7 report — sketch solver and sketch-based features

**Date:** 2026-12-13 (retroactive report at HEAD `16fd5cb`) · **Status:** implemented as below; documented limits remain open (touching bores, annular end-face boolean in revolved holes, single-wire `RevolveSketch`). This report was written after the fact from the code and git history at this HEAD; numbers cited are from commit messages, test files, or commands run for this report.

## What shipped

Commit subjects are the evidence trail (in chronological order):

| Commit | Subject |
|---|---|
| `aaed45f` | feat(ops): add wire extrusion feature (Phase 7 first slice) |
| `64ea109` | Phase 7: sketch constraints, LM solver and DOF analysis |
| `64f7c47` | Phase 6/7: convex edge fillet and revolve feature |
| `d938d08` | Phase 7: sketch wire extraction |
| `912248d` | Phase 7: feature tree rebuild with bracket/flange/gear reference models |
| `5d07a84` | Phase 7: multi-loop sketch wires and holed extrusions |
| `60caa9f` | Phase 7: ExtrudeSketchHoles feature variant and gear-with-bore reference model |
| `68616e4` | Phase 7 generalised sweep; Phase 8 C3 corpus expansion to 25 cases |
| `99340bc` | Phase 7: angle constraints and analytic Jacobian for sketch solver |
| `68058ef` | Phase 7: revolve_sketch_holes (torus outers, through/blind hole tools) |
| `36ed37a` | Phase 7: Parallel, Perpendicular and Equal sketch constraints |
| `534c315` | Phase 7: RevolveSketchHoles feature in rebuild tree |

### Entities and constraints (`crates/sketch/src/{lib,constraints}.rs`)

Entities (`Entity`, flat parameter layout in `constraints.rs` module
docs): `Point(p)` (2 params), `Line { start, end }` (4), `Circle {
center, radius }` (3), `Arc { center, radius, start_angle, end_angle }`
(5). `PointRef` selects `Start` / `End` / `Center`; invalid
entity/point-reference combinations are rejected by
`Constraint::validate` with `SolveError::InvalidPointRef`, never
silently coerced.

Constraint variants present at this HEAD (`Constraint` enum,
`crates/sketch/src/constraints.rs`):

| Variant | Residual(s) |
|---|---|
| `Coincident` | `(dx, dy)` between two referenced points |
| `Horizontal(usize)` | `y2 - y1` (line only) |
| `Vertical(usize)` | `x2 - x1` (line only) |
| `Distance { .., value }` | `hypot(dx, dy) - value` |
| `Radius { entity, value }` | `r - value` (circle/arc only) |
| `Fix { entity, point, x, y }` | `(px - x, py - y)` — the absolute anchor (see DOF below) |
| `Angle { entity_a, entity_b, degrees }` | wrapped signed smallest angle A→B minus target, in `(-pi, pi]`; targets must lie in `[-180, 180]`, with `normalize_angle_degrees` / `Constraint::normalized` helpers (`99340bc`) |
| `Parallel { a, b }` | `sin` of angle A→B (normalised cross product; lines only) |
| `Perpendicular { a, b }` | `cos` of angle A→B (normalised dot product; lines only) |
| `Equal { a, b }` | `size(a) - size(b)` — line length, or radius for two circles / two arcs; mixed kinds and `Point`s are rejected |

`Parallel`/`Perpendicular`/`Equal` landed in `36ed37a`. There is **no**
`PointOnObject` constraint at this HEAD (grep over the whole `crates/`
tree finds no such variant) — it is not claimed here.

All variants except `Fix` are invariant under global translation, so a
fully shaped sketch otherwise retains at least the two translation
degrees of freedom (module docs).

### LM solver, analytic Jacobian, DOF (`crates/sketch/src/solver.rs`)

`64ea109` landed the Levenberg–Marquardt solver (initially numeric
Jacobian) plus rank-based DOF; `99340bc` added the `Angle` constraint
and sparse analytic Jacobian rows for every variant, with the central
finite-difference Jacobian kept as fallback behind
`SolverOptions::use_analytic_jacobian = false` (also used if a future
variant lacks an analytic row). `36ed37a` added analytic rows for the
new direction/equality constraints and states finite-difference
agreement was verified. Solver semantics (module docs):

- Minimises the sum of squares of all residuals; normal equations
  `(JᵀJ + λI) δ = −Jᵀr` solved by Gaussian elimination with partial
  pivoting; λ ×10 on a rejected step, ×0.1 (floored) on acceptance.
- Stops at L2 residual norm ≤ `RESIDUAL_TOLERANCE` (1e-10), on stall,
  or after `SolverOptions::max_iterations` accepted steps (default
  100). A stall/exhaustion returns `Err(NotConverged)` — no
  best-effort sketch is returned, so a non-solution cannot be mistaken
  for a solution.
- Dense, small-system oriented: `O(mn²)` normal equations and `O(n³)`
  solves per iteration; known blind spot at non-smooth residuals
  (e.g. `Distance` between already-coincident points, gradient taken
  as ~0), shared by both Jacobians.
- DOF: `degrees_of_freedom` = `total_params − rank(J)` with the
  analytic Jacobian at current parameters and a scale-aware rank
  threshold (largest Jacobian entry × 1e-10); `None` if any constraint
  is invalid (`degrees_of_freedom_result` preserves the error).

### Wire extraction (`crates/sketch/src/wire.rs`)

`d938d08`: `extract_wire` orders line/arc entities of a sketch into a
single closed CCW wire (arcs discretised by sagitta ≤ `tol`; a lone
`Circle` becomes `Wire::Circle`), detecting empty, degenerate, open,
branching, multiple, and self-intersecting cases. It succeeds iff the
sketch contains exactly one wire total. `5d07a84` added
`extract_wires` → `WireSet`, classifying every wire by containment
depth (even = outer, odd = hole; a hole belongs to the tightest
containing outer, so an island inside a hole is its own outer),
ordered deterministically by descending area. `Point` entities
coinciding with an endpoint cluster are ignored; orphan points are
`UnsupportedEntity`.

### Sketch-based solids (`crates/ops/src/{features,revolve,sketch_features}.rs`)

- `extrude_wire` (`aaed45f`): CCW simple polygon profile along +Z,
  exact prism, validated. `sweep_wire` generalises it (`68616e4`): a
  free profile frame and displacement vector, right-handed w.r.t. the
  sweep; `extrude_wire` is the identity-frame special case.
  `revolve_wire` (`64f7c47`): full 360° revolution about the sketch Y
  axis.
- Single-wire entry points (`sketch_features.rs`): `extrude_sketch`
  (polygon via `extrude_wire`, lone circle as an analytic cylinder),
  `extrude_sketch_general` (single wire in an arbitrary sweep frame),
  and `revolve_sketch` (polygon only — a lone circle wire is
  `UnsupportedCircleRevolve`; see limits). A holed sketch passed to
  either single-wire entry fails with `WireError::MultipleWires`.
- Hole variants (`5d07a84`, `68058ef`): `extrude_sketch_holes`
  extrudes each outer, subtracts each hole with a
  through tool overshooting both caps by `max(1% of depth, 10·tol.len)`
  per end, and unions the per-outer solids (per-outer subtraction keeps
  islands intact). `revolve_sketch_holes` is the revolve analogue:
  circle wires become analytic tori (major radius `cx`, centre
  `(0, cy, 0)`, axis +Y; axis-crossing circles are
  `CircleCrossesAxis`), strictly interior polygon holes leave a blind
  toroidal void, and polygon holes touching/crossing the outer's axial
  caps are extended past them to open through. Disjoint outers yield a
  multi-shell solid.

### Feature tree (`crates/ops/src/feature_tree.rs`)

`912248d` (extended by `60caa9f` and `534c315`): `rebuild` applies a
linear feature list to a stored sketch snapshot. `Feature` variants:
`ExtrudeSketch`, `ExtrudeSketchHoles`, `RevolveSketch`,
`RevolveSketchHoles` (solid-producing; only valid first), then
`Fillet` / `Chamfer` refinements by `EdgeId`. A second solid-producing
feature is `UnexpectedSolidFeature`, not a silent replace — there is
no boolean/union feature. Edge ids are arena indices into the solid as
rebuilt immediately before that feature runs: reproducible across
rebuilds of the same prefix and tolerance, but not persistent names;
editing an earlier feature requires re-capturing ids geometrically
(the documented workflow, exercised by the bracket test). `rebuild`
does not solve constraints — callers store a solved snapshot.

Determinism is asserted in tests, not just closeness: same feature
list and `Tol` in, bit-identical output volume bits out (module docs).
Reference models at this HEAD: bracket plate with two long-edge
fillets, flange from an extruded circle sketch, gear blank (8 trapezoid
teeth) by shoelace volume, gear-with-bore via `ExtrudeSketchHoles`,
and a rim-fillet feature on an extruded circle sketch. The
gear-with-bore commit (`60caa9f`) records the analytic volume "to
6e-9" and a perturb–solve–extrude pipeline residual "<1e-9 with
bit-identical rebuilds".

## Verification

Run for this report in the isolated HEAD worktree:

```console
$ cargo test --release -p plumb-sketch
test result: ok. 39 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out
```

That suite includes the solver/wire tests named below (all 39 pass).
Relevant test names at this HEAD (verified by grep):

- `solver::tests::analytic_jacobian_matches_numeric_on_fixed_sketch` —
  analytic sparse rows vs the central finite-difference Jacobian
  (the FD verification for `99340bc`/`36ed37a`).
- `solver::tests::rectangle_converges_from_perturbed_start`,
  `angle_constraint_solves_two_lines_to_45_degrees`,
  `parallel_and_perpendicular_solve_rectangle_to_exact_corners`,
  `equal_length_constraints_solve_square_rectangle` — solver
  convergence per constraint family.
- `solver::tests::dof_unconstrained_horizontal_and_fully_constrained_square`
  (unconstrained line = 4 DOF, fully fixed square = 0, unanchored
  square = 2 translation DOF), `dof_drops_by_one_with_angle_constraint`,
  `dof_drops_by_one_with_parallel_perpendicular_and_equal`.
- `wire::tests::*` — single/multi wires, nested island, plate with
  circle and rectangular holes, open/branching/self-intersecting
  rejection.
- Feature-tree tests in `crates/ops/src/feature_tree.rs`:
  `bracket_plate_with_two_long_edge_fillets_rebuilds_deterministically`,
  `flange_circle_extrude_has_exact_volume_and_deterministic_rebuild`,
  `rim_fillet_feature_on_extruded_circle_sketch_removes_material`,
  `gear_blank_from_trapezoid_teeth_matches_shoelace_volume`,
  `gear_with_bore_extrude_sketch_holes_matches_analytic_volume`,
  `gear_with_bore_resolved_from_perturbed_entities_matches_analytic_volume`.

Ops-side canonical commands (test names verified to exist; not re-run
for this report — the ops library is slow):

```console
$ cargo test --release -p plumb-ops feature_tree
$ cargo test --release -p plumb-ops sketch_features
```

## Known limits

From `crates/ops/src/sketch_features.rs` (`revolve_sketch_holes` docs)
and the module docs cited above:

- **Touching bores**: a hole profile that touches or crosses its outer
  (e.g. a tube profile sharing an edge, the usual pipe section) has no
  well-defined containment depth in `extract_wires` and may not arrive
  as a hole at all. Model such tubes as a single simple (C-shaped)
  polygon profile instead.
- **Annular end-face boolean**: an extended revolved hole tool whose
  intersection circles land on an *annular* end face (pipe profile
  `x = r_in..r_out`) is currently `BooleanError::UnsupportedArrangement`;
  the same tool through a disk cap (profile reaching the axis) works.
- **`RevolveSketch` is single-wire and polygon-only**: a lone circle
  wire is `UnsupportedCircleRevolve` there (circle wires revolve only
  via `revolve_sketch_holes`, as tori), and a holed sketch fails
  `MultipleWires` in both single-wire entries.
- Circle-hole extension is asymmetric by design: circle holes are
  subtracted as-is, so a circle hole tangent to an outer cap stays
  tangent in the tool and the boolean may fail on the tangency;
  polygon-hole axial extension moves only extreme vertices and can
  self-intersect non-convex holes (`Revolve` error, not repaired).
- Wire extraction clips features smaller than `tol` (endpoint
  clustering and arc sagitta both use it), crossing wires have
  unspecified classification, and self-intersection detection is a
  proper-crossing test only (collinear overlaps and vertices exactly
  on non-adjacent edges are not flagged).
- The solver is dense and small-system oriented (no sparse normal
  equations yet), and feature-tree `EdgeId`s must be re-captured after
  any earlier feature or tolerance change.
