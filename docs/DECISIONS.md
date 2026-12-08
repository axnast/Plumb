# Decisions log

Architecture decision records. Newest decisions are appended; superseded ones
are marked, not deleted.

---

## ADR-0001 — Rust workspace, edition 2024

**Status:** accepted (2026-12-08)

**Context.** A CAD kernel needs memory safety, strong numeric control, a stable
WASM target and a fast test loop.

**Decision.** Cargo workspace, Rust edition 2024, MSRV 1.85, `unsafe` forbidden.
Crates separated by responsibility: `math`, `geom`, `topo`, `ops`, `sketch`,
`io`, `wasm`, plus `test-support` and `xtask`.

**Consequences.** Clear dependency direction, slow rebuilds if crates grow too
large, no `unsafe` escape hatch in hot paths (acceptable: the kernel is
allocation- and algorithm-bound, not pointer-trick-bound).

---

## ADR-0002 — License: Apache-2.0

**Status:** accepted (2026-12-08). **Supersedes** the initial PolyForm
Noncommercial 1.0.0 choice.

**Context.** The project was initially planned as source-available,
noncommercial-only. That blocks reuse, conflicts with the permissive Rust
ecosystem, and makes contribution/relicensing ambiguous.

**Decision.** Apache-2.0. Include the canonical `LICENSE`, a `NOTICE` with the
copyright holder and the OCCT test-oracle disclaimer. Contributions under DCO
(ADR-0017).

**Consequences.** OSI-approved, commercial reuse allowed, express patent grant.
The patent-termination clause is the trade-off. `cargo-deny` rejects GPL-2.0-only
dependencies, which are incompatible with Apache-2.0. OCCT remains an external,
test-only process and is never linked or distributed.

---

## ADR-0003 — Units and scalar type

**Status:** accepted (2026-12-08)

**Context.** CAD needs an unambiguous unit and enough precision for 1e-6 mm.

**Decision.** Millimetres everywhere; `f64` for all geometry. STEP import/export
converts to/from millimetres at the boundary. STL carries no units, so the
convention is documented.

**Consequences.** No unit types in the API (kept simple); callers must not mix
units. `f32` is used only in GPU buffers.

---

## ADR-0004 — Two absolute tolerances, no relative scaling

**Status:** accepted (2026-12-08)

**Context.** Relative tolerances make the same geometry behave differently at
different scales and undermine reproducible tests.

**Decision.** `TOL_LEN = 1e-6` mm and `TOL_ANG = 1e-9` rad, both absolute, with
a supported coordinate range of `1e-3 … 1e7` mm. `TOL_LEN_MAX = 1e-5` mm caps
post-merge tolerance. See `docs/TOLERANCE.md`.

**Consequences.** Simple, testable, deterministic. Very large models outside the
range are rejected instead of degrading silently.

---

## ADR-0005 — Exact predicates decide topology; tolerance never does

**Status:** accepted (2026-12-08)

**Context.** Epsilon-based orientation tests are the root cause of most
topology bugs.

**Decision.** Adaptive-precision `orient2d`, `orient3d`, `incircle`, `insphere`
return exact signs and take no tolerance. Filtered wrappers fall back to exact
arithmetic only when the floating-point error bound is uncertain.

**Consequences.** Slower on near-degenerate input, correct on all input. All
arrangement and sidedness decisions route through these predicates.

---

## ADR-0006 — Arena B-rep, append-only, immutable operations

**Status:** accepted (2026-12-08)

**Context.** Booleans and fillets rewrite large parts of the topology; in-place
mutation invites dangling references.

**Decision.** Typed IDs over append-only arenas; every operation builds a new
`Solid` through `BrepBuilder`. No deletion inside a solid. `Provenance` links
output entities to their inputs.

**Consequences.** No generational-key overhead, easy serialisation and
debugging, more allocation per operation (acceptable at current budgets).

---

## ADR-0007 — Validator-first, never merge an invalid solid

**Status:** accepted (2026-12-08)

**Context.** A kernel that can emit invalid solids cannot be trusted or tested.

**Decision.** The Phase 3 validator checks structure, Euler–Poincaré, edge
incidence and orientation, geometric incidence, loop closure, positive volume
and tolerance caps. Every constructor and operation runs it at the end.

**Consequences.** Slower operations; failures become explicit, replayable
errors. CI validates the entire corpus.

---

## ADR-0008 — OpenCascade as an external test oracle only

**Status:** accepted (2026-12-08)

**Context.** Differential testing against a mature kernel is the fastest way to
find wrong results; linking OCCT would contaminate the product and its license.

**Decision.** Pin `cadquery-ocp` in `oracle/`, drive it as a separate Python
process over a JSON-lines protocol, cache results in `eval/oracle_cache/`. Never
link, bundle or ship OCCT (including in WASM).

**Consequences.** Reproducible reference results without licensing risk. Oracle
availability is optional for contributors because results are cached.

---

## ADR-0009 — Watertight tessellation via shared edge sampling

**Status:** accepted (2026-12-08)

**Decision.** Tessellate each topological edge once; both adjacent faces reuse
the same sample list. Triangulate face interiors in `uv` with a constrained
Delaunay triangulation, refine with a sagitta bound, and never split boundary
edges during refinement.

**Consequences.** Watertight meshes by construction and fewer T-junction bugs.
Seam edges must be sampled once and reused on both sides.

---

## ADR-0010 — Mass properties are analytic, not mesh-based

**Status:** accepted (2026-12-08)

**Context.** The Phase 3 gate requires ~1e-9 relative volume. A tessellated box
would need an impractical triangle count.

**Decision.** Divergence theorem with per-surface analytic kernels and exact
polygon moments; adaptive quadrature with error estimates for curved trims.

**Consequences.** More implementation work, but the gate is achievable. Mesh
volume is only a debugging aid.

---

## ADR-0011 — The marching intersector is permanent

**Status:** accepted (2026-12-08)

**Decision.** Build one generic residual-controlled marching intersector before
the closed forms, and keep it forever as the fallback for cylinder-cylinder,
torus and any new surface. Closed forms are validated against it.

**Consequences.** No operation is ever blocked on a missing closed form. Marching
needs branch tracking and tolerance-aware seeding to be trustworthy.

---

## ADR-0012 — Deterministic output

**Status:** accepted (2026-12-08)

**Decision.** No `HashMap` iteration in output paths, sorted candidate lists,
fixed ray directions, fixed perturbation sequence, canonical merge IDs, and
`BTreeMap` for ID maps.

**Consequences.** Reproducible tests and diffs; small constant overhead.

---

## ADR-0013 — Transcendentals are not bit-stable across targets

**Status:** accepted (2026-12-08)

**Context.** Native and WASM libm implementations may differ by ulps.

**Decision.** Never assert bitwise equality of non-predicate floats across
native/WASM. Golden comparisons use tolerances. Predicates remain exact and are
unaffected.

---

## ADR-0014 — NURBS deferred to the stretch phase

**Status:** accepted (2026-12-08)

**Decision.** v1.0 covers analytic curves and surfaces only. General fillets use
a procedural swept surface until Phase 9 converts them to NURBS. STEP export of
non-analytic boolean results is explicitly out of scope for v1.0.

**Consequences.** Honest scope; the analytic subset is useful on its own.

---

## ADR-0015 — Every bug becomes a permanent corpus case

**Status:** accepted (2026-12-08)

**Decision.** Before a fix, add a replayable case under `corpus/failures/` with
inputs, expected result, oracle result and the failing stage. CI replays the
whole corpus on every PR.

**Consequences.** The corpus grows monotonically; no regression can silently
return.

---

## ADR-0016 — Seam and pole conventions

**Status:** accepted (2026-12-08)

**Decision.** Periodic surfaces split at `u = 0`; the seam is one edge with two
coedges; poles use one degenerate loop plus an explicitly flagged pole vertex.
Euler is checked as `V − E + F − H = 2(S − G)`.

**Consequences.** Sphere/cylinder/torus topologies satisfy the validator and
survive booleans. The convention is enforced by the primitives and the
validator.

---

## ADR-0017 — DCO instead of a CLA

**Status:** accepted (2026-12-08)

**Context.** Apache-2.0 already grants broad rights; a CLA adds friction.

**Decision.** Require `git commit -s` (Developer Certificate of Origin). No CLA.

**Consequences.** Lower contribution friction; provenance is recorded in commit
trailers.

---

## ADR-0018 — Predicates: floating filter plus error-free expansion fallback

**Status:** accepted (2026-12-08), Phase 1.

**Context.** Adaptive-precision predicates are the foundation of every topology
decision. They must not allocate or use a tolerance on the common path, and the
fallback must be exact for the kernel's supported coordinate range.

**Decision.** Each predicate computes its determinant and a permanent bound in
`f64`. If `|det| > safety · permanent`, the sign is taken directly; otherwise
the same determinant is evaluated exactly with Shewchuk-style error-free
transformations (`two_sum`, `two_diff`, `two_product`, zero-eliminated
expansions). The filter safety factors are deliberately conservative and are not
geometric tolerances. `*_detailed` returns a `PredicateResult` with an `exact`
flag so the evaluation protocol can measure the fallback rate. An independent
BigInt oracle validates every predicate in tests and in the Phase 1 gate.

**Consequences.** Common-path predicates are allocation-free and fast; the exact
path is slower but rare. Exactness relies on the supported range `1e-3 … 1e7 mm`
guaranteeing no intermediate overflow or underflow; inputs outside it are a
caller bug. The oracle is test-only and never shipped.

---

## ADR-0019 — Marching intersection in the first surface's parameter domain

**Status:** accepted (2026-12-08), Phase 2.

**Context.** ADR-0011 requires one generic intersector before the closed forms.
Surface–surface intersection is a 1D curve in the product of two 2D parameter
domains, and naive tracing in four parameters is ill-conditioned.

**Decision.** Reduce it to a scalar field on the first surface's domain: the
signed distance to the second surface (via its closest point and normal). Seed
the zero set from sign changes on a parameter grid, trace each seed along the
tangent of the contour with Newton projection back to the zero set, and stop
when the branch closes or leaves either patch. Seeds are deduplicated against
already-traced points. Branches carry parameters on both surfaces and their
maximum residual; the caller gets a residual-controlled result rather than a
tolerance claim.

**Consequences.** Every new surface pair works with only `closest_point` and
`normal`, and closed forms can be validated against it. Tangential contacts are
invisible to sign-change seeding, and a patch that is not periodic splits loops
at its seams; both are documented, tested and queued. The method's cost is
proportional to the traced arc length divided by the step, plus the seeding
grid.

---

## ADR-0020 — Mass properties by parameter-space quadrature

**Status:** accepted (2026-12-08), Phase 3.

**Context.** ADR-0010 requires analytic mass properties to hit `1e-9` relative
volume, which a triangle mesh cannot guarantee. Each face is trimmed, and the
trim may be curved.

**Decision.** Apply the divergence theorem face by face, then Green's theorem
in each face's parameter space: `∬_D g du dv = ∮_∂D H dv` with
`H(u, v) = ∫ g(s, v) ds`. The boundary is the loop's exact analytic curves
(lines, circles, ellipses), integrated with composite Gauss quadrature, and `H`
is a nested Gauss integral. Nothing is polygonised, so circular trims are
integrated to quadrature precision rather than to chord error. (The first
implementation triangulated the loop polygon and used a Duffy-mapped Gauss
rule; it was replaced because its `chord²` area error could not meet the `1e-9`
gate on curved trims.)

**Consequences.** One code path serves planes and curved surfaces, and the
accuracy no longer depends on the boundary sampling density. It relies on the
loop being continuous in parameter space, which is why seams are unwrapped
(`Surface::periods`). Faces with holes are not integrated yet.

---

## ADR-0021 — Booleans split, classify, stitch and validate; no shortcut merges

**Status:** accepted (2026-12-08), Phase 5.

**Context.** Booleans are where a CAD kernel usually loses robustness: floating
point intersections produce gaps and T-junctions, and naive merging produces
invalid solids.

**Decision.** Every boolean produces candidate boundary pieces, rebuilds
topology through the welded builder, and returns only what the validator
accepts. Side tests use the exact predicates; only intersection points are
computed in floating point, and they are merged within `Tol::len`. The engine
is BSP CSG: union, difference and intersection are combinations of tree
clipping and inversion over oriented polygons, followed by welding,
T-junction resolution and validation. A convex-specific intersection path
(`intersect_solids`) is kept for the simple case, where the boundary on each
plane is exactly the convex hull of the pieces on it.

**Amendment (5.6).** A curved face is not one flat polygon, so for solids with
curved faces the engine switches to a surface arrangement: intersect the face
surfaces, trim and split the intersection curves against both loops, split each
face region in parameter space, classify every region against the other solid,
keep per operation and then stitch and validate exactly as above. The BSP stays
the fast path for all-planar solids. Intersection seams are chord polylines
whose error is set by the marching step; the faces keep their exact surfaces.

**Consequences.** Invalid results become explicit errors instead of bad solids.
The approach handles non-convex planar solids too, but curved faces need curved
mass and tessellation support, and the quadratic welding passes need spatial
indexing for large models. Because split points are rounded, a vertex within
`Tol::len` of a splitting plane is treated as coplanar; the exact predicate
decides every vertex farther away. Slivers below `Tol::len²` are dropped and a
depth guard stops pathological trees - both leave the result to the validator,
never to a silent success.

