# Phase 3 report — topology

**Tag:** `v0.3.0` · **Date:** 2026-12-08

## Scope

Phase 3 adds the B-rep layer in `plumb-topo`:

| Module | Contents |
|---|---|
| `brep` | arena entities with typed indices, `Brep`, `BrepBuilder` |
| `geom` | `SurfaceGeom` (plane, cylinder, cone, sphere, torus), `CurveGeom` (line, circle, ellipse) |
| `validate` | the structural and geometric validator (ADR-0007) |
| `mass` | analytic mass properties |
| `tessellate` | trim-aware tessellation |
| `primitives` | the box as a validated B-rep, alongside the mesh primitive |

## Data model

`Brep` is a set of append-only arenas: vertices, edges, coedges, loops, faces,
shells, surfaces and curves. References are typed newtypes (`FaceId`,
`CoedgeId`, …), so an index can never be used as the wrong kind of entity.
A `Coedge` has `next`/`prev` links inside its loop, a `partner` (the other use of
the same edge) and a `sense` flag. A loop is a closed cycle; a face's first loop
is its outer boundary. `BrepBuilder` links loops and pairs edge partners in
`finish`.

## Validator

`validate` checks, and reports **all** problems before failing:

1. every reference is in range;
2. `next`/`prev` links are mutually consistent;
3. every loop is a closed cycle of exactly its coedges;
4. every edge has exactly two coedges, which are partners with opposite senses;
5. edge endpoints coincide with their vertices within the summed tolerances;
6. tolerances are positive and at most `TOL_LEN_MAX`;
7. each shell satisfies the generalised Euler–Poincaré formula with a
   non-negative integer genus;
8. the solid's volume, computed analytically, is positive.

For the box this gives `V − E + F − H = 8 − 12 + 6 − 0 = 2`, genus 0.

## Mass properties

`mass_properties` uses the divergence theorem over the faces, not a mesh:

```text
V = (1/3) ∮ p · n dA,   A = ∮ dA,   ∫ p dV = (1/2) ∮ p (p · n) dA
```

Each face's trimmed region is the polygon through its loop, sampled from the
edge curves into parameter space, triangulated by ear clipping (with the exact
`orient2d` predicate), and integrated with an 8×8 tensor Gauss rule through a
Duffy map. For planar faces the integrands are polynomial, so the result is
exact to rounding; curved faces converge with the rule order. This is the
analytic path ADR-0010 requires.

## Tessellation

Edge samples are computed once per edge and shared by both adjacent faces, and
faces are triangulated from those shared points, so the mesh is watertight by
construction. Planar faces are supported today (ear clipping in parameter
space, oriented outward). Curved-face refinement is the next increment.

## Gate

Command:

```sh
cargo run -p plumb-topo --release --example solid_gate -- \
  --date 2026-12-08 --git-sha <sha> --json eval/results/<date>-<sha>.json
```

Gate: 100% valid primitives, 100% watertight, volume and area relative error
`≤ 1e-9`, centroid consistent to the same relative precision, over box sizes
spanning `1e-3 … 1e7` mm (including anisotropic extremes).

Result: **PASS**, run on 2026-12-08 (Windows x86_64, release) against commit
`c270d07`. Five boxes spanning `1e-3 … 1e7` mm, including the anisotropic
`1e-3 × 1e7 × 1` case: all valid, all watertight, all 12 triangles.

| Size (mm) | Valid | Watertight | Volume rel. | Area rel. | Centroid rel. |
|---|---|---|---|---|---|
| 1e-3³ | yes | yes | 8.3e-16 | 3.8e-15 | 4.5e-17 |
| 1³ | yes | yes | 4.4e-16 | 1.3e-15 | 3.7e-17 |
| 10×20×30 | yes | yes | 2.7e-15 | 5.0e-15 | 6.1e-17 |
| 1e-3×1e7×1 | yes | yes | 2.0e-15 | 1.7e-15 | 3.9e-17 |
| 1e7³ | yes | yes | 2.1e-15 | 1.9e-15 | 1.3e-17 |

Every metric is at machine precision, far below the `1e-9` gate. The
machine-readable report is `eval/results/2026-12-08-c270d07….json`.

## Limits and next steps

- Only the box primitive exists as a B-rep so far; cylinder, cone, sphere and
  torus B-reps follow with the curved-face tessellator.
- Faces with holes (multiple loops) are not integrated or tessellated yet.
- Open shells are not supported by the validator (every edge must have two
  uses).
- The corpus-based C1/C2 evaluation still needs the operations of Phase 5.
