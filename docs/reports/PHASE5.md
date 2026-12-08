# Phase 5 report (in progress) — booleans

**Date:** 2026-12-08 · **Status:** intersection of convex planar solids done;
union, difference and general B-rep booleans pending.

## What is implemented

`plumb_ops::intersect_solids(a, b, tol)` builds `A ∩ B` for two convex,
planar-faced B-reps:

1. Every face polygon of `A` is clipped against every face plane of `B`, and
   vice versa (Sutherland–Hodgman, with exact `orient3d` side tests).
2. Surviving boundary pieces are grouped by geometric plane. Because
   `A ∩ B` is convex, the boundary on each plane is one convex polygon: the
   convex hull of the group, computed with the exact `orient2d` predicate.
3. Vertices are welded within `Tol::len`, edges are shared between faces,
   coedges are paired, and the result is run through the Phase 3 validator.
   Anything invalid is returned as an error, never merged (ADR-0007).

## Verification

`plumb-ops` unit tests, all with the validator and the analytic mass properties
as the check:

| Case | Expected volume | Result |
|---|---|---|
| two 2×2×2 boxes offset by 1 in x | 4 | exact to 1e-12, watertight mesh |
| 4×4×4 box containing a 1×1×1 box | 1 | exact to 1e-12 |
| identical 2×3×4 boxes | 24 | exact to 1e-12 |
| disjoint boxes | empty | `BooleanError::Empty` |
| 2×2×2 boxes offset by (1, 1, 1) | 1 | exact to 1e-12 |

## Not done yet

- **Union and difference.** Intersection is the convex-friendly case; union
  and difference need the non-convex arrangement, face splitting by the
  intersection curves and inside/outside classification of every cell.
- **General solids.** The current path assumes convex, planar-faced inputs.
  Curved faces, non-convex solids, and multiple-shell results come with the
  full arrangement pipeline.
- **The pre-registered gate** (C1 ≥ 99%, C2 100%, OCC volume agreement) needs
  those and will be run when they exist; it is not claimed here.

This is an honest milestone, not the phase gate: the boolean engine is the
largest single piece of the kernel and it is being built incrementally on top
of the validated B-rep.
