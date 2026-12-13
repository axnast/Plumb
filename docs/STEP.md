# STEP AP214 export — first slice

`plumb_io::write_step` writes a STEP Part 21 file declaring the AP214
schema (`AUTOMOTIVE_DESIGN`) for the analytic subset of the B-rep. A
matching STEP *reader* for the same subset is documented at the end.

## Scope

Supported input:

- closed manifold solids: one or more shells reachable from
  `Brep.shells`, each shell's faces forming its boundary;
- faces whose surface is `SurfaceGeom::Plane`, `SurfaceGeom::Cylinder`,
  `SurfaceGeom::Cone`, `SurfaceGeom::Sphere` or `SurfaceGeom::Torus`;
- edges whose curve is `CurveGeom::Line`, `CurveGeom::Circle` or
  `CurveGeom::Ellipse` (including closed circle/ellipse edges whose
  start and end vertex coincide).

Anything else reachable from a shell is rejected
before anything is written with
`StepError::Unsupported { entity }` (no such geometry exists in the
current `CurveGeom`/`SurfaceGeom` enums, so this is not reachable from
well-formed B-reps today), where `entity` names the arena entity
and its kind, e.g. `surface 0 (Sphere)`. Degenerate
geometry (non-positive radius, zero direction, a cone half-angle
outside `(0, π/2)`, `t0 == t1`, non-finite coordinates), dangling
indices, empty shells/faces/loops and a
non-positive/non-finite tolerance are likewise rejected
(`StepError::Degenerate` (a non-positive ellipse semi-axis included),
`StepError::Invalid`, `StepError::Empty`,
`StepError::InvalidTolerance`). The file is assembled fully in memory
first, so a rejected B-rep writes nothing.

API:

```rust
use std::io::Write;
use plumb_io::write_step;
use plumb_math::Tol;
use plumb_topo::box_brep;

let brep = box_brep(plumb_math::Vec3::new(20.0, 20.0, 20.0))?;
let mut out: Vec<u8> = Vec::new();
write_step(&brep, Tol::STANDARD, &mut out)?;
```

Only entities reachable from a shell are emitted (unreferenced arena
entries are dropped), in arena scan order, with deterministic entity
numbers assigned sequentially as entities are allocated:
vertices → curves → surfaces → pcurves → edges → coedges (oriented
edges) → loops → face bounds → faces → shells → solids → global
placement, units, uncertainty, representation context → representation
→ the product linkage that ties the representation to a `PRODUCT`.
With colours or explicit names (below) each shell instead gets its own
`PRODUCT` chain and its own `ADVANCED_BREP_SHAPE_REPRESENTATION`.

The B-rep stores no file-level tolerance, so `tol.len` is written as the
file uncertainty (`UNCERTAINTY_MEASURE_WITH_UNIT` with
`DISTANCE_ACCURACY_VALUE` / `Maximum Tolerance`); `Tol::STANDARD` gives
1e-6 mm. Units are millimetres (`SI_UNIT(.MILLI., .METRE.)`), with radian
and steradian angle units. Numbers are written as shortest round-trip
decimals with a decimal point guaranteed, as Part 21 requires for reals.
The `FILE_NAME` timestamp is a fixed placeholder (`1970-01-01T00:00:00`),
keeping output byte-for-byte deterministic for a given B-rep.

## Entity mapping

| B-rep concept | STEP AP214 entity |
| --- | --- |
| `Vertex.point` | `CARTESIAN_POINT` + `VERTEX_POINT` |
| `CurveGeom::Line { origin, direction }` | `LINE` over a `CARTESIAN_POINT` and a unit `VECTOR` (`DIRECTION` × 1.0), so the STEP parameter equals Plumb's arc-length parameter |
| `CurveGeom::Circle { center, u_axis, v_axis, radius }` | `CIRCLE` over an `AXIS2_PLACEMENT_3D` (location = centre, axis = `u×v`, ref_direction = `u_axis`) and the radius |
| `CurveGeom::Ellipse { center, u_axis, v_axis, a, b }` | `ELLIPSE` over an `AXIS2_PLACEMENT_3D` (location = centre, axis = `u×v`, ref_direction = `u_axis`) and the semi-axes `a` (along ref_direction) then `b` (along the derived placement y-axis, `v_axis`) — Plumb's parameter is the same eccentric angle as STEP's, `centre + u·a·cos t + v·b·sin t` |
| `SurfaceGeom::Plane { origin, u_axis, v_axis }` | `PLANE` over an `AXIS2_PLACEMENT_3D` (axis = `u×v`, ref_direction = `u_axis`) |
| `SurfaceGeom::Cylinder { origin, axis, e1, radius }` | `CYLINDRICAL_SURFACE` over an `AXIS2_PLACEMENT_3D` (axis = cylinder axis, ref_direction = `e1`) and the radius |
| `SurfaceGeom::Cone { apex, axis, half_angle, e1 }` | `CONICAL_SURFACE` over an `AXIS2_PLACEMENT_3D` whose location lies on the cone axis at slant distance 1 from the apex (axis = cone axis, ref_direction = `e1`), radius `cos(half_angle)` and semi-angle `π/2 − half_angle` (see below) |
| `SurfaceGeom::Sphere { center, radius, e1, axis }` | `SPHERICAL_SURFACE` over an `AXIS2_PLACEMENT_3D` (location = centre, axis = sphere axis, ref_direction = `e1`) and the radius |
| `SurfaceGeom::Torus { center, axis, major, minor, e1 }` | `TOROIDAL_SURFACE` over an `AXIS2_PLACEMENT_3D` (location = centre, axis = torus axis, ref_direction = `e1`), the major radius and the minor radius |
| `Edge { curve, v0, v1, t0, t1 }` | `EDGE_CURVE(edge_start = v0, edge_end = v1, curve, same_sense = t1 > t0)` — the edge direction agrees with the curve's parameter direction exactly when the parameter increases from `v0` to `v1` |
| `Coedge { edge, sense }` | `ORIENTED_EDGE('', *, *, edge, sense)` — `sense` says the loop traverses the edge `v0 → v1`, which is the `EDGE_CURVE` direction |
| `Loop` | `EDGE_LOOP` over its oriented edges, in loop order |
| first loop of a `Face` | `FACE_OUTER_BOUND`; further loops `FACE_BOUND`; the bound's orientation is the face's `same_sense` (loop agreement with the *surface* normal) |
| `Face { surface, same_sense }` | `ADVANCED_FACE(bounds, surface, same_sense)` |
| `Shell` | `CLOSED_SHELL(faces)` |
| shell as a solid | one `MANIFOLD_SOLID_BREP` per shell, in shell order |
| whole B-rep | `ADVANCED_BREP_SHAPE_REPRESENTATION` (a `SHAPE_REPRESENTATION` subtype) holding every solid plus a global `AXIS2_PLACEMENT_3D`, under a complex `GEOMETRIC_REPRESENTATION_CONTEXT` carrying `GLOBAL_UNIT_ASSIGNED_MEASUREMENT` and `GLOBAL_UNCERTAINTY_ASSIGNED_MEASUREMENT` |
| product root | `PRODUCT` / `PRODUCT_DEFINITION_FORMATION` / `PRODUCT_DEFINITION` / `PRODUCT_DEFINITION_SHAPE` / `SHAPE_DEFINITION_REPRESENTATION`, plus `APPLICATION_CONTEXT` and `APPLICATION_PROTOCOL_DEFINITION('international standard', 'automotive_design', 2000, …)` |

Frames are rebuilt as right-handed orthonormal triples: the stored
z-direction (plane/circle/ellipse normal, cylinder axis) is normalised, the
stored x-direction (`u_axis` / `e1`) is orthogonalised against it and
renormalised, and STEP derives `y = z × x`. If the stored x-direction is
parallel to z, an arbitrary basis vector perpendicular to z is used.

Two mapping choices worth knowing:

- The product linkage is not decorative. Without
  `SHAPE_DEFINITION_REPRESENTATION` tying the representation to a
  `PRODUCT`, readers such as OCCT's `STEPControl_Reader` transfer zero
  roots and return no shape (verified during development).
- Bound orientation follows `Face.same_sense`, matching OCCT's own
  writer: a bound is `.T.` exactly when the face's effective normal
  agrees with its surface normal.
- Cones: STEP's `CONICAL_SURFACE` placement origin lies *on the axis*,
  `radius` is the cone radius in the placement plane, and `semi_angle`
  is the generatrix angle from the axis, the axis pointing away from
  the apex (direction of increasing radius) — the same sense as
  Plumb's cone axis. Plumb's `half_angle` is measured from the radial
  plane, so `semi_angle = π/2 − half_angle`, the radius at axial
  distance `s` from the apex is `s·tan(semi_angle) = s·cot(half_angle)`
  in both conventions, and the reader recovers
  `apex = origin − axis·(radius / tan(semi_angle))`. The writer uses
  the reference circle at slant distance 1 from the apex (placement
  origin offset `sin(half_angle)` along the axis, `radius =
  cos(half_angle)`); any reference circle defines the same infinite
  cone. Sphere and torus placements map directly (centre, axis,
  `e1` as ref_direction, radii in STEP order), with the stored
  `e2 = axis × e1` rebuilt by STEP and by the reader.

## Known limits

- Pcurves are written per (edge, face) use: one shared `EDGE_CURVE`
  per edge whose geometry is a `SURFACE_CURVE` (or `SEAM_CURVE` for
  seam edges, with a period-shifted second pcurve) carrying a
  degree-1 `B_SPLINE_CURVE_WITH_KNOTS` pcurve per use, sampled at
  `tol/4` sagitta. Uses that cannot be inverted onto the surface fall
  back to the bare master curve, as do non-analytic curves.
- The B-rep has no B-spline geometry, so the writer never emits any;
  ellipse curves are supported (they arise e.g. where a slanted plane
  cuts a fillet cylinder). The reader imports B-spline master curves
  and hyperbola branches by subdivision into line chains, and
  B-spline surfaces as welded planar facets (parameter-rectangle and
  convex trimmed boundaries; holes and non-convex boundaries remain
  `Unsupported`).
- Colours and names (optional, writer only): `write_step_with_colours(
  brep, tol, colours, out)` takes one `Option<(r, g, b)>` per shell in
  shell order (linear RGB; `None` = unstyled; components must be
  finite and in `0..=1`) and emits OCCT's own styling chain
  (`SURFACE_STYLE_USAGE` → `FILL_AREA_STYLE_COLOUR` with a named
  `DRAUGHTING_PRE_DEFINED_COLOUR` for the eight RGB corners or an
  sRGB-encoded `COLOUR_RGB`, plus a `CURVE_STYLE`), per-styled-item
  `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`. Coloured
  output switches to one `PRODUCT` per shell (what OCCT's XCAF reader
  recovers colours from); `write_step_multi_product(brep, tol, names,
  out)` does the same with caller-supplied product names (empty
  entries or an empty slice default to `PlumbSolid<N>`). `write_step`
  is unchanged (one shared product, no styling). Errors:
  `StepError::ColourCountMismatch`, `StepError::InvalidColour`,
  `StepError::NameCountMismatch` (nothing written). The reader ignores
  styling. There is no `NEXT_ASSEMBLY_USAGE_OCCURRENCE` assembly
  linkage — per-shell products mirror OCCT's multi-label export.
- Shell orientation (`Shell.orientation`) is not encoded separately;
  the solid's orientation comes entirely from the faces. Shells are
  assumed outward-oriented, as produced by the primitives. A B-rep with
  several shells becomes several `MANIFOLD_SOLID_BREP`s in one
  representation — disjoint solids, not a solid-with-void encoding.
- Export round-tripping with OCCT is verified manually (below); the
  in-crate reader (`read_step`, see the final section) round-trips
  Plumb's own writer output in `cargo test`.

## Verifying with OCCT by hand

Cargo tests intentionally do not depend on OCCT. To check a file
manually, generate one (e.g. with the snippet above, writing `out` to
`box.step`) and read it back with OCP (build123d's OCCT bindings) if
available:

```python
from OCP.STEPControl import STEPControl_Reader
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone

reader = STEPControl_Reader()
assert reader.ReadFile("box.step") == IFSelect_RetDone
reader.TransferRoots()
shape = reader.OneShape()
props = GProp_GProps()
BRepGProp.VolumeProperties_s(shape, props)
print(shape.ShapeType(), props.Mass())  # TopAbs_SOLID, volume in mm^3
```

Verified during development (OCP, OCCT 8.0):

- `box_brep(20×20×20)` reads back as one solid with 6 faces and volume
  8000.0 (relative error ≈ 2e-16), centroid at the origin.
- `cylinder_brep(2, 5)` reads back as one solid with 3 faces and volume
  π·2²·5 ≈ 62.83185307179586 (relative error ≈ 2e-16), centroid z = 2.5.
- `cone_brep(1, 2, 3)` and the narrowing `cone_brep(2.5, 0.7, 4)`,
  `sphere_brep(2)` (8 faces) and `torus_brep(3, 1)` (1 face) read back
  as one solid each, volumes matching the analytic values to relative
  error ≤ 3e-15.

## STEP import — first slice (Phase 8)

`plumb_io::read_step(input: &str, tol: Tol) -> Result<Brep, StepReadError>`
reads the analytic subset above back in. It tokenises the ISO-10303-21
`DATA` section (nested lists, `.T.`/`.F.` and other enumerations,
strings with `''` escapes, integer/real/exponent numbers, `*`/`$`
omitted arguments, complex `( A() B() )` instances, `/* */` comments)
into an id → entity map, then interprets only what is reachable from a
`MANIFOLD_SOLID_BREP` (falling back to bare `CLOSED_SHELL`s):

`CARTESIAN_POINT`, `DIRECTION`, `VECTOR`, `AXIS2_PLACEMENT_3D`,
`VERTEX_POINT`, `LINE`, `CIRCLE`, `ELLIPSE`, `PLANE`, `CYLINDRICAL_SURFACE`,
`CONICAL_SURFACE`, `SPHERICAL_SURFACE`, `TOROIDAL_SURFACE`,
`EDGE_CURVE`, `ORIENTED_EDGE`, `EDGE_LOOP`, `FACE_BOUND` /
`FACE_OUTER_BOUND`, `ADVANCED_FACE`, `CLOSED_SHELL`,
`MANIFOLD_SOLID_BREP`, plus the curve wrappers `SURFACE_CURVE` /
`SEAM_CURVE` and `VERTEX_LOOP` bounds described below — the shapes
OCCT's writer emits for almost every edge, seam and untrimmed sphere.
Product/representation/unit scaffolding is ignored. Several
`MANIFOLD_SOLID_BREP`s become several shells of one `Brep`, mirroring
the writer.

Mapping notes, inverse to the writer:

- Vertices are welded by coordinate proximity within `tol.len` (the
  builder itself does not weld).
- Placements rebuild right-handed frames (`y = axis × ref_direction`);
  plane/cylinder/circle geometry preserves those frames.
- Conical surfaces invert the writer mapping above: `half_angle =
  π/2 − semi_angle` and `apex = origin − axis·(radius / tan(semi_angle))`
  (semi-angle outside `(0, π/2)` or a non-finite apex is `Invalid`).
  Spherical/toroidal surfaces take centre, axis-as-pole, `e1`/`e2` and
  the radius/radii directly from the placement and arguments.
- `EDGE_CURVE` parameters: line edges project their endpoints onto the
  line direction; circle and ellipse edges take eccentric `atan2`
  angles in the curve frame (for an ellipse the scaled form
  `atan2((rel·v)/b, (rel·u)/a)`, since Plumb's parameter in
  `centre + u·a·cos t + v·b·sin t` is the eccentric angle) and unwrap
  by `+2π`/`−2π` according to `same_sense` (a full-circle/ellipse edge
  whose vertices coincide sweeps a whole signed turn).
  `t0`/`t1` are the parameters of `v0`/`v1`.
- `ELLIPSE('', placement, semi_axis_a, semi_axis_b)` maps directly:
  centre = placement location, `u_axis` = placement ref_direction,
  `v_axis` = placement `axis × ref_direction`, `a`/`b` are the two
  semi-axis arguments (non-positive/non-finite is `Invalid`) — the
  placement directions are unit in STEP, the radii separate.
- Coedge sense is the `ORIENTED_EDGE` orientation taken directly: both
  relate traversal to the *edge* direction (`edge_start → edge_end` =
  `v0 → v1`). The `EDGE_CURVE` `same_sense` relates the edge to the
  *curve* parameter and is already encoded in `(t0, t1)`, so it must
  not be XORed in again (doing so reverses every loop and the volume
  sign). This is verified by the round-trip tests.
- Face loops are reordered outer-first (the single `FACE_OUTER_BOUND`
  if present, else the largest-area loop); `ADVANCED_FACE` `same_sense`
  passes through unchanged.
- `SURFACE_CURVE`/`SEAM_CURVE` wrappers (`('', master, (pcurves),
  equality)`): the master (3D) curve is used as if the edge referenced
  it directly (wrappers may nest); the pcurve list and the equality
  enumeration (`.PCURVE_S1.` etc.) are ignored, and ranges come from the
  3D curve and edge vertices. This is what makes OCCT-written box,
  cylinder, cone, torus and boolean files importable: OCCT wraps
  nearly every edge, and every seam on a surface of revolution.
- `FACE_BOUND` orientation: `.F.` means the listed `EDGE_LOOP`
  traversal runs opposite to Plumb's convention (outer loop
  counter-clockwise, hole loop clockwise, about the effective face
  normal), so the loop is reversed (order and senses flipped); `.T.`
  keeps it as listed, for outer and hole bounds alike. Verified
  against OCCT output: its box faces with `same_sense` `.F.` list
  traversals counter-clockwise about the *surface* normal (clockwise
  about the outward normal) with bound orientation `.F.`, while
  full-circle caps with `same_sense` `.F.` list theirs clockwise about
  the surface normal with bound orientation `.T.` — both need the
  reversal rule, neither needs `same_sense`. (Consequently a
  Plumb-written face with `same_sense` `.F.` — whose bound orientation
  the writer sets to `same_sense` — does not round-trip through this
  rule; all primitive faces have `same_sense` `.T.`. The writer's
  bound-orientation convention is the inconsistent one.)
- `VERTEX_LOOP` bounds, as inspected in real OCCT output:
  - beside an `EDGE_LOOP` bound: dropped (a single-vertex loop bounds
    no area, e.g. a pole a trimmed spherical face touches);
  - as the *sole* bound of a face: only supported for a whole sphere.
    OCCT writes an untrimmed sphere as one `SPHERICAL_SURFACE` face
    whose only bound is a `VERTEX_LOOP` at a pole, with no edges at
    all. The reader expands it to the eight octant faces of the same
    sphere in the sphere's own frame (as `sphere_brep` builds them),
    provided the vertex lies on the sphere within tolerance. A sole
    `VERTEX_LOOP` on any other surface is `Unsupported`.
- The imported B-rep must pass `plumb_topo::validate` or the read
  fails; nothing invalid is returned silently.

`StepReadError` variants: `Parse { line, message }` (malformed or
truncated input), `Unsupported { entity }` (a reachable entity outside
the subset), `DanglingReference { id }`, and `Invalid { message }`
(inconsistent arguments, sense disagreements, failed validation).

Known import limits: plane/cylinder/cone/sphere/torus surfaces
analytically; B-spline surfaces (rational included) import as welded
planar facets over parameter-rectangle or convex trimmed boundaries
(holes and non-convex boundaries are `Unsupported`). Curves:
line/circle/ellipse analytically (bare or behind
`SURFACE_CURVE`/`SEAM_CURVE` wrappers, whose pcurves are ignored
rather than interpreted); B-spline master curves and hyperbola
branches are subdivided into line chains at `tol/4` sagitta (4096
segments per edge cap). Sole-`VERTEX_LOOP` faces that are not whole
spheres, and open shells, are `Unsupported`. (OCCT writes B-spline
pcurves for the spherical patch edges of a sphere∩box boolean, but
only inside `PCURVE`/`DEFINITIONAL_REPRESENTATION` (payload the
reader never follows); the 3D master curves there are circles, so
the file imports.) Units in the file are not converted
(millimetres are assumed, matching the writer), named entities carry
no meaning, and shell orientation is taken as outward, as in the
writer.

Verified by `cargo test --release -p plumb-io` round-trips: a
20×30×40 box (volume 24000), an r=2, h=5 cylinder (volume 20π),
widening and narrowing cone frustums, an r=2 sphere and an
R=3, r=1 torus written by `write_step` validate after import with
volume and area matching the analytic values to better than 1e-9
relative and with the original face/shell/vertex counts; a cylinder
capped by a plane slanted at 45° (two bounded elliptical semicircle
edges, semi-axes `2√2` and 2, volume 20π) and a filleted slanted-end
prism likewise round-trip; truncated
input is a `Parse` error, a dangling reference and an unsupported
surface type are reported by variant, and extra `PRODUCT`
scaffolding is ignored.

Also verified against OCCT-written files: `eval/gen_c3.py` (OCP)
writes seven AP214 solids to `eval/c3/` (box, cylinder, cone frustum,
whole sphere, torus, box−cylinder through-hole, sphere∩box) with a
`manifest.jsonl` of OCCT `BRepGProp` volume/area. The
`occt_c3_corpus_imports_with_occt_mass` test imports each file and
checks volume and area against the manifest to 1e-6 relative; all
seven import (relative errors ≤ 1.6e-11), the whole sphere becoming
eight octant faces. A corpus file that cannot import must instead
assert its specific `Unsupported` entity in that test's outcome
table — never a silent skip.
