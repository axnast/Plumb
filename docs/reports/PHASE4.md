# Phase 4 report — viewer and I/O

**Tag:** `v0.4.0` · **Date:** 2026-12-08

## Scope

Phase 4 connects the kernel to the outside world:

| Area | Change |
|---|---|
| `plumb-io` | Wavefront OBJ export (`write_obj`) alongside binary STL |
| `plumb-wasm` | the box mesh, STL and new OBJ exports now run through the validated B-rep pipeline: `box_brep → validate → tessellate` |
| `/web` | rebuilt against the new WASM bundle; the phase label reads `phase 4` |

The viewer itself is unchanged: it still renders the box, exposes the
dimension sliders, wireframe toggle, STL download and the status panel, and
still falls back to the TypeScript box when the WASM bundle is absent.

## Verification

- `plumb-io` unit tests: OBJ positions and faces are written one-based, and
  normals are referenced only when present.
- `plumb-wasm` builds for `wasm32-unknown-unknown`; the generated bindings
  expose `box_obj` in addition to `box_mesh` and `box_stl`.
- The viewer type-checks and builds (`npm run build`).
- The deployed site loads the WASM kernel and renders the box: the browser
  check reports no console errors and the expected triangle count and volume.

## Limits

- STEP export of the analytic subset is not implemented yet; it needs the
  B-rep serialisation of curves and surfaces and a schema (AP214 subset). It is
  deferred rather than faked, and OBJ/STL cover the viewer and mesh exchange
  today.
- Import remains Phase 8.
