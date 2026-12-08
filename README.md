# Plumb

A robust B-rep CAD kernel written in Rust, with a TypeScript/Three.js debugger.

**Status: `v0.4.0` — Phase 4 (viewer and I/O).**
Still not a usable CAD kernel: Phase 1 added the exact predicates every
topology decision depends on, Phase 2 the curve and surface primitives plus the
generic marching intersector, Phase 3 the arena B-rep, validator, trim-aware
tessellation and analytic mass properties, and Phase 4 wires the viewer and
exporters to the B-rep pipeline. The walking skeleton
(Rust → WASM → Three.js → GitHub Pages), tolerance policy, evaluation protocol
and OpenCascade oracle are unchanged.

## What works today

- `plumb-math`: `Vec2/3/4`, `Mat3/4`, `Quat`, `Transform`, `Aabb`, the frozen
  tolerance policy (`plumb_math::tol`), and filtered exact predicates
  (`orient2d`, `orient3d`, `incircle`, `insphere`) with an error-free expansion
  fallback. They take no tolerance and return an exact `Sign`.
- `plumb-geom`: `Curve`/`Surface` traits, `Line`, `Circle`, `Ellipse`, `Plane`,
  `Cylinder`, `Cone`, `Sphere`, `Torus`, the residual-controlled marching
  intersector (`intersect_surfaces`), closed-form line/plane intersections
  against every analytic surface, adaptive curve sampling, and the `Mesh`
  exchange format with watertightness validation.
- `plumb-topo`: the arena B-rep with typed indices, the validator, a box B-rep
  primitive, trim-aware tessellation (watertight by construction) and analytic
  mass properties by parameter-space quadrature.
- `plumb-ops`: a deterministic AABB BVH and the boolean engine
  (`boolean_solids` for union/difference/intersection of planar solids via BSP,
  plus a convex-specific intersection path), validated before it returns.
- `plumb-io`: binary STL and Wavefront OBJ export.
- `plumb-wasm` + `/web`: the box, rendered live, with wireframe, dimensions,
  picking-free inspector stub, and STL download. Falls back to a TypeScript box
  when the WASM bundle has not been built.
- `oracle/`: a pinned OpenCascade (OCP) JSON-lines oracle for volume, area and
  validity.
- `docs/`: architecture, tolerance policy, decisions log, pre-registered
  evaluation protocol, and phase reports (`docs/reports/`).

## Quick start

```sh
cargo test --workspace --all-features
cargo xtask ci
```

Phase 1 predicate gate (10 million cases against the BigInt oracle):

```sh
cargo run -p plumb-math --release --example predicate_gate -- \
  --cases 10000000 --date YYYY-MM-DD --git-sha <sha> \
  --json eval/results/YYYY-MM-DD-<sha>.json \
  --markdown eval/results/YYYY-MM-DD-<sha>.md
```

Viewer:

```sh
# optional: build the real WASM kernel into web/public/wasm
wasm-pack build crates/wasm --target web --release \
  --out-dir ../../web/public/wasm --out-name plumb_wasm

cd web
npm install
npm run dev
```

Without `wasm-pack` the viewer still runs using its TypeScript fallback.

Oracle (needs Python 3.11+):

```sh
python -m venv oracle/.venv
oracle/.venv/Scripts/pip install -r oracle/requirements.txt   # Windows
# oracle/.venv/bin/pip install -r oracle/requirements.txt     # Unix
python oracle/ocp_oracle.py --self-test
```

## Layout

| Path | Purpose |
|---|---|
| `crates/math` | linear algebra, tolerance policy, exact predicates |
| `crates/geom` | curves, surfaces, intersections, meshes |
| `crates/topo` | B-rep, validator, primitives, tessellation, mass properties |
| `crates/ops` | BVH, booleans, chamfers, fillets |
| `crates/sketch` | 2D entities, constraints, solver, feature tree |
| `crates/io` | STL, STEP, case serialisation |
| `crates/wasm` | the only JS-aware crate |
| `crates/test-support` | shared proptest strategies |
| `xtask` | fmt/clippy/test, tolerance lint, web build |
| `web` | Vite + TypeScript + Three.js viewer |
| `oracle` | pinned OCP oracle (test-only, never linked) |
| `eval` | corpora manifests, results, held-out split |
| `corpus` | torture suite and permanent failure corpus |
| `docs` | architecture, tolerance, decisions, evaluation protocol |

## Rules that keep it honest

1. **One linear tolerance, one angular tolerance.** `1e-6 mm` and `1e-9 rad`,
   defined once in `plumb_math::tol`. Stray epsilon literals fail CI.
2. **Exact predicates decide topology.** Tolerance classifies input and merges
   output; it never decides orientation, intersection or sidedness.
3. **The validator is the merge gate.** Phase 3 onward, every operation ends by
   validating its result; anything the validator rejects is a bug, not a result.
4. **Every bug becomes a corpus case** before it is fixed.
5. **Evaluation is pre-registered.** Corpora, metrics, thresholds and the
   held-out split are frozen in `docs/EVAL_PROTOCOL.md`; the held-out split is
   not touched until Phase 8.

## License

Apache-2.0. See `LICENSE` and `NOTICE`.
