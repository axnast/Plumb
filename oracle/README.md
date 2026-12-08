# OpenCascade oracle

A pinned OCCT reference used **only** for differential testing. It runs as a
separate process and is never linked into the kernel or the WASM build.

## Install

Python 3.11 or 3.12:

```sh
python -m venv .venv
# Windows
.venv\Scripts\pip install -r requirements.txt
# Unix
.venv/bin/pip install -r requirements.txt
```

`cadquery-ocp` pulls in `vtk`; expect a few hundred megabytes.

## Smoke test

```sh
python ocp_oracle.py --self-test
```

This checks box, cylinder, sphere and torus volume/area against closed form at
`1e-6` relative error, then exits non-zero on failure.

## Protocol (v1)

One JSON object per line on stdin, one per line on stdout. Errors are returned,
never raised to the caller.

Request:

```json
{
  "id": "C1/17",
  "op": "props",
  "a": {
    "type": "box",
    "params": { "dx": 10, "dy": 20, "dz": 30 },
    "transform": {
      "translation": [0, 0, 0],
      "axis": [0, 0, 1],
      "angle": 0.0,
      "scale": 1.0
    }
  },
  "b": null,
  "boolean": null
}
```

`b` may be another primitive and `boolean` one of `union`, `subtract`,
`intersect`. Primitives are centred at the origin.

Response:

```json
{
  "id": "C1/17",
  "ok": true,
  "volume": 6000.0,
  "area": 2200.0,
  "valid": true,
  "solids": 1,
  "faces": 6,
  "edges": 12,
  "elapsed_ms": 1.2
}
```

Special request: `{"id":"version","op":"version"}`.

## Pinning

`requirements.txt` pins `cadquery-ocp` (OCCT 7.8.1). Every evaluation result
records the installed version and the protocol version. Cached results live in
`eval/oracle_cache/`.
