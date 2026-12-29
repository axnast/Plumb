# Plumb CAD — MCP server

A minimal, stateless Model Context Protocol server exposing the
[Plumb](https://github.com/axnast/Plumb) B-rep CAD kernel as three read-only
geometric tools.

Transport: **Streamable HTTP** (JSON-RPC 2.0 over `POST /mcp`).
Protocol version: `2024-11-05`. No sessions, no auth, no storage.

## Endpoints

| Path | Purpose |
|---|---|
| `POST /mcp` | MCP JSON-RPC endpoint (`initialize`, `tools/list`, `tools/call`, `ping`) |
| `GET /health` | Liveness probe, returns `{"status":"ok"}` |
| `GET /privacy` | Privacy policy |
| `GET /terms` | Terms of service |

## Tools

All three are **read-only**. None mutate data, account state or permissions.

### `make_primitive`
Build an analytic solid and return mass properties plus a base64 binary STL.

```json
{
  "shape": "box" | "cylinder" | "cone" | "sphere" | "torus",
  "x": 10, "y": 10, "z": 10,
  "radius": 5, "radius2": 2, "height": 8
}
```

### `measure`
Volume, surface area and centroid only — cheaper than `make_primitive` when the
mesh is not needed.

```json
{ "solid": { "shape": "sphere", "radius": 5 } }
```

### `boolean`
Union, intersection or difference of two solids, with mass properties and a
base64 STL.

```json
{
  "a": { "shape": "box", "x": 10, "y": 10, "z": 10 },
  "b": { "shape": "box", "x": 4,  "y": 4,  "z": 4  },
  "op": "union" | "intersection" | "difference"
}
```

## Response shape

Each tool returns MCP `content` with a JSON **string** payload:

```json
{ "volume": 999.999, "area": 600.0, "centroid": [0,0,0],
  "triangles": 12, "stl_base64": "..." }
```

`measure` omits `triangles` and `stl_base64`.

## Limits

Every dimension must be finite, positive, and ≤ `1_000_000` model units.
Violations return `isError: true` with a human-readable message so the calling
agent can correct and retry.

## Run locally

```bash
cargo build --release -p plumb-mcp
PORT=8080 ./target/release/plumb-mcp
python test_mcp.py          # 13 assertions, 0 expected failures
```

## Deploy

Any container host works; the image is stateless and needs only `PORT`.

```bash
docker build -f crates/mcp/Dockerfile -t plumb-mcp .
docker run -p 8080:8080 plumb-mcp
```
