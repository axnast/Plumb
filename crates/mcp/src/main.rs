//! Minimal MCP server for the Plumb B-rep CAD kernel.
//!
//! Transport: Streamable HTTP (JSON-RPC 2.0 over POST /mcp), stateless.
//! No session state, no filesystem writes, no network egress: every tool is a
//! pure function of its arguments.
//!
//! Tools are classified per the Muse Connector Platform guidelines (section 3.2):
//! every tool here is **Read** — none change data, account state or permissions.

#![forbid(unsafe_code)]

use std::sync::Arc;

use axum::{
    Router,
    extract::State,
    http::{StatusCode, header},
    response::{IntoResponse, Response},
    routing::{get, post},
};
use base64::Engine as _;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use plumb_math::tol::Tol;
use plumb_ops::{BooleanOp, boolean_solids};
use plumb_topo::{
    Brep, box_brep, cone_brep, cylinder_brep, mass_properties, sphere_brep, tessellate, torus_brep,
};

const PROTOCOL_VERSION: &str = "2024-11-05";
const SERVER_NAME: &str = "plumb-cad";
const SERVER_VERSION: &str = env!("CARGO_PKG_VERSION");

/// Hard cap on any single dimension, in model units. Keeps one request from
/// allocating unbounded geometry.
const MAX_DIM: f64 = 1.0e6;

fn tol() -> Tol {
    Tol::STANDARD
}

// ---------------------------------------------------------------------------
// JSON-RPC envelope
// ---------------------------------------------------------------------------

#[derive(Debug, Deserialize)]
struct RpcRequest {
    #[allow(dead_code)]
    jsonrpc: Option<String>,
    id: Option<Value>,
    method: String,
    params: Option<Value>,
}

#[derive(Debug, Serialize)]
struct RpcError {
    code: i64,
    message: String,
}

fn ok(id: Option<Value>, result: Value) -> Value {
    json!({ "jsonrpc": "2.0", "id": id, "result": result })
}

fn err(id: Option<Value>, code: i64, message: impl Into<String>) -> Value {
    json!({
        "jsonrpc": "2.0",
        "id": id,
        "error": RpcError { code, message: message.into() }
    })
}

// ---------------------------------------------------------------------------
// Tool definitions
// ---------------------------------------------------------------------------

fn tool_list() -> Value {
    let num = |d: &str| json!({ "type": "number", "description": d });

    json!({
        "tools": [
            {
                "name": "make_primitive",
                "description": "Build an analytic solid (box, cylinder, cone, sphere, torus) and return its mass properties and a base64 STL. Read-only: no files are written.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "shape": { "type": "string", "enum": ["box", "cylinder", "cone", "sphere", "torus"] },
                        "x": num("box: size along X"),
                        "y": num("box: size along Y"),
                        "z": num("box: size along Z"),
                        "radius": num("cylinder/sphere: radius; torus: major radius"),
                        "radius2": num("cone: top radius; torus: minor radius"),
                        "height": num("cylinder/cone: height")
                    },
                    "required": ["shape"]
                }
            },
            {
                "name": "boolean",
                "description": "Combine two solids with a union, intersection or difference and return mass properties plus a base64 STL. Read-only.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "a": { "type": "object", "description": "First solid: a make_primitive-shaped object." },
                        "b": { "type": "object", "description": "Second solid: a make_primitive-shaped object." },
                        "op": { "type": "string", "enum": ["union", "intersection", "difference"] }
                    },
                    "required": ["a", "b", "op"]
                }
            },
            {
                "name": "measure",
                "description": "Return volume, surface area and centroid for a solid primitive. Cheaper than make_primitive when the mesh is not needed. Read-only.",
                "inputSchema": {
                    "type": "object",
                    "properties": { "solid": { "type": "object", "description": "A make_primitive-shaped object." } },
                    "required": ["solid"]
                }
            }
        ]
    })
}

// ---------------------------------------------------------------------------
// Geometry construction
// ---------------------------------------------------------------------------

/// Extract a finite, in-range positive number.
fn dim(v: &Value, key: &str) -> Result<f64, String> {
    let x = v
        .get(key)
        .and_then(Value::as_f64)
        .ok_or_else(|| format!("missing or non-numeric field `{key}`"))?;
    if !x.is_finite() {
        return Err(format!("`{key}` must be finite"));
    }
    if x <= 0.0 {
        return Err(format!("`{key}` must be positive, got {x}"));
    }
    if x > MAX_DIM {
        return Err(format!("`{key}` exceeds the {MAX_DIM} model-unit cap"));
    }
    Ok(x)
}

fn build(spec: &Value) -> Result<Brep, String> {
    let shape = spec
        .get("shape")
        .and_then(Value::as_str)
        .ok_or("missing `shape`")?;

    let b = match shape {
        "box" => box_brep(plumb_math::Vec3::new(
            dim(spec, "x")?,
            dim(spec, "y")?,
            dim(spec, "z")?,
        )),
        "cylinder" => cylinder_brep(dim(spec, "radius")?, dim(spec, "height")?),
        "cone" => cone_brep(
            dim(spec, "radius")?,
            dim(spec, "radius2")?,
            dim(spec, "height")?,
        ),
        "sphere" => sphere_brep(dim(spec, "radius")?),
        "torus" => torus_brep(dim(spec, "radius")?, dim(spec, "radius2")?),
        other => return Err(format!("unknown shape `{other}`")),
    };

    b.map_err(|e| e.to_string())
}

/// Mass properties + a base64 STL for a solid.
fn describe(brep: &Brep) -> Result<Value, String> {
    let mass = mass_properties(brep).map_err(|e| format!("mass properties: {e:?}"))?;
    let mesh = tessellate(brep, tol()).map_err(|e| format!("tessellation: {e:?}"))?;
    let stl = plumb_io::write_stl_binary(&mesh).map_err(|e| format!("stl: {e:?}"))?;
    let b64 = base64::engine::general_purpose::STANDARD.encode(&stl);

    Ok(json!({
        "volume": mass.volume,
        "area": mass.area,
        "centroid": [mass.centroid.x, mass.centroid.y, mass.centroid.z],
        "triangles": mesh.indices.len(),
        "stl_base64": b64
    }))
}

// ---------------------------------------------------------------------------
// Tool dispatch
// ---------------------------------------------------------------------------

fn call_tool(name: &str, args: &Value) -> Result<Value, String> {
    match name {
        "make_primitive" => {
            let brep = build(args)?;
            let d = describe(&brep)?;
            Ok(json!({ "content": [{ "type": "text", "text": d.to_string() }] }))
        }
        "measure" => {
            let solid = args.get("solid").ok_or("missing `solid`")?;
            let brep = build(solid)?;
            let m = mass_properties(&brep).map_err(|e| format!("mass properties: {e:?}"))?;
            let d = json!({
                "volume": m.volume,
                "area": m.area,
                "centroid": [m.centroid.x, m.centroid.y, m.centroid.z]
            });
            Ok(json!({ "content": [{ "type": "text", "text": d.to_string() }] }))
        }
        "boolean" => {
            let a = build(args.get("a").ok_or("missing `a`")?)?;
            let b = build(args.get("b").ok_or("missing `b`")?)?;
            let op = match args.get("op").and_then(Value::as_str) {
                Some("union") => BooleanOp::Union,
                Some("intersection") => BooleanOp::Intersection,
                Some("difference") => BooleanOp::Difference,
                Some(o) => return Err(format!("unknown op `{o}`")),
                None => return Err("missing `op`".into()),
            };
            let r = boolean_solids(&a, &b, op, tol()).map_err(|e| format!("boolean: {e:?}"))?;
            let d = describe(&r)?;
            Ok(json!({ "content": [{ "type": "text", "text": d.to_string() }] }))
        }
        other => Err(format!("unknown tool `{other}`")),
    }
}

// ---------------------------------------------------------------------------
// HTTP
// ---------------------------------------------------------------------------

fn handle_rpc(req: RpcRequest) -> Value {
    match req.method.as_str() {
        "initialize" => ok(
            req.id,
            json!({
                "protocolVersion": PROTOCOL_VERSION,
                "capabilities": { "tools": {} },
                "serverInfo": { "name": SERVER_NAME, "version": SERVER_VERSION }
            }),
        ),
        "notifications/initialized" => Value::Null,
        "ping" => ok(req.id, json!({})),
        "tools/list" => ok(req.id, tool_list()),
        "tools/call" => {
            let p = req.params.unwrap_or(Value::Null);
            let name = match p.get("name").and_then(Value::as_str) {
                Some(n) => n.to_owned(),
                None => return err(req.id, -32602, "missing tool name"),
            };
            let args = p.get("arguments").cloned().unwrap_or(json!({}));
            match call_tool(&name, &args) {
                Ok(v) => ok(req.id, v),
                // Tool failures are results, not protocol errors: the agent should
                // see the message and recover, per MCP semantics.
                Err(msg) => ok(
                    req.id,
                    json!({ "content": [{ "type": "text", "text": msg }], "isError": true }),
                ),
            }
        }
        m => err(req.id, -32601, format!("method not found: {m}")),
    }
}

async fn rpc(State(_s): State<Arc<()>>, body: String) -> Response {
    let req: RpcRequest = match serde_json::from_str(&body) {
        Ok(r) => r,
        Err(e) => {
            return (
                StatusCode::BAD_REQUEST,
                [(header::CONTENT_TYPE, "application/json")],
                err(None, -32700, format!("parse error: {e}")).to_string(),
            )
                .into_response();
        }
    };

    let out = handle_rpc(req);
    if out.is_null() {
        return StatusCode::ACCEPTED.into_response();
    }

    (
        StatusCode::OK,
        [(header::CONTENT_TYPE, "application/json")],
        out.to_string(),
    )
        .into_response()
}

/// Streamable HTTP allows a client to open an SSE stream with GET /mcp. This
/// server is stateless and pushes nothing, so it declines explicitly with 405,
/// which is what the transport spec requires instead of a 404.
async fn rpc_get() -> Response {
    (
        StatusCode::METHOD_NOT_ALLOWED,
        [(header::ALLOW, "POST")],
        json!({ "error": "This server does not offer an SSE stream. Use POST /mcp." }).to_string(),
    )
        .into_response()
}

async fn health() -> impl IntoResponse {
    (
        [(header::CONTENT_TYPE, "application/json")],
        json!({ "status": "ok", "server": SERVER_NAME, "version": SERVER_VERSION }).to_string(),
    )
}

/// Privacy policy. Accurate: this service stores nothing.
const PRIVACY: &str = r#"<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Plumb CAD — Privacy Policy</title>
<style>body{max-width:44rem;margin:3rem auto;padding:0 1.25rem;font:16px/1.65 system-ui,sans-serif;color:#1a1a1a}h1{font-size:1.6rem}h2{font-size:1.1rem;margin-top:2rem}code{background:#f3f3f3;padding:.1rem .3rem;border-radius:3px}</style>
</head><body>
<h1>Plumb CAD — Privacy Policy</h1>
<p><em>Last updated: 29 December 2026</em></p>

<h2>1. What this service is</h2>
<p>Plumb CAD is a Model Context Protocol (MCP) server that performs geometric computation on
solids. It exposes three read-only tools: <code>make_primitive</code>, <code>measure</code>
and <code>boolean</code>. It is a calculator: geometry in, geometry out.</p>

<h2>2. Data we collect</h2>
<p><strong>None.</strong> This service has no database, no logging of request bodies, no
cookies, no analytics, no tracking, and no user accounts. It does not use OAuth and does not
issue or store API keys.</p>

<h2>3. Data processing</h2>
<p>Request payloads are parsed in memory to compute a result and are discarded when the
response is sent. Nothing is written to disk. The service holds no state between requests.</p>

<h2>4. Data sharing</h2>
<p>We do not sell, share, or transmit request data to any third party. The service makes no
outbound network requests.</p>

<h2>5. Data retention</h2>
<p>Zero retention. No request or response is stored anywhere after it is served.</p>

<h2>6. Security</h2>
<p>All traffic is served over HTTPS. The service runs with <code>unsafe_code</code> forbidden
at compile time, performs no filesystem writes and opens no outbound connections.</p>

<h2>7. Children</h2>
<p>This service is not directed at children and collects no personal data from anyone.</p>

<h2>8. Changes</h2>
<p>Material changes to this policy will be published at this URL.</p>

<h2>9. Contact</h2>
<p>Privacy questions: <a href="https://github.com/axnast/Plumb/issues">github.com/axnast/Plumb/issues</a></p>
</body></html>"#;

/// Terms of service.
const TERMS: &str = r#"<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Plumb CAD — Terms of Service</title>
<style>body{max-width:44rem;margin:3rem auto;padding:0 1.25rem;font:16px/1.65 system-ui,sans-serif;color:#1a1a1a}h1{font-size:1.6rem}h2{font-size:1.1rem;margin-top:2rem}code{background:#f3f3f3;padding:.1rem .3rem;border-radius:3px}</style>
</head><body>
<h1>Plumb CAD — Terms of Service</h1>
<p><em>Last updated: 29 December 2026</em></p>

<h2>1. Acceptance</h2>
<p>By calling this service you agree to these terms. If you do not agree, do not use it.</p>

<h2>2. The service</h2>
<p>Plumb CAD exposes geometric modelling operations from the open-source
<a href="https://github.com/axnast/Plumb">Plumb</a> B-rep kernel over the Model Context
Protocol. All tools are read-only and stateless.</p>

<h2>3. Acceptable use</h2>
<p>You may use the service for any lawful purpose. You may not attempt to disrupt it, use it
to attack third parties, or submit inputs designed to exhaust its resources. Inputs are
bounded: every dimension must be finite, positive and at most 1,000,000 model units.</p>

<h2>4. No warranty</h2>
<p>The service is provided <strong>"as is", without warranty of any kind</strong>, express or
implied, including merchantability, fitness for a particular purpose and non-infringement.
Geometric results are floating-point approximations and may carry numerical error.</p>

<h2>5. Limitation of liability</h2>
<p>To the maximum extent permitted by law, the operator is not liable for any indirect,
incidental, special or consequential damages, or for any loss arising from use of the service
or reliance on its output. Do not use this service as the sole basis for safety-critical
engineering decisions.</p>

<h2>6. Availability</h2>
<p>The service is offered free of charge with no uptime guarantee and may be changed or
withdrawn at any time.</p>

<h2>7. Intellectual property</h2>
<p>The underlying Plumb kernel is licensed under the Apache License 2.0. Your inputs and
outputs remain yours.</p>

<h2>8. Governing terms</h2>
<p>These terms are governed by the laws applicable at the operator's place of business,
without regard to conflict-of-law rules.</p>

<h2>9. Contact</h2>
<p><a href="https://github.com/axnast/Plumb/issues">github.com/axnast/Plumb/issues</a></p>
</body></html>"#;

async fn privacy() -> impl IntoResponse {
    (
        [(header::CONTENT_TYPE, "text/html; charset=utf-8")],
        PRIVACY,
    )
}

async fn terms() -> impl IntoResponse {
    ([(header::CONTENT_TYPE, "text/html; charset=utf-8")], TERMS)
}

#[tokio::main]
async fn main() {
    let port: u16 = std::env::var("PORT")
        .ok()
        .and_then(|p| p.parse().ok())
        .unwrap_or(8080);

    let app = Router::new()
        .route("/mcp", post(rpc).get(rpc_get))
        .route("/health", get(health))
        .route("/privacy", get(privacy))
        .route("/terms", get(terms))
        .with_state(Arc::new(()));

    let addr = format!("0.0.0.0:{port}");
    let listener = match tokio::net::TcpListener::bind(&addr).await {
        Ok(l) => l,
        Err(e) => {
            eprintln!("bind {addr}: {e}");
            std::process::exit(1);
        }
    };
    eprintln!("{SERVER_NAME} v{SERVER_VERSION} listening on http://{addr}/mcp");
    if let Err(e) = axum::serve(listener, app).await {
        eprintln!("serve: {e}");
        std::process::exit(1);
    }
}
