//! WebAssembly bindings for the Plumb kernel.
//!
//! This is the only crate that knows JavaScript exists. It exposes plain data
//! (typed arrays and byte buffers); all geometry stays in Rust.

#![forbid(unsafe_code)]

use js_sys::{Float32Array, Uint32Array};
use plumb_geom::Mesh;
use plumb_math::{Quat, Tol, Transform, Vec3};
use plumb_ops::{BooleanOp, boolean_solids, chamfer_edge, fillet_edge};
use plumb_topo::{
    Brep, CurveGeom, EdgeId, SurfaceGeom, box_brep, cone_brep, cylinder_brep, mass_properties,
    sphere_brep, tessellate, torus_brep, validate,
};
use wasm_bindgen::prelude::*;

/// Install a panic hook that reports through `console.error`.
#[wasm_bindgen(start)]
pub fn start() {
    console_error_panic_hook::set_once();
}

/// Kernel version string.
#[wasm_bindgen]
#[must_use]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// A triangle mesh in a form that is cheap to hand to Three.js.
#[wasm_bindgen]
#[derive(Debug)]
pub struct MeshData {
    positions: Vec<f32>,
    normals: Vec<f32>,
    indices: Vec<u32>,
    triangle_count: u32,
}

#[wasm_bindgen]
impl MeshData {
    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn positions(&self) -> Float32Array {
        let array = Float32Array::new_with_length(self.positions.len() as u32);
        array.copy_from(&self.positions);
        array
    }

    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn normals(&self) -> Float32Array {
        let array = Float32Array::new_with_length(self.normals.len() as u32);
        array.copy_from(&self.normals);
        array
    }

    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn indices(&self) -> Uint32Array {
        let array = Uint32Array::new_with_length(self.indices.len() as u32);
        array.copy_from(&self.indices);
        array
    }

    #[wasm_bindgen(getter, js_name = triangleCount)]
    #[must_use]
    pub fn triangle_count(&self) -> u32 {
        self.triangle_count
    }
}

impl MeshData {
    fn from_mesh(mesh: &Mesh) -> Self {
        let mut positions = Vec::with_capacity(mesh.positions.len() * 3);
        let mut normals = Vec::with_capacity(mesh.normals.len() * 3);
        for p in &mesh.positions {
            positions.extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
        }
        for n in &mesh.normals {
            normals.extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
        }
        let mut indices = Vec::with_capacity(mesh.indices.len() * 3);
        for tri in &mesh.indices {
            indices.extend_from_slice(tri);
        }
        Self {
            positions,
            normals,
            indices,
            triangle_count: mesh.indices.len() as u32,
        }
    }
}

fn checked_size(dx: f64, dy: f64, dz: f64) -> Result<Vec3, JsValue> {
    let size = Vec3::new(dx, dy, dz);
    if size.is_finite() && size.x > 0.0 && size.y > 0.0 && size.z > 0.0 {
        Ok(size)
    } else {
        Err(JsValue::from_str(
            "box dimensions must be finite and strictly positive",
        ))
    }
}

/// Build, validate and tessellate the box B-rep.
fn box_tessellation(size: Vec3) -> Result<Mesh, JsValue> {
    let brep = box_brep(size).map_err(|e| JsValue::from_str(&e.to_string()))?;
    validate(&brep).map_err(|errors| {
        let message = errors
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join("; ");
        JsValue::from_str(&format!("box B-rep is invalid: {message}"))
    })?;
    tessellate(&brep, Tol::STANDARD).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// A box centred at the origin, through the validated B-rep pipeline.
#[wasm_bindgen]
pub fn box_mesh(dx: f64, dy: f64, dz: f64) -> Result<MeshData, JsValue> {
    let size = checked_size(dx, dy, dz)?;
    let mesh = box_tessellation(size)?;
    Ok(MeshData::from_mesh(&mesh))
}

/// A box as binary STL bytes (suitable for a `Blob` download).
#[wasm_bindgen]
pub fn box_stl(dx: f64, dy: f64, dz: f64) -> Result<Vec<u8>, JsValue> {
    let size = checked_size(dx, dy, dz)?;
    let mesh = box_tessellation(size)?;
    plumb_io::write_stl_binary(&mesh).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// A box as Wavefront OBJ text.
#[wasm_bindgen]
pub fn box_obj(dx: f64, dy: f64, dz: f64) -> Result<String, JsValue> {
    let size = checked_size(dx, dy, dz)?;
    let mesh = box_tessellation(size)?;
    Ok(plumb_io::write_obj(&mesh))
}

// ---------------------------------------------------------------------------
// Primitive selection and booleans.
//
// Requests cross the wasm boundary as small JSON strings because wasm-bindgen
// has no good story for arrays/structs. `plumb-wasm` has no serde dependency,
// so the tiny hand parser below extracts exactly the fields it needs (string,
// number-array and nested-object fields) and errors on anything malformed.
// It is deliberately strict: a missing field, a wrong parameter count or a
// non-numeric token is an `Err`, never a silently defaulted value.
// ---------------------------------------------------------------------------

/// Coarse tessellation length tolerance, as a fraction of the largest model
/// dimension: the viewer is a preview, so it tessellates at 0.2% of the size
/// instead of the kernel's 1 nm standard tolerance.
const COARSE_REL_TOL: f64 = 2e-3;

fn js_error(message: String) -> JsValue {
    JsValue::from_str(&message)
}

/// A parsed primitive request: `{"type":"box","params":[dx,dy,dz]}`.
#[derive(Clone, Debug)]
struct Spec {
    kind: String,
    params: Vec<f64>,
}

fn skip_ws(bytes: &[u8], mut index: usize) -> usize {
    while index < bytes.len() && matches!(bytes[index], b' ' | b'\t' | b'\n' | b'\r') {
        index += 1;
    }
    index
}

/// Index just past the `:` following `"key"`, if the key is present.
fn find_value_start(input: &str, key: &str) -> Option<usize> {
    let needle = format!("\"{key}\"");
    let after_key = input.find(&needle)? + needle.len();
    let colon = input[after_key..].find(':')? + after_key;
    Some(colon + 1)
}

/// Extract a `"key":"value"` string field.
fn extract_string_field(input: &str, key: &str) -> Option<String> {
    let bytes = input.as_bytes();
    let mut index = skip_ws(bytes, find_value_start(input, key)?);
    if bytes.get(index) != Some(&b'"') {
        return None;
    }
    index += 1;
    let mut out = String::new();
    while index < bytes.len() {
        match bytes[index] {
            b'"' => return Some(out),
            b'\\' => {
                index += 1;
                let escaped = *bytes.get(index)?;
                out.push(match escaped {
                    b'n' => '\n',
                    b't' => '\t',
                    b'r' => '\r',
                    other => char::from(other),
                });
            }
            _ => {
                let ch = input[index..].chars().next()?;
                out.push(ch);
                index += ch.len_utf8();
                continue;
            }
        }
        index += 1;
    }
    None
}

/// Extract a `"key":[...]` array of numbers.
fn extract_array_field(input: &str, key: &str) -> Result<Option<Vec<f64>>, String> {
    let Some(start) = find_value_start(input, key) else {
        return Ok(None);
    };
    let bytes = input.as_bytes();
    let start = skip_ws(bytes, start);
    if bytes.get(start) != Some(&b'[') {
        return Err(format!("field \"{key}\" must be an array"));
    }
    let Some(end_offset) = bytes[start + 1..].iter().position(|&b| b == b']') else {
        return Err(format!("field \"{key}\" array is not closed"));
    };
    let end = start + 1 + end_offset;
    let content = input[start + 1..end].trim();
    if content.is_empty() {
        return Ok(Some(Vec::new()));
    }
    let mut out = Vec::new();
    for token in content.split(',') {
        let token = token.trim();
        if token.is_empty() {
            return Err(format!("field \"{key}\" has an empty array element"));
        }
        let value: f64 = token
            .parse()
            .map_err(|_| format!("field \"{key}\" has a non-numeric element: {token}"))?;
        if !value.is_finite() {
            return Err(format!("field \"{key}\" has a non-finite element: {token}"));
        }
        out.push(value);
    }
    Ok(Some(out))
}

/// Extract a nested `"key":{...}` object (brace-balanced, string-aware).
fn extract_object_field<'a>(input: &'a str, key: &str) -> Result<Option<&'a str>, String> {
    let Some(start) = find_value_start(input, key) else {
        return Ok(None);
    };
    let bytes = input.as_bytes();
    let start = skip_ws(bytes, start);
    if bytes.get(start) != Some(&b'{') {
        return Err(format!("field \"{key}\" must be an object"));
    }
    let mut depth = 0usize;
    let mut in_string = false;
    let mut escaped = false;
    for (index, &byte) in bytes.iter().enumerate().skip(start) {
        if in_string {
            if escaped {
                escaped = false;
            } else if byte == b'\\' {
                escaped = true;
            } else if byte == b'"' {
                in_string = false;
            }
            continue;
        }
        match byte {
            b'"' => in_string = true,
            b'{' => depth += 1,
            b'}' => {
                depth -= 1;
                if depth == 0 {
                    return Ok(Some(&input[start..=index]));
                }
            }
            _ => {}
        }
    }
    Err(format!("field \"{key}\" object is not closed"))
}

fn parse_spec(input: &str) -> Result<Spec, JsValue> {
    let kind = extract_string_field(input, "type")
        .ok_or_else(|| js_error("primitive spec is missing a string \"type\" field".to_string()))?;
    let params = extract_array_field(input, "params")
        .map_err(js_error)?
        .ok_or_else(|| {
            js_error(format!(
                "primitive spec for '{kind}' is missing a \"params\" array"
            ))
        })?;
    Ok(Spec { kind, params })
}

fn spec_param(spec: &Spec, index: usize) -> f64 {
    spec.params.get(index).copied().unwrap_or(0.0)
}

fn check_param_count(spec: &Spec, expected: usize) -> Result<(), JsValue> {
    if spec.params.len() == expected
        && spec
            .params
            .iter()
            .all(|value| value.is_finite() && *value > 0.0)
    {
        Ok(())
    } else {
        Err(js_error(format!(
            "primitive '{}' expects {expected} positive finite params, got {:?}",
            spec.kind, spec.params
        )))
    }
}

fn brep_from_spec(spec: &Spec) -> Result<Brep, JsValue> {
    let topo_err = |error: plumb_topo::TopoError| js_error(error.to_string());
    match spec.kind.as_str() {
        "box" => {
            check_param_count(spec, 3)?;
            let size = checked_size(
                spec_param(spec, 0),
                spec_param(spec, 1),
                spec_param(spec, 2),
            )?;
            box_brep(size).map_err(topo_err)
        }
        "cylinder" => {
            check_param_count(spec, 2)?;
            cylinder_brep(spec_param(spec, 0), spec_param(spec, 1)).map_err(topo_err)
        }
        "cone" => {
            check_param_count(spec, 3)?;
            cone_brep(
                spec_param(spec, 0),
                spec_param(spec, 1),
                spec_param(spec, 2),
            )
            .map_err(topo_err)
        }
        "sphere" => {
            check_param_count(spec, 1)?;
            sphere_brep(spec_param(spec, 0)).map_err(topo_err)
        }
        "torus" => {
            check_param_count(spec, 2)?;
            torus_brep(spec_param(spec, 0), spec_param(spec, 1)).map_err(topo_err)
        }
        other => Err(js_error(format!("unknown primitive type: {other}"))),
    }
}

/// Largest bounding dimension of a primitive (for the coarse tolerance).
fn spec_max_dimension(spec: &Spec) -> f64 {
    match spec.kind.as_str() {
        "box" => spec_param(spec, 0)
            .max(spec_param(spec, 1))
            .max(spec_param(spec, 2)),
        "cylinder" => (2.0 * spec_param(spec, 0)).max(spec_param(spec, 1)),
        "cone" => (2.0 * spec_param(spec, 0).max(spec_param(spec, 1))).max(spec_param(spec, 2)),
        "sphere" => 2.0 * spec_param(spec, 0),
        "torus" => 2.0 * (spec_param(spec, 0) + spec_param(spec, 1)),
        _ => 0.0,
    }
}

/// Coarse preview tolerance: `COARSE_REL_TOL` times the largest dimension,
/// but never finer than the kernel standard tolerance.
fn coarse_tol(max_dimension: f64) -> Tol {
    let len = (max_dimension * COARSE_REL_TOL).max(Tol::STANDARD.len);
    Tol::new(len, Tol::STANDARD.ang)
}

fn tessellate_checked(brep: &Brep, tol: Tol, what: &str) -> Result<Mesh, JsValue> {
    validate(brep).map_err(|errors| {
        let message = errors
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join("; ");
        js_error(format!("{what} B-rep is invalid: {message}"))
    })?;
    tessellate(brep, tol).map_err(|error| js_error(error.to_string()))
}

/// A primitive as a mesh. `spec` is a JSON string such as
/// `{"type":"cylinder","params":[25,60]}` (`box`/`cylinder`/`cone`/`sphere`/
/// `torus`); tessellated coarsely for preview.
#[wasm_bindgen]
pub fn primitive_mesh(spec: &str) -> Result<MeshData, JsValue> {
    let parsed = parse_spec(spec)?;
    let brep = brep_from_spec(&parsed)?;
    let mesh = tessellate_checked(&brep, coarse_tol(spec_max_dimension(&parsed)), "primitive")?;
    Ok(MeshData::from_mesh(&mesh))
}

/// A primitive as binary STL bytes.
#[wasm_bindgen]
pub fn primitive_stl(spec: &str) -> Result<Vec<u8>, JsValue> {
    let parsed = parse_spec(spec)?;
    let brep = brep_from_spec(&parsed)?;
    let mesh = tessellate_checked(&brep, coarse_tol(spec_max_dimension(&parsed)), "primitive")?;
    plumb_io::write_stl_binary(&mesh).map_err(|error| js_error(error.to_string()))
}

/// A parsed boolean request:
/// `{"a":{...},"b":{...},"op":"union|subtract|intersect",
///  "b_translation":[x,y,z],"b_rotation_deg":[ax,ay,az,angle]}`.
#[derive(Clone, Debug)]
struct BoolRequest {
    a: Spec,
    b: Spec,
    op: BooleanOp,
    translation: [f64; 3],
    rotation_deg: [f64; 4],
}

fn parse_boolean_request(request: &str) -> Result<BoolRequest, JsValue> {
    let a_text = extract_object_field(request, "a")
        .map_err(js_error)?
        .ok_or_else(|| js_error("boolean request is missing object field \"a\"".to_string()))?;
    let b_text = extract_object_field(request, "b")
        .map_err(js_error)?
        .ok_or_else(|| js_error("boolean request is missing object field \"b\"".to_string()))?;
    let a = parse_spec(a_text)?;
    let b = parse_spec(b_text)?;

    let op_text = extract_string_field(request, "op")
        .ok_or_else(|| js_error("boolean request is missing a string \"op\" field".to_string()))?;
    let op = match op_text.as_str() {
        "union" => BooleanOp::Union,
        "intersect" | "intersection" => BooleanOp::Intersection,
        "subtract" | "difference" => BooleanOp::Difference,
        other => {
            return Err(js_error(format!(
                "unknown boolean op: {other} (expected union, subtract or intersect)"
            )));
        }
    };

    let mut translation = [0.0_f64; 3];
    if let Some(values) = extract_array_field(request, "b_translation").map_err(js_error)? {
        if values.len() != 3 {
            return Err(js_error(format!(
                "\"b_translation\" expects exactly 3 numbers, got {}",
                values.len()
            )));
        }
        translation = [
            values.first().copied().unwrap_or(0.0),
            values.get(1).copied().unwrap_or(0.0),
            values.get(2).copied().unwrap_or(0.0),
        ];
    }

    let mut rotation_deg = [0.0_f64; 4];
    if let Some(values) = extract_array_field(request, "b_rotation_deg").map_err(js_error)? {
        if values.len() != 4 {
            return Err(js_error(format!(
                "\"b_rotation_deg\" expects exactly 4 numbers [ax,ay,az,angleDeg], got {}",
                values.len()
            )));
        }
        rotation_deg = [
            values.first().copied().unwrap_or(0.0),
            values.get(1).copied().unwrap_or(0.0),
            values.get(2).copied().unwrap_or(0.0),
            values.get(3).copied().unwrap_or(0.0),
        ];
    }

    Ok(BoolRequest {
        a,
        b,
        op,
        translation,
        rotation_deg,
    })
}

/// Build, transform and boolean two primitives into one validated B-rep.
fn boolean_brep(request: &BoolRequest) -> Result<Brep, JsValue> {
    let a = brep_from_spec(&request.a)?;
    let b = brep_from_spec(&request.b)?;
    let axis = Vec3::new(
        request.rotation_deg[0],
        request.rotation_deg[1],
        request.rotation_deg[2],
    );
    let rotation = Quat::from_axis_angle(axis, request.rotation_deg[3].to_radians());
    let moved = b.transformed(Transform::from_parts(
        rotation,
        Vec3::new(
            request.translation[0],
            request.translation[1],
            request.translation[2],
        ),
        1.0,
    ));
    let result = boolean_solids(&a, &moved, request.op, Tol::STANDARD)
        .map_err(|error| js_error(error.to_string()))?;
    if result.faces.is_empty() {
        return Err(js_error("empty result".to_string()));
    }
    Ok(result)
}

fn boolean_coarse_tol(request: &BoolRequest) -> Tol {
    let shift = Vec3::new(
        request.translation[0],
        request.translation[1],
        request.translation[2],
    )
    .length();
    coarse_tol(spec_max_dimension(&request.a).max(spec_max_dimension(&request.b) + shift))
}

/// The boolean of two primitives as a coarse preview mesh. An empty result
/// (e.g. intersecting solids that do not overlap) is an `Err`.
#[wasm_bindgen]
pub fn boolean_mesh(request: &str) -> Result<MeshData, JsValue> {
    let parsed = parse_boolean_request(request)?;
    let brep = boolean_brep(&parsed)?;
    let mesh = tessellate_checked(&brep, boolean_coarse_tol(&parsed), "boolean result")?;
    if mesh.indices.is_empty() {
        return Err(js_error("empty result".to_string()));
    }
    Ok(MeshData::from_mesh(&mesh))
}

/// The boolean of two primitives as binary STL bytes.
#[wasm_bindgen]
pub fn boolean_stl(request: &str) -> Result<Vec<u8>, JsValue> {
    let parsed = parse_boolean_request(request)?;
    let brep = boolean_brep(&parsed)?;
    let mesh = tessellate_checked(&brep, boolean_coarse_tol(&parsed), "boolean result")?;
    if mesh.indices.is_empty() {
        return Err(js_error("empty result".to_string()));
    }
    plumb_io::write_stl_binary(&mesh).map_err(|error| js_error(error.to_string()))
}

/// The exact (analytic, not mesh) volume of a boolean result.
#[wasm_bindgen]
pub fn boolean_volume(request: &str) -> Result<f64, JsValue> {
    let parsed = parse_boolean_request(request)?;
    let brep = boolean_brep(&parsed)?;
    let mass = mass_properties(&brep).map_err(|error| js_error(error.to_string()))?;
    if !mass.volume.is_finite() {
        return Err(js_error("boolean volume is not finite".to_string()));
    }
    Ok(mass.volume)
}

// ---------------------------------------------------------------------------
// Edge dress-up (fillet / chamfer) of a single primitive.
//
// `plumb-ops` dresses one edge at a time (`fillet_edge` / `chamfer_edge`),
// so this layer selects the eligible edges of the primitive B-rep, applies
// the single-edge op sequentially, and re-finds each remaining target edge
// in the evolving B-rep (straight edges by their original supporting line,
// rims by centre/radius) because every application re-indexes the B-rep.
// ---------------------------------------------------------------------------

/// Match tolerance (mm) when re-finding a target edge in an evolved B-rep.
/// numeric-const: endpoints trimmed by a dress-up stay on the original
/// supporting line up to construction noise, far below this.
const EDGE_MATCH_TOL: f64 = 1e-6; // numeric-const: dress-up edge relocation match tolerance (mm)

/// Component tolerance on a *normalised* direction for "parallel to Z".
/// numeric-const: `box_brep` edges are axis-exact by construction.
const AXIS_PARALLEL_TOL: f64 = 1e-9; // numeric-const: axis parallelism tolerance

#[derive(Clone, Copy, Debug, PartialEq)]
enum DressupOp {
    Fillet,
    Chamfer,
}

/// A parsed dress-up request:
/// `{"spec":{...},"op":"fillet|chamfer","size":5,"distances":[d1,d2]}`.
/// `size` is the fillet radius or the equal-leg chamfer distance;
/// `distances` (chamfer only) overrides the two legs.
#[derive(Clone, Debug)]
struct DressupRequest {
    spec: Spec,
    op: DressupOp,
    size: f64,
    distances: Option<[f64; 2]>,
}

/// Extract a `"key":<number>` field.
fn extract_number_field(input: &str, key: &str) -> Result<Option<f64>, String> {
    let Some(start) = find_value_start(input, key) else {
        return Ok(None);
    };
    let bytes = input.as_bytes();
    let start = skip_ws(bytes, start);
    let mut end = start;
    while end < bytes.len() && matches!(bytes[end], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E')
    {
        end += 1;
    }
    if end == start {
        return Err(format!("field \"{key}\" must be a number"));
    }
    let token = &input[start..end];
    let value: f64 = token
        .parse()
        .map_err(|_| format!("field \"{key}\" has a non-numeric value: {token}"))?;
    if !value.is_finite() {
        return Err(format!("field \"{key}\" has a non-finite value: {token}"));
    }
    Ok(Some(value))
}

fn parse_dressup_request(request: &str) -> Result<DressupRequest, JsValue> {
    let spec_text = extract_object_field(request, "spec")
        .map_err(js_error)?
        .ok_or_else(|| js_error("dress-up request is missing object field \"spec\"".to_string()))?;
    let spec = parse_spec(spec_text)?;

    let op_text = extract_string_field(request, "op")
        .ok_or_else(|| js_error("dress-up request is missing a string \"op\" field".to_string()))?;
    let op = match op_text.as_str() {
        "fillet" => DressupOp::Fillet,
        "chamfer" => DressupOp::Chamfer,
        other => {
            return Err(js_error(format!(
                "unknown dress-up op: {other} (expected fillet or chamfer)"
            )));
        }
    };

    let size = extract_number_field(request, "size")
        .map_err(js_error)?
        .ok_or_else(|| {
            js_error("dress-up request is missing a numeric \"size\" field".to_string())
        })?;
    if size <= 0.0 {
        return Err(js_error(format!(
            "dress-up \"size\" must be positive, got {size}"
        )));
    }

    let mut distances = None;
    if let Some(values) = extract_array_field(request, "distances").map_err(js_error)? {
        if op == DressupOp::Fillet {
            return Err(js_error(
                "\"distances\" is only valid for chamfer (fillet uses \"size\" as its radius)"
                    .to_string(),
            ));
        }
        if values.len() != 2 || values.iter().any(|value| *value <= 0.0) {
            return Err(js_error(format!(
                "\"distances\" expects exactly 2 positive numbers, got {values:?}"
            )));
        }
        distances = Some([
            values.first().copied().unwrap_or(0.0),
            values.get(1).copied().unwrap_or(0.0),
        ]);
    }

    Ok(DressupRequest {
        spec,
        op,
        size,
        distances,
    })
}

/// A dress-up target edge, captured from the pristine primitive B-rep so it
/// can be re-found after earlier dress-ups have re-indexed the topology.
#[derive(Clone, Copy, Debug)]
enum EdgeTarget {
    /// Straight edge through endpoints `a`..`b` (the supporting line is what
    /// survives trimming at incident corners).
    Straight { a: Vec3, b: Vec3 },
    /// Closed circular rim edge.
    Rim { centre: Vec3, radius: f64 },
}

/// Distinct faces incident to `edge`, in face order.
fn adjacent_face_indices(brep: &Brep, edge: EdgeId) -> Vec<usize> {
    let mut adjacent: Vec<usize> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        let incident = face.loops.iter().any(|&loop_id| {
            brep.loop_(loop_id).is_some_and(|loop_| {
                loop_.coedges.iter().any(|&coedge_id| {
                    brep.coedge(coedge_id)
                        .is_some_and(|coedge| coedge.edge == edge)
                })
            })
        });
        if incident && !adjacent.contains(&index) {
            adjacent.push(index);
        }
    }
    adjacent
}

fn face_surface(brep: &Brep, face_index: usize) -> Option<&SurfaceGeom> {
    brep.faces
        .get(face_index)
        .and_then(|face| brep.surface(face.surface))
}

/// Eligible dress-up edges of a primitive, in B-rep edge order.
///
/// * Straight edges shared by exactly two distinct planar faces. (The seam
///   edge of a cylinder/cone is shared only by the lateral face, and its
///   faces are not planar, so it is excluded.)
/// * Closed rim edges shared by one planar cap and one cylindrical/conical
///   lateral face — the configuration `fillet_edge`/`chamfer_edge` dress
///   with a torus/cone patch.
///
/// Selection policy by primitive kind (see `dressup_brep` for why fillet
/// and chamfer differ on a box):
/// * `box` + fillet: only the four upright (Z-parallel) straight edges;
/// * `box` + chamfer: all twelve straight edges;
/// * `cylinder`/`cone`: both rim edges (either op).
fn eligible_targets(brep: &Brep, kind: &str, op: DressupOp) -> Vec<EdgeTarget> {
    let mut targets: Vec<EdgeTarget> = Vec::new();
    for (index, edge) in brep.edges.iter().enumerate() {
        let Some(curve) = brep.curve(edge.curve) else {
            continue;
        };
        let adjacent = adjacent_face_indices(brep, EdgeId(index as u32));
        if adjacent.len() != 2 {
            continue;
        }
        let surfaces: Vec<&SurfaceGeom> = adjacent
            .iter()
            .filter_map(|&face_index| face_surface(brep, face_index))
            .collect();
        if surfaces.len() != 2 {
            continue;
        }
        match curve {
            CurveGeom::Line(_) => {
                if !surfaces
                    .iter()
                    .all(|surface| matches!(surface, SurfaceGeom::Plane(_)))
                {
                    continue;
                }
                let (Some(v0), Some(v1)) = (brep.vertex(edge.v0), brep.vertex(edge.v1)) else {
                    continue;
                };
                let (a, b) = (v0.point, v1.point);
                if a.distance(b) <= Tol::STANDARD.len {
                    continue;
                }
                if kind == "box" && op == DressupOp::Fillet {
                    // Upright edges only: see the policy note above.
                    let Some(dir) = (b - a).normalized() else {
                        continue;
                    };
                    if dir.x.abs() > AXIS_PARALLEL_TOL || dir.y.abs() > AXIS_PARALLEL_TOL {
                        continue;
                    }
                } else if kind != "box" {
                    // Only box-like primitives contribute straight edges.
                    continue;
                }
                targets.push(EdgeTarget::Straight { a, b });
            }
            CurveGeom::Circle(circle) if edge.v0 == edge.v1 => {
                let mut planes = 0usize;
                let mut laterals = 0usize;
                for surface in &surfaces {
                    match surface {
                        SurfaceGeom::Plane(_) => planes += 1,
                        SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_) => laterals += 1,
                        _ => {}
                    }
                }
                if (kind == "cylinder" || kind == "cone") && planes == 1 && laterals == 1 {
                    targets.push(EdgeTarget::Rim {
                        centre: circle.center,
                        radius: circle.radius,
                    });
                }
            }
            _ => {}
        }
    }
    targets
}

/// Re-find `target` in an evolved B-rep. Straight edges are matched by
/// their supporting line plus the original span (trimmed survivors stay on
/// the line, inside the span; tangent edges created by a dress-up are
/// offset from it). Rims are matched by centre and radius.
fn find_target(brep: &Brep, target: &EdgeTarget) -> Option<EdgeId> {
    for (index, edge) in brep.edges.iter().enumerate() {
        match target {
            EdgeTarget::Straight { a, b } => {
                if !matches!(brep.curve(edge.curve), Some(CurveGeom::Line(_))) {
                    continue;
                }
                let span = a.distance(*b);
                let dir = (*b - *a).normalized()?;
                let (Some(v0), Some(v1)) = (brep.vertex(edge.v0), brep.vertex(edge.v1)) else {
                    continue;
                };
                let on_line = |p: Vec3| (p - *a).cross(dir).length() < EDGE_MATCH_TOL;
                let in_span = |p: Vec3| {
                    let along = (p - *a).dot(dir);
                    along >= -EDGE_MATCH_TOL && along <= span + EDGE_MATCH_TOL
                };
                if on_line(v0.point)
                    && on_line(v1.point)
                    && in_span(v0.point)
                    && in_span(v1.point)
                    && v0.point.distance(v1.point) > Tol::STANDARD.len
                {
                    return Some(EdgeId(index as u32));
                }
            }
            EdgeTarget::Rim { centre, radius } => {
                if edge.v0 != edge.v1 {
                    continue;
                }
                if let Some(CurveGeom::Circle(circle)) = brep.curve(edge.curve) {
                    if circle.center.distance(*centre) < EDGE_MATCH_TOL
                        && (circle.radius - radius).abs() < EDGE_MATCH_TOL
                    {
                        return Some(EdgeId(index as u32));
                    }
                }
            }
        }
    }
    None
}

/// Build a primitive, dress its eligible edges and return the B-rep.
///
/// Sequential single-edge ops: after each success the target list is
/// re-found in the new B-rep. Chamfer is strict — it is a half-space clip
/// per edge and composes at corners, so all eligible edges must dress;
/// a failure aborts with the kernel error (usually "size too large").
/// Fillet skips an edge it cannot dress (the wrapped `fillet_edge` builds
/// no corner patches where two fillets would meet, and a radius may fit
/// one cone rim but not the other) and only errors when no edge dressed.
///
/// Both ops run at [`Tol::STANDARD`]. The loosest tolerance `validate`
/// accepts on stamped entities is `TOL_LEN_MAX` (1e-5), and that was
/// measured here natively (release probe, box 60x40x30 filleted r=5 on its
/// four upright edges): at 1e-5 the result is valid but identical to the
/// standard-tolerance result (same face/edge/vertex counts, same coarse
/// triangle count and volume) and no faster, because the fillet arc
/// sampler saturates at its 256-segment cap for radii above roughly
/// 0.53 mm at 1e-5 (and above roughly 0.053 mm at 1e-6). Keeping the
/// standard tolerance therefore costs no preview speed on the slow case
/// and avoids giving up rim-fillet accuracy for nothing. The cost is
/// documented on `dressup_mesh`.
fn dressup_brep(request: &DressupRequest) -> Result<Brep, JsValue> {
    let tol = Tol::STANDARD;
    let brep = brep_from_spec(&request.spec)?;
    validate(&brep).map_err(|errors| {
        let message = errors
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join("; ");
        js_error(format!("primitive B-rep is invalid: {message}"))
    })?;

    let op_name = match request.op {
        DressupOp::Fillet => "fillet",
        DressupOp::Chamfer => "chamfer",
    };
    let targets = eligible_targets(&brep, &request.spec.kind, request.op);
    if targets.is_empty() {
        return Err(js_error(format!(
            "{op_name} is not supported for primitive '{}': it has no eligible straight or rim edges \
             (sphere and torus dress-up is not supported)",
            request.spec.kind
        )));
    }
    let total = targets.len();

    let [dist1, dist2] = match request.op {
        DressupOp::Fillet => [request.size, request.size],
        DressupOp::Chamfer => request.distances.unwrap_or([request.size, request.size]),
    };

    let mut current = brep;
    let mut applied = 0usize;
    let mut first_error: Option<String> = None;
    for (position, target) in targets.iter().enumerate() {
        let label = format!("edge {} of {total}", position + 1);
        let Some(edge) = find_target(&current, target) else {
            let message =
                format!("{op_name} failed: {label} was not found after earlier dress-ups");
            if request.op == DressupOp::Chamfer {
                return Err(js_error(message));
            }
            first_error.get_or_insert(message);
            continue;
        };
        let result: Result<Brep, String> = match request.op {
            DressupOp::Fillet => {
                fillet_edge(&current, edge, request.size, tol).map_err(|e| e.to_string())
            }
            DressupOp::Chamfer => {
                chamfer_edge(&current, edge, dist1, dist2, tol).map_err(|e| e.to_string())
            }
        };
        match result {
            Ok(next) => {
                current = next;
                applied += 1;
            }
            Err(error) => {
                let message = format!("{op_name} failed on {label}: {error}");
                if request.op == DressupOp::Chamfer {
                    return Err(js_error(message));
                }
                first_error.get_or_insert(message);
            }
        }
    }
    if applied == 0 {
        let detail = first_error.unwrap_or_else(|| "no eligible edge could be dressed".to_string());
        return Err(js_error(format!(
            "{op_name} failed on every eligible edge of '{}': {detail}",
            request.spec.kind
        )));
    }
    Ok(current)
}

fn dressup_mesh_checked(request: &DressupRequest) -> Result<Mesh, JsValue> {
    let brep = dressup_brep(request)?;
    let mesh = tessellate_checked(
        &brep,
        coarse_tol(spec_max_dimension(&request.spec)),
        "dress-up result",
    )?;
    if mesh.indices.is_empty() {
        return Err(js_error("empty result".to_string()));
    }
    Ok(mesh)
}

/// A primitive with filleted/chamfered edges as a coarse preview mesh.
///
/// `request` is a JSON string: `{"spec":{"type":"box","params":[60,40,30]},
/// "op":"fillet","size":5}` (`size` = fillet radius, or equal-leg chamfer
/// distance; chamfer also accepts `"distances":[d1,d2]`).
///
/// Eligible edges: a `box` fillet rounds its four upright edges (incident
/// fillets would need corner patches the kernel does not build), a `box`
/// chamfer cuts all twelve edges, and `cylinder`/`cone` dress both rim
/// edges. `sphere`/`torus` have no eligible edges and are rejected.
///
/// Cost note: a straight-edge fillet assembles its end arcs from 256
/// sampled segments (the kernel sampler's cap, reached at standard
/// tolerance for any radius above roughly 0.053 mm, and still reached at
/// the loosest valid tolerance 1e-5 for radii above roughly 0.53 mm — see
/// `dressup_brep`), so filleting a box takes noticeably longer — and
/// tessellates far denser — than a chamfer or a rim fillet. The result is
/// still tessellated at the coarse preview tolerance; only the B-rep
/// assembly is at standard tolerance. Mesh and STL output are therefore
/// preview-grade tessellations of an exact-tolerance B-rep, not
/// manufacturing-grade solids.
#[wasm_bindgen]
pub fn dressup_mesh(request: &str) -> Result<MeshData, JsValue> {
    let parsed = parse_dressup_request(request)?;
    let mesh = dressup_mesh_checked(&parsed)?;
    Ok(MeshData::from_mesh(&mesh))
}

/// A filleted/chamfered primitive as binary STL bytes.
#[wasm_bindgen]
pub fn dressup_stl(request: &str) -> Result<Vec<u8>, JsValue> {
    let parsed = parse_dressup_request(request)?;
    let mesh = dressup_mesh_checked(&parsed)?;
    plumb_io::write_stl_binary(&mesh).map_err(|error| js_error(error.to_string()))
}
