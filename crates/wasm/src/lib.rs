//! WebAssembly bindings for the Plumb kernel.
//!
//! This is the only crate that knows JavaScript exists. It exposes plain data
//! (typed arrays and byte buffers); all geometry stays in Rust.

#![forbid(unsafe_code)]

use js_sys::{Float32Array, Uint32Array};
use plumb_geom::Mesh;
use plumb_math::{Quat, Tol, Transform, Vec3};
use plumb_ops::{BooleanOp, boolean_solids};
use plumb_topo::{
    Brep, box_brep, cone_brep, cylinder_brep, mass_properties, sphere_brep, tessellate, torus_brep,
    validate,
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
