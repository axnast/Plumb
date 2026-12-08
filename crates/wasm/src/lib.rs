//! WebAssembly bindings for the Plumb kernel.
//!
//! This is the only crate that knows JavaScript exists. It exposes plain data
//! (typed arrays and byte buffers); all geometry stays in Rust.

#![forbid(unsafe_code)]

use js_sys::{Float32Array, Uint32Array};
use plumb_geom::Mesh;
use plumb_math::{Tol, Vec3};
use plumb_topo::{box_brep, tessellate, validate};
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
