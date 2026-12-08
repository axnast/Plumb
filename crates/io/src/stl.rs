//! Binary STL export.
//!
//! Coordinates are written in model units (millimetres). STL carries no unit
//! information, so consumers must be told the unit convention out of band.

use std::fmt;
use std::path::Path;

use plumb_geom::Mesh;
use plumb_math::Vec3;

/// Errors produced by the STL writer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum StlError {
    Empty,
    IndexOutOfBounds { triangle: usize },
}

impl fmt::Display for StlError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "cannot export an empty mesh"),
            Self::IndexOutOfBounds { triangle } => {
                write!(f, "triangle {triangle} references a missing vertex")
            }
        }
    }
}

impl std::error::Error for StlError {}

/// Serialise `mesh` as a binary STL (little-endian, 50 bytes per triangle).
pub fn write_stl_binary(mesh: &Mesh) -> Result<Vec<u8>, StlError> {
    if mesh.indices.is_empty() {
        return Err(StlError::Empty);
    }
    for (t, tri) in mesh.indices.iter().enumerate() {
        if tri.iter().any(|&i| i as usize >= mesh.positions.len()) {
            return Err(StlError::IndexOutOfBounds { triangle: t });
        }
    }

    let mut out = Vec::with_capacity(84 + mesh.indices.len() * 50);
    let mut header = [0u8; 80];
    let banner = b"Plumb binary STL";
    header[..banner.len()].copy_from_slice(banner);
    out.extend_from_slice(&header);
    out.extend_from_slice(&(mesh.indices.len() as u32).to_le_bytes());

    for tri in &mesh.indices {
        let a = mesh.positions[tri[0] as usize];
        let b = mesh.positions[tri[1] as usize];
        let c = mesh.positions[tri[2] as usize];
        let normal = triangle_normal(mesh, tri, a, b, c);
        write_vec3(&mut out, normal);
        write_vec3(&mut out, a);
        write_vec3(&mut out, b);
        write_vec3(&mut out, c);
        out.extend_from_slice(&0u16.to_le_bytes());
    }
    Ok(out)
}

/// Write a binary STL to `path`.
pub fn write_stl_file(path: impl AsRef<Path>, mesh: &Mesh) -> std::io::Result<()> {
    let bytes = write_stl_binary(mesh).map_err(std::io::Error::other)?;
    std::fs::write(path, bytes)
}

fn triangle_normal(mesh: &Mesh, tri: &[u32; 3], a: Vec3, b: Vec3, c: Vec3) -> Vec3 {
    if mesh.normals.len() == mesh.positions.len() {
        let summed = mesh.normals[tri[0] as usize]
            + mesh.normals[tri[1] as usize]
            + mesh.normals[tri[2] as usize];
        if let Some(n) = summed.normalized() {
            return n;
        }
    }
    (b - a).cross(c - a).normalized().unwrap_or(Vec3::Z)
}

fn write_vec3(out: &mut Vec<u8>, v: Vec3) {
    out.extend_from_slice(&(v.x as f32).to_le_bytes());
    out.extend_from_slice(&(v.y as f32).to_le_bytes());
    out.extend_from_slice(&(v.z as f32).to_le_bytes());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tetrahedron() -> Mesh {
        Mesh::new(
            vec![
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
            vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
        )
    }

    #[test]
    fn binary_layout_is_correct() {
        let mesh = tetrahedron();
        let bytes = write_stl_binary(&mesh).unwrap();
        assert_eq!(bytes.len(), 84 + 50 * 4);
        let count = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]);
        assert_eq!(count, 4);
        // First triangle normal is -Z for the base.
        let nx = f32::from_le_bytes([bytes[84], bytes[85], bytes[86], bytes[87]]);
        let nz = f32::from_le_bytes([bytes[92], bytes[93], bytes[94], bytes[95]]);
        assert!((nx).abs() < 1e-6);
        assert!((nz + 1.0).abs() < 1e-6);
    }

    #[test]
    fn empty_mesh_is_rejected() {
        assert_eq!(write_stl_binary(&Mesh::default()), Err(StlError::Empty));
    }
}
