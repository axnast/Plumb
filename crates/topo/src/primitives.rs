//! Analytic primitives. At `v0.0.1` these are tessellated meshes; Phase 3
//! replaces them with validated B-reps while keeping the mesh output stable.

use plumb_geom::Mesh;
use plumb_math::Vec3;

use crate::TopoError;

fn check_dimension(name: &'static str, value: f64) -> Result<(), TopoError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(TopoError::InvalidDimension { name, value })
    }
}

/// A closed, outward-oriented box centred at the origin.
///
/// Each face gets its own four vertices and a constant normal so the mesh is
/// flat-shaded and watertight.
pub fn box_mesh(size: Vec3) -> Result<Mesh, TopoError> {
    check_dimension("x", size.x)?;
    check_dimension("y", size.y)?;
    check_dimension("z", size.z)?;

    let h = size * 0.5;
    let mut positions = Vec::with_capacity(24);
    let mut normals = Vec::with_capacity(24);
    let mut indices = Vec::with_capacity(36);

    // (normal, four CCW corners as seen from outside)
    let faces: [(Vec3, [Vec3; 4]); 6] = [
        (
            Vec3::X,
            [
                Vec3::new(h.x, -h.y, -h.z),
                Vec3::new(h.x, h.y, -h.z),
                Vec3::new(h.x, h.y, h.z),
                Vec3::new(h.x, -h.y, h.z),
            ],
        ),
        (
            -Vec3::X,
            [
                Vec3::new(-h.x, -h.y, h.z),
                Vec3::new(-h.x, h.y, h.z),
                Vec3::new(-h.x, h.y, -h.z),
                Vec3::new(-h.x, -h.y, -h.z),
            ],
        ),
        (
            Vec3::Y,
            [
                Vec3::new(-h.x, h.y, h.z),
                Vec3::new(h.x, h.y, h.z),
                Vec3::new(h.x, h.y, -h.z),
                Vec3::new(-h.x, h.y, -h.z),
            ],
        ),
        (
            -Vec3::Y,
            [
                Vec3::new(-h.x, -h.y, -h.z),
                Vec3::new(h.x, -h.y, -h.z),
                Vec3::new(h.x, -h.y, h.z),
                Vec3::new(-h.x, -h.y, h.z),
            ],
        ),
        (
            Vec3::Z,
            [
                Vec3::new(-h.x, -h.y, h.z),
                Vec3::new(h.x, -h.y, h.z),
                Vec3::new(h.x, h.y, h.z),
                Vec3::new(-h.x, h.y, h.z),
            ],
        ),
        (
            -Vec3::Z,
            [
                Vec3::new(-h.x, h.y, -h.z),
                Vec3::new(h.x, h.y, -h.z),
                Vec3::new(h.x, -h.y, -h.z),
                Vec3::new(-h.x, -h.y, -h.z),
            ],
        ),
    ];

    for (normal, corners) in faces {
        let base = positions.len() as u32;
        positions.extend_from_slice(&corners);
        normals.extend_from_slice(&[normal; 4]);
        indices.push([base, base + 1, base + 2]);
        indices.push([base, base + 2, base + 3]);
    }

    Ok(Mesh::with_normals(positions, normals, indices))
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Aabb;

    #[test]
    fn box_is_watertight_with_known_volume() {
        let size = Vec3::new(10.0, 20.0, 30.0);
        let mesh = box_mesh(size).unwrap();
        assert!(mesh.is_watertight());
        assert!(mesh.validate().is_ok());
        assert!((mesh.signed_volume() - 10.0 * 20.0 * 30.0).abs() < 1e-9);
    }

    #[test]
    fn box_bounds_are_centred() {
        let mesh = box_mesh(Vec3::new(2.0, 4.0, 6.0)).unwrap();
        let bounds = mesh.bounds().unwrap();
        let expected = Aabb::new(Vec3::new(-1.0, -2.0, -3.0), Vec3::new(1.0, 2.0, 3.0));
        assert_eq!(bounds, expected);
    }

    #[test]
    fn non_positive_dimension_is_rejected() {
        assert!(box_mesh(Vec3::new(1.0, 0.0, 1.0)).is_err());
        assert!(box_mesh(Vec3::new(f64::NAN, 1.0, 1.0)).is_err());
    }
}
