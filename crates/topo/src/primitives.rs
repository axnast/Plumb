//! Analytic primitives, as tessellated meshes and as B-reps.

use std::collections::BTreeMap;

use plumb_geom::{Line, Mesh, Plane};
use plumb_math::{TOL_LEN, Vec3};

use crate::TopoError;
use crate::brep::{Brep, BrepBuilder, EdgeId, FaceId};
use crate::geom::{CurveGeom, SurfaceGeom};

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

/// A closed, outward-oriented box B-rep centred at the origin.
///
/// Six planar faces, twelve edges and eight vertices, each face a single
/// counter-clockwise loop seen from outside.
pub fn box_brep(size: Vec3) -> Result<Brep, TopoError> {
    check_dimension("x", size.x)?;
    check_dimension("y", size.y)?;
    check_dimension("z", size.z)?;
    let h = size * 0.5;
    let corner = |index: u32| {
        Vec3::new(
            if index & 1 == 1 { h.x } else { -h.x },
            if index & 2 == 2 { h.y } else { -h.y },
            if index & 4 == 4 { h.z } else { -h.z },
        )
    };

    let mut builder = BrepBuilder::new();
    let vertices: Vec<_> = (0..8)
        .map(|index| builder.add_vertex(corner(index), TOL_LEN))
        .collect();

    let mut edges: BTreeMap<(u32, u32), EdgeId> = BTreeMap::new();
    for a in 0..8_u32 {
        for bit in [1, 2, 4] {
            let b = a ^ bit;
            if a >= b {
                continue;
            }
            let (p0, p1) = (corner(a), corner(b));
            let line = Line::new(p0, p1 - p0).ok_or(TopoError::DegenerateEdge)?;
            let curve = builder.add_curve(CurveGeom::Line(line));
            let edge = builder.add_edge(
                curve,
                vertices[a as usize],
                vertices[b as usize],
                0.0,
                p0.distance(p1),
                TOL_LEN,
            );
            edges.insert((a, b), edge);
        }
    }

    // Outward normal and the four corners counter-clockwise seen from outside.
    let faces: [(Vec3, [u32; 4]); 6] = [
        (Vec3::X, [1, 3, 7, 5]),
        (-Vec3::X, [0, 4, 6, 2]),
        (Vec3::Y, [2, 6, 7, 3]),
        (-Vec3::Y, [0, 1, 5, 4]),
        (Vec3::Z, [4, 5, 7, 6]),
        (-Vec3::Z, [0, 2, 3, 1]),
    ];
    let mut face_ids: Vec<FaceId> = Vec::with_capacity(6);
    for (normal, cycle) in faces {
        let center = Vec3::new(normal.x * h.x, normal.y * h.y, normal.z * h.z);
        let plane = Plane::from_normal(center, normal).ok_or(TopoError::DegenerateSurface)?;
        let surface = builder.add_surface(SurfaceGeom::Plane(plane));
        let mut uses = Vec::with_capacity(4);
        for k in 0..4_usize {
            let a = cycle[k];
            let b = cycle[(k + 1) % 4];
            let key = if a < b { (a, b) } else { (b, a) };
            let edge = *edges.get(&key).ok_or(TopoError::MissingEdge)?;
            uses.push((edge, a < b));
        }
        let loop_ = builder.add_loop(&uses);
        face_ids.push(builder.add_face(surface, true, &[loop_], TOL_LEN));
    }
    builder.add_shell(&face_ids, true);
    builder.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Aabb;

    #[test]
    fn box_brep_validates_with_eight_vertices_twelve_edges_six_faces() {
        let size = Vec3::new(10.0, 20.0, 30.0);
        let brep = box_brep(size).unwrap();
        assert_eq!(brep.vertices.len(), 8);
        assert_eq!(brep.edges.len(), 12);
        assert_eq!(brep.faces.len(), 6);
        assert_eq!(brep.loops.len(), 6);
        assert_eq!(brep.coedges.len(), 24);
        let validation = crate::validate::validate(&brep).unwrap();
        assert_eq!(validation.shells.len(), 1);
        assert_eq!(validation.shells[0].characteristic, 2);
        assert_eq!(validation.shells[0].genus, 0);
        let volume = 10.0 * 20.0 * 30.0;
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-12,
            "volume {} area {}",
            validation.mass.volume,
            validation.mass.area
        );
        assert!((validation.mass.area - 2.0 * (200.0 + 300.0 + 600.0)).abs() < 1e-9);
        assert!(validation.mass.centroid.length() < 1e-12);
    }

    #[test]
    fn box_brep_tessellates_to_a_watertight_mesh() {
        let brep = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        let mesh = crate::tessellate::tessellate(&brep, plumb_math::Tol::STANDARD).unwrap();
        assert_eq!(mesh.triangle_count(), 12);
        assert!(mesh.is_watertight());
        assert!((mesh.signed_volume() - 6000.0).abs() < 1e-9);
    }

    #[test]
    fn box_brep_rejects_bad_dimensions() {
        assert!(box_brep(Vec3::new(1.0, -1.0, 1.0)).is_err());
        assert!(box_brep(Vec3::new(1.0, 1.0, f64::INFINITY)).is_err());
    }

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
