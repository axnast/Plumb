//! Analytic primitives, as tessellated meshes and as B-reps.

use std::collections::BTreeMap;

use plumb_geom::{Circle, Cone, Curve, Cylinder, Line, Mesh, Plane, Sphere, Torus};
use plumb_math::{TOL_LEN, Vec3};

use crate::TopoError;
use crate::brep::{Brep, BrepBuilder, EdgeId, FaceId};
use crate::geom::{CurveGeom, SurfaceGeom};

/// Largest supported primitive dimension in millimetres (the Phase 3 gate
/// range is 1e-3…1e7 mm; beyond it, filtered predicates and quadrature lose
/// the headroom the tolerances assume).
const MAX_DIMENSION: f64 = 10_000_000.0;

fn check_dimension(name: &'static str, value: f64) -> Result<(), TopoError> {
    if value.is_finite() && value > 0.0 && value <= MAX_DIMENSION {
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

/// A closed, outward-oriented cylinder around the z-axis, `radius` by
/// `height`, from `z = 0` to `z = height`.
///
/// One seam edge (used twice by the lateral loop), two circular edges shared
/// with the caps, and three faces.
pub fn cylinder_brep(radius: f64, height: f64) -> Result<Brep, TopoError> {
    check_dimension("radius", radius)?;
    check_dimension("height", height)?;
    let cylinder =
        Cylinder::new(Vec3::ZERO, Vec3::Z, radius).ok_or(TopoError::DegenerateSurface)?;
    let bottom_point = cylinder.e1 * radius;
    let top_point = bottom_point + Vec3::Z * height;

    let mut builder = BrepBuilder::new();
    let bottom_vertex = builder.add_vertex(bottom_point, TOL_LEN);
    let top_vertex = builder.add_vertex(top_point, TOL_LEN);
    let bottom_circle = builder.add_curve(CurveGeom::Circle(
        Circle::new(Vec3::ZERO, Vec3::Z, radius).ok_or(TopoError::DegenerateEdge)?,
    ));
    let top_circle = builder.add_curve(CurveGeom::Circle(
        Circle::new(Vec3::new(0.0, 0.0, height), Vec3::Z, radius)
            .ok_or(TopoError::DegenerateEdge)?,
    ));
    let seam_curve = builder.add_curve(CurveGeom::Line(
        Line::new(bottom_point, Vec3::Z).ok_or(TopoError::DegenerateEdge)?,
    ));
    let turn = std::f64::consts::TAU;
    let bottom_edge = builder.add_edge(
        bottom_circle,
        bottom_vertex,
        bottom_vertex,
        0.0,
        turn,
        TOL_LEN,
    );
    let top_edge = builder.add_edge(top_circle, top_vertex, top_vertex, 0.0, turn, TOL_LEN);
    let seam_edge = builder.add_edge(seam_curve, bottom_vertex, top_vertex, 0.0, height, TOL_LEN);

    let lateral_loop = builder.add_loop(&[
        (bottom_edge, true),
        (seam_edge, true),
        (top_edge, false),
        (seam_edge, false),
    ]);
    let bottom_loop = builder.add_loop(&[(bottom_edge, false)]);
    let top_loop = builder.add_loop(&[(top_edge, true)]);

    let lateral_surface = builder.add_surface(SurfaceGeom::Cylinder(cylinder));
    let bottom_surface = builder.add_surface(SurfaceGeom::Plane(
        Plane::from_normal(Vec3::ZERO, -Vec3::Z).ok_or(TopoError::DegenerateSurface)?,
    ));
    let top_surface = builder.add_surface(SurfaceGeom::Plane(
        Plane::from_normal(Vec3::new(0.0, 0.0, height), Vec3::Z)
            .ok_or(TopoError::DegenerateSurface)?,
    ));
    let lateral = builder.add_face(lateral_surface, true, &[lateral_loop], TOL_LEN);
    let bottom = builder.add_face(bottom_surface, true, &[bottom_loop], TOL_LEN);
    let top = builder.add_face(top_surface, true, &[top_loop], TOL_LEN);
    builder.add_shell(&[lateral, bottom, top], true);
    builder.finish()
}
/// A closed, outward-oriented truncated cone (frustum) around the z-axis,
/// from `z = 0` (radius `r1`) to `z = height` (radius `r2`).
///
/// The topology matches the cylinder: two seam vertices, two circular edges
/// shared with the caps, and a seam edge used twice by the lateral loop. When
/// `r1 == r2` it is a cylinder and the cylinder primitive is returned.
pub fn cone_brep(r1: f64, r2: f64, height: f64) -> Result<Brep, TopoError> {
    check_dimension("bottom radius", r1)?;
    check_dimension("top radius", r2)?;
    check_dimension("height", height)?;
    if r1 == r2 {
        return cylinder_brep(r1, height);
    }
    // v measures from the apex along a generatrix, so radius = v cos(h) and
    // the axial distance is v sin(h); h is measured from the radial plane.
    let half_angle = (height / (r1 - r2).abs()).atan();
    let (sin_h, cos_h) = half_angle.sin_cos();
    let small = r1.min(r2);
    let v_small = small / cos_h;
    // The axis points from the small circle to the large one, so v grows with
    // the radius and the (u, v) rectangle is traversed counter-clockwise.
    let axis = if r1 < r2 { Vec3::Z } else { -Vec3::Z };

    let bottom_circle = Circle::new(Vec3::ZERO, Vec3::Z, r1).ok_or(TopoError::DegenerateEdge)?;
    let top_circle =
        Circle::new(Vec3::new(0.0, 0.0, height), Vec3::Z, r2).ok_or(TopoError::DegenerateEdge)?;
    let bottom_point = bottom_circle.eval(0.0);
    let top_point = top_circle.eval(0.0);
    let small_point = if r1 < r2 { bottom_point } else { top_point };
    let apex = Vec3::new(0.0, 0.0, small_point.z) - axis * (v_small * sin_h);
    let cone = Cone::new(apex, axis, half_angle).ok_or(TopoError::DegenerateSurface)?;

    let mut builder = BrepBuilder::new();
    let bottom_vertex = builder.add_vertex(bottom_point, TOL_LEN);
    let top_vertex = builder.add_vertex(top_point, TOL_LEN);
    let bottom_curve = builder.add_curve(CurveGeom::Circle(bottom_circle));
    let top_curve = builder.add_curve(CurveGeom::Circle(top_circle));
    let seam_curve = builder.add_curve(CurveGeom::Line(
        Line::new(bottom_point, top_point - bottom_point).ok_or(TopoError::DegenerateEdge)?,
    ));
    let turn = std::f64::consts::TAU;
    let slant = bottom_point.distance(top_point);
    let bottom_edge = builder.add_edge(
        bottom_curve,
        bottom_vertex,
        bottom_vertex,
        0.0,
        turn,
        TOL_LEN,
    );
    let top_edge = builder.add_edge(top_curve, top_vertex, top_vertex, 0.0, turn, TOL_LEN);
    let seam_edge = builder.add_edge(seam_curve, bottom_vertex, top_vertex, 0.0, slant, TOL_LEN);

    // `sense` is the direction in which the circle's parameter agrees with the
    // cone's u: counter-clockwise around +z for axis +z, clockwise for axis -z.
    let sense = r1 < r2;
    let (small_edge, large_edge) = if r1 < r2 {
        (bottom_edge, top_edge)
    } else {
        (top_edge, bottom_edge)
    };
    let lateral_loop = builder.add_loop(&[
        (small_edge, sense),
        (seam_edge, sense),
        (large_edge, !sense),
        (seam_edge, !sense),
    ]);
    let bottom_loop = builder.add_loop(&[(bottom_edge, false)]);
    let top_loop = builder.add_loop(&[(top_edge, true)]);

    let lateral_surface = builder.add_surface(SurfaceGeom::Cone(cone));
    let bottom_surface = builder.add_surface(SurfaceGeom::Plane(
        Plane::from_normal(Vec3::ZERO, -Vec3::Z).ok_or(TopoError::DegenerateSurface)?,
    ));
    let top_surface = builder.add_surface(SurfaceGeom::Plane(
        Plane::from_normal(Vec3::new(0.0, 0.0, height), Vec3::Z)
            .ok_or(TopoError::DegenerateSurface)?,
    ));
    let lateral = builder.add_face(lateral_surface, true, &[lateral_loop], TOL_LEN);
    let bottom = builder.add_face(bottom_surface, true, &[bottom_loop], TOL_LEN);
    let top = builder.add_face(top_surface, true, &[top_loop], TOL_LEN);
    builder.add_shell(&[lateral, bottom, top], true);
    builder.finish()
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

/// A closed, outward-oriented sphere of the given radius, centred at the
/// origin.
///
/// Eight octant faces meet at the two poles and four equator points: every
/// face is a spherical triangle bounded by three shared circular edges, so no
/// face has a degenerate pole boundary in its loop (the pole is a vertex).
pub fn sphere_brep(radius: f64) -> Result<Brep, TopoError> {
    check_dimension("radius", radius)?;
    let sphere = Sphere::new(Vec3::ZERO, radius).ok_or(TopoError::DegenerateSurface)?;
    let quarter = std::f64::consts::FRAC_PI_2;
    let equator = |index: usize| {
        let angle = quarter * index as f64;
        Vec3::new(angle.cos(), angle.sin(), 0.0) * radius
    };
    let north_pole = Vec3::new(0.0, 0.0, radius);
    let south_pole = Vec3::new(0.0, 0.0, -radius);

    let mut builder = BrepBuilder::new();
    let north = builder.add_vertex(north_pole, TOL_LEN);
    let south = builder.add_vertex(south_pole, TOL_LEN);
    let eq: Vec<_> = (0..4)
        .map(|i| builder.add_vertex(equator(i), TOL_LEN))
        .collect();

    let equator_curve = builder.add_curve(CurveGeom::Circle(Circle {
        center: Vec3::ZERO,
        u_axis: Vec3::X,
        v_axis: Vec3::Y,
        radius,
    }));
    let mut equator_edges = Vec::with_capacity(4);
    let mut north_edges = Vec::with_capacity(4);
    let mut south_edges = Vec::with_capacity(4);
    for index in 0..4 {
        let next = (index + 1) % 4;
        let start = quarter * index as f64;
        equator_edges.push(builder.add_edge(
            equator_curve,
            eq[index],
            eq[next],
            start,
            start + quarter,
            TOL_LEN,
        ));
        let meridian_curve = builder.add_curve(CurveGeom::Circle(Circle {
            center: Vec3::ZERO,
            u_axis: equator(index) / radius,
            v_axis: Vec3::Z,
            radius,
        }));
        north_edges.push(builder.add_edge(meridian_curve, eq[index], north, 0.0, quarter, TOL_LEN));
        south_edges.push(builder.add_edge(
            meridian_curve,
            south,
            eq[index],
            3.0 * quarter,
            2.0 * quarter * 2.0,
            TOL_LEN,
        ));
    }

    let surface = builder.add_surface(SurfaceGeom::Sphere(sphere));
    let mut face_ids = Vec::with_capacity(8);
    for index in 0..4 {
        let next = (index + 1) % 4;
        // Counter-clockwise in (azimuth, latitude) space, like every face.
        let north_loop = builder.add_loop(&[
            (equator_edges[index], true),
            (north_edges[next], true),
            (north_edges[index], false),
        ]);
        let south_loop = builder.add_loop(&[
            (south_edges[index], false),
            (south_edges[next], true),
            (equator_edges[index], false),
        ]);
        face_ids.push(builder.add_face(surface, true, &[north_loop], TOL_LEN));
        face_ids.push(builder.add_face(surface, true, &[south_loop], TOL_LEN));
    }
    builder.add_shell(&face_ids, true);
    builder.finish()
}
/// A closed, outward-oriented torus around the z-axis, centred at the origin,
/// with major radius `major` and tube radius `minor` (`minor < major` is not
/// required; a spindle torus is still a valid solid boundary here).
///
/// One face whose loop traverses the meridian and the major circle twice
/// each, like the cylinder's lateral face in both directions: one vertex, two
/// edges, Euler characteristic `1 - 2 + 1 = 0` (genus one).
pub fn torus_brep(major: f64, minor: f64) -> Result<Brep, TopoError> {
    check_dimension("major radius", major)?;
    check_dimension("minor radius", minor)?;
    let torus =
        Torus::new(Vec3::ZERO, Vec3::Z, major, minor).ok_or(TopoError::DegenerateSurface)?;
    let point = (torus.e1 * (major + minor)) + torus.center;

    let mut builder = BrepBuilder::new();
    let vertex = builder.add_vertex(point, TOL_LEN);
    let major_circle = builder.add_curve(CurveGeom::Circle(Circle {
        center: Vec3::ZERO,
        u_axis: torus.e1,
        v_axis: torus.e2,
        radius: major + minor,
    }));
    let meridian_circle = builder.add_curve(CurveGeom::Circle(Circle {
        center: torus.e1 * major,
        u_axis: torus.e1,
        v_axis: torus.axis,
        radius: minor,
    }));
    let turn = std::f64::consts::TAU;
    let major_edge = builder.add_edge(major_circle, vertex, vertex, 0.0, turn, TOL_LEN);
    let meridian_edge = builder.add_edge(meridian_circle, vertex, vertex, 0.0, turn, TOL_LEN);

    let loop_ = builder.add_loop(&[
        (meridian_edge, true),
        (major_edge, true),
        (meridian_edge, false),
        (major_edge, false),
    ]);
    let surface = builder.add_surface(SurfaceGeom::Torus(torus));
    let face = builder.add_face(surface, true, &[loop_], TOL_LEN);
    builder.add_shell(&[face], true);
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
        assert!(box_brep(Vec3::new(1.0e9, 1.0, 1.0)).is_err());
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

#[cfg(test)]
mod cylinder_tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn cylinder_brep_validates_with_exact_mass() {
        let (radius, height) = (2.0, 5.0);
        let brep = cylinder_brep(radius, height).unwrap();
        assert_eq!(brep.vertices.len(), 2);
        assert_eq!(brep.edges.len(), 3);
        assert_eq!(brep.faces.len(), 3);
        let validation = crate::validate::validate(&brep).unwrap();
        assert_eq!(validation.shells[0].characteristic, 2);
        assert_eq!(validation.shells[0].genus, 0);
        let expected = PI * radius * radius * height;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-12,
            "{} vs {expected}",
            validation.mass.volume
        );
        let area = 2.0 * PI * radius * radius + 2.0 * PI * radius * height;
        assert!(
            (validation.mass.area - area).abs() / area < 1e-12,
            "{} vs {area}",
            validation.mass.area
        );
    }

    #[test]
    fn cylinder_brep_tessellates_watertight() {
        let brep = cylinder_brep(2.0, 5.0).unwrap();
        let tol = plumb_math::Tol::new(1e-4, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = crate::tessellate::tessellate(&brep, tol).unwrap();
        assert!(
            mesh.is_watertight(),
            "{} vertices, {} triangles",
            mesh.vertex_count(),
            mesh.triangle_count()
        );
        let expected = PI * 4.0 * 5.0;
        assert!(
            // Inscribed mesh: the volume deficit is the tessellation error.
            (mesh.signed_volume() - expected).abs() / expected < 1e-3,
            "{} vs {expected}",
            mesh.signed_volume()
        );
    }

    #[test]
    fn cylinder_brep_rejects_bad_dimensions() {
        assert!(cylinder_brep(0.0, 1.0).is_err());
        assert!(cylinder_brep(1.0, f64::NAN).is_err());
    }
}

#[cfg(test)]
mod sphere_torus_tests {
    use super::*;
    use std::f64::consts::PI;

    fn check(brep: &Brep, volume: f64, area: f64) {
        let validation = crate::validate::validate(brep).unwrap();
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-12,
            "{} vs {volume}",
            validation.mass.volume
        );
        assert!(
            (validation.mass.area - area).abs() / area < 1e-12,
            "{} vs {area}",
            validation.mass.area
        );
        let tol = plumb_math::Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = crate::tessellate::tessellate(brep, tol).unwrap();
        assert!(
            mesh.is_watertight(),
            "{} vertices, {} triangles",
            mesh.vertex_count(),
            mesh.triangle_count()
        );
        assert!(mesh.validate().is_ok());
    }

    #[test]
    fn sphere_validates_and_measures_exactly() {
        // The B-rep validates and its mass is exact. Tessellation is
        // asserted in `primitive_tessellation_sweep` below.
        let radius = 2.0;
        let brep = sphere_brep(radius).unwrap();
        assert_eq!(brep.vertices.len(), 6);
        assert_eq!(brep.edges.len(), 12);
        assert_eq!(brep.faces.len(), 8);
        let validation = crate::validate::validate(&brep).unwrap();
        let volume = 4.0 / 3.0 * PI * radius.powi(3);
        let area = 4.0 * PI * radius * radius;
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-12,
            "{} vs {volume}",
            validation.mass.volume
        );
        assert!(
            (validation.mass.area - area).abs() / area < 1e-12,
            "{} vs {area}",
            validation.mass.area
        );
    }

    #[test]
    fn torus_validates_tessellates_and_measures_exactly() {
        let (major, minor) = (3.0, 1.0);
        let brep = torus_brep(major, minor).unwrap();
        assert_eq!(brep.vertices.len(), 1);
        assert_eq!(brep.edges.len(), 2);
        assert_eq!(brep.faces.len(), 1);
        let validation = crate::validate::validate(&brep).unwrap();
        assert_eq!(validation.shells[0].genus, 1);
        check(
            &brep,
            2.0 * PI * PI * major * minor * minor,
            4.0 * PI * PI * major * minor,
        );
    }

    #[test]
    fn torus_structured_grid_volumes() {
        // Both sizes tessellate through the structured-grid path (the
        // torus face loop is a full-period rectangle in (u, v)): watertight,
        // valid, and the mesh signed volume within 1% of analytic at both
        // tolerances. `validate` includes the watertightness check.
        for (major, minor) in [(3.0, 1.0), (25.6, 4.33)] {
            let brep = torus_brep(major, minor).unwrap();
            let exact = 2.0 * PI * PI * major * minor * minor;
            for len in [1e-3_f64, 1e-4] {
                let tol = plumb_math::Tol::new(len, plumb_math::TOL_ANG);
                let mesh = crate::tessellate::tessellate(&brep, tol).unwrap();
                assert!(
                    mesh.validate().is_ok(),
                    "torus R={major} r={minor} tol={len:e}: {:?} ({} triangles)",
                    mesh.validate(),
                    mesh.triangle_count()
                );
                assert!(
                    (mesh.signed_volume() - exact).abs() / exact < 1e-2,
                    "torus R={major} r={minor} tol={len:e}: signed volume {} vs {exact}",
                    mesh.signed_volume()
                );
            }
        }
    }

    #[test]
    fn rotated_cylinder_structured_grid() {
        // The rotated lateral face is still a full-period rectangle in
        // (u, v), so the structured grid produces an axis-aligned-sized
        // watertight mesh with the exact volume.
        let rotation = plumb_math::Quat::from_axis_angle(Vec3::new(0.3, -0.7, 0.64), 1.1);
        let transform = plumb_math::Transform::from_parts(rotation, Vec3::new(5.0, -2.0, 7.0), 1.0);
        let brep = cylinder_brep(2.0, 5.0).unwrap().transformed(transform);
        let tol = plumb_math::Tol::new(1e-3, plumb_math::TOL_ANG);
        let mesh = crate::tessellate::tessellate(&brep, tol).unwrap();
        assert!(
            mesh.triangle_count() < 50_000,
            "{} triangles",
            mesh.triangle_count()
        );
        assert!(mesh.validate().is_ok(), "{:?}", mesh.validate());
        let exact = PI * 4.0 * 5.0;
        assert!(
            (mesh.signed_volume() - exact).abs() / exact < 1e-2,
            "signed volume {} vs {exact}",
            mesh.signed_volume()
        );
    }

    #[test]
    fn rotated_sphere_measures_exactly() {
        // A rotated sphere has faces containing a pole in their interior;
        // the mass boundary integral must still be exact.
        let radius = 3.0;
        let rotation = plumb_math::Quat::from_axis_angle(Vec3::new(0.3, -0.7, 0.64), 1.1);
        let transform = plumb_math::Transform::from_parts(rotation, Vec3::new(5.0, -2.0, 7.0), 1.0);
        let brep = sphere_brep(radius).unwrap().transformed(transform);
        let validation = crate::validate::validate(&brep).unwrap();
        let volume = 4.0 / 3.0 * PI * radius.powi(3);
        let area = 4.0 * PI * radius * radius;
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-9,
            "{} vs {volume}",
            validation.mass.volume
        );
        assert!(
            (validation.mass.area - area).abs() / area < 1e-9,
            "{} vs {area}",
            validation.mass.area
        );
    }

    #[test]
    fn primitive_tessellation_sweep() {
        // Watertightness/validate sweep at the standard test sizes. Assertions
        // record the *current* truth, including the known failures below; when
        // a failure here is fixed this test should fail and be updated.
        fn mesh_at(brep: &Brep, len: f64) -> Mesh {
            // numeric-const: sweep tolerances, exempt in tests like existing ones
            let tol = plumb_math::Tol::new(len, plumb_math::TOL_ANG);
            crate::tessellate::tessellate(brep, tol).unwrap()
        }

        // Box, cylinder, cone: watertight and valid at both tolerances.
        let solid_cases: Vec<(&str, Brep)> = vec![
            ("box", box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap()),
            ("cylinder", cylinder_brep(2.0, 5.0).unwrap()),
            ("cone", cone_brep(1.0, 2.0, 3.0).unwrap()),
        ];
        for (name, brep) in &solid_cases {
            for len in [1e-3_f64, 1e-4] {
                let mesh = mesh_at(brep, len);
                assert!(
                    mesh.is_watertight(),
                    "{name} tol={len:e}: {} vertices, {} triangles",
                    mesh.vertex_count(),
                    mesh.triangle_count()
                );
                assert!(
                    mesh.validate().is_ok(),
                    "{name} tol={len:e}: {:?}",
                    mesh.validate()
                );
            }
        }

        // Sphere (r=2): the octant faces go through the pole-aware
        // structured grid (`sphere_pole_grid`: regular grid to the last
        // latitude row, single shared pole vertex fanned above it, dense
        // boundary samples preserved by a frame strip), so the mesh is
        // watertight and valid at both tolerances with the signed volume
        // within 0.1% of analytic. (Before it, the zip + refiner path
        // was not watertight at either tolerance and `Mesh::validate`
        // failed on a degenerate triangle at the duplicated pole; the
        // 1e-4 case also exploded to ~8M triangles.)
        let sphere = sphere_brep(2.0).unwrap();
        let sphere_volume = 4.0 / 3.0 * PI * 8.0;
        for len in [1e-3_f64, 1e-4] {
            let mesh = mesh_at(&sphere, len);
            assert!(
                mesh.is_watertight(),
                "sphere tol={len:e}: {} vertices, {} triangles",
                mesh.vertex_count(),
                mesh.triangle_count()
            );
            assert!(
                mesh.validate().is_ok(),
                "sphere tol={len:e}: {:?}",
                mesh.validate()
            );
            assert!(
                mesh.triangle_count() < 200_000,
                "sphere tol={len:e}: {} triangles",
                mesh.triangle_count()
            );
            assert!(
                (mesh.signed_volume() - sphere_volume).abs() / sphere_volume < 1e-3,
                "sphere tol={len:e}: signed volume {} vs {sphere_volume}",
                mesh.signed_volume()
            );
        }

        // Torus (R=3, r=1): the structured-grid path (full-period
        // rectangle in both parameters) is watertight and volume-accurate
        // at both tolerances. Before it, the zip + refiner path hit its
        // guard: watertight but ~24% of exact volume at 1e-3, and
        // non-watertight with collapsed volume at 1e-4.
        let torus = torus_brep(3.0, 1.0).unwrap();
        let torus_volume = 2.0 * PI * PI * 3.0;
        for len in [1e-3_f64, 1e-4] {
            let mesh = mesh_at(&torus, len);
            assert!(
                mesh.is_watertight(),
                "torus tol={len:e}: {} vertices, {} triangles",
                mesh.vertex_count(),
                mesh.triangle_count()
            );
            assert!(
                mesh.validate().is_ok(),
                "torus tol={len:e}: {:?}",
                mesh.validate()
            );
            assert!(
                (mesh.signed_volume() - torus_volume).abs() / torus_volume < 1e-2,
                "torus tol={len:e}: signed volume {} vs {torus_volume}",
                mesh.signed_volume()
            );
        }

        // Rotated cases. B-rep validate and exact mass must hold for
        // both. The rotated sphere is tessellated at both tolerances
        // (the pole-aware grid keeps it fast; the old refiner path at
        // 1e-4 alone measured ~46 s), the rotated cylinder at 1e-3 only.
        let rotation = plumb_math::Quat::from_axis_angle(Vec3::new(0.3, -0.7, 0.64), 1.1);
        let transform = plumb_math::Transform::from_parts(rotation, Vec3::new(5.0, -2.0, 7.0), 1.0);

        // Rotated sphere (r=3): mass exact (faces contain a pole in their
        // interior), and tessellation through `sphere_pole_grid` is
        // watertight and valid at both tolerances with the signed volume
        // within 0.1% of analytic.
        let rotated_sphere = sphere_brep(3.0).unwrap().transformed(transform);
        let validation = crate::validate::validate(&rotated_sphere).unwrap();
        let volume = 4.0 / 3.0 * PI * 27.0;
        let area = 4.0 * PI * 9.0;
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-9,
            "{} vs {volume}",
            validation.mass.volume
        );
        assert!(
            (validation.mass.area - area).abs() / area < 1e-9,
            "{} vs {area}",
            validation.mass.area
        );
        for len in [1e-3_f64, 1e-4] {
            let mesh = mesh_at(&rotated_sphere, len);
            assert!(
                mesh.is_watertight(),
                "rotated sphere tol={len:e}: {} vertices, {} triangles",
                mesh.vertex_count(),
                mesh.triangle_count()
            );
            assert!(
                mesh.validate().is_ok(),
                "rotated sphere tol={len:e}: {:?}",
                mesh.validate()
            );
            assert!(
                (mesh.signed_volume() - volume).abs() / volume < 1e-3,
                "rotated sphere tol={len:e}: signed volume {} vs {volume}",
                mesh.signed_volume()
            );
        }

        // Rotated cylinder (r=2, h=5): mass exact. The structured-grid
        // path keeps the mesh at axis-aligned size (~1k triangles) with
        // the exact volume; the zip + refiner path exploded to ~1M
        // triangles with volume ~45.6 vs exact ~62.8.
        let rotated_cylinder = cylinder_brep(2.0, 5.0).unwrap().transformed(transform);
        let validation = crate::validate::validate(&rotated_cylinder).unwrap();
        let volume = PI * 4.0 * 5.0;
        let area = 2.0 * PI * 4.0 + 2.0 * PI * 2.0 * 5.0;
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-9,
            "{} vs {volume}",
            validation.mass.volume
        );
        assert!(
            (validation.mass.area - area).abs() / area < 1e-9,
            "{} vs {area}",
            validation.mass.area
        );
        let mesh = mesh_at(&rotated_cylinder, 1e-3);
        assert!(
            mesh.is_watertight(),
            "rotated cylinder tol=1e-3: {} vertices, {} triangles",
            mesh.vertex_count(),
            mesh.triangle_count()
        );
        assert!(
            mesh.validate().is_ok(),
            "rotated cylinder tol=1e-3: {:?}",
            mesh.validate()
        );
        assert!(
            mesh.triangle_count() < 50_000,
            "rotated cylinder tol=1e-3: {} triangles",
            mesh.triangle_count()
        );
        assert!(
            (mesh.signed_volume() - volume).abs() / volume < 1e-2,
            "rotated cylinder tol=1e-3: signed volume {} vs {volume}",
            mesh.signed_volume()
        );
    }

    #[test]
    fn sphere_and_torus_reject_bad_dimensions() {
        assert!(sphere_brep(0.0).is_err());
        assert!(sphere_brep(f64::NAN).is_err());
        assert!(torus_brep(0.0, 1.0).is_err());
        assert!(torus_brep(2.0, -1.0).is_err());
    }
}

#[cfg(test)]
mod cone_tests {
    use super::*;
    use std::f64::consts::PI;

    fn frustum(r1: f64, r2: f64, height: f64) -> (f64, f64) {
        let brep = cone_brep(r1, r2, height).unwrap();
        let validation = crate::validate::validate(&brep).unwrap();
        let volume = PI * height / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
        let slant = (height * height + (r1 - r2) * (r1 - r2)).sqrt();
        let area = PI * (r1 + r2) * slant + PI * r1 * r1 + PI * r2 * r2;
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-12,
            "{} vs {volume}",
            validation.mass.volume
        );
        assert!(
            (validation.mass.area - area).abs() / area < 1e-12,
            "{} vs {area}",
            validation.mass.area
        );
        assert_eq!(brep.faces.len(), 3);
        (volume, area)
    }

    #[test]
    fn widening_frustum_validates_with_exact_mass() {
        frustum(1.0, 2.0, 3.0);
    }

    #[test]
    fn narrowing_frustum_validates_with_exact_mass() {
        frustum(2.5, 0.7, 4.0);
    }

    #[test]
    fn equal_radii_is_a_cylinder() {
        let brep = cone_brep(1.5, 1.5, 2.0).unwrap();
        assert_eq!(brep.faces.len(), 3);
        crate::validate::validate(&brep).unwrap();
    }

    #[test]
    fn frustum_tessellates_watertight() {
        for (r1, r2) in [(1.0, 2.0), (2.0, 1.0)] {
            let brep = cone_brep(r1, r2, 3.0).unwrap();
            let tol = plumb_math::Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
            let mesh = crate::tessellate::tessellate(&brep, tol).unwrap();
            assert!(
                mesh.is_watertight(),
                "r1={r1} r2={r2}: {} vertices, {} triangles",
                mesh.vertex_count(),
                mesh.triangle_count()
            );
            assert!(mesh.validate().is_ok());
            let expected = PI * 3.0 / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
            assert!(
                (mesh.signed_volume() - expected).abs() / expected < 1e-2,
                "{} vs {expected}",
                mesh.signed_volume()
            );
        }
    }

    #[test]
    fn frustum_rejects_bad_dimensions() {
        assert!(cone_brep(0.0, 1.0, 1.0).is_err());
        assert!(cone_brep(1.0, f64::NAN, 1.0).is_err());
        assert!(cone_brep(1.0, 1.0, -1.0).is_err());
    }
}

#[cfg(test)]
mod mesh_volume_accuracy_tests {
    use super::*;
    use std::f64::consts::PI;

    fn rel_err(mesh: &Mesh, exact: f64) -> f64 {
        (mesh.signed_volume() - exact).abs() / exact
    }

    fn mesh_at(brep: &Brep, len: f64) -> Mesh {
        // numeric-const: sweep tolerances, exempt in tests like existing ones
        let tol = plumb_math::Tol::new(len, plumb_math::TOL_ANG);
        crate::tessellate::tessellate(brep, tol).unwrap()
    }

    #[test]
    fn mesh_signed_volume_matches_analytic_within_one_percent() {
        // Phase 9 audit (release probe, r=2 sphere / R=3,r=1 torus etc.):
        // every non-sphere primitive below is watertight, validates, and
        // lands far inside the 1% gate at both tolerances; the worst
        // observed is the torus at 1e-3 (rel. err 0.17%). The sphere is
        // the known pole exception, asserted separately below.
        let rotation = plumb_math::Quat::from_axis_angle(Vec3::new(0.3, -0.7, 0.64), 1.1);
        let transform = plumb_math::Transform::from_parts(rotation, Vec3::new(5.0, -2.0, 7.0), 1.0);
        let cone_narrow = PI * 4.0 / 3.0 * (2.5 * 2.5 + 2.5 * 0.7 + 0.7 * 0.7);
        let mut cases: Vec<(String, Brep, f64)> = vec![
            (
                "box".to_string(),
                box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap(),
                6000.0,
            ),
            (
                "cylinder".to_string(),
                cylinder_brep(2.0, 5.0).unwrap(),
                PI * 4.0 * 5.0,
            ),
            (
                "cone-wide".to_string(),
                cone_brep(1.0, 2.0, 3.0).unwrap(),
                PI * 7.0,
            ),
            (
                "cone-narrow".to_string(),
                cone_brep(2.5, 0.7, 4.0).unwrap(),
                cone_narrow,
            ),
            (
                "torus".to_string(),
                torus_brep(3.0, 1.0).unwrap(),
                2.0 * PI * PI * 3.0,
            ),
        ];
        let rotated: Vec<(String, Brep, f64)> = cases
            .iter()
            .map(|(name, brep, exact)| {
                (
                    format!("rotated-{name}"),
                    brep.clone().transformed(transform),
                    *exact,
                )
            })
            .collect();
        cases.extend(rotated);

        for (name, brep, exact) in &cases {
            for len in [1e-3_f64, 1e-4] {
                let mesh = mesh_at(brep, len);
                assert!(
                    mesh.is_watertight(),
                    "{name} tol={len:e}: {} vertices, {} triangles",
                    mesh.vertex_count(),
                    mesh.triangle_count()
                );
                assert!(
                    mesh.validate().is_ok(),
                    "{name} tol={len:e}: {:?}",
                    mesh.validate()
                );
                assert!(
                    rel_err(&mesh, *exact) < 1e-2,
                    "{name} tol={len:e}: signed volume {} vs {exact} ({} triangles)",
                    mesh.signed_volume(),
                    mesh.triangle_count()
                );
            }
        }
    }

    #[test]
    fn sphere_mesh_signed_volume_within_one_percent_at_the_poles() {
        // Sphere octant faces now take the structured pole grid (see
        // `primitive_tessellation_sweep`): watertight, valid, and volume
        // within 1% at both tolerances. Measured (release): r=2 at 1e-3
        // 20k triangles, rel. err 9.1e-4; at 1e-4 193k, 9.7e-5.
        let sphere = sphere_brep(2.0).unwrap();
        let exact = 4.0 / 3.0 * PI * 8.0;
        for len in [1e-3, 1e-4] {
            let mesh = mesh_at(&sphere, len);
            assert!(
                mesh.is_watertight(),
                "sphere tol={len:e} not watertight ({} triangles)",
                mesh.triangle_count()
            );
            assert!(
                mesh.validate().is_ok(),
                "sphere tol={len:e} does not validate"
            );
            assert!(
                rel_err(&mesh, exact) < 1e-2,
                "sphere tol={len:e}: signed volume {} vs {exact} outside 1%",
                mesh.signed_volume()
            );
        }

        // Rotated sphere r=3 (same transform as the sweep).
        let rotation = plumb_math::Quat::from_axis_angle(Vec3::new(0.3, -0.7, 0.64), 1.1);
        let transform = plumb_math::Transform::from_parts(rotation, Vec3::new(5.0, -2.0, 7.0), 1.0);
        let rotated_sphere = sphere_brep(3.0).unwrap().transformed(transform);
        let exact = 4.0 / 3.0 * PI * 27.0;
        let mesh = mesh_at(&rotated_sphere, 1e-3);
        assert!(
            mesh.is_watertight(),
            "rotated sphere tol=1e-3 not watertight ({} triangles)",
            mesh.triangle_count()
        );
        assert!(
            mesh.validate().is_ok(),
            "rotated sphere tol=1e-3 does not validate"
        );
        assert!(
            rel_err(&mesh, exact) < 1e-2,
            "rotated sphere tol=1e-3: signed volume {} vs {exact} outside 1%",
            mesh.signed_volume()
        );
    }
}
