//! Point classification against a solid: inside, outside or on the boundary.
//!
//! This is the classification half of the boolean pipeline: after the
//! intersection curves split a face, each piece is kept or discarded by
//! classifying a point of it against the other solid.
//!
//! The ray-casting parity test uses a fixed, well-conditioned direction and
//! the exact `orient2d` predicate for the in-polygon tests. A hit that lands
//! within tolerance of a polygon edge is reported as [`LocateError::Ambiguous`]
//! instead of guessed; the caller retries with the next direction.

use std::fmt;

use plumb_geom::{Curve, Mesh, Surface};
use plumb_math::{Sign, TOL_ANG, Tol, Vec2, Vec3, orient2d};

use crate::brep::{Brep, FaceId};
use crate::tessellate::tessellate;

/// Where a point lies relative to a solid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointLocation {
    Inside,
    Outside,
    OnBoundary,
}

/// Why a point could not be classified.
#[derive(Clone, Debug, PartialEq)]
pub enum LocateError {
    DanglingReference,
    NonPlanarFace {
        face: FaceId,
    },
    OpenLoop,
    /// A curved solid could not be tessellated for the parity test.
    Tessellation,
    /// The ray grazed a boundary; retry with another direction.
    Ambiguous,
}

impl fmt::Display for LocateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingReference => write!(f, "dangling B-rep reference"),
            Self::NonPlanarFace { face } => write!(f, "face {} is not planar", face.0),
            Self::OpenLoop => write!(f, "a face loop is not closed"),
            Self::Tessellation => write!(f, "a curved solid could not be tessellated"),
            Self::Ambiguous => write!(f, "the test ray grazes the boundary"),
        }
    }
}

impl std::error::Error for LocateError {}

/// Deterministic, well-conditioned ray directions tried in order.
const DIRECTIONS: [Vec3; 4] = [
    Vec3::new(1.0, 0.371_390_7, 0.694_214_3),
    Vec3::new(-0.212_473_9, 1.0, 0.438_291_7),
    Vec3::new(0.512_819_3, -0.318_465_5, 1.0),
    Vec3::new(1.0, 1.0, -0.713_514_9),
];

/// Locate `point` against a closed, planar-faced solid.
///
/// # Errors
///
/// Returns [`LocateError`] for dangling references, non-planar faces, open
/// loops, or when every ray direction is ambiguous.
pub fn locate_point(brep: &Brep, point: Vec3, tol: Tol) -> Result<PointLocation, LocateError> {
    // Planar solids use the exact polygon test; curved solids are tessellated
    // (watertight by construction) and tested against their triangles.
    let planar = brep.faces.iter().all(|face| {
        brep.surface(face.surface)
            .is_some_and(|surface| surface.as_plane().is_some())
    });
    if planar {
        let faces = planar_face_polygons(brep)?;
        for (_, _, polygon) in &faces {
            if point_in_polygon_on_plane(point, polygon, tol) {
                return Ok(PointLocation::OnBoundary);
            }
        }
        for direction in DIRECTIONS {
            let mut crossings = 0_usize;
            let mut ambiguous = false;
            for (origin, normal, polygon) in &faces {
                let denominator = direction.dot(*normal);
                if denominator == 0.0 {
                    continue;
                }
                let t = (*origin - point).dot(*normal) / denominator;
                if t <= 0.0 {
                    continue;
                }
                let hit = point + direction * t;
                match polygon_locate(hit, polygon, *normal, tol) {
                    PolygonLocation::Inside => crossings += 1,
                    PolygonLocation::Boundary => {
                        ambiguous = true;
                        break;
                    }
                    PolygonLocation::Outside => {}
                }
            }
            if !ambiguous {
                return Ok(if crossings % 2 == 1 {
                    PointLocation::Inside
                } else {
                    PointLocation::Outside
                });
            }
        }
        return Err(LocateError::Ambiguous);
    }

    PreparedSolid::new(brep, tol)?.locate(point)
}

/// A curved solid prepared for repeated classification.
///
/// Plane, cylinder, cone and sphere faces are classified analytically: the
/// test ray is intersected with each face's exact surface in closed form and
/// the hit is tested against the face's loops in parameter space. Solids
/// containing torus faces (whose ray intersection is quartic) fall back to
/// ray casting against their tessellation.
#[derive(Debug)]
pub struct PreparedSolid {
    faces: Vec<PreparedFace>,
    mesh: Option<Mesh>,
    tol: Tol,
}

#[derive(Debug)]
struct PreparedFace {
    surface: crate::geom::SurfaceGeom,
    /// Loop polygons in parameter space (outer first, then holes) and the
    /// matching 3D loop polylines for boundary proximity tests.
    loops_uv: Vec<Vec<Vec2>>,
    loops_xyz: Vec<Vec<Vec3>>,
}

impl PreparedSolid {
    /// Prepare `brep` for classification.
    ///
    /// # Errors
    ///
    /// Returns [`LocateError::Tessellation`] when a torus-containing solid
    /// cannot be tessellated, [`LocateError::DanglingReference`] for broken
    /// references, or [`LocateError::OpenLoop`] for open loops.
    pub fn new(brep: &Brep, tol: Tol) -> Result<Self, LocateError> {
        let mut cache: std::collections::BTreeMap<crate::brep::EdgeId, Vec<Vec3>> =
            std::collections::BTreeMap::new();
        let mut faces = Vec::with_capacity(brep.faces.len());
        let mut has_torus = false;
        for face in &brep.faces {
            let surface = *brep
                .surface(face.surface)
                .ok_or(LocateError::DanglingReference)?;
            if matches!(surface, crate::geom::SurfaceGeom::Torus(_)) {
                has_torus = true;
            }
            if face.loops.is_empty() {
                return Err(LocateError::OpenLoop);
            }
            let mut loops_uv = Vec::with_capacity(face.loops.len());
            let mut loops_xyz = Vec::with_capacity(face.loops.len());
            for &loop_id in &face.loops {
                let (points, uv) =
                    crate::tessellate::loop_samples(brep, loop_id, &surface, tol, &mut cache)
                        .map_err(|_| LocateError::Tessellation)?;
                loops_xyz.push(points);
                loops_uv.push(uv);
            }
            faces.push(PreparedFace {
                surface,
                loops_uv,
                loops_xyz,
            });
        }
        let mesh = if has_torus {
            let mut mesh_tol = tessellation_tolerance(brep, tol);
            let mut built = None;
            for _ in 0..3 {
                if let Ok(mesh) = tessellate(brep, mesh_tol) {
                    built = Some(mesh);
                    break;
                }
                mesh_tol = Tol::new(mesh_tol.len * 10.0, mesh_tol.ang);
            }
            Some(built.ok_or(LocateError::Tessellation)?)
        } else {
            None
        };
        Ok(Self { faces, mesh, tol })
    }

    /// Locate `point` against the prepared solid.
    ///
    /// # Errors
    ///
    /// Returns [`LocateError::Ambiguous`] when every ray direction grazes the
    /// boundary.
    pub fn locate(&self, point: Vec3) -> Result<PointLocation, LocateError> {
        if let Some(mesh) = &self.mesh {
            return self.locate_mesh(mesh, point);
        }
        let tol = self.tol;
        if self.touches(point, tol) {
            return Ok(PointLocation::OnBoundary);
        }
        let (mut inside_votes, mut outside_votes) = (0_usize, 0_usize);
        for direction in DIRECTIONS {
            match self.crossings(point, direction, tol) {
                CrossingCount::Ambiguous => {}
                CrossingCount::Count(crossings) => {
                    if crossings % 2 == 1 {
                        inside_votes += 1;
                    } else {
                        outside_votes += 1;
                    }
                    if inside_votes >= 2 && outside_votes == 0 {
                        return Ok(PointLocation::Inside);
                    }
                    if outside_votes >= 2 && inside_votes == 0 {
                        return Ok(PointLocation::Outside);
                    }
                }
            }
        }
        if inside_votes > outside_votes {
            Ok(PointLocation::Inside)
        } else if outside_votes > inside_votes {
            Ok(PointLocation::Outside)
        } else {
            Err(LocateError::Ambiguous)
        }
    }

    fn touches(&self, point: Vec3, tol: Tol) -> bool {
        for face in &self.faces {
            let (raw_uv, distance) = face.surface.closest_point(point);
            if distance <= tol.len {
                for shifted in period_shifts(raw_uv, face.surface.periods()) {
                    if face_locate(shifted, &face.loops_uv, tol) != PolygonLocation::Outside {
                        return true;
                    }
                }
            }
            // Proximity to a loop edge in 3D (covers boundary points whose
            // closest surface parameter falls outside the trim).
            for loop_xyz in &face.loops_xyz {
                for window in loop_xyz.windows(2) {
                    if point_segment_distance(point, window[0], window[1]) <= tol.len {
                        return true;
                    }
                }
                if loop_xyz.len() > 1 {
                    let last = loop_xyz[loop_xyz.len() - 1];
                    if point_segment_distance(point, last, loop_xyz[0]) <= tol.len {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn crossings(&self, point: Vec3, direction: Vec3, tol: Tol) -> CrossingCount {
        use plumb_geom::{IntersectionSet, Line};
        let Some(line) = Line::new(point, direction) else {
            return CrossingCount::Ambiguous;
        };
        let mut crossings = 0_usize;
        for face in &self.faces {
            let hits: Vec<Vec3> = match &face.surface {
                crate::geom::SurfaceGeom::Plane(surface) => {
                    match plumb_geom::line_plane(&line, surface) {
                        IntersectionSet::Point(p) => vec![p],
                        IntersectionSet::Empty => Vec::new(),
                        _ => return CrossingCount::Ambiguous,
                    }
                }
                crate::geom::SurfaceGeom::Cylinder(surface) => {
                    match plumb_geom::line_cylinder(&line, surface) {
                        IntersectionSet::Point(p) => vec![p],
                        IntersectionSet::Points(points) => points,
                        IntersectionSet::Empty => Vec::new(),
                        _ => return CrossingCount::Ambiguous,
                    }
                }
                crate::geom::SurfaceGeom::Cone(surface) => {
                    match plumb_geom::line_cone(&line, surface) {
                        IntersectionSet::Point(p) => vec![p],
                        IntersectionSet::Points(points) => points,
                        IntersectionSet::Empty => Vec::new(),
                        _ => return CrossingCount::Ambiguous,
                    }
                }
                crate::geom::SurfaceGeom::Sphere(surface) => {
                    match plumb_geom::line_sphere(&line, surface) {
                        IntersectionSet::Point(p) => vec![p],
                        IntersectionSet::Points(points) => points,
                        IntersectionSet::Empty => Vec::new(),
                        _ => return CrossingCount::Ambiguous,
                    }
                }
                crate::geom::SurfaceGeom::Torus(_) => {
                    return CrossingCount::Ambiguous;
                }
            };
            for hit in hits {
                if (hit - point).dot(direction) <= 0.0 {
                    continue;
                }
                let raw_uv = face
                    .surface
                    .invert(hit)
                    .unwrap_or_else(|| face.surface.closest_point(hit).0);
                let mut counted = false;
                for shifted in period_shifts(raw_uv, face.surface.periods()) {
                    match face_locate(shifted, &face.loops_uv, tol) {
                        PolygonLocation::Inside => {
                            crossings += 1;
                            counted = true;
                            break;
                        }
                        PolygonLocation::Boundary => return CrossingCount::Ambiguous,
                        PolygonLocation::Outside => {}
                    }
                }
                let _ = counted;
            }
        }
        CrossingCount::Count(crossings)
    }

    fn locate_mesh(&self, mesh: &Mesh, point: Vec3) -> Result<PointLocation, LocateError> {
        let tol = self.tol;
        if mesh_touches(mesh, point, tol) {
            return Ok(PointLocation::OnBoundary);
        }
        let (mut inside_votes, mut outside_votes) = (0_usize, 0_usize);
        for direction in DIRECTIONS {
            let mut crossings = 0_usize;
            let mut ambiguous = false;
            for triangle in mesh_triangles(mesh) {
                match triangle_ray(triangle, point, direction, tol) {
                    TriangleHit::Crossing => crossings += 1,
                    TriangleHit::Boundary => {
                        ambiguous = true;
                        break;
                    }
                    TriangleHit::Miss => {}
                }
            }
            if ambiguous {
                continue;
            }
            if crossings % 2 == 1 {
                inside_votes += 1;
            } else {
                outside_votes += 1;
            }
            if inside_votes >= 2 && outside_votes == 0 {
                return Ok(PointLocation::Inside);
            }
            if outside_votes >= 2 && inside_votes == 0 {
                return Ok(PointLocation::Outside);
            }
        }
        if inside_votes > outside_votes {
            Ok(PointLocation::Inside)
        } else if outside_votes > inside_votes {
            Ok(PointLocation::Outside)
        } else {
            Err(LocateError::Ambiguous)
        }
    }
}

enum CrossingCount {
    Count(usize),
    Ambiguous,
}

/// Locate a parameter point against a face's loops (outer, then holes).
fn face_locate(point: Vec2, loops_uv: &[Vec<Vec2>], tol: Tol) -> PolygonLocation {
    let mut result = PolygonLocation::Outside;
    for (index, loop_uv) in loops_uv.iter().enumerate() {
        match locate_2d(point, loop_uv, tol) {
            PolygonLocation::Inside => {
                if index == 0 {
                    result = PolygonLocation::Inside;
                } else {
                    return PolygonLocation::Outside;
                }
            }
            PolygonLocation::Boundary => return PolygonLocation::Boundary,
            PolygonLocation::Outside => {}
        }
    }
    result
}

/// The period copies of `uv` nearest the origin copy (the point itself first).
fn period_shifts(uv: Vec2, periods: (Option<f64>, Option<f64>)) -> Vec<Vec2> {
    let xs: Vec<f64> = match periods.0 {
        Some(period) => vec![0.0, period, -period],
        None => vec![0.0],
    };
    let ys: Vec<f64> = match periods.1 {
        Some(period) => vec![0.0, period, -period],
        None => vec![0.0],
    };
    let mut out = Vec::with_capacity(xs.len() * ys.len());
    for &dx in &xs {
        for &dy in &ys {
            out.push(uv + Vec2::new(dx, dy));
        }
    }
    out
}

fn point_segment_distance(point: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let length2 = ab.length_squared();
    let t = if length2 == 0.0 {
        0.0
    } else {
        ((point - a).dot(ab) / length2).clamp(0.0, 1.0)
    };
    point.distance(a + ab * t)
}

/// Classification does not need the model tolerance: a mesh error relative to
/// the solid's size keeps the tessellation small while the parity test stays
/// far from the boundary.
fn tessellation_tolerance(brep: &Brep, tol: Tol) -> Tol {
    // Bounds from vertices plus curve/surface bounds: a torus has a single
    // vertex, so vertices alone would give a zero diagonal and tessellate at
    // model tolerance (effectively forever).
    let mut bounds: Option<plumb_math::Aabb> = None;
    let include = |bounds: &mut Option<plumb_math::Aabb>, point: Vec3| match bounds {
        Some(existing) => {
            existing.min = existing.min.min(point);
            existing.max = existing.max.max(point);
        }
        None => {
            *bounds = Some(plumb_math::Aabb::new(point, point));
        }
    };
    for vertex in &brep.vertices {
        include(&mut bounds, vertex.point);
    }
    for curve in &brep.curves {
        if let Some(bb) = curve.bounds() {
            include(&mut bounds, bb.min);
            include(&mut bounds, bb.max);
        }
    }
    for surface in &brep.surfaces {
        if let Some(bb) = surface.bounds() {
            include(&mut bounds, bb.min);
            include(&mut bounds, bb.max);
        }
    }
    let diagonal = bounds.map_or(0.0, |bb| bb.min.distance(bb.max));
    Tol::new(tol.len.max(diagonal * 1e-4), TOL_ANG) // numeric-const: relative mesh tolerance
}

fn mesh_triangles(mesh: &Mesh) -> impl Iterator<Item = [Vec3; 3]> + '_ {
    mesh.indices.iter().map(move |triangle| {
        [
            mesh.positions[triangle[0] as usize],
            mesh.positions[triangle[1] as usize],
            mesh.positions[triangle[2] as usize],
        ]
    })
}

/// Barycentric coordinates of `point` on the triangle's plane, or `None` when
/// the point is not on the plane.
fn barycentric(point: Vec3, triangle: [Vec3; 3], tol: f64) -> Option<[f64; 3]> {
    let [a, b, c] = triangle;
    let normal = (b - a).cross(c - a);
    let area2 = normal.length_squared();
    if area2 == 0.0 {
        return None;
    }
    if (point - a).dot(normal).abs() > tol * normal.length() {
        return None;
    }
    let u = (b - point).cross(c - point).dot(normal) / area2;
    let v = (c - point).cross(a - point).dot(normal) / area2;
    let w = 1.0 - u - v;
    Some([u, v, w])
}

fn edge_scale(triangle: [Vec3; 3]) -> f64 {
    let [a, b, c] = triangle;
    a.distance(b).max(b.distance(c)).max(c.distance(a))
}

fn mesh_touches(mesh: &Mesh, point: Vec3, tol: Tol) -> bool {
    mesh_triangles(mesh).any(|triangle| {
        barycentric(point, triangle, tol.len).is_some_and(|coords| {
            let scale = edge_scale(triangle);
            coords.iter().all(|&value| value * scale >= -tol.len)
        })
    })
}

enum TriangleHit {
    Crossing,
    Boundary,
    Miss,
}

fn triangle_ray(triangle: [Vec3; 3], origin: Vec3, direction: Vec3, tol: Tol) -> TriangleHit {
    let [a, b, c] = triangle;
    let normal = (b - a).cross(c - a);
    let denominator = direction.dot(normal);
    if denominator == 0.0 {
        return TriangleHit::Miss;
    }
    let t = (a - origin).dot(normal) / denominator;
    if t <= 0.0 {
        return TriangleHit::Miss;
    }
    let hit = origin + direction * t;
    let Some(coords) = barycentric(hit, triangle, tol.len) else {
        return TriangleHit::Miss;
    };
    let scale = edge_scale(triangle);
    if coords.iter().any(|&value| value * scale < -tol.len) {
        return TriangleHit::Miss;
    }
    // Near an edge the hit is unreliable: retry with another direction.
    if coords.iter().any(|&value| value * scale <= tol.len) {
        return TriangleHit::Boundary;
    }
    TriangleHit::Crossing
}

/// One face: a plane point, its normal and the outer loop in 3D.
fn planar_face_polygons(brep: &Brep) -> Result<Vec<(Vec3, Vec3, Vec<Vec3>)>, LocateError> {
    let mut faces = Vec::with_capacity(brep.faces.len());
    for (index, face) in brep.faces.iter().enumerate() {
        let surface = brep
            .surface(face.surface)
            .ok_or(LocateError::DanglingReference)?;
        let Some(plane) = surface.as_plane() else {
            return Err(LocateError::NonPlanarFace {
                face: FaceId(index as u32),
            });
        };
        let normal = if face.same_sense {
            plane.normal()
        } else {
            -plane.normal()
        };
        let loop_ = brep
            .loop_(*face.loops.first().ok_or(LocateError::OpenLoop)?)
            .ok_or(LocateError::DanglingReference)?;
        let mut polygon = Vec::with_capacity(loop_.coedges.len() + 1);
        for &coedge_id in &loop_.coedges {
            let coedge = brep
                .coedge(coedge_id)
                .ok_or(LocateError::DanglingReference)?;
            let edge = brep
                .edge(coedge.edge)
                .ok_or(LocateError::DanglingReference)?;
            let curve = brep
                .curve(edge.curve)
                .ok_or(LocateError::DanglingReference)?;
            let (start, end) = if coedge.sense {
                (edge.t0, edge.t1)
            } else {
                (edge.t1, edge.t0)
            };
            if polygon.is_empty() {
                polygon.push(curve.eval(start));
            }
            polygon.push(curve.eval(end));
        }
        if polygon.len() > 1 && polygon[0].distance(polygon[polygon.len() - 1]) == 0.0 {
            polygon.pop();
        }
        faces.push((plane.origin, normal, polygon));
    }
    Ok(faces)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PolygonLocation {
    Inside,
    Outside,
    Boundary,
}

/// Locate a point already known to be (approximately) on the face's plane.
fn polygon_locate(point: Vec3, polygon: &[Vec3], normal: Vec3, tol: Tol) -> PolygonLocation {
    let Some(reference) = plumb_geom::Plane::from_normal(polygon[0], normal) else {
        return PolygonLocation::Boundary;
    };
    let uv: Vec<Vec2> = polygon
        .iter()
        .map(|&p| {
            reference
                .invert(p)
                .unwrap_or_else(|| reference.closest_point(p).0)
        })
        .collect();
    locate_2d(reference.invert(point).unwrap_or(Vec2::ZERO), &uv, tol)
}

fn locate_2d(point: Vec2, polygon: &[Vec2], tol: Tol) -> PolygonLocation {
    let mut inside = false;
    let n = polygon.len();
    for index in 0..n {
        let a = polygon[index];
        let b = polygon[(index + 1) % n];
        let side = orient2d(a, b, point);
        let crosses = (a.y > point.y) != (b.y > point.y);
        if crosses {
            match side {
                Sign::Zero => return PolygonLocation::Boundary,
                Sign::Positive if b.y > a.y => inside = !inside,
                Sign::Negative if b.y < a.y => inside = !inside,
                _ => {}
            }
        } else if side == Sign::Zero
            && point.distance(a.min(b)) <= tol.len
            && point.distance(a.max(b)) <= tol.len
        {
            return PolygonLocation::Boundary;
        }
    }
    if inside {
        PolygonLocation::Inside
    } else {
        PolygonLocation::Outside
    }
}

/// Whether `point` is within tolerance of the polygon's plane and inside it.
fn point_in_polygon_on_plane(point: Vec3, polygon: &[Vec3], tol: Tol) -> bool {
    // Any three non-collinear points define the plane exactly enough for this.
    let Some(a) = polygon.first().copied() else {
        return false;
    };
    let Some(b) = polygon.iter().find(|&&p| p.distance(a) > 0.0).copied() else {
        return false;
    };
    let Some(c) = polygon
        .iter()
        .find(|&&p| (b - a).cross(p - a).length_squared() > 0.0)
        .copied()
    else {
        return false;
    };
    let normal = (b - a).cross(c - a).normalized().unwrap_or(Vec3::Z);
    if (point - a).dot(normal).abs() > tol.len {
        return false;
    }
    matches!(
        polygon_locate(point, polygon, normal, tol),
        PolygonLocation::Inside | PolygonLocation::Boundary
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::box_brep;
    use plumb_math::Quat;

    fn unit_box() -> Brep {
        box_brep(Vec3::splat(2.0)).expect("valid box")
    }

    #[test]
    fn box_locations() {
        let brep = unit_box();
        assert_eq!(
            locate_point(&brep, Vec3::ZERO, Tol::STANDARD).unwrap(),
            PointLocation::Inside
        );
        assert_eq!(
            locate_point(&brep, Vec3::new(5.0, 0.0, 0.0), Tol::STANDARD).unwrap(),
            PointLocation::Outside
        );
        assert_eq!(
            locate_point(&brep, Vec3::new(1.0, 0.0, 0.0), Tol::STANDARD).unwrap(),
            PointLocation::OnBoundary
        );
        assert_eq!(
            locate_point(&brep, Vec3::new(0.5, 0.5, 0.999_999), Tol::STANDARD).unwrap(),
            PointLocation::Inside
        );
    }

    #[test]
    fn rotated_box_locations() {
        let rotation = Quat::from_axis_angle(Vec3::new(0.2, 0.4, 0.7), 0.8);
        let transform = plumb_math::Transform::from_parts(rotation, Vec3::new(3.0, -1.0, 2.0), 1.0);
        let brep = unit_box().transformed(transform);
        let inside = transform.apply_point(Vec3::new(0.5, -0.25, 0.75));
        assert_eq!(
            locate_point(&brep, inside, Tol::STANDARD).unwrap(),
            PointLocation::Inside
        );
        let outside = transform.apply_point(Vec3::new(2.5, 0.0, 0.0));
        assert_eq!(
            locate_point(&brep, outside, Tol::STANDARD).unwrap(),
            PointLocation::Outside
        );
    }
}
