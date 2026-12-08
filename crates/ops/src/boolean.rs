//! Solid booleans, starting with the intersection of convex solids.
//!
//! For convex solids the boundary of `A ∩ B` is a subset of `∂A ∪ ∂B`: each
//! face of the result lies on a face plane of one input. So the algorithm is
//!
//! 1. clip every face polygon of `A` to the inside of every face plane of `B`,
//! 2. clip every face polygon of `B` to the inside of every face plane of `A`,
//! 3. drop empty polygons and duplicate coplanar faces,
//! 4. weld the vertices, rebuild edges/loops/faces, pair coedges,
//! 5. validate the result (ADR-0007) and reject anything invalid.
//!
//! Side tests use the exact `orient3d` predicate, so a point is never
//! classified by a tolerance. Only the intersection points themselves are
//! computed in floating point, and the final welding merges them within
//! `Tol::len`.

use std::collections::BTreeMap;
use std::fmt;

use plumb_geom::{CurveSamples, Line};
use plumb_math::{Sign, Tol, Vec2, Vec3, orient2d, orient3d};
use plumb_topo::{
    Brep, BrepBuilder, EdgeId, FaceId, SurfaceGeom, ValidateError, VertexId, validate,
};

/// Why a boolean failed.
#[derive(Clone, Debug, PartialEq)]
pub enum BooleanError {
    DanglingReference,
    NonPlanarFace {
        face: FaceId,
    },
    OpenLoop,
    DegenerateEdge,
    Empty,
    InvalidResult(Vec<ValidateError>),
    /// Point classification against an input solid failed.
    Classify(plumb_topo::LocateError),
    /// The arrangement produced a region shape the B-rep kernels cannot carry
    /// yet (for example a face with a hole).
    UnsupportedArrangement,
    /// A region bounded by a closed intersection loop was kept as a face with a
    /// hole, which the mass and tessellation kernels do not support yet.
    UnsupportedHole,
}

impl fmt::Display for BooleanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingReference => write!(f, "dangling B-rep reference"),
            Self::NonPlanarFace { face } => {
                write!(f, "face {} is not planar", face.0)
            }
            Self::OpenLoop => write!(f, "a face loop is not closed"),
            Self::DegenerateEdge => write!(f, "degenerate edge during stitching"),
            Self::Empty => write!(f, "the boolean result is empty"),
            Self::InvalidResult(errors) => {
                write!(f, "the boolean result is invalid: ")?;
                for (index, error) in errors.iter().enumerate() {
                    if index > 0 {
                        write!(f, "; ")?;
                    }
                    write!(f, "{error}")?;
                }
                Ok(())
            }
            Self::Classify(error) => write!(f, "point classification failed: {error}"),
            Self::UnsupportedArrangement => {
                write!(f, "the arrangement produced an unsupported region shape")
            }
            Self::UnsupportedHole => {
                write!(
                    f,
                    "the result needs a face with a hole, which is not supported yet"
                )
            }
        }
    }
}

impl std::error::Error for BooleanError {}

/// One face as a planar polygon with its outward normal.
#[derive(Clone, Debug)]
struct FacePolygon {
    points: Vec<Vec3>,
    normal: Vec3,
}

impl FacePolygon {
    fn plane(&self) -> ClipPlane {
        ClipPlane {
            a: self.points[0],
            b: self.points[1],
            c: self.points[2],
            origin: self.points[0],
            normal: self.normal,
        }
    }
}

/// An exact side test against the plane through three points.
struct ClipPlane {
    a: Vec3,
    b: Vec3,
    c: Vec3,
    origin: Vec3,
    normal: Vec3,
}

impl ClipPlane {
    /// Positive means inside (the polygon's normal points outward).
    fn side(&self, p: Vec3) -> Sign {
        orient3d(self.a, self.b, self.c, p)
    }

    fn crossing(&self, p: Vec3, q: Vec3) -> Option<Vec3> {
        let dp = self.normal.dot(p - self.origin);
        let dq = self.normal.dot(q - self.origin);
        let denominator = dp - dq;
        if denominator == 0.0 || !denominator.is_finite() {
            return None;
        }
        Some(p.lerp(q, dp / denominator))
    }
}

fn face_polygons(brep: &Brep, tol: Tol) -> Result<Vec<FacePolygon>, BooleanError> {
    let mut polygons = Vec::with_capacity(brep.faces.len());
    for (index, face) in brep.faces.iter().enumerate() {
        let face_id = FaceId(index as u32);
        let surface = brep
            .surface(face.surface)
            .ok_or(BooleanError::DanglingReference)?;
        let Some(plane) = surface.as_plane() else {
            return Err(BooleanError::NonPlanarFace { face: face_id });
        };
        let normal = if face.same_sense {
            plane.normal()
        } else {
            -plane.normal()
        };
        let loop_ = brep
            .loop_(*face.loops.first().ok_or(BooleanError::OpenLoop)?)
            .ok_or(BooleanError::DanglingReference)?;
        let mut points = Vec::new();
        let mut coedge_id = *loop_.coedges.first().ok_or(BooleanError::OpenLoop)?;
        for _ in 0..loop_.coedges.len() {
            let coedge = brep
                .coedge(coedge_id)
                .ok_or(BooleanError::DanglingReference)?;
            let edge = brep
                .edge(coedge.edge)
                .ok_or(BooleanError::DanglingReference)?;
            let curve = brep
                .curve(edge.curve)
                .ok_or(BooleanError::DanglingReference)?;
            let mut samples = CurveSamples {
                curve,
                t_range: (edge.t0, edge.t1),
                max_chord_error: tol.len / 4.0,
            }
            .polyline();
            if !coedge.sense {
                samples.reverse();
            }
            if !points.is_empty() {
                samples.remove(0);
            }
            points.extend(samples);
            coedge_id = coedge.next;
        }
        if coedge_id != loop_.coedges[0] {
            return Err(BooleanError::OpenLoop);
        }
        if points.len() > 1 && points[0].distance(points[points.len() - 1]) <= tol.len {
            points.pop();
        }
        if points.len() >= 3 {
            polygons.push(FacePolygon { points, normal });
        }
    }
    Ok(polygons)
}

fn clip_polygon(polygon: &[Vec3], plane: &ClipPlane, tol: Tol) -> Vec<Vec3> {
    let mut out = Vec::with_capacity(polygon.len() + 1);
    let n = polygon.len();
    for index in 0..n {
        let current = polygon[index];
        let next = polygon[(index + 1) % n];
        let side_current = plane.side(current);
        let side_next = plane.side(next);
        if side_current != Sign::Negative {
            push_distinct(&mut out, current, tol);
        }
        if (side_current == Sign::Negative) != (side_next == Sign::Negative) {
            if let Some(point) = plane.crossing(current, next) {
                push_distinct(&mut out, point, tol);
            }
        }
    }
    if out.len() > 1 && out[0].distance(out[out.len() - 1]) <= tol.len {
        out.pop();
    }
    out
}

fn push_distinct(out: &mut Vec<Vec3>, point: Vec3, tol: Tol) {
    if out.last().is_none_or(|last| last.distance(point) > tol.len) {
        out.push(point);
    }
}

pub(crate) fn polygon_area(points: &[Vec3]) -> f64 {
    if points.len() < 3 {
        return 0.0;
    }
    let mut area = Vec3::ZERO;
    for index in 1..points.len() - 1 {
        area += (points[index] - points[0]).cross(points[index + 1] - points[0]);
    }
    area.length() * 0.5
}

/// Convex hull of planar points, counter-clockwise, without collinear points.
fn convex_hull(points: &[Vec2]) -> Vec<Vec2> {
    let mut sorted: Vec<Vec2> = points.to_vec();
    sorted.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    sorted.dedup_by(|a, b| a.distance(*b) == 0.0);
    if sorted.len() < 3 {
        return sorted;
    }
    let mut lower: Vec<Vec2> = Vec::new();
    for &point in &sorted {
        while lower.len() >= 2
            && orient2d(lower[lower.len() - 2], lower[lower.len() - 1], point) != Sign::Positive
        {
            lower.pop();
        }
        lower.push(point);
    }
    let mut upper: Vec<Vec2> = Vec::new();
    for &point in sorted.iter().rev() {
        while upper.len() >= 2
            && orient2d(upper[upper.len() - 2], upper[upper.len() - 1], point) != Sign::Positive
        {
            upper.pop();
        }
        upper.push(point);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

/// Exactly welded vertex store.
struct Welder {
    points: Vec<Vec3>,
    tol: f64,
}

impl Welder {
    fn new(tol: f64) -> Self {
        Self {
            points: Vec::new(),
            tol,
        }
    }

    fn weld(&mut self, point: Vec3) -> u32 {
        for (index, &existing) in self.points.iter().enumerate() {
            if existing.distance(point) <= self.tol {
                return index as u32;
            }
        }
        self.points.push(point);
        (self.points.len() - 1) as u32
    }
}

/// Intersect two convex, planar-faced solids.
///
/// # Errors
///
/// Returns [`BooleanError`] for dangling references, non-planar faces, an empty
/// result, or a result that fails validation.
pub fn intersect_solids(a: &Brep, b: &Brep, tol: Tol) -> Result<Brep, BooleanError> {
    let faces_a = face_polygons(a, tol)?;
    let faces_b = face_polygons(b, tol)?;
    let planes_b: Vec<ClipPlane> = faces_b.iter().map(FacePolygon::plane).collect();
    let planes_a: Vec<ClipPlane> = faces_a.iter().map(FacePolygon::plane).collect();

    let mut clipped: Vec<(Vec3, Vec<Vec3>)> = Vec::new();
    for polygon in &faces_a {
        let mut points = polygon.points.clone();
        for plane in &planes_b {
            points = clip_polygon(&points, plane, tol);
            if points.len() < 3 {
                break;
            }
        }
        if points.len() >= 3 && polygon_area(&points) > tol.len * tol.len {
            clipped.push((polygon.normal, points));
        }
    }
    for polygon in &faces_b {
        let mut points = polygon.points.clone();
        for plane in &planes_a {
            points = clip_polygon(&points, plane, tol);
            if points.len() < 3 {
                break;
            }
        }
        if points.len() >= 3 && polygon_area(&points) > tol.len * tol.len {
            clipped.push((polygon.normal, points));
        }
    }

    // Group the surviving boundary pieces by geometric plane. `A ∩ B` is
    // convex, so its boundary on each plane is a single convex polygon: the
    // convex hull of every piece on that plane.
    let mut groups: Vec<(Vec3, f64, Vec<Vec3>)> = Vec::new();
    for (normal, points) in clipped {
        let offset = normal.dot(points[0]);
        match groups.iter_mut().find(|(other, other_offset, _)| {
            other.dot(normal) > 1.0 - tol.ang && (*other_offset - offset).abs() <= tol.len
        }) {
            Some((_, _, group)) => group.extend(points),
            None => groups.push((normal, offset, points)),
        }
    }

    let mut welder = Welder::new(tol.len);
    let mut builder = BrepBuilder::new();
    let mut edge_map: BTreeMap<(u32, u32), EdgeId> = BTreeMap::new();
    let mut vertex_map: BTreeMap<u32, VertexId> = BTreeMap::new();
    let mut face_ids = Vec::new();

    for (normal, offset, points) in groups {
        let (u_axis, v_axis, _) = normal
            .orthonormal_basis()
            .ok_or(BooleanError::DegenerateEdge)?;
        let origin = normal * offset;
        let projected: Vec<Vec2> = points
            .iter()
            .map(|point| Vec2::new(point.dot(u_axis), point.dot(v_axis)))
            .collect();
        let hull = convex_hull(&projected);
        if hull.len() < 3 {
            continue;
        }
        let welded: Vec<u32> = hull
            .iter()
            .map(|uv| welder.weld(origin + u_axis * uv.x + v_axis * uv.y))
            .collect();
        // Points closer than the welding tolerance can collapse together.
        let mut ids: Vec<u32> = Vec::with_capacity(welded.len());
        for id in welded {
            if ids.last() != Some(&id) {
                ids.push(id);
            }
        }
        if ids.len() > 1 && ids[0] == ids[ids.len() - 1] {
            ids.pop();
        }
        if ids.len() < 3 {
            continue;
        }
        let mut uses = Vec::with_capacity(ids.len());
        for index in 0..ids.len() {
            let from = ids[index];
            let to = ids[(index + 1) % ids.len()];
            let key = (from.min(to), from.max(to));
            let edge = match edge_map.get(&key) {
                Some(&edge) => edge,
                None => {
                    let p0 = welder.points[key.0 as usize];
                    let p1 = welder.points[key.1 as usize];
                    let line = Line::new(p0, p1 - p0).ok_or(BooleanError::DegenerateEdge)?;
                    let curve = builder.add_curve(plumb_topo::CurveGeom::Line(line));
                    let v0 = *vertex_map
                        .entry(key.0)
                        .or_insert_with(|| builder.add_vertex(p0, tol.len));
                    let v1 = *vertex_map
                        .entry(key.1)
                        .or_insert_with(|| builder.add_vertex(p1, tol.len));
                    let edge = builder.add_edge(curve, v0, v1, 0.0, p0.distance(p1), tol.len);
                    edge_map.insert(key, edge);
                    edge
                }
            };
            uses.push((edge, from < to));
        }
        let loop_ = builder.add_loop(&uses);
        let plane =
            plumb_geom::Plane::from_normal(origin, normal).ok_or(BooleanError::DegenerateEdge)?;
        let surface = builder.add_surface(SurfaceGeom::Plane(plane));
        face_ids.push(builder.add_face(surface, true, &[loop_], tol.len));
    }

    if face_ids.is_empty() {
        return Err(BooleanError::Empty);
    }
    builder.add_shell(&face_ids, true);
    let brep = builder.finish().map_err(|_| BooleanError::DegenerateEdge)?;
    match validate(&brep) {
        Ok(_) => Ok(brep),
        Err(errors) => Err(BooleanError::InvalidResult(errors)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Tol;
    use plumb_topo::box_brep;
    use plumb_topo::mass_properties;
    use plumb_topo::tessellate;

    fn boxed(size: Vec3, center: Vec3) -> Brep {
        // The primitive is centred at the origin; shift every geometric entity.
        let mut brep = box_brep(size).expect("valid box");
        for vertex in &mut brep.vertices {
            vertex.point += center;
        }
        for curve in &mut brep.curves {
            if let plumb_topo::CurveGeom::Line(line) = *curve {
                *curve = plumb_topo::CurveGeom::Line(
                    Line::new(line.origin + center, line.direction).expect("line"),
                );
            }
        }
        for surface in &mut brep.surfaces {
            if let SurfaceGeom::Plane(plane) = *surface {
                *surface = SurfaceGeom::Plane(
                    plumb_geom::Plane::new(plane.origin + center, plane.u_axis, plane.v_axis)
                        .expect("plane"),
                );
            }
        }
        brep
    }

    #[test]
    fn overlapping_boxes_intersect_exactly() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(1.0, 0.0, 0.0));
        let result =
            intersect_solids(&a, &b, Tol::STANDARD).unwrap_or_else(|error| panic!("{error:?}"));
        let mass = mass_properties(&result).expect("mass");
        assert!((mass.volume - 4.0).abs() / 4.0 < 1e-12, "{}", mass.volume);
        let mesh = tessellate(&result, Tol::STANDARD).expect("tessellate");
        assert!(mesh.is_watertight());
    }

    #[test]
    fn nested_box_intersects_to_the_inner_box() {
        let a = boxed(Vec3::splat(4.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(1.0), Vec3::new(0.5, -0.25, 0.125));
        let result = intersect_solids(&a, &b, Tol::STANDARD).expect("boolean");
        let mass = mass_properties(&result).expect("mass");
        assert!((mass.volume - 1.0).abs() < 1e-12, "{}", mass.volume);
    }

    #[test]
    fn identical_boxes_intersect_to_themselves() {
        let a = boxed(Vec3::new(2.0, 3.0, 4.0), Vec3::ZERO);
        let b = a.clone();
        let result = intersect_solids(&a, &b, Tol::STANDARD).expect("boolean");
        let mass = mass_properties(&result).expect("mass");
        assert!((mass.volume - 24.0).abs() / 24.0 < 1e-12, "{}", mass.volume);
    }

    #[test]
    fn disjoint_boxes_are_empty() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(10.0, 0.0, 0.0));
        assert_eq!(
            intersect_solids(&a, &b, Tol::STANDARD),
            Err(BooleanError::Empty)
        );
    }

    #[test]
    fn offset_corner_overlap_has_the_right_volume() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(1.0, 1.0, 1.0));
        let result = intersect_solids(&a, &b, Tol::STANDARD).expect("boolean");
        let mass = mass_properties(&result).expect("mass");
        assert!((mass.volume - 1.0).abs() < 1e-12, "{}", mass.volume);
    }
}
