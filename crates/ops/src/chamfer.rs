//! Edge chamfers on convex, planar-faced solids.
//!
//! A chamfer replaces a straight edge by a planar face. For a convex solid
//! the operation is one half-space clip: the chamfer plane through the offset
//! lines in the two adjacent faces cuts the solid, every face is clipped to
//! the kept side, and the cut itself becomes the chamfer face. Corner patches
//! where the chamfer meets neighbouring faces fall out of the clip for free.
//!
//! Non-convex solids and non-planar faces are rejected explicitly; general
//! edge blending (fillets) is Phase 6 work beyond this first slice.

use std::fmt;

use plumb_geom::{CurveSamples, Plane};
use plumb_math::{Tol, Vec2, Vec3};
use plumb_topo::{Brep, EdgeId, FaceId, ValidateError, validate};

use crate::bsp::{Polygon, stitch};

/// On-plane collection threshold for clipped vertices, far below model
/// tolerance: clipped intersection points lie on the plane exactly.
const ON_PLANE_TOL: f64 = 1e-7; // numeric-const: on-plane collection threshold

/// Why a chamfer failed.
#[derive(Clone, Debug, PartialEq)]
pub enum ChamferError {
    DanglingReference,
    /// A face meeting the edge (or any face, for the clip) is not planar.
    NonPlanarFace {
        face: FaceId,
    },
    /// The solid is not convex, so a single half-space clip is not the chamfer.
    NonConvex,
    /// The edge has identical endpoints or the offset plane is degenerate.
    DegenerateEdge,
    /// A chamfer distance was not positive and finite.
    InvalidDistance {
        value: f64,
    },
    /// A face has more than one loop.
    MultiLoopFace {
        face: FaceId,
    },
    /// The result failed validation.
    InvalidResult(Vec<ValidateError>),
}

impl fmt::Display for ChamferError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingReference => write!(f, "dangling B-rep reference"),
            Self::NonPlanarFace { face } => write!(f, "face {} is not planar", face.0),
            Self::NonConvex => write!(f, "chamfer requires a convex solid"),
            Self::DegenerateEdge => write!(f, "degenerate chamfer edge"),
            Self::InvalidDistance { value } => {
                write!(f, "chamfer distance {value} must be positive and finite")
            }
            Self::MultiLoopFace { face } => write!(f, "face {} has multiple loops", face.0),
            Self::InvalidResult(errors) => {
                write!(f, "the chamfer result is invalid: ")?;
                for (index, error) in errors.iter().enumerate() {
                    if index > 0 {
                        write!(f, "; ")?;
                    }
                    write!(f, "{error}")?;
                }
                Ok(())
            }
        }
    }
}

impl std::error::Error for ChamferError {}

/// One planar face prepared for clipping: outward normal, source surface and
/// its loop polygon in 3D.
struct ClipFace {
    surface: plumb_topo::SurfaceId,
    normal: Vec3,
    origin: Vec3,
    polygon: Vec<Vec3>,
}

fn face_polygon(brep: &Brep, face_index: usize, tol: Tol) -> Result<ClipFace, ChamferError> {
    let face = &brep.faces[face_index];
    let face_id = FaceId(face_index as u32);
    if face.loops.len() != 1 {
        return Err(ChamferError::MultiLoopFace { face: face_id });
    }
    let surface = brep
        .surface(face.surface)
        .ok_or(ChamferError::DanglingReference)?;
    let plane = surface
        .as_plane()
        .ok_or(ChamferError::NonPlanarFace { face: face_id })?;
    let normal = if face.same_sense {
        plane.normal()
    } else {
        -plane.normal()
    };
    let loop_ = brep
        .loop_(face.loops[0])
        .ok_or(ChamferError::DanglingReference)?;
    let mut polygon: Vec<Vec3> = Vec::new();
    let mut coedge_id = *loop_.coedges.first().ok_or(ChamferError::DegenerateEdge)?;
    for _ in 0..loop_.coedges.len() {
        let coedge = brep
            .coedge(coedge_id)
            .ok_or(ChamferError::DanglingReference)?;
        let edge = brep
            .edge(coedge.edge)
            .ok_or(ChamferError::DanglingReference)?;
        let curve = brep
            .curve(edge.curve)
            .ok_or(ChamferError::DanglingReference)?;
        let mut samples = CurveSamples {
            curve,
            t_range: (edge.t0, edge.t1),
            max_chord_error: tol.len / 4.0,
        }
        .polyline();
        if !coedge.sense {
            samples.reverse();
        }
        if !polygon.is_empty() {
            samples.remove(0);
        }
        polygon.extend(samples);
        coedge_id = coedge.next;
    }
    if polygon.len() > 1 && polygon[0].distance(polygon[polygon.len() - 1]) <= tol.len {
        polygon.pop();
    }
    Ok(ClipFace {
        surface: face.surface,
        normal,
        origin: plane.origin,
        polygon,
    })
}

/// Sutherland–Hodgman clip of a convex-capable polygon to `dot(normal, p) <= 0`
/// (points given relative to `plane_point`).
fn clip_halfspace(polygon: &[Vec3], direction: Vec3, plane_point: Vec3) -> Vec<Vec3> {
    let mut out: Vec<Vec3> = Vec::with_capacity(polygon.len() + 1);
    let n = polygon.len();
    for index in 0..n {
        let current = polygon[index];
        let previous = polygon[(index + n - 1) % n];
        let d_current = direction.dot(current - plane_point);
        let d_previous = direction.dot(previous - plane_point);
        let current_in = d_current <= 0.0;
        let previous_in = d_previous <= 0.0;
        if current_in != previous_in {
            let t = d_previous / (d_previous - d_current);
            out.push(previous.lerp(current, t));
        }
        if current_in {
            out.push(current);
        }
    }
    out
}

/// Monotone-chain convex hull in 2D, counter-clockwise, without duplicate
/// closing point.
fn convex_hull(mut points: Vec<Vec2>) -> Vec<Vec2> {
    points.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    points.dedup_by(|a, b| a.distance(*b) <= 1e-9); // numeric-const: hull duplicate scale
    if points.len() <= 1 {
        return points;
    }
    let cross = |o: Vec2, a: Vec2, b: Vec2| (a - o).cross(b - o);
    let mut lower: Vec<Vec2> = Vec::new();
    for &point in &points {
        while lower.len() >= 2
            && cross(lower[lower.len() - 2], lower[lower.len() - 1], point) <= 0.0
        {
            lower.pop();
        }
        lower.push(point);
    }
    let mut upper: Vec<Vec2> = Vec::new();
    for &point in points.iter().rev() {
        while upper.len() >= 2
            && cross(upper[upper.len() - 2], upper[upper.len() - 1], point) <= 0.0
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

/// Chamfer `edge` of a convex planar solid by `dist1` along one adjacent face
/// and `dist2` along the other.
///
/// # Errors
///
/// Returns [`ChamferError`] for invalid distances, dangling references,
/// non-planar faces, multi-loop faces, non-convex solids, or when the result
/// fails validation.
pub fn chamfer_edge(
    brep: &Brep,
    edge: EdgeId,
    dist1: f64,
    dist2: f64,
    tol: Tol,
) -> Result<Brep, ChamferError> {
    for value in [dist1, dist2] {
        if !(value.is_finite() && value > 0.0) {
            return Err(ChamferError::InvalidDistance { value });
        }
    }
    let edge_ref = brep.edge(edge).ok_or(ChamferError::DanglingReference)?;
    let start = brep
        .vertex(edge_ref.v0)
        .ok_or(ChamferError::DanglingReference)?
        .point;
    let end = brep
        .vertex(edge_ref.v1)
        .ok_or(ChamferError::DanglingReference)?
        .point;
    let axis = (end - start)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;

    // Faces prepared once; the two faces at the edge are identified through
    // the edge's coedges.
    let mut faces: Vec<ClipFace> = Vec::with_capacity(brep.faces.len());
    for index in 0..brep.faces.len() {
        faces.push(face_polygon(brep, index, tol)?);
    }
    let mut adjacent: Vec<usize> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
                if coedge.edge == edge {
                    adjacent.push(index);
                }
            }
        }
    }
    adjacent.sort_unstable();
    adjacent.dedup();
    if adjacent.len() != 2 {
        return Err(ChamferError::DegenerateEdge);
    }
    let [first, second] = [adjacent[0], adjacent[1]];
    let _ = (first, second);

    // Convexity: every vertex on the inner side of every face plane.
    for face in &faces {
        for vertex in &brep.vertices {
            if face.normal.dot(vertex.point - face.origin) > tol.len {
                return Err(ChamferError::NonConvex);
            }
        }
    }

    // Offset lines in the two adjacent faces, inset toward each face's
    // centroid side.
    let offset_point = |face: &ClipFace, distance: f64| -> Result<Vec3, ChamferError> {
        let centroid =
            face.polygon.iter().fold(Vec3::ZERO, |sum, p| sum + *p) / face.polygon.len() as f64;
        let mut inward = axis.cross(face.normal);
        if inward.dot(centroid - start) < 0.0 {
            inward = -inward;
        }
        let inward = inward.normalized().ok_or(ChamferError::DegenerateEdge)?;
        Ok(start + inward * distance)
    };
    let on_first = offset_point(&faces[first], dist1)?;
    let on_second = offset_point(&faces[second], dist2)?;
    let interior = plumb_topo::mass_properties(brep)
        .map(|mass| mass.centroid)
        .unwrap_or(Vec3::ZERO);
    let chamfer_normal = axis
        .cross(on_second - on_first)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let chamfer_normal = if chamfer_normal.dot((on_first + on_second) * 0.5 - interior) < 0.0 {
        -chamfer_normal
    } else {
        chamfer_normal
    };
    let plane = Plane::from_normal(on_first, chamfer_normal).ok_or(ChamferError::DegenerateEdge)?;
    let (u_axis, v_axis) = (plane.u_axis, plane.v_axis);

    // Clip every face and collect cap vertices on the chamfer plane.
    let mut pieces: Vec<Polygon> = Vec::new();
    let mut cap_points: Vec<Vec2> = Vec::new();
    for face in &faces {
        let clipped = clip_halfspace(&face.polygon, chamfer_normal, on_first);
        if clipped.len() < 3 {
            continue;
        }
        for &point in &clipped {
            if chamfer_normal.dot(point - on_first).abs() <= ON_PLANE_TOL {
                cap_points.push(Vec2::new(
                    (point - on_first).dot(u_axis),
                    (point - on_first).dot(v_axis),
                ));
            }
        }
        if let Some(mut polygon) = Polygon::new(clipped, face.normal) {
            polygon.surface = Some((0, face.surface));
            pieces.push(polygon);
        }
    }
    let hull = convex_hull(cap_points);
    if hull.len() < 3 {
        return Err(ChamferError::DegenerateEdge);
    }
    let cap: Vec<Vec3> = hull
        .iter()
        .map(|&uv| on_first + u_axis * uv.x + v_axis * uv.y)
        .collect();
    if let Some(mut polygon) = Polygon::new(cap, chamfer_normal) {
        polygon.same_sense = Some(true);
        pieces.push(polygon);
    }

    let result = stitch(pieces, tol, &[brep]).map_err(|error| match error {
        crate::boolean::BooleanError::InvalidResult(errors) => ChamferError::InvalidResult(errors),
        crate::boolean::BooleanError::Empty => ChamferError::DegenerateEdge,
        crate::boolean::BooleanError::NonPlanarFace { face } => {
            ChamferError::NonPlanarFace { face }
        }
        _ => ChamferError::DegenerateEdge,
    })?;
    validate(&result).map_err(ChamferError::InvalidResult)?;
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_topo::box_brep;

    fn find_edge(brep: &Brep, x: f64, y: f64) -> EdgeId {
        for (index, edge) in brep.edges.iter().enumerate() {
            let a = brep.vertices[edge.v0.index()].point;
            let b = brep.vertices[edge.v1.index()].point;
            if (a.x - x).abs() < 1e-9
                && (a.y - y).abs() < 1e-9
                && (b.x - x).abs() < 1e-9
                && (b.y - y).abs() < 1e-9
            {
                return EdgeId(index as u32);
            }
        }
        panic!("edge at ({x}, {y}) not found");
    }

    fn volume(brep: &Brep) -> f64 {
        plumb_topo::mass_properties(brep).expect("mass").volume
    }

    #[test]
    fn box_edge_chamfer_removes_a_prism() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge(&brep, 1.0, 1.0);
        let result = chamfer_edge(&brep, edge, 0.5, 0.5, Tol::STANDARD).expect("chamfer");
        // Removed prism: right triangle legs 0.5 (area 0.125) times height 2.
        let expected = 8.0 - 0.25;
        assert!(
            (volume(&result) - expected).abs() / expected < 1e-9,
            "{} vs {expected}",
            volume(&result)
        );
    }

    #[test]
    fn asymmetric_chamfer_removes_the_right_prism() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge(&brep, 1.0, 1.0);
        let result = chamfer_edge(&brep, edge, 0.4, 0.6, Tol::STANDARD).expect("chamfer");
        let expected = 8.0 - 0.5 * 0.4 * 0.6 * 2.0;
        assert!((volume(&result) - expected).abs() / expected < 1e-9);
    }

    #[test]
    fn sequential_chamfers_compose() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let first = find_edge(&brep, 1.0, 1.0);
        let once = chamfer_edge(&brep, first, 0.5, 0.5, Tol::STANDARD).expect("first");
        let second = find_edge(&once, 1.0, -1.0);
        let twice = chamfer_edge(&once, second, 0.5, 0.5, Tol::STANDARD).expect("second");
        let expected = 8.0 - 2.0 * 0.25;
        assert!((volume(&twice) - expected).abs() / expected < 1e-9);
    }

    #[test]
    fn invalid_distances_are_rejected() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge(&brep, 1.0, 1.0);
        assert!(matches!(
            chamfer_edge(&brep, edge, 0.0, 0.5, Tol::STANDARD),
            Err(ChamferError::InvalidDistance { .. })
        ));
        assert!(matches!(
            chamfer_edge(&brep, edge, 0.5, f64::NAN, Tol::STANDARD),
            Err(ChamferError::InvalidDistance { .. })
        ));
    }

    #[test]
    fn non_planar_faces_are_rejected() {
        let brep = plumb_topo::cylinder_brep(1.0, 2.0).expect("cylinder");
        let edge = brep.edges.first().map(|_| EdgeId(1)).unwrap_or(EdgeId(0));
        assert!(chamfer_edge(&brep, edge, 0.2, 0.2, Tol::STANDARD).is_err());
    }

    #[test]
    fn non_convex_solids_are_rejected() {
        let a = box_brep(Vec3::splat(4.0)).expect("box");
        let b = box_brep(Vec3::splat(2.0)).expect("box").transformed(
            plumb_math::Transform::from_parts(
                plumb_math::Quat::IDENTITY,
                Vec3::new(2.0, 0.0, 0.0),
                1.0,
            ),
        );
        let l_shape =
            crate::bsp::boolean_solids(&a, &b, crate::bsp::BooleanOp::Difference, Tol::STANDARD)
                .expect("difference");
        let edge = find_edge(&l_shape, 1.0, 1.0);
        assert!(matches!(
            chamfer_edge(&l_shape, edge, 0.2, 0.2, Tol::STANDARD),
            Err(ChamferError::NonConvex)
        ));
    }
}
