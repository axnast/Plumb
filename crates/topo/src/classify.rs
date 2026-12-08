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

use plumb_geom::{Curve, Surface};
use plumb_math::{Sign, Tol, Vec2, Vec3, orient2d};

use crate::brep::{Brep, FaceId};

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
    /// The ray grazed a boundary; retry with another direction.
    Ambiguous,
}

impl fmt::Display for LocateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingReference => write!(f, "dangling B-rep reference"),
            Self::NonPlanarFace { face } => write!(f, "face {} is not planar", face.0),
            Self::OpenLoop => write!(f, "a face loop is not closed"),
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
    Err(LocateError::Ambiguous)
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
