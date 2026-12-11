//! Sketch-based features (Phase 7, first slice): linear extrusion of a
//! polygonal profile wire along the sketch normal.
//!
//! The profile is an ordered, counter-clockwise, simple polygon in the XY
//! plane. Extrusion produces the two caps and one planar side face per
//! profile edge, shared through the usual welded builder, so the result is
//! validated like every other solid this crate returns.

use std::fmt;

use plumb_geom::{Line, Plane};
use plumb_math::{Sign, Tol, Vec2, Vec3, orient2d};
use plumb_topo::{Brep, BrepBuilder, EdgeId, TopoError, VertexId, validate};

/// Why extrusion failed.
#[derive(Clone, Debug, PartialEq)]
pub enum FeatureError {
    /// Fewer than three profile points, or a zero-length profile edge.
    DegenerateProfile,
    /// The profile winds clockwise (negative signed area).
    ClockwiseProfile,
    /// Non-adjacent profile edges cross.
    SelfIntersectingProfile,
    /// Extrusion depth was not positive and finite.
    InvalidDepth { value: f64 },
    /// A topology construction failed.
    Topology(TopoError),
    /// The result failed validation.
    InvalidResult(Vec<plumb_topo::ValidateError>),
}

impl fmt::Display for FeatureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DegenerateProfile => write!(f, "degenerate profile polygon"),
            Self::ClockwiseProfile => {
                write!(f, "profile must be counter-clockwise in the sketch plane")
            }
            Self::SelfIntersectingProfile => write!(f, "profile polygon self-intersects"),
            Self::InvalidDepth { value } => {
                write!(f, "extrusion depth {value} must be positive and finite")
            }
            Self::Topology(error) => write!(f, "topology construction failed: {error}"),
            Self::InvalidResult(errors) => {
                write!(f, "the extruded result is invalid: ")?;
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

impl std::error::Error for FeatureError {}

fn segments_cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> bool {
    fn opposite(p: Sign, q: Sign) -> bool {
        (p == Sign::Positive && q == Sign::Negative) || (p == Sign::Negative && q == Sign::Positive)
    }
    opposite(orient2d(a, b, c), orient2d(a, b, d)) && opposite(orient2d(c, d, a), orient2d(c, d, b))
}

/// Extrude a counter-clockwise simple profile polygon (XY plane) along +Z by
/// `depth`.
///
/// # Errors
///
/// Returns [`FeatureError`] for degenerate, clockwise or self-intersecting
/// profiles, invalid depth, or a result that fails validation.
pub fn extrude_wire(points: &[Vec2], depth: f64, tol: Tol) -> Result<Brep, FeatureError> {
    if !(depth.is_finite() && depth > 0.0) {
        return Err(FeatureError::InvalidDepth { value: depth });
    }
    let n = points.len();
    if n < 3 {
        return Err(FeatureError::DegenerateProfile);
    }
    for index in 0..n {
        if points[index] == points[(index + 1) % n] {
            return Err(FeatureError::DegenerateProfile);
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            // Adjacent edges share a vertex and may touch there.
            if j == i + 1 || (i == 0 && j == n - 1) {
                continue;
            }
            if segments_cross(
                points[i],
                points[(i + 1) % n],
                points[j],
                points[(j + 1) % n],
            ) {
                return Err(FeatureError::SelfIntersectingProfile);
            }
        }
    }

    let signed_area: f64 = (0..n)
        .map(|i| points[i].cross(points[(i + 1) % n]))
        .sum::<f64>()
        / 2.0;
    if signed_area == 0.0 {
        return Err(FeatureError::DegenerateProfile);
    }
    if signed_area < 0.0 {
        return Err(FeatureError::ClockwiseProfile);
    }

    let bottom = |index: usize| Vec3::new(points[index].x, points[index].y, 0.0);
    let top = |index: usize| Vec3::new(points[index].x, points[index].y, depth);

    let mut builder = BrepBuilder::new();
    let bottom_vertices: Vec<VertexId> = (0..n)
        .map(|i| builder.add_vertex(bottom(i), tol.len))
        .collect();
    let top_vertices: Vec<VertexId> = (0..n)
        .map(|i| builder.add_vertex(top(i), tol.len))
        .collect();

    let mut bottom_edges: Vec<EdgeId> = Vec::with_capacity(n);
    let mut top_edges: Vec<EdgeId> = Vec::with_capacity(n);
    let mut vertical_edges: Vec<EdgeId> = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;
        let bottom_curve = builder.add_curve(
            Line::new(bottom(i), bottom(next) - bottom(i))
                .ok_or(TopoError::DegenerateEdge)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        bottom_edges.push(builder.add_edge(
            bottom_curve,
            bottom_vertices[i],
            bottom_vertices[next],
            0.0,
            bottom(i).distance(bottom(next)),
            tol.len,
        ));
        let top_curve = builder.add_curve(
            Line::new(top(i), top(next) - top(i))
                .ok_or(TopoError::DegenerateEdge)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        top_edges.push(builder.add_edge(
            top_curve,
            top_vertices[i],
            top_vertices[next],
            0.0,
            top(i).distance(top(next)),
            tol.len,
        ));
        let vertical_curve = builder.add_curve(
            Line::new(bottom(i), Vec3::Z)
                .ok_or(TopoError::DegenerateEdge)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        vertical_edges.push(builder.add_edge(
            vertical_curve,
            bottom_vertices[i],
            top_vertices[i],
            0.0,
            depth,
            tol.len,
        ));
    }

    let mut face_ids = Vec::with_capacity(n + 2);
    // Bottom cap (outward -Z): ring traversed backwards.
    let bottom_surface = builder.add_surface(
        Plane::from_normal(Vec3::ZERO, -Vec3::Z)
            .ok_or(TopoError::DegenerateSurface)
            .map_err(FeatureError::Topology)?
            .into(),
    );
    // Bottom cap traversed clockwise seen from above: edges in reverse order.
    let bottom_uses: Vec<(EdgeId, bool)> = bottom_edges
        .iter()
        .rev()
        .map(|&edge| (edge, false))
        .collect();
    let bottom_loop = builder.add_loop(&bottom_uses);
    face_ids.push(builder.add_face(bottom_surface, true, &[bottom_loop], tol.len));
    // Top cap (outward +Z).
    let top_surface = builder.add_surface(
        Plane::from_normal(Vec3::new(0.0, 0.0, depth), Vec3::Z)
            .ok_or(TopoError::DegenerateSurface)
            .map_err(FeatureError::Topology)?
            .into(),
    );
    let top_uses: Vec<(EdgeId, bool)> = top_edges.iter().map(|&edge| (edge, true)).collect();
    let top_loop = builder.add_loop(&top_uses);
    face_ids.push(builder.add_face(top_surface, true, &[top_loop], tol.len));
    // Side faces.
    for i in 0..n {
        let next = (i + 1) % n;
        let direction = points[next] - points[i];
        let outward = Vec3::new(direction.y, -direction.x, 0.0)
            .normalized()
            .ok_or(FeatureError::DegenerateProfile)?;
        let surface = builder.add_surface(
            Plane::from_normal(bottom(i), outward)
                .ok_or(TopoError::DegenerateSurface)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        let loop_ = builder.add_loop(&[
            (bottom_edges[i], true),
            (vertical_edges[next], true),
            (top_edges[i], false),
            (vertical_edges[i], false),
        ]);
        face_ids.push(builder.add_face(surface, true, &[loop_], tol.len));
    }

    builder.add_shell(&face_ids, true);
    let brep = builder.finish().map_err(FeatureError::Topology)?;
    validate(&brep).map_err(FeatureError::InvalidResult)?;
    Ok(brep)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn volume(brep: &Brep) -> f64 {
        plumb_topo::mass_properties(brep).expect("mass").volume
    }

    #[test]
    fn rectangle_extrudes_to_a_box() {
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let brep = extrude_wire(&profile, 4.0, Tol::STANDARD).expect("extrude");
        assert_eq!(brep.faces.len(), 6);
        assert!((volume(&brep) - 24.0).abs() < 1e-9, "{}", volume(&brep));
    }

    #[test]
    fn concave_profile_extrudes_with_exact_volume() {
        // L-shape: 3x3 square minus a 2x2 corner: area 5, depth 2.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(3.0, 0.0),
            Vec2::new(3.0, 1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(1.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let brep = extrude_wire(&profile, 2.0, Tol::STANDARD).expect("extrude");
        assert!((volume(&brep) - 10.0).abs() < 1e-9, "{}", volume(&brep));
        let mesh = plumb_topo::tessellate(&brep, Tol::STANDARD).expect("tessellate");
        assert!(mesh.is_watertight());
    }

    #[test]
    fn clockwise_and_self_intersecting_profiles_are_rejected() {
        let clockwise = [
            Vec2::new(0.0, 0.0),
            Vec2::new(0.0, 3.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(2.0, 0.0),
        ];
        assert!(matches!(
            extrude_wire(&clockwise, 1.0, Tol::STANDARD),
            Err(FeatureError::ClockwiseProfile)
        ));
        let bowtie = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 2.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(0.0, 2.0),
        ];
        assert!(matches!(
            extrude_wire(&bowtie, 1.0, Tol::STANDARD),
            Err(FeatureError::SelfIntersectingProfile)
        ));
        let square = [
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ];
        assert!(matches!(
            extrude_wire(&square, 0.0, Tol::STANDARD),
            Err(FeatureError::InvalidDepth { .. })
        ));
        assert!(matches!(
            extrude_wire(&square[..2], 1.0, Tol::STANDARD),
            Err(FeatureError::DegenerateProfile)
        ));
    }
}
