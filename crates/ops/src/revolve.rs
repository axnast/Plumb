//! Phase 7 revolve (first slice): full 360-degree revolution of a polygonal
//! profile about the sketch Y axis.
//!
//! The profile is an ordered, counter-clockwise, simple polygon in the XY
//! plane whose `x` coordinate is the radius and whose `y` coordinate is the
//! position along the revolution axis (the line `x = 0`). Revolving the wire
//! a full turn about that axis produces a solid of revolution whose seam
//! generatrix lies in the sketch plane at angle zero: a profile point
//! `(r, y)` maps to the 3D point `(r, y, 0)`, circles sweep the XZ plane, and
//! the world axis is the Y axis. A partial angle is not supported in this
//! slice.
//!
//! Horizontal profile edges (perpendicular to the axis) become planar annulus
//! faces — a disk when one endpoint lies on the axis — vertical edges become
//! cylinder faces, and slanted edges become cone faces. When a slanted edge
//! is extrapolated to the axis it meets it at the cone apex, which may lie
//! outside the segment (a frustum) or at an endpoint (a cone point). Edges
//! lying on the axis generate no face: the axis segment itself is interior to
//! the swept solid boundary (neighbouring faces meet at the shared axis
//! vertex or close over it), exactly as the seam of a cylinder cap does not
//! appear separately in the primitives.
//!
//! Vertices with `x` within `tol.len` of the axis are snapped onto it;
//! vertices further into negative `x` are rejected, so an accepted profile
//! never crosses the axis.

use std::fmt;

use plumb_geom::{Circle, Cone, Cylinder, Line, Plane};
use plumb_math::{Sign, Tol, Vec2, Vec3, orient2d};
use plumb_topo::{Brep, BrepBuilder, EdgeId, TopoError, VertexId, validate};

/// Why revolution failed.
#[derive(Clone, Debug, PartialEq)]
pub enum RevolveError {
    /// Fewer than three profile points, repeated points, a zero-length
    /// profile edge, or a zero-area profile.
    DegenerateProfile,
    /// The profile winds clockwise (negative signed area).
    ClockwiseProfile,
    /// Non-adjacent profile edges cross.
    SelfIntersectingProfile,
    /// A profile vertex lies at negative radius beyond tolerance, so the
    /// profile crosses the revolution axis.
    CrossesAxis,
    /// A topology construction failed.
    Topology(TopoError),
    /// The result failed validation.
    InvalidResult(Vec<plumb_topo::ValidateError>),
}

impl fmt::Display for RevolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DegenerateProfile => write!(f, "degenerate profile polygon"),
            Self::ClockwiseProfile => {
                write!(f, "profile must be counter-clockwise in the sketch plane")
            }
            Self::SelfIntersectingProfile => write!(f, "profile polygon self-intersects"),
            Self::CrossesAxis => {
                write!(f, "profile crosses the revolution axis (negative radius)")
            }
            Self::Topology(error) => write!(f, "topology construction failed: {error}"),
            Self::InvalidResult(errors) => {
                write!(f, "the revolved result is invalid: ")?;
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

impl std::error::Error for RevolveError {}

fn segments_cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> bool {
    fn opposite(p: Sign, q: Sign) -> bool {
        (p == Sign::Positive && q == Sign::Negative) || (p == Sign::Negative && q == Sign::Positive)
    }
    opposite(orient2d(a, b, c), orient2d(a, b, d)) && opposite(orient2d(c, d, a), orient2d(c, d, b))
}

/// How one profile edge relates to the revolution axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EdgeKind {
    /// Both endpoints on the axis: generates no face.
    OnAxis,
    /// Perpendicular to the axis: a plane annulus or disk.
    Horizontal,
    /// Parallel to the axis at positive radius: a cylinder face.
    Vertical,
    /// Neither parallel nor perpendicular: a cone face.
    Slanted,
}

/// The 3D point swept at angle zero for a (snapped) profile point.
fn point3(profile_point: Vec2) -> Vec3 {
    Vec3::new(profile_point.x, profile_point.y, 0.0)
}

fn seam_edge(
    builder: &mut BrepBuilder,
    from: Vec3,
    to: Vec3,
    from_vertex: VertexId,
    to_vertex: VertexId,
    tol: Tol,
) -> Result<EdgeId, RevolveError> {
    let curve = builder.add_curve(
        Line::new(from, to - from)
            .ok_or(TopoError::DegenerateEdge)
            .map_err(RevolveError::Topology)?
            .into(),
    );
    Ok(builder.add_edge(
        curve,
        from_vertex,
        to_vertex,
        0.0,
        from.distance(to),
        tol.len,
    ))
}

/// Revolve a counter-clockwise simple profile polygon (XY plane, `x` the
/// radius, `y` the axial coordinate) a full 360 degrees about the sketch
/// Y axis (`x = 0`) into a solid of revolution.
///
/// Profile points within `tol.len` of the axis are snapped onto it. Edges
/// lying on the axis are allowed and produce no face. Only a full revolution
/// is supported in this slice.
///
/// # Errors
///
/// Returns [`RevolveError`] for degenerate, clockwise or self-intersecting
/// profiles, profiles crossing the axis, or a result that fails validation.
pub fn revolve_wire(profile: &[Vec2], tol: Tol) -> Result<Brep, RevolveError> {
    let n = profile.len();
    if n < 3 {
        return Err(RevolveError::DegenerateProfile);
    }
    for point in profile {
        if !(point.x.is_finite() && point.y.is_finite()) {
            return Err(RevolveError::DegenerateProfile);
        }
        if point.x < -tol.len {
            return Err(RevolveError::CrossesAxis);
        }
    }
    // Snap radii within tolerance of the axis onto the axis itself.
    let points: Vec<Vec2> = profile
        .iter()
        .map(|point| {
            Vec2::new(
                if point.x.abs() <= tol.len {
                    0.0
                } else {
                    point.x
                },
                point.y,
            )
        })
        .collect();
    for i in 0..n {
        for j in i..n {
            let duplicate = if j == i {
                points[i] == points[(i + 1) % n]
            } else {
                points[i] == points[j]
            };
            if duplicate {
                return Err(RevolveError::DegenerateProfile);
            }
        }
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
                return Err(RevolveError::SelfIntersectingProfile);
            }
        }
    }

    let signed_area: f64 = (0..n)
        .map(|i| points[i].cross(points[(i + 1) % n]))
        .sum::<f64>()
        / 2.0;
    if signed_area == 0.0 {
        return Err(RevolveError::DegenerateProfile);
    }
    if signed_area < 0.0 {
        return Err(RevolveError::ClockwiseProfile);
    }

    let edge_kinds: Vec<EdgeKind> = (0..n)
        .map(|i| {
            let a = points[i];
            let b = points[(i + 1) % n];
            if a.x == 0.0 && b.x == 0.0 {
                EdgeKind::OnAxis
            } else if (b.y - a.y).abs() <= tol.len {
                EdgeKind::Horizontal
            } else if (b.x - a.x).abs() <= tol.len {
                EdgeKind::Vertical
            } else {
                EdgeKind::Slanted
            }
        })
        .collect();

    let mut builder = BrepBuilder::new();
    // One vertex per profile point: off-axis points carry their circle edge,
    // axis points exist only where a cone face needs an apex vertex (a purely
    // planar closure over the axis needs none, as in the cylinder caps).
    let mut vertices: Vec<Option<VertexId>> = Vec::with_capacity(n);
    let mut circle_edges: Vec<Option<EdgeId>> = Vec::with_capacity(n);
    for i in 0..n {
        let point = points[i];
        if point.x > 0.0 {
            let vertex = builder.add_vertex(point3(point), tol.len);
            let curve = builder.add_curve(
                Circle {
                    center: Vec3::new(0.0, point.y, 0.0),
                    u_axis: Vec3::X,
                    v_axis: -Vec3::Z,
                    radius: point.x,
                }
                .into(),
            );
            let turn = std::f64::consts::TAU;
            let edge = builder.add_edge(curve, vertex, vertex, 0.0, turn, tol.len);
            vertices.push(Some(vertex));
            circle_edges.push(Some(edge));
        } else {
            let incident_slanted = edge_kinds[i] == EdgeKind::Slanted
                || edge_kinds[(i + n - 1) % n] == EdgeKind::Slanted;
            vertices.push(if incident_slanted {
                Some(builder.add_vertex(point3(point), tol.len))
            } else {
                None
            });
            circle_edges.push(None);
        }
    }
    let vertex_at = |index: usize| -> Result<VertexId, RevolveError> {
        vertices[index].ok_or(RevolveError::DegenerateProfile)
    };
    let circle_at = |index: usize| -> Result<EdgeId, RevolveError> {
        circle_edges[index].ok_or(RevolveError::DegenerateProfile)
    };

    let mut face_ids = Vec::new();
    for i in 0..n {
        let next = (i + 1) % n;
        let a = points[i];
        let b = points[next];
        match edge_kinds[i] {
            EdgeKind::OnAxis => {}
            EdgeKind::Horizontal => {
                // Outward axial direction: the sketch outward normal of a
                // CCW profile edge is (dy, -dr), here purely axial.
                let outward_up = b.x < a.x;
                let outward = if outward_up { Vec3::Y } else { -Vec3::Y };
                let surface = builder.add_surface(
                    Plane::from_normal(Vec3::new(0.0, a.y, 0.0), outward)
                        .ok_or(TopoError::DegenerateSurface)
                        .map_err(RevolveError::Topology)?
                        .into(),
                );
                // Circle curve sense (normal +Y) agrees with the outward
                // normal exactly when the face points up the axis.
                let uses: Vec<(EdgeId, bool)> = if a.x > 0.0 && b.x > 0.0 {
                    let (inner, outer) = if a.x < b.x { (i, next) } else { (next, i) };
                    let seam = seam_edge(
                        &mut builder,
                        point3(points[inner]),
                        point3(points[outer]),
                        vertex_at(inner)?,
                        vertex_at(outer)?,
                        tol,
                    )?;
                    vec![
                        (seam, true),
                        (circle_at(outer)?, outward_up),
                        (seam, false),
                        (circle_at(inner)?, !outward_up),
                    ]
                } else {
                    let outer = if a.x > 0.0 { i } else { next };
                    vec![(circle_at(outer)?, outward_up)]
                };
                let loop_ = builder.add_loop(&uses);
                face_ids.push(builder.add_face(surface, true, &[loop_], tol.len));
            }
            EdgeKind::Vertical => {
                let radius = a.x;
                let surface = builder.add_surface(
                    Cylinder {
                        origin: Vec3::new(0.0, a.y.min(b.y), 0.0),
                        axis: Vec3::Y,
                        radius,
                        e1: Vec3::X,
                        e2: -Vec3::Z,
                    }
                    .into(),
                );
                let (lo, hi) = if a.y < b.y { (i, next) } else { (next, i) };
                let seam = seam_edge(
                    &mut builder,
                    point3(points[lo]),
                    point3(points[hi]),
                    vertex_at(lo)?,
                    vertex_at(hi)?,
                    tol,
                )?;
                // Going up the profile the surface normal (radially out) is
                // the solid outward normal; going down it is reversed.
                let (uses, same_sense): (Vec<(EdgeId, bool)>, bool) = if a.y < b.y {
                    (
                        vec![
                            (circle_at(lo)?, true),
                            (seam, true),
                            (circle_at(hi)?, false),
                            (seam, false),
                        ],
                        true,
                    )
                } else {
                    (
                        vec![
                            (seam, true),
                            (circle_at(hi)?, true),
                            (seam, false),
                            (circle_at(lo)?, false),
                        ],
                        false,
                    )
                };
                let loop_ = builder.add_loop(&uses);
                face_ids.push(builder.add_face(surface, same_sense, &[loop_], tol.len));
            }
            EdgeKind::Slanted => {
                let dr = b.x - a.x;
                let dy = b.y - a.y;
                // Extrapolate the generatrix to the axis (radius zero).
                let apex_y = a.y - a.x * dy / dr;
                let dist_from_apex = |point: Vec2| {
                    (point.x * point.x + (point.y - apex_y) * (point.y - apex_y)).sqrt()
                };
                let (v_a, v_b) = (dist_from_apex(a), dist_from_apex(b));
                let far = if v_a >= v_b { a } else { b };
                // The cone axis points from the apex into the segment.
                let axis_up = far.y >= apex_y;
                // At the far point radius = v cos(h), height = v sin(h).
                let half_angle = (far.y - apex_y).abs().atan2(far.x);
                let surface = builder.add_surface(
                    Cone {
                        apex: Vec3::new(0.0, apex_y, 0.0),
                        axis: if axis_up { Vec3::Y } else { -Vec3::Y },
                        half_angle,
                        e1: Vec3::X,
                        e2: if axis_up { -Vec3::Z } else { Vec3::Z },
                    }
                    .into(),
                );
                let (small, large) = if v_a <= v_b { (i, next) } else { (next, i) };
                let seam = seam_edge(
                    &mut builder,
                    point3(points[small]),
                    point3(points[large]),
                    vertex_at(small)?,
                    vertex_at(large)?,
                    tol,
                )?;
                // The surface normal is the solid outward normal exactly when
                // the profile travels away from the apex while the apex lies
                // below the segment, or toward it while the apex lies above.
                let same_sense = (v_b > v_a) == axis_up;
                // Circle parameter increases with cone u only for axis +Y.
                let u_sense = axis_up;
                let large_circle = circle_at(large)?;
                let uses: Vec<(EdgeId, bool)> = if points[small].x == 0.0 {
                    // Apex at the small end: the loop degenerates to the seam
                    // traversed both ways around the large circle.
                    if same_sense {
                        vec![(seam, true), (large_circle, !u_sense), (seam, false)]
                    } else {
                        vec![(seam, true), (large_circle, u_sense), (seam, false)]
                    }
                } else {
                    let small_circle = circle_at(small)?;
                    if same_sense {
                        vec![
                            (small_circle, u_sense),
                            (seam, true),
                            (large_circle, !u_sense),
                            (seam, false),
                        ]
                    } else {
                        vec![
                            (seam, true),
                            (large_circle, u_sense),
                            (seam, false),
                            (small_circle, !u_sense),
                        ]
                    }
                };
                let loop_ = builder.add_loop(&uses);
                face_ids.push(builder.add_face(surface, same_sense, &[loop_], tol.len));
            }
        }
    }

    builder.add_shell(&face_ids, true);
    let brep = builder.finish().map_err(RevolveError::Topology)?;
    validate(&brep).map_err(RevolveError::InvalidResult)?;
    Ok(brep)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn volume(brep: &Brep) -> f64 {
        plumb_topo::mass_properties(brep).expect("mass").volume
    }

    #[test]
    fn hollow_rectangle_revolves_to_a_pipe() {
        let profile = [
            Vec2::new(2.0, 0.0),
            Vec2::new(3.0, 0.0),
            Vec2::new(3.0, 5.0),
            Vec2::new(2.0, 5.0),
        ];
        let brep = revolve_wire(&profile, Tol::STANDARD).expect("revolve");
        assert_eq!(brep.faces.len(), 4);
        let expected = PI * (9.0 - 4.0) * 5.0;
        assert!(
            (volume(&brep) - expected).abs() / expected < 1e-12,
            "{} vs {expected}",
            volume(&brep)
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = plumb_topo::tessellate(&brep, tol).expect("tessellate");
        assert!(mesh.is_watertight());
    }

    #[test]
    fn triangle_revolves_to_a_cone() {
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(3.0, 0.0),
            Vec2::new(0.0, 4.0),
        ];
        let brep = revolve_wire(&profile, Tol::STANDARD).expect("revolve");
        assert_eq!(brep.faces.len(), 2);
        let expected = PI * 9.0 * 4.0 / 3.0;
        assert!(
            (volume(&brep) - expected).abs() / expected < 1e-12,
            "{} vs {expected}",
            volume(&brep)
        );
    }

    #[test]
    fn rectangle_on_the_axis_revolves_to_a_solid_cylinder() {
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let brep = revolve_wire(&profile, Tol::STANDARD).expect("revolve");
        assert_eq!(brep.faces.len(), 3);
        let expected = PI * 4.0 * 3.0;
        assert!(
            (volume(&brep) - expected).abs() / expected < 1e-12,
            "{} vs {expected}",
            volume(&brep)
        );
    }

    #[test]
    fn clockwise_and_axis_crossing_profiles_are_rejected() {
        let clockwise = [
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 5.0),
            Vec2::new(3.0, 5.0),
            Vec2::new(3.0, 0.0),
        ];
        assert!(matches!(
            revolve_wire(&clockwise, Tol::STANDARD),
            Err(RevolveError::ClockwiseProfile)
        ));
        let crossing = [
            Vec2::new(-1.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(-1.0, 3.0),
        ];
        assert!(matches!(
            revolve_wire(&crossing, Tol::STANDARD),
            Err(RevolveError::CrossesAxis)
        ));
    }
}
