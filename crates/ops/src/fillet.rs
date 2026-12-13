//! Edge fillets on straight, planar-faced edges: convex rounds and
//! concave (reflex) rounds.
//!
//! A fillet replaces a straight edge shared by two planar faces with a
//! cylindrical face tangent to both. On a convex edge the material to
//! remove is the corner prism between the edge, the two tangent lines in
//! the adjacent faces, and the arc joining them. On a reflex (concave)
//! edge the same prism shape is added instead: its cross-section is the
//! corner region between the two face planes beyond the tangent arc
//! (bounded by the edge, the two tangent segments in the face planes,
//! and the arc), with the cylinder centre on the empty (notch) side of
//! the edge rather than inside the material. Either way the prism is
//! built directly as a B-rep (two planar side faces in the adjacent face
//! planes, two planar end caps, and one true cylindrical face) to fix
//! the exact fillet geometry. A direct arrangement difference with that
//! tool was tried first for the convex case, but the tangent seams where
//! the cylinder meets the adjacent planes have no sign change for the
//! marching intersector to seed, and the coincident end-cap planes leave
//! sliver pieces that fail stitching, so the result is instead assembled
//! from exact face pieces (adjacent faces clipped at the tangent lines,
//! endpoint faces with the corner replaced along the arc, other faces
//! unchanged, plus the tool's cylindrical face) and stitched with the
//! same engine the chamfer uses. The assembly is identical in form for
//! a round: clipping each adjacent face at its tangent line drops the
//! strip that the prism shares with the face (internal after the union),
//! and the endpoint faces gain the prism's end-cap region where the arc
//! replaces the reflex corner chain.
//!
//! Limits of this slice: the edge must be straight, both adjacent faces
//! planar, exactly two faces must meet at the edge, the dihedral must be
//! convex or reflex (a flat 180-degree edge is degenerate), the tangent
//! lines must lie inside both faces, and faces meeting
//! the edge endpoints must be planar and not parallel to the edge. The
//! endpoint faces can be slanted at any dihedral to the edge (as on a box
//! their caps are perpendicular, but a slanted end plane cuts the fillet
//! cylinder in a conic — an ellipse — whose sample polyline bounds the
//! end face and the cylinder face, exactly as the circular arc does in
//! the perpendicular case); all endpoint faces at one end must lie in a
//! single plane, and the tangent/endpoint intersections must lie on the
//! boundary edges incident to the edge endpoints, so no corner patch
//! beyond that single trim is needed. Other faces are kept unchanged, so
//! the removal prism must not reach any face beyond the adjacent and
//! endpoint faces. One sequential exception: when the edge was trimmed
//! back along its line by a previous fillet sharing a corner, the
//! previous fillet's cylindrical face may be the endpoint face at the
//! trimmed vertex; it is then kept clipped to the perpendicular cap
//! plane through that vertex and a flat cap piece closes the prism
//! there (the multi-edge corner semantics documented on
//! [`fillet_edges_variable`]). The exception to that exception: at a
//! trihedral corner where three mutually perpendicular edges are
//! filleted at one equal radius, the third fillet instead closes the
//! corner with a spherical patch (radius `r`, centred at distance `r`
//! from all three corner planes, bounded by the three
//! sphere/cylinder arcs); the prior cylinder at the vertex is clipped
//! at the sphere-centre plane, the second fillet's flat cap and the
//! beyond-cap strips are dropped, and the second cylinder keeps its
//! end arc as the patch boundary. A planar piece in an adjacent face's
//! plane at such a vertex -- a beyond-cap strip split off that face
//! by the same previous fillet -- is likewise not a cap-determining
//! endpoint face and is kept clipped to the beyond-cap side.
//!
//! A second configuration is supported: a full circular rim edge between
//! one planar cap and one cylindrical or conical face whose axis is
//! perpendicular to the cap plane and passes through the circle centre
//! (the rim of a `cylinder_brep`, of a `cone_brep` frustum, of a revolved
//! tube, of a stepped shaft's shoulder, ...). The fillet surface is the
//! corresponding torus patch (minor radius `r`, major radius the radial
//! coordinate of the arc centre in the meridian cross-section —
//! `R ± r` for a cylinder, and shifted by the cone generatrix angle for
//! a cone); there are no endpoint caps because the edge is closed. Both
//! the convex case (an external rim, or a bore rim in a tube) and the
//! reflex case (a boss or shoulder base) follow from the same
//! cross-section signs. Every other rim shape keeps the errors of the
//! straight path above (in particular a non-perpendicular or
//! non-coaxial cylinder/cone-plane rim still reports
//! [`FilletError::NonPlanarFace`]).

use std::fmt;

use plumb_geom::{
    Circle, Curve, CurveSamples, Cylinder, Ellipse, Line, Plane, Sphere, Surface, Torus,
};
use plumb_math::{Tol, Vec2, Vec3};
use plumb_topo::{
    Brep, BrepBuilder, CurveGeom, EdgeId, FaceId, SurfaceGeom, SurfaceId, ValidateError, VertexId,
    validate,
};

use crate::bsp::{Polygon, stitch};

/// Why a fillet failed.
#[derive(Clone, Debug, PartialEq)]
pub enum FilletError {
    DanglingReference,
    /// A face meeting the edge is not planar.
    NonPlanarFace {
        face: FaceId,
    },
    /// The edge has other than two adjacent faces, or is degenerate.
    DegenerateEdge,
    /// The edge curve is not a straight line.
    NonStraightEdge,
    /// The dihedral at the edge is neither convex nor reflex: the two
    /// faces step to opposite sides of each other's planes. (Reflex
    /// edges are accepted as rounds; a flat 180-degree edge is
    /// [`DegenerateEdge`](Self::DegenerateEdge) instead.)
    NonConvex,
    /// The radius was not positive and finite.
    InvalidRadius {
        value: f64,
    },
    /// The tangent points fall outside an adjacent face (or on its boundary).
    RadiusTooLarge {
        radius: f64,
    },
    /// An adjacent face has more than one loop.
    MultiLoopFace {
        face: FaceId,
    },
    /// The result (or the removal tool) failed validation.
    InvalidResult(Vec<ValidateError>),
}

impl fmt::Display for FilletError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingReference => write!(f, "dangling B-rep reference"),
            Self::NonPlanarFace { face } => write!(f, "face {} is not planar", face.0),
            Self::DegenerateEdge => write!(f, "degenerate fillet edge"),
            Self::NonStraightEdge => write!(f, "fillet edge is not straight"),
            Self::NonConvex => write!(f, "fillet edge is neither convex nor reflex"),
            Self::InvalidRadius { value } => {
                write!(f, "fillet radius {value} must be positive and finite")
            }
            Self::RadiusTooLarge { radius } => {
                write!(f, "fillet radius {radius} reaches outside an adjacent face")
            }
            Self::MultiLoopFace { face } => write!(f, "face {} has multiple loops", face.0),
            Self::InvalidResult(errors) => {
                write!(f, "the fillet result is invalid: ")?;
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

impl std::error::Error for FilletError {}

/// One adjacent face of the filleted edge, prepared for checks and tooling.
struct AdjacentFace {
    index: usize,
    /// The face's stored surface geometry (reused verbatim in the tool so the
    /// boolean sees exactly coincident planes).
    surface: SurfaceGeom,
    same_sense: bool,
    /// Outward unit normal.
    normal: Vec3,
    /// Direction from the edge line into this face, perpendicular to the edge.
    /// From the loop traversal: loops run counter-clockwise seen from outside,
    /// so the face interior is left of the edge direction.
    inward: Vec3,
    /// Outline of the face's single loop in 3D.
    outline: Vec<Vec3>,
}

fn loop_outline(
    brep: &Brep,
    loop_id: plumb_topo::LoopId,
    tol: Tol,
) -> Result<Vec<Vec3>, FilletError> {
    let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
    let mut outline: Vec<Vec3> = Vec::new();
    let mut coedge_id = *loop_.coedges.first().ok_or(FilletError::DegenerateEdge)?;
    for _ in 0..loop_.coedges.len() {
        let coedge = brep
            .coedge(coedge_id)
            .ok_or(FilletError::DanglingReference)?;
        let edge = brep
            .edge(coedge.edge)
            .ok_or(FilletError::DanglingReference)?;
        let curve = brep
            .curve(edge.curve)
            .ok_or(FilletError::DanglingReference)?;
        let mut samples = CurveSamples {
            curve,
            t_range: (edge.t0, edge.t1),
            max_chord_error: tol.len / 4.0,
        }
        .polyline();
        if !coedge.sense {
            samples.reverse();
        }
        if !outline.is_empty() {
            samples.remove(0);
        }
        outline.extend(samples);
        coedge_id = coedge.next;
    }
    if outline.len() > 1 && outline[0].distance(outline[outline.len() - 1]) <= tol.len {
        outline.pop();
    }
    if outline.len() < 3 {
        return Err(FilletError::DegenerateEdge);
    }
    Ok(outline)
}

fn face_outline(brep: &Brep, face_index: usize, tol: Tol) -> Result<Vec<Vec3>, FilletError> {
    let face = &brep.faces[face_index];
    if face.loops.len() != 1 {
        return Err(FilletError::MultiLoopFace {
            face: FaceId(face_index as u32),
        });
    }
    loop_outline(brep, face.loops[0], tol)
}

/// Distance from `point` to the closed outline segments (2D, projected).
fn distance_to_outline(point: Vec2, outline: &[Vec2]) -> f64 {
    let mut best = f64::INFINITY;
    for index in 0..outline.len() {
        let a = outline[index];
        let b = outline[(index + 1) % outline.len()];
        let ab = b - a;
        let length_squared = ab.dot(ab);
        let t = if length_squared == 0.0 {
            0.0
        } else {
            ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0)
        };
        best = best.min(point.distance(a + ab * t));
    }
    best
}

/// Even-odd ray casting in 2D. Boundary cases are the caller's concern
/// (`distance_to_outline` decides them).
fn point_in_outline(point: Vec2, outline: &[Vec2]) -> bool {
    let mut inside = false;
    let n = outline.len();
    for index in 0..n {
        let a = outline[index];
        let b = outline[(index + 1) % n];
        if (a.y > point.y) != (b.y > point.y) {
            let x_cross = a.x + (point.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if point.x < x_cross {
                inside = !inside;
            }
        }
    }
    inside
}

/// Distance from a point to a 3D segment.
fn point_segment_distance(point: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let length_squared = ab.length_squared();
    let t = if length_squared == 0.0 {
        0.0
    } else {
        ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0)
    };
    point.distance(a + ab * t)
}

/// Radial frame of the fillet arc: `side` completes the unit frame
/// `(n1, side)` in the plane perpendicular to the edge, and the sweep
/// rotates `n1` to `n2` inside the material.
fn radial_frame(n1: Vec3, n2: Vec3) -> Result<(Vec3, f64), FilletError> {
    let dot = n1.dot(n2).clamp(-1.0, 1.0);
    let side = (n2 - n1 * dot)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    Ok((side, dot.acos()))
}

/// Intersect the fillet centre line (through `centre_start` along `axis`)
/// with a plane through `plane_point` with unit normal `plane_normal`.
fn axis_plane_point(
    centre_start: Vec3,
    axis: Vec3,
    plane_point: Vec3,
    plane_normal: Vec3,
    tol: Tol,
) -> Result<Vec3, FilletError> {
    let denominator = axis.dot(plane_normal);
    if denominator.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let s = (plane_point - centre_start).dot(plane_normal) / denominator;
    Ok(centre_start + axis * s)
}

/// One point of the trimmed fillet boundary: the cylinder point at arc
/// angle `phi` (from `n1` toward `n2`) that also lies in the endpoint
/// plane. Solving `plane_normal . (centre + axis*s + r*radial(phi)) =
/// plane_normal . plane_point` for `s` gives the point directly; for a
/// plane perpendicular to the edge `s` is constant and this is the
/// circular arc, otherwise the locus is the plane–cylinder conic
/// (an ellipse) traced as `phi` runs over the sweep.
#[allow(clippy::too_many_arguments)]
fn conic_point(
    centre_start: Vec3,
    axis: Vec3,
    n1: Vec3,
    side: Vec3,
    radius: f64,
    plane_point: Vec3,
    plane_normal: Vec3,
    phi: f64,
    tol: Tol,
) -> Result<Vec3, FilletError> {
    let denominator = axis.dot(plane_normal);
    if denominator.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let radial = n1 * phi.cos() + side * phi.sin();
    let s = ((plane_point - centre_start).dot(plane_normal) - radius * radial.dot(plane_normal))
        / denominator;
    Ok(centre_start + axis * s + radial * radius)
}

/// Point where one tangent line (`centre_start + axis*s + n*radius`)
/// meets an endpoint plane; `phi = 0` (`n1`) or `phi = sweep` (`n2`) of
/// [`conic_point`], inlined so callers have the corner points before any
/// sampling density is chosen.
#[allow(clippy::too_many_arguments)]
fn tangent_plane_point(
    centre_start: Vec3,
    axis: Vec3,
    normal: Vec3,
    radius: f64,
    plane_point: Vec3,
    plane_normal: Vec3,
    tol: Tol,
) -> Result<Vec3, FilletError> {
    let denominator = axis.dot(plane_normal);
    if denominator.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let s = ((plane_point - centre_start).dot(plane_normal) - radius * normal.dot(plane_normal))
        / denominator;
    Ok(centre_start + axis * s + normal * radius)
}

/// Segment count keeping a circular arc's sagitta at or below a quarter
/// of the model tolerance (shared by the arc and conic samplers).
fn arc_segment_count(sweep: f64, radius: f64, tol: Tol) -> usize {
    let ratio = (tol.len / 4.0) / radius;
    let max_theta = if ratio >= 1.0 {
        std::f64::consts::PI
    } else {
        2.0 * (1.0 - ratio).acos()
    };
    ((sweep / max_theta).ceil() as usize).clamp(1, MAX_ARC_SEGMENTS)
}

/// Sample the plane–cylinder conic with `segments` chords, endpoints
/// (the two tangent/plane intersections) included.
#[allow(clippy::too_many_arguments)]
fn conic_points_with_segments(
    centre_start: Vec3,
    axis: Vec3,
    n1: Vec3,
    n2: Vec3,
    radius: f64,
    plane_point: Vec3,
    plane_normal: Vec3,
    tol: Tol,
    segments: usize,
) -> Result<Vec<Vec3>, FilletError> {
    let (side, sweep) = radial_frame(n1, n2)?;
    (0..=segments)
        .map(|k| {
            conic_point(
                centre_start,
                axis,
                n1,
                side,
                radius,
                plane_point,
                plane_normal,
                sweep * k as f64 / segments as f64,
                tol,
            )
        })
        .collect::<Result<Vec<Vec3>, FilletError>>()
}

/// Segment count for one conic: the arc count, doubled (capped at
/// [`MAX_ARC_SEGMENTS`]) while a chord's midpoint deviation from the
/// true conic exceeds a quarter tolerance. The deviation is sampled at
/// the doubled resolution, whose odd points are the exact midpoints.
#[allow(clippy::too_many_arguments)]
fn conic_segment_count(
    centre_start: Vec3,
    axis: Vec3,
    n1: Vec3,
    n2: Vec3,
    radius: f64,
    plane_point: Vec3,
    plane_normal: Vec3,
    tol: Tol,
) -> Result<usize, FilletError> {
    let (_, sweep) = radial_frame(n1, n2)?;
    let mut segments = arc_segment_count(sweep, radius, tol);
    loop {
        if segments >= MAX_ARC_SEGMENTS {
            return Ok(MAX_ARC_SEGMENTS);
        }
        let coarse = conic_points_with_segments(
            centre_start,
            axis,
            n1,
            n2,
            radius,
            plane_point,
            plane_normal,
            tol,
            segments,
        )?;
        let fine = conic_points_with_segments(
            centre_start,
            axis,
            n1,
            n2,
            radius,
            plane_point,
            plane_normal,
            tol,
            segments * 2,
        )?;
        let worst = (0..segments)
            .map(|k| point_segment_distance(fine[2 * k + 1], coarse[k], coarse[k + 1]))
            .fold(0.0f64, f64::max);
        if worst <= tol.len / 4.0 {
            return Ok(segments);
        }
        segments = (segments * 2).min(MAX_ARC_SEGMENTS);
    }
}

/// The plane trimming the removal tool (and the fillet) at one edge end:
/// the endpoint face's own surface and sense, or a perpendicular plane
/// through the vertex when no other face meets the vertex.
struct EndCap {
    plane_point: Vec3,
    /// Unit normal of the stored plane (not necessarily outward).
    plane_normal: Vec3,
    surface: SurfaceGeom,
    same_sense: bool,
    /// True when no planar endpoint face determined the plane and the
    /// perpendicular fallback through the vertex was used instead.
    fallback: bool,
}

/// A spherical corner patch for the canonical trihedral corner: three
/// mutually perpendicular edges filleted at one equal radius (the box
/// corner). The sphere of that radius centred at `centre` (at distance
/// `r` from all three corner planes) is tangent to all three fillet
/// cylinders, and the patch is bounded by the three sphere/cylinder
/// circles through the tangent points. Detected in the artificial-cap
/// path of `fillet_edge`; every other corner keeps the flat cap.
struct SphereCorner {
    centre: Vec3,
    /// Outward direction at the patch centre (sum of the three corner
    /// plane outward normals, normalised).
    outward: Vec3,
    /// Cylinder endpoint face at the trimmed vertex, clipped to the
    /// plane through `centre` perpendicular to its own axis.
    prior_face: usize,
    prior_keep_dir: Vec3,
    /// Flat artificial-cap face(s) from the second fillet at this
    /// corner, dropped so the sphere patch replaces them.
    flat_cap_faces: Vec<usize>,
    /// Sampled arc from the prior cylinder's tangent point to the third
    /// tangent point (`centre + r * third_dir`), endpoints included.
    prior_arc: Vec<Vec3>,
    /// Patch boundary ring: current-cylinder arc, then the other two
    /// sphere/cylinder arcs.
    ring: Vec<Vec3>,
    surface: Sphere,
}

/// Sample the minor arc on the sphere of radius `radius` about `centre`
/// from unit direction `from` to unit direction `to` (slerp), endpoints
/// included. These arcs lie on both the sphere and a fillet cylinder
/// whose axis passes through `centre`, since that intersection is the
/// circle in the plane through `centre` perpendicular to the axis.
fn sphere_arc_points(
    centre: Vec3,
    from: Vec3,
    to: Vec3,
    radius: f64,
    segments: usize,
) -> Vec<Vec3> {
    let dot = from.dot(to).clamp(-1.0, 1.0);
    let angle = dot.acos();
    let sin_angle = angle.sin();
    let degenerate_span = sin_angle.abs() <= f64::EPSILON; // numeric-const: degenerate arc span guard (zero angle)
    let segments = segments.max(1);
    (0..=segments)
        .map(|k| {
            let t = k as f64 / segments as f64;
            let dir = if degenerate_span {
                from
            } else {
                from * ((1.0 - t) * angle).sin() / sin_angle + to * (t * angle).sin() / sin_angle
            };
            centre + dir * radius
        })
        .collect()
}

/// Direction from the edge interior toward the side of `cap_normal`'s
/// plane that lies beyond the given end (`is_start` selects the start
/// end, whose beyond side is opposite the edge direction `axis`).
/// Used to keep the portions of faces that lie beyond an endpoint cap.
fn beyond_cap_dir(cap_normal: Vec3, axis: Vec3, is_start: bool) -> Vec3 {
    let aligned = cap_normal
        * if cap_normal.dot(axis) >= 0.0 {
            1.0
        } else {
            -1.0
        };
    if is_start { -aligned } else { aligned }
}

/// Build the corner-removal prism for one convex edge, or the identical
/// shaped addition prism for a reflex edge (`reflex == true`: the centre
/// line lies on the empty side, the radial directions from the centre
/// line to the tangent points are `-n1`/`-n2`, and the two planar side
/// faces point opposite the adjacent faces' outward normals because the
/// prism sits on the empty side of those planes).
///
/// Vertices: `0=P_start, 1=Q1_start, 2=Q2_start, 3=P_end, 4=Q1_end,
/// 5=Q2_end` where `P` is on the edge line and `Q1`/`Q2` are the points
/// where the two tangent lines meet the endpoint planes (the tangent
/// points themselves when those planes are perpendicular to the edge).
/// Faces: two planar quadrilaterals in the adjacent face planes, two
/// planar end caps in the endpoint planes, and the cylindrical fillet
/// face (radius `r` about the centre line), bounded
/// at each end by the plane–cylinder conic through the `Q` points — a
/// circular arc for a perpendicular plane, an elliptical arc otherwise.
/// Face orderings below assume the caller ordered the faces so
/// `(a1 x a2) . e < 0`, which holds for the box pattern and every rigid
/// rotation of it. `mid_start`/`mid_end` are the conic midpoints (at
/// half sweep), used to orient the elliptical arcs.
#[allow(clippy::too_many_arguments)]
fn removal_tool(
    start: Vec3,
    end: Vec3,
    axis: Vec3,
    first: &AdjacentFace,
    second: &AdjacentFace,
    radial_first: Vec3,
    radial_second: Vec3,
    reflex: bool,
    centre_offset: Vec3,
    radius: f64,
    tol: Tol,
    start_cap: &EndCap,
    end_cap: &EndCap,
    t1_start: Vec3,
    t2_start: Vec3,
    t1_end: Vec3,
    t2_end: Vec3,
    mid_start: Vec3,
    mid_end: Vec3,
) -> Result<Brep, FilletError> {
    let n1 = radial_first;
    let n2 = radial_second;
    let centre_start = start + centre_offset;

    let mut builder = BrepBuilder::new();
    let points = [start, t1_start, t2_start, end, t1_end, t2_end];
    let vertices: Vec<VertexId> = points
        .iter()
        .map(|&point| builder.add_vertex(point, tol.len))
        .collect();
    let (p_s, t1_s, t2_s, p_e, t1_e, t2_e) = (
        vertices[0],
        vertices[1],
        vertices[2],
        vertices[3],
        vertices[4],
        vertices[5],
    );

    let line_edge = |builder: &mut BrepBuilder,
                     from: VertexId,
                     to: VertexId,
                     p0: Vec3,
                     p1: Vec3|
     -> Result<plumb_topo::EdgeId, FilletError> {
        let curve = builder.add_curve(
            Line::new(p0, p1 - p0)
                .ok_or(FilletError::DegenerateEdge)?
                .into(),
        );
        Ok(builder.add_edge(curve, from, to, 0.0, p0.distance(p1), tol.len))
    };

    let e_pt1_s = line_edge(&mut builder, p_s, t1_s, points[0], points[1])?;
    let e_pt2_s = line_edge(&mut builder, p_s, t2_s, points[0], points[2])?;
    let e_pt1_e = line_edge(&mut builder, p_e, t1_e, points[3], points[4])?;
    let e_pt2_e = line_edge(&mut builder, p_e, t2_e, points[3], points[5])?;
    let e_t1_ax = line_edge(&mut builder, t1_s, t1_e, points[1], points[4])?;
    let e_t2_ax = line_edge(&mut builder, t2_s, t2_e, points[2], points[5])?;
    let e_p_ax = line_edge(&mut builder, p_s, p_e, points[0], points[3])?;

    // Trim edges where the cylinder meets an endpoint plane, from Q1 to
    // Q2 along the minor arc facing the edge vertex. A plane
    // perpendicular to the edge gives the circular arc of the original
    // slice (frame from the Q1 radial toward Q2, so Q1 is at t=0 and Q2
    // at t=sweep). A slanted plane gives an ellipse: its centre is where
    // the centre line pierces the plane, its minor semi-axis (length r)
    // lies along the in-plane direction perpendicular to the edge, and
    // its major semi-axis (length r/|axis.m|) lies along the in-plane
    // component of the edge direction. The frame is flipped when needed
    // so the parameter runs from Q1 through the conic midpoint to Q2.
    #[allow(clippy::too_many_arguments)]
    let conic_edge = |builder: &mut BrepBuilder,
                      cap: &EndCap,
                      from_v: VertexId,
                      to_v: VertexId,
                      from_p: Vec3,
                      to_p: Vec3,
                      mid_p: Vec3|
     -> Result<plumb_topo::EdgeId, FilletError> {
        let m = cap.plane_normal;
        let centre = axis_plane_point(centre_start, axis, cap.plane_point, m, tol)?;
        let cos_plane = axis.dot(m);
        if cos_plane.abs() >= 1.0 - tol.ang {
            let dot = n1.dot(n2).clamp(-1.0, 1.0);
            let side = (n2 - n1 * dot)
                .normalized()
                .ok_or(FilletError::DegenerateEdge)?;
            let circle = Circle {
                center: centre,
                u_axis: n1,
                v_axis: side,
                radius,
            };
            let sweep = dot.acos();
            if (circle.eval(0.0) - from_p).length() > tol.len * 4.0
                || (circle.eval(sweep) - to_p).length() > tol.len * 4.0
            {
                return Err(FilletError::DegenerateEdge);
            }
            let curve = builder.add_curve(CurveGeom::Circle(circle));
            return Ok(builder.add_edge(curve, from_v, to_v, 0.0, sweep, tol.len));
        }
        let major_dir = (axis - m * cos_plane)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?;
        let mut minor_dir = m
            .cross(major_dir)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?;
        let major = radius / cos_plane.abs();
        let wrap_pi = |angle: f64| {
            (angle + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI
        };
        let eccentric = |minor: Vec3, point: Vec3| {
            ((point - centre).dot(minor) / radius).atan2((point - centre).dot(major_dir) / major)
        };
        let t_mid = eccentric(minor_dir, mid_p);
        let t_from = eccentric(minor_dir, from_p);
        if wrap_pi(t_mid - t_from) < 0.0 {
            minor_dir = -minor_dir;
        }
        let ellipse = Ellipse {
            center: centre,
            u_axis: major_dir,
            v_axis: minor_dir,
            a: major,
            b: radius,
        };
        let t0 = eccentric(minor_dir, from_p);
        let delta = wrap_pi(eccentric(minor_dir, to_p) - t0);
        if delta <= 0.0 {
            return Err(FilletError::DegenerateEdge);
        }
        if (ellipse.eval(t0) - from_p).length() > tol.len * 4.0
            || (ellipse.eval(t0 + delta) - to_p).length() > tol.len * 4.0
        {
            return Err(FilletError::DegenerateEdge);
        }
        let curve = builder.add_curve(CurveGeom::Ellipse(ellipse));
        Ok(builder.add_edge(curve, from_v, to_v, t0, t0 + delta, tol.len))
    };
    let arc_s = conic_edge(
        &mut builder,
        start_cap,
        t1_s,
        t2_s,
        t1_start,
        t2_start,
        mid_start,
    )?;
    let arc_e = conic_edge(&mut builder, end_cap, t1_e, t2_e, t1_end, t2_end, mid_end)?;

    let mut face_ids = Vec::with_capacity(5);

    // Planar side faces in the adjacent face planes. For a convex edge
    // the removal prism sits on the material side of each plane, so its
    // outward there is the original face's outward normal. For a reflex
    // edge the addition prism sits on the empty side, so outward is the
    // opposite normal. The loop windings are unchanged: the reflex
    // pairing of in-face directions to edge traversals is the mirror of
    // the convex one, so the same windings already run counter-clockwise
    // seen from the flipped outward side (verified by the tool's
    // positive-volume check below); only the senses flip.
    let surface1 = builder.add_surface(first.surface);
    let loop1 = builder.add_loop(&[
        (e_p_ax, true),
        (e_pt1_e, true),
        (e_t1_ax, false),
        (e_pt1_s, false),
    ]);
    let sense1 = if reflex {
        !first.same_sense
    } else {
        first.same_sense
    };
    face_ids.push(builder.add_face(surface1, sense1, &[loop1], tol.len));

    let surface2 = builder.add_surface(second.surface);
    let loop2 = builder.add_loop(&[
        (e_pt2_s, true),
        (e_t2_ax, true),
        (e_pt2_e, false),
        (e_p_ax, false),
    ]);
    let sense2 = if reflex {
        !second.same_sense
    } else {
        second.same_sense
    };
    face_ids.push(builder.add_face(surface2, sense2, &[loop2], tol.len));

    // Cylindrical face. Its surface normal points radially out of the axis,
    // but the tool's outward normal on this face points toward the axis (the
    // tool is the material outside the fillet cylinder in both the convex
    // and reflex cases), hence reversed sense in the tool; the assembled
    // result flips it back for a convex fillet and keeps it for a round.
    let cylinder = Cylinder::new(centre_start, axis, radius).ok_or(FilletError::DegenerateEdge)?;
    let lat_surface = builder.add_surface(SurfaceGeom::Cylinder(cylinder));
    let cyl_loop = builder.add_loop(&[
        (e_t1_ax, true),
        (arc_e, true),
        (e_t2_ax, false),
        (arc_s, false),
    ]);
    face_ids.push(builder.add_face(lat_surface, false, &[cyl_loop], tol.len));

    // End caps in the endpoint planes (perpendicular to the edge only in
    // the original box/prism slice).
    let start_surface = builder.add_surface(start_cap.surface);
    let start_loop = builder.add_loop(&[(e_pt1_s, true), (arc_s, true), (e_pt2_s, false)]);
    face_ids.push(builder.add_face(start_surface, start_cap.same_sense, &[start_loop], tol.len));

    let end_surface = builder.add_surface(end_cap.surface);
    let end_loop = builder.add_loop(&[(e_pt2_e, true), (arc_e, false), (e_pt1_e, false)]);
    face_ids.push(builder.add_face(end_surface, end_cap.same_sense, &[end_loop], tol.len));

    builder.add_shell(&face_ids, true);
    let tool = builder.finish().map_err(|_| FilletError::DegenerateEdge)?;
    validate(&tool).map_err(FilletError::InvalidResult)?;
    // A positive volume confirms every loop is outward as intended.
    let volume = plumb_topo::mass_properties(&tool)
        .map(|mass| mass.volume)
        .unwrap_or(0.0);
    if volume.partial_cmp(&(0.0)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::DegenerateEdge);
    }
    Ok(tool)
}

fn map_boolean(error: crate::boolean::BooleanError) -> FilletError {
    match error {
        crate::boolean::BooleanError::InvalidResult(errors) => FilletError::InvalidResult(errors),
        crate::boolean::BooleanError::NonPlanarFace { face } => FilletError::NonPlanarFace { face },
        _ => FilletError::DegenerateEdge,
    }
}

/// Newell's method normal of a polygon ring.
fn newell_normal(points: &[Vec3]) -> Vec3 {
    let mut normal = Vec3::ZERO;
    for index in 0..points.len() {
        let a = points[index];
        let b = points[(index + 1) % points.len()];
        normal.x += (a.y - b.y) * (a.z + b.z);
        normal.y += (a.z - b.z) * (a.x + b.x);
        normal.z += (a.x - b.x) * (a.y + b.y);
    }
    normal
}

/// Sutherland-Hodgman clip of a polygon to `dot(keep_dir, p - plane_point) >= 0`.
fn clip_keep(polygon: &[Vec3], plane_point: Vec3, keep_dir: Vec3) -> Vec<Vec3> {
    let mut out: Vec<Vec3> = Vec::with_capacity(polygon.len() + 1);
    let n = polygon.len();
    for index in 0..n {
        let current = polygon[index];
        let previous = polygon[(index + n - 1) % n];
        let d_current = keep_dir.dot(current - plane_point);
        let d_previous = keep_dir.dot(previous - plane_point);
        let current_in = d_current >= 0.0;
        let previous_in = d_previous >= 0.0;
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

/// Drop consecutive duplicate points (within tolerance) of a ring and
/// a closing repeat of the first point. Plane clips emit a clip
/// intersection coincident with an on-plane outline vertex; those
/// zero-length ring segments break stitching. A ring left with fewer
/// than three points (e.g. a beyond-cap strip that is only the cap
/// line itself) has no area and is dropped by the caller.
fn dedupe_ring(points: &[Vec3], tol: Tol) -> Vec<Vec3> {
    let mut out: Vec<Vec3> = Vec::with_capacity(points.len());
    for &point in points {
        if out
            .last()
            .is_none_or(|last: &Vec3| last.distance(point) > tol.len)
        {
            out.push(point);
        }
    }
    if out.len() > 1 && out[0].distance(*out.last().expect("nonempty")) <= tol.len {
        out.pop();
    }
    out
}

/// Cap on arc sample segments in assembled fillet faces.
const MAX_ARC_SEGMENTS: usize = 256;

/// Cut the corner at `vertex` off an endpoint face outline: the tangent
/// points `t1`/`t2` lie on the outline, and the chain between them passing
/// through `vertex` is replaced by the trim points (`arc_t1_to_t2` given in
/// tangent order, endpoints included; a circular arc for a perpendicular
/// endpoint plane, the plane–cylinder conic otherwise). Every station on
/// the corner chain between `t1` and `vertex` (resp. `vertex` and `t2`)
/// must lie on that straight segment: a bend there means a tangent point
/// fell past the next endpoint-face vertex, where the fillet would need
/// a further corner patch, so the config is rejected as degenerate.
fn corner_cut_outline(
    outline: &[Vec3],
    vertex: Vec3,
    t1: Vec3,
    t2: Vec3,
    arc_t1_to_t2: &[Vec3],
    tol: Tol,
) -> Result<Vec<Vec3>, FilletError> {
    let n = outline.len();
    let mut stations: Vec<(f64, Vec3)> = outline
        .iter()
        .enumerate()
        .map(|(index, &point)| (index as f64, point))
        .collect();
    let locate = |point: Vec3| -> Result<(f64, Vec3), FilletError> {
        let mut best: Option<(f64, f64)> = None;
        for index in 0..n {
            let a = outline[index];
            let b = outline[(index + 1) % n];
            let ab = b - a;
            let length_squared = ab.length_squared();
            if length_squared == 0.0 {
                continue;
            }
            let t = ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0);
            let distance = (a + ab * t).distance(point);
            if best.is_none_or(|(best_distance, _)| distance < best_distance) {
                best = Some((distance, index as f64 + t));
            }
        }
        match best {
            Some((distance, position)) if distance <= tol.len * 4.0 => Ok((position, point)),
            _ => Err(FilletError::DegenerateEdge),
        }
    };
    for tangent in [t1, t2] {
        let (position, point) = locate(tangent)?;
        if let Some(existing) = stations
            .iter_mut()
            .find(|(_, station_point)| station_point.distance(point) <= tol.len)
        {
            existing.1 = point;
        } else {
            stations.push((position, point));
        }
    }
    stations.sort_by(|a, b| a.0.total_cmp(&b.0));
    let find_station = |point: Vec3| {
        stations
            .iter()
            .position(|&(_, station_point)| station_point.distance(point) <= tol.len)
            .ok_or(FilletError::DegenerateEdge)
    };
    let i_t1 = find_station(t1)?;
    let i_t2 = find_station(t2)?;
    let i_vertex = find_station(vertex)?;
    let m = stations.len() as i32;
    // Direction from t1 whose chain passes the corner vertex first is the
    // corner chain; walk the other way for the long way around.
    let mut forward_passes_vertex = false;
    let mut index = i_t1 as i32;
    loop {
        index = (index + 1).rem_euclid(m);
        if index as usize == i_t2 {
            break;
        }
        if index as usize == i_vertex {
            forward_passes_vertex = true;
            break;
        }
    }
    let step: i32 = if forward_passes_vertex { -1 } else { 1 };
    // Corner-chain collinearity guard (see the doc comment): walk from
    // t1 opposite to the long way around and check both halves.
    let corner_step: i32 = -step;
    let mut corner_chain: Vec<usize> = vec![i_t1];
    let mut index = i_t1 as i32;
    loop {
        index = (index + corner_step).rem_euclid(m);
        corner_chain.push(index as usize);
        if index as usize == i_t2 {
            break;
        }
        if corner_chain.len() > stations.len() + 1 {
            return Err(FilletError::DegenerateEdge);
        }
    }
    let vertex_at = corner_chain
        .iter()
        .position(|&station| station == i_vertex)
        .ok_or(FilletError::DegenerateEdge)?;
    let vertex_station = stations[i_vertex].1;
    for &station in &corner_chain[1..vertex_at] {
        if point_segment_distance(stations[station].1, t1, vertex_station) > tol.len * 4.0 {
            return Err(FilletError::DegenerateEdge);
        }
    }
    for &station in &corner_chain[vertex_at + 1..corner_chain.len() - 1] {
        if point_segment_distance(stations[station].1, vertex_station, t2) > tol.len * 4.0 {
            return Err(FilletError::DegenerateEdge);
        }
    }
    let mut out: Vec<Vec3> = Vec::new();
    let mut index = i_t1 as i32;
    out.push(stations[index as usize].1);
    loop {
        index = (index + step).rem_euclid(m);
        if index as usize == i_t2 {
            break;
        }
        out.push(stations[index as usize].1);
        if out.len() > stations.len() + 2 {
            return Err(FilletError::DegenerateEdge);
        }
    }
    out.push(stations[i_t2].1);
    for point in arc_t1_to_t2
        .iter()
        .skip(1)
        .take(arc_t1_to_t2.len().saturating_sub(2))
        .rev()
    {
        out.push(*point);
    }
    // Start the ring at the outline point farthest from the cut corner.
    // Ear clipping (used for planar faces) scans from the first vertex;
    // starting instead at a tangent point fans its diagonals onto the
    // cylinder face's own zip diagonals along the end arc, which breaks
    // mesh watertightness. Starting at the far corner avoids that fan.
    if let Some(far_index) = out
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| a.distance(vertex).total_cmp(&b.distance(vertex)))
        .map(|(index, _)| index)
    {
        out.rotate_left(far_index);
    }
    Ok(out)
}

/// Outline of the union of coplanar endpoint faces in one group (faces
/// whose loops are consistently oriented, as parts of one boundary
/// surface). Boolean results commonly split an endpoint face into
/// several coplanar pieces along the cutting planes; the union boundary
/// is the set of directed outline sub-segments not cancelled by an
/// opposite sub-segment from a neighbouring piece, chained head to tail.
/// Edges are split at every outline vertex lying on them so shared
/// partial segments cancel exactly. Anything but a single chain —
/// disjoint pieces, a pinch point, duplicate overlaps — is degenerate
/// for the fillet assembly.
fn merged_coplanar_outline(outlines: &[Vec<Vec3>], tol: Tol) -> Result<Vec<Vec3>, FilletError> {
    let mut points: Vec<Vec3> = Vec::new();
    let index_of = |point: Vec3, points: &mut Vec<Vec3>| -> u32 {
        if let Some(existing) = points
            .iter()
            .position(|&candidate| candidate.distance(point) <= tol.len * 4.0)
        {
            existing as u32
        } else {
            points.push(point);
            (points.len() - 1) as u32
        }
    };
    // Register every outline vertex first so splits can use them all.
    let registered: Vec<Vec<u32>> = outlines
        .iter()
        .map(|outline| {
            outline
                .iter()
                .map(|&point| index_of(point, &mut points))
                .collect()
        })
        .collect();
    let mut directed: std::collections::BTreeMap<(u32, u32), i32> =
        std::collections::BTreeMap::new();
    for (outline, ids) in outlines.iter().zip(&registered) {
        let n = outline.len();
        for index in 0..n {
            let a = outline[index];
            let b = outline[(index + 1) % n];
            let ab = b - a;
            let length_squared = ab.length_squared();
            if length_squared == 0.0 {
                continue;
            }
            let mut chain: Vec<(u32, f64)> = vec![(ids[index], 0.0), (ids[(index + 1) % n], 1.0)];
            for (candidate_index, &candidate) in points.iter().enumerate() {
                let t = (candidate - a).dot(ab) / length_squared;
                if t <= 0.0 || t >= 1.0 {
                    continue;
                }
                if point_segment_distance(candidate, a, b) <= tol.len * 4.0 {
                    chain.push((candidate_index as u32, t));
                }
            }
            chain.sort_by(|x, y| x.1.total_cmp(&y.1));
            for window in chain.windows(2) {
                let (from, to) = (window[0].0, window[1].0);
                if from != to {
                    *directed.entry((from, to)).or_insert(0) += 1;
                }
            }
        }
    }
    let mut remaining: Vec<(u32, u32)> = Vec::new();
    for (&(from, to), &count) in &directed {
        let net = count - directed.get(&(to, from)).copied().unwrap_or(0);
        if net < 0 {
            return Err(FilletError::DegenerateEdge);
        }
        for _ in 0..net {
            remaining.push((from, to));
        }
    }
    if remaining.len() < 3 {
        return Err(FilletError::DegenerateEdge);
    }
    let start = remaining.remove(0);
    let total_edges = remaining.len() + 1;
    let mut out: Vec<Vec3> = vec![points[start.0 as usize]];
    let mut current = start.1;
    let mut steps = 1usize;
    loop {
        out.push(points[current as usize]);
        if current == start.0 {
            break;
        }
        if steps >= total_edges {
            return Err(FilletError::DegenerateEdge);
        }
        let mut matches = remaining
            .iter()
            .enumerate()
            .filter(|(_, edge)| edge.0 == current);
        let first = matches.next().ok_or(FilletError::DegenerateEdge)?;
        if matches.next().is_some() {
            return Err(FilletError::DegenerateEdge);
        }
        let edge = remaining.remove(first.0);
        current = edge.1;
        steps += 1;
    }
    if !remaining.is_empty() {
        return Err(FilletError::DegenerateEdge);
    }
    out.pop();
    Ok(out)
}

/// Which adjacent face a seam edge incident to the rim vertex belongs to:
/// its rim endpoint moves to that face's tangent circle.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RimSub {
    Cap,
    Lat,
}

/// Fillet a full circular rim edge between one planar cap and one
/// cylindrical or conical face (axis perpendicular to the cap plane
/// through the circle centre). The result is assembled exactly, by
/// rebuilding the B-rep with the cap clipped to its tangent circle, the
/// lateral face clipped to its tangent circle, and a torus patch
/// between them; the closed edge needs no endpoint caps. All other
/// faces, loops and surfaces are cloned unchanged.
///
/// Cross-section geometry, in the (radial, axial-outward) plane at the
/// rim seam point: the cap face is the line along the radial, the
/// lateral face the line along its inward generatrix direction (axial
/// for a cylinder, inclined for a cone). The torus arc centre is the
/// point at signed distance `s*r` from both lines in that plane, where
/// `s = -1` inside the material (convex) and `s = +1` in the empty
/// notch (reflex); solving the two distance equations gives the major
/// radius `(R` plus a generatrix-angle correction`)` and the axial
/// centre coordinate (for a cylinder these reduce to `R + ic*r` and
/// `il*r`). The torus face's outward sense flips between the convex
/// and reflex cases. Trims that fall outside the supported topology (a
/// third face at the seam vertex, a non-linear seam, a cap whose other
/// boundary is not a concentric circle when it has no seam in the rim
/// loop) are [`FilletError::DegenerateEdge`]; rim shapes outside the
/// stated configuration are reported by the caller as the straight
/// path reported them.
fn fillet_rim_edge(
    brep: &Brep,
    edge: EdgeId,
    radius: f64,
    tol: Tol,
    adjacent: &[usize],
    circle: Circle,
) -> Result<Brep, FilletError> {
    let edge_ref = *brep.edge(edge).ok_or(FilletError::DanglingReference)?;
    let scope_fail = |lat_index: usize| FilletError::NonPlanarFace {
        face: FaceId(lat_index as u32),
    };

    let mut cap_index: Option<usize> = None;
    let mut lat_index: Option<usize> = None;
    for &index in adjacent {
        let face = &brep.faces[index];
        let surface = brep
            .surface(face.surface)
            .ok_or(FilletError::DanglingReference)?;
        match surface {
            SurfaceGeom::Plane(_) => cap_index = Some(index),
            SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_) => lat_index = Some(index),
            _ => return Err(scope_fail(index)),
        }
    }
    let (cap_index, lat_index) = match (cap_index, lat_index) {
        (Some(cap), Some(lat)) => (cap, lat),
        _ => return Err(FilletError::DegenerateEdge),
    };
    let cap_face = &brep.faces[cap_index];
    let lat_face = &brep.faces[lat_index];
    let plane = brep
        .surface(cap_face.surface)
        .and_then(SurfaceGeom::as_plane)
        .copied()
        .ok_or(FilletError::DegenerateEdge)?;
    let lat_geom = match brep.surface(lat_face.surface) {
        Some(geom @ (SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_))) => *geom,
        _ => return Err(FilletError::DegenerateEdge),
    };
    let (lat_axis, lat_origin) = match lat_geom {
        SurfaceGeom::Cylinder(cylinder) => (cylinder.axis, cylinder.origin),
        SurfaceGeom::Cone(cone) => (cone.axis, cone.apex),
        _ => unreachable!("checked above"),
    };

    // Scope checks: outside them the straight path's error (the
    // lateral face is not planar) is preserved.
    let rim_radius = circle.radius;
    if (rim_radius.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater))
        || edge_ref.v0 != edge_ref.v1
    {
        return Err(scope_fail(lat_index));
    }
    let span = (edge_ref.t1 - edge_ref.t0).abs();
    let full_circle_tol = 1e-6; // numeric-const: full-circle span tolerance (rad)
    if (span - std::f64::consts::TAU).abs() > full_circle_tol {
        return Err(scope_fail(lat_index));
    }
    let lat_matches_rim = (circle.center - plane.origin).dot(plane.normal()).abs() <= tol.len * 4.0
        && lat_axis.dot(plane.normal()).abs() >= 1.0 - 1e-6 // numeric-const: axis perpendicularity tolerance
        && circle.normal().dot(lat_axis).abs() >= 1.0 - 1e-6 // numeric-const: circle/axis alignment tolerance
        && match lat_geom {
            SurfaceGeom::Cylinder(cylinder) => {
                (cylinder.radius - rim_radius).abs() <= tol.len * 4.0
            }
            SurfaceGeom::Cone(cone) => {
                let (uv, distance) = cone.closest_point(
                    brep.vertex(edge_ref.v0)
                        .ok_or(FilletError::DanglingReference)?
                        .point,
                );
                distance <= tol.len * 4.0
                    && (uv.y * cone.half_angle.cos() - rim_radius).abs() <= tol.len * 4.0
            }
            _ => false,
        };
    if !lat_matches_rim {
        return Err(scope_fail(lat_index));
    }
    let axis_rel = circle.center - lat_origin;
    let axis_off = axis_rel - lat_axis * axis_rel.dot(lat_axis);
    if axis_off.length() > tol.len * 4.0 {
        return Err(scope_fail(lat_index));
    }

    let rim_vertex = edge_ref.v0;
    let rim_point = brep
        .vertex(rim_vertex)
        .ok_or(FilletError::DanglingReference)?
        .point;
    let seam_radial = rim_point - circle.center;
    if (seam_radial.length() - rim_radius).abs() > tol.len * 4.0 {
        return Err(scope_fail(lat_index));
    }
    let e_r_seam = seam_radial
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;

    // Outward normals and in-face directions at the seam point, exactly
    // as in the straight path (loops run CCW seen from outside).
    let cap_out = if cap_face.same_sense {
        plane.normal()
    } else {
        -plane.normal()
    };
    let a_out = if lat_axis.dot(cap_out) >= 0.0 {
        lat_axis
    } else {
        -lat_axis
    };
    let lat_uv = lat_geom
        .invert(rim_point)
        .unwrap_or_else(|| lat_geom.closest_point(rim_point).0);
    let lat_surf_normal = lat_geom.normal(lat_uv).ok_or(FilletError::DegenerateEdge)?;
    let lat_out = if lat_face.same_sense {
        lat_surf_normal
    } else {
        -lat_surf_normal
    };
    let rim_sense = |face_index: usize| -> Result<bool, FilletError> {
        let face = &brep.faces[face_index];
        let mut found: Option<bool> = None;
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge {
                    if found.is_some() {
                        return Err(FilletError::DegenerateEdge);
                    }
                    found = Some(coedge.sense);
                }
            }
        }
        found.ok_or(FilletError::DegenerateEdge)
    };
    let cap_sense = rim_sense(cap_index)?;
    let lat_sense = rim_sense(lat_index)?;
    let tangent_dir = circle
        .derivative(edge_ref.t0)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let inward_cap = cap_out
        .cross(if cap_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let inward_lat = lat_out
        .cross(if lat_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let step_cap = inward_cap.dot(lat_out);
    let step_lat = inward_lat.dot(cap_out);
    if step_cap.abs() <= tol.ang || step_lat.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let reflex = if step_cap < 0.0 && step_lat < 0.0 {
        false
    } else if step_cap > 0.0 && step_lat > 0.0 {
        true
    } else {
        return Err(FilletError::NonConvex);
    };
    let ic_dot = inward_cap.dot(e_r_seam);
    // The cap inward direction is purely radial; the lateral inward
    // direction (the generatrix) lies in the meridian plane, so it has
    // no component along the rim tangent. (For a cylinder it is purely
    // axial; for a cone it also has a radial component.)
    let meridian_tol = 1e-6; // numeric-const: meridian-plane tolerance
    if ic_dot.abs() < 0.5 || inward_lat.dot(tangent_dir).abs() > meridian_tol {
        return Err(FilletError::DegenerateEdge);
    }

    // Tangent circles and the torus centre, from the meridian plane:
    // the arc centre sits at signed distance `s*radius` from the cap
    // plane and from the lateral surface, with `s = -1` on the material
    // side (convex) and `s = +1` on the empty side (reflex). Writing
    // the centre's (radial, axial-outward) coordinates as
    // `(rho_c, za_c)` relative to the rim circle centre, the cap
    // equation gives `za_c = s*radius` and the lateral equation
    // `(centre - rim_point) . lat_out = s*radius` then gives `rho_c`.
    // For a cylinder `lat_out` is purely radial, so this reduces to
    // `rho_c = R + ic*radius` and `za_c = il*radius`; for a cone the
    // radial component of `lat_out` (set by the generatrix angle)
    // shifts both.
    let s = if reflex { 1.0 } else { -1.0 };
    let lo_r = lat_out.dot(e_r_seam);
    let lo_z = lat_out.dot(a_out);
    if lo_r.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let za_centre = s * radius;
    let major = rim_radius + (s * radius - za_centre * lo_z) / lo_r;
    if major <= tol.len {
        return Err(FilletError::RadiusTooLarge { radius });
    }
    let cap_tangent_radius = major;
    let torus_centre = circle.center + a_out * za_centre;
    let arc_centre = torus_centre + e_r_seam * major;
    let cap_tangent_point = circle.center + e_r_seam * cap_tangent_radius;
    let lat_tangent_point = arc_centre - lat_out * (s * radius);
    let lat_tangent_radius = (lat_tangent_point - circle.center).dot(e_r_seam);
    let lat_centre = circle.center + a_out * (lat_tangent_point - circle.center).dot(a_out);
    let cap_tangent_distance = (cap_tangent_point - rim_point).dot(inward_cap);
    let lat_tangent_distance = (lat_tangent_point - rim_point).dot(inward_lat);
    if (cap_tangent_distance.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater))
        || (lat_tangent_distance.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater))
    {
        return Err(FilletError::DegenerateEdge);
    }

    // Seam edges incident to the rim vertex, by owning face. Their rim
    // endpoint moves to the owning face's tangent vertex; any other
    // incident edge (a third face, a doubly-incident closed edge) is
    // outside this assembly.
    let mut edge_owners: std::collections::BTreeMap<EdgeId, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                let owners = edge_owners.entry(coedge.edge).or_default();
                if !owners.contains(&face_index) {
                    owners.push(face_index);
                }
            }
        }
    }
    let mut seam_sub: std::collections::BTreeMap<EdgeId, RimSub> =
        std::collections::BTreeMap::new();
    let mut cap_seam_extent: Option<f64> = None;
    let mut lat_seam_extent: Option<f64> = None;
    let record_extent = |slot: &mut Option<f64>, value: f64| {
        *slot = Some(slot.map_or(value, |current: f64| current.min(value)));
    };
    for (edge_index, orig) in brep.edges.iter().enumerate() {
        let this_edge = EdgeId(edge_index as u32);
        if this_edge == edge || (orig.v0 != rim_vertex && orig.v1 != rim_vertex) {
            continue;
        }
        let Some(owners) = edge_owners.get(&this_edge) else {
            continue;
        };
        let sub = if owners.as_slice() == [cap_index] {
            RimSub::Cap
        } else if owners.as_slice() == [lat_index] {
            RimSub::Lat
        } else {
            return Err(FilletError::DegenerateEdge);
        };
        if orig.v0 == rim_vertex && orig.v1 == rim_vertex {
            return Err(FilletError::DegenerateEdge);
        }
        if !matches!(brep.curve(orig.curve), Some(CurveGeom::Line(_))) {
            return Err(FilletError::DegenerateEdge);
        }
        let other = if orig.v0 == rim_vertex {
            orig.v1
        } else {
            orig.v0
        };
        let other_point = brep
            .vertex(other)
            .ok_or(FilletError::DanglingReference)?
            .point;
        match sub {
            RimSub::Cap => {
                let extent = (other_point - rim_point).dot(inward_cap);
                record_extent(&mut cap_seam_extent, extent);
            }
            RimSub::Lat => {
                let extent = (other_point - rim_point).dot(inward_lat);
                record_extent(&mut lat_seam_extent, extent);
            }
        }
        seam_sub.insert(this_edge, sub);
    }
    if let Some(extent) = cap_seam_extent {
        if extent.partial_cmp(&(cap_tangent_distance + tol.len))
            != Some(std::cmp::Ordering::Greater)
        {
            return Err(FilletError::RadiusTooLarge { radius });
        }
    } else {
        // No seam in the rim loop (a disk cap, or loops per boundary):
        // bound the tangent radius by any concentric circular loops.
        let rim_loop = cap_face
            .loops
            .iter()
            .copied()
            .find(|&loop_id| {
                brep.loop_(loop_id).is_some_and(|loop_| {
                    loop_.coedges.iter().any(|&coedge_id| {
                        brep.coedge(coedge_id)
                            .is_some_and(|coedge| coedge.edge == edge)
                    })
                })
            })
            .ok_or(FilletError::DegenerateEdge)?;
        let mut lo = 0.0f64;
        let mut hi = f64::INFINITY;
        for &loop_id in &cap_face.loops {
            if loop_id == rim_loop {
                continue;
            }
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            let mut other_radius: Option<f64> = None;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                let curve = brep
                    .curve(
                        brep.edge(coedge.edge)
                            .ok_or(FilletError::DanglingReference)?
                            .curve,
                    )
                    .ok_or(FilletError::DanglingReference)?;
                match curve {
                    CurveGeom::Circle(other)
                        if (other.center - circle.center).length() <= tol.len * 4.0 =>
                    {
                        other_radius = Some(other.radius);
                    }
                    _ => return Err(FilletError::DegenerateEdge),
                }
            }
            if let Some(other_radius) = other_radius {
                if other_radius < rim_radius {
                    lo = lo.max(other_radius);
                } else if other_radius > rim_radius {
                    hi = hi.min(other_radius);
                }
            }
        }
        if (cap_tangent_radius.partial_cmp(&(lo + tol.len)) != Some(std::cmp::Ordering::Greater))
            || (cap_tangent_radius.partial_cmp(&(hi - tol.len)) != Some(std::cmp::Ordering::Less))
        {
            return Err(FilletError::RadiusTooLarge { radius });
        }
    }
    match lat_seam_extent {
        Some(extent) if extent > lat_tangent_distance + tol.len => {}
        Some(_) => return Err(FilletError::RadiusTooLarge { radius }),
        None => return Err(FilletError::DegenerateEdge),
    }

    // Both adjacent faces must live in one shell (the torus joins it).
    let shell_index = brep
        .shells
        .iter()
        .position(|shell| {
            shell.faces.contains(&FaceId(cap_index as u32))
                && shell.faces.contains(&FaceId(lat_index as u32))
        })
        .ok_or(FilletError::DegenerateEdge)?;

    // Rebuild all faces with substituted edges. Vertices other than the
    // rim vertex clone by identity; the rim vertex splits into the two
    // tangent vertices.
    // The meridian arc from the cap tangent point to the lateral
    // tangent point about the arc centre; its sweep is the angle
    // between the two radius directions (90 degrees for a cylinder,
    // the supplement of the wedge angle for a cone).
    let meridian_centre = arc_centre;
    let u_dir = (cap_tangent_point - meridian_centre) / radius;
    let w_dir = (lat_tangent_point - meridian_centre) / radius;
    let sweep_dot = u_dir.dot(w_dir).clamp(-1.0, 1.0);
    let v_dir = (w_dir - u_dir * sweep_dot)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let sweep = sweep_dot.acos();
    if sweep.partial_cmp(&(tol.ang)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::DegenerateEdge);
    }
    let meridian_circle = Circle {
        center: meridian_centre,
        u_axis: u_dir,
        v_axis: v_dir,
        radius,
    };
    if (meridian_circle.eval(0.0) - cap_tangent_point).length() > tol.len * 4.0
        || (meridian_circle.eval(sweep) - lat_tangent_point).length() > tol.len * 4.0
    {
        return Err(FilletError::DegenerateEdge);
    }
    let torus =
        Torus::new(torus_centre, a_out, major, radius).ok_or(FilletError::DegenerateEdge)?;
    let torus_geom = SurfaceGeom::Torus(torus);
    let mid_arc = meridian_circle.eval(sweep * 0.5);
    let rel_mid = (mid_arc - meridian_centre)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let desired_outward = if reflex { -rel_mid } else { rel_mid };
    let mid_uv = torus_geom
        .invert(mid_arc)
        .unwrap_or_else(|| torus_geom.closest_point(mid_arc).0);
    let torus_surf_normal = torus_geom
        .normal(mid_uv)
        .ok_or(FilletError::DegenerateEdge)?;
    let torus_same_sense = torus_surf_normal.dot(desired_outward) > 0.0;

    let mut builder = BrepBuilder::new();
    let cap_vertex = builder.add_vertex(cap_tangent_point, tol.len);
    let lat_vertex = builder.add_vertex(lat_tangent_point, tol.len);
    let cap_curve_id = builder.add_curve(CurveGeom::Circle(Circle {
        center: circle.center,
        u_axis: circle.u_axis,
        v_axis: circle.v_axis,
        radius: cap_tangent_radius,
    }));
    let cap_tangent_edge = builder.add_edge(
        cap_curve_id,
        cap_vertex,
        cap_vertex,
        edge_ref.t0,
        edge_ref.t1,
        tol.len,
    );
    let lat_curve_id = builder.add_curve(CurveGeom::Circle(Circle {
        center: lat_centre,
        u_axis: circle.u_axis,
        v_axis: circle.v_axis,
        radius: lat_tangent_radius,
    }));
    let lat_tangent_edge = builder.add_edge(
        lat_curve_id,
        lat_vertex,
        lat_vertex,
        edge_ref.t0,
        edge_ref.t1,
        tol.len,
    );
    let meridian_curve_id = builder.add_curve(CurveGeom::Circle(meridian_circle));
    let meridian_edge = builder.add_edge(
        meridian_curve_id,
        cap_vertex,
        lat_vertex,
        0.0,
        sweep,
        tol.len,
    );
    let torus_surface = builder.add_surface(torus_geom);

    let mut vertex_map: std::collections::BTreeMap<VertexId, VertexId> =
        std::collections::BTreeMap::new();
    let mut edge_map: std::collections::BTreeMap<EdgeId, EdgeId> =
        std::collections::BTreeMap::new();
    let mut surface_map: std::collections::BTreeMap<SurfaceId, SurfaceId> =
        std::collections::BTreeMap::new();
    let mut new_face_ids: Vec<FaceId> = Vec::with_capacity(brep.faces.len());

    for (face_index, face) in brep.faces.iter().enumerate() {
        let mapped_surface = match surface_map.get(&face.surface) {
            Some(&mapped) => mapped,
            None => {
                let geometry = *brep
                    .surface(face.surface)
                    .ok_or(FilletError::DanglingReference)?;
                let mapped = builder.add_surface(geometry);
                surface_map.insert(face.surface, mapped);
                mapped
            }
        };
        let mut loop_ids: Vec<plumb_topo::LoopId> = Vec::with_capacity(face.loops.len());
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            let mut uses: Vec<(EdgeId, bool)> = Vec::with_capacity(loop_.coedges.len());
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                let new_edge = if coedge.edge == edge {
                    if face_index == cap_index {
                        cap_tangent_edge
                    } else if face_index == lat_index {
                        lat_tangent_edge
                    } else {
                        return Err(FilletError::DegenerateEdge);
                    }
                } else if let Some(&mapped) = edge_map.get(&coedge.edge) {
                    mapped
                } else {
                    let orig = *brep
                        .edge(coedge.edge)
                        .ok_or(FilletError::DanglingReference)?;
                    let curve_geom = *brep
                        .curve(orig.curve)
                        .ok_or(FilletError::DanglingReference)?;
                    let sub = seam_sub.get(&coedge.edge).copied();
                    let endpoint =
                        |builder: &mut BrepBuilder,
                         vertex_map: &mut std::collections::BTreeMap<VertexId, VertexId>,
                         old: VertexId|
                         -> Result<VertexId, FilletError> {
                            if old == rim_vertex {
                                return Ok(match sub {
                                    Some(RimSub::Cap) => cap_vertex,
                                    Some(RimSub::Lat) => lat_vertex,
                                    None => return Err(FilletError::DegenerateEdge),
                                });
                            }
                            Ok(match vertex_map.get(&old) {
                                Some(&mapped) => mapped,
                                None => {
                                    let point = brep
                                        .vertex(old)
                                        .ok_or(FilletError::DanglingReference)?
                                        .point;
                                    let mapped = builder.add_vertex(point, tol.len);
                                    vertex_map.insert(old, mapped);
                                    mapped
                                }
                            })
                        };
                    let new_v0 = endpoint(&mut builder, &mut vertex_map, orig.v0)?;
                    let new_v1 = endpoint(&mut builder, &mut vertex_map, orig.v1)?;
                    let (mut t0, mut t1) = (orig.t0, orig.t1);
                    if orig.v0 == rim_vertex {
                        let point = if sub == Some(RimSub::Cap) {
                            cap_tangent_point
                        } else {
                            lat_tangent_point
                        };
                        t0 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t0).distance(point) > tol.len * 4.0 {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                    if orig.v1 == rim_vertex {
                        let point = if sub == Some(RimSub::Cap) {
                            cap_tangent_point
                        } else {
                            lat_tangent_point
                        };
                        t1 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t1).distance(point) > tol.len * 4.0 {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                    if (t1 - t0).partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
                        return Err(FilletError::DegenerateEdge);
                    }
                    let curve_id = builder.add_curve(curve_geom);
                    let mapped = builder.add_edge(curve_id, new_v0, new_v1, t0, t1, orig.tol);
                    edge_map.insert(coedge.edge, mapped);
                    mapped
                };
                uses.push((new_edge, coedge.sense));
            }
            loop_ids.push(builder.add_loop(&uses));
        }
        new_face_ids.push(builder.add_face(mapped_surface, face.same_sense, &loop_ids, face.tol));
    }

    let torus_loop = builder.add_loop(&[
        (cap_tangent_edge, !cap_sense),
        (meridian_edge, true),
        (lat_tangent_edge, !lat_sense),
        (meridian_edge, false),
    ]);
    let torus_face = builder.add_face(torus_surface, torus_same_sense, &[torus_loop], tol.len);

    for (shell_idx, shell) in brep.shells.iter().enumerate() {
        let mut faces: Vec<FaceId> = shell
            .faces
            .iter()
            .map(|face_id| new_face_ids[face_id.index()])
            .collect();
        if shell_idx == shell_index {
            faces.push(torus_face);
        }
        builder.add_shell(&faces, shell.orientation);
    }
    let result = builder.finish().map_err(|_| FilletError::DegenerateEdge)?;
    validate(&result).map_err(FilletError::InvalidResult)?;
    Ok(result)
}

/// Fillet a partial circular rim arc between one planar cap and one
/// cylindrical or conical face, coaxial with the circle and with its
/// axis perpendicular to the cap plane (the same scope checks as the
/// full-circle rim path in [`fillet_rim_edge`], whose meridian math is
/// reused here verbatim in cross-section).
///
/// Supported scope, precisely:
///
/// - the edge curve is a circle arc with distinct endpoints and span
///   strictly between zero and a full turn (a full circle is the rim
///   path; use [`fillet_edge`] to dispatch either);
/// - exactly one face meets each arc endpoint besides the cap and the
///   lateral face, it is planar, and its plane is the meridian plane at
///   that endpoint: the plane through the circle axis containing the
///   endpoint radius (equivalently containing the axis direction and
///   the radial direction, with normal along the arc tangent there).
///   The same face may serve both endpoints (a half-cylinder cut by
///   one plane through its axis). This is the partial-scope fallback:
///   a general plane--cylinder arc whose endpoint face merely contains
///   the axis direction (for example a cylinder meeting a box side
///   face away from the axis line) would trim the torus along a
///   non-meridian curve and needs a corner patch, so it is rejected
///   here as [`FilletError::DegenerateEdge`];
/// - every other edge incident to an arc endpoint is a straight line
///   shared by the cap or the lateral face (and the endpoint face), or
///   a single-owner seam of one of those faces, and the tangent point
///   for that face lies strictly inside it.
///
/// The fillet surface is the torus sector between the cap and lateral
/// tangent arcs, trimmed at the two ends by the meridian arcs in the
/// endpoint planes; both the convex and reflex cross-section signs of
/// the rim path are accepted. A non-coaxial or non-perpendicular
/// lateral face (or a cylinder/cone that does not pass through the arc
/// endpoints) keeps the rim path's error,
/// [`FilletError::NonPlanarFace`] on the lateral face.
///
/// The chamfer analogue belongs in `chamfer.rs` (not this file): reuse
/// the `chamfer_rim_edge` meridian (cap/lateral tangent circles from
/// the two distances along the cap and the generatrix), replace the
/// two tangent arcs by partial arcs over the same span, join them with
/// the same two meridian segments (now straight cone generatrix
/// segments in the endpoint planes), and insert that cone/cylinder
/// sector face in place of the torus sector here; only the convex
/// signs are accepted there, as in `chamfer_rim_edge`.
///
/// # Errors
///
/// As [`fillet_edge`] for invalid radius and dangling references, plus
/// the scope rejections documented above.
pub fn fillet_arc_edge(
    brep: &Brep,
    edge: EdgeId,
    radius: f64,
    tol: Tol,
) -> Result<Brep, FilletError> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(FilletError::InvalidRadius { value: radius });
    }
    let edge_ref = *brep.edge(edge).ok_or(FilletError::DanglingReference)?;
    let circle = match brep.curve(edge_ref.curve).copied() {
        Some(CurveGeom::Circle(circle)) => circle,
        _ => return Err(FilletError::NonStraightEdge),
    };
    // Adjacent faces through the edge's coedges, in face order.
    let mut adjacent: Vec<usize> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge && !adjacent.contains(&index) {
                    adjacent.push(index);
                }
            }
        }
    }
    if adjacent.len() != 2 {
        return Err(FilletError::DegenerateEdge);
    }
    let mut cap_index: Option<usize> = None;
    let mut lat_index: Option<usize> = None;
    for &index in &adjacent {
        match brep.surface(brep.faces[index].surface) {
            Some(SurfaceGeom::Plane(_)) => cap_index = Some(index),
            Some(SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_)) => lat_index = Some(index),
            _ => {
                return Err(FilletError::NonPlanarFace {
                    face: FaceId(index as u32),
                });
            }
        }
    }
    let (cap_index, lat_index) = match (cap_index, lat_index) {
        (Some(cap), Some(lat)) => (cap, lat),
        _ => return Err(FilletError::DegenerateEdge),
    };
    let scope_fail = |lat_index: usize| FilletError::NonPlanarFace {
        face: FaceId(lat_index as u32),
    };
    let cap_face = &brep.faces[cap_index];
    let lat_face = &brep.faces[lat_index];
    let plane = brep
        .surface(cap_face.surface)
        .and_then(SurfaceGeom::as_plane)
        .copied()
        .ok_or(FilletError::DegenerateEdge)?;
    let lat_geom = match brep.surface(lat_face.surface) {
        Some(geom @ (SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_))) => *geom,
        _ => return Err(FilletError::DegenerateEdge),
    };
    let (lat_axis, lat_origin) = match lat_geom {
        SurfaceGeom::Cylinder(cylinder) => (cylinder.axis, cylinder.origin),
        SurfaceGeom::Cone(cone) => (cone.axis, cone.apex),
        _ => unreachable!("checked above"),
    };

    // Scope checks: identical to the full-rim path except that the arc
    // endpoints are distinct and the span is partial.
    let rim_radius = circle.radius;
    if (rim_radius.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater))
        || edge_ref.v0 == edge_ref.v1
    {
        return Err(scope_fail(lat_index));
    }
    let span = edge_ref.t1 - edge_ref.t0;
    let full_circle_tol = 1e-6; // numeric-const: full-circle span tolerance (rad)
    if (span.partial_cmp(&(tol.ang)) != Some(std::cmp::Ordering::Greater))
        || span >= std::f64::consts::TAU - full_circle_tol
    {
        return Err(FilletError::DegenerateEdge);
    }
    let end_points = [
        brep.vertex(edge_ref.v0)
            .ok_or(FilletError::DanglingReference)?
            .point,
        brep.vertex(edge_ref.v1)
            .ok_or(FilletError::DanglingReference)?
            .point,
    ];
    if (circle.eval(edge_ref.t0) - end_points[0]).length() > tol.len * 4.0
        || (circle.eval(edge_ref.t1) - end_points[1]).length() > tol.len * 4.0
    {
        return Err(FilletError::DegenerateEdge);
    }
    let cone_on_rim = |cone: &plumb_geom::Cone, point: Vec3| {
        let (uv, distance) = cone.closest_point(point);
        distance <= tol.len * 4.0
            && (uv.y * cone.half_angle.cos() - rim_radius).abs() <= tol.len * 4.0
    };
    let lat_matches_rim = (circle.center - plane.origin).dot(plane.normal()).abs() <= tol.len * 4.0
        && lat_axis.dot(plane.normal()).abs() >= 1.0 - 1e-6 // numeric-const: axis perpendicularity tolerance
        && circle.normal().dot(lat_axis).abs() >= 1.0 - 1e-6 // numeric-const: circle/axis alignment tolerance
        && match lat_geom {
            SurfaceGeom::Cylinder(cylinder) => {
                (cylinder.radius - rim_radius).abs() <= tol.len * 4.0
            }
            SurfaceGeom::Cone(cone) => {
                cone_on_rim(&cone, end_points[0]) && cone_on_rim(&cone, end_points[1])
            }
            _ => false,
        };
    if !lat_matches_rim {
        return Err(scope_fail(lat_index));
    }
    let axis_rel = circle.center - lat_origin;
    let axis_off = axis_rel - lat_axis * axis_rel.dot(lat_axis);
    if axis_off.length() > tol.len * 4.0 {
        return Err(scope_fail(lat_index));
    }

    let arc_ends = [edge_ref.v0, edge_ref.v1];
    let mut radials: Vec<Vec3> = Vec::with_capacity(2);
    for &point in &end_points {
        let radial = point - circle.center;
        if (radial.length() - rim_radius).abs() > tol.len * 4.0 {
            return Err(scope_fail(lat_index));
        }
        radials.push(radial.normalized().ok_or(FilletError::DegenerateEdge)?);
    }
    let e_r = [radials[0], radials[1]];

    // Meridian cross-section at the start endpoint, exactly as in
    // `fillet_rim_edge`; the end endpoint follows by rotation symmetry.
    let cap_out = if cap_face.same_sense {
        plane.normal()
    } else {
        -plane.normal()
    };
    let a_out = if lat_axis.dot(cap_out) >= 0.0 {
        lat_axis
    } else {
        -lat_axis
    };
    let lat_uv = lat_geom
        .invert(end_points[0])
        .unwrap_or_else(|| lat_geom.closest_point(end_points[0]).0);
    let lat_surf_normal = lat_geom.normal(lat_uv).ok_or(FilletError::DegenerateEdge)?;
    let lat_out = if lat_face.same_sense {
        lat_surf_normal
    } else {
        -lat_surf_normal
    };
    let rim_sense = |face_index: usize| -> Result<bool, FilletError> {
        let face = &brep.faces[face_index];
        let mut found: Option<bool> = None;
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge {
                    if found.is_some() {
                        return Err(FilletError::DegenerateEdge);
                    }
                    found = Some(coedge.sense);
                }
            }
        }
        found.ok_or(FilletError::DegenerateEdge)
    };
    let cap_sense = rim_sense(cap_index)?;
    let lat_sense = rim_sense(lat_index)?;
    let tangent_dir = circle
        .derivative(edge_ref.t0)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let inward_cap = cap_out
        .cross(if cap_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let inward_lat = lat_out
        .cross(if lat_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let step_cap = inward_cap.dot(lat_out);
    let step_lat = inward_lat.dot(cap_out);
    if step_cap.abs() <= tol.ang || step_lat.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let reflex = if step_cap < 0.0 && step_lat < 0.0 {
        false
    } else if step_cap > 0.0 && step_lat > 0.0 {
        true
    } else {
        return Err(FilletError::NonConvex);
    };
    let ic_dot = inward_cap.dot(e_r[0]);
    let meridian_tol = 1e-6; // numeric-const: meridian-plane tolerance
    if ic_dot.abs() < 0.5 || inward_lat.dot(tangent_dir).abs() > meridian_tol {
        return Err(FilletError::DegenerateEdge);
    }
    let s = if reflex { 1.0 } else { -1.0 };
    let lo_r = lat_out.dot(e_r[0]);
    let lo_z = lat_out.dot(a_out);
    if lo_r.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let za_centre = s * radius;
    let major = rim_radius + (s * radius - za_centre * lo_z) / lo_r;
    if major <= tol.len {
        return Err(FilletError::RadiusTooLarge { radius });
    }
    let cap_tangent_radius = major;
    let torus_centre = circle.center + a_out * za_centre;
    let arc_centres = [torus_centre + e_r[0] * major, torus_centre + e_r[1] * major];
    let cap_pts = [
        circle.center + e_r[0] * cap_tangent_radius,
        circle.center + e_r[1] * cap_tangent_radius,
    ];
    let lat_tangent_point0 = arc_centres[0] - lat_out * (s * radius);
    let lat_tangent_radius = (lat_tangent_point0 - circle.center).dot(e_r[0]);
    if lat_tangent_radius.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::RadiusTooLarge { radius });
    }
    let lat_centre = circle.center + a_out * (lat_tangent_point0 - circle.center).dot(a_out);
    let lat_pts = [lat_tangent_point0, lat_centre + e_r[1] * lat_tangent_radius];
    let cap_tangent_distance = (cap_pts[0] - end_points[0]).dot(inward_cap);
    let lat_tangent_distance = (lat_pts[0] - end_points[0]).dot(inward_lat);
    if (cap_tangent_distance.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater))
        || (lat_tangent_distance.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater))
    {
        return Err(FilletError::DegenerateEdge);
    }

    // Edge owners and endpoint faces at each arc end.
    let mut edge_owners: std::collections::BTreeMap<EdgeId, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                let owners = edge_owners.entry(coedge.edge).or_default();
                if !owners.contains(&face_index) {
                    owners.push(face_index);
                }
            }
        }
    }
    let mut endpoint_at: [usize; 2] = [cap_index, cap_index];
    for end_idx in 0..2 {
        let vertex = arc_ends[end_idx];
        let meridian_normal = circle
            .derivative(if end_idx == 0 {
                edge_ref.t0
            } else {
                edge_ref.t1
            })
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?;
        let mut candidates: Vec<usize> = Vec::new();
        for (face_index, face) in brep.faces.iter().enumerate() {
            if face_index == cap_index || face_index == lat_index {
                continue;
            }
            let mut incident = false;
            for &loop_id in &face.loops {
                let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
                for &coedge_id in &loop_.coedges {
                    let coedge = brep
                        .coedge(coedge_id)
                        .ok_or(FilletError::DanglingReference)?;
                    let incident_edge = brep
                        .edge(coedge.edge)
                        .ok_or(FilletError::DanglingReference)?;
                    if incident_edge.v0 == vertex || incident_edge.v1 == vertex {
                        incident = true;
                    }
                }
            }
            if incident {
                candidates.push(face_index);
            }
        }
        if candidates.len() != 1 {
            return Err(FilletError::DegenerateEdge);
        }
        let endpoint_face = candidates[0];
        let endpoint_surface = brep
            .surface(brep.faces[endpoint_face].surface)
            .copied()
            .ok_or(FilletError::DanglingReference)?;
        let endpoint_plane = endpoint_surface
            .as_plane()
            .copied()
            .ok_or(FilletError::DegenerateEdge)?;
        let axis_plane_tol = 1e-6; // numeric-const: meridian-plane alignment tolerance
        if endpoint_plane.normal().dot(meridian_normal).abs() < 1.0 - axis_plane_tol
            || (endpoint_plane.origin - end_points[end_idx])
                .dot(endpoint_plane.normal())
                .abs()
                > tol.len * 4.0
            || (endpoint_plane.origin - circle.center)
                .dot(endpoint_plane.normal())
                .abs()
                > tol.len * 4.0
        {
            return Err(FilletError::DegenerateEdge);
        }
        endpoint_at[end_idx] = endpoint_face;
    }

    // Which tangent vertex each incident edge's endpoint moves to, keyed
    // by (old edge, old vertex).
    let mut sub_map: std::collections::BTreeMap<(u32, u32), RimSub> =
        std::collections::BTreeMap::new();
    for (edge_index, orig) in brep.edges.iter().enumerate() {
        let this_edge = EdgeId(edge_index as u32);
        if this_edge == edge {
            continue;
        }
        let Some(owners) = edge_owners.get(&this_edge) else {
            continue;
        };
        for end_idx in 0..2 {
            let vertex = arc_ends[end_idx];
            if orig.v0 != vertex && orig.v1 != vertex {
                continue;
            }
            if orig.v0 == orig.v1 {
                return Err(FilletError::DegenerateEdge);
            }
            let has_cap = owners.contains(&cap_index);
            let has_lat = owners.contains(&lat_index);
            let others_ok = owners.iter().all(|&owner| {
                owner == cap_index || owner == lat_index || owner == endpoint_at[end_idx]
            });
            let sub = if has_cap && !has_lat && others_ok {
                RimSub::Cap
            } else if has_lat && !has_cap && others_ok {
                RimSub::Lat
            } else {
                return Err(FilletError::DegenerateEdge);
            };
            if !matches!(brep.curve(orig.curve), Some(CurveGeom::Line(_))) {
                return Err(FilletError::DegenerateEdge);
            }
            let tangent_pt = match sub {
                RimSub::Cap => cap_pts[end_idx],
                RimSub::Lat => lat_pts[end_idx],
            };
            let other = if orig.v0 == vertex { orig.v1 } else { orig.v0 };
            let other_point = brep
                .vertex(other)
                .ok_or(FilletError::DanglingReference)?
                .point;
            if point_segment_distance(tangent_pt, end_points[end_idx], other_point) > tol.len * 4.0
            {
                return Err(FilletError::DegenerateEdge);
            }
            let to_tangent = tangent_pt - end_points[end_idx];
            let to_tangent_len = to_tangent.length();
            let dir = to_tangent.normalized().ok_or(FilletError::DegenerateEdge)?;
            let extent = (other_point - end_points[end_idx]).dot(dir);
            if extent.partial_cmp(&(to_tangent_len + tol.len)) != Some(std::cmp::Ordering::Greater)
            {
                return Err(FilletError::RadiusTooLarge { radius });
            }
            sub_map.insert((this_edge.0, vertex.0), sub);
        }
    }

    let shell_index = brep
        .shells
        .iter()
        .position(|shell| {
            shell.faces.contains(&FaceId(cap_index as u32))
                && shell.faces.contains(&FaceId(lat_index as u32))
        })
        .ok_or(FilletError::DegenerateEdge)?;

    // Meridian arcs at the two ends and the torus sector.
    let meridian_circle = |end_idx: usize| -> Result<(Circle, f64), FilletError> {
        let centre = arc_centres[end_idx];
        let u_dir = (cap_pts[end_idx] - centre) / radius;
        let w_dir = (lat_pts[end_idx] - centre) / radius;
        let dot = u_dir.dot(w_dir).clamp(-1.0, 1.0);
        let v_dir = (w_dir - u_dir * dot)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?;
        let sweep = dot.acos();
        if sweep.partial_cmp(&(tol.ang)) != Some(std::cmp::Ordering::Greater) {
            return Err(FilletError::DegenerateEdge);
        }
        let circle_m = Circle {
            center: centre,
            u_axis: u_dir,
            v_axis: v_dir,
            radius,
        };
        if (circle_m.eval(0.0) - cap_pts[end_idx]).length() > tol.len * 4.0
            || (circle_m.eval(sweep) - lat_pts[end_idx]).length() > tol.len * 4.0
        {
            return Err(FilletError::DegenerateEdge);
        }
        Ok((circle_m, sweep))
    };
    let (meridian_circle0, sweep0) = meridian_circle(0)?;
    let (meridian_circle1, sweep1) = meridian_circle(1)?;
    let torus =
        Torus::new(torus_centre, a_out, major, radius).ok_or(FilletError::DegenerateEdge)?;
    let torus_geom = SurfaceGeom::Torus(torus);
    let mid_arc = meridian_circle0.eval(sweep0 * 0.5);
    let rel_mid = (mid_arc - arc_centres[0])
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let desired_outward = if reflex { -rel_mid } else { rel_mid };
    let mid_uv = torus_geom
        .invert(mid_arc)
        .unwrap_or_else(|| torus_geom.closest_point(mid_arc).0);
    let torus_surf_normal = torus_geom
        .normal(mid_uv)
        .ok_or(FilletError::DegenerateEdge)?;
    let torus_same_sense = torus_surf_normal.dot(desired_outward) > 0.0;

    let mut builder = BrepBuilder::new();
    let cap_vertices = [
        builder.add_vertex(cap_pts[0], tol.len),
        builder.add_vertex(cap_pts[1], tol.len),
    ];
    let lat_vertices = [
        builder.add_vertex(lat_pts[0], tol.len),
        builder.add_vertex(lat_pts[1], tol.len),
    ];
    let cap_curve_id = builder.add_curve(CurveGeom::Circle(Circle {
        center: circle.center,
        u_axis: circle.u_axis,
        v_axis: circle.v_axis,
        radius: cap_tangent_radius,
    }));
    let cap_arc_edge = builder.add_edge(
        cap_curve_id,
        cap_vertices[0],
        cap_vertices[1],
        edge_ref.t0,
        edge_ref.t1,
        tol.len,
    );
    let lat_curve_id = builder.add_curve(CurveGeom::Circle(Circle {
        center: lat_centre,
        u_axis: circle.u_axis,
        v_axis: circle.v_axis,
        radius: lat_tangent_radius,
    }));
    let lat_arc_edge = builder.add_edge(
        lat_curve_id,
        lat_vertices[0],
        lat_vertices[1],
        edge_ref.t0,
        edge_ref.t1,
        tol.len,
    );
    let meridian_curve0 = builder.add_curve(CurveGeom::Circle(meridian_circle0));
    let meridian_edge0 = builder.add_edge(
        meridian_curve0,
        cap_vertices[0],
        lat_vertices[0],
        0.0,
        sweep0,
        tol.len,
    );
    let meridian_curve1 = builder.add_curve(CurveGeom::Circle(meridian_circle1));
    let meridian_edge1 = builder.add_edge(
        meridian_curve1,
        cap_vertices[1],
        lat_vertices[1],
        0.0,
        sweep1,
        tol.len,
    );
    let meridian_edges = [meridian_edge0, meridian_edge1];
    let torus_surface = builder.add_surface(torus_geom);

    let tangent_vertex_for = |old: VertexId, sub: RimSub| -> Option<VertexId> {
        let end_idx = if old == arc_ends[0] {
            0
        } else if old == arc_ends[1] {
            1
        } else {
            return None;
        };
        Some(match sub {
            RimSub::Cap => cap_vertices[end_idx],
            RimSub::Lat => lat_vertices[end_idx],
        })
    };
    let tangent_point_for = |old: VertexId, sub: RimSub| -> Option<Vec3> {
        let end_idx = if old == arc_ends[0] {
            0
        } else if old == arc_ends[1] {
            1
        } else {
            return None;
        };
        Some(match sub {
            RimSub::Cap => cap_pts[end_idx],
            RimSub::Lat => lat_pts[end_idx],
        })
    };

    let mut vertex_map: std::collections::BTreeMap<VertexId, VertexId> =
        std::collections::BTreeMap::new();
    let mut edge_map: std::collections::BTreeMap<EdgeId, EdgeId> =
        std::collections::BTreeMap::new();
    let mut surface_map: std::collections::BTreeMap<SurfaceId, SurfaceId> =
        std::collections::BTreeMap::new();
    let mut new_face_ids: Vec<FaceId> = Vec::with_capacity(brep.faces.len());

    for (face_index, face) in brep.faces.iter().enumerate() {
        let mapped_surface = match surface_map.get(&face.surface) {
            Some(&mapped) => mapped,
            None => {
                let geometry = *brep
                    .surface(face.surface)
                    .ok_or(FilletError::DanglingReference)?;
                let mapped = builder.add_surface(geometry);
                surface_map.insert(face.surface, mapped);
                mapped
            }
        };
        let mut loop_ids: Vec<plumb_topo::LoopId> = Vec::with_capacity(face.loops.len());
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            let mut uses: Vec<(EdgeId, bool)> = Vec::with_capacity(loop_.coedges.len() + 2);
            for (coedge_pos, &coedge_id) in loop_.coedges.iter().enumerate() {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                let new_edge = if coedge.edge == edge {
                    if face_index == cap_index {
                        cap_arc_edge
                    } else if face_index == lat_index {
                        lat_arc_edge
                    } else {
                        return Err(FilletError::DegenerateEdge);
                    }
                } else if let Some(&mapped) = edge_map.get(&coedge.edge) {
                    mapped
                } else {
                    let orig = *brep
                        .edge(coedge.edge)
                        .ok_or(FilletError::DanglingReference)?;
                    let curve_geom = *brep
                        .curve(orig.curve)
                        .ok_or(FilletError::DanglingReference)?;
                    let endpoint =
                        |builder: &mut BrepBuilder,
                         vertex_map: &mut std::collections::BTreeMap<VertexId, VertexId>,
                         old: VertexId,
                         this_edge: EdgeId|
                         -> Result<VertexId, FilletError> {
                            if old == arc_ends[0] || old == arc_ends[1] {
                                let sub = sub_map
                                    .get(&(this_edge.0, old.0))
                                    .copied()
                                    .ok_or(FilletError::DegenerateEdge)?;
                                return tangent_vertex_for(old, sub)
                                    .ok_or(FilletError::DegenerateEdge);
                            }
                            Ok(match vertex_map.get(&old) {
                                Some(&mapped) => mapped,
                                None => {
                                    let point = brep
                                        .vertex(old)
                                        .ok_or(FilletError::DanglingReference)?
                                        .point;
                                    let mapped = builder.add_vertex(point, tol.len);
                                    vertex_map.insert(old, mapped);
                                    mapped
                                }
                            })
                        };
                    let new_v0 = endpoint(&mut builder, &mut vertex_map, orig.v0, coedge.edge)?;
                    let new_v1 = endpoint(&mut builder, &mut vertex_map, orig.v1, coedge.edge)?;
                    let (mut t0, mut t1) = (orig.t0, orig.t1);
                    if orig.v0 == arc_ends[0] || orig.v0 == arc_ends[1] {
                        let sub = sub_map
                            .get(&(coedge.edge.0, orig.v0.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let point =
                            tangent_point_for(orig.v0, sub).ok_or(FilletError::DegenerateEdge)?;
                        t0 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t0).distance(point) > tol.len * 4.0 {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                    if orig.v1 == arc_ends[0] || orig.v1 == arc_ends[1] {
                        let sub = sub_map
                            .get(&(coedge.edge.0, orig.v1.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let point =
                            tangent_point_for(orig.v1, sub).ok_or(FilletError::DegenerateEdge)?;
                        t1 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t1).distance(point) > tol.len * 4.0 {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                    if (t1 - t0).partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
                        return Err(FilletError::DegenerateEdge);
                    }
                    let curve_id = builder.add_curve(curve_geom);
                    let mapped = builder.add_edge(curve_id, new_v0, new_v1, t0, t1, orig.tol);
                    edge_map.insert(coedge.edge, mapped);
                    mapped
                };
                uses.push((new_edge, coedge.sense));
                // At an endpoint face's corner the loop splices the
                // meridian edge between the cap-side and lateral-side
                // tangent vertices in place of the original vertex.
                let trans_edge = *brep
                    .edge(coedge.edge)
                    .ok_or(FilletError::DanglingReference)?;
                let trans_vertex = if coedge.sense {
                    trans_edge.v1
                } else {
                    trans_edge.v0
                };
                let end_idx = if trans_vertex == arc_ends[0] {
                    Some(0usize)
                } else if trans_vertex == arc_ends[1] {
                    Some(1usize)
                } else {
                    None
                };
                if let Some(end_idx) = end_idx {
                    if face_index == endpoint_at[end_idx] {
                        let next_id = loop_.coedges[(coedge_pos + 1) % loop_.coedges.len()];
                        let next_coedge =
                            brep.coedge(next_id).ok_or(FilletError::DanglingReference)?;
                        let prev_sub = sub_map
                            .get(&(coedge.edge.0, trans_vertex.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let next_sub = sub_map
                            .get(&(next_coedge.edge.0, trans_vertex.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let prev_vertex = tangent_vertex_for(trans_vertex, prev_sub)
                            .ok_or(FilletError::DegenerateEdge)?;
                        let next_vertex = tangent_vertex_for(trans_vertex, next_sub)
                            .ok_or(FilletError::DegenerateEdge)?;
                        if prev_vertex == cap_vertices[end_idx]
                            && next_vertex == lat_vertices[end_idx]
                        {
                            uses.push((meridian_edges[end_idx], true));
                        } else if prev_vertex == lat_vertices[end_idx]
                            && next_vertex == cap_vertices[end_idx]
                        {
                            uses.push((meridian_edges[end_idx], false));
                        } else {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                }
            }
            loop_ids.push(builder.add_loop(&uses));
        }
        new_face_ids.push(builder.add_face(mapped_surface, face.same_sense, &loop_ids, face.tol));
    }

    // Torus loop order follows the cap traversal: it starts by running
    // the cap arc opposite the cap face, then down the meridian at the
    // arc end it arrives at, along the lateral arc back, and up the
    // other meridian.
    let torus_loop = if cap_sense {
        builder.add_loop(&[
            (cap_arc_edge, false),
            (meridian_edge0, true),
            (lat_arc_edge, true),
            (meridian_edge1, false),
        ])
    } else {
        builder.add_loop(&[
            (cap_arc_edge, true),
            (meridian_edge1, true),
            (lat_arc_edge, false),
            (meridian_edge0, false),
        ])
    };
    let torus_face = builder.add_face(torus_surface, torus_same_sense, &[torus_loop], tol.len);

    for (shell_idx, shell) in brep.shells.iter().enumerate() {
        let mut faces: Vec<FaceId> = shell
            .faces
            .iter()
            .map(|face_id| new_face_ids[face_id.index()])
            .collect();
        if shell_idx == shell_index {
            faces.push(torus_face);
        }
        builder.add_shell(&faces, shell.orientation);
    }
    let result = builder.finish().map_err(|_| FilletError::DegenerateEdge)?;
    validate(&result).map_err(FilletError::InvalidResult)?;
    Ok(result)
}

/// Fillet a straight edge shared by one planar face and one
/// cylindrical face whose axis is parallel to the edge (the straight
/// analogue of [`fillet_arc_edge`]): the patch is a cylinder sector
/// whose axis runs through the cross-section arc centres, trimmed by
/// the meridian planes at the edge ends. Endpoint faces must be
/// planar and perpendicular to the edge. Convex edges remove the
/// corner prism; reflex edges gain the mirror round. General
/// rolling-ball surface fillets (arbitrary surface pairs, curved
/// edges) remain unsupported.
pub fn fillet_plane_cylinder_edge(
    brep: &Brep,
    edge: EdgeId,
    radius: f64,
    tol: Tol,
) -> Result<Brep, FilletError> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(FilletError::InvalidRadius { value: radius });
    }
    let edge_ref = *brep.edge(edge).ok_or(FilletError::DanglingReference)?;
    if !matches!(brep.curve(edge_ref.curve), Some(CurveGeom::Line(_))) {
        return Err(FilletError::NonStraightEdge);
    }
    let mut adjacent: Vec<usize> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge && !adjacent.contains(&index) {
                    adjacent.push(index);
                }
            }
        }
    }
    if adjacent.len() != 2 {
        return Err(FilletError::DegenerateEdge);
    }
    let mut cap_index: Option<usize> = None;
    let mut lat_index: Option<usize> = None;
    for &index in &adjacent {
        match brep.surface(brep.faces[index].surface) {
            Some(SurfaceGeom::Plane(_)) => cap_index = Some(index),
            Some(SurfaceGeom::Cylinder(_)) => lat_index = Some(index),
            Some(SurfaceGeom::Cone(_)) => lat_index = Some(index),
            _ => {
                return Err(FilletError::NonPlanarFace {
                    face: FaceId(index as u32),
                });
            }
        }
    }
    let (cap_index, lat_index) = match (cap_index, lat_index) {
        (Some(cap), Some(lat)) => (cap, lat),
        _ => return Err(FilletError::DegenerateEdge),
    };
    let scope_fail = |lat_index: usize| FilletError::NonPlanarFace {
        face: FaceId(lat_index as u32),
    };
    let cap_face = &brep.faces[cap_index];
    let lat_face = &brep.faces[lat_index];
    let plane = brep
        .surface(cap_face.surface)
        .and_then(SurfaceGeom::as_plane)
        .copied()
        .ok_or(FilletError::DegenerateEdge)?;
    let lat_geom = match brep.surface(lat_face.surface) {
        Some(geom @ (SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_))) => *geom,
        _ => return Err(FilletError::DegenerateEdge),
    };
    let (lat_axis, lat_origin) = match lat_geom {
        SurfaceGeom::Cylinder(cylinder) => (cylinder.axis, cylinder.origin),
        SurfaceGeom::Cone(cone) => (cone.axis, cone.apex),
        _ => unreachable!("checked above"),
    };
    let end_points = [
        brep.vertex(edge_ref.v0)
            .ok_or(FilletError::DanglingReference)?
            .point,
        brep.vertex(edge_ref.v1)
            .ok_or(FilletError::DanglingReference)?
            .point,
    ];
    if edge_ref.v0 == edge_ref.v1 {
        return Err(scope_fail(lat_index));
    }
    let edge_dir = (end_points[1] - end_points[0])
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    if (end_points[1] - end_points[0])
        .length()
        .partial_cmp(&(tol.len))
        != Some(std::cmp::Ordering::Greater)
    {
        return Err(FilletError::DegenerateEdge);
    }
    // Cylinder (and cone generatrix) must run parallel to the edge.
    let axis_plane_tol = 1e-6; // numeric-const: axis/edge parallelism tolerance
    if lat_axis.dot(edge_dir).abs() < 1.0 - axis_plane_tol {
        return Err(scope_fail(lat_index));
    }
    // Cylinder radius (cone: local radius at the edge); the edge lies
    // on the lateral surface.
    let rim_radius = match lat_geom {
        SurfaceGeom::Cylinder(cylinder) => cylinder.radius,
        SurfaceGeom::Cone(cone) => {
            let (uv, distance) = cone.closest_point(end_points[0]);
            if distance > tol.len * 4.0 {
                return Err(scope_fail(lat_index));
            }
            uv.y * cone.half_angle.cos()
        }
        _ => unreachable!("checked above"),
    };
    if rim_radius.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(scope_fail(lat_index));
    }
    let arc_ends = [edge_ref.v0, edge_ref.v1];
    let mut radials: Vec<Vec3> = Vec::with_capacity(2);
    for &point in &end_points {
        let rel = point - lat_origin;
        let radial = rel - lat_axis * rel.dot(lat_axis);
        if (radial.length() - rim_radius).abs() > tol.len * 4.0 {
            return Err(scope_fail(lat_index));
        }
        radials.push(radial.normalized().ok_or(FilletError::DegenerateEdge)?);
    }
    let e_r = [radials[0], radials[1]];

    // Meridian cross-section at the start endpoint, as in
    // `fillet_arc_edge`.
    let cap_out = if cap_face.same_sense {
        plane.normal()
    } else {
        -plane.normal()
    };
    let lat_uv = lat_geom
        .invert(end_points[0])
        .unwrap_or_else(|| lat_geom.closest_point(end_points[0]).0);
    let lat_surf_normal = lat_geom.normal(lat_uv).ok_or(FilletError::DegenerateEdge)?;
    let lat_out = if lat_face.same_sense {
        lat_surf_normal
    } else {
        -lat_surf_normal
    };
    let rim_sense = |face_index: usize| -> Result<bool, FilletError> {
        let face = &brep.faces[face_index];
        let mut found: Option<bool> = None;
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge {
                    if found.is_some() {
                        return Err(FilletError::DegenerateEdge);
                    }
                    found = Some(coedge.sense);
                }
            }
        }
        found.ok_or(FilletError::DegenerateEdge)
    };
    let cap_sense = rim_sense(cap_index)?;
    let lat_sense = rim_sense(lat_index)?;
    let tangent_dir = edge_dir;
    let inward_cap = cap_out
        .cross(if cap_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let inward_lat = lat_out
        .cross(if lat_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let step_cap = inward_cap.dot(lat_out);
    let step_lat = inward_lat.dot(cap_out);
    if step_cap.abs() <= tol.ang || step_lat.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let reflex = if step_cap < 0.0 && step_lat < 0.0 {
        false
    } else if step_cap > 0.0 && step_lat > 0.0 {
        true
    } else {
        return Err(FilletError::NonConvex);
    };
    let ic_dot = inward_cap.dot(e_r[0]);
    let meridian_tol = 1e-6; // numeric-const: meridian-plane tolerance
    if ic_dot.abs() < 0.5 || inward_lat.dot(tangent_dir).abs() > meridian_tol {
        return Err(FilletError::DegenerateEdge);
    }
    let s = if reflex { 1.0 } else { -1.0 };
    // Cross-section at the start end (basis: e_r[0] radial, cap_out,
    // both perpendicular to the edge): the arc centre O sits at signed
    // distance s*r from the cap plane and at distance R + s*r from
    // the cylinder axis point C0. With V = end_points[0] on both
    // traces, O = V + alpha*inward_cap + s*r*cap_out and
    // |O - C0|^2 = (R + s*r)^2 is quadratic in alpha; take the
    // smaller positive root (the near tangent point).
    let c0 = end_points[0] - e_r[0] * rim_radius;
    let c1 = end_points[1] - e_r[1] * rim_radius;
    let w = e_r[0] * rim_radius + cap_out * (s * radius);
    let target_r = rim_radius + s * radius;
    if target_r.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::RadiusTooLarge { radius });
    }
    let bq = w.dot(inward_cap);
    let cq = w.length_squared() - target_r * target_r;
    let disc = bq * bq - cq;
    if disc.partial_cmp(&(0.0)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::DegenerateEdge);
    }
    let sq = disc.sqrt();
    let alpha1 = -bq + sq;
    let alpha2 = -bq - sq;
    let alpha = if alpha2 > 0.0 && (alpha1 <= 0.0 || alpha2 < alpha1) {
        alpha2
    } else {
        alpha1
    };
    if alpha.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::RadiusTooLarge { radius });
    }
    let cap_pts = [
        end_points[0] + inward_cap * alpha,
        end_points[1] + inward_cap * alpha,
    ];
    let arc_centres = [
        end_points[0] + inward_cap * alpha + cap_out * (s * radius),
        end_points[1] + inward_cap * alpha + cap_out * (s * radius),
    ];
    let lat_pts = [
        c0 + (arc_centres[0] - c0)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?
            * rim_radius,
        c1 + (arc_centres[1] - c1)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?
            * rim_radius,
    ];
    let lat_tangent_distance = (lat_pts[0] - end_points[0]).dot(inward_lat);
    if lat_tangent_distance.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::RadiusTooLarge { radius });
    }

    // Endpoint faces: exactly one other face at each end, planar and
    // perpendicular to the edge (its normal parallel to the edge).
    let mut edge_owners: std::collections::BTreeMap<EdgeId, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                let owners = edge_owners.entry(coedge.edge).or_default();
                if !owners.contains(&face_index) {
                    owners.push(face_index);
                }
            }
        }
    }
    let mut endpoint_at: [usize; 2] = [cap_index, cap_index];
    for end_idx in 0..2 {
        let vertex = arc_ends[end_idx];
        let mut candidates: Vec<usize> = Vec::new();
        for (face_index, face) in brep.faces.iter().enumerate() {
            if face_index == cap_index || face_index == lat_index {
                continue;
            }
            let mut incident = false;
            for &loop_id in &face.loops {
                let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
                for &coedge_id in &loop_.coedges {
                    let coedge = brep
                        .coedge(coedge_id)
                        .ok_or(FilletError::DanglingReference)?;
                    let incident_edge = brep
                        .edge(coedge.edge)
                        .ok_or(FilletError::DanglingReference)?;
                    if incident_edge.v0 == vertex || incident_edge.v1 == vertex {
                        incident = true;
                    }
                }
            }
            if incident {
                candidates.push(face_index);
            }
        }
        if candidates.len() != 1 {
            return Err(FilletError::DegenerateEdge);
        }
        let endpoint_face = candidates[0];
        let endpoint_surface = brep
            .surface(brep.faces[endpoint_face].surface)
            .copied()
            .ok_or(FilletError::DanglingReference)?;
        let endpoint_plane = endpoint_surface
            .as_plane()
            .copied()
            .ok_or(FilletError::DegenerateEdge)?;
        let axis_plane_tol = 1e-6; // numeric-const: endpoint-plane parallelism tolerance
        if endpoint_plane.normal().dot(edge_dir).abs() < 1.0 - axis_plane_tol
            || (endpoint_plane.origin - end_points[end_idx])
                .dot(endpoint_plane.normal())
                .abs()
                > tol.len * 4.0
        {
            return Err(FilletError::DegenerateEdge);
        }
        endpoint_at[end_idx] = endpoint_face;
    }

    let mut sub_map: std::collections::BTreeMap<(u32, u32), RimSub> =
        std::collections::BTreeMap::new();
    for (edge_index, orig) in brep.edges.iter().enumerate() {
        let this_edge = EdgeId(edge_index as u32);
        if this_edge == edge {
            continue;
        }
        let Some(owners) = edge_owners.get(&this_edge) else {
            continue;
        };
        for end_idx in 0..2 {
            let vertex = arc_ends[end_idx];
            if orig.v0 != vertex && orig.v1 != vertex {
                continue;
            }
            if orig.v0 == orig.v1 {
                return Err(FilletError::DegenerateEdge);
            }
            let has_cap = owners.contains(&cap_index);
            let has_lat = owners.contains(&lat_index);
            let others_ok = owners.iter().all(|&owner| {
                owner == cap_index || owner == lat_index || owner == endpoint_at[end_idx]
            });
            let sub = if has_cap && !has_lat && others_ok {
                RimSub::Cap
            } else if has_lat && !has_cap && others_ok {
                RimSub::Lat
            } else {
                return Err(FilletError::DegenerateEdge);
            };
            let tangent_pt = match sub {
                RimSub::Cap => cap_pts[end_idx],
                RimSub::Lat => lat_pts[end_idx],
            };
            let other = if orig.v0 == vertex { orig.v1 } else { orig.v0 };
            let other_point = brep
                .vertex(other)
                .ok_or(FilletError::DanglingReference)?
                .point;
            if matches!(brep.curve(orig.curve), Some(CurveGeom::Line(_))) {
                if point_segment_distance(tangent_pt, end_points[end_idx], other_point)
                    > tol.len * 4.0
                {
                    return Err(FilletError::DegenerateEdge);
                }
                let to_tangent = tangent_pt - end_points[end_idx];
                let to_tangent_len = to_tangent.length();
                let dir = to_tangent.normalized().ok_or(FilletError::DegenerateEdge)?;
                let extent = (other_point - end_points[end_idx]).dot(dir);
                if extent.partial_cmp(&(to_tangent_len + tol.len))
                    != Some(std::cmp::Ordering::Greater)
                {
                    return Err(FilletError::RadiusTooLarge { radius });
                }
            } else if let Some(curve_geom) = brep.curve(orig.curve) {
                // Curved incident edge (e.g. the rim arc at the edge
                // end): the tangent point must lie on the curve within
                // its parameter range, short of the far vertex.
                let t_tan = curve_geom.closest_point(tangent_pt).0;
                let t_vertex = if orig.v0 == vertex { orig.t0 } else { orig.t1 };
                let t_other = if orig.v0 == vertex { orig.t1 } else { orig.t0 };
                if curve_geom.eval(t_tan).distance(tangent_pt) > tol.len * 4.0
                    || (t_tan - t_vertex).abs() >= (t_other - t_vertex).abs() - tol.ang
                {
                    return Err(FilletError::RadiusTooLarge { radius });
                }
            } else {
                return Err(FilletError::DegenerateEdge);
            }
            sub_map.insert((this_edge.0, vertex.0), sub);
        }
    }

    let shell_index = brep
        .shells
        .iter()
        .position(|shell| {
            shell.faces.contains(&FaceId(cap_index as u32))
                && shell.faces.contains(&FaceId(lat_index as u32))
        })
        .ok_or(FilletError::DegenerateEdge)?;

    // Patch: cylinder through the arc centres, axis along the edge.
    let patch_geom = {
        let cyl =
            Cylinder::new(arc_centres[0], edge_dir, radius).ok_or(FilletError::DegenerateEdge)?;
        SurfaceGeom::Cylinder(cyl)
    };
    let mid_pt = (cap_pts[0] + lat_pts[0]) * 0.5;
    let rel_mid = (mid_pt - arc_centres[0])
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let desired_outward = if reflex { -rel_mid } else { rel_mid };
    let mid_uv = patch_geom
        .invert(mid_pt)
        .unwrap_or_else(|| patch_geom.closest_point(mid_pt).0);
    let patch_surf_normal = patch_geom
        .normal(mid_uv)
        .ok_or(FilletError::DegenerateEdge)?;
    let patch_same_sense = patch_surf_normal.dot(desired_outward) > 0.0;

    let mut builder = BrepBuilder::new();
    let cap_vertices = [
        builder.add_vertex(cap_pts[0], tol.len),
        builder.add_vertex(cap_pts[1], tol.len),
    ];
    let lat_vertices = [
        builder.add_vertex(lat_pts[0], tol.len),
        builder.add_vertex(lat_pts[1], tol.len),
    ];
    let cap_curve_id = builder.add_curve(CurveGeom::Line(
        Line::new(cap_pts[0], cap_pts[1] - cap_pts[0]).ok_or(FilletError::DegenerateEdge)?,
    ));
    let cap_arc_edge = builder.add_edge(
        cap_curve_id,
        cap_vertices[0],
        cap_vertices[1],
        0.0,
        cap_pts[0].distance(cap_pts[1]),
        tol.len,
    );
    let lat_curve_id = builder.add_curve(CurveGeom::Line(
        Line::new(lat_pts[0], lat_pts[1] - lat_pts[0]).ok_or(FilletError::DegenerateEdge)?,
    ));
    let lat_arc_edge = builder.add_edge(
        lat_curve_id,
        lat_vertices[0],
        lat_vertices[1],
        0.0,
        lat_pts[0].distance(lat_pts[1]),
        tol.len,
    );
    let meridian_edge =
        |builder: &mut BrepBuilder, end_idx: usize| -> Result<EdgeId, FilletError> {
            let curve_id = builder.add_curve(CurveGeom::Line(
                Line::new(cap_pts[end_idx], lat_pts[end_idx] - cap_pts[end_idx])
                    .ok_or(FilletError::DegenerateEdge)?,
            ));
            Ok(builder.add_edge(
                curve_id,
                cap_vertices[end_idx],
                lat_vertices[end_idx],
                0.0,
                cap_pts[end_idx].distance(lat_pts[end_idx]),
                tol.len,
            ))
        };
    let meridian_edge0 = meridian_edge(&mut builder, 0)?;
    let meridian_edge1 = meridian_edge(&mut builder, 1)?;
    let meridian_edges = [meridian_edge0, meridian_edge1];
    let patch_surface = builder.add_surface(patch_geom);

    let tangent_vertex_for = |old: VertexId, sub: RimSub| -> Option<VertexId> {
        let end_idx = if old == arc_ends[0] {
            0
        } else if old == arc_ends[1] {
            1
        } else {
            return None;
        };
        Some(match sub {
            RimSub::Cap => cap_vertices[end_idx],
            RimSub::Lat => lat_vertices[end_idx],
        })
    };
    let tangent_point_for = |old: VertexId, sub: RimSub| -> Option<Vec3> {
        let end_idx = if old == arc_ends[0] {
            0
        } else if old == arc_ends[1] {
            1
        } else {
            return None;
        };
        Some(match sub {
            RimSub::Cap => cap_pts[end_idx],
            RimSub::Lat => lat_pts[end_idx],
        })
    };

    let mut vertex_map: std::collections::BTreeMap<VertexId, VertexId> =
        std::collections::BTreeMap::new();
    let mut edge_map: std::collections::BTreeMap<EdgeId, EdgeId> =
        std::collections::BTreeMap::new();
    let mut surface_map: std::collections::BTreeMap<SurfaceId, SurfaceId> =
        std::collections::BTreeMap::new();
    let mut new_face_ids: Vec<FaceId> = Vec::with_capacity(brep.faces.len());

    for (face_index, face) in brep.faces.iter().enumerate() {
        let mapped_surface = match surface_map.get(&face.surface) {
            Some(&mapped) => mapped,
            None => {
                let geometry = *brep
                    .surface(face.surface)
                    .ok_or(FilletError::DanglingReference)?;
                let mapped = builder.add_surface(geometry);
                surface_map.insert(face.surface, mapped);
                mapped
            }
        };
        let mut loop_ids: Vec<plumb_topo::LoopId> = Vec::with_capacity(face.loops.len());
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            let mut uses: Vec<(EdgeId, bool)> = Vec::with_capacity(loop_.coedges.len() + 2);
            for (coedge_pos, &coedge_id) in loop_.coedges.iter().enumerate() {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                let new_edge = if coedge.edge == edge {
                    if face_index == cap_index {
                        cap_arc_edge
                    } else if face_index == lat_index {
                        lat_arc_edge
                    } else {
                        return Err(FilletError::DegenerateEdge);
                    }
                } else if let Some(&mapped) = edge_map.get(&coedge.edge) {
                    mapped
                } else {
                    let orig = *brep
                        .edge(coedge.edge)
                        .ok_or(FilletError::DanglingReference)?;
                    let curve_geom = *brep
                        .curve(orig.curve)
                        .ok_or(FilletError::DanglingReference)?;
                    let endpoint =
                        |builder: &mut BrepBuilder,
                         vertex_map: &mut std::collections::BTreeMap<VertexId, VertexId>,
                         old: VertexId,
                         this_edge: EdgeId|
                         -> Result<VertexId, FilletError> {
                            if old == arc_ends[0] || old == arc_ends[1] {
                                let sub = sub_map
                                    .get(&(this_edge.0, old.0))
                                    .copied()
                                    .ok_or(FilletError::DegenerateEdge)?;
                                return tangent_vertex_for(old, sub)
                                    .ok_or(FilletError::DegenerateEdge);
                            }
                            Ok(match vertex_map.get(&old) {
                                Some(&mapped) => mapped,
                                None => {
                                    let point = brep
                                        .vertex(old)
                                        .ok_or(FilletError::DanglingReference)?
                                        .point;
                                    let mapped = builder.add_vertex(point, tol.len);
                                    vertex_map.insert(old, mapped);
                                    mapped
                                }
                            })
                        };
                    let new_v0 = endpoint(&mut builder, &mut vertex_map, orig.v0, coedge.edge)?;
                    let new_v1 = endpoint(&mut builder, &mut vertex_map, orig.v1, coedge.edge)?;
                    let (mut t0, mut t1) = (orig.t0, orig.t1);
                    if orig.v0 == arc_ends[0] || orig.v0 == arc_ends[1] {
                        let sub = sub_map
                            .get(&(coedge.edge.0, orig.v0.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let point =
                            tangent_point_for(orig.v0, sub).ok_or(FilletError::DegenerateEdge)?;
                        t0 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t0).distance(point) > tol.len * 4.0 {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                    if orig.v1 == arc_ends[0] || orig.v1 == arc_ends[1] {
                        let sub = sub_map
                            .get(&(coedge.edge.0, orig.v1.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let point =
                            tangent_point_for(orig.v1, sub).ok_or(FilletError::DegenerateEdge)?;
                        t1 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t1).distance(point) > tol.len * 4.0 {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                    if (t1 - t0).partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
                        return Err(FilletError::DegenerateEdge);
                    }
                    let curve_id = builder.add_curve(curve_geom);
                    let mapped = builder.add_edge(curve_id, new_v0, new_v1, t0, t1, orig.tol);
                    edge_map.insert(coedge.edge, mapped);
                    mapped
                };
                uses.push((new_edge, coedge.sense));
                let trans_edge = *brep
                    .edge(coedge.edge)
                    .ok_or(FilletError::DanglingReference)?;
                let trans_vertex = if coedge.sense {
                    trans_edge.v1
                } else {
                    trans_edge.v0
                };
                let end_idx = if trans_vertex == arc_ends[0] {
                    Some(0usize)
                } else if trans_vertex == arc_ends[1] {
                    Some(1usize)
                } else {
                    None
                };
                if let Some(end_idx) = end_idx {
                    if face_index == endpoint_at[end_idx] {
                        let next_id = loop_.coedges[(coedge_pos + 1) % loop_.coedges.len()];
                        let next_coedge =
                            brep.coedge(next_id).ok_or(FilletError::DanglingReference)?;
                        let prev_sub = sub_map
                            .get(&(coedge.edge.0, trans_vertex.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let next_sub = sub_map
                            .get(&(next_coedge.edge.0, trans_vertex.0))
                            .copied()
                            .ok_or(FilletError::DegenerateEdge)?;
                        let prev_vertex = tangent_vertex_for(trans_vertex, prev_sub)
                            .ok_or(FilletError::DegenerateEdge)?;
                        let next_vertex = tangent_vertex_for(trans_vertex, next_sub)
                            .ok_or(FilletError::DegenerateEdge)?;
                        if prev_vertex == cap_vertices[end_idx]
                            && next_vertex == lat_vertices[end_idx]
                        {
                            uses.push((meridian_edges[end_idx], true));
                        } else if prev_vertex == lat_vertices[end_idx]
                            && next_vertex == cap_vertices[end_idx]
                        {
                            uses.push((meridian_edges[end_idx], false));
                        } else {
                            return Err(FilletError::DegenerateEdge);
                        }
                    }
                }
            }
            loop_ids.push(builder.add_loop(&uses));
        }
        new_face_ids.push(builder.add_face(mapped_surface, face.same_sense, &loop_ids, face.tol));
    }

    let patch_loop = if cap_sense {
        builder.add_loop(&[
            (cap_arc_edge, false),
            (meridian_edge0, true),
            (lat_arc_edge, true),
            (meridian_edge1, false),
        ])
    } else {
        builder.add_loop(&[
            (cap_arc_edge, true),
            (meridian_edge1, true),
            (lat_arc_edge, false),
            (meridian_edge0, false),
        ])
    };
    let patch_face = builder.add_face(patch_surface, patch_same_sense, &[patch_loop], tol.len);

    for (shell_idx, shell) in brep.shells.iter().enumerate() {
        let mut faces: Vec<FaceId> = shell
            .faces
            .iter()
            .map(|face_id| new_face_ids[face_id.index()])
            .collect();
        if shell_idx == shell_index {
            faces.push(patch_face);
        }
        builder.add_shell(&faces, shell.orientation);
    }
    let result = builder.finish().map_err(|_| FilletError::DegenerateEdge)?;
    validate(&result).map_err(FilletError::InvalidResult)?;
    Ok(result)
}

/// Fillet the straight `edge` of `brep` with the given `radius`: a convex
/// edge loses its corner prism, a reflex (concave) edge gains the mirror
/// prism as a round.
///
/// The edge must be shared by exactly two planar faces whose dihedral is
/// convex or reflex, and both tangent points (at distance `r / tan(phi/2)`
/// from the edge along each face, `phi` the interior dihedral, in
/// magnitude) must lie within the faces.
/// Faces at the edge endpoints must be planar, coplanar at each end, and
/// not parallel to the edge; they may be slanted to it at any dihedral,
/// in which case the cylinder is trimmed by the plane–cylinder conic
/// (sampled) rather than by a circular arc, and the tangent/plane
/// intersections must lie on the boundary edges incident to the
/// endpoints.
///
/// A full circular rim edge between one planar cap and one cylindrical
/// or conical face whose axis is perpendicular to the cap plane through
/// the circle centre is filleted instead with a torus patch (see the
/// module docs); the straight-edge rules above then apply in
/// cross-section.
///
/// # Errors
///
/// Returns [`FilletError`] for invalid radius, dangling references,
/// non-planar or multi-loop adjacent faces, a non-straight edge, a
/// neither-convex-nor-reflex or flat (degenerate) dihedral, a radius
/// reaching outside a face, or when the result fails validation.
pub fn fillet_edge(brep: &Brep, edge: EdgeId, radius: f64, tol: Tol) -> Result<Brep, FilletError> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(FilletError::InvalidRadius { value: radius });
    }
    let edge_ref = *brep.edge(edge).ok_or(FilletError::DanglingReference)?;
    let start = brep
        .vertex(edge_ref.v0)
        .ok_or(FilletError::DanglingReference)?
        .point;
    let end = brep
        .vertex(edge_ref.v1)
        .ok_or(FilletError::DanglingReference)?
        .point;

    // Adjacent faces through the edge's coedges, in face order. Planarity is
    // checked before the count and straightness so curved-face edges report
    // the face problem rather than the curve — except the supported
    // plane/cylinder/cone rim configuration, which is dispatched first.
    let mut adjacent_indices: Vec<usize> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge && !adjacent_indices.contains(&index) {
                    adjacent_indices.push(index);
                }
            }
        }
    }
    if adjacent_indices.len() == 2 {
        if let Some(CurveGeom::Circle(circle)) = brep.curve(edge_ref.curve).copied() {
            let mut planes = 0usize;
            let mut laterals = 0usize;
            for &index in &adjacent_indices {
                match brep.surface(brep.faces[index].surface) {
                    Some(SurfaceGeom::Plane(_)) => planes += 1,
                    Some(SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_)) => laterals += 1,
                    _ => {}
                }
            }
            if planes == 1 && laterals == 1 {
                let span = (edge_ref.t1 - edge_ref.t0).abs();
                let full_circle_tol = 1e-6; // numeric-const: full-circle span tolerance (rad)
                if (span - std::f64::consts::TAU).abs() <= full_circle_tol {
                    return fillet_rim_edge(brep, edge, radius, tol, &adjacent_indices, circle);
                }
                return fillet_arc_edge(brep, edge, radius, tol);
            }
        }
    }
    // Straight plane+cylinder edge with the cylinder axis parallel to
    // the edge: dispatch to the cylindrical-patch assembly before the
    // planar-only rejection below.
    if adjacent_indices.len() == 2 && matches!(brep.curve(edge_ref.curve), Some(CurveGeom::Line(_)))
    {
        let mut planes = 0usize;
        let mut cylinders = 0usize;
        let mut lat_axis: Option<Vec3> = None;
        for &index in &adjacent_indices {
            match brep.surface(brep.faces[index].surface) {
                Some(SurfaceGeom::Plane(_)) => planes += 1,
                Some(SurfaceGeom::Cylinder(cylinder)) => {
                    cylinders += 1;
                    lat_axis = Some(cylinder.axis);
                }
                _ => {}
            }
        }
        if planes == 1 && cylinders == 1 {
            if let Some(axis_dir) = lat_axis {
                let edge_dir = (end - start).normalized();
                let parallel_tol = 1e-6; // numeric-const: cylinder-axis/edge parallelism tolerance
                if let Some(dir) = edge_dir
                    && dir.dot(axis_dir).abs() >= 1.0 - parallel_tol
                {
                    return fillet_plane_cylinder_edge(brep, edge, radius, tol);
                }
            }
        }
    }
    for &index in &adjacent_indices {
        let face = &brep.faces[index];
        let surface = brep
            .surface(face.surface)
            .ok_or(FilletError::DanglingReference)?;
        if surface.as_plane().is_none() {
            return Err(FilletError::NonPlanarFace {
                face: FaceId(index as u32),
            });
        }
    }
    if adjacent_indices.len() != 2 {
        return Err(FilletError::DegenerateEdge);
    }

    // The edge must be a straight line segment.
    let curve = brep
        .curve(edge_ref.curve)
        .ok_or(FilletError::DanglingReference)?;
    if !matches!(curve, CurveGeom::Line(_)) {
        return Err(FilletError::NonStraightEdge);
    }
    let axis = (end - start)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let length = start.distance(end);
    if length.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::DegenerateEdge);
    }

    // Prepare the two faces: outward normal, in-face direction from the edge,
    // and outline.
    let mut faces: Vec<AdjacentFace> = Vec::with_capacity(2);
    for &index in &adjacent_indices {
        let face = &brep.faces[index];
        let surface = *brep
            .surface(face.surface)
            .ok_or(FilletError::DanglingReference)?;
        let plane = surface.as_plane().expect("checked planar");
        let normal = if face.same_sense {
            plane.normal()
        } else {
            -plane.normal()
        };
        // Loop traversal direction of this edge in this face.
        let mut traversal = axis;
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge && !coedge.sense {
                    traversal = -axis;
                }
            }
        }
        let inward = normal
            .cross(traversal)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?;
        faces.push(AdjacentFace {
            index,
            surface,
            same_sense: face.same_sense,
            normal,
            inward,
            outline: face_outline(brep, index, tol)?,
        });
    }
    // Convexity: stepping from the edge into either face must stay on the
    // material side of the other face's plane for a convex edge (both
    // products negative). A reflex edge reverses both products, a flat
    // edge makes both zero, and mixed signs are neither.
    let [first_face, second_face] = [&faces[0], &faces[1]];
    let step_first = first_face.inward.dot(second_face.normal);
    let step_second = second_face.inward.dot(first_face.normal);
    if step_first.abs() <= tol.ang || step_second.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let reflex = if step_first < 0.0 && step_second < 0.0 {
        false
    } else if step_first > 0.0 && step_second > 0.0 {
        true
    } else {
        return Err(FilletError::NonConvex);
    };

    // Centre line of the fillet cylinder: at distance r from both face planes
    // along the bisector, i.e. offset from the edge line by
    // -(n1+n2) * 2r / |n1+n2|^2 for a convex edge (inside the material;
    // its length is r / sin(phi/2) for interior dihedral phi) and by the
    // negated offset for a reflex edge (in the empty notch, at distance
    // r / sin((2*pi-phi)/2) from the edge). Tangent points are then
    // centre + n_i * r (convex) or centre - n_i * r (reflex), each at
    // distance |r / tan(phi/2)| from the edge along its face.
    let normal_sum = first_face.normal + second_face.normal;
    let sum_length_squared = normal_sum.length_squared();
    if sum_length_squared.partial_cmp(&(tol.ang)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::DegenerateEdge);
    }
    let centre_offset =
        normal_sum * (if reflex { 2.0 } else { -2.0 } * radius / sum_length_squared);
    let centre_start = start + centre_offset;

    // Order the faces so the tool's loop pattern (documented on
    // `removal_tool`) is outward.
    let (first, second) = if first_face.inward.cross(second_face.inward).dot(axis) > 0.0 {
        (second_face, first_face)
    } else {
        (first_face, second_face)
    };
    // Radial directions from the centre line to the tangent points.
    let radial_sign = if reflex { -1.0 } else { 1.0 };
    let radial_first = first.normal * radial_sign;
    let radial_second = second.normal * radial_sign;

    // Faces incident to either edge endpoint (other than the adjacent two
    // are endpoint faces whose corner the fillet cuts off).
    let incident = |vertex_id: plumb_topo::VertexId| -> Vec<bool> {
        let mut flags = vec![false; brep.faces.len()];
        for (index, face) in brep.faces.iter().enumerate() {
            for &loop_id in &face.loops {
                let Some(loop_) = brep.loop_(loop_id) else {
                    continue;
                };
                for &coedge_id in &loop_.coedges {
                    let Some(coedge) = brep.coedge(coedge_id) else {
                        continue;
                    };
                    let Some(edge_ref) = brep.edge(coedge.edge) else {
                        continue;
                    };
                    if edge_ref.v0 == vertex_id || edge_ref.v1 == vertex_id {
                        flags[index] = true;
                    }
                }
            }
        }
        flags
    };
    let at_start = incident(edge_ref.v0);
    let at_end = incident(edge_ref.v1);

    let has_cylinder_endpoint = |flags: &[bool]| {
        brep.faces.iter().enumerate().any(|(index, face)| {
            flags[index]
                && index != first.index
                && index != second.index
                && matches!(brep.surface(face.surface), Some(SurfaceGeom::Cylinder(_)))
        })
    };
    // A planar endpoint piece lying in one of the adjacent faces' planes
    // is a beyond-cap strip of that adjacent face, split off by a
    // previous fillet at a shared corner — not an endpoint face that
    // determines a cap plane (its plane contains this edge's direction,
    // so the cap check below would reject it as parallel). When a
    // previous fillet's cylinder also meets the vertex (the artificial
    // cap case), such a piece is kept clipped to the beyond-cap side,
    // exactly like the cylindrical piece.
    let adjacent_coplanar = |surface: &SurfaceGeom| -> bool {
        let Some(plane) = surface.as_plane() else {
            return false;
        };
        let normal = plane.normal();
        [first, second].iter().any(|adjacent| {
            let adjacent_plane = adjacent.surface.as_plane().expect("checked planar");
            normal.dot(adjacent_plane.normal()).abs() >= 1.0 - tol.ang
                && (plane.origin - adjacent_plane.origin)
                    .dot(adjacent_plane.normal())
                    .abs()
                    <= tol.len * 4.0 // numeric-const: coplanar strip plane-offset tolerance (4x model tolerance)
        })
    };

    // The plane trimming the fillet at one end: the (single) plane of the
    // endpoint faces there, perpendicular to the edge only when no other
    // face meets the vertex. All endpoint faces at an end must be
    // coplanar with it, planar, and not parallel to the edge — a plane
    // parallel to the edge would cut the cylinder in generators, not a
    // conic corner trim.
    let collect_cap = |flags: &[bool],
                       vertex_point: Vec3,
                       fallback_normal: Vec3|
     -> Result<EndCap, FilletError> {
        let mut cap: Option<EndCap> = None;
        for (index, face) in brep.faces.iter().enumerate() {
            if !flags[index] || index == first.index || index == second.index {
                continue;
            }
            let surface = *brep
                .surface(face.surface)
                .ok_or(FilletError::DanglingReference)?;
            // A cylindrical endpoint face is the face of a previous
            // fillet meeting this vertex (sequential multi-edge fillets
            // trim this edge at the previous fillet's arc). It does not
            // determine the cap plane: the perpendicular fallback through
            // the (trimmed) vertex is used, the cylindrical piece is kept
            // clipped to the beyond-cap side below, and a planar cap
            // piece closes the prism at that plane. Other non-planar
            // endpoint faces keep the degenerate rejection.
            if matches!(surface, SurfaceGeom::Cylinder(_)) {
                continue;
            }
            if has_cylinder_endpoint(flags) && adjacent_coplanar(&surface) {
                continue;
            }
            let plane = surface.as_plane().ok_or(FilletError::DegenerateEdge)?;
            let plane_normal = plane.normal();
            if plane_normal.dot(axis).abs() <= tol.ang {
                return Err(FilletError::DegenerateEdge);
            }
            match &cap {
                None => {
                    cap = Some(EndCap {
                        plane_point: vertex_point,
                        plane_normal,
                        surface,
                        same_sense: face.same_sense,
                        fallback: false,
                    });
                }
                Some(existing) => {
                    if existing.plane_normal.dot(plane_normal).abs() < 1.0 - tol.ang {
                        return Err(FilletError::DegenerateEdge);
                    }
                }
            }
        }
        match cap {
            Some(cap) => Ok(cap),
            None => Ok(EndCap {
                plane_point: vertex_point,
                plane_normal: fallback_normal,
                surface: SurfaceGeom::Plane(
                    Plane::from_normal(vertex_point, fallback_normal)
                        .ok_or(FilletError::DegenerateEdge)?,
                ),
                same_sense: true,
                fallback: true,
            }),
        }
    };
    let start_cap = collect_cap(&at_start, start, -axis)?;
    let end_cap = collect_cap(&at_end, end, axis)?;

    // An end is an artificial cap when the previous-fillet cylinder face
    // is the only endpoint face there (the fallback plane was used): the
    // assembly then also keeps the adjacent faces' beyond-cap strips on
    // the removed side of their tangent lines and adds a planar cap
    // piece in the fallback plane, which is exactly the boundary the
    // sequential prism produces at the trimmed vertex.
    let start_artificial = start_cap.fallback && has_cylinder_endpoint(&at_start);
    let end_artificial = end_cap.fallback && has_cylinder_endpoint(&at_end);

    // Tangent points where the fillet meets the endpoint planes: the
    // intersections of the two tangent lines with those planes (the
    // axial tangent points of the perpendicular slice when the planes
    // are perpendicular). These are the ends of the tangent segments
    // in the adjacent faces and the endpoints of the conic trims.
    let t1_start = tangent_plane_point(
        centre_start,
        axis,
        radial_first,
        radius,
        start_cap.plane_point,
        start_cap.plane_normal,
        tol,
    )?;
    let t2_start = tangent_plane_point(
        centre_start,
        axis,
        radial_second,
        radius,
        start_cap.plane_point,
        start_cap.plane_normal,
        tol,
    )?;
    let t1_end = tangent_plane_point(
        centre_start,
        axis,
        radial_first,
        radius,
        end_cap.plane_point,
        end_cap.plane_normal,
        tol,
    )?;
    let t2_end = tangent_plane_point(
        centre_start,
        axis,
        radial_second,
        radius,
        end_cap.plane_point,
        end_cap.plane_normal,
        tol,
    )?;
    let tangents: [(Vec3, Vec3, &AdjacentFace); 2] =
        [(t1_start, t1_end, first), (t2_start, t2_end, second)];

    // Tangent extents: the tangent segments (at both endpoint planes on
    // the face boundary, and mid-edge strictly inside) must lie in their
    // faces.
    for (t_start, t_end, face) in &tangents {
        let plane = face.surface.as_plane().expect("checked planar");
        let project = |point: Vec3| {
            let rel = point - plane.origin;
            Vec2::new(rel.dot(plane.u_axis), rel.dot(plane.v_axis))
        };
        let outline2d: Vec<Vec2> = face.outline.iter().map(|&p| project(p)).collect();
        let tangent_length = (*t_start - start).dot(face.inward);
        if tangent_length.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
            return Err(FilletError::DegenerateEdge);
        }
        for point in [t_start, t_end] {
            let uv = project(*point);
            if distance_to_outline(uv, &outline2d) > tol.len && !point_in_outline(uv, &outline2d) {
                return Err(FilletError::RadiusTooLarge { radius });
            }
        }
        let mid = (*t_start + *t_end) * 0.5;
        let uv_mid = project(mid);
        if distance_to_outline(uv_mid, &outline2d) <= tol.len
            || !point_in_outline(uv_mid, &outline2d)
        {
            return Err(FilletError::RadiusTooLarge { radius });
        }
    }

    // Trim chains where the cylinder meets the endpoint planes: the
    // sampled plane–cylinder conics from the first tangent point to the
    // second (circular arcs for perpendicular planes). Both ends share
    // one segment count (the larger of the two needs) so the cylinder
    // face zips between equal-density chains at both ends, as in the
    // perpendicular slice.
    let mut segments = conic_segment_count(
        centre_start,
        axis,
        radial_first,
        radial_second,
        radius,
        start_cap.plane_point,
        start_cap.plane_normal,
        tol,
    )?
    .max(conic_segment_count(
        centre_start,
        axis,
        radial_first,
        radial_second,
        radius,
        end_cap.plane_point,
        end_cap.plane_normal,
        tol,
    )?);
    if start_artificial || end_artificial {
        // At an artificial cap the closing segment from a tangent
        // point to the trimmed vertex runs along the arc's tangent
        // there. Stitch's T-junction pass (vertices within
        // `10 * tol.len` of a segment are inserted into it) would
        // then insert the arc's first sample points into that closing
        // segment as well, making the first arc sub-segment shared by
        // three faces. Coarsen the arc step so the first sample
        // deviates from the tangent line by more than that window
        // (`r(1-cos step) ~ r*step^2/2 >= 40 * tol.len` here, four
        // times the junction window), at a small faceting cost.
        let (_, sweep) = radial_frame(radial_first, radial_second)?;
        let graze_step = (80.0 * tol.len / radius).sqrt(); // numeric-const: graze-clearance step factor (40x junction window)
        let graze_cap = (sweep / graze_step).floor() as usize;
        segments = segments.min(graze_cap.max(1));
    }
    let chain_start = conic_points_with_segments(
        centre_start,
        axis,
        radial_first,
        radial_second,
        radius,
        start_cap.plane_point,
        start_cap.plane_normal,
        tol,
        segments,
    )?;
    let chain_end = conic_points_with_segments(
        centre_start,
        axis,
        radial_first,
        radial_second,
        radius,
        end_cap.plane_point,
        end_cap.plane_normal,
        tol,
        segments,
    )?;
    for (chain_point, tangent_point) in [
        (chain_start[0], t1_start),
        (
            *chain_start.last().ok_or(FilletError::DegenerateEdge)?,
            t2_start,
        ),
        (chain_end[0], t1_end),
        (
            *chain_end.last().ok_or(FilletError::DegenerateEdge)?,
            t2_end,
        ),
    ] {
        if chain_point.distance(tangent_point) > tol.len * 4.0 {
            return Err(FilletError::DegenerateEdge);
        }
    }
    let (side, sweep) = radial_frame(radial_first, radial_second)?;
    let mid_start = conic_point(
        centre_start,
        axis,
        radial_first,
        side,
        radius,
        start_cap.plane_point,
        start_cap.plane_normal,
        sweep * 0.5,
        tol,
    )?;
    let mid_end = conic_point(
        centre_start,
        axis,
        radial_first,
        side,
        radius,
        end_cap.plane_point,
        end_cap.plane_normal,
        sweep * 0.5,
        tol,
    )?;

    // Spherical corner detection (artificial-cap path only): this end is
    // the third edge at a trihedral corner when a prior fillet cylinder
    // meets the trimmed vertex (the artificial cap), a second prior
    // fillet cylinder of the same radius passes through the sphere
    // centre (the current cylinder centre-line point in the cap plane)
    // along the third mutually perpendicular direction, and the pair
    // was closed by a flat cap face in the plane through the centre
    // perpendicular to that second axis. The three corner plane
    // outward normals are then mutually perpendicular, the sphere
    // centre is at distance `radius` from each, and the patch vertices
    // are the two current tangent points plus `centre + r * n_third`.
    // Any failed check returns `None` and the end keeps its flat cap.
    let detect_sphere_corner = |artificial: bool,
                                flags: &[bool],
                                cap: &EndCap,
                                t_first: Vec3,
                                t_second: Vec3,
                                chain: &[Vec3]|
     -> Option<SphereCorner> {
        if !artificial || reflex {
            return None;
        }
        let ortho_tol = 1e-6; // numeric-const: trihedral orthogonality tolerance (unit dot)
        let centre =
            axis_plane_point(centre_start, axis, cap.plane_point, cap.plane_normal, tol).ok()?;
        let third_dir = cap.plane_normal;
        if first.normal.dot(second.normal).abs() > ortho_tol
            || first.normal.dot(third_dir).abs() > ortho_tol
            || second.normal.dot(third_dir).abs() > ortho_tol
        {
            return None;
        }
        let third_point = centre + third_dir * radius;
        if (t_first - (centre + first.normal * radius)).length() > tol.len * 4.0
            || (t_second - (centre + second.normal * radius)).length() > tol.len * 4.0
        {
            return None;
        }
        // The one prior fillet cylinder at this trimmed vertex.
        let mut prior: Option<(usize, Vec3)> = None;
        for (index, face) in brep.faces.iter().enumerate() {
            if !flags[index] || index == first.index || index == second.index {
                continue;
            }
            let Some(SurfaceGeom::Cylinder(cylinder)) = brep.surface(face.surface) else {
                continue;
            };
            if (cylinder.radius - radius).abs() > tol.len * 4.0 {
                continue;
            }
            let cyl_axis = cylinder.axis.normalized()?;
            if cyl_axis.dot(axis).abs() > ortho_tol {
                continue;
            }
            let rel = centre - cylinder.origin;
            if (rel - cyl_axis * rel.dot(cyl_axis)).length() > tol.len * 4.0 {
                continue;
            }
            if prior.is_some() {
                return None;
            }
            prior = Some((index, cyl_axis));
        }
        let (prior_face, prior_axis) = prior?;
        // `axis_t` is the tangent point on the adjacent face whose
        // normal is parallel to the prior cylinder's axis; the prior
        // cylinder's sphere arc instead joins `other_t` to the third
        // point (both directions are perpendicular to its axis), and
        // the second cylinder's arc joins `axis_t` to the third point.
        let (axis_t, other_t, other_dir) = if prior_axis.dot(first.normal).abs() >= 1.0 - ortho_tol
        {
            (t_first, t_second, second.normal)
        } else if prior_axis.dot(second.normal).abs() >= 1.0 - ortho_tol {
            (t_second, t_first, first.normal)
        } else {
            return None;
        };
        // The second prior cylinder: same radius, axis through the
        // centre along the remaining direction, and its outline passes
        // through the third tangent point and the other tangent point
        // (its end arc is the sphere/cylinder circle there).
        let mut second_cylinder: Option<(usize, Vec3)> = None;
        for (index, face) in brep.faces.iter().enumerate() {
            if index == prior_face
                || index == first.index
                || index == second.index
                || face.loops.len() != 1
            {
                continue;
            }
            let Some(SurfaceGeom::Cylinder(cylinder)) = brep.surface(face.surface) else {
                continue;
            };
            if (cylinder.radius - radius).abs() > tol.len * 4.0 {
                continue;
            }
            let cyl_axis = cylinder.axis.normalized()?;
            if cyl_axis.dot(axis).abs() > ortho_tol || cyl_axis.dot(prior_axis).abs() > ortho_tol {
                continue;
            }
            let rel = centre - cylinder.origin;
            if (rel - cyl_axis * rel.dot(cyl_axis)).length() > tol.len * 4.0 {
                continue;
            }
            let outline = loop_outline(brep, face.loops[0], tol).ok()?;
            if !outline
                .iter()
                .any(|point| point.distance(third_point) <= tol.len * 4.0)
                || !outline
                    .iter()
                    .any(|point| point.distance(axis_t) <= tol.len * 4.0)
            {
                continue;
            }
            if second_cylinder.is_some() {
                return None;
            }
            second_cylinder = Some((index, cyl_axis));
        }
        let (second_face, second_axis) = second_cylinder?;
        if second_axis.dot(other_dir).abs() < 1.0 - ortho_tol {
            return None;
        }
        // The flat cap closing the first two fillets at this corner:
        // planar, in the plane through the centre perpendicular to the
        // second cylinder's axis, through both remaining tangent points.
        let mut flat_cap_faces: Vec<usize> = Vec::new();
        for (index, face) in brep.faces.iter().enumerate() {
            if index == prior_face
                || index == second_face
                || index == first.index
                || index == second.index
                || face.loops.len() != 1
            {
                continue;
            }
            let Some(plane) = brep.surface(face.surface).and_then(SurfaceGeom::as_plane) else {
                continue;
            };
            let plane_normal = plane.normal();
            if plane_normal.dot(second_axis).abs() < 1.0 - ortho_tol {
                continue;
            }
            if (plane.origin - centre).dot(plane_normal).abs() > tol.len * 4.0 {
                continue;
            }
            let outline = loop_outline(brep, face.loops[0], tol).ok()?;
            if outline
                .iter()
                .any(|point| point.distance(third_point) <= tol.len * 4.0)
                && outline
                    .iter()
                    .any(|point| point.distance(axis_t) <= tol.len * 4.0)
            {
                flat_cap_faces.push(index);
            }
        }
        if flat_cap_faces.is_empty() {
            return None;
        }
        // The prior cylinder clipped at the centre plane must close
        // exactly on the two sphere-arc endpoints.
        let prior_outline = loop_outline(brep, brep.faces[prior_face].loops[0], tol).ok()?;
        let centroid = prior_outline
            .iter()
            .fold(Vec3::ZERO, |sum, point| sum + *point)
            / prior_outline.len() as f64;
        let signed = (centroid - centre).dot(prior_axis);
        if signed.abs() <= tol.len {
            return None;
        }
        let prior_keep_dir = if signed >= 0.0 {
            prior_axis
        } else {
            -prior_axis
        };
        let clipped = dedupe_ring(&clip_keep(&prior_outline, centre, prior_keep_dir), tol);
        if clipped.len() < 3 {
            return None;
        }
        let nearest_index = |points: &[Vec3], target: Vec3| {
            points
                .iter()
                .enumerate()
                .min_by(|(_, a), (_, b)| a.distance(target).total_cmp(&b.distance(target)))
                .map(|(index, point)| (index, point.distance(target)))
        };
        let (prior_index, prior_distance) = nearest_index(&clipped, other_t)?;
        let (third_index, third_distance) = nearest_index(&clipped, third_point)?;
        if prior_distance > tol.len * 4.0 || third_distance > tol.len * 4.0 {
            return None;
        }
        let count = clipped.len();
        if (prior_index + 1) % count != third_index && (third_index + 1) % count != prior_index {
            return None;
        }
        let prior_arc = sphere_arc_points(centre, other_dir, third_dir, radius, segments);
        let arc_second_third =
            sphere_arc_points(centre, second.normal, third_dir, radius, segments);
        let arc_third_first = sphere_arc_points(centre, third_dir, first.normal, radius, segments);
        let mut ring: Vec<Vec3> = chain.to_vec();
        ring.extend(arc_second_third.iter().skip(1).copied());
        ring.extend(
            arc_third_first
                .iter()
                .skip(1)
                .take(arc_third_first.len().saturating_sub(2))
                .copied(),
        );
        let outward = (first.normal + second.normal + third_dir).normalized()?;
        // Frame: pole along `first - second` (perpendicular to the patch
        // centre direction), so the patch stays far from both poles and
        // the azimuth seam; `(e1, e2, axis)` right-handed.
        let pole = (first.normal - second.normal).normalized()?;
        let e1 = (outward - pole * outward.dot(pole)).normalized()?;
        let e2 = pole.cross(e1);
        Some(SphereCorner {
            centre,
            outward,
            prior_face,
            prior_keep_dir,
            flat_cap_faces,
            prior_arc,
            ring,
            surface: Sphere {
                center: centre,
                radius,
                e1,
                e2,
                axis: pole,
            },
        })
    };
    let start_sphere = detect_sphere_corner(
        start_artificial,
        &at_start,
        &start_cap,
        t1_start,
        t2_start,
        &chain_start,
    );
    let end_sphere = detect_sphere_corner(
        end_artificial,
        &at_end,
        &end_cap,
        t1_end,
        t2_end,
        &chain_end,
    );

    let tool = removal_tool(
        start,
        end,
        axis,
        first,
        second,
        radial_first,
        radial_second,
        reflex,
        centre_offset,
        radius,
        tol,
        &start_cap,
        &end_cap,
        t1_start,
        t2_start,
        t1_end,
        t2_end,
        mid_start,
        mid_end,
    )?;

    // Assemble the result from face pieces and stitch them with the exact
    // tool's cylindrical surface. A direct arrangement difference was tried
    // first: the tangent seams where the cylinder meets the adjacent planes
    // have no sign change for the marching intersector to seed, and the
    // coincident end-cap planes leave sliver pieces that fail stitching
    // with overused edges. The pieces here are exact instead: adjacent
    // faces clipped at their tangent lines, endpoint faces with the corner
    // replaced along the trim conic (an arc for perpendicular planes, the
    // sampled ellipse otherwise; cut off for a fillet, extended by the
    // tool's end cap for a round), all other faces unchanged, plus the
    // cylindrical fillet face.
    let cylinder_surface_id = tool
        .surfaces
        .iter()
        .position(|surface| matches!(surface, SurfaceGeom::Cylinder(_)))
        .ok_or(FilletError::DegenerateEdge)? as u32;

    // Endpoint faces at one end may arrive as several coplanar pieces
    // (boolean results split a face along the cutting planes, so neither
    // piece alone contains both tangent points). When there is more than
    // one, merge their outlines into the union outline and emit a single
    // piece for the group, represented by its first face's surface.
    let endpoint_group = |flags: &[bool]| -> Result<(Vec<usize>, Option<Vec<Vec3>>), FilletError> {
        // Only planar faces join the coplanar group; a cylindrical
        // endpoint face (a previous fillet) is emitted separately as a
        // beyond-cap clipped piece in the loop below, as is an
        // adjacent-coplanar strip piece at an artificial cap.
        let indices: Vec<usize> = brep
            .faces
            .iter()
            .enumerate()
            .filter(|(index, face)| {
                flags[*index]
                    && *index != first.index
                    && *index != second.index
                    && brep.surface(face.surface).is_some_and(|surface| {
                        surface.as_plane().is_some()
                            && !(has_cylinder_endpoint(flags) && adjacent_coplanar(surface))
                    })
            })
            .map(|(index, _)| index)
            .collect();
        if indices.len() <= 1 {
            return Ok((indices, None));
        }
        let mut group_outward: Option<Vec3> = None;
        let mut outlines: Vec<Vec<Vec3>> = Vec::with_capacity(indices.len());
        for &index in &indices {
            let face = &brep.faces[index];
            if face.loops.len() != 1 {
                return Err(FilletError::DegenerateEdge);
            }
            let surface = *brep
                .surface(face.surface)
                .ok_or(FilletError::DanglingReference)?;
            let plane = surface.as_plane().ok_or(FilletError::DegenerateEdge)?;
            let outward = if face.same_sense {
                plane.normal()
            } else {
                -plane.normal()
            };
            match group_outward {
                None => group_outward = Some(outward),
                Some(reference) if reference.dot(outward) <= 0.0 => {
                    return Err(FilletError::DegenerateEdge);
                }
                _ => {}
            }
            outlines.push(loop_outline(brep, face.loops[0], tol)?);
        }
        Ok((indices, Some(merged_coplanar_outline(&outlines, tol)?)))
    };
    let (start_group, start_merged) = endpoint_group(&at_start)?;
    let (end_group, end_merged) = endpoint_group(&at_end)?;

    let mut pieces: Vec<Polygon> = Vec::with_capacity(brep.faces.len() + 1);
    for (index, face) in brep.faces.iter().enumerate() {
        let surface = *brep
            .surface(face.surface)
            .ok_or(FilletError::DanglingReference)?;
        let reference = match surface.as_plane() {
            Some(plane) => plane.normal(),
            None => {
                let outline0 = loop_outline(brep, face.loops[0], tol)?;
                let uv = surface
                    .invert(outline0[0])
                    .unwrap_or_else(|| surface.closest_point(outline0[0]).0);
                surface.normal(uv).unwrap_or(Vec3::Z)
            }
        };
        let outward = if face.same_sense {
            reference
        } else {
            -reference
        };
        let mut holes: Vec<Vec<Vec3>> = Vec::new();
        for &loop_id in face.loops.iter().skip(1) {
            holes.push(loop_outline(brep, loop_id, tol)?);
        }
        let make_piece = |mut verts: Vec<Vec3>, mut piece_holes: Vec<Vec<Vec3>>| {
            if verts.len() < 3 {
                return None;
            }
            if newell_normal(&verts).dot(outward) < 0.0 {
                verts.reverse();
                for hole in &mut piece_holes {
                    hole.reverse();
                }
            }
            Polygon::new(verts, outward).map(|mut polygon| {
                polygon.holes = piece_holes;
                polygon
            })
        };
        let push_piece = |pieces: &mut Vec<Polygon>, polygon: Option<Polygon>| {
            if let Some(mut polygon) = polygon {
                polygon.surface = Some((0, face.surface));
                pieces.push(polygon);
            }
        };
        if index == first.index || index == second.index {
            let (adjacent, tangent_point, tangent_end) = if index == first.index {
                (first, t1_start, t1_end)
            } else {
                (second, t2_start, t2_end)
            };
            let far = clip_keep(&adjacent.outline, tangent_point, adjacent.inward);
            // With an artificial cap the tangent plane passes through
            // on-plane outline vertices, and the clip then emits
            // coincident intersection points; drop those duplicates.
            let far = if start_artificial || end_artificial {
                dedupe_ring(&far, tol)
            } else {
                far
            };
            push_piece(&mut pieces, make_piece(far, Vec::new()));
            // At an artificial cap the prism stops at the cap plane
            // through the trimmed vertex, so the part of this face on
            // the removed side of the tangent line but beyond the cap
            // is still boundary: emit it as a separate strip piece
            // (the two pieces partition the outline along the tangent
            // line and share only that boundary).
            for (artificial, tangent_at_end, vertex_at_end, is_start) in [
                (start_artificial, tangent_point, start, true),
                (end_artificial, tangent_end, end, false),
            ] {
                // At a spherical corner the sphere patch replaces the
                // beyond-cap strip of this adjacent face.
                let sphere_here = if is_start {
                    start_sphere.is_some()
                } else {
                    end_sphere.is_some()
                };
                if !artificial || sphere_here {
                    continue;
                }
                let cap = if is_start { &start_cap } else { &end_cap };
                let removed_side = clip_keep(&adjacent.outline, tangent_at_end, -adjacent.inward);
                let strip = clip_keep(
                    &removed_side,
                    vertex_at_end,
                    beyond_cap_dir(cap.plane_normal, axis, is_start),
                );
                let strip = dedupe_ring(&strip, tol);
                // A strip that is only the cap line (the face ends at
                // the cap plane) has no area and must not become a piece.
                if strip.len() >= 3 && newell_normal(&strip).length() > tol.len * tol.len {
                    push_piece(&mut pieces, make_piece(strip, Vec::new()));
                }
            }
        } else if at_start[index] && at_end[index] {
            return Err(FilletError::DegenerateEdge);
        } else if (at_start[index] || at_end[index])
            && (surface.as_plane().is_none()
                || (adjacent_coplanar(&surface)
                    && ((at_start[index] && start_artificial)
                        || (at_end[index] && end_artificial))))
        {
            // Cylindrical endpoint face from a previous fillet, or an
            // adjacent-coplanar strip piece at an artificial cap: keep the
            // portion beyond this end's cap plane (the whole face when
            // the cap is the artificial fallback through the trimmed
            // vertex, as its outline already lies on that side).
            if face.loops.len() != 1 {
                return Err(FilletError::DegenerateEdge);
            }
            let is_start = at_start[index];
            // At a spherical corner: the prior cylinder is clipped at
            // the sphere-centre plane perpendicular to its axis, with
            // the closing chord replaced by the sampled sphere/cylinder
            // arc; an adjacent-coplanar strip piece is dropped (the
            // sphere patch replaces it).
            let sphere_here = if is_start { &start_sphere } else { &end_sphere };
            if let Some(sphere) = sphere_here {
                if index == sphere.prior_face {
                    let outline = loop_outline(brep, face.loops[0], tol)?;
                    let clipped = dedupe_ring(
                        &clip_keep(&outline, sphere.centre, sphere.prior_keep_dir),
                        tol,
                    );
                    let nearest_index = |target: Vec3| {
                        clipped
                            .iter()
                            .enumerate()
                            .min_by(|(_, a), (_, b)| {
                                a.distance(target).total_cmp(&b.distance(target))
                            })
                            .map(|(position, _)| position)
                    };
                    let arc_start = sphere
                        .prior_arc
                        .first()
                        .copied()
                        .ok_or(FilletError::DegenerateEdge)?;
                    let arc_end = sphere
                        .prior_arc
                        .last()
                        .copied()
                        .ok_or(FilletError::DegenerateEdge)?;
                    let i_start = nearest_index(arc_start).ok_or(FilletError::DegenerateEdge)?;
                    let i_end = nearest_index(arc_end).ok_or(FilletError::DegenerateEdge)?;
                    let count = clipped.len();
                    let interior: Vec<Vec3> = sphere
                        .prior_arc
                        .iter()
                        .skip(1)
                        .take(sphere.prior_arc.len().saturating_sub(2))
                        .copied()
                        .collect();
                    let (predecessor, ordered_interior): (usize, Vec<Vec3>) =
                        if (i_start + 1) % count == i_end {
                            (i_start, interior)
                        } else {
                            let mut reversed = interior;
                            reversed.reverse();
                            (i_end, reversed)
                        };
                    let mut verts: Vec<Vec3> =
                        Vec::with_capacity(clipped.len() + ordered_interior.len());
                    for (position, &point) in clipped.iter().enumerate() {
                        verts.push(point);
                        if position == predecessor {
                            verts.extend(ordered_interior.iter().copied());
                        }
                    }
                    push_piece(&mut pieces, make_piece(verts, Vec::new()));
                    continue;
                }
                if adjacent_coplanar(&surface) {
                    continue;
                }
            }
            let (cap, vertex_point) = if is_start {
                (&start_cap, start)
            } else {
                (&end_cap, end)
            };
            let outline = loop_outline(brep, face.loops[0], tol)?;
            let clipped = clip_keep(
                &outline,
                vertex_point,
                beyond_cap_dir(cap.plane_normal, axis, is_start),
            );
            let clipped = dedupe_ring(&clipped, tol);
            push_piece(&mut pieces, make_piece(clipped, Vec::new()));
        } else if at_start[index] || at_end[index] {
            if at_start[index] && at_end[index] {
                return Err(FilletError::DegenerateEdge);
            }
            // Planar endpoint face, already checked coplanar with the
            // end cap above; its corner is cut along the trim chain in
            // its own plane (conic samples, on the cylinder exactly).
            let _plane = surface.as_plane().ok_or(FilletError::DegenerateEdge)?;
            let (vertex_point, t1_point, t2_point, arc) = if at_start[index] {
                (start, t1_start, t2_start, &chain_start)
            } else {
                (end, t1_end, t2_end, &chain_end)
            };
            let (group, merged) = if at_start[index] {
                (&start_group, &start_merged)
            } else {
                (&end_group, &end_merged)
            };
            if group.len() > 1 {
                // Only the group's representative piece emits the merged
                // outline; the other pieces are covered by it.
                if index == group[0] {
                    let outline = merged.as_ref().ok_or(FilletError::DegenerateEdge)?;
                    let cut =
                        corner_cut_outline(outline, vertex_point, t1_point, t2_point, arc, tol)?;
                    push_piece(&mut pieces, make_piece(cut, Vec::new()));
                }
            } else {
                let outline = loop_outline(brep, face.loops[0], tol)?;
                let cut = corner_cut_outline(&outline, vertex_point, t1_point, t2_point, arc, tol)?;
                push_piece(&mut pieces, make_piece(cut, holes));
            }
        } else {
            // The flat cap from the second fillet at a spherical corner
            // is replaced by the sphere patch below.
            let dropped_sphere_cap = [&start_sphere, &end_sphere].iter().any(|sphere| {
                sphere
                    .as_ref()
                    .is_some_and(|sphere| sphere.flat_cap_faces.contains(&index))
            });
            if !dropped_sphere_cap {
                let outline = loop_outline(brep, face.loops[0], tol)?;
                push_piece(&mut pieces, make_piece(outline, holes));
            }
        }
    }

    // Planar cap pieces at artificial caps: the region in the fallback
    // plane bounded by the trim arc and the two segments from its ends
    // to the trimmed vertex. This is the boundary the sequential prism
    // produces at that plane (there is no endpoint face there to fill
    // it, unlike the planar-cap case above). No input surface is
    // reused, so stitch creates the plane from the outward normal.
    for (artificial, chain, vertex_point, is_start) in [
        (start_artificial, &chain_start, start, true),
        (end_artificial, &chain_end, end, false),
    ] {
        // At a spherical corner the sphere patch (below) closes the
        // prism instead of this flat cap piece.
        let sphere_here = if is_start {
            start_sphere.is_some()
        } else {
            end_sphere.is_some()
        };
        if !artificial || sphere_here {
            continue;
        }
        let outward = if is_start {
            if reflex { -axis } else { axis }
        } else if reflex {
            axis
        } else {
            -axis
        };
        let mut verts: Vec<Vec3> = chain.clone();
        verts.push(vertex_point);
        if newell_normal(&verts).dot(outward) < 0.0 {
            verts.reverse();
        }
        match Polygon::new(verts, outward) {
            Some(polygon) => pieces.push(polygon),
            None => return Err(FilletError::DegenerateEdge),
        }
    }

    // The cylindrical fillet face itself, from the tool's exact surface.
    // Its axial edges are subdivided to the arc density: the tessellator
    // zips a curved face between the boundary chains from the loop's first
    // vertex, and a dense arc chain against a single-segment side fans
    // long diagonals across the face (breaking watertightness where they
    // coincide with the end faces' diagonals). Equal density keeps the
    // zip local. Stitch T-junction resolution inserts these points into
    // the adjacent faces' tangent edges automatically.
    let axial_segments = chain_start.len() - 1;
    let mut cylinder_verts: Vec<Vec3> = vec![t1_start];
    for k in 1..=axial_segments {
        cylinder_verts.push(t1_start.lerp(t1_end, k as f64 / axial_segments as f64));
    }
    cylinder_verts.extend(chain_end.iter().skip(1).copied());
    for k in (0..axial_segments).rev() {
        cylinder_verts.push(t2_start.lerp(t2_end, k as f64 / axial_segments as f64));
    }
    for point in chain_start
        .iter()
        .skip(1)
        .take(chain_start.len().saturating_sub(2))
        .rev()
    {
        cylinder_verts.push(*point);
    }
    // The vertex order above follows the tool's cylinder loop (outward
    // toward the axis). For a convex fillet the result face's outward is
    // radially away from the axis, so reverse it to run counter-clockwise
    // from outside; for a reflex round the result face keeps the tool's
    // outward (toward the centre line in the notch). Either way the
    // outward at the arc midpoint is (n1 + n2) normalized: radially away
    // from the centre line for a fillet, toward it for a round.
    if !reflex {
        cylinder_verts.reverse();
    }
    let mid_outward = (first.normal + second.normal)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    if let Some(mut polygon) = Polygon::new(cylinder_verts, mid_outward) {
        polygon.surface = Some((1, plumb_topo::SurfaceId(cylinder_surface_id)));
        polygon.same_sense = Some(!reflex);
        pieces.push(polygon);
    } else {
        return Err(FilletError::DegenerateEdge);
    }

    // Spherical corner patches (see `SphereCorner`): sampled arc
    // boundaries shared with the three cylinders, on an exact Sphere
    // surface carried by a third stitch source (surface ids in order).
    let mut sphere_corners: Vec<SphereCorner> = Vec::new();
    if let Some(sphere) = start_sphere {
        sphere_corners.push(sphere);
    }
    if let Some(sphere) = end_sphere {
        sphere_corners.push(sphere);
    }
    let mut sphere_builder = BrepBuilder::new();
    for corner in &sphere_corners {
        sphere_builder.add_surface(SurfaceGeom::Sphere(corner.surface));
    }
    let sphere_brep = sphere_builder
        .finish()
        .map_err(|_| FilletError::DegenerateEdge)?;
    for (sphere_index, corner) in sphere_corners.iter().enumerate() {
        let mut verts = corner.ring.clone();
        if newell_normal(&verts).dot(corner.outward) < 0.0 {
            verts.reverse();
        }
        let mut polygon = Polygon::new(verts, corner.outward).ok_or(FilletError::DegenerateEdge)?;
        polygon.surface = Some((2, SurfaceId(sphere_index as u32)));
        polygon.same_sense = Some(true);
        pieces.push(polygon);
    }

    let result = stitch(pieces, tol, &[brep, &tool, &sphere_brep]).map_err(map_boolean)?;
    validate(&result).map_err(FilletError::InvalidResult)?;
    Ok(result)
}

/// Minimum station count for the segmented variable-radius assembly
/// below (`fillet_edge_variable`).
const VARIABLE_MIN_SEGMENTS: usize = 8_usize; // numeric-const: minimum segmented-approximation station count
/// Maximum station count for the segmented variable-radius assembly.
const VARIABLE_MAX_SEGMENTS: usize = 48_usize; // numeric-const: maximum segmented-approximation station count
/// Largest per-segment radius change, as a fraction of the smaller end
/// radius, used to choose the station count.
const VARIABLE_STEP_FRACTION: f64 = 0.10_f64; // numeric-const: per-segment radius step fraction (10% of the smaller radius)
/// Cap on arc sample segments per cylindrical patch in the segmented
/// assembly (the exact constant-radius path uses up to
/// [`MAX_ARC_SEGMENTS`]; the segmented patches share stations with
/// their neighbours, so a coarser chord stays watertight).
const VARIABLE_ARC_SEGMENTS_MAX: usize = 48_usize; // numeric-const: arc chord cap per segmented patch

/// Station count for the segmented approximation: enough segments that
/// the radius changes by at most [`VARIABLE_STEP_FRACTION`] of the
/// smaller end radius per segment, clamped to
/// `[VARIABLE_MIN_SEGMENTS, VARIABLE_MAX_SEGMENTS]`.
fn variable_segment_count(r_start: f64, r_end: f64) -> usize {
    let step = VARIABLE_STEP_FRACTION * r_start.min(r_end);
    let raw = ((r_end - r_start).abs() / step).ceil() as usize;
    raw.clamp(VARIABLE_MIN_SEGMENTS, VARIABLE_MAX_SEGMENTS)
}

/// Just the kept outline of an adjacent face after a fillet whose
/// tangent boundary in that face is the polyline `chain` (from the
/// start-end tangent point to the end-end one, step points included):
/// the long way around the outline from the first chain point to the
/// last, then the chain back. The replaced short way is the chain
/// through both edge endpoints (the edge segment and the two outline
/// sub-segments from its endpoints to the chain ends).
fn adjacent_outline_with_tangent_chain(
    outline: &[Vec3],
    edge_start: Vec3,
    edge_end: Vec3,
    chain: &[Vec3],
    tol: Tol,
) -> Result<Vec<Vec3>, FilletError> {
    if chain.len() < 2 {
        return Err(FilletError::DegenerateEdge);
    }
    let n = outline.len();
    let mut stations: Vec<(f64, Vec3)> = outline
        .iter()
        .enumerate()
        .map(|(index, &point)| (index as f64, point))
        .collect();
    let locate = |point: Vec3| -> Result<f64, FilletError> {
        let mut best: Option<(f64, f64)> = None;
        for index in 0..n {
            let a = outline[index];
            let b = outline[(index + 1) % n];
            let ab = b - a;
            let length_squared = ab.length_squared();
            if length_squared == 0.0 {
                continue;
            }
            let t = ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0);
            let distance = (a + ab * t).distance(point);
            if best.is_none_or(|(best_distance, _)| distance < best_distance) {
                best = Some((distance, index as f64 + t));
            }
        }
        match best {
            Some((distance, position)) if distance <= tol.len * 4.0 => Ok(position),
            _ => Err(FilletError::DegenerateEdge),
        }
    };
    let chain_end = *chain.last().ok_or(FilletError::DegenerateEdge)?;
    for point in [chain[0], chain_end] {
        let position = locate(point)?;
        if let Some(existing) = stations
            .iter_mut()
            .find(|(_, station_point)| station_point.distance(point) <= tol.len)
        {
            existing.1 = point;
        } else {
            stations.push((position, point));
        }
    }
    stations.sort_by(|a, b| a.0.total_cmp(&b.0));
    let find_station = |point: Vec3| {
        stations
            .iter()
            .position(|&(_, station_point)| station_point.distance(point) <= tol.len)
            .ok_or(FilletError::DegenerateEdge)
    };
    let i_from = find_station(chain[0])?;
    let i_to = find_station(chain_end)?;
    let i_edge_start = find_station(edge_start)?;
    let i_edge_end = find_station(edge_end)?;
    let m = stations.len() as i32;
    // Direction from the chain start whose walk meets an edge endpoint
    // before the chain end is the replaced (edge) chain; walk the
    // other way for the kept outline.
    let mut forward_passes_edge = false;
    let mut index = i_from as i32;
    loop {
        index = (index + 1).rem_euclid(m);
        if index as usize == i_to {
            break;
        }
        if index as usize == i_edge_start || index as usize == i_edge_end {
            forward_passes_edge = true;
            break;
        }
    }
    let step: i32 = if forward_passes_edge { -1 } else { 1 };
    let mut out: Vec<Vec3> = Vec::new();
    let mut index = i_from as i32;
    loop {
        out.push(stations[index as usize].1);
        if index as usize == i_to {
            break;
        }
        index = (index + step).rem_euclid(m);
        if out.len() > stations.len() + 2 {
            return Err(FilletError::DegenerateEdge);
        }
    }
    for point in chain
        .iter()
        .rev()
        .skip(1)
        .take(chain.len().saturating_sub(2))
    {
        out.push(*point);
    }
    // Start opposite the cut, as in `corner_cut_outline`, so ear
    // clipping does not fan diagonals onto the fillet patches.
    let edge_mid = (edge_start + edge_end) * 0.5;
    if let Some(far_index) = out
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| a.distance(edge_mid).total_cmp(&b.distance(edge_mid)))
        .map(|(index, _)| index)
    {
        out.rotate_left(far_index);
    }
    Ok(out)
}

/// Fillet a straight edge between two planar faces with a radius that
/// varies linearly from `r_start` at the edge start vertex to `r_end`
/// at the edge end vertex (`r(t) = r_start + (r_end - r_start) * t`).
///
/// # The exact surface is not a right circular cone (labelled fallback)
///
/// In the cross-section perpendicular to the edge at station `t` the
/// fillet arc has radius `r(t)` and centre on the angle bisector at
/// distance `r(t) / sin(theta / 2)` from the edge, so the centres lie
/// on a straight line — but a *slanted* one: the centre offset grows
/// with `r(t)` in a direction perpendicular to the edge. The exact
/// surface is the ruled surface through those arcs; every ruling
/// passes through the edge-line point where the extrapolated radius
/// vanishes, so it is an (oblique) cone with that apex. It is **not**
/// a right circular cone, hence not representable by
/// [`plumb_geom::Cone`] (the only cone in [`SurfaceGeom`]): a plane
/// perpendicular to the edge cuts it in a circular arc, and a
/// circular plane section of a right circular cone must be
/// perpendicular to the cone axis with its centre on the axis — but
/// these centres move along the slanted centre line, on no line
/// parallel to the edge. Any right-cone patch therefore leaves the
/// tangent planes (arc points at the tangent generators are on both
/// face planes, the mid-arc points are not on that cone), which the
/// test `right_circular_cone_candidate_fails_tangent_checks_for_variable_radius`
/// demonstrates numerically. This function therefore does **not**
/// silently substitute a cone: it builds the explicitly labelled
/// segmented approximation below, and the exact ruled surface would
/// need a new (oblique-cone / ruled) surface type in `plumb-geom`.
///
/// Approximation, honestly: the edge is split into stations; segment
/// `i` is an exact constant-radius cylindrical patch at the midpoint
/// radius of its station interval (midpoint rule for the linear
/// radius law), joined to its neighbours by planar step faces in the
/// station planes (annular sectors between the two arcs and the two
/// tangent segments). Adjacent faces are clipped at the resulting
/// stepped tangent polyline (trapezoidal strips plus transverse
/// steps), and endpoint faces are cut along the first/last segment
/// arcs. So the end radii are approximated too (the first segment
/// uses the radius at its midpoint, off by half a segment step), the
/// surface has steps of that size at the stations, and the volume
/// error is the midpoint-rule error of the (quadratic-in-`r`)
/// cross-section area — far below the step size, but not exact.
/// Degenerate case: when `r_start == r_end` (or they differ by at
/// most `tol.len`, indistinguishable at model tolerance) the call
/// delegates to [`fillet_edge`] and is exact.
///
/// Scope (v1, narrower than `fillet_edge`): the edge must be straight
/// with exactly two planar adjacent faces, convex or reflex as there;
/// each edge endpoint must meet exactly one further face, it must be
/// planar, and its plane must be perpendicular to the edge (slanted
/// endpoint planes, previous-fillet cylindrical endpoints, merged
/// coplanar endpoint groups and fallback caps are rejected as
/// [`FilletError::DegenerateEdge`]); multi-loop adjacent faces keep
/// [`FilletError::MultiLoopFace`]. Tangent points of every segment
/// (endpoints, station steps and segment midpoints) must lie in
/// their faces, else [`FilletError::RadiusTooLarge`] with the
/// offending segment radius. Radii must be positive and finite, else
/// [`FilletError::InvalidRadius`].
pub fn fillet_edge_variable(
    brep: &Brep,
    edge: EdgeId,
    r_start: f64,
    r_end: f64,
    tol: Tol,
) -> Result<Brep, FilletError> {
    if !(r_start.is_finite() && r_start > 0.0) {
        return Err(FilletError::InvalidRadius { value: r_start });
    }
    if !(r_end.is_finite() && r_end > 0.0) {
        return Err(FilletError::InvalidRadius { value: r_end });
    }
    // The constant case is exact through the cylindrical path.
    if (r_end - r_start).abs() <= tol.len {
        return fillet_edge(brep, edge, r_start, tol);
    }
    let edge_ref = *brep.edge(edge).ok_or(FilletError::DanglingReference)?;
    let start = brep
        .vertex(edge_ref.v0)
        .ok_or(FilletError::DanglingReference)?
        .point;
    let end = brep
        .vertex(edge_ref.v1)
        .ok_or(FilletError::DanglingReference)?
        .point;

    let mut adjacent_indices: Vec<usize> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge && !adjacent_indices.contains(&index) {
                    adjacent_indices.push(index);
                }
            }
        }
    }
    for &index in &adjacent_indices {
        let face = &brep.faces[index];
        let surface = brep
            .surface(face.surface)
            .ok_or(FilletError::DanglingReference)?;
        if surface.as_plane().is_none() {
            return Err(FilletError::NonPlanarFace {
                face: FaceId(index as u32),
            });
        }
    }
    if adjacent_indices.len() != 2 {
        return Err(FilletError::DegenerateEdge);
    }
    let curve = brep
        .curve(edge_ref.curve)
        .ok_or(FilletError::DanglingReference)?;
    if !matches!(curve, CurveGeom::Line(_)) {
        return Err(FilletError::NonStraightEdge);
    }
    let axis = (end - start)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let length = start.distance(end);
    if length.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::DegenerateEdge);
    }

    let mut faces: Vec<AdjacentFace> = Vec::with_capacity(2);
    for &index in &adjacent_indices {
        let face = &brep.faces[index];
        let surface = *brep
            .surface(face.surface)
            .ok_or(FilletError::DanglingReference)?;
        let plane = surface.as_plane().expect("checked planar");
        let normal = if face.same_sense {
            plane.normal()
        } else {
            -plane.normal()
        };
        let mut traversal = axis;
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(FilletError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(FilletError::DanglingReference)?;
                if coedge.edge == edge && !coedge.sense {
                    traversal = -axis;
                }
            }
        }
        let inward = normal
            .cross(traversal)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?;
        faces.push(AdjacentFace {
            index,
            surface,
            same_sense: face.same_sense,
            normal,
            inward,
            outline: face_outline(brep, index, tol)?,
        });
    }
    let [first_face, second_face] = [&faces[0], &faces[1]];
    let step_first = first_face.inward.dot(second_face.normal);
    let step_second = second_face.inward.dot(first_face.normal);
    if step_first.abs() <= tol.ang || step_second.abs() <= tol.ang {
        return Err(FilletError::DegenerateEdge);
    }
    let reflex = if step_first < 0.0 && step_second < 0.0 {
        false
    } else if step_first > 0.0 && step_second > 0.0 {
        true
    } else {
        return Err(FilletError::NonConvex);
    };
    let normal_sum = first_face.normal + second_face.normal;
    let sum_length_squared = normal_sum.length_squared();
    if sum_length_squared.partial_cmp(&(tol.ang)) != Some(std::cmp::Ordering::Greater) {
        return Err(FilletError::DegenerateEdge);
    }
    let centre_offset =
        |radius: f64| normal_sum * (if reflex { 2.0 } else { -2.0 } * radius / sum_length_squared);
    let (first, second) = if first_face.inward.cross(second_face.inward).dot(axis) > 0.0 {
        (second_face, first_face)
    } else {
        (first_face, second_face)
    };
    let radial_sign = if reflex { -1.0 } else { 1.0 };
    let radial_first = first.normal * radial_sign;
    let radial_second = second.normal * radial_sign;
    let (side, sweep) = radial_frame(radial_first, radial_second)?;

    // Endpoint faces: exactly one per end, planar and perpendicular
    // to the edge (the v1 scope documented above).
    let incident = |vertex_id: plumb_topo::VertexId| -> Vec<bool> {
        let mut flags = vec![false; brep.faces.len()];
        for (index, face) in brep.faces.iter().enumerate() {
            for &loop_id in &face.loops {
                let Some(loop_) = brep.loop_(loop_id) else {
                    continue;
                };
                for &coedge_id in &loop_.coedges {
                    let Some(coedge) = brep.coedge(coedge_id) else {
                        continue;
                    };
                    let Some(inc_edge) = brep.edge(coedge.edge) else {
                        continue;
                    };
                    if inc_edge.v0 == vertex_id || inc_edge.v1 == vertex_id {
                        flags[index] = true;
                    }
                }
            }
        }
        flags
    };
    let at_start = incident(edge_ref.v0);
    let at_end = incident(edge_ref.v1);
    let collect_endpoint = |flags: &[bool], vertex_point: Vec3| -> Result<usize, FilletError> {
        let mut found: Option<usize> = None;
        for (index, face) in brep.faces.iter().enumerate() {
            if !flags[index] || index == first.index || index == second.index {
                continue;
            }
            let surface = brep
                .surface(face.surface)
                .ok_or(FilletError::DanglingReference)?;
            let plane = surface.as_plane().ok_or(FilletError::DegenerateEdge)?;
            if plane.normal().dot(axis).abs() < 1.0 - tol.ang {
                return Err(FilletError::DegenerateEdge);
            }
            if (plane.origin - vertex_point).dot(plane.normal()).abs() > tol.len * 4.0 {
                return Err(FilletError::DegenerateEdge);
            }
            if found.is_some() {
                return Err(FilletError::DegenerateEdge);
            }
            found = Some(index);
        }
        found.ok_or(FilletError::DegenerateEdge)
    };
    let start_face_index = collect_endpoint(&at_start, start)?;
    let end_face_index = collect_endpoint(&at_end, end)?;
    if start_face_index == end_face_index {
        return Err(FilletError::DegenerateEdge);
    }

    // Stations and per-segment midpoint radii.
    let segments = variable_segment_count(r_start, r_end);
    let station =
        |index: usize| -> Vec3 { start + axis * (length * index as f64 / segments as f64) };
    let radius_at =
        |index: usize| -> f64 { r_start + (r_end - r_start) * index as f64 / segments as f64 };
    let seg_radius: Vec<f64> = (0..segments)
        .map(|index| (radius_at(index) + radius_at(index + 1)) * 0.5)
        .collect();
    let seg_centre_start: Vec<Vec3> = (0..segments)
        .map(|index| station(index) + centre_offset(seg_radius[index]))
        .collect();
    // Tangent points per segment (start/end), for both faces.
    let mut t1_seg_start: Vec<Vec3> = Vec::with_capacity(segments);
    let mut t1_seg_end: Vec<Vec3> = Vec::with_capacity(segments);
    let mut t2_seg_start: Vec<Vec3> = Vec::with_capacity(segments);
    let mut t2_seg_end: Vec<Vec3> = Vec::with_capacity(segments);
    for index in 0..segments {
        let radius = seg_radius[index];
        let centre_start = seg_centre_start[index];
        let centre_end = station(index + 1) + centre_offset(radius);
        t1_seg_start.push(centre_start + radial_first * radius);
        t1_seg_end.push(centre_end + radial_first * radius);
        t2_seg_start.push(centre_start + radial_second * radius);
        t2_seg_end.push(centre_end + radial_second * radius);
    }
    let make_chain = |starts: &[Vec3], ends: &[Vec3]| -> Vec<Vec3> {
        let mut chain = Vec::with_capacity(2 * segments);
        for index in 0..segments {
            chain.push(starts[index]);
            chain.push(ends[index]);
        }
        chain
    };
    let chain_first = make_chain(&t1_seg_start, &t1_seg_end);
    let chain_second = make_chain(&t2_seg_start, &t2_seg_end);

    // Tangent extents: every chain point and every axial segment
    // midpoint must lie in its face (endpoints may be on its
    // boundary, interior/step/mid points strictly inside).
    for (chain, face) in [(&chain_first, first), (&chain_second, second)] {
        let plane = face.surface.as_plane().expect("checked planar");
        let project = |point: Vec3| {
            let rel = point - plane.origin;
            Vec2::new(rel.dot(plane.u_axis), rel.dot(plane.v_axis))
        };
        let outline2d: Vec<Vec2> = face.outline.iter().map(|&p| project(p)).collect();
        let endpoint_tangent = (*chain.first().expect("nonempty") - start).dot(face.inward);
        if endpoint_tangent.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
            return Err(FilletError::DegenerateEdge);
        }
        for (point_index, point) in chain.iter().enumerate() {
            let radius = seg_radius[point_index / 2];
            let uv = project(*point);
            let on_boundary = distance_to_outline(uv, &outline2d) <= tol.len;
            let inside = point_in_outline(uv, &outline2d);
            let is_endpoint = point_index == 0 || point_index + 1 == chain.len();
            if is_endpoint {
                if !on_boundary && !inside {
                    return Err(FilletError::RadiusTooLarge { radius });
                }
            } else if on_boundary || !inside {
                return Err(FilletError::RadiusTooLarge { radius });
            }
        }
        for index in 0..segments {
            let mid = if face.index == first.index {
                (t1_seg_start[index] + t1_seg_end[index]) * 0.5
            } else {
                (t2_seg_start[index] + t2_seg_end[index]) * 0.5
            };
            let uv_mid = project(mid);
            if distance_to_outline(uv_mid, &outline2d) <= tol.len
                || !point_in_outline(uv_mid, &outline2d)
            {
                return Err(FilletError::RadiusTooLarge {
                    radius: seg_radius[index],
                });
            }
        }
    }

    // Arc chains at both ends of every segment, at a common density
    // per segment so each cylindrical patch zips between equal chains.
    let arc_points = |centre: Vec3, radius: f64, count: usize| -> Vec<Vec3> {
        (0..=count)
            .map(|k| {
                let phi = sweep * k as f64 / count as f64;
                centre + (radial_first * phi.cos() + side * phi.sin()) * radius
            })
            .collect()
    };
    let mut seg_arc_start: Vec<Vec<Vec3>> = Vec::with_capacity(segments);
    let mut seg_arc_end: Vec<Vec<Vec3>> = Vec::with_capacity(segments);
    for index in 0..segments {
        let count =
            arc_segment_count(sweep, seg_radius[index], tol).clamp(1, VARIABLE_ARC_SEGMENTS_MAX);
        seg_arc_start.push(arc_points(
            seg_centre_start[index],
            seg_radius[index],
            count,
        ));
        seg_arc_end.push(arc_points(
            station(index + 1) + centre_offset(seg_radius[index]),
            seg_radius[index],
            count,
        ));
    }

    // Source B-rep carrying the segment cylinders for stitch.
    let mut tool_builder = BrepBuilder::new();
    let mut cylinder_ids: Vec<plumb_topo::SurfaceId> = Vec::with_capacity(segments);
    for index in 0..segments {
        let cylinder = Cylinder::new(seg_centre_start[index], axis, seg_radius[index])
            .ok_or(FilletError::DegenerateEdge)?;
        cylinder_ids.push(tool_builder.add_surface(SurfaceGeom::Cylinder(cylinder)));
    }
    let tool = tool_builder
        .finish()
        .map_err(|_| FilletError::DegenerateEdge)?;

    let mut pieces: Vec<Polygon> = Vec::with_capacity(brep.faces.len() + segments + 1);
    for (index, face) in brep.faces.iter().enumerate() {
        let surface = *brep
            .surface(face.surface)
            .ok_or(FilletError::DanglingReference)?;
        let reference = match surface.as_plane() {
            Some(plane) => plane.normal(),
            None => {
                let outline0 = loop_outline(brep, face.loops[0], tol)?;
                let uv = surface
                    .invert(outline0[0])
                    .unwrap_or_else(|| surface.closest_point(outline0[0]).0);
                surface.normal(uv).unwrap_or(Vec3::Z)
            }
        };
        let outward = if face.same_sense {
            reference
        } else {
            -reference
        };
        let mut holes: Vec<Vec<Vec3>> = Vec::new();
        for &loop_id in face.loops.iter().skip(1) {
            holes.push(loop_outline(brep, loop_id, tol)?);
        }
        let make_piece = |mut verts: Vec<Vec3>, mut piece_holes: Vec<Vec<Vec3>>| {
            if verts.len() < 3 {
                return None;
            }
            if newell_normal(&verts).dot(outward) < 0.0 {
                verts.reverse();
                for hole in &mut piece_holes {
                    hole.reverse();
                }
            }
            Polygon::new(verts, outward).map(|mut polygon| {
                polygon.holes = piece_holes;
                polygon
            })
        };
        let push_piece = |pieces: &mut Vec<Polygon>, polygon: Option<Polygon>| {
            if let Some(mut polygon) = polygon {
                polygon.surface = Some((0, face.surface));
                pieces.push(polygon);
            }
        };
        if index == first.index || index == second.index {
            let (adjacent, chain) = if index == first.index {
                (first, &chain_first)
            } else {
                (second, &chain_second)
            };
            let kept =
                adjacent_outline_with_tangent_chain(&adjacent.outline, start, end, chain, tol)?;
            push_piece(&mut pieces, make_piece(kept, Vec::new()));
        } else if index == start_face_index {
            let arc = &seg_arc_start[0];
            let t1_point = *arc.first().ok_or(FilletError::DegenerateEdge)?;
            let t2_point = *arc.last().ok_or(FilletError::DegenerateEdge)?;
            let outline = loop_outline(brep, face.loops[0], tol)?;
            let cut = corner_cut_outline(&outline, start, t1_point, t2_point, arc, tol)?;
            push_piece(&mut pieces, make_piece(cut, holes));
        } else if index == end_face_index {
            let arc = seg_arc_end.last().ok_or(FilletError::DegenerateEdge)?;
            let t1_point = *arc.first().ok_or(FilletError::DegenerateEdge)?;
            let t2_point = *arc.last().ok_or(FilletError::DegenerateEdge)?;
            let outline = loop_outline(brep, face.loops[0], tol)?;
            let cut = corner_cut_outline(&outline, end, t1_point, t2_point, arc, tol)?;
            push_piece(&mut pieces, make_piece(cut, holes));
        } else {
            let outline = loop_outline(brep, face.loops[0], tol)?;
            push_piece(&mut pieces, make_piece(outline, holes));
        }
    }

    // Planar step faces at interior stations: the annular sector
    // between the previous segment's end arc and the next segment's
    // start arc, closed by the two transverse tangent segments (the
    // same segments the stepped tangent chains use in the adjacent
    // faces). Outward is toward the side whose segment removes
    // (convex) or fails to add (reflex) the sector material.
    let growth = (r_end - r_start).signum();
    let step_factor = if reflex { -growth } else { growth };
    for index in 1..segments {
        let mut verts: Vec<Vec3> = seg_arc_end[index - 1].clone();
        verts.extend(seg_arc_start[index].iter().rev().copied());
        let outward = axis * step_factor;
        if newell_normal(&verts).dot(outward) < 0.0 {
            verts.reverse();
        }
        match Polygon::new(verts, outward) {
            Some(polygon) => pieces.push(polygon),
            None => return Err(FilletError::DegenerateEdge),
        }
    }

    // Cylindrical segment patches. Ring order follows the constant
    // path's tool loop (outward toward the axis), reversed for a
    // convex fillet; axial edges are subdivided to the arc density.
    let mid_outward = (first.normal + second.normal)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    for index in 0..segments {
        let arc_start = &seg_arc_start[index];
        let arc_end = &seg_arc_end[index];
        let axial_segments = arc_start.len() - 1;
        let mut verts: Vec<Vec3> = vec![t1_seg_start[index]];
        for k in 1..=axial_segments {
            verts.push(
                t1_seg_start[index].lerp(t1_seg_end[index], k as f64 / axial_segments as f64),
            );
        }
        verts.extend(arc_end.iter().skip(1).copied());
        for k in (0..axial_segments).rev() {
            verts.push(
                t2_seg_start[index].lerp(t2_seg_end[index], k as f64 / axial_segments as f64),
            );
        }
        for point in arc_start
            .iter()
            .skip(1)
            .take(arc_start.len().saturating_sub(2))
            .rev()
        {
            verts.push(*point);
        }
        if !reflex {
            verts.reverse();
        }
        match Polygon::new(verts, mid_outward) {
            Some(mut polygon) => {
                polygon.surface = Some((1, cylinder_ids[index]));
                polygon.same_sense = Some(!reflex);
                pieces.push(polygon);
            }
            None => return Err(FilletError::DegenerateEdge),
        }
    }

    let result = stitch(pieces, tol, &[brep, &tool]).map_err(map_boolean)?;
    validate(&result).map_err(FilletError::InvalidResult)?;
    Ok(result)
}

/// A target edge of a sequential multi-edge fillet, captured from the
/// input B-rep before any step runs (edge ids do not survive a step).
struct FilletTarget {
    /// Endpoint positions in the input B-rep (`v0` then `v1`).
    endpoints: (Vec3, Vec3),
    /// True for a closed edge (`v0 == v1`); its endpoints coincide, so
    /// relocation additionally matches the curve identity below.
    closed: bool,
    /// The input curve geometry, when a circular rim must be matched.
    circle: Option<Circle>,
}

/// Locate `target` in the current (intermediate) B-rep.
///
/// Matching is by endpoint positions, in either order, within
/// `10 * tol.len`. A previous fillet at a shared corner trims the
/// target edge back along its own line, so when no exact endpoint
/// match exists a straight candidate whose endpoints lie on the
/// original segment (within the same window, measured to the segment
/// line) is accepted instead — the longest such remaining segment.
/// A closed (rim) edge has coincident endpoints, so it is matched by
/// its shared vertex position together with, for a circular curve,
/// centre and radius within the same window. Returns `None` when no
/// candidate matches.
fn locate_fillet_target(brep: &Brep, target: &FilletTarget, tol: Tol) -> Option<EdgeId> {
    let window = tol.len * 10.0; // numeric-const: endpoint relocation window (10x model tolerance)
    let (a, b) = target.endpoints;
    if target.closed {
        let mut best: Option<(f64, EdgeId)> = None;
        for (index, edge) in brep.edges.iter().enumerate() {
            if edge.v0 != edge.v1 {
                continue;
            }
            let point = brep.vertex(edge.v0)?.point;
            let mut score = point.distance(a);
            if score > window {
                continue;
            }
            if let Some(circle) = target.circle {
                match brep.curve(edge.curve) {
                    Some(CurveGeom::Circle(candidate)) => {
                        let centre = candidate.center.distance(circle.center);
                        let radius = (candidate.radius - circle.radius).abs();
                        if centre > window || radius > window {
                            continue;
                        }
                        score += centre + radius;
                    }
                    _ => continue,
                }
            }
            if best.is_none_or(|(best_score, _)| score < best_score) {
                best = Some((score, EdgeId(index as u32)));
            }
        }
        return best.map(|(_, edge)| edge);
    }

    // Exact endpoint match, either order (also the path by which an
    // unsupported curve reaches `fillet_edge` and its own error).
    let mut best: Option<(f64, EdgeId)> = None;
    for (index, edge) in brep.edges.iter().enumerate() {
        if edge.v0 == edge.v1 {
            continue;
        }
        let p = brep.vertex(edge.v0)?.point;
        let q = brep.vertex(edge.v1)?.point;
        let forward_ok = p.distance(a) <= window && q.distance(b) <= window;
        let backward_ok = p.distance(b) <= window && q.distance(a) <= window;
        if forward_ok || backward_ok {
            let score = (p.distance(a) + q.distance(b)).min(p.distance(b) + q.distance(a));
            if best.is_none_or(|(best_score, _)| score < best_score) {
                best = Some((score, EdgeId(index as u32)));
            }
        }
    }
    if let Some((_, edge)) = best {
        return Some(edge);
    }

    // Trimmed match: a straight subsegment of the original edge, as a
    // previous fillet at a shared corner leaves behind.
    let length = a.distance(b);
    if length.partial_cmp(&(window)) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let axis = (b - a).normalized()?;
    // (span, perpendicular error, edge): longest segment, then closest.
    let mut best: Option<(f64, f64, EdgeId)> = None;
    for (index, edge) in brep.edges.iter().enumerate() {
        if edge.v0 == edge.v1 || !matches!(brep.curve(edge.curve), Some(CurveGeom::Line(_))) {
            continue;
        }
        let p = brep.vertex(edge.v0)?.point;
        let q = brep.vertex(edge.v1)?.point;
        let sp = (p - a).dot(axis);
        let sq = (q - a).dot(axis);
        if sp < -window || sp > length + window || sq < -window || sq > length + window {
            continue;
        }
        let perp_p = (p - (a + axis * sp)).length();
        let perp_q = (q - (a + axis * sq)).length();
        if perp_p > window || perp_q > window {
            continue;
        }
        let span = (sq - sp).abs();
        if span.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
            continue;
        }
        // Longest remaining segment wins; perpendicular error breaks ties.
        let perp = perp_p + perp_q;
        let better = match best {
            None => true,
            Some((best_span, best_perp, _)) => {
                span > best_span || (span == best_span && perp < best_perp)
            }
        };
        if better {
            best = Some((span, perp, EdgeId(index as u32)));
        }
    }
    best.map(|(_, _, edge)| edge)
}

/// Fillet several edges of `brep`, one after another, all at `radius`.
///
/// `edges` are ids in the *input* `brep`. Each step applies
/// [`fillet_edge`] to the current intermediate B-rep, so ids from the
/// input are stale after the first step: before starting, every
/// target edge's endpoint positions are captured from the input
/// geometry, and before each step the target is re-located in the
/// current B-rep by those endpoints (either order, within
/// `10 * tol.len`). Where a previous fillet at a shared corner has
/// trimmed the target edge back along its own line, the remaining
/// collinear segment is located instead (see
/// `fillet_edges_variable` for the exact corner semantics). An empty
/// slice returns a clone of the input.
///
/// # Errors
///
/// [`FilletError::DanglingReference`] when an input id (or its
/// vertex/curve) does not resolve in the input B-rep.
/// [`FilletError::DegenerateEdge`] when a target cannot be located in
/// the current intermediate B-rep — for example when the same edge is
/// listed twice (the first fillet consumes it), or when a previous
/// fillet step moved its endpoints off the original segment. Any
/// other error is the underlying [`fillet_edge`] error for that step,
/// propagated unchanged; on error no (partial) result is returned.
pub fn fillet_edges(
    brep: &Brep,
    edges: &[EdgeId],
    radius: f64,
    tol: Tol,
) -> Result<Brep, FilletError> {
    let targets: Vec<(EdgeId, f64)> = edges.iter().map(|&edge| (edge, radius)).collect();
    fillet_edges_variable(brep, &targets, tol)
}

/// Fillet several edges of `brep`, one after another, each at its own
/// radius. This is the variable-radius form backing [`fillet_edges`];
/// see its docs for id capture, relocation and error rules.
///
/// Corner semantics, honestly: this is strictly sequential
/// application of [`fillet_edge`]. When two filleted edges share a
/// corner, the second fillet runs on the edge trimmed back along its
/// line by the first, and where the first fillet's cylindrical face
/// meets the trimmed vertex the second fillet's cap is the plane
/// through that vertex perpendicular to the edge: the result keeps a
/// flat cap face in that plane and the adjacent faces retain their
/// strips beyond it, rather than intersecting the two fillet cylinders
/// along a corner curve. The one shared corner patch is the canonical
/// trihedral corner: when a third fillet at the same corner completes
/// three mutually perpendicular edges at one equal radius (the box
/// corner), that step replaces the two flat caps and beyond-cap strips
/// with a spherical patch of that radius centred at distance `r` from
/// all three corner planes, bounded by the arcs where the sphere meets
/// the three fillet cylinders; a two-edge corner (or unequal/non-right
/// radii or angles) keeps the flat cap. A planar piece in an
/// adjacent face's plane at the trimmed vertex (a beyond-cap strip
/// of that face from the previous fillet) is kept clipped beyond
/// the cap plane the same way, rather than determining the cap.
/// Corners whose geometry does not fit that form (an endpoint moved off
/// the original edge line by a previous step — as a rim fillet does to an incident
/// straight edge — a non-cylindrical non-planar endpoint face, or a
/// disconnected beyond-cap strip) fail with the documented errors
/// instead of producing a patch.
pub fn fillet_edges_variable(
    brep: &Brep,
    edges_with_radii: &[(EdgeId, f64)],
    tol: Tol,
) -> Result<Brep, FilletError> {
    if edges_with_radii.is_empty() {
        return Ok(brep.clone());
    }
    // Capture every target from the input before any step runs.
    let mut targets: Vec<FilletTarget> = Vec::with_capacity(edges_with_radii.len());
    for &(edge_id, _) in edges_with_radii {
        let edge = brep.edge(edge_id).ok_or(FilletError::DanglingReference)?;
        let start = brep
            .vertex(edge.v0)
            .ok_or(FilletError::DanglingReference)?
            .point;
        let end = brep
            .vertex(edge.v1)
            .ok_or(FilletError::DanglingReference)?
            .point;
        let circle = match brep.curve(edge.curve) {
            Some(CurveGeom::Circle(circle)) => Some(*circle),
            Some(_) => None,
            None => return Err(FilletError::DanglingReference),
        };
        targets.push(FilletTarget {
            endpoints: (start, end),
            closed: edge.v0 == edge.v1,
            circle,
        });
    }

    let mut current = brep.clone();
    for (target, &(_, radius)) in targets.iter().zip(edges_with_radii.iter()) {
        let located =
            locate_fillet_target(&current, target, tol).ok_or(FilletError::DegenerateEdge)?;
        current = fillet_edge(&current, located, radius, tol)?;
    }
    Ok(current)
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_topo::{box_brep, tessellate};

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
    fn box_edge_fillet_removes_the_corner_prism() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge(&brep, 1.0, 1.0);
        let radius = 0.4;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("fillet must succeed");
        validate(&result).expect("result must validate");
        // The tool ends flush with the box top and bottom, so the removed
        // volume is exactly (square - quarter disk) * edge length: no corner
        // patches appear at the ends for this perpendicular termination.
        let expected = 8.0 - (radius * radius - std::f64::consts::PI * radius * radius / 4.0) * 2.0;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        // The fillet face itself must be a true cylinder.
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
            "fillet face must stay cylindrical"
        );
        // Coarse tolerance, as in the cylinder primitive tests: at model
        // tolerance the tessellator's refiner subdivides the long fillet
        // face excessively.
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "filleted tessellation must be watertight"
        );
    }

    fn find_edge_between(brep: &Brep, a: Vec3, b: Vec3) -> EdgeId {
        for (index, edge) in brep.edges.iter().enumerate() {
            let p = brep.vertices[edge.v0.index()].point;
            let q = brep.vertices[edge.v1.index()].point;
            if (p.distance(a) < 1e-9 && q.distance(b) < 1e-9)
                || (p.distance(b) < 1e-9 && q.distance(a) < 1e-9)
            {
                return EdgeId(index as u32);
            }
        }
        panic!("edge {a:?}->{b:?} not found");
    }

    #[test]
    fn horizontal_box_edge_fillets_with_the_same_volume() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge_between(&brep, Vec3::new(-1.0, 1.0, 1.0), Vec3::new(1.0, 1.0, 1.0));
        let radius = 0.3;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("fillet");
        let expected = 8.0 - (radius * radius - std::f64::consts::PI * radius * radius / 4.0) * 2.0;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
    }

    #[test]
    fn wedge_edge_fillets_at_sixty_degrees() {
        // Equilateral prism (60-degree corners) extruded along Z by 2.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(1.0, f64::sqrt(3.0)),
        ];
        let brep = crate::features::extrude_wire(&profile, 2.0, Tol::STANDARD).expect("prism");
        let edge = find_edge_between(&brep, Vec3::new(2.0, 0.0, 0.0), Vec3::new(2.0, 0.0, 2.0));
        let radius = 0.3;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("fillet");
        // Removed cross-section: kite (two right triangles, area t*r with
        // t = r/tan(30 deg)) minus the 120-degree sector.
        let tangent = radius / (std::f64::consts::FRAC_PI_6).tan();
        let sector = 0.5 * radius * radius * (2.0 * std::f64::consts::PI / 3.0);
        let removed = (tangent * radius - sector) * 2.0;
        let expected = f64::sqrt(3.0) * 2.0 - removed;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
    }

    /// Square prism capped by two parallel planes at 45 degrees to the
    /// prism axis: a 2x2 square cross-section extruded along Z,
    /// intersected with a slab rotated 45 degrees about X (thickness 4
    /// along its rotated normal, so its faces are `z - y = +/-2*sqrt(2)`).
    /// The long edge at (1, 1) therefore runs from z = 1 - 2*sqrt(2) to
    /// z = 1 + 2*sqrt(2), length 4*sqrt(2), between slanted end faces.
    fn slanted_end_prism() -> Brep {
        let profile = [
            Vec2::new(-1.0, -1.0),
            Vec2::new(1.0, -1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(-1.0, 1.0),
        ];
        let prism = crate::features::extrude_wire(&profile, 10.0, Tol::STANDARD)
            .expect("prism")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::IDENTITY,
                Vec3::new(0.0, 0.0, -5.0),
                1.0,
            ));
        let slab = box_brep(Vec3::new(8.0, 8.0, 4.0))
            .expect("slab")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::from_axis_angle(Vec3::X, std::f64::consts::FRAC_PI_4),
                Vec3::ZERO,
                1.0,
            ));
        crate::bsp::boolean_solids(
            &prism,
            &slab,
            crate::bsp::BooleanOp::Intersection,
            Tol::STANDARD,
        )
        .expect("slanted prism")
    }

    fn slanted_edge_endpoints() -> (Vec3, Vec3) {
        let dz = 2.0 * std::f64::consts::SQRT_2;
        (Vec3::new(1.0, 1.0, 1.0 - dz), Vec3::new(1.0, 1.0, 1.0 + dz))
    }

    /// Analytic volume of the slanted prism after filleting its long
    /// edge at radius `r`. The end planes are parallel, so the removal
    /// tool is the usual cross-section (square minus quarter disk)
    /// swept between them: by Cavalieri its volume is that area times
    /// the axial distance between the planes, which is exactly the
    /// edge length 4*sqrt(2) (and likewise the prism volume is its
    /// 2x2 cross-section times the same length).
    fn slanted_expected_volume(radius: f64) -> f64 {
        let edge_length = 4.0 * std::f64::consts::SQRT_2;
        let removed_area = radius * radius - std::f64::consts::PI * radius * radius / 4.0;
        4.0 * edge_length - removed_area * edge_length
    }

    /// Square prism capped by two non-parallel slanted planes: bottom
    /// `z - y = -2*sqrt(2)` (45 degrees, as in [`slanted_end_prism`])
    /// and top `z + 0.5*y = 6`, each from intersecting with a large
    /// rotated slab whose far face lies outside the prism. The long
    /// edge at (1, 1) runs from z = 1 - 2*sqrt(2) to z = 5.5.
    fn nonparallel_slanted_prism() -> Brep {
        let profile = [
            Vec2::new(-1.0, -1.0),
            Vec2::new(1.0, -1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(-1.0, 1.0),
        ];
        let prism = crate::features::extrude_wire(&profile, 20.0, Tol::STANDARD)
            .expect("prism")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::IDENTITY,
                Vec3::new(0.0, 0.0, -10.0),
                1.0,
            ));
        // Bottom slab: 30 thick along m_b, its near face at m_b.p = -2.
        let m_b = Vec3::new(
            0.0,
            -std::f64::consts::FRAC_1_SQRT_2,
            std::f64::consts::FRAC_1_SQRT_2,
        );
        let bottom_slab = box_brep(Vec3::new(40.0, 40.0, 30.0))
            .expect("bottom slab")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::from_axis_angle(Vec3::X, std::f64::consts::FRAC_PI_4),
                m_b * 13.0,
                1.0,
            ));
        // Top slab: 30 thick along m_t, its near face at m_t.p = 6/sqrt(1.25).
        let m_t = Vec3::new(0.0, 0.5, 1.0).normalized().expect("unit normal");
        let plane_d = 6.0 / 1.25_f64.sqrt();
        let top_slab = box_brep(Vec3::new(40.0, 40.0, 30.0))
            .expect("top slab")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::from_axis_angle(Vec3::X, -(0.5_f64).atan()),
                m_t * (plane_d - 15.0),
                1.0,
            ));
        let lower = crate::bsp::boolean_solids(
            &prism,
            &bottom_slab,
            crate::bsp::BooleanOp::Intersection,
            Tol::STANDARD,
        )
        .expect("bottom cut");
        crate::bsp::boolean_solids(
            &lower,
            &top_slab,
            crate::bsp::BooleanOp::Intersection,
            Tol::STANDARD,
        )
        .expect("top cut")
    }

    /// Analytic volume of [`nonparallel_slanted_prism`] filleted at
    /// radius `r` (90-degree edge, tangent distance `r`). The removal
    /// is the integral over the usual square-minus-quarter-disk region
    /// `D` of the axial length between the planes,
    /// `(6 + 2*sqrt(2)) - 1.5*y`, i.e. `C*A(D) - 1.5*first moment of D
    /// in y`; the prism volume is the same integral over the square.
    fn nonparallel_expected_volume(radius: f64) -> f64 {
        let r = radius;
        let c0 = 6.0 + 2.0 * std::f64::consts::SQRT_2;
        let area_d = r * r - std::f64::consts::PI * r * r / 4.0;
        let moment_square = r * (1.0 - (1.0 - r) * (1.0 - r)) / 2.0;
        let moment_quarter_disk =
            (1.0 - r) * (std::f64::consts::PI * r * r / 4.0) + r * r * r / 3.0;
        let moment_d = moment_square - moment_quarter_disk;
        let original = 4.0 * c0;
        original - (c0 * area_d - 1.5 * moment_d)
    }

    #[test]
    fn nonparallel_slanted_ends_fillet_with_elliptical_corner_patches() {
        let brep = nonparallel_slanted_prism();
        let a = Vec3::new(1.0, 1.0, 1.0 - 2.0 * std::f64::consts::SQRT_2);
        let b = Vec3::new(1.0, 1.0, 5.5);
        let edge = find_edge_between(&brep, a, b);
        let radius = 0.4;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("fillet");
        validate(&result).expect("result must validate");
        let expected = nonparallel_expected_volume(radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
    }

    #[test]
    fn slanted_end_prism_edge_fillets_with_elliptical_corner_patch() {
        let brep = slanted_end_prism();
        // The fixture itself: cross-section 4 times edge length.
        let fixture_expected = 16.0 * std::f64::consts::SQRT_2;
        assert!(
            (volume(&brep) - fixture_expected).abs() / fixture_expected < 1e-9,
            "{} vs {fixture_expected}",
            volume(&brep)
        );
        let (a, b) = slanted_edge_endpoints();
        let edge = find_edge_between(&brep, a, b);
        let radius = 0.4;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("fillet");
        validate(&result).expect("result must validate");
        let expected = slanted_expected_volume(radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
            "fillet face must stay cylindrical"
        );
        // The end faces are slanted (their planes are not perpendicular
        // to the edge), so the trim on them is an elliptical arc, not
        // the perpendicular circular one: some planar face in the
        // result must have a normal at 45 degrees to the edge axis.
        assert!(
            result.surfaces.iter().any(|surface| {
                surface.as_plane().is_some_and(|plane| {
                    (plane.normal().dot(Vec3::Z).abs() - std::f64::consts::FRAC_PI_4.cos()).abs()
                        < 1e-9
                })
            }),
            "slanted end faces must be retained"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "filleted tessellation must be watertight"
        );
    }

    #[test]
    fn concave_edge_round_adds_the_corner_prism() {
        // L-shaped prism: the vertical edge at (1, 1) is reflex (270 degrees).
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(3.0, 0.0),
            Vec2::new(3.0, 1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(1.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let brep = crate::features::extrude_wire(&profile, 2.0, Tol::STANDARD).expect("prism");
        // L cross-section area: 3x3 square minus the 2x2 notch.
        let original = volume(&brep);
        assert!((original - 10.0).abs() / 10.0 < 1e-9, "{original} vs 10");
        let edge = find_edge(&brep, 1.0, 1.0);
        let radius = 0.4;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("round must succeed");
        validate(&result).expect("result must validate");
        // The tool ends flush with the prism ends, so the added volume is
        // exactly (square - quarter disk) * edge length.
        let expected =
            10.0 + (radius * radius - std::f64::consts::PI * radius * radius / 4.0) * 2.0;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
            "round face must stay cylindrical"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "rounded tessellation must be watertight"
        );
        // Tangent length 2.5 exceeds both adjacent faces' 2.0 extent
        // from the reflex edge.
        assert!(matches!(
            fillet_edge(&brep, edge, 2.5, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
    }

    /// L cross-section capped by two parallel planes at 45 degrees to the
    /// prism axis (the reflex analogue of [`slanted_end_prism`]): the
    /// reflex edge at (1, 1) runs between `z - y = +/-2*sqrt(2)`, so from
    /// `z = 1 - 2*sqrt(2)` to `z = 1 + 2*sqrt(2)`, length `4*sqrt(2)`.
    fn slanted_reflex_prism() -> Brep {
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(3.0, 0.0),
            Vec2::new(3.0, 1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(1.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let prism = crate::features::extrude_wire(&profile, 20.0, Tol::STANDARD)
            .expect("prism")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::IDENTITY,
                Vec3::new(0.0, 0.0, -10.0),
                1.0,
            ));
        let slab = box_brep(Vec3::new(40.0, 40.0, 4.0))
            .expect("slab")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::from_axis_angle(Vec3::X, std::f64::consts::FRAC_PI_4),
                Vec3::ZERO,
                1.0,
            ));
        crate::bsp::boolean_solids(
            &prism,
            &slab,
            crate::bsp::BooleanOp::Intersection,
            Tol::STANDARD,
        )
        .expect("slanted reflex prism")
    }

    #[test]
    fn concave_round_with_slanted_ends_adds_the_prism() {
        let brep = slanted_reflex_prism();
        // Fixture: L area 5 times the (constant) axial length 4*sqrt(2).
        let fixture_expected = 20.0 * std::f64::consts::SQRT_2;
        assert!(
            (volume(&brep) - fixture_expected).abs() / fixture_expected < 1e-9,
            "{} vs {fixture_expected}",
            volume(&brep)
        );
        let dz = 2.0 * std::f64::consts::SQRT_2;
        let edge = find_edge_between(
            &brep,
            Vec3::new(1.0, 1.0, 1.0 - dz),
            Vec3::new(1.0, 1.0, 1.0 + dz),
        );
        let radius = 0.4;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("round");
        validate(&result).expect("result must validate");
        // By Cavalieri the added prism is the usual square-minus-quarter-
        // disk cross-section times the axial length 4*sqrt(2) (constant
        // in y between the parallel end planes), exactly as for a fillet.
        let added_area = radius * radius - std::f64::consts::PI * radius * radius / 4.0;
        let expected = fixture_expected + added_area * 4.0 * std::f64::consts::SQRT_2;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
            "round face must stay cylindrical"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "rounded tessellation must be watertight"
        );
    }

    #[test]
    fn box_minus_corner_reflex_edge_rounds() {
        // Big box [-2,2]^3 minus the NE corner box x[0,4] y[0,4] z[-2,2]:
        // an L prism (cross-section 16-4=12, volume 48) whose reflex edge
        // at (0,0) runs the full height, z in [-2,2]. Built with the
        // boolean engine, so its faces come from stitching, not from
        // `extrude_wire`.
        let big = box_brep(Vec3::splat(4.0)).expect("big box");
        let corner = box_brep(Vec3::splat(4.0)).expect("corner box").transformed(
            plumb_math::Transform::from_parts(
                plumb_math::Quat::IDENTITY,
                Vec3::new(2.0, 2.0, 0.0),
                1.0,
            ),
        );
        let brep = crate::bsp::boolean_solids(
            &big,
            &corner,
            crate::bsp::BooleanOp::Difference,
            Tol::STANDARD,
        )
        .expect("box minus corner");
        validate(&brep).expect("fixture must validate");
        assert!(
            (volume(&brep) - 48.0).abs() / 48.0 < 1e-9,
            "{} vs 48",
            volume(&brep)
        );
        let edge = find_edge_between(&brep, Vec3::new(0.0, 0.0, -2.0), Vec3::new(0.0, 0.0, 2.0));
        let radius = 0.4;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("round");
        validate(&result).expect("result must validate");
        let expected =
            48.0 + (radius * radius - std::f64::consts::PI * radius * radius / 4.0) * 4.0;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
            "round face must stay cylindrical"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "rounded tessellation must be watertight"
        );
    }

    #[test]
    fn flat_edge_is_degenerate() {
        // Rectangle profile with a collinear extra point: the vertical
        // edge at (1, 0) is shared by two coplanar faces (flat 180
        // degrees), which stays degenerate rather than a round.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 1.0),
            Vec2::new(0.0, 1.0),
        ];
        let brep = crate::features::extrude_wire(&profile, 2.0, Tol::STANDARD).expect("prism");
        let edge = find_edge_between(&brep, Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 2.0));
        assert!(matches!(
            fillet_edge(&brep, edge, 0.2, Tol::STANDARD),
            Err(FilletError::DegenerateEdge)
        ));
    }

    #[test]
    fn oversized_radius_is_rejected() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge(&brep, 1.0, 1.0);
        // Tangent length would be 2.5 along faces whose extent from the edge
        // is only 2.0, so the tangent points fall outside both faces.
        assert!(matches!(
            fillet_edge(&brep, edge, 2.5, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
        assert!(matches!(
            fillet_edge(&brep, edge, 0.0, Tol::STANDARD),
            Err(FilletError::InvalidRadius { .. })
        ));
        assert!(matches!(
            fillet_edge(&brep, edge, f64::NAN, Tol::STANDARD),
            Err(FilletError::InvalidRadius { .. })
        ));
    }

    /// Phase 6 fillet case list (docs/EVAL_PROTOCOL.md, phase 6 row:
    /// 100% of listed fillet cases). Every entry is an analytic-volume
    /// success or a named rejection; the standalone tests above cover
    /// the same geometries in narrative form.
    #[test]
    fn phase6_fillet_case_list() {
        enum Expected {
            Volume(f64),
            RadiusTooLarge,
            InvalidRadius,
        }
        struct Case {
            name: &'static str,
            brep: Brep,
            a: Vec3,
            b: Vec3,
            radius: f64,
            expected: Expected,
        }
        let unit_box = || box_brep(Vec3::splat(2.0)).expect("box");
        let box_a = Vec3::new(1.0, 1.0, -1.0);
        let box_b = Vec3::new(1.0, 1.0, 1.0);
        let box_volume = |radius: f64| {
            8.0 - (radius * radius - std::f64::consts::PI * radius * radius / 4.0) * 2.0
        };

        let wedge_profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(1.0, f64::sqrt(3.0)),
        ];
        let wedge =
            crate::features::extrude_wire(&wedge_profile, 2.0, Tol::STANDARD).expect("wedge prism");
        let wedge_radius = 0.3;
        let wedge_tangent = wedge_radius / (std::f64::consts::FRAC_PI_6).tan();
        let wedge_sector = 0.5 * wedge_radius * wedge_radius * (2.0 * std::f64::consts::PI / 3.0);
        let wedge_volume =
            f64::sqrt(3.0) * 2.0 - (wedge_tangent * wedge_radius - wedge_sector) * 2.0;

        let (slanted_a, slanted_b) = slanted_edge_endpoints();
        let cases = vec![
            Case {
                name: "box edge, 90 degrees, perpendicular ends",
                brep: unit_box(),
                a: box_a,
                b: box_b,
                radius: 0.4,
                expected: Expected::Volume(box_volume(0.4)),
            },
            Case {
                name: "wedge edge, 60 degrees, perpendicular ends",
                brep: wedge,
                a: Vec3::new(2.0, 0.0, 0.0),
                b: Vec3::new(2.0, 0.0, 2.0),
                radius: wedge_radius,
                expected: Expected::Volume(wedge_volume),
            },
            Case {
                name: "slanted-end prism, 90 degree edge, 45 degree ends",
                brep: slanted_end_prism(),
                a: slanted_a,
                b: slanted_b,
                radius: 0.4,
                expected: Expected::Volume(slanted_expected_volume(0.4)),
            },
            Case {
                name: "slanted-end prism, small radius",
                brep: slanted_end_prism(),
                a: slanted_a,
                b: slanted_b,
                radius: 0.15,
                expected: Expected::Volume(slanted_expected_volume(0.15)),
            },
            Case {
                name: "non-parallel slanted ends, 90 degree edge",
                brep: nonparallel_slanted_prism(),
                a: Vec3::new(1.0, 1.0, 1.0 - 2.0 * std::f64::consts::SQRT_2),
                b: Vec3::new(1.0, 1.0, 5.5),
                radius: 0.4,
                expected: Expected::Volume(nonparallel_expected_volume(0.4)),
            },
            Case {
                name: "box edge, radius beyond the faces",
                brep: unit_box(),
                a: box_a,
                b: box_b,
                radius: 2.5,
                expected: Expected::RadiusTooLarge,
            },
            Case {
                name: "slanted-end prism, radius beyond the faces",
                brep: slanted_end_prism(),
                a: slanted_a,
                b: slanted_b,
                radius: 2.5,
                expected: Expected::RadiusTooLarge,
            },
            Case {
                name: "box edge, zero radius",
                brep: unit_box(),
                a: box_a,
                b: box_b,
                radius: 0.0,
                expected: Expected::InvalidRadius,
            },
            Case {
                name: "box edge, NaN radius",
                brep: unit_box(),
                a: box_a,
                b: box_b,
                radius: f64::NAN,
                expected: Expected::InvalidRadius,
            },
        ];
        for case in &cases {
            let edge = find_edge_between(&case.brep, case.a, case.b);
            let outcome = fillet_edge(&case.brep, edge, case.radius, Tol::STANDARD);
            match &case.expected {
                Expected::Volume(expected) => {
                    let result = outcome.unwrap_or_else(|error| {
                        panic!("{}: fillet must succeed, got {error}", case.name)
                    });
                    validate(&result)
                        .unwrap_or_else(|error| panic!("{}: invalid result {error:?}", case.name));
                    let actual = volume(&result);
                    assert!(
                        (actual - expected).abs() / expected < 1e-6,
                        "{}: {actual} vs {expected}",
                        case.name
                    );
                    assert!(
                        result
                            .surfaces
                            .iter()
                            .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
                        "{}: fillet face must stay cylindrical",
                        case.name
                    );
                }
                Expected::RadiusTooLarge => assert!(
                    matches!(outcome, Err(FilletError::RadiusTooLarge { .. })),
                    "{}: expected RadiusTooLarge, got {outcome:?}",
                    case.name
                ),
                Expected::InvalidRadius => assert!(
                    matches!(outcome, Err(FilletError::InvalidRadius { .. })),
                    "{}: expected InvalidRadius, got {outcome:?}",
                    case.name
                ),
            }
        }
    }

    /// Full-circle rim edge with the given centre and radius.
    fn find_rim_edge(brep: &Brep, centre: Vec3, radius: f64) -> EdgeId {
        for (index, edge) in brep.edges.iter().enumerate() {
            if let CurveGeom::Circle(circle) = brep.curves[edge.curve.index()]
                && circle.center.distance(centre) < 1e-9
                && (circle.radius - radius).abs() < 1e-9
            {
                return EdgeId(index as u32);
            }
        }
        panic!("rim edge centre {centre:?} radius {radius} not found");
    }

    /// Pappus volume of one rim corner region: the `r` by `r` square at
    /// the rim (radial from `R` to `R + ic*r`, where `ic` is the sign of
    /// the cap face's inward radial direction) minus the quarter disk of
    /// radius `r` centred at the square's far corner, revolved about the
    /// cylinder axis. The square's first radial moment is
    /// `r^2 * (R + ic*r/2)`; the quarter disk has area `pi*r^2/4` and its
    /// centroid sits `4r/(3*pi)` from its centre toward the rim.
    fn rim_corner_volume(rim_radius: f64, ic: f64, radius: f64) -> f64 {
        let r = radius;
        let square_moment = r * r * (rim_radius + ic * r / 2.0);
        let disk_area = std::f64::consts::PI * r * r / 4.0;
        let disk_centroid = rim_radius + ic * r - ic * 4.0 * r / (3.0 * std::f64::consts::PI);
        2.0 * std::f64::consts::PI * (square_moment - disk_area * disk_centroid)
    }

    #[test]
    fn cylinder_top_rim_fillet_removes_the_torus_corner() {
        let brep = plumb_topo::cylinder_brep(5.0, 10.0).expect("cylinder");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 10.0), 5.0);
        let radius = 1.0;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("rim fillet");
        validate(&result).expect("result must validate");
        // External rim: cap inward is -radial (ic = -1), so the removed
        // torus-sector volume is the Pappus value at major radius R - r.
        let expected = std::f64::consts::PI * 25.0 * 10.0 - rim_corner_volume(5.0, -1.0, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Torus(_))),
            "rim fillet face must be a torus"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "filleted tessellation must be watertight"
        );
        // A radius reaching the axis, or beyond the lateral face, is
        // rejected outright.
        assert!(matches!(
            fillet_edge(&brep, edge, 5.0, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
        let short = plumb_topo::cylinder_brep(5.0, 0.8).expect("short cylinder");
        let short_edge = find_rim_edge(&short, Vec3::new(0.0, 0.0, 0.8), 5.0);
        assert!(matches!(
            fillet_edge(&short, short_edge, 1.0, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
    }

    #[test]
    fn cylinder_bottom_rim_fillet_removes_the_same_volume() {
        let brep = plumb_topo::cylinder_brep(5.0, 10.0).expect("cylinder");
        let edge = find_rim_edge(&brep, Vec3::ZERO, 5.0);
        let radius = 1.0;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("rim fillet");
        validate(&result).expect("result must validate");
        let expected = std::f64::consts::PI * 25.0 * 10.0 - rim_corner_volume(5.0, -1.0, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
    }

    #[test]
    fn bore_rim_fillet_removes_material_at_the_hole_mouth() {
        // A tube (inner radius 2, outer 5, height 10) revolved about Y:
        // the same rim configuration a boolean-subtracted bore would
        // have, but with exact full-circle edges (the arrangement
        // boolean returns the bore rim as thousands of line segments,
        // outside the full-circle scope). At the top of the bore the
        // material wedge is 90 degrees — cap inward is +radial
        // (ic = +1), lateral inward is -axial — so this is a convex rim
        // and the fillet *removes* the corner at the hole mouth, at
        // major radius R_bore + r.
        let profile = [
            Vec2::new(2.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(5.0, 10.0),
            Vec2::new(2.0, 10.0),
        ];
        let brep = crate::revolve::revolve_wire(&profile, Tol::STANDARD).expect("tube");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 10.0, 0.0), 2.0);
        let radius = 0.5;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("bore rim fillet");
        validate(&result).expect("result must validate");
        let original = std::f64::consts::PI * (25.0 - 4.0) * 10.0;
        let expected = original - rim_corner_volume(2.0, 1.0, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(actual < original, "bore rim fillet must remove material");
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Torus(_))),
            "bore rim fillet face must be a torus"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "filleted tessellation must be watertight"
        );
    }

    #[test]
    fn shoulder_rim_round_adds_the_torus_corner() {
        // The reflex rim configuration: a stepped shaft (flange radius
        // 5 to y = 3, boss radius 2 above it) revolved about Y. At the
        // shoulder the material wedge is 270 degrees — cap inward is
        // +radial and the boss lateral inward is +axial (ic = il = +1)
        // — so the round *adds* the corner region, at the same major
        // radius R + r as the bore case but with the torus face's
        // outward sense flipped.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(5.0, 3.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(2.0, 10.0),
            Vec2::new(0.0, 10.0),
        ];
        let brep = crate::revolve::revolve_wire(&profile, Tol::STANDARD).expect("shaft");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 3.0, 0.0), 2.0);
        let radius = 0.5;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("shoulder round");
        validate(&result).expect("result must validate");
        let original = std::f64::consts::PI * (25.0 * 3.0 + 4.0 * 7.0);
        let expected = original + rim_corner_volume(2.0, 1.0, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(actual > original, "shoulder round must add material");
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Torus(_))),
            "shoulder round face must be a torus"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "rounded tessellation must be watertight"
        );
    }

    /// Pappus volume of one external cone-rim corner region: in the
    /// (radial, cap-outward axial) cross-section, the region bounded by
    /// the cap segment from the rim `(R, 0)` to the cap tangent point,
    /// the fillet arc of radius `r`, and the lateral segment back along
    /// the cone generatrix direction `(vr, vz)` (unit; `u = (ur, 0)`
    /// with `ur = ±1` is the cap inward direction). The wedge angle
    /// is `phi = acos(u . v)`, the tangent distance along either face
    /// is `r / tan(phi/2)`, and the arc centre lies on the wedge
    /// bisector at distance `r / sin(phi/2)` from the rim. The first
    /// radial moment `∫∫ x dA` is evaluated exactly as the boundary
    /// integral `∮ x²/2 dy` (the cap segment contributes nothing, the
    /// arc has a closed-form antiderivative in its polar angle, the
    /// closing segment is a quadratic), and the revolved volume is
    /// `2*pi` times that moment (Pappus).
    fn cone_rim_corner_volume(rim_radius: f64, ur: f64, vr: f64, vz: f64, radius: f64) -> f64 {
        let r = radius;
        let phi = (ur * vr).acos();
        let tangent = r / (phi * 0.5).tan();
        let p_cap = (rim_radius + ur * tangent, 0.0);
        let p_lat = (rim_radius + vr * tangent, vz * tangent);
        let bis_len = ((ur + vr) * (ur + vr) + vz * vz).sqrt();
        let centre_dist = r / (phi * 0.5).sin();
        let centre = (
            rim_radius + (ur + vr) / bis_len * centre_dist,
            vz / bis_len * centre_dist,
        );
        // Arc contribution, polar angle from the cap tangent point to
        // the lateral tangent point along the minor sweep.
        let a_cap = (p_cap.1 - centre.1).atan2(p_cap.0 - centre.0);
        let a_lat = (p_lat.1 - centre.1).atan2(p_lat.0 - centre.0);
        let delta = (a_lat - a_cap + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI;
        let arc_antiderivative = |theta: f64| {
            let sin = theta.sin();
            r * 0.5
                * (centre.0 * centre.0 * sin
                    + 2.0 * centre.0 * r * (theta * 0.5 + (2.0 * theta).sin() * 0.25)
                    + r * r * (sin - sin * sin * sin / 3.0))
        };
        let arc_moment = arc_antiderivative(a_cap + delta) - arc_antiderivative(a_cap);
        // Closing straight segment p_lat -> rim point.
        let seg_moment = (0.0 - p_lat.1)
            * 0.5
            * (p_lat.0 * p_lat.0 + p_lat.0 * rim_radius + rim_radius * rim_radius)
            / 3.0;
        2.0 * std::f64::consts::PI * (arc_moment + seg_moment).abs()
    }

    #[test]
    fn cone_top_rim_fillet_removes_the_torus_corner() {
        // `cone_brep(5, 3, 10)`: r1 = 5 (bottom), r2 = 3 (top, z = 10).
        let brep = plumb_topo::cone_brep(5.0, 3.0, 10.0).expect("cone");
        let original = std::f64::consts::PI * 10.0 / 3.0 * (25.0 + 15.0 + 9.0);
        assert!((volume(&brep) - original).abs() / original < 1e-9);
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 10.0), 3.0);
        let slant = 104.0_f64.sqrt();
        let radius = 1.0;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("cone rim fillet");
        validate(&result).expect("result must validate");
        // Top rim generatrix into the face: outward radial component
        // +2/slant, cap-outward (+Z) component -10/slant.
        let expected =
            original - cone_rim_corner_volume(3.0, -1.0, 2.0 / slant, -10.0 / slant, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(actual < original, "cone rim fillet must remove material");
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Torus(_))),
            "cone rim fillet face must be a torus"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "filleted tessellation must be watertight"
        );
        // Tangent distance (r * cot(phi/2) ≈ 0.82r) past the cap
        // (radius 3) is rejected outright.
        assert!(matches!(
            fillet_edge(&brep, edge, 5.0, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
    }

    #[test]
    fn cone_bottom_rim_fillet_removes_the_torus_corner() {
        let brep = plumb_topo::cone_brep(5.0, 3.0, 10.0).expect("cone");
        let original = std::f64::consts::PI * 10.0 / 3.0 * (25.0 + 15.0 + 9.0);
        let edge = find_rim_edge(&brep, Vec3::ZERO, 5.0);
        let slant = 104.0_f64.sqrt();
        let radius = 1.0;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("cone rim fillet");
        validate(&result).expect("result must validate");
        // Bottom rim: generatrix into the face points up and inward —
        // radial -2/slant, cap-outward (-Z) component -10/slant.
        let expected =
            original - cone_rim_corner_volume(5.0, -1.0, -2.0 / slant, -10.0 / slant, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(actual < original, "cone rim fillet must remove material");
        assert!(matches!(
            fillet_edge(&brep, edge, 5.0, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
    }

    #[test]
    fn conical_bore_rim_fillet_removes_material_at_the_hole_mouth() {
        // A tube with a conical bore (bore widening from radius 2 to
        // radius 3 at the top), revolved about Y: cap inward is
        // +radial, cone generatrix into the face is
        // (-1, -10)/sqrt(101), so this convex rim loses its corner.
        let profile = [
            Vec2::new(2.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(5.0, 10.0),
            Vec2::new(3.0, 10.0),
        ];
        let brep = crate::revolve::revolve_wire(&profile, Tol::STANDARD).expect("tube");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 10.0, 0.0), 3.0);
        let radius = 0.5;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("conical bore fillet");
        validate(&result).expect("result must validate");
        let slant = 101.0_f64.sqrt();
        let original = std::f64::consts::PI * (25.0 * 10.0 - 10.0 / 3.0 * (4.0 + 6.0 + 9.0));
        let expected =
            original - cone_rim_corner_volume(3.0, 1.0, -1.0 / slant, -10.0 / slant, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(
            actual < original,
            "conical bore fillet must remove material"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Torus(_))),
            "conical bore fillet face must be a torus"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "filleted tessellation must be watertight"
        );
    }

    #[test]
    fn cone_shoulder_rim_round_adds_the_torus_corner() {
        // Reflex cone analogue of the cylinder shoulder test: the boss
        // above the shoulder (y = 3, radius 3) is a cone frustum
        // narrowing to radius 2 at y = 10. Cap inward is +radial and
        // the cone generatrix into the boss is (-1, 7)/sqrt(50), so
        // the round adds the corner region.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(5.0, 3.0),
            Vec2::new(3.0, 3.0),
            Vec2::new(2.0, 10.0),
            Vec2::new(0.0, 10.0),
        ];
        let brep = crate::revolve::revolve_wire(&profile, Tol::STANDARD).expect("shaft");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 3.0, 0.0), 3.0);
        let radius = 0.5;
        let result = fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("cone shoulder round");
        validate(&result).expect("result must validate");
        let slant = 50.0_f64.sqrt();
        // Original: radius-5 flange to y = 3 plus the cone boss frustum.
        let original = std::f64::consts::PI * (25.0 * 3.0 + 7.0 / 3.0 * (9.0 + 6.0 + 4.0));
        let expected =
            original + cone_rim_corner_volume(3.0, 1.0, -1.0 / slant, 7.0 / slant, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(actual > original, "cone shoulder round must add material");
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Torus(_))),
            "cone shoulder round face must be a torus"
        );
    }

    #[test]
    fn non_planar_adjacent_face_is_rejected() {
        // A sphere rim: two spherical (non-planar, and not the supported
        // cylindrical/conical) faces. The curved face is reported
        // first, as before, even though the edge is not straight either.
        // (`cylinder_brep` and `cone_brep` rims are *not* rejected any
        // more: they are the supported rim configurations tested above.)
        let brep = plumb_topo::sphere_brep(2.0).expect("sphere");
        let mut rim = None;
        for (index, edge) in brep.edges.iter().enumerate() {
            let curve = &brep.curves[edge.curve.index()];
            if matches!(curve, CurveGeom::Circle(_)) {
                rim = Some(EdgeId(index as u32));
                break;
            }
        }
        let rim = rim.expect("rim edge");
        assert!(matches!(
            fillet_edge(&brep, rim, 0.2, Tol::STANDARD),
            Err(FilletError::NonPlanarFace { .. })
        ));
    }

    /// The remaining segment of the original edge `a`--`b` in `brep`:
    /// the longest straight edge whose endpoints lie on the segment
    /// (a previous fillet at a shared corner trims the original edge
    /// back along its own line). Test-side relocation reference for
    /// the sequential single-edge fillets.
    fn find_remaining_edge(brep: &Brep, a: Vec3, b: Vec3) -> EdgeId {
        let axis = (b - a).normalized().expect("nondegenerate");
        let length = a.distance(b);
        let mut best: Option<(f64, EdgeId)> = None;
        for (index, edge) in brep.edges.iter().enumerate() {
            if edge.v0 == edge.v1 || !matches!(brep.curves[edge.curve.index()], CurveGeom::Line(_))
            {
                continue;
            }
            let p = brep.vertices[edge.v0.index()].point;
            let q = brep.vertices[edge.v1.index()].point;
            let sp = (p - a).dot(axis);
            let sq = (q - a).dot(axis);
            if sp < -1e-9 || sp > length + 1e-9 || sq < -1e-9 || sq > length + 1e-9 {
                continue;
            }
            if (p - (a + axis * sp)).length() > 1e-9 || (q - (a + axis * sq)).length() > 1e-9 {
                continue;
            }
            let span = (sq - sp).abs();
            if best.is_none_or(|(best_span, _)| span > best_span) {
                best = Some((span, EdgeId(index as u32)));
            }
        }
        best.map(|(_, edge)| edge)
            .unwrap_or_else(|| panic!("remaining edge {a:?}->{b:?} not found"))
    }

    #[test]
    fn fillet_edges_empty_returns_clone() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let result = fillet_edges(&brep, &[], 0.5, Tol::STANDARD).expect("empty fillet");
        validate(&result).expect("clone must validate");
        assert!((volume(&result) - 8.0).abs() < 1e-9);
        let variable = fillet_edges_variable(&brep, &[], Tol::STANDARD).expect("empty variable");
        assert!((volume(&variable) - 8.0).abs() < 1e-9);
    }

    #[test]
    fn fillet_edges_top_loop_sequential() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let corners = [
            Vec3::new(-1.0, 1.0, 1.0),
            Vec3::new(1.0, 1.0, 1.0),
            Vec3::new(1.0, -1.0, 1.0),
            Vec3::new(-1.0, -1.0, 1.0),
        ];
        let edges: Vec<EdgeId> = corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(&a, &b)| find_edge_between(&brep, a, b))
            .collect();
        let radius = 0.5;
        let result = fillet_edges(&brep, &edges, radius, Tol::STANDARD).expect("top loop fillet");
        validate(&result).expect("result must validate");
        let mass = plumb_topo::mass_properties(&result).expect("mass");
        assert!(mass.volume.is_finite());

        // Sequential single-edge reference computed in-test: relocate
        // each remaining segment by geometry and fillet it directly.
        // Volume must decrease strictly at every step.
        let mut reference = brep.clone();
        let mut previous = volume(&reference);
        for window in corners
            .windows(2)
            .chain(std::iter::once([corners[3], corners[0]].as_slice()))
        {
            let (a, b) = (window[0], window[1]);
            let edge = find_remaining_edge(&reference, a, b);
            reference = fillet_edge(&reference, edge, radius, Tol::STANDARD).expect("reference");
            validate(&reference).expect("reference must validate");
            let current = volume(&reference);
            assert!(current < previous, "step must remove material");
            previous = current;
        }
        let actual = volume(&result);
        assert!(
            (actual - previous).abs() / previous < 1e-9,
            "multi-edge {actual} vs sequential reference {previous}"
        );
        // Analytic bound for the endpoint-cap semantics: the four
        // prisms run along trimmed lengths 2, 1.5, 1.5, 1 (each corner
        // fillet trims the next edge by its tangent distance 0.5) with
        // the usual square-minus-quarter-disk cross-section, and the
        // prisms only touch at cap planes, so the removals add.
        let removed_area = radius * radius - std::f64::consts::PI * radius * radius / 4.0;
        let expected = 8.0 - removed_area * (2.0 + 1.5 + 1.5 + 1.0);
        // 1e-4 rather than 1e-6: at artificial caps the trim arc is
        // sampled coarser (see the graze clearance in `fillet_edge`),
        // so the faceted volume deviates from the analytic prism sum
        // by a few parts in 1e6.
        assert!(
            (actual - expected).abs() / expected < 1e-4,
            "{actual} vs analytic {expected}"
        );
        // And in particular above the box minus four full-length
        // single-fillet losses (the corner overlaps are retained).
        assert!(actual > 8.0 - 4.0 * removed_area * 2.0);
        assert!(actual < 8.0);
    }

    #[test]
    fn fillet_edges_variable_opposite_edges() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let front = find_edge_between(&brep, Vec3::new(-1.0, 1.0, 1.0), Vec3::new(1.0, 1.0, 1.0));
        let back = find_edge_between(&brep, Vec3::new(-1.0, -1.0, 1.0), Vec3::new(1.0, -1.0, 1.0));
        let result = fillet_edges_variable(&brep, &[(front, 0.3), (back, 0.6)], Tol::STANDARD)
            .expect("variable fillet");
        validate(&result).expect("result must validate");
        let removed = |r: f64| (r * r - std::f64::consts::PI * r * r / 4.0) * 2.0;
        let expected = 8.0 - removed(0.3) - removed(0.6);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        assert!(
            actual < 8.0 - removed(0.3),
            "second (larger) fillet must remove more"
        );
    }

    #[test]
    fn fillet_edges_duplicate_and_dangling_are_rejected() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge_between(&brep, Vec3::new(-1.0, 1.0, 1.0), Vec3::new(1.0, 1.0, 1.0));
        // The first fillet consumes the edge; the second lookup in the
        // intermediate B-rep finds no such edge: DegenerateEdge, as
        // documented on `fillet_edges`.
        assert!(matches!(
            fillet_edges(&brep, &[edge, edge], 0.4, Tol::STANDARD),
            Err(FilletError::DegenerateEdge)
        ));
        assert!(matches!(
            fillet_edges_variable(&brep, &[(edge, 0.4), (edge, 0.4)], Tol::STANDARD),
            Err(FilletError::DegenerateEdge)
        ));
        assert!(matches!(
            fillet_edges(&brep, &[EdgeId(9999)], 0.4, Tol::STANDARD),
            Err(FilletError::DanglingReference)
        ));
    }

    #[test]
    fn fillet_edges_two_cylinder_rims() {
        // Closed rim edges have coincident endpoints, so relocation
        // also matches the circle (centre/radius) identity.
        let brep = plumb_topo::cylinder_brep(5.0, 10.0).expect("cylinder");
        let top = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 10.0), 5.0);
        let bottom = find_rim_edge(&brep, Vec3::ZERO, 5.0);
        let radius = 1.0;
        let result = fillet_edges(&brep, &[top, bottom], radius, Tol::STANDARD).expect("rims");
        validate(&result).expect("result must validate");
        let expected =
            std::f64::consts::PI * 25.0 * 10.0 - 2.0 * rim_corner_volume(5.0, -1.0, radius);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6,
            "{actual} vs {expected}"
        );
        let torus_count = result
            .surfaces
            .iter()
            .filter(|surface| matches!(surface, SurfaceGeom::Torus(_)))
            .count();
        assert!(
            torus_count >= 2,
            "both rim fillets must be tori, got {torus_count}"
        );
    }

    #[test]
    fn fillet_edges_all_twelve_box_edges() {
        // All twelve edges of a 4x4x4 box at r=0.4 through
        // `fillet_edges`, in input-id order. Each corner completes as
        // a spherical patch (see `SphereCorner`), so the result is the
        // Minkowski rounded box: inner cube of side `4 - 2r` plus a
        // radius-`r` ball, with exact volume
        // `a^3 + 6 a^2 r + 3 pi a r^2 + (4/3) pi r^3` for `a = 4 - 2r`
        // (central cube, six face slabs, twelve quarter-cylinder edge
        // regions of length `a`, eight octant-sphere corners). Before
        // spherical corners the flat-cap sequential result here was
        // 62.57155655702518 (recorded baseline); the spherical patches
        // remove the extra cylinder material at each corner, landing
        // strictly below it on the analytic value. Also asserted (as
        // before): every reference step validates and strictly
        // decreases, the multi-edge result equals the sequential
        // single-edge reference, and the volume lies strictly between
        // the disjoint-prism lower bound `64 - 12 * single_loss` and
        // the single-edge volume `64 - single_loss`.
        let brep = box_brep(Vec3::splat(4.0)).expect("box");
        let radius = 0.4;
        let ids: Vec<EdgeId> = (0..brep.edges.len() as u32).map(EdgeId).collect();
        assert_eq!(ids.len(), 12); // numeric-const: box edge count
        let segments: Vec<(Vec3, Vec3)> = ids
            .iter()
            .map(|&id| {
                let edge = &brep.edges[id.index()];
                (
                    brep.vertices[edge.v0.index()].point,
                    brep.vertices[edge.v1.index()].point,
                )
            })
            .collect();

        let result =
            fillet_edges(&brep, &ids, radius, Tol::STANDARD).expect("all twelve box fillets");
        validate(&result).expect("result must validate");

        let mut reference = brep.clone();
        let mut previous = volume(&reference);
        for &(a, b) in &segments {
            let edge = find_remaining_edge(&reference, a, b);
            reference =
                fillet_edge(&reference, edge, radius, Tol::STANDARD).expect("reference step");
            validate(&reference).expect("reference step must validate");
            let current = volume(&reference);
            assert!(
                current < previous,
                "volume must strictly decrease at every step: {current} !< {previous}"
            );
            previous = current;
        }
        let actual = volume(&result);
        assert!(
            (actual - previous).abs() / previous < 1e-9, // numeric-const: sequential-reference agreement bound (relative)
            "multi-edge {actual} vs sequential reference {previous} (consistency, not analytic)"
        );

        let single_loss = (radius * radius - std::f64::consts::PI * radius * radius / 4.0) * 4.0;
        let lower_bound = 64.0 - 12.0 * single_loss; // numeric-const: twelve edges, disjoint-prism bound
        let single_edge_volume = 64.0 - single_loss;
        assert!(
            actual > lower_bound,
            "final volume {actual} must exceed the disjoint-prism lower bound {lower_bound}"
        );
        assert!(
            actual < single_edge_volume,
            "final volume {actual} must be below the single-edge result {single_edge_volume}"
        );
        assert!(
            result.faces.len() >= 18, // numeric-const: face-count sanity bound (6 box faces + 12 fillets expected)
            "twelve fillets must leave at least 18 faces, got {}",
            result.faces.len()
        );
        let sphere_faces = result
            .faces
            .iter()
            .filter(|face| {
                matches!(
                    result.surfaces[face.surface.index()],
                    SurfaceGeom::Sphere(_)
                )
            })
            .count();
        assert!(
            sphere_faces >= 8, // numeric-const: one spherical patch per box corner
            "all-twelve fillet must produce >= 8 Sphere faces, got {sphere_faces}"
        );
        let inner = 4.0 - 2.0 * radius;
        let analytic = inner.powi(3)
            + 6.0 * inner * inner * radius
            + 3.0 * std::f64::consts::PI * inner * radius * radius
            + 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3);
        assert!(
            (actual - analytic).abs() / analytic < 1e-4, // numeric-const: analytic rounded-box volume bound (relative)
            "spherical-corner volume {actual} vs analytic {analytic}"
        );
        let flat_cap_baseline = 62.571_556_557_025_18; // numeric-const: recorded pre-sphere flat-cap volume for this box/radius
        assert!(
            actual < flat_cap_baseline,
            "spherical corners must remove more than the flat caps: {actual} !< {flat_cap_baseline}"
        );
    }

    #[test]
    fn fillet_edges_three_edge_box_corner_is_spherical() {
        // The three edges at corner (-2, -2, -2) of a 4x4x4 box at
        // r=0.4: the third fillet closes the corner with one sphere
        // patch centred at distance r from all three faces. The
        // flat-cap sequence for the same three edges (recorded before
        // spherical corners) had volume 63.61542239138144 and no
        // Sphere surface; a two-edge corner keeps its flat cap (no
        // sphere is asserted there -- see the n=2 prefix implicitly by
        // the count staying at one only after the third edge).
        let brep = box_brep(Vec3::splat(4.0)).expect("box");
        let corner = Vec3::new(-2.0, -2.0, -2.0);
        let edges: Vec<EdgeId> = [
            Vec3::new(2.0, -2.0, -2.0),
            Vec3::new(-2.0, 2.0, -2.0),
            Vec3::new(-2.0, -2.0, 2.0),
        ]
        .iter()
        .map(|&far| find_edge_between(&brep, corner, far))
        .collect();
        let radius = 0.4;
        let two = fillet_edges(&brep, &edges[..2], radius, Tol::STANDARD).expect("two-edge corner");
        validate(&two).expect("two-edge result must validate");
        let two_spheres = two
            .surfaces
            .iter()
            .filter(|surface| matches!(surface, SurfaceGeom::Sphere(_)))
            .count();
        assert_eq!(two_spheres, 0, "two-edge corner keeps the flat cap");

        let result = fillet_edges(&brep, &edges, radius, Tol::STANDARD).expect("three-edge corner");
        validate(&result).expect("result must validate");
        let spheres: Vec<_> = result
            .surfaces
            .iter()
            .filter_map(|surface| match surface {
                SurfaceGeom::Sphere(sphere) => Some(*sphere),
                _ => None,
            })
            .collect();
        assert_eq!(spheres.len(), 1, "exactly one spherical corner patch");
        assert!(
            spheres[0].center.distance(Vec3::new(-1.6, -1.6, -1.6)) < 1e-6, // numeric-const: sphere centre agreement (model tolerance)
            "sphere centre {:?} must be at distance r from all three faces",
            spheres[0].center
        );
        assert!((spheres[0].radius - radius).abs() < 1e-6); // numeric-const: sphere radius agreement (model tolerance)
        let flat_cap_baseline = 63.615_422_391_381_44; // numeric-const: recorded pre-sphere flat-cap volume for these three edges
        assert!(
            volume(&result) < flat_cap_baseline,
            "spherical corner must remove more than the flat caps: {} !< {flat_cap_baseline}",
            volume(&result)
        );
    }

    /// Analytic integral of the 90-degree corner-cut area
    /// `A(r) = (1 - pi/4) r^2` along a linearly varying radius over
    /// an edge of length `length` (`integral of r^2 = L (r0^2 + r0 r1
    /// + r1^2) / 3`): the exact target the segmented approximation in
    /// `fillet_edge_variable` is measured against.
    fn variable_corner_integral(length: f64, r0: f64, r1: f64) -> f64 {
        let area_factor = 1.0 - std::f64::consts::PI / 4.0;
        area_factor * length * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
    }

    #[test]
    fn variable_radius_box_edge_segmented_matches_integral_monotonically() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge(&brep, 1.0, 1.0);
        let result =
            fillet_edge_variable(&brep, edge, 0.2, 0.8, Tol::STANDARD).expect("variable fillet");
        validate(&result).expect("result must validate");
        // Labelled fallback, not an exact cone: no Cone surface may
        // appear, and the fillet must be segmented (>= 2 cylinders).
        assert!(
            !result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cone(_))),
            "segmented fallback must not claim a cone surface"
        );
        let cylinder_count = result
            .surfaces
            .iter()
            .filter(|surface| matches!(surface, SurfaceGeom::Cylinder(_)))
            .count();
        assert!(
            cylinder_count >= 2, // numeric-const: segmented patches, not one cylinder
            "variable fillet must be segmented, got {cylinder_count} cylinders"
        );
        // Volume vs the closed-form integral of the exact linear law.
        // The bracket is the labelled approximation bound, not the
        // 1e-6 exact-path bound.
        let expected = 8.0 - variable_corner_integral(2.0, 0.2, 0.8);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-3, // numeric-const: segmented-approximation volume bound (relative)
            "segmented {actual} vs analytic integral {expected}"
        );
        // Monotonic between the two constant-radius extremes.
        let low = volume(&fillet_edge(&brep, edge, 0.2, Tol::STANDARD).expect("r0 fillet"));
        let high = volume(&fillet_edge(&brep, edge, 0.8, Tol::STANDARD).expect("r1 fillet"));
        assert!(
            low > actual && actual > high,
            "variable {actual} must lie between constant {low} and {high}"
        );
        // Reversing the radius law rescales the same segment set.
        let reversed =
            fillet_edge_variable(&brep, edge, 0.8, 0.2, Tol::STANDARD).expect("reversed fillet");
        validate(&reversed).expect("reversed must validate");
        let reversed_volume = volume(&reversed);
        assert!(
            (reversed_volume - actual).abs() / actual < 1e-3, // numeric-const: reversed-law agreement bound (relative)
            "reversed {reversed_volume} vs {actual}"
        );
    }

    #[test]
    fn variable_radius_reflex_edge_segmented_adds_integral() {
        // The L-prism reflex edge of `concave_edge_round_adds_the_corner_prism`:
        // the same square-minus-quarter-disk cross-section, added.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(3.0, 0.0),
            Vec2::new(3.0, 1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(1.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let brep = crate::features::extrude_wire(&profile, 2.0, Tol::STANDARD).expect("prism");
        let edge = find_edge(&brep, 1.0, 1.0);
        let result =
            fillet_edge_variable(&brep, edge, 0.2, 0.6, Tol::STANDARD).expect("reflex variable");
        validate(&result).expect("result must validate");
        assert!(
            !result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cone(_))),
            "reflex fallback must not claim a cone surface"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
            "reflex variable fillet must be segmented cylinders"
        );
        let expected = 10.0 + variable_corner_integral(2.0, 0.2, 0.6);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-3, // numeric-const: segmented-approximation volume bound (relative)
            "reflex segmented {actual} vs analytic integral {expected}"
        );
        assert!(actual > 10.0, "reflex variable round must add material");
    }

    #[test]
    fn variable_radius_equal_delegates_and_bad_radii_are_rejected() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let edge = find_edge(&brep, 1.0, 1.0);
        let delegated =
            fillet_edge_variable(&brep, edge, 0.4, 0.4, Tol::STANDARD).expect("equal radii");
        let constant = fillet_edge(&brep, edge, 0.4, Tol::STANDARD).expect("constant fillet");
        assert!(
            (volume(&delegated) - volume(&constant)).abs() < 1e-9, // numeric-const: exact delegation agreement (absolute)
            "equal-radii delegation must reproduce fillet_edge exactly"
        );
        assert!(matches!(
            fillet_edge_variable(&brep, edge, 0.0, 0.5, Tol::STANDARD),
            Err(FilletError::InvalidRadius { .. })
        ));
        assert!(matches!(
            fillet_edge_variable(&brep, edge, 0.5, -0.1, Tol::STANDARD),
            Err(FilletError::InvalidRadius { .. })
        ));
        assert!(matches!(
            fillet_edge_variable(&brep, edge, 0.2, f64::NAN, Tol::STANDARD),
            Err(FilletError::InvalidRadius { .. })
        ));
        // Tangent length 2.5 (at the large end) exceeds the 2.0 face
        // extent from the edge, in both directions of the law.
        assert!(matches!(
            fillet_edge_variable(&brep, edge, 0.2, 2.5, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
        assert!(matches!(
            fillet_edge_variable(&brep, edge, 2.5, 0.2, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
        // V1 scope: slanted endpoint planes are rejected, not approximated.
        let slanted = slanted_end_prism();
        let (a, b) = slanted_edge_endpoints();
        let slanted_edge = find_edge_between(&slanted, a, b);
        assert!(matches!(
            fillet_edge_variable(&slanted, slanted_edge, 0.2, 0.4, Tol::STANDARD),
            Err(FilletError::DegenerateEdge)
        ));
    }

    #[test]
    fn right_circular_cone_candidate_fails_tangent_checks_for_variable_radius() {
        // Box edge (1, 1, z), z in [-1, 1], r(z) = 0.2 + 0.3 (z + 1):
        // the exact arc at station z has centre (1 - r, 1 - r, z).
        // The candidate right cone has apex where r extrapolates to
        // zero on the edge line, (1, 1, -1 - 0.2/0.3), axis along the
        // centre line, and half-angle fitted through the mid-station
        // tangent point on the x = 1 plane. True arc points satisfy
        // the tangent conditions (arc ends on the face planes), but
        // their distance to that cone is far above model tolerance:
        // no right circular cone is the exact variable fillet.
        let apex = Vec3::new(1.0, 1.0, -1.0 - 0.2 / 0.3);
        let centre_line_dir = Vec3::new(-0.6, -0.6, 2.0)
            .normalized()
            .expect("centre line direction");
        let tangent_mid = Vec3::new(1.0, 0.5, 0.0);
        let generatrix = tangent_mid - apex;
        let cos_alpha = (generatrix.dot(centre_line_dir) / generatrix.length()).clamp(-1.0, 1.0);
        let half_angle = std::f64::consts::FRAC_PI_2 - cos_alpha.acos();
        let cone =
            plumb_geom::Cone::new(apex, centre_line_dir, half_angle).expect("candidate cone");
        let mut worst = 0.0_f64;
        for station in 0..=4 {
            let z = -1.0 + 0.5 * station as f64; // numeric-const: five stations over z in [-1, 1]
            let radius = 0.2 + 0.3 * (z + 1.0);
            let centre = Vec3::new(1.0 - radius, 1.0 - radius, z);
            for step in 0..=8 {
                let phi = std::f64::consts::FRAC_PI_2 * step as f64 / 8.0; // numeric-const: nine arc samples over the quarter sweep
                let radial = Vec3::new(phi.cos(), phi.sin(), 0.0);
                let point = centre + radial * radius;
                // Tangent conditions on the exact arc: its ends lie
                // in the face planes x = 1 and y = 1 respectively.
                if step == 0 {
                    assert!((point.x - 1.0).abs() < 1e-12); // numeric-const: exact tangent-point plane distance
                }
                if step == 8 {
                    assert!((point.y - 1.0).abs() < 1e-12); // numeric-const: exact tangent-point plane distance
                }
                // Distance to the nearest face plane is <= r, with
                // equality only in the cross-section limit; the arc
                // is tangent to both planes at its ends by construction.
                assert!((point.x - 1.0).abs() <= radius + 1e-12); // numeric-const: arc point inside both half-spaces
                worst = worst.max(cone.closest_point(point).1);
            }
        }
        assert!(
            worst > 1e-3, // numeric-const: cone deviation far above the 1e-6 model tolerance
            "candidate right cone must fail the tangent/arc checks, worst deviation {worst}"
        );
    }
    /// Half-cylinder (`x >= 0`) of the given radius/height, built
    /// directly with `BrepBuilder` (the boolean stitcher emits only
    /// line edges and `revolve_wire` is full-turn only, so neither
    /// yields a true partial circular edge). `axis_shift` offsets only
    /// the lateral cylinder's origin, for the non-coaxial rejection.
    fn half_cylinder_brep(radius: f64, height: f64, axis_shift: f64) -> Brep {
        let tol = Tol::STANDARD;
        let b0 = Vec3::new(0.0, -radius, 0.0);
        let b1 = Vec3::new(0.0, radius, 0.0);
        let t0 = Vec3::new(0.0, -radius, height);
        let t1 = Vec3::new(0.0, radius, height);
        let mut builder = BrepBuilder::new();
        let vb0 = builder.add_vertex(b0, tol.len);
        let vb1 = builder.add_vertex(b1, tol.len);
        let vt0 = builder.add_vertex(t0, tol.len);
        let vt1 = builder.add_vertex(t1, tol.len);
        let circle = |centre: Vec3| Circle {
            center: centre,
            u_axis: Vec3::X,
            v_axis: Vec3::Y,
            radius,
        };
        let half = std::f64::consts::FRAC_PI_2;
        let bottom_curve = builder.add_curve(CurveGeom::Circle(circle(Vec3::ZERO)));
        let top_curve_soc =
            builder.add_curve(CurveGeom::Circle(circle(Vec3::new(0.0, 0.0, height))));
        let bottom_arc = builder.add_edge(bottom_curve, vb0, vb1, -half, half, tol.len);
        let top_arc = builder.add_edge(top_curve_soc, vt0, vt1, -half, half, tol.len);
        let line = |builder: &mut BrepBuilder, from: Vec3, to: Vec3| {
            builder.add_curve(CurveGeom::Line(
                Line::new(from, to - from).expect("nondegenerate line"),
            ))
        };
        let diam_bottom_curve = line(&mut builder, b0, b1);
        let diam_top_curve = line(&mut builder, t0, t1);
        let gen0_curve = line(&mut builder, b0, t0);
        let gen1_curve = line(&mut builder, b1, t1);
        let diam_len = 2.0 * radius;
        let diam_bottom = builder.add_edge(diam_bottom_curve, vb0, vb1, 0.0, diam_len, tol.len);
        let diam_top = builder.add_edge(diam_top_curve, vt0, vt1, 0.0, diam_len, tol.len);
        let gen0 = builder.add_edge(gen0_curve, vb0, vt0, 0.0, height, tol.len);
        let gen1 = builder.add_edge(gen1_curve, vb1, vt1, 0.0, height, tol.len);

        let bottom_loop = builder.add_loop(&[(bottom_arc, false), (diam_bottom, true)]);
        let top_loop = builder.add_loop(&[(top_arc, true), (diam_top, false)]);
        let lateral_loop = builder.add_loop(&[
            (bottom_arc, true),
            (gen1, true),
            (top_arc, false),
            (gen0, false),
        ]);
        let rect_loop = builder.add_loop(&[
            (gen0, true),
            (diam_top, true),
            (gen1, false),
            (diam_bottom, false),
        ]);
        let lateral_surface = builder.add_surface(SurfaceGeom::Cylinder(
            Cylinder::new(Vec3::new(axis_shift, 0.0, 0.0), Vec3::Z, radius)
                .expect("cylinder surface"),
        ));
        let bottom_surface = builder.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::ZERO, -Vec3::Z).expect("bottom plane"),
        ));
        let top_surface = builder.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::new(0.0, 0.0, height), Vec3::Z).expect("top plane"),
        ));
        let rect_surface = builder.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::ZERO, Vec3::new(-1.0, 0.0, 0.0)).expect("rect plane"),
        ));
        let lateral = builder.add_face(lateral_surface, true, &[lateral_loop], tol.len);
        let bottom = builder.add_face(bottom_surface, true, &[bottom_loop], tol.len);
        let top = builder.add_face(top_surface, true, &[top_loop], tol.len);
        let rect = builder.add_face(rect_surface, true, &[rect_loop], tol.len);
        builder.add_shell(&[lateral, bottom, top, rect], true);
        builder.finish().expect("half cylinder")
    }

    #[test]
    fn half_cylinder_top_arc_fillet_removes_the_half_torus_sector() {
        let radius_cyl = 3.0;
        let height = 4.0;
        let brep = half_cylinder_brep(radius_cyl, height, 0.0);
        validate(&brep).expect("fixture must validate");
        let original = std::f64::consts::PI * radius_cyl * radius_cyl * height / 2.0;
        assert!(
            (volume(&brep) - original).abs() / original < 1e-9, // numeric-const: fixture volume agreement bound (relative)
            "{} vs {original}",
            volume(&brep)
        );
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 0.0, height), radius_cyl);
        let radius = 0.5;
        let result = fillet_arc_edge(&brep, edge, radius, Tol::STANDARD).expect("arc fillet");
        validate(&result).expect("result must validate");
        // Pappus sector: the full rim corner volume scaled by the arc
        // span fraction (span pi over 2*pi); external rim has ic = -1.
        let removed = rim_corner_volume(radius_cyl, -1.0, radius) * 0.5; // numeric-const: half-turn span fraction (pi / 2*pi)
        let expected = original - removed;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6, // numeric-const: analytic volume agreement bound (relative)
            "{actual} vs {expected}"
        );
        assert!(actual < original, "arc fillet must remove material");
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Torus(_))),
            "arc fillet face must be a torus sector"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "arc-filleted tessellation must be watertight"
        );
        // The generic dispatch in `fillet_edge` reaches the same result.
        let dispatched =
            fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("dispatched arc fillet");
        let dispatched_volume = volume(&dispatched);
        assert!(
            (dispatched_volume - expected).abs() / expected < 1e-6, // numeric-const: analytic volume agreement bound (relative)
            "{dispatched_volume} vs {expected}"
        );
    }

    #[test]
    fn non_coaxial_arc_is_rejected() {
        let brep = half_cylinder_brep(3.0, 4.0, 0.7); // numeric-const: axis offset for the non-coaxial case
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 4.0), 3.0);
        assert!(matches!(
            fillet_arc_edge(&brep, edge, 0.5, Tol::STANDARD),
            Err(FilletError::NonPlanarFace { .. })
        ));
        assert!(matches!(
            fillet_edge(&brep, edge, 0.5, Tol::STANDARD),
            Err(FilletError::NonPlanarFace { .. })
        ));
    }
    #[test]
    fn half_cylinder_generatrix_edge_fillets_with_cylinder_patch() {
        // The vertical generatrix edge at (0, 3) of the half-cylinder
        // fixture: plane (rect) face meets the cylindrical face along
        // a straight line with the cylinder axis parallel to it.
        let brep = half_cylinder_brep(3.0, 4.0, 0.0);
        validate(&brep).expect("fixture must validate");
        let original = std::f64::consts::PI * 9.0 * 4.0 / 2.0;
        let edge = find_edge_between(&brep, Vec3::new(0.0, 3.0, 0.0), Vec3::new(0.0, 3.0, 4.0));
        let radius = 0.5;
        let result = fillet_plane_cylinder_edge(&brep, edge, radius, Tol::STANDARD)
            .expect("plane-cylinder fillet");
        validate(&result).expect("result must validate");
        let actual = volume(&result);
        // Removed cross-section is inside the corner triangle
        // (0,3)-(0,2.449)-(0.6,2.939) (area ~0.1653), swept over the
        // 4mm edge length.
        assert!(
            actual < original,
            "fillet must remove material: {actual} vs {original}"
        );
        assert!(
            actual > original - 0.67, // numeric-const: corner-triangle area bound x edge length (analytic)
            "{actual} vs {original}"
        );
        let cylinders = result
            .surfaces
            .iter()
            .filter(|s| matches!(s, SurfaceGeom::Cylinder(_)))
            .count();
        assert!(
            cylinders >= 2,
            "fillet patch must be a cylinder surface, count={cylinders}"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "plane-cylinder fillet tessellation must be watertight"
        );
        // Dispatch through `fillet_edge` reaches the same result.
        let dispatched =
            fillet_edge(&brep, edge, radius, Tol::STANDARD).expect("dispatched fillet");
        assert_eq!(volume(&dispatched), actual);
    }

    #[test]
    fn plane_cylinder_fillet_too_large_is_rejected() {
        let brep = half_cylinder_brep(3.0, 4.0, 0.0);
        let edge = find_edge_between(&brep, Vec3::new(0.0, 3.0, 0.0), Vec3::new(0.0, 3.0, 4.0));
        // Radius reaching the cylinder axis (R - r <= 0 at r = 3.5).
        assert!(matches!(
            fillet_plane_cylinder_edge(&brep, edge, 3.5, Tol::STANDARD),
            Err(FilletError::RadiusTooLarge { .. })
        ));
    }
}
