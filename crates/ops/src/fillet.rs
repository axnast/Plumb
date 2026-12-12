//! Edge fillets on convex, planar-faced edges (Phase 6, first slice).
//!
//! A fillet replaces a straight convex edge shared by two planar faces with a
//! cylindrical face tangent to both. The material to remove is the corner
//! prism between the edge, the two tangent lines in the adjacent faces, and
//! the arc joining them; that prism is built directly as a B-rep (two planar
//! side faces in the adjacent face planes, two planar end caps, and one true
//! cylindrical face) to fix the exact fillet geometry. A direct arrangement
//! difference with that tool was tried first, but the tangent seams where
//! the cylinder meets the adjacent planes have no sign change for the
//! marching intersector to seed, and the coincident end-cap planes leave
//! sliver pieces that fail stitching, so the result is instead assembled
//! from exact face pieces (adjacent faces clipped at the tangent lines,
//! endpoint faces with the corner cut off along the arc, other faces
//! unchanged, plus the tool's cylindrical face) and stitched with the same
//! engine the chamfer uses.
//!
//! Limits of this slice: the edge must be straight, both adjacent faces
//! planar, exactly two faces must meet at the edge, the dihedral must be
//! convex, the tangent lines must lie inside both faces, and faces meeting
//! the edge endpoints must be perpendicular to the edge (as on a box or an
//! extruded prism); slanted endpoint faces would need corner patches and
//! are rejected as degenerate. Other faces are kept unchanged, so the
//! removal prism must not reach any face beyond the adjacent and endpoint
//! faces.

use std::fmt;

use plumb_geom::{Circle, Curve, CurveSamples, Cylinder, Line, Plane, Surface};
use plumb_math::{Tol, Vec2, Vec3};
use plumb_topo::{
    Brep, BrepBuilder, CurveGeom, EdgeId, FaceId, SurfaceGeom, ValidateError, VertexId, validate,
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
    /// The dihedral at the edge is not convex (interior angle >= 180 degrees
    /// or reflex).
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
            Self::NonConvex => write!(f, "fillet requires a convex edge"),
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

/// Build the corner-removal prism for one convex edge.
///
/// Vertices: `0=P_start, 1=T1_start, 2=T2_start, 3=P_end, 4=T1_end, 5=T2_end`
/// where `P` is on the edge line and `T1`/`T2` are the tangent points in the
/// two faces. Faces: two planar rectangles in the adjacent face planes, two
/// planar end caps, and the cylindrical fillet face (arc of radius `r` about
/// the centre line inside the material). Face orderings below assume the
/// caller ordered the faces so `(a1 x a2) . e < 0`, which holds for the box
/// pattern and every rigid rotation of it.
#[allow(clippy::too_many_arguments)]
fn removal_tool(
    start: Vec3,
    end: Vec3,
    axis: Vec3,
    first: &AdjacentFace,
    second: &AdjacentFace,
    centre_offset: Vec3,
    radius: f64,
    tol: Tol,
) -> Result<Brep, FilletError> {
    let n1 = first.normal;
    let n2 = second.normal;
    let centre_start = start + centre_offset;
    let centre_end = end + centre_offset;
    let t1_start = centre_start + n1 * radius;
    let t2_start = centre_start + n2 * radius;
    let t1_end = centre_end + n1 * radius;
    let t2_end = centre_end + n2 * radius;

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

    // Arc edges: circle in the plane perpendicular to the edge, from T1 to T2
    // along the minor arc facing the edge. The frame starts at the T1 radial
    // and turns toward the T2 radial, so T1 is at t=0 and T2 at t=arc.
    let arc = |builder: &mut BrepBuilder,
               centre: Vec3,
               from_v: VertexId,
               to_v: VertexId,
               from_p: Vec3,
               to_p: Vec3|
     -> Result<plumb_topo::EdgeId, FilletError> {
        let radial1 = n1;
        let radial2 = n2;
        let dot = radial1.dot(radial2).clamp(-1.0, 1.0);
        let side = (radial2 - radial1 * dot)
            .normalized()
            .ok_or(FilletError::DegenerateEdge)?;
        let circle = Circle {
            center: centre,
            u_axis: radial1,
            v_axis: side,
            radius,
        };
        let sweep = dot.acos();
        if (circle.eval(sweep) - to_p).length() > tol.len {
            return Err(FilletError::DegenerateEdge);
        }
        let _ = from_p;
        let curve = builder.add_curve(CurveGeom::Circle(circle));
        Ok(builder.add_edge(curve, from_v, to_v, 0.0, sweep, tol.len))
    };
    let arc_s = arc(&mut builder, centre_start, t1_s, t2_s, t1_start, t2_start)?;
    let arc_e = arc(&mut builder, centre_end, t1_e, t2_e, t1_end, t2_end)?;

    let mut face_ids = Vec::with_capacity(5);

    // Planar side face in the first adjacent face plane; outward is the
    // original face's outward normal.
    let surface1 = builder.add_surface(first.surface);
    let loop1 = builder.add_loop(&[
        (e_p_ax, true),
        (e_pt1_e, true),
        (e_t1_ax, false),
        (e_pt1_s, false),
    ]);
    face_ids.push(builder.add_face(surface1, first.same_sense, &[loop1], tol.len));

    // Planar side face in the second adjacent face plane.
    let surface2 = builder.add_surface(second.surface);
    let loop2 = builder.add_loop(&[
        (e_pt2_s, true),
        (e_t2_ax, true),
        (e_pt2_e, false),
        (e_p_ax, false),
    ]);
    face_ids.push(builder.add_face(surface2, second.same_sense, &[loop2], tol.len));

    // Cylindrical face. Its surface normal points radially out of the axis,
    // but the tool's outward normal on this face points toward the axis (the
    // tool is the material outside the fillet cylinder), hence reversed sense
    // in the tool; the difference boolean flips it back for the result.
    let cylinder = Cylinder::new(centre_start, axis, radius).ok_or(FilletError::DegenerateEdge)?;
    let cyl_surface = builder.add_surface(SurfaceGeom::Cylinder(cylinder));
    let cyl_loop = builder.add_loop(&[
        (e_t1_ax, true),
        (arc_e, true),
        (e_t2_ax, false),
        (arc_s, false),
    ]);
    face_ids.push(builder.add_face(cyl_surface, false, &[cyl_loop], tol.len));

    // End caps, perpendicular to the edge at its endpoints.
    let start_surface = builder.add_surface(SurfaceGeom::Plane(
        Plane::from_normal(start, -axis).ok_or(FilletError::DegenerateEdge)?,
    ));
    let start_loop = builder.add_loop(&[(e_pt1_s, true), (arc_s, true), (e_pt2_s, false)]);
    face_ids.push(builder.add_face(start_surface, true, &[start_loop], tol.len));

    let end_surface = builder.add_surface(SurfaceGeom::Plane(
        Plane::from_normal(end, axis).ok_or(FilletError::DegenerateEdge)?,
    ));
    let end_loop = builder.add_loop(&[(e_pt2_e, true), (arc_e, false), (e_pt1_e, false)]);
    face_ids.push(builder.add_face(end_surface, true, &[end_loop], tol.len));

    builder.add_shell(&face_ids, true);
    let tool = builder.finish().map_err(|_| FilletError::DegenerateEdge)?;
    validate(&tool).map_err(FilletError::InvalidResult)?;
    // A positive volume confirms every loop is outward as intended.
    let volume = plumb_topo::mass_properties(&tool)
        .map(|mass| mass.volume)
        .unwrap_or(0.0);
    if !(volume > 0.0) {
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

/// Cap on arc sample segments in assembled fillet faces.
const MAX_ARC_SEGMENTS: usize = 256;

/// Sample points along the fillet arc from `centre + n1*r` to
/// `centre + n2*r`, endpoints included. Segment count keeps the chord
/// sagitta at or below a quarter of the model tolerance.
fn arc_points(
    centre: Vec3,
    n1: Vec3,
    n2: Vec3,
    radius: f64,
    tol: Tol,
) -> Result<Vec<Vec3>, FilletError> {
    let dot = n1.dot(n2).clamp(-1.0, 1.0);
    let side = (n2 - n1 * dot)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    let sweep = dot.acos();
    let ratio = (tol.len / 4.0) / radius;
    let max_theta = if ratio >= 1.0 {
        std::f64::consts::PI
    } else {
        2.0 * (1.0 - ratio).acos()
    };
    let segments = ((sweep / max_theta).ceil() as usize).clamp(1, MAX_ARC_SEGMENTS);
    Ok((0..=segments)
        .map(|k| {
            let theta = sweep * k as f64 / segments as f64;
            centre + (n1 * theta.cos() + side * theta.sin()) * radius
        })
        .collect())
}

/// Cut the corner at `vertex` off an endpoint face outline: the tangent
/// points `t1`/`t2` lie on the outline, and the chain between them passing
/// through `vertex` is replaced by the arc points (`arc_t1_to_t2` given in
/// tangent order, endpoints included).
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

/// Fillet the convex straight `edge` of `brep` with the given `radius`.
///
/// The edge must be shared by exactly two planar faces whose dihedral is
/// convex, and both tangent points (at distance `r / tan(phi/2)` from the edge
/// along each face, `phi` the interior dihedral) must lie within the faces.
///
/// # Errors
///
/// Returns [`FilletError`] for invalid radius, dangling references,
/// non-planar or multi-loop adjacent faces, a non-straight edge, a
/// non-convex or degenerate dihedral, a radius reaching outside a face, or
/// when the boolean result fails validation.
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
    // checked before the count and straightness so curved-face edges (for
    // example a cylinder rim) report the face problem rather than the curve.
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
    if !(length > tol.len) {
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
    // material side of the other face's plane. A reflex edge reverses one
    // of these, and a flat edge makes one of them zero.
    let [first_face, second_face] = [&faces[0], &faces[1]];
    if first_face.inward.dot(second_face.normal) >= 0.0
        || second_face.inward.dot(first_face.normal) >= 0.0
    {
        return Err(FilletError::NonConvex);
    }

    // Centre line of the fillet cylinder: at distance r from both face planes
    // along the interior bisector, i.e. offset from the edge line by
    // -(n1+n2) * 2r / |n1+n2|^2 (its length is r / sin(phi/2) for interior
    // dihedral phi). Tangent points are then centre + n_i * r, each at
    // distance r / tan(phi/2) from the edge along its face.
    let normal_sum = first_face.normal + second_face.normal;
    let sum_length_squared = normal_sum.length_squared();
    if !(sum_length_squared > tol.ang) {
        return Err(FilletError::DegenerateEdge);
    }
    let centre_offset = normal_sum * (-2.0 * radius / sum_length_squared);
    let centre_start = start + centre_offset;
    let tangents: [(Vec3, Vec3, &AdjacentFace); 2] = [
        (
            centre_start + first_face.normal * radius,
            centre_start + axis * length + first_face.normal * radius,
            first_face,
        ),
        (
            centre_start + second_face.normal * radius,
            centre_start + axis * length + second_face.normal * radius,
            second_face,
        ),
    ];

    //Tangent extents: the tangent segments (at both axial ends on the face
    // boundary, and mid-edge strictly inside) must lie in their faces.
    for (t_start, t_end, face) in &tangents {
        let plane = face.surface.as_plane().expect("checked planar");
        let project = |point: Vec3| {
            let rel = point - plane.origin;
            Vec2::new(rel.dot(plane.u_axis), rel.dot(plane.v_axis))
        };
        let outline2d: Vec<Vec2> = face.outline.iter().map(|&p| project(p)).collect();
        let tangent_length = (*t_start - start).dot(face.inward);
        if !(tangent_length > tol.len) {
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

    // Order the faces so the tool's loop pattern (documented on
    // `removal_tool`) is outward.
    let (first, second) = if first_face.inward.cross(second_face.inward).dot(axis) > 0.0 {
        (second_face, first_face)
    } else {
        (first_face, second_face)
    };

    let tool = removal_tool(start, end, axis, first, second, centre_offset, radius, tol)?;

    // Assemble the result from face pieces and stitch them with the exact
    // tool's cylindrical surface. A direct arrangement difference was tried
    // first: the tangent seams where the cylinder meets the adjacent planes
    // have no sign change for the marching intersector to seed, and the
    // coincident end-cap planes leave sliver pieces that fail stitching
    // with overused edges. The pieces here are exact instead: adjacent
    // faces clipped at their tangent lines, endpoint faces (perpendicular
    // to the edge, as on a box or prism) with the corner cut off along the
    // arc, all other faces unchanged, plus the cylindrical fillet face.
    let centre_end = centre_start + axis * length;
    let t1_start = centre_start + first.normal * radius;
    let t2_start = centre_start + second.normal * radius;
    let t1_end = centre_end + first.normal * radius;
    let t2_end = centre_end + second.normal * radius;
    let arc_start = arc_points(centre_start, first.normal, second.normal, radius, tol)?;
    let arc_end = arc_points(centre_end, first.normal, second.normal, radius, tol)?;
    let cylinder_surface_id = tool
        .surfaces
        .iter()
        .position(|surface| matches!(surface, SurfaceGeom::Cylinder(_)))
        .ok_or(FilletError::DegenerateEdge)? as u32;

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
            let (adjacent, tangent_point) = if index == first.index {
                (first, t1_start)
            } else {
                (second, t2_start)
            };
            let far = clip_keep(&adjacent.outline, tangent_point, adjacent.inward);
            push_piece(&mut pieces, make_piece(far, Vec::new()));
        } else if at_start[index] || at_end[index] {
            if at_start[index] && at_end[index] {
                return Err(FilletError::DegenerateEdge);
            }
            let plane = surface.as_plane().ok_or(FilletError::DegenerateEdge)?;
            if plane.normal().dot(axis).abs() < 1.0 - tol.ang {
                // Slanted endpoint face: the corner patch where the fillet
                // meets it is beyond this slice.
                return Err(FilletError::DegenerateEdge);
            }
            let (vertex_point, t1_point, t2_point, arc) = if at_start[index] {
                (start, t1_start, t2_start, &arc_start)
            } else {
                (end, t1_end, t2_end, &arc_end)
            };
            let outline = loop_outline(brep, face.loops[0], tol)?;
            let cut = corner_cut_outline(&outline, vertex_point, t1_point, t2_point, arc, tol)?;
            push_piece(&mut pieces, make_piece(cut, holes));
        } else {
            let outline = loop_outline(brep, face.loops[0], tol)?;
            push_piece(&mut pieces, make_piece(outline, holes));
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
    let axial_segments = arc_start.len() - 1;
    let mut cylinder_verts: Vec<Vec3> = vec![t1_start];
    for k in 1..=axial_segments {
        cylinder_verts.push(t1_start.lerp(t1_end, k as f64 / axial_segments as f64));
    }
    cylinder_verts.extend(arc_end.iter().skip(1).copied());
    for k in (0..axial_segments).rev() {
        cylinder_verts.push(t2_start.lerp(t2_end, k as f64 / axial_segments as f64));
    }
    for point in arc_start
        .iter()
        .skip(1)
        .take(arc_start.len().saturating_sub(2))
        .rev()
    {
        cylinder_verts.push(*point);
    }
    // The vertex order above follows the tool's cylinder loop (outward
    // toward the axis); the result face's outward is radially away from the
    // axis, so reverse it to run counter-clockwise from outside.
    cylinder_verts.reverse();
    let mid_radial = (first.normal + second.normal)
        .normalized()
        .ok_or(FilletError::DegenerateEdge)?;
    if let Some(mut polygon) = Polygon::new(cylinder_verts, mid_radial) {
        polygon.surface = Some((1, plumb_topo::SurfaceId(cylinder_surface_id)));
        polygon.same_sense = Some(true);
        pieces.push(polygon);
    } else {
        return Err(FilletError::DegenerateEdge);
    }

    let result = stitch(pieces, tol, &[brep, &tool]).map_err(map_boolean)?;
    validate(&result).map_err(FilletError::InvalidResult)?;
    Ok(result)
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

    #[test]
    fn concave_edge_is_rejected_as_non_convex() {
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
        let edge = find_edge(&brep, 1.0, 1.0);
        assert!(matches!(
            fillet_edge(&brep, edge, 0.2, Tol::STANDARD),
            Err(FilletError::NonConvex)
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

    #[test]
    fn non_planar_adjacent_face_is_rejected() {
        let brep = plumb_topo::cylinder_brep(1.0, 2.0).expect("cylinder");
        // A rim edge: adjacent faces are the cylindrical lateral face and a
        // planar cap; the curved edge itself is not straight either, but the
        // curved face is reported first.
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
}
