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
//!
//! A second configuration is supported: a full circular rim edge between
//! one planar cap and one cylindrical or conical face whose axis is
//! perpendicular to the cap plane and passes through the circle centre
//! (the rim of a `cylinder_brep`, of a `cone_brep` frustum, of a revolved
//! tube, hitting either an external rim or the mouth of a bore). The
//! chamfer surface is the cone frustum between the tangent circles where
//! the chamfer plane through the cross-section meets the two faces
//! (`dist` along the cap and along the lateral face — along the cone
//! generatrix for a conical face), assembled exactly like the rim
//! fillet: the result B-rep is rebuilt with `BrepBuilder`, the cap and
//! lateral loops are retargeted to their tangent circles (seam edges
//! re-targeted to the tangent vertices) and a cone face is inserted
//! between them. Both convex rim signs (external rim and bore rim)
//! *remove* material: a chamfer always cuts the corner, so the reflex
//! (added-material) shoulder case is rejected as
//! [`ChamferError::NonConvex`]. Every other rim shape keeps the straight
//! path's errors (in particular a non-perpendicular/non-coaxial
//! cylinder- or cone-plane rim still reports
//! [`ChamferError::NonPlanarFace`]).

use std::fmt;

use plumb_geom::{Circle, Cone, Curve, CurveSamples, Cylinder, Line, Plane, Surface};
use plumb_math::{Tol, Vec2, Vec3};
use plumb_topo::{
    Brep, BrepBuilder, CurveGeom, EdgeId, FaceId, SurfaceGeom, SurfaceId, ValidateError, VertexId,
    validate,
};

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
    /// A rim-chamfer distance reaches outside an adjacent face (the cap
    /// tangent circle would pass the axis or another boundary loop, or a
    /// seam extent along a face is not longer than the distance).
    RadiusTooLarge {
        distance: f64,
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
            Self::RadiusTooLarge { distance } => {
                write!(
                    f,
                    "chamfer distance {distance} reaches outside an adjacent face"
                )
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

/// Which adjacent face a seam edge incident to the rim vertex belongs to:
/// its rim endpoint moves to that face's tangent circle.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RimSub {
    Cap,
    Lat,
}

/// Chamfer a full circular rim edge between one planar cap and one
/// cylindrical or conical face (axis perpendicular to the cap plane
/// through the circle centre) with a cone frustum. The result is
/// assembled exactly, by rebuilding the B-rep with the cap clipped to
/// its tangent circle, the lateral face clipped to its tangent circle,
/// and a cone patch between them; the closed edge needs no endpoint
/// caps. All other faces, loops and surfaces are cloned unchanged.
///
/// `dist1`/`dist2` follow the straight path's convention: distance
/// along the first adjacent face (in face order) is `dist1`, along the
/// second is `dist2`; here those faces are the cap and the lateral
/// face in some order, resolved below.
///
/// Cross-section signs, in the (radial, axial-outward) plane at the rim
/// seam point: the cap face's inward direction is `ic` times the radial
/// (`ic = ±1`), and the lateral face's inward direction is the unit
/// generatrix direction into that face (the axial direction for a
/// cylinder, the cone generatrix for a cone). The cap tangent point is
/// at distance `d_cap` along the cap from the rim and the lateral
/// tangent point at distance `d_lat` along the generatrix, so for a
/// cone the lateral tangent circle's radius changes by
/// `d_lat * (generatrix . radial)` and its centre shifts axially by
/// `d_lat * (generatrix . a_out)`. Only the convex signs (both step
/// products negative, as in the fillet rim) are accepted: the external
/// rim (`ic = -1`) and the bore rim (`ic = +1`) both have the chamfer
/// triangle removed, with the cone apex on opposite sides of the cap;
/// the reflex shoulder signs are an addition case and are rejected as
/// [`ChamferError::NonConvex`]. Trims that fall outside the supported
/// topology (a third face at the seam vertex, a non-linear seam, a cap
/// whose other boundary is not a concentric circle when it has no seam
/// in the rim loop) are [`ChamferError::DegenerateEdge`]; rim shapes
/// outside the stated configuration are reported by the caller as the
/// straight path reported them.
fn chamfer_rim_edge(
    brep: &Brep,
    edge: EdgeId,
    dist1: f64,
    dist2: f64,
    tol: Tol,
    adjacent: &[usize],
    circle: Circle,
) -> Result<Brep, ChamferError> {
    let edge_ref = *brep.edge(edge).ok_or(ChamferError::DanglingReference)?;
    let scope_fail = |lat_index: usize| ChamferError::NonPlanarFace {
        face: FaceId(lat_index as u32),
    };

    let mut cap_index: Option<usize> = None;
    let mut lat_index: Option<usize> = None;
    for &index in adjacent {
        let face = &brep.faces[index];
        let surface = brep
            .surface(face.surface)
            .ok_or(ChamferError::DanglingReference)?;
        match surface {
            SurfaceGeom::Plane(_) => cap_index = Some(index),
            SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_) => lat_index = Some(index),
            _ => return Err(scope_fail(index)),
        }
    }
    let (cap_index, lat_index) = match (cap_index, lat_index) {
        (Some(cap), Some(lat)) => (cap, lat),
        _ => return Err(ChamferError::DegenerateEdge),
    };
    // Straight-path convention: dist1 along the first adjacent face in
    // face order, dist2 along the second (`adjacent` is in face order).
    let (d_cap, d_lat) = if adjacent.first() == Some(&cap_index) {
        (dist1, dist2)
    } else {
        (dist2, dist1)
    };
    let cap_face = &brep.faces[cap_index];
    let lat_face = &brep.faces[lat_index];
    let plane = brep
        .surface(cap_face.surface)
        .and_then(SurfaceGeom::as_plane)
        .copied()
        .ok_or(ChamferError::DegenerateEdge)?;
    let lat_geom = match brep.surface(lat_face.surface) {
        Some(geom @ (SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_))) => *geom,
        _ => return Err(ChamferError::DegenerateEdge),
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
                        .ok_or(ChamferError::DanglingReference)?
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
        .ok_or(ChamferError::DanglingReference)?
        .point;
    let seam_radial = rim_point - circle.center;
    if (seam_radial.length() - rim_radius).abs() > tol.len * 4.0 {
        return Err(scope_fail(lat_index));
    }
    let e_r_seam = seam_radial
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;

    // Outward normals and in-face directions at the seam point, exactly
    // as in the fillet rim (loops run CCW seen from outside).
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
    let lat_surf_normal = lat_geom
        .normal(lat_uv)
        .ok_or(ChamferError::DegenerateEdge)?;
    let lat_out = if lat_face.same_sense {
        lat_surf_normal
    } else {
        -lat_surf_normal
    };
    let rim_sense = |face_index: usize| -> Result<bool, ChamferError> {
        let face = &brep.faces[face_index];
        let mut found: Option<bool> = None;
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
                if coedge.edge == edge {
                    if found.is_some() {
                        return Err(ChamferError::DegenerateEdge);
                    }
                    found = Some(coedge.sense);
                }
            }
        }
        found.ok_or(ChamferError::DegenerateEdge)
    };
    let cap_sense = rim_sense(cap_index)?;
    let lat_sense = rim_sense(lat_index)?;
    let tangent_dir = circle
        .derivative(edge_ref.t0)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let inward_cap = cap_out
        .cross(if cap_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let inward_lat = lat_out
        .cross(if lat_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let step_cap = inward_cap.dot(lat_out);
    let step_lat = inward_lat.dot(cap_out);
    if step_cap.abs() <= tol.ang || step_lat.abs() <= tol.ang {
        return Err(ChamferError::DegenerateEdge);
    }
    // Both products negative is the convex rim (external and bore
    // alike): the fillet's reflex signs (both positive) would *add*
    // the corner triangle, which a chamfer never does, and mixed signs
    // are neither. Both are reported as non-convex here.
    if !(step_cap < 0.0 && step_lat < 0.0) {
        return Err(ChamferError::NonConvex);
    }
    let ic_dot = inward_cap.dot(e_r_seam);
    // The cap inward direction is purely radial; the lateral inward
    // direction (the generatrix) lies in the meridian plane, so it has
    // no component along the rim tangent. (For a cylinder it is purely
    // axial; for a cone it also has a radial component.)
    let meridian_tol = 1e-6; // numeric-const: meridian-plane tolerance
    if ic_dot.abs() < 0.5 || inward_lat.dot(tangent_dir).abs() > meridian_tol {
        return Err(ChamferError::DegenerateEdge);
    }

    // Tangent circles: `d_cap` along the cap from the rim, `d_lat`
    // along the lateral generatrix from the rim.
    let cap_tangent_point = rim_point + inward_cap * d_cap;
    let lat_tangent_point = rim_point + inward_lat * d_lat;
    let cap_tangent_radius = (cap_tangent_point - circle.center).dot(e_r_seam);
    if cap_tangent_radius <= tol.len {
        return Err(ChamferError::RadiusTooLarge { distance: d_cap });
    }
    let lat_tangent_radius = (lat_tangent_point - circle.center).dot(e_r_seam);
    if lat_tangent_radius <= tol.len {
        return Err(ChamferError::RadiusTooLarge { distance: d_lat });
    }
    let lat_centre = circle.center + a_out * (lat_tangent_point - circle.center).dot(a_out);

    // Seam edges incident to the rim vertex, by owning face. Their rim
    // endpoint moves to the owning face's tangent vertex; any other
    // incident edge (a third face, a doubly-incident closed edge) is
    // outside this assembly.
    let mut edge_owners: std::collections::BTreeMap<EdgeId, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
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
            return Err(ChamferError::DegenerateEdge);
        };
        if orig.v0 == rim_vertex && orig.v1 == rim_vertex {
            return Err(ChamferError::DegenerateEdge);
        }
        if !matches!(brep.curve(orig.curve), Some(CurveGeom::Line(_))) {
            return Err(ChamferError::DegenerateEdge);
        }
        let other = if orig.v0 == rim_vertex {
            orig.v1
        } else {
            orig.v0
        };
        let other_point = brep
            .vertex(other)
            .ok_or(ChamferError::DanglingReference)?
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
        if extent.partial_cmp(&(d_cap + tol.len)) != Some(std::cmp::Ordering::Greater) {
            return Err(ChamferError::RadiusTooLarge { distance: d_cap });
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
            .ok_or(ChamferError::DegenerateEdge)?;
        let mut lo = 0.0f64;
        let mut hi = f64::INFINITY;
        for &loop_id in &cap_face.loops {
            if loop_id == rim_loop {
                continue;
            }
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            let mut other_radius: Option<f64> = None;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
                let curve = brep
                    .curve(
                        brep.edge(coedge.edge)
                            .ok_or(ChamferError::DanglingReference)?
                            .curve,
                    )
                    .ok_or(ChamferError::DanglingReference)?;
                match curve {
                    CurveGeom::Circle(other)
                        if (other.center - circle.center).length() <= tol.len * 4.0 =>
                    {
                        other_radius = Some(other.radius);
                    }
                    _ => return Err(ChamferError::DegenerateEdge),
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
            return Err(ChamferError::RadiusTooLarge { distance: d_cap });
        }
    }
    match lat_seam_extent {
        Some(extent) if extent > d_lat + tol.len => {}
        Some(_) => return Err(ChamferError::RadiusTooLarge { distance: d_lat }),
        None => return Err(ChamferError::DegenerateEdge),
    }

    // Both adjacent faces must live in one shell (the cone joins it).
    let shell_index = brep
        .shells
        .iter()
        .position(|shell| {
            shell.faces.contains(&FaceId(cap_index as u32))
                && shell.faces.contains(&FaceId(lat_index as u32))
        })
        .ok_or(ChamferError::DegenerateEdge)?;

    // Rebuild all faces with substituted edges. Vertices other than the
    // rim vertex clone by identity; the rim vertex splits into the two
    // tangent vertices.
    let slant = cap_tangent_point.distance(lat_tangent_point);
    if slant.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(ChamferError::DegenerateEdge);
    }

    // The patch through both tangent circles, as in `cone_brep`: the
    // axis runs from the small circle toward the large one (v, the
    // slant distance from the apex, grows with the radius), and the
    // apex is where the generatrix line through the two tangent points
    // in the meridian plane meets the common axis, on the far side of
    // the small circle. Between the external rim (small = cap circle)
    // and the bore rim (small = lateral circle) the apex and hence the
    // axis direction flip. When the two tangent circles have the same
    // radius the generatrix is parallel to the axis and the patch is a
    // cylinder instead (no finite apex).
    let patch_geom = if (cap_tangent_radius - lat_tangent_radius).abs() <= tol.len * 4.0 {
        let cylinder = Cylinder::new(circle.center, a_out, cap_tangent_radius)
            .ok_or(ChamferError::DegenerateEdge)?;
        SurfaceGeom::Cylinder(cylinder)
    } else {
        let (small_point, small_centre, large_point) = if cap_tangent_radius < lat_tangent_radius {
            (cap_tangent_point, circle.center, lat_tangent_point)
        } else {
            (lat_tangent_point, lat_centre, cap_tangent_point)
        };
        let small_radius = cap_tangent_radius.min(lat_tangent_radius);
        let large_radius = cap_tangent_radius.max(lat_tangent_radius);
        let generatrix = (large_point - small_point) / slant;
        // In the meridian plane the generatrix meets the axis (radius
        // zero) at a fraction `-small/(large-small)` of the way from
        // the small tangent point toward the large one.
        let v_small = small_radius * slant / (large_radius - small_radius);
        let apex = small_point - generatrix * v_small;
        let cone_axis = (small_centre - apex)
            .normalized()
            .ok_or(ChamferError::DegenerateEdge)?;
        // The apex must lie on the common axis line through the rim centre.
        let apex_off_axis = (apex - circle.center) - a_out * (apex - circle.center).dot(a_out);
        if apex_off_axis.length() > tol.len * 4.0 {
            return Err(ChamferError::DegenerateEdge);
        }
        let axial_small = (v_small * v_small - small_radius * small_radius)
            .max(0.0)
            .sqrt();
        let half_angle = axial_small.atan2(small_radius);
        let cone = Cone::new(apex, cone_axis, half_angle).ok_or(ChamferError::DegenerateEdge)?;
        SurfaceGeom::Cone(cone)
    };
    // Both tangent points (and the generatrix midpoint) must lie on
    // the patch exactly.
    let mid_point = (cap_tangent_point + lat_tangent_point) * 0.5;
    for point in [cap_tangent_point, mid_point, lat_tangent_point] {
        if patch_geom.closest_point(point).1 > tol.len * 4.0 {
            return Err(ChamferError::DegenerateEdge);
        }
    }
    // The chamfer face's outward normal tilts toward both exterior
    // sides; weighted by the opposite leg (the normal to the
    // generatrix in the cross-section).
    let desired_outward = (cap_out * d_lat + lat_out * d_cap)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let mid_uv = patch_geom
        .invert(mid_point)
        .unwrap_or_else(|| patch_geom.closest_point(mid_point).0);
    let patch_surf_normal = patch_geom
        .normal(mid_uv)
        .ok_or(ChamferError::DegenerateEdge)?;
    let patch_same_sense = patch_surf_normal.dot(desired_outward) > 0.0;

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
    let meridian_curve_id = builder.add_curve(CurveGeom::Line(
        Line::new(cap_tangent_point, lat_tangent_point - cap_tangent_point)
            .ok_or(ChamferError::DegenerateEdge)?,
    ));
    let meridian_edge = builder.add_edge(
        meridian_curve_id,
        cap_vertex,
        lat_vertex,
        0.0,
        slant,
        tol.len,
    );
    let patch_surface = builder.add_surface(patch_geom);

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
                    .ok_or(ChamferError::DanglingReference)?;
                let mapped = builder.add_surface(geometry);
                surface_map.insert(face.surface, mapped);
                mapped
            }
        };
        let mut loop_ids: Vec<plumb_topo::LoopId> = Vec::with_capacity(face.loops.len());
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            let mut uses: Vec<(EdgeId, bool)> = Vec::with_capacity(loop_.coedges.len());
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
                let new_edge = if coedge.edge == edge {
                    if face_index == cap_index {
                        cap_tangent_edge
                    } else if face_index == lat_index {
                        lat_tangent_edge
                    } else {
                        return Err(ChamferError::DegenerateEdge);
                    }
                } else if let Some(&mapped) = edge_map.get(&coedge.edge) {
                    mapped
                } else {
                    let orig = *brep
                        .edge(coedge.edge)
                        .ok_or(ChamferError::DanglingReference)?;
                    let curve_geom = *brep
                        .curve(orig.curve)
                        .ok_or(ChamferError::DanglingReference)?;
                    let sub = seam_sub.get(&coedge.edge).copied();
                    let endpoint =
                        |builder: &mut BrepBuilder,
                         vertex_map: &mut std::collections::BTreeMap<VertexId, VertexId>,
                         old: VertexId|
                         -> Result<VertexId, ChamferError> {
                            if old == rim_vertex {
                                return Ok(match sub {
                                    Some(RimSub::Cap) => cap_vertex,
                                    Some(RimSub::Lat) => lat_vertex,
                                    None => return Err(ChamferError::DegenerateEdge),
                                });
                            }
                            Ok(match vertex_map.get(&old) {
                                Some(&mapped) => mapped,
                                None => {
                                    let point = brep
                                        .vertex(old)
                                        .ok_or(ChamferError::DanglingReference)?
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
                            return Err(ChamferError::DegenerateEdge);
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
                            return Err(ChamferError::DegenerateEdge);
                        }
                    }
                    if (t1 - t0).partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
                        return Err(ChamferError::DegenerateEdge);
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

    // Cone loop, like `cone_brep`'s lateral loop: the two tangent
    // circles (traversed against the adjacent faces' senses, so the
    // shared edges run oppositely in the two faces) joined by the
    // meridian seam edge in both directions.
    let patch_loop = builder.add_loop(&[
        (cap_tangent_edge, !cap_sense),
        (meridian_edge, true),
        (lat_tangent_edge, !lat_sense),
        (meridian_edge, false),
    ]);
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
    let result = builder.finish().map_err(|_| ChamferError::DegenerateEdge)?;
    validate(&result).map_err(ChamferError::InvalidResult)?;
    Ok(result)
}

/// Chamfer `edge` of a convex planar solid by `dist1` along one adjacent face
/// and `dist2` along the other (the adjacent faces in face order).
///
/// A full circular rim edge between one planar cap and one cylindrical
/// or conical face whose axis is perpendicular to the cap plane through
/// the circle centre is chamfered instead with a cone frustum (see the
/// module docs); the distance rules above then apply in cross-section
/// (along the cone generatrix on a conical face), with the reflex
/// (addition) rim rejected as non-convex.
///
/// # Errors
///
/// Returns [`ChamferError`] for invalid distances, dangling references,
/// non-planar faces, multi-loop faces, non-convex solids, a rim
/// distance reaching outside a face, or when the result fails
/// validation.
/// Distance from `point` to segment `a`-`b` (local copy of the fillet
/// helper; kept local so the arc assembly mirrors `fillet_arc_edge`).
fn chamfer_point_segment_distance(point: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let len2 = ab.length_squared();
    if len2 == 0.0 {
        return point.distance(a);
    }
    let t = ((point - a).dot(ab) / len2).clamp(0.0, 1.0);
    point.distance(a + ab * t)
}

/// Chamfer a partial circular arc edge between one planar cap and one
/// cylindrical or conical face (the arc analogue of
/// [`chamfer_edge`]'s full-rim path): the patch is the cone/cylinder
/// sector between the two tangent arcs, trimmed by the meridian
/// planes at the arc ends. Both endpoint faces must be planar
/// meridian planes (containing the lateral axis and the end radius);
/// every other endpoint configuration is `DegenerateEdge`. Convex
/// only, exactly like the full rim.
pub fn chamfer_arc_edge(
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
    let edge_ref = *brep.edge(edge).ok_or(ChamferError::DanglingReference)?;
    let circle = match brep.curve(edge_ref.curve).copied() {
        Some(CurveGeom::Circle(circle)) => circle,
        _ => return Err(ChamferError::DegenerateEdge),
    };
    let mut adjacent: Vec<usize> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
                if coedge.edge == edge && !adjacent.contains(&index) {
                    adjacent.push(index);
                }
            }
        }
    }
    if adjacent.len() != 2 {
        return Err(ChamferError::DegenerateEdge);
    }
    let mut cap_index: Option<usize> = None;
    let mut lat_index: Option<usize> = None;
    for &index in &adjacent {
        match brep.surface(brep.faces[index].surface) {
            Some(SurfaceGeom::Plane(_)) => cap_index = Some(index),
            Some(SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_)) => lat_index = Some(index),
            _ => {
                return Err(ChamferError::NonPlanarFace {
                    face: FaceId(index as u32),
                });
            }
        }
    }
    let (cap_index, lat_index) = match (cap_index, lat_index) {
        (Some(cap), Some(lat)) => (cap, lat),
        _ => return Err(ChamferError::DegenerateEdge),
    };
    let (d_cap, d_lat) = if adjacent.first() == Some(&cap_index) {
        (dist1, dist2)
    } else {
        (dist2, dist1)
    };
    let scope_fail = |lat_index: usize| ChamferError::NonPlanarFace {
        face: FaceId(lat_index as u32),
    };
    let cap_face = &brep.faces[cap_index];
    let lat_face = &brep.faces[lat_index];
    let plane = brep
        .surface(cap_face.surface)
        .and_then(SurfaceGeom::as_plane)
        .copied()
        .ok_or(ChamferError::DegenerateEdge)?;
    let lat_geom = match brep.surface(lat_face.surface) {
        Some(geom @ (SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_))) => *geom,
        _ => return Err(ChamferError::DegenerateEdge),
    };
    let (lat_axis, lat_origin) = match lat_geom {
        SurfaceGeom::Cylinder(cylinder) => (cylinder.axis, cylinder.origin),
        SurfaceGeom::Cone(cone) => (cone.axis, cone.apex),
        _ => unreachable!("checked above"),
    };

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
        return Err(ChamferError::DegenerateEdge);
    }
    let end_points = [
        brep.vertex(edge_ref.v0)
            .ok_or(ChamferError::DanglingReference)?
            .point,
        brep.vertex(edge_ref.v1)
            .ok_or(ChamferError::DanglingReference)?
            .point,
    ];
    if (circle.eval(edge_ref.t0) - end_points[0]).length() > tol.len * 4.0
        || (circle.eval(edge_ref.t1) - end_points[1]).length() > tol.len * 4.0
    {
        return Err(ChamferError::DegenerateEdge);
    }
    let cone_on_rim = |cone: &Cone, point: Vec3| {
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
        radials.push(radial.normalized().ok_or(ChamferError::DegenerateEdge)?);
    }
    let e_r = [radials[0], radials[1]];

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
    let lat_surf_normal = lat_geom
        .normal(lat_uv)
        .ok_or(ChamferError::DegenerateEdge)?;
    let lat_out = if lat_face.same_sense {
        lat_surf_normal
    } else {
        -lat_surf_normal
    };
    let rim_sense = |face_index: usize| -> Result<bool, ChamferError> {
        let face = &brep.faces[face_index];
        let mut found: Option<bool> = None;
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
                if coedge.edge == edge {
                    if found.is_some() {
                        return Err(ChamferError::DegenerateEdge);
                    }
                    found = Some(coedge.sense);
                }
            }
        }
        found.ok_or(ChamferError::DegenerateEdge)
    };
    let cap_sense = rim_sense(cap_index)?;
    let lat_sense = rim_sense(lat_index)?;
    let tangent_dir = circle
        .derivative(edge_ref.t0)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let inward_cap = cap_out
        .cross(if cap_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let inward_lat = lat_out
        .cross(if lat_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let step_cap = inward_cap.dot(lat_out);
    let step_lat = inward_lat.dot(cap_out);
    if step_cap.abs() <= tol.ang || step_lat.abs() <= tol.ang {
        return Err(ChamferError::DegenerateEdge);
    }
    if !(step_cap < 0.0 && step_lat < 0.0) {
        return Err(ChamferError::NonConvex);
    }
    let ic_dot = inward_cap.dot(e_r[0]);
    let meridian_tol = 1e-6; // numeric-const: meridian-plane tolerance
    if ic_dot.abs() < 0.5 || inward_lat.dot(tangent_dir).abs() > meridian_tol {
        return Err(ChamferError::DegenerateEdge);
    }

    // Tangent points at the start end (meridian cross-section, as in
    // the full rim); the far end follows by rotational symmetry.
    let cap_tangent_point0 = end_points[0] + inward_cap * d_cap;
    let lat_tangent_point0 = end_points[0] + inward_lat * d_lat;
    let cap_tangent_radius = (cap_tangent_point0 - circle.center).dot(e_r[0]);
    if cap_tangent_radius.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(ChamferError::RadiusTooLarge { distance: d_cap });
    }
    let lat_tangent_radius = (lat_tangent_point0 - circle.center).dot(e_r[0]);
    if lat_tangent_radius.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(ChamferError::RadiusTooLarge { distance: d_lat });
    }
    let lat_centre = circle.center + a_out * (lat_tangent_point0 - circle.center).dot(a_out);
    let cap_pts = [
        cap_tangent_point0,
        circle.center + e_r[1] * cap_tangent_radius,
    ];
    let lat_pts = [lat_tangent_point0, lat_centre + e_r[1] * lat_tangent_radius];
    let cap_tangent_distance = (cap_pts[0] - end_points[0]).dot(inward_cap);
    let lat_tangent_distance = (lat_pts[0] - end_points[0]).dot(inward_lat);
    if cap_tangent_distance.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(ChamferError::RadiusTooLarge { distance: d_cap });
    }
    if lat_tangent_distance.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(ChamferError::RadiusTooLarge { distance: d_lat });
    }

    // Endpoint faces: exactly one other face at each arc end, planar
    // and meridian (contains the axis direction and the end radius).
    let mut edge_owners: std::collections::BTreeMap<EdgeId, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            for &coedge_id in &loop_.coedges {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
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
            .ok_or(ChamferError::DegenerateEdge)?;
        let mut candidates: Vec<usize> = Vec::new();
        for (face_index, face) in brep.faces.iter().enumerate() {
            if face_index == cap_index || face_index == lat_index {
                continue;
            }
            let mut incident = false;
            for &loop_id in &face.loops {
                let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
                for &coedge_id in &loop_.coedges {
                    let coedge = brep
                        .coedge(coedge_id)
                        .ok_or(ChamferError::DanglingReference)?;
                    let incident_edge = brep
                        .edge(coedge.edge)
                        .ok_or(ChamferError::DanglingReference)?;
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
            return Err(ChamferError::DegenerateEdge);
        }
        let endpoint_face = candidates[0];
        let endpoint_surface = brep
            .surface(brep.faces[endpoint_face].surface)
            .copied()
            .ok_or(ChamferError::DanglingReference)?;
        let endpoint_plane = endpoint_surface
            .as_plane()
            .copied()
            .ok_or(ChamferError::DegenerateEdge)?;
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
            return Err(ChamferError::DegenerateEdge);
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
                return Err(ChamferError::DegenerateEdge);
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
                return Err(ChamferError::DegenerateEdge);
            };
            if !matches!(brep.curve(orig.curve), Some(CurveGeom::Line(_))) {
                return Err(ChamferError::DegenerateEdge);
            }
            let tangent_pt = match sub {
                RimSub::Cap => cap_pts[end_idx],
                RimSub::Lat => lat_pts[end_idx],
            };
            let other = if orig.v0 == vertex { orig.v1 } else { orig.v0 };
            let other_point = brep
                .vertex(other)
                .ok_or(ChamferError::DanglingReference)?
                .point;
            if chamfer_point_segment_distance(tangent_pt, end_points[end_idx], other_point)
                > tol.len * 4.0
            {
                return Err(ChamferError::DegenerateEdge);
            }
            let to_tangent = tangent_pt - end_points[end_idx];
            let to_tangent_len = to_tangent.length();
            let dir = to_tangent
                .normalized()
                .ok_or(ChamferError::DegenerateEdge)?;
            let extent = (other_point - end_points[end_idx]).dot(dir);
            if extent.partial_cmp(&(to_tangent_len + tol.len)) != Some(std::cmp::Ordering::Greater)
            {
                return Err(ChamferError::RadiusTooLarge {
                    distance: match sub {
                        RimSub::Cap => d_cap,
                        RimSub::Lat => d_lat,
                    },
                });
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
        .ok_or(ChamferError::DegenerateEdge)?;

    // Patch surface through both tangent circles, as in the full rim.
    let slant = cap_tangent_point0.distance(lat_tangent_point0);
    if slant.partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
        return Err(ChamferError::DegenerateEdge);
    }
    let patch_geom = if (cap_tangent_radius - lat_tangent_radius).abs() <= tol.len * 4.0 {
        let cylinder = Cylinder::new(circle.center, a_out, cap_tangent_radius)
            .ok_or(ChamferError::DegenerateEdge)?;
        SurfaceGeom::Cylinder(cylinder)
    } else {
        let (small_point, small_centre, large_point) = if cap_tangent_radius < lat_tangent_radius {
            (cap_tangent_point0, circle.center, lat_tangent_point0)
        } else {
            (lat_tangent_point0, lat_centre, cap_tangent_point0)
        };
        let small_radius = cap_tangent_radius.min(lat_tangent_radius);
        let large_radius = cap_tangent_radius.max(lat_tangent_radius);
        let generatrix = (large_point - small_point) / slant;
        let v_small = small_radius * slant / (large_radius - small_radius);
        let apex = small_point - generatrix * v_small;
        let cone_axis = (small_centre - apex)
            .normalized()
            .ok_or(ChamferError::DegenerateEdge)?;
        let apex_off_axis = (apex - circle.center) - a_out * (apex - circle.center).dot(a_out);
        if apex_off_axis.length() > tol.len * 4.0 {
            return Err(ChamferError::DegenerateEdge);
        }
        let axial_small = (v_small * v_small - small_radius * small_radius)
            .max(0.0)
            .sqrt();
        let half_angle = axial_small.atan2(small_radius);
        let cone = Cone::new(apex, cone_axis, half_angle).ok_or(ChamferError::DegenerateEdge)?;
        SurfaceGeom::Cone(cone)
    };
    let mid_point = (cap_tangent_point0 + lat_tangent_point0) * 0.5;
    for point in [cap_tangent_point0, mid_point, lat_tangent_point0] {
        if patch_geom.closest_point(point).1 > tol.len * 4.0 {
            return Err(ChamferError::DegenerateEdge);
        }
    }
    let desired_outward = (cap_out * d_lat + lat_out * d_cap)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let mid_uv = patch_geom
        .invert(mid_point)
        .unwrap_or_else(|| patch_geom.closest_point(mid_point).0);
    let patch_surf_normal = patch_geom
        .normal(mid_uv)
        .ok_or(ChamferError::DegenerateEdge)?;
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
    let meridian_edge =
        |builder: &mut BrepBuilder, end_idx: usize| -> Result<EdgeId, ChamferError> {
            let curve_id = builder.add_curve(CurveGeom::Line(
                Line::new(cap_pts[end_idx], lat_pts[end_idx] - cap_pts[end_idx])
                    .ok_or(ChamferError::DegenerateEdge)?,
            ));
            Ok(builder.add_edge(
                curve_id,
                cap_vertices[end_idx],
                lat_vertices[end_idx],
                0.0,
                slant,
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
                    .ok_or(ChamferError::DanglingReference)?;
                let mapped = builder.add_surface(geometry);
                surface_map.insert(face.surface, mapped);
                mapped
            }
        };
        let mut loop_ids: Vec<plumb_topo::LoopId> = Vec::with_capacity(face.loops.len());
        for &loop_id in &face.loops {
            let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
            let mut uses: Vec<(EdgeId, bool)> = Vec::with_capacity(loop_.coedges.len() + 2);
            for (coedge_pos, &coedge_id) in loop_.coedges.iter().enumerate() {
                let coedge = brep
                    .coedge(coedge_id)
                    .ok_or(ChamferError::DanglingReference)?;
                let new_edge = if coedge.edge == edge {
                    if face_index == cap_index {
                        cap_arc_edge
                    } else if face_index == lat_index {
                        lat_arc_edge
                    } else {
                        return Err(ChamferError::DegenerateEdge);
                    }
                } else if let Some(&mapped) = edge_map.get(&coedge.edge) {
                    mapped
                } else {
                    let orig = *brep
                        .edge(coedge.edge)
                        .ok_or(ChamferError::DanglingReference)?;
                    let curve_geom = *brep
                        .curve(orig.curve)
                        .ok_or(ChamferError::DanglingReference)?;
                    let endpoint =
                        |builder: &mut BrepBuilder,
                         vertex_map: &mut std::collections::BTreeMap<VertexId, VertexId>,
                         old: VertexId,
                         this_edge: EdgeId|
                         -> Result<VertexId, ChamferError> {
                            if old == arc_ends[0] || old == arc_ends[1] {
                                let sub = sub_map
                                    .get(&(this_edge.0, old.0))
                                    .copied()
                                    .ok_or(ChamferError::DegenerateEdge)?;
                                return tangent_vertex_for(old, sub)
                                    .ok_or(ChamferError::DegenerateEdge);
                            }
                            Ok(match vertex_map.get(&old) {
                                Some(&mapped) => mapped,
                                None => {
                                    let point = brep
                                        .vertex(old)
                                        .ok_or(ChamferError::DanglingReference)?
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
                            .ok_or(ChamferError::DegenerateEdge)?;
                        let point =
                            tangent_point_for(orig.v0, sub).ok_or(ChamferError::DegenerateEdge)?;
                        t0 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t0).distance(point) > tol.len * 4.0 {
                            return Err(ChamferError::DegenerateEdge);
                        }
                    }
                    if orig.v1 == arc_ends[0] || orig.v1 == arc_ends[1] {
                        let sub = sub_map
                            .get(&(coedge.edge.0, orig.v1.0))
                            .copied()
                            .ok_or(ChamferError::DegenerateEdge)?;
                        let point =
                            tangent_point_for(orig.v1, sub).ok_or(ChamferError::DegenerateEdge)?;
                        t1 = curve_geom.closest_point(point).0;
                        if curve_geom.eval(t1).distance(point) > tol.len * 4.0 {
                            return Err(ChamferError::DegenerateEdge);
                        }
                    }
                    if (t1 - t0).partial_cmp(&(tol.len)) != Some(std::cmp::Ordering::Greater) {
                        return Err(ChamferError::DegenerateEdge);
                    }
                    let curve_id = builder.add_curve(curve_geom);
                    let mapped = builder.add_edge(curve_id, new_v0, new_v1, t0, t1, orig.tol);
                    edge_map.insert(coedge.edge, mapped);
                    mapped
                };
                uses.push((new_edge, coedge.sense));
                let trans_edge = *brep
                    .edge(coedge.edge)
                    .ok_or(ChamferError::DanglingReference)?;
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
                        let next_coedge = brep
                            .coedge(next_id)
                            .ok_or(ChamferError::DanglingReference)?;
                        let prev_sub = sub_map
                            .get(&(coedge.edge.0, trans_vertex.0))
                            .copied()
                            .ok_or(ChamferError::DegenerateEdge)?;
                        let next_sub = sub_map
                            .get(&(next_coedge.edge.0, trans_vertex.0))
                            .copied()
                            .ok_or(ChamferError::DegenerateEdge)?;
                        let prev_vertex = tangent_vertex_for(trans_vertex, prev_sub)
                            .ok_or(ChamferError::DegenerateEdge)?;
                        let next_vertex = tangent_vertex_for(trans_vertex, next_sub)
                            .ok_or(ChamferError::DegenerateEdge)?;
                        if prev_vertex == cap_vertices[end_idx]
                            && next_vertex == lat_vertices[end_idx]
                        {
                            uses.push((meridian_edges[end_idx], true));
                        } else if prev_vertex == lat_vertices[end_idx]
                            && next_vertex == cap_vertices[end_idx]
                        {
                            uses.push((meridian_edges[end_idx], false));
                        } else {
                            return Err(ChamferError::DegenerateEdge);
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
    let result = builder.finish().map_err(|_| ChamferError::DegenerateEdge)?;
    validate(&result).map_err(ChamferError::InvalidResult)?;
    Ok(result)
}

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

    // Rim dispatch, before the planar clip path (which would reject
    // the cylindrical/conical face, and whose straight-axis derivation
    // cannot describe a closed edge): a full-circle edge between
    // exactly one planar cap and one cylindrical or conical face goes
    // to the cone-frustum assembly. Adjacent faces are identified
    // through the edge's coedges, in face order, exactly as the
    // straight path below does.
    {
        let mut adjacent_indices: Vec<usize> = Vec::new();
        for (index, face) in brep.faces.iter().enumerate() {
            for &loop_id in &face.loops {
                let loop_ = brep.loop_(loop_id).ok_or(ChamferError::DanglingReference)?;
                for &coedge_id in &loop_.coedges {
                    let coedge = brep
                        .coedge(coedge_id)
                        .ok_or(ChamferError::DanglingReference)?;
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
                    if span < std::f64::consts::TAU - full_circle_tol && edge_ref.v0 != edge_ref.v1
                    {
                        return chamfer_arc_edge(brep, edge, dist1, dist2, tol);
                    }
                    return chamfer_rim_edge(
                        brep,
                        edge,
                        dist1,
                        dist2,
                        tol,
                        &adjacent_indices,
                        circle,
                    );
                }
                // Other full-circle rims keep the curved-face error
                // (reported before the straight path's closed-edge
                // degeneracy, as in the fillet).
                for &index in &adjacent_indices {
                    let surface = brep
                        .surface(brep.faces[index].surface)
                        .ok_or(ChamferError::DanglingReference)?;
                    if surface.as_plane().is_none() {
                        return Err(ChamferError::NonPlanarFace {
                            face: FaceId(index as u32),
                        });
                    }
                }
            }
        }
    }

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

/// An edge of the input B-rep captured before any chamfering, for
/// re-location in intermediate results: its endpoint coordinates and its
/// curve geometry (with parameter range). Edge ids of intermediate
/// results differ from the input's, so they cannot be reused directly.
struct CapturedEdge {
    start: Vec3,
    end: Vec3,
    curve: CurveGeom,
    t0: f64,
    t1: f64,
    closed: bool,
}

/// Whether `point` lies on the captured edge's curve segment, within
/// `tol.len * 10`.
fn point_on_captured_edge(captured: &CapturedEdge, point: Vec3, tol: Tol) -> bool {
    let match_tol = tol.len * 10.0;
    let (t, distance) = captured.curve.closest_point(point);
    if distance > match_tol {
        return false;
    }
    if captured.closed {
        return true;
    }
    // Expand the parameter range by the parameter step corresponding to
    // the match tolerance at `point`.
    let derivative_len = captured.curve.derivative(t).length();
    let step = if derivative_len > 0.0 && derivative_len.is_finite() {
        match_tol / derivative_len
    } else {
        match_tol
    };
    let lo = captured.t0.min(captured.t1) - step;
    let hi = captured.t0.max(captured.t1) + step;
    let periodic = matches!(captured.curve, CurveGeom::Circle(_) | CurveGeom::Ellipse(_));
    let mut candidates = [t, t, t];
    if periodic {
        candidates[1] += std::f64::consts::TAU;
        candidates[2] -= std::f64::consts::TAU;
    }
    candidates.iter().any(|&c| c >= lo && c <= hi)
}

/// Whether two curves describe the same underlying infinite geometry
/// (same line, circle or ellipse), within tolerance.
fn same_curve_geometry(a: &CurveGeom, b: &CurveGeom, tol: Tol) -> bool {
    let match_tol = tol.len * 10.0;
    match (a, b) {
        (CurveGeom::Line(x), CurveGeom::Line(y)) => {
            let rel = y.origin - x.origin;
            let off_axis = rel - x.direction * rel.dot(x.direction);
            off_axis.length() <= match_tol
                && x.direction.cross(y.direction).length() <= tol.ang * 10.0
        }
        (CurveGeom::Circle(x), CurveGeom::Circle(y)) => {
            (x.center - y.center).length() <= match_tol
                && (x.radius - y.radius).abs() <= match_tol
                && x.normal().cross(y.normal()).length() <= tol.ang * 10.0
        }
        (CurveGeom::Ellipse(x), CurveGeom::Ellipse(y)) => {
            (x.center - y.center).length() <= match_tol
                && x.normal().cross(y.normal()).length() <= tol.ang * 10.0
                && (((x.a - y.a).abs() <= match_tol && (x.b - y.b).abs() <= match_tol)
                    || ((x.a - y.b).abs() <= match_tol && (x.b - y.a).abs() <= match_tol))
        }
        _ => false,
    }
}

/// Re-locate the captured input edge in an intermediate result.
///
/// Primary match: the endpoint pair, in either order, within
/// `tol.len * 10` (for a closed edge both endpoints are the seam point,
/// so the curve geometry breaks the tie). Fallback, needed when a
/// neighbouring chamfer has truncated the captured edge: the edge's
/// endpoints (and midpoint) lie on the captured curve segment within
/// the same tolerance, i.e. the edge is a shortened remainder of the
/// captured one. No match, or several matches at the same priority, is
/// [`ChamferError::DegenerateEdge`].
fn relocate_captured_edge(
    brep: &Brep,
    captured: &CapturedEdge,
    tol: Tol,
) -> Result<EdgeId, ChamferError> {
    let match_tol = tol.len * 10.0;
    let mut exact_same_curve: Vec<EdgeId> = Vec::new();
    let mut exact_any_curve: Vec<EdgeId> = Vec::new();
    let mut truncated_same_curve: Vec<EdgeId> = Vec::new();
    let mut truncated_any_curve: Vec<EdgeId> = Vec::new();
    for (index, edge) in brep.edges.iter().enumerate() {
        let candidate = EdgeId(index as u32);
        let p0 = brep
            .vertex(edge.v0)
            .ok_or(ChamferError::DanglingReference)?
            .point;
        let p1 = brep
            .vertex(edge.v1)
            .ok_or(ChamferError::DanglingReference)?
            .point;
        let curve = brep
            .curve(edge.curve)
            .ok_or(ChamferError::DanglingReference)?;
        let same_curve = same_curve_geometry(curve, &captured.curve, tol);
        let exact = (p0.distance(captured.start) <= match_tol
            && p1.distance(captured.end) <= match_tol)
            || (p0.distance(captured.end) <= match_tol && p1.distance(captured.start) <= match_tol);
        if exact {
            if same_curve {
                exact_same_curve.push(candidate);
            } else {
                exact_any_curve.push(candidate);
            }
            continue;
        }
        if captured.closed {
            // A closed rim whose seam point moved along its circle: only
            // a closed edge on the same curve qualifies.
            if same_curve && edge.v0 == edge.v1 && point_on_captured_edge(captured, p0, tol) {
                truncated_same_curve.push(candidate);
            }
            continue;
        }
        if p0.distance(p1) > match_tol
            && point_on_captured_edge(captured, p0, tol)
            && point_on_captured_edge(captured, p1, tol)
        {
            let midpoint = curve.eval((edge.t0 + edge.t1) * 0.5);
            if point_on_captured_edge(captured, midpoint, tol) {
                if same_curve {
                    truncated_same_curve.push(candidate);
                } else {
                    truncated_any_curve.push(candidate);
                }
            }
        }
    }
    for tier in [
        exact_same_curve,
        exact_any_curve,
        truncated_same_curve,
        truncated_any_curve,
    ] {
        match tier.len() {
            0 => {}
            1 => return Ok(tier[0]),
            _ => return Err(ChamferError::DegenerateEdge),
        }
    }
    Err(ChamferError::DegenerateEdge)
}

/// Chamfer several edges of `brep`, sequentially and in the given order,
/// each by `d_face1` along the first adjacent face (in face order) and
/// `d_face2` along the second, as in [`chamfer_edge`]. Equivalent to
/// [`chamfer_edges_variable`] with the same distances for every edge.
///
/// The `edges` are ids of the *input* `brep`. Their endpoint coordinates
/// and curve geometry are captured up front; after each
/// [`chamfer_edge`] the next edge is re-located in the intermediate
/// result by endpoint match (either order, within `tol.len * 10`), with
/// a shortened remainder of the captured edge also accepted (see
/// [`chamfer_edges_variable`]). An empty `edges` slice returns a clone
/// of `brep`.
///
/// # Corner semantics
///
/// Sequential only: edges are chamfered one after another, in list
/// order, each on the result of the previous step. There is no
/// simultaneous blending and no corner patch where chamfers meet:
/// at a corner shared by two chamfered edges, the first chamfer
/// truncates the second edge, and the second chamfer plane then cuts
/// the already-truncated solid, so the corner is whatever the two
/// successive clips (and their stitching) produce. Consequently the
/// result may depend on the order of `edges` when chamfers interact.
/// The convex-only restriction of [`chamfer_edge`] is inherited and
/// re-checked at every step.
///
/// # Errors
///
/// Returns [`ChamferError`] if any edge id is duplicated in `edges`
/// ([`ChamferError::DegenerateEdge`]), refers to nothing in the input
/// ([`ChamferError::DanglingReference`]), can no longer be located
/// unambiguously after a preceding chamfer (truncated away entirely, or
/// matched by several edges: [`ChamferError::DegenerateEdge`]), or if
/// any individual [`chamfer_edge`] step fails (invalid distance,
/// non-planar or multi-loop face, non-convex solid, rim distance
/// reaching outside a face, or a result that fails validation). On
/// error no partial result is returned.
pub fn chamfer_edges(
    brep: &Brep,
    edges: &[EdgeId],
    d_face1: f64,
    d_face2: f64,
    tol: Tol,
) -> Result<Brep, ChamferError> {
    let edges_with: Vec<(EdgeId, f64, f64)> =
        edges.iter().map(|&edge| (edge, d_face1, d_face2)).collect();
    chamfer_edges_variable(brep, &edges_with, tol)
}

/// Chamfer several edges of `brep`, sequentially and in the given order,
/// each by its own pair of distances: `edges_with` holds
/// `(edge, d_face1, d_face2)` triples with the distance convention of
/// [`chamfer_edge`]. An empty slice returns a clone of `brep`.
///
/// The edge ids refer to the *input* `brep`, not to intermediate
/// results. The endpoint coordinates and curve geometry of every listed
/// edge are captured before the first chamfer; after each
/// [`chamfer_edge`] step the next edge is re-located in the current
/// result by endpoint match (either order, within `tol.len * 10`; for a
/// closed edge, whose two endpoints coincide at its seam point, the
/// curve geometry is matched as well). Because a chamfer on a
/// neighbouring edge truncates the captured edge at their shared
/// corner, a shortened remainder is also accepted: an edge whose
/// endpoints and midpoint lie on the captured curve segment within the
/// same tolerance. This is what makes a whole loop of edges meeting at
/// corners chamferable in sequence. It does not rescue an edge that a
/// preceding chamfer removes entirely, or one that then matches several
/// edges ambiguously.
///
/// # Corner semantics
///
/// Sequential only, exactly as for [`chamfer_edges`]: no simultaneous
/// blending and no corner patch; successive clips define the corner,
/// and interacting chamfers may make the result order-dependent. The
/// convex-only restriction of [`chamfer_edge`] is inherited and
/// re-checked at every step (planar straight edges and the supported
/// circular rims alike).
///
/// # Errors
///
/// As for [`chamfer_edges`]: a duplicated edge id is
/// [`ChamferError::DegenerateEdge`]; an id dangling in the input is
/// [`ChamferError::DanglingReference`]; any distance that is not
/// positive and finite is [`ChamferError::InvalidDistance`]; an edge
/// lost or ambiguous after a preceding step is
/// [`ChamferError::DegenerateEdge`]; and every other failure of the
/// individual [`chamfer_edge`] steps (non-planar/multi-loop faces,
/// non-convex solid, rim distance reaching outside a face, invalid
/// result) is propagated unchanged. On error no partial result is
/// returned.
pub fn chamfer_edges_variable(
    brep: &Brep,
    edges_with: &[(EdgeId, f64, f64)],
    tol: Tol,
) -> Result<Brep, ChamferError> {
    if edges_with.is_empty() {
        return Ok(brep.clone());
    }
    for (index, &(edge, _, _)) in edges_with.iter().enumerate() {
        if edges_with[..index].iter().any(|&(seen, _, _)| seen == edge) {
            return Err(ChamferError::DegenerateEdge);
        }
    }
    for &(_, dist1, dist2) in edges_with {
        for value in [dist1, dist2] {
            if !(value.is_finite() && value > 0.0) {
                return Err(ChamferError::InvalidDistance { value });
            }
        }
    }
    let mut captured: Vec<CapturedEdge> = Vec::with_capacity(edges_with.len());
    for &(edge, _, _) in edges_with {
        let edge_ref = brep.edge(edge).ok_or(ChamferError::DanglingReference)?;
        let start = brep
            .vertex(edge_ref.v0)
            .ok_or(ChamferError::DanglingReference)?
            .point;
        let end = brep
            .vertex(edge_ref.v1)
            .ok_or(ChamferError::DanglingReference)?
            .point;
        let curve = *brep
            .curve(edge_ref.curve)
            .ok_or(ChamferError::DanglingReference)?;
        let closed = edge_ref.v0 == edge_ref.v1 || start.distance(end) <= tol.len * 10.0;
        captured.push(CapturedEdge {
            start,
            end,
            curve,
            t0: edge_ref.t0,
            t1: edge_ref.t1,
            closed,
        });
    }
    let mut current = brep.clone();
    for (captured_edge, &(_, dist1, dist2)) in captured.iter().zip(edges_with.iter()) {
        let located = relocate_captured_edge(&current, captured_edge, tol)?;
        current = chamfer_edge(&current, located, dist1, dist2, tol)?;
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

    /// Pappus volume of the removed rim triangle: in the
    /// (radial, axial) cross-section the right triangle with vertices
    /// `(R, rim)`, `(R + ic*d_cap, rim)`, `(R, rim + il*d_lat)` (legs
    /// `d_cap` radially and `d_lat` axially), revolved about the axis.
    /// Its area is `d_cap*d_lat/2` and its centroid radius is the
    /// vertex average `R + ic*d_cap/3`, so with equal legs `d` the
    /// removed volume is `2*pi*(R - d/3)*(d^2/2)` on an external rim
    /// (`ic = -1`). Mass of cone/plane/cylinder faces is exact, so
    /// volumes are asserted to 1e-9 relative.
    fn rim_triangle_volume(rim_radius: f64, ic: f64, d_cap: f64, d_lat: f64) -> f64 {
        let area = d_cap * d_lat / 2.0;
        let centroid_radius = rim_radius + ic * d_cap / 3.0;
        2.0 * std::f64::consts::PI * centroid_radius * area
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
        // A sphere rim: two spherical (non-planar, and not the supported
        // cylindrical/conical) faces. The curved face is reported first,
        // as before, even though the edge is not straight either.
        // (`cylinder_brep` and `cone_brep` rims are *not* rejected any
        // more: they are the supported rim configurations tested below.)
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
            chamfer_edge(&brep, rim, 0.2, 0.2, Tol::STANDARD),
            Err(ChamferError::NonPlanarFace { .. })
        ));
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

    #[test]
    fn cylinder_top_rim_chamfer_removes_the_cone_corner() {
        let brep = plumb_topo::cylinder_brep(5.0, 10.0).expect("cylinder");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 10.0), 5.0);
        let d = 1.0;
        let result = chamfer_edge(&brep, edge, d, d, Tol::STANDARD).expect("rim chamfer");
        validate(&result).expect("result must validate");
        // External rim: cap inward is -radial (ic = -1), so the removed
        // triangle has centroid radius R - d/3 (Pappus).
        let expected = std::f64::consts::PI * 25.0 * 10.0 - rim_triangle_volume(5.0, -1.0, d, d);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cone(_))),
            "rim chamfer face must be a cone"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "chamfered tessellation must be watertight"
        );
        // A distance reaching the axis, or beyond the lateral face, is
        // rejected outright.
        assert!(matches!(
            chamfer_edge(&brep, edge, 5.0, 5.0, Tol::STANDARD),
            Err(ChamferError::RadiusTooLarge { .. })
        ));
        let short = plumb_topo::cylinder_brep(5.0, 0.8).expect("short cylinder");
        let short_edge = find_rim_edge(&short, Vec3::new(0.0, 0.0, 0.8), 5.0);
        assert!(matches!(
            chamfer_edge(&short, short_edge, 1.0, 1.0, Tol::STANDARD),
            Err(ChamferError::RadiusTooLarge { .. })
        ));
    }

    #[test]
    fn cylinder_bottom_rim_chamfer_removes_the_same_volume() {
        let brep = plumb_topo::cylinder_brep(5.0, 10.0).expect("cylinder");
        let edge = find_rim_edge(&brep, Vec3::ZERO, 5.0);
        let d = 1.0;
        let result = chamfer_edge(&brep, edge, d, d, Tol::STANDARD).expect("rim chamfer");
        validate(&result).expect("result must validate");
        let expected = std::f64::consts::PI * 25.0 * 10.0 - rim_triangle_volume(5.0, -1.0, d, d);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
    }

    #[test]
    fn asymmetric_top_rim_chamfer_removes_the_right_triangle() {
        // Face order on `cylinder_brep` is lateral, bottom, top, so at
        // the top rim dist1 runs along the lateral face and dist2
        // along the cap (the straight path's convention).
        let brep = plumb_topo::cylinder_brep(5.0, 10.0).expect("cylinder");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 10.0), 5.0);
        let (d_lat, d_cap) = (2.0, 1.0);
        let result = chamfer_edge(&brep, edge, d_lat, d_cap, Tol::STANDARD).expect("rim chamfer");
        validate(&result).expect("result must validate");
        let expected =
            std::f64::consts::PI * 25.0 * 10.0 - rim_triangle_volume(5.0, -1.0, d_cap, d_lat);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
    }

    /// Pappus volume of the removed cone-rim triangle: in the
    /// (radial, cap-outward axial) cross-section the triangle with
    /// vertices `(R, 0)`, `(R + ur*d_cap, 0)` and
    /// `(R + vr*d_lat, vz*d_lat)`, where `ur = ±1` is the cap inward
    /// radial sign and `(vr, vz)` is the cone generatrix direction into
    /// the lateral face (`vr = ±2/sqrt(104)`, `vz = -10/sqrt(104)` for
    /// `cone_brep(5, 3, 10)` at either rim, with the sign of `vr`
    /// flipping between top and bottom).
    fn cone_rim_triangle_volume(
        rim_radius: f64,
        ur: f64,
        vr: f64,
        vz: f64,
        d_cap: f64,
        d_lat: f64,
    ) -> f64 {
        let area = 0.5 * d_cap * d_lat * vz.abs();
        let centroid_radius = rim_radius + (ur * d_cap + vr * d_lat) / 3.0;
        2.0 * std::f64::consts::PI * centroid_radius * area
    }

    #[test]
    fn cone_top_rim_chamfer_removes_the_cone_corner() {
        // `cone_brep(5, 3, 10)`: r1 = 5 (bottom, z = 0), r2 = 3 (top,
        // z = 10). Face order is lateral, bottom, top, so dist1 runs
        // along the cone generatrix and dist2 along the cap.
        let brep = plumb_topo::cone_brep(5.0, 3.0, 10.0).expect("cone");
        let original = std::f64::consts::PI * 10.0 / 3.0 * (25.0 + 15.0 + 9.0);
        assert!((volume(&brep) - original).abs() / original < 1e-9);
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 10.0), 3.0);
        let slant = 104.0_f64.sqrt();
        let (vr, vz) = (2.0 / slant, -10.0 / slant);
        for &d in &[0.5, 1.0] {
            let result = chamfer_edge(&brep, edge, d, d, Tol::STANDARD).expect("cone rim chamfer");
            validate(&result).expect("result must validate");
            let expected = original - cone_rim_triangle_volume(3.0, -1.0, vr, vz, d, d);
            let actual = volume(&result);
            assert!(
                (actual - expected).abs() / expected < 1e-9,
                "d={d}: {actual} vs {expected}"
            );
            assert!(
                result
                    .surfaces
                    .iter()
                    .filter(|surface| matches!(surface, SurfaceGeom::Cone(_)))
                    .count()
                    >= 2,
                "cone rim chamfer must add a second cone face"
            );
        }
        // Asymmetric distances: d_lat along the generatrix, d_cap on the cap.
        let (d_lat, d_cap) = (1.0, 0.5);
        let result = chamfer_edge(&brep, edge, d_lat, d_cap, Tol::STANDARD)
            .expect("asymmetric cone rim chamfer");
        validate(&result).expect("result must validate");
        let expected = original - cone_rim_triangle_volume(3.0, -1.0, vr, vz, d_cap, d_lat);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "chamfered tessellation must be watertight"
        );
        // A cap distance reaching the axis, or a generatrix distance
        // beyond the opposite rim, is rejected outright.
        assert!(matches!(
            chamfer_edge(&brep, edge, 0.5, 3.0, Tol::STANDARD),
            Err(ChamferError::RadiusTooLarge { .. })
        ));
        assert!(matches!(
            chamfer_edge(&brep, edge, 11.0, 0.5, Tol::STANDARD),
            Err(ChamferError::RadiusTooLarge { .. })
        ));
    }

    #[test]
    fn cone_bottom_rim_chamfer_removes_the_cone_corner() {
        let brep = plumb_topo::cone_brep(5.0, 3.0, 10.0).expect("cone");
        let original = std::f64::consts::PI * 10.0 / 3.0 * (25.0 + 15.0 + 9.0);
        let edge = find_rim_edge(&brep, Vec3::ZERO, 5.0);
        let slant = 104.0_f64.sqrt();
        // At the bottom rim the generatrix into the face points up and
        // inward: radial component -2/slant, cap-outward (-Z) component
        // -10/slant.
        let (vr, vz) = (-2.0 / slant, -10.0 / slant);
        for &d in &[0.5, 1.0] {
            let result = chamfer_edge(&brep, edge, d, d, Tol::STANDARD).expect("cone rim chamfer");
            validate(&result).expect("result must validate");
            let expected = original - cone_rim_triangle_volume(5.0, -1.0, vr, vz, d, d);
            let actual = volume(&result);
            assert!(
                (actual - expected).abs() / expected < 1e-9,
                "d={d}: {actual} vs {expected}"
            );
            assert!(actual < original, "cone rim chamfer must remove material");
        }
        assert!(matches!(
            chamfer_edge(&brep, edge, 0.5, 5.0, Tol::STANDARD),
            Err(ChamferError::RadiusTooLarge { .. })
        ));
        assert!(matches!(
            chamfer_edge(&brep, edge, 11.0, 0.5, Tol::STANDARD),
            Err(ChamferError::RadiusTooLarge { .. })
        ));
    }

    #[test]
    fn conical_bore_rim_chamfer_removes_material_at_the_hole_mouth() {
        // A tube with a conical bore (outer radius 5, bore widening
        // from radius 2 at the bottom to radius 3 at the top),
        // revolved about Y. At the top of the bore the material wedge
        // is convex — cap inward is +radial (ur = +1), cone generatrix
        // into the face is (-1, -10)/sqrt(101) in (radial, axial) — so
        // the chamfer removes the corner at the hole mouth.
        let profile = [
            Vec2::new(2.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(5.0, 10.0),
            Vec2::new(3.0, 10.0),
        ];
        let brep = crate::revolve::revolve_wire(&profile, Tol::STANDARD).expect("tube");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 10.0, 0.0), 3.0);
        let d = 0.5;
        let result = chamfer_edge(&brep, edge, d, d, Tol::STANDARD).expect("conical bore chamfer");
        validate(&result).expect("result must validate");
        let slant = 101.0_f64.sqrt();
        let original = std::f64::consts::PI * (25.0 * 10.0 - 10.0 / 3.0 * (4.0 + 6.0 + 9.0));
        let expected =
            original - cone_rim_triangle_volume(3.0, 1.0, -1.0 / slant, -10.0 / slant, d, d);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
        assert!(
            actual < original,
            "conical bore chamfer must remove material"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "chamfered tessellation must be watertight"
        );
    }

    #[test]
    fn cone_shoulder_rim_chamfer_is_rejected_as_an_addition() {
        // The reflex cone analogue of the cylinder shoulder: a stepped
        // shaft whose boss above the shoulder is a cone frustum
        // (radius 3 at the shoulder y = 3 narrowing to 2 at y = 10).
        // A chamfer there would add the corner triangle.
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
        assert!(matches!(
            chamfer_edge(&brep, edge, 0.5, 0.5, Tol::STANDARD),
            Err(ChamferError::NonConvex)
        ));
    }

    #[test]
    fn bore_rim_chamfer_removes_material_at_the_hole_mouth() {
        // A tube (inner radius 2, outer 5, height 10) revolved about Y,
        // as in the fillet rim tests. At the top of the bore the
        // material wedge is 90 degrees — cap inward is +radial
        // (ic = +1), lateral inward is -axial — so this is a convex rim
        // and the chamfer *removes* the corner at the hole mouth: the
        // cone frustum widens the hole at the top face, with its apex
        // flipped to the opposite side from the external rim.
        let profile = [
            Vec2::new(2.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(5.0, 10.0),
            Vec2::new(2.0, 10.0),
        ];
        let brep = crate::revolve::revolve_wire(&profile, Tol::STANDARD).expect("tube");
        let edge = find_rim_edge(&brep, Vec3::new(0.0, 10.0, 0.0), 2.0);
        let d = 0.5;
        let result = chamfer_edge(&brep, edge, d, d, Tol::STANDARD).expect("bore rim chamfer");
        validate(&result).expect("result must validate");
        let original = std::f64::consts::PI * (25.0 - 4.0) * 10.0;
        let expected = original - rim_triangle_volume(2.0, 1.0, d, d);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
        assert!(actual < original, "bore rim chamfer must remove material");
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cone(_))),
            "bore rim chamfer face must be a cone"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "chamfered tessellation must be watertight"
        );
    }

    #[test]
    fn shoulder_rim_chamfer_is_rejected_as_an_addition() {
        // The reflex rim configuration (stepped shaft, as in the
        // fillet shoulder test): a chamfer there would add the corner
        // triangle instead of removing it, which chamfers never do.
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
        assert!(matches!(
            chamfer_edge(&brep, edge, 0.5, 0.5, Tol::STANDARD),
            Err(ChamferError::NonConvex)
        ));
    }

    /// Edge of `brep` with exactly the given endpoints (either order).
    fn find_edge_by_endpoints(brep: &Brep, a: Vec3, b: Vec3) -> EdgeId {
        for (index, edge) in brep.edges.iter().enumerate() {
            let p = brep.vertices[edge.v0.index()].point;
            let q = brep.vertices[edge.v1.index()].point;
            if (p.distance(a) < 1e-9 && q.distance(b) < 1e-9)
                || (p.distance(b) < 1e-9 && q.distance(a) < 1e-9)
            {
                return EdgeId(index as u32);
            }
        }
        panic!("edge {a:?}--{b:?} not found");
    }

    /// The four top-loop edges of the `2 x 2 x 2` box (corners at
    /// `+-1`), in loop order, as endpoint pairs.
    fn box_top_loop() -> [(Vec3, Vec3); 4] {
        let n = (Vec3::new(-1.0, 1.0, 1.0), Vec3::new(1.0, 1.0, 1.0));
        let e = (Vec3::new(1.0, 1.0, 1.0), Vec3::new(1.0, -1.0, 1.0));
        let s = (Vec3::new(1.0, -1.0, 1.0), Vec3::new(-1.0, -1.0, 1.0));
        let w = (Vec3::new(-1.0, -1.0, 1.0), Vec3::new(-1.0, 1.0, 1.0));
        [n, e, s, w]
    }

    /// In `brep`, the edge lying on the segment `a`--`b`: both endpoints
    /// on the segment (a neighbouring chamfer may have truncated either
    /// end). Used by the sequential single-edge reference below.
    fn find_edge_on_segment(brep: &Brep, a: Vec3, b: Vec3) -> EdgeId {
        let axis = b - a;
        let length = axis.length();
        let on_segment = |p: Vec3| {
            let t = (p - a).dot(axis) / (length * length);
            (-1e-9..=1.0 + 1e-9).contains(&t) && a.lerp(b, t).distance(p) < 1e-6
        };
        for (index, edge) in brep.edges.iter().enumerate() {
            let p = brep.vertices[edge.v0.index()].point;
            let q = brep.vertices[edge.v1.index()].point;
            if on_segment(p) && on_segment(q) && p.distance(q) > 1e-6 {
                return EdgeId(index as u32);
            }
        }
        panic!("edge on {a:?}--{b:?} not found");
    }

    #[test]
    fn multi_edge_top_loop_matches_sequential_reference() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let loop_pairs = box_top_loop();
        let edges: Vec<EdgeId> = loop_pairs
            .iter()
            .map(|&(a, b)| find_edge_by_endpoints(&brep, a, b))
            .collect();
        let result = chamfer_edges(&brep, &edges, 0.5, 0.5, Tol::STANDARD).expect("multi chamfer");
        validate(&result).expect("result must validate");
        // Reference: the same four chamfers applied one at a time with
        // `chamfer_edge`, re-locating each (possibly truncated) edge in
        // the intermediate solid.
        let mut reference = brep.clone();
        let mut previous_volume = volume(&reference);
        for &(a, b) in &loop_pairs {
            let edge = find_edge_on_segment(&reference, a, b);
            reference = chamfer_edge(&reference, edge, 0.5, 0.5, Tol::STANDARD).expect("step");
            let step_volume = volume(&reference);
            assert!(
                step_volume < previous_volume,
                "each chamfer must remove material: {step_volume} !< {previous_volume}"
            );
            previous_volume = step_volume;
        }
        let actual = volume(&result);
        let expected = volume(&reference);
        assert!(actual < 8.0, "multi chamfer must remove material");
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs sequential reference {expected}"
        );
    }

    #[test]
    fn multi_edge_variable_distances_on_opposite_edges() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let loop_pairs = box_top_loop();
        // North and south top edges (opposite, non-interacting), with
        // different asymmetric distances.
        let north = find_edge_by_endpoints(&brep, loop_pairs[0].0, loop_pairs[0].1);
        let south = find_edge_by_endpoints(&brep, loop_pairs[2].0, loop_pairs[2].1);
        let result = chamfer_edges_variable(
            &brep,
            &[(north, 0.3, 0.5), (south, 0.6, 0.2)],
            Tol::STANDARD,
        )
        .expect("variable multi chamfer");
        validate(&result).expect("result must validate");
        // Each opposite edge removes a prism: triangle legs are the two
        // distances, length 2 along the edge, so volume `d1 * d2` each.
        let expected = 8.0 - 0.3 * 0.5 - 0.6 * 0.2;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
    }

    #[test]
    fn multi_edge_empty_is_a_clone_and_duplicates_are_rejected() {
        let brep = box_brep(Vec3::splat(2.0)).expect("box");
        let cloned = chamfer_edges(&brep, &[], 0.5, 0.5, Tol::STANDARD).expect("empty");
        assert_eq!(cloned, brep);
        let cloned = chamfer_edges_variable(&brep, &[], Tol::STANDARD).expect("empty variable");
        assert_eq!(cloned, brep);

        let loop_pairs = box_top_loop();
        let edge = find_edge_by_endpoints(&brep, loop_pairs[0].0, loop_pairs[0].1);
        assert!(matches!(
            chamfer_edges(&brep, &[edge, edge], 0.5, 0.5, Tol::STANDARD),
            Err(ChamferError::DegenerateEdge)
        ));
        assert!(matches!(
            chamfer_edges_variable(
                &brep,
                &[(edge, 0.5, 0.5), (edge, 0.25, 0.25)],
                Tol::STANDARD
            ),
            Err(ChamferError::DegenerateEdge)
        ));
    }

    #[test]
    fn all_twelve_box_edges_chamfer_to_the_plane_clipped_cube() {
        // The chamfer analogue of the pinned fillet corner limitation
        // (`dressup_gate2.rs` case 2: sequential fillets on a box stop
        // at the fifth edge with `DegenerateEdge`, because the previous
        // fillet's cylindrical face is a non-planar endpoint face).
        // Chamfer patches are planar instead, and each step here is a
        // single half-space clip by the plane through the offset lines
        // in the edge's two original adjacent faces. A neighbouring
        // chamfer only truncates the edge along its original line, so
        // that plane is unchanged by earlier steps; the composition
        // of all twelve clips is therefore the box intersected with
        // the twelve half-spaces `|x|+|y| <= 2a-d`, `|x|+|z| <= 2a-d`,
        // `|y|+|z| <= 2a-d` (all sign choices), for the box
        // `[-a, a]^3` chamfered with equal legs `d`. Intersection is
        // commutative, so the final solid is order-independent even
        // though the intermediate volumes are not (asserted below by
        // running the edge ids in both orders).
        let brep = box_brep(Vec3::splat(4.0)).expect("box");
        assert_eq!(brep.edges.len(), 12, "a box has twelve edges");
        let edges: Vec<EdgeId> = (0..brep.edges.len() as u32).map(EdgeId).collect();

        // Analytic expected volume, by slicing at height `z` with
        // `t = |z|` and `b = 2a - d - t` (the bound on `|x|` and `|y|`
        // contributed by the `|x|+|z|` / `|y|+|z|` clips):
        // - `0 <= t <= a - d`: `b >= a`, so the section is the square
        //   `[-a, a]^2` cut by `|x|+|y| <= 2a-d`, losing four corner
        //   triangles of leg `d`: area `(2a)^2 - 2d^2`.
        // - `a - d <= t <= a - d/2`: the section is `[-b, b]^2` cut by
        //   `|x|+|y| <= 2a-d`, losing four corner triangles of leg
        //   `2b - (2a-d) = (2a-d) - 2t`: area `4b^2 - 2((2a-d)-2t)^2`.
        // - `a - d/2 <= t <= a`: `2b <= 2a-d`, so the `|x|+|y|` clip is
        //   redundant and the section is simply `[-b, b]^2`: area `4b^2`.
        // Integrating in `t` (antiderivatives `-(4/3)(c-t)^3` for
        // `4(c-t)^2` and `(c-2t)^3/3` for `-2(c-2t)^2`, with
        // `c = 2a - d`) and doubling for `z` nonnegative/negative
        // gives the volume of the clipped cube directly — no
        // inclusion-exclusion over the overlapping corner prisms
        // (twelve disjoint prisms of volume `d^2 * 2a / 2` would
        // remove `0.384` more than this).
        let a = 2.0;
        let d = 0.4;
        let c = 2.0 * a - d;
        let t1 = a - d;
        let t2 = a - d / 2.0;
        let anti_sq = |t: f64| -(4.0 / 3.0) * (c - t).powi(3);
        let anti_mid = |t: f64| anti_sq(t) + (c - 2.0 * t).powi(3) / 3.0;
        let i1 = t1 * ((2.0 * a).powi(2) - 2.0 * d.powi(2));
        let i2 = anti_mid(t2) - anti_mid(t1);
        let i3 = anti_sq(a) - anti_sq(t2);
        let expected = 2.0 * (i1 + i2 + i3);
        let rel_tol = 1e-9; // numeric-const: analytic volume agreement (relative)
        let prism_only = (2.0 * a).powi(3) - 12.0 * (0.5 * d * d * (2.0 * a));
        assert!(
            expected > prism_only && expected < (2.0 * a).powi(3),
            "analytic volume {expected} must lie between the disjoint-prism bound {prism_only} and the box"
        );

        // Run `chamfer_edges` in the given order, recording the volume
        // after every prefix so strict decrease is checked per step
        // (consistency only: the analytic value above is the gate).
        let run_in_order = |order: &[EdgeId]| -> (Vec<f64>, Brep) {
            let mut volumes = vec![volume(&brep)];
            let mut result = brep.clone();
            for k in 1..=order.len() {
                result = chamfer_edges(&brep, &order[..k], d, d, Tol::STANDARD)
                    .expect("prefix chamfer must succeed");
                volumes.push(volume(&result));
            }
            (volumes, result)
        };

        let mut reversed = edges.clone();
        reversed.reverse();
        let mut finals = Vec::new();
        for (label, order) in [("forward", &edges), ("reversed", &reversed)] {
            let (volumes, result) = run_in_order(order);
            for window in volumes.windows(2) {
                assert!(
                    window[1] < window[0],
                    "{label} order: volume must strictly decrease at every step: {volumes:?}"
                );
            }
            validate(&result).expect("all-twelve chamfer result must validate");
            assert_eq!(
                result.faces.len(),
                18,
                "{label} order: six clipped original faces plus twelve chamfer faces"
            );
            assert!(
                result
                    .surfaces
                    .iter()
                    .all(|surface| matches!(surface, SurfaceGeom::Plane(_))),
                "{label} order: every face of the clipped cube is planar"
            );
            let actual = volume(&result);
            assert!(
                actual < volumes[1],
                "{label} order: final volume {actual} must be below the one-edge volume {}",
                volumes[1]
            );
            assert!(
                (actual - expected).abs() / expected < rel_tol,
                "{label} order: {actual} vs analytic clipped-cube volume {expected}"
            );
            finals.push(actual);
        }
        assert!(
            (finals[0] - finals[1]).abs() / finals[0] < rel_tol,
            "forward and reversed orders must reach the same final volume: {finals:?}"
        );
    }

    #[test]
    fn multi_edge_two_cylinder_rims() {
        // Closed edges through the multi-edge entry point: both rims of
        // a cylinder, re-located by seam point and circle geometry.
        let brep = plumb_topo::cylinder_brep(5.0, 10.0).expect("cylinder");
        let top = find_rim_edge(&brep, Vec3::new(0.0, 0.0, 10.0), 5.0);
        let bottom = find_rim_edge(&brep, Vec3::ZERO, 5.0);
        let result =
            chamfer_edges(&brep, &[top, bottom], 1.0, 1.0, Tol::STANDARD).expect("rim chamfers");
        validate(&result).expect("result must validate");
        let expected =
            std::f64::consts::PI * 25.0 * 10.0 - 2.0 * rim_triangle_volume(5.0, -1.0, 1.0, 1.0);
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        );
    }
    /// Half-cylinder (`x >= 0`) of the given radius/height, built
    /// directly with `BrepBuilder` (the boolean stitcher emits only
    /// line edges, so neither it nor `revolve_wire` yields a true
    /// partial circular edge). `axis_shift` offsets only the lateral
    /// cylinder's origin, for the non-coaxial rejection.
    fn half_cylinder_brep_chamfer(radius: f64, height: f64, axis_shift: f64) -> Brep {
        use plumb_geom::{Circle, Cylinder, Line, Plane};
        use plumb_topo::{BrepBuilder, CurveGeom, SurfaceGeom};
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
        let top_curve = builder.add_curve(CurveGeom::Circle(circle(Vec3::new(0.0, 0.0, height))));
        let bottom_arc = builder.add_edge(bottom_curve, vb0, vb1, -half, half, tol.len);
        let top_arc = builder.add_edge(top_curve, vt0, vt1, -half, half, tol.len);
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

    fn find_top_arc_edge(brep: &Brep, height: f64, radius: f64) -> EdgeId {
        for (index, edge) in brep.edges.iter().enumerate() {
            if !matches!(brep.curve(edge.curve), Some(CurveGeom::Circle(_))) {
                continue;
            }
            let p = brep.vertices[edge.v0.index()].point;
            let q = brep.vertices[edge.v1.index()].point;
            if (p.z - height).abs() < 1e-9
                && (q.z - height).abs() < 1e-9
                && edge.v0 != edge.v1
                && ((p.x * p.x + p.y * p.y).sqrt() - radius).abs() < 1e-9
                && ((q.x * q.x + q.y * q.y).sqrt() - radius).abs() < 1e-9
            {
                return EdgeId(index as u32);
            }
        }
        panic!("top arc edge not found");
    }

    #[test]
    fn half_cylinder_top_arc_chamfer_removes_the_half_cone_sector() {
        let radius_cyl = 3.0;
        let height = 4.0;
        let brep = half_cylinder_brep_chamfer(radius_cyl, height, 0.0);
        validate(&brep).expect("fixture must validate");
        let original = std::f64::consts::PI * radius_cyl * radius_cyl * height / 2.0;
        assert!(
            (volume(&brep) - original).abs() / original < 1e-9, // numeric-const: fixture volume agreement bound (relative)
            "{} vs {original}",
            volume(&brep)
        );
        let edge = find_top_arc_edge(&brep, height, radius_cyl);
        let d = 0.5;
        let result = chamfer_arc_edge(&brep, edge, d, d, Tol::STANDARD).expect("arc chamfer");
        validate(&result).expect("result must validate");
        // Pappus: right-triangle cross-section (legs d along cap inward
        // and d along the generatrix), centroid radius R - d/3, swept
        // over the half turn.
        let removed = std::f64::consts::PI * (radius_cyl - d / 3.0) * d * d / 2.0;
        let expected = original - removed;
        let actual = volume(&result);
        assert!(
            (actual - expected).abs() / expected < 1e-6, // numeric-const: analytic volume agreement bound (relative)
            "{actual} vs {expected}"
        );
        assert!(actual < original, "arc chamfer must remove material");
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cone(_))),
            "arc chamfer face must be a cone sector"
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "arc-chamfered tessellation must be watertight"
        );
        // The generic dispatch in `chamfer_edge` reaches the same result.
        let dispatched =
            chamfer_edge(&brep, edge, d, d, Tol::STANDARD).expect("dispatched arc chamfer");
        let dispatched_volume = volume(&dispatched);
        assert!(
            (dispatched_volume - expected).abs() / expected < 1e-6, // numeric-const: analytic volume agreement bound (relative)
            "{dispatched_volume} vs {expected}"
        );
    }

    #[test]
    fn non_coaxial_arc_chamfer_is_rejected() {
        let brep = half_cylinder_brep_chamfer(3.0, 4.0, 0.7); // numeric-const: axis offset for the non-coaxial case
        let edge = find_top_arc_edge(&brep, 4.0, 3.0);
        assert!(matches!(
            chamfer_arc_edge(&brep, edge, 0.5, 0.5, Tol::STANDARD),
            Err(ChamferError::NonPlanarFace { .. })
        ));
        assert!(matches!(
            chamfer_edge(&brep, edge, 0.5, 0.5, Tol::STANDARD),
            Err(ChamferError::NonPlanarFace { .. })
        ));
    }

    #[test]
    fn arc_chamfer_too_large_is_rejected() {
        let brep = half_cylinder_brep_chamfer(3.0, 4.0, 0.0);
        let edge = find_top_arc_edge(&brep, 4.0, 3.0);
        // d_cap beyond the cap radius reaches the axis.
        let result = chamfer_arc_edge(&brep, edge, 0.5, 3.5, Tol::STANDARD);
        assert!(
            matches!(result, Err(ChamferError::RadiusTooLarge { .. })),
            "expected RadiusTooLarge, got {result:?}"
        );
    }
}
