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
//! one planar cap and one cylindrical face whose axis is perpendicular to
//! the cap plane and passes through the circle centre (the rim of a
//! `cylinder_brep`, of a revolved tube, hitting either an external rim
//! or the mouth of a bore). The chamfer surface is the cone frustum
//! between the tangent circles where the chamfer plane through the
//! cross-section meets the two faces (`dist` along the cap and along
//! the lateral face), assembled exactly like the rim fillet: the result
//! B-rep is rebuilt with `BrepBuilder`, the cap and lateral loops are
//! retargeted to their tangent circles (seam edges re-targeted to the
//! tangent vertices) and a cone face is inserted between them. Both
//! convex rim signs (external rim and bore rim) *remove* material: a
//! chamfer always cuts the corner, so the reflex (added-material)
//! shoulder case is rejected as [`ChamferError::NonConvex`]. Every
//! other rim shape keeps the straight path's errors (in particular a
//! non-perpendicular cylinder/plane rim, or a cone rim, still reports
//! [`ChamferError::NonPlanarFace`]).

use std::fmt;

use plumb_geom::{Circle, Cone, Curve, CurveSamples, Line, Plane, Surface};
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
/// cylindrical face (axis perpendicular to the cap plane through the
/// circle centre) with a cone frustum. The result is assembled exactly,
/// by rebuilding the B-rep with the cap clipped to its tangent circle,
/// the lateral face clipped to its tangent circle, and a cone patch
/// between them; the closed edge needs no endpoint caps. All other
/// faces, loops and surfaces are cloned unchanged.
///
/// `dist1`/`dist2` follow the straight path's convention: distance
/// along the first adjacent face (in face order) is `dist1`, along the
/// second is `dist2`; here those faces are the cap and the lateral
/// face in some order, resolved below.
///
/// Cross-section signs, in the (radial, axial-outward) plane at the rim
/// seam point: `ic` is the sign of the cap face's inward direction along
/// the radial, `il` that of the lateral face's inward direction along
/// the cap-outward axial direction. The cap tangent circle sits at
/// radial `R + ic*d_cap` and the lateral tangent circle at axial
/// `il*d_lat` from the rim circle. Only the convex signs (both step
/// products negative, as in the fillet rim) are accepted: the external
/// rim (`ic = -1`) and the bore rim (`ic = +1`, `il = -1`) both have the
/// chamfer triangle removed, with the cone apex on opposite sides of
/// the cap; the reflex shoulder signs are an addition case and are
/// rejected as [`ChamferError::NonConvex`]. Trims that fall outside the
/// supported topology (a third face at the seam vertex, a non-linear
/// seam, a cap whose other boundary is not a concentric circle when it
/// has no seam in the rim loop) are [`ChamferError::DegenerateEdge`];
/// rim shapes outside the stated configuration are reported by the
/// caller as the straight path reported them.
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
    let scope_fail = |cyl_index: usize| ChamferError::NonPlanarFace {
        face: FaceId(cyl_index as u32),
    };

    let mut cap_index: Option<usize> = None;
    let mut cyl_index: Option<usize> = None;
    for &index in adjacent {
        let face = &brep.faces[index];
        let surface = brep
            .surface(face.surface)
            .ok_or(ChamferError::DanglingReference)?;
        match surface {
            SurfaceGeom::Plane(_) => cap_index = Some(index),
            SurfaceGeom::Cylinder(_) => cyl_index = Some(index),
            _ => return Err(scope_fail(index)),
        }
    }
    let (cap_index, cyl_index) = match (cap_index, cyl_index) {
        (Some(cap), Some(cyl)) => (cap, cyl),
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
    let cyl_face = &brep.faces[cyl_index];
    let plane = brep
        .surface(cap_face.surface)
        .and_then(SurfaceGeom::as_plane)
        .copied()
        .ok_or(ChamferError::DegenerateEdge)?;
    let cyl_surf = match brep.surface(cyl_face.surface) {
        Some(SurfaceGeom::Cylinder(cylinder)) => *cylinder,
        _ => return Err(ChamferError::DegenerateEdge),
    };

    // Scope checks: outside them the straight path's error (the
    // cylindrical face is not planar) is preserved.
    let rim_radius = circle.radius;
    if !(rim_radius > tol.len) || edge_ref.v0 != edge_ref.v1 {
        return Err(scope_fail(cyl_index));
    }
    let span = (edge_ref.t1 - edge_ref.t0).abs();
    if (span - std::f64::consts::TAU).abs() > 1e-6 {
        return Err(scope_fail(cyl_index));
    }
    if (cyl_surf.radius - rim_radius).abs() > tol.len * 4.0
        || (circle.center - plane.origin).dot(plane.normal()).abs() > tol.len * 4.0
        || cyl_surf.axis.dot(plane.normal()).abs() < 1.0 - 1e-6
        || circle.normal().dot(cyl_surf.axis).abs() < 1.0 - 1e-6
    {
        return Err(scope_fail(cyl_index));
    }
    let axis_rel = circle.center - cyl_surf.origin;
    let axis_off = axis_rel - cyl_surf.axis * axis_rel.dot(cyl_surf.axis);
    if axis_off.length() > tol.len * 4.0 {
        return Err(scope_fail(cyl_index));
    }

    let rim_vertex = edge_ref.v0;
    let rim_point = brep
        .vertex(rim_vertex)
        .ok_or(ChamferError::DanglingReference)?
        .point;
    let seam_radial = rim_point - circle.center;
    if (seam_radial.length() - rim_radius).abs() > tol.len * 4.0 {
        return Err(scope_fail(cyl_index));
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
    let a_out = if cyl_surf.axis.dot(cap_out) >= 0.0 {
        cyl_surf.axis
    } else {
        -cyl_surf.axis
    };
    let cyl_geom = SurfaceGeom::Cylinder(cyl_surf);
    let cyl_uv = cyl_geom
        .invert(rim_point)
        .unwrap_or_else(|| cyl_geom.closest_point(rim_point).0);
    let cyl_surf_normal = cyl_geom
        .normal(cyl_uv)
        .ok_or(ChamferError::DegenerateEdge)?;
    let cyl_out = if cyl_face.same_sense {
        cyl_surf_normal
    } else {
        -cyl_surf_normal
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
    let lat_sense = rim_sense(cyl_index)?;
    let tangent_dir = circle
        .derivative(edge_ref.t0)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let inward_cap = cap_out
        .cross(if cap_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let inward_lat = cyl_out
        .cross(if lat_sense { tangent_dir } else { -tangent_dir })
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let step_cap = inward_cap.dot(cyl_out);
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
    let il_dot = inward_lat.dot(a_out);
    if ic_dot.abs() < 0.5 || il_dot.abs() < 0.5 {
        return Err(ChamferError::DegenerateEdge);
    }
    let ic = if ic_dot > 0.0 { 1.0 } else { -1.0 };
    let il = if il_dot > 0.0 { 1.0 } else { -1.0 };

    // Tangent circles.
    let cap_tangent_radius = rim_radius + ic * d_cap;
    if cap_tangent_radius <= tol.len {
        return Err(ChamferError::RadiusTooLarge { distance: d_cap });
    }
    let lat_centre = circle.center + a_out * (il * d_lat);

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
        } else if owners.as_slice() == [cyl_index] {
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
        if !(extent > d_cap + tol.len) {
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
        if !(cap_tangent_radius > lo + tol.len) || !(cap_tangent_radius < hi - tol.len) {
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
                && shell.faces.contains(&FaceId(cyl_index as u32))
        })
        .ok_or(ChamferError::DegenerateEdge)?;

    // Rebuild all faces with substituted edges. Vertices other than the
    // rim vertex clone by identity; the rim vertex splits into the two
    // tangent vertices.
    let cap_tangent_point = circle.center + e_r_seam * cap_tangent_radius;
    let lat_tangent_point = lat_centre + e_r_seam * rim_radius;
    let slant = cap_tangent_point.distance(lat_tangent_point);
    if !(slant > tol.len) {
        return Err(ChamferError::DegenerateEdge);
    }

    // The cone through both tangent circles, as in `cone_brep`: the
    // axis runs from the small circle toward the large one (v, the
    // slant distance from the apex, grows with the radius), the
    // half-angle satisfies sin = d_lat/slant and cos = d_cap/slant
    // (the generatrix is the hypotenuse of the d_cap by d_lat
    // cross-section legs), and the apex is where the generatrix line
    // meets the axis, on the far side of the small circle. Between
    // the external rim (small = cap circle) and the bore rim (small =
    // lateral circle) the apex and hence the axis direction flip.
    let (small_point, small_centre, large_point) = if cap_tangent_radius < rim_radius {
        (cap_tangent_point, circle.center, lat_tangent_point)
    } else {
        (lat_tangent_point, lat_centre, cap_tangent_point)
    };
    let small_radius = cap_tangent_radius.min(rim_radius);
    let generatrix = (large_point - small_point) / slant;
    let half_angle = d_lat.atan2(d_cap);
    let v_small = small_radius / half_angle.cos();
    let apex = small_point - generatrix * v_small;
    let cone_axis = (small_centre - apex)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    // The apex must lie on the common axis line through the rim centre.
    let apex_off_axis = (apex - circle.center) - a_out * (apex - circle.center).dot(a_out);
    if apex_off_axis.length() > tol.len * 4.0 {
        return Err(ChamferError::DegenerateEdge);
    }
    let cone = Cone::new(apex, cone_axis, half_angle).ok_or(ChamferError::DegenerateEdge)?;
    let cone_geom = SurfaceGeom::Cone(cone);
    // Both tangent points (and the generatrix midpoint) must lie on
    // the cone exactly.
    let mid_point = (cap_tangent_point + lat_tangent_point) * 0.5;
    for point in [cap_tangent_point, mid_point, lat_tangent_point] {
        if cone_geom.closest_point(point).1 > tol.len * 4.0 {
            return Err(ChamferError::DegenerateEdge);
        }
    }
    // The chamfer face's outward normal tilts toward both exterior
    // sides; weighted by the opposite leg (the normal to the
    // generatrix in the cross-section).
    let desired_outward = (cap_out * d_lat + cyl_out * d_cap)
        .normalized()
        .ok_or(ChamferError::DegenerateEdge)?;
    let mid_uv = cone_geom
        .invert(mid_point)
        .unwrap_or_else(|| cone_geom.closest_point(mid_point).0);
    let cone_surf_normal = cone_geom
        .normal(mid_uv)
        .ok_or(ChamferError::DegenerateEdge)?;
    let cone_same_sense = cone_surf_normal.dot(desired_outward) > 0.0;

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
        radius: rim_radius,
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
    let cone_surface = builder.add_surface(cone_geom);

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
                    } else if face_index == cyl_index {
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
                    if !(t1 - t0 > tol.len) {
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
    let cone_loop = builder.add_loop(&[
        (cap_tangent_edge, !cap_sense),
        (meridian_edge, true),
        (lat_tangent_edge, !lat_sense),
        (meridian_edge, false),
    ]);
    let cone_face = builder.add_face(cone_surface, cone_same_sense, &[cone_loop], tol.len);

    for (shell_idx, shell) in brep.shells.iter().enumerate() {
        let mut faces: Vec<FaceId> = shell
            .faces
            .iter()
            .map(|face_id| new_face_ids[face_id.index()])
            .collect();
        if shell_idx == shell_index {
            faces.push(cone_face);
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
/// face whose axis is perpendicular to the cap plane through the circle
/// centre is chamfered instead with a cone frustum (see the module
/// docs); the distance rules above then apply in cross-section, with
/// the reflex (addition) rim rejected as non-convex.
///
/// # Errors
///
/// Returns [`ChamferError`] for invalid distances, dangling references,
/// non-planar faces, multi-loop faces, non-convex solids, a rim
/// distance reaching outside a face, or when the result fails
/// validation.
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
    // the cylindrical face, and whose straight-axis derivation cannot
    // describe a closed edge): a full-circle edge between exactly one
    // planar cap and one cylindrical face goes to the cone-frustum
    // assembly. Adjacent faces are identified through the edge's
    // coedges, in face order, exactly as the straight path below does.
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
                let mut cylinders = 0usize;
                for &index in &adjacent_indices {
                    match brep.surface(brep.faces[index].surface) {
                        Some(SurfaceGeom::Plane(_)) => planes += 1,
                        Some(SurfaceGeom::Cylinder(_)) => cylinders += 1,
                        _ => {}
                    }
                }
                if planes == 1 && cylinders == 1 {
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
        // A cone rim: plane cap plus a conical (non-planar, and not the
        // supported cylindrical) face. The curved face is reported
        // first, as before, even though the edge is not straight either.
        // (A `cylinder_brep` rim is *not* rejected any more: it is the
        // supported rim configuration tested below.)
        let brep = plumb_topo::cone_brep(2.0, 3.0, 4.0).expect("cone");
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
}
