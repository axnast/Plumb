//! Exact conic edges for boolean results on surfaces of revolution.
//!
//! The arrangement traces seams as chord polylines and the stitch builds line
//! edges through the welded points. Where a face lies on a torus, its boundary
//! curves are conics of that surface: the patch boundary (latitude circles,
//! where two coaxial tori meet) and the parameter-seam cuts (the meridians
//! through the torus's own `u` seam). Chords are pure loss against an analytic
//! surface, and for a thin lens — where the volume is a small difference of
//! two large boundary integrals — that loss dominates the answer (C1/000686).
//!
//! This pass finds, for every straight edge whose two faces lie on tori, the
//! exact circle through it (an intersection circle of the two tori, or one of
//! either torus's own meridian/latitude families), snaps the shared vertices
//! onto the exact curves, rebuilds the remaining straight junction edges from
//! the moved vertices, and replaces each chain with its exact arc. Topology is
//! untouched and every loop stays geometrically closed, so mass properties
//! integrate the analytic trim instead of the chords.
//!
//! Circles are always taken from the surface pair (never fitted), a circle is
//! only accepted when it passes the edge's endpoints to marching precision, and
//! a vertex is only moved when it can be placed on *all* of its incident exact
//! curves at once (a meridian/latitude corner). Anything else is left as the
//! chord it was.

use std::f64::consts::{PI, TAU};

use plumb_geom::{Circle, Curve, Line, Surface, Torus};
use plumb_math::{Tol, Vec3};
use plumb_topo::{Brep, CoedgeId, CurveGeom, CurveId, FaceId, SurfaceGeom};

/// Numeric band, in mm, for accepting a vertex on a conic. Junction vertices
/// can sit a few marching steps off the exact curve (observed up to ~5e-3 on
/// the corpus) while model tolerance is 1e-6.
const CONIC_BAND: f64 = 2e-2; // numeric-const: a few marching steps

/// Longest arc, in radians, one chain edge may span. Beyond this the branch of
/// the analytic curve stops being obvious from the chord data.
const MAX_ARC: f64 = PI;

/// Replace chord seams on torus faces with exact analytic curves.
pub(crate) fn refine_exact_seams(mut brep: Brep, tol: Tol) -> Brep {
    let mut coedge_face: Vec<Option<FaceId>> = vec![None; brep.coedges.len()];
    for (face_index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            for &coedge in &brep.loops[loop_id.index()].coedges {
                coedge_face[coedge.index()] = Some(FaceId(face_index as u32));
            }
        }
    }
    let mut edge_uses: Vec<Vec<CoedgeId>> = vec![Vec::new(); brep.edges.len()];
    for (index, coedge) in brep.coedges.iter().enumerate() {
        edge_uses[coedge.edge.index()].push(CoedgeId(index as u32));
    }

    // Exact circle of each straight edge whose two faces lie on tori.
    let mut circles: Vec<Circle> = Vec::new();
    let mut edge_circle: Vec<Option<usize>> = vec![None; brep.edges.len()];
    for (edge_index, uses) in edge_uses.iter().enumerate() {
        let edge = brep.edges[edge_index];
        if !matches!(brep.curves[edge.curve.index()], CurveGeom::Line(_)) {
            continue;
        }
        let start = brep.vertices[edge.v0.index()].point;
        let end = brep.vertices[edge.v1.index()].point;
        if start.distance(end) <= tol.len {
            continue;
        }
        let surfaces: Vec<SurfaceGeom> = uses
            .iter()
            .filter_map(|use_| coedge_face[use_.index()])
            .map(|face| brep.surfaces[brep.faces[face.index()].surface.index()])
            .collect();
        if surfaces.len() != 2 {
            continue;
        }
        let mut candidates: Vec<Circle> = exact_intersection_circles(surfaces[0], surfaces[1], tol);
        for surface in &surfaces {
            if let SurfaceGeom::Torus(torus) = surface {
                candidates.extend(torus_curves(*torus, start, end, tol));
            }
        }
        let Some(found) = candidates.into_iter().find(|c| {
            circle_fits(c, start, end, tol) && circle_on_surfaces(c, start, end, &surfaces, tol)
        }) else {
            continue;
        };
        let slot = circles
            .iter()
            .position(|other| same_circle(other, &found, tol))
            .unwrap_or_else(|| {
                circles.push(found);
                circles.len() - 1
            });
        edge_circle[edge_index] = Some(slot);
    }
    if edge_circle.iter().all(Option::is_none) {
        return brep;
    }

    let mut vertex_edges: Vec<Vec<usize>> = vec![Vec::new(); brep.vertices.len()];
    for (edge_index, edge) in brep.edges.iter().enumerate() {
        vertex_edges[edge.v0.index()].push(edge_index);
        vertex_edges[edge.v1.index()].push(edge_index);
    }
    // A vertex is only moved when every face meeting there is a torus: the
    // exact-conic law is a torus statement, and moving a corner shared with a
    // plane, cylinder, cone or sphere would pull that vertex off its surface.
    let mut vertex_torus = vec![true; brep.vertices.len()];
    for (vertex_index, incident) in vertex_edges.iter().enumerate() {
        for &edge in incident {
            for use_ in &edge_uses[edge] {
                let Some(face) = coedge_face[use_.index()] else {
                    vertex_torus[vertex_index] = false;
                    continue;
                };
                if !matches!(
                    brep.surfaces[brep.faces[face.index()].surface.index()],
                    SurfaceGeom::Torus(_)
                ) {
                    vertex_torus[vertex_index] = false;
                }
            }
        }
    }

    // A vertex may only move when it can sit on every incident exact curve, and
    // when its other incident edges are straight lines (rebuildable from the
    // moved endpoint). Drop the circles of vertices that fail, to a fixpoint:
    // losing an edge shrinks the next vertex's constraint set.
    let mut vertex_surfaces: Vec<Vec<SurfaceGeom>> = vec![Vec::new(); brep.vertices.len()];
    for (vertex_index, incident) in vertex_edges.iter().enumerate() {
        for &edge in incident {
            for use_ in &edge_uses[edge] {
                if let Some(face) = coedge_face[use_.index()] {
                    let surface = brep.surfaces[brep.faces[face.index()].surface.index()];
                    if !vertex_surfaces[vertex_index].contains(&surface) {
                        vertex_surfaces[vertex_index].push(surface);
                    }
                }
            }
        }
    }
    let mut snap = vec![None; brep.vertices.len()];
    loop {
        let mut changed = false;
        for (vertex_index, incident) in vertex_edges.iter().enumerate() {
            snap[vertex_index] = None;
            let slots: Vec<usize> = incident
                .iter()
                .filter_map(|&edge| edge_circle[edge])
                .collect();
            if slots.is_empty() {
                continue;
            }
            let lines_only = incident.iter().all(|&edge| {
                edge_circle[edge].is_some()
                    || matches!(
                        brep.curves[brep.edges[edge].curve.index()],
                        CurveGeom::Line(_)
                    )
            });
            let point = brep.vertices[vertex_index].point;
            if lines_only
                && vertex_torus[vertex_index]
                && let Some(on_curves) = project_onto_all(&circles, &slots, point, tol)
                && vertex_surfaces[vertex_index]
                    .iter()
                    .all(|surface| surface.closest_point(on_curves).1 <= tol.len)
            {
                snap[vertex_index] = Some(on_curves);
                continue;
            }
            for &edge in incident {
                if edge_circle[edge].is_some() {
                    edge_circle[edge] = None;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    if edge_circle.iter().all(Option::is_none) {
        return brep;
    }
    // Drop circles no edge uses any more.
    let mut used = vec![false; circles.len()];
    for slot in edge_circle.iter().flatten() {
        used[*slot] = true;
    }
    let mut remap = vec![usize::MAX; circles.len()];
    let mut kept: Vec<Circle> = Vec::new();
    for (index, circle) in circles.into_iter().enumerate() {
        if used[index] {
            remap[index] = kept.len();
            kept.push(circle);
        }
    }
    for slot in edge_circle.iter_mut().flatten() {
        *slot = remap[*slot];
    }
    let circles = kept;

    let mut moved = vec![false; brep.vertices.len()];
    for (vertex_index, target) in snap.iter().enumerate() {
        let Some(point) = *target else {
            continue;
        };
        if point != brep.vertices[vertex_index].point {
            brep.vertices[vertex_index].point = point;
            moved[vertex_index] = true;
        }
    }

    // Straight edges sharing a snapped vertex end at the snapped point too:
    // rebuild their line from the vertex positions. Each edge carries its own
    // line curve, so a fresh curve leaves other edges on the old line alone.
    for edge_index in 0..brep.edges.len() {
        let edge = brep.edges[edge_index];
        if !moved[edge.v0.index()] && !moved[edge.v1.index()] {
            continue;
        }
        if !matches!(brep.curves[edge.curve.index()], CurveGeom::Line(_)) {
            continue;
        }
        let start = brep.vertices[edge.v0.index()].point;
        let end = brep.vertices[edge.v1.index()].point;
        let Some(line) = Line::new(start, end - start) else {
            continue;
        };
        brep.curves.push(CurveGeom::Line(line));
        let curve = CurveId((brep.curves.len() - 1) as u32);
        brep.edges[edge_index].curve = curve;
        brep.edges[edge_index].t0 = 0.0;
        brep.edges[edge_index].t1 = start.distance(end);
    }

    // One shared curve per analytic chain, then every chain edge becomes its
    // exact arc between the snapped endpoints.
    let curve_ids: Vec<CurveId> = circles
        .iter()
        .map(|circle| {
            brep.curves.push(CurveGeom::Circle(*circle));
            CurveId((brep.curves.len() - 1) as u32)
        })
        .collect();
    for (edge_index, slot) in edge_circle.iter().enumerate() {
        let Some(circle_index) = *slot else {
            continue;
        };
        let edge = brep.edges[edge_index];
        let start = brep.vertices[edge.v0.index()].point;
        let end = brep.vertices[edge.v1.index()].point;
        let t0 = circles[circle_index].closest_point(start).0;
        let t1 = t0 + short_delta(circles[circle_index].closest_point(end).0 - t0, TAU);
        brep.edges[edge_index].curve = curve_ids[circle_index];
        brep.edges[edge_index].t0 = t0;
        brep.edges[edge_index].t1 = t1;
    }
    brep
}

/// Place `point` on every circle in `slots` at once by alternating projection.
/// Returns `None` when the circles do not actually meet near `point`.
fn project_onto_all(circles: &[Circle], slots: &[usize], point: Vec3, tol: Tol) -> Option<Vec3> {
    let mut current = point;
    for _ in 0..64 {
        let mut worst = 0.0_f64;
        for &slot in slots {
            let circle = circles[slot];
            let (t, distance) = circle.closest_point(current);
            current = circle.eval(t);
            worst = worst.max(distance);
        }
        let fixed_point = worst <= f64::EPSILON; // numeric-const: alternating projection fixed point
        if fixed_point {
            break;
        }
    }
    let converged = slots
        .iter()
        .all(|&slot| circles[slot].closest_point(current).1 <= tol.len);
    let travelled = current.distance(point);
    (converged && travelled <= CONIC_BAND).then_some(current)
}

fn short_delta(delta: f64, period: f64) -> f64 {
    if !period.is_finite() || period <= 0.0 {
        return delta;
    }
    delta - period * (delta / period).round()
}

fn wrap_short(mut delta: f64) -> f64 {
    while delta > PI {
        delta -= TAU;
    }
    while delta < -PI {
        delta += TAU;
    }
    delta
}

/// The circle spans the short way between two points and passes close to both.
fn circle_fits(circle: &Circle, start: Vec3, end: Vec3, tol: Tol) -> bool {
    let (t0, d0) = circle.closest_point(start);
    let (t1, d1) = circle.closest_point(end);
    if d0 > CONIC_BAND || d1 > CONIC_BAND {
        return false;
    }
    let delta = wrap_short(t1 - t0);
    delta.abs() <= MAX_ARC && delta.abs() > tol.ang
}

fn same_circle(first: &Circle, second: &Circle, tol: Tol) -> bool {
    first.center.distance(second.center) <= tol.len
        && (first.radius - second.radius).abs() <= tol.len
        && first.normal().cross(second.normal()).length() <= tol.ang
}

/// The circle lies on every surface of the seam: its ends and the middle of the
/// arc all sit on each surface. An intersection circle of the pair and a
/// torus's own meridian/latitude family both pass this; a circle that only
/// comes close to the endpoints does not.
fn circle_on_surfaces(
    circle: &Circle,
    start: Vec3,
    end: Vec3,
    surfaces: &[SurfaceGeom],
    tol: Tol,
) -> bool {
    let (t0, _) = circle.closest_point(start);
    let (t1, _) = circle.closest_point(end);
    let delta = short_delta(t1 - t0, TAU);
    [0.0, 0.5, 1.0].iter().all(|fraction| {
        let point = circle.eval(t0 + fraction * delta);
        surfaces
            .iter()
            .all(|surface| surface.closest_point(point).1 <= tol.len)
    })
}

/// Exact circles of `torus` through both points: the meridian (constant `u`,
/// radius `minor`) when both points share one radial direction, and the
/// latitude (constant `v`, radius `major + minor cos v`) when both share one
/// tube angle.
fn torus_curves(torus: Torus, start: Vec3, end: Vec3, tol: Tol) -> Vec<Circle> {
    let mut out = Vec::new();
    let Some(su) = torus.invert(start) else {
        return out;
    };
    let Some(eu) = torus.invert(end) else {
        return out;
    };
    if torus.closest_point(start).1 <= CONIC_BAND && torus.closest_point(end).1 <= CONIC_BAND {
        if wrap_short(su.x - eu.x).abs() <= tol.ang {
            let radial_u = su.x;
            out.push(Circle {
                center: torus.center + torus.radial(radial_u) * torus.major,
                u_axis: torus.radial(radial_u),
                v_axis: torus.axis,
                radius: torus.minor,
            });
        }
        if (su.y - eu.y).abs() <= tol.ang {
            let radius = torus.major + torus.minor * su.y.cos();
            if radius > tol.len {
                out.push(Circle {
                    center: torus.center + torus.axis * (torus.minor * su.y.sin()),
                    u_axis: torus.e1,
                    v_axis: torus.e2,
                    radius,
                });
            }
        }
    }
    out
}

/// Exact circular intersection curves of two surface geometries (currently
/// the coaxial torus pair; empty otherwise).
fn exact_intersection_circles(first: SurfaceGeom, second: SurfaceGeom, tol: Tol) -> Vec<Circle> {
    match (first, second) {
        (SurfaceGeom::Torus(one), SurfaceGeom::Torus(two)) => coaxial_torus_circles(one, two, tol),
        _ => Vec::new(),
    }
}

/// Intersection of two coaxial tori, as latitude circles.
///
/// Both surfaces are surfaces of revolution about the shared axis, so a point
/// of their intersection is a point of the shared meridional plane revolved:
/// in the `(rho, z)` half plane the tube cross-sections are two circles
/// `(rho - R_i)^2 + z^2 = r_i^2`. Subtracting makes `rho` linear, hence one
/// exact radius for all intersection points, and `z^2` follows.
fn coaxial_torus_circles(first: Torus, second: Torus, tol: Tol) -> Vec<Circle> {
    let parallel =
        first.axis.cross(second.axis).length() <= tol.ang && first.axis.dot(second.axis) > 0.0;
    if !parallel || first.center.distance(second.center) > tol.len {
        return Vec::new();
    }
    let major_gap = first.major - second.major;
    if major_gap.abs() <= tol.len {
        return Vec::new();
    }
    let rho = (first.major.powi(2) - second.major.powi(2) - first.minor.powi(2)
        + second.minor.powi(2))
        / (2.0 * major_gap);
    let z_squared = first.minor.powi(2) - (rho - first.major).powi(2);
    if z_squared < 0.0 || rho <= 0.0 {
        return Vec::new();
    }
    let z = z_squared.sqrt();
    let mut circles = Vec::new();
    if let Some(circle) = Circle::new(first.center + first.axis * z, first.axis, rho) {
        circles.push(circle);
    }
    if z > 0.0
        && let Some(circle) = Circle::new(first.center - first.axis * z, first.axis, rho)
    {
        circles.push(circle);
    }
    circles
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec3;

    #[test]
    fn coaxial_tori_intersect_in_two_latitude_circles() {
        // T1: R 10, r 3; T2: R 8, r 2 -> rho = (100 - 64 - 9 + 4) / 4 = 7.75,
        // z^2 = 9 - (7.75 - 10)^2 = 3.9375.
        let tol = Tol::STANDARD;
        let first = Torus::new(Vec3::ZERO, Vec3::Z, 10.0, 3.0).expect("torus");
        let second = Torus::new(Vec3::ZERO, Vec3::Z, 8.0, 2.0).expect("torus");
        let circles = coaxial_torus_circles(first, second, tol);
        assert_eq!(circles.len(), 2);
        for circle in &circles {
            assert!((circle.radius - 7.75).abs() < 1e-12);
            assert!((circle.center.z.abs() - 3.9375_f64.sqrt()).abs() < 1e-12);
        }
        for circle in &circles {
            for k in 0..32 {
                let point = circle.eval(std::f64::consts::TAU * f64::from(k) / 32.0);
                let radial = (point - Vec3::Z * point.z).length();
                assert!(((radial - 10.0).powi(2) + point.z.powi(2) - 9.0).abs() < 1e-9);
                assert!(((radial - 8.0).powi(2) + point.z.powi(2) - 4.0).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn non_coaxial_tori_have_no_closed_form() {
        let tol = Tol::STANDARD;
        let first = Torus::new(Vec3::ZERO, Vec3::Z, 10.0, 3.0).expect("torus");
        let second = Torus::new(Vec3::new(1.0, 0.0, 0.0), Vec3::Z, 8.0, 2.0).expect("torus");
        assert!(coaxial_torus_circles(first, second, tol).is_empty());
        let tilted = Torus::new(Vec3::ZERO, Vec3::X, 8.0, 2.0).expect("torus");
        assert!(coaxial_torus_circles(first, tilted, tol).is_empty());
    }

    #[test]
    fn torus_families_are_found_through_two_points() {
        let tol = Tol::STANDARD;
        let torus = Torus::new(Vec3::ZERO, Vec3::Z, 10.0, 3.0).expect("torus");
        // Two points on the meridian at u = 0.
        let meridian = torus_curves(
            torus,
            torus.eval(plumb_math::Vec2::new(0.0, 0.2)),
            torus.eval(plumb_math::Vec2::new(0.0, 2.0)),
            tol,
        );
        assert_eq!(meridian.len(), 1);
        assert!((meridian[0].radius - 3.0).abs() < 1e-12);
        // Two points on one latitude.
        let latitude = torus_curves(
            torus,
            torus.eval(plumb_math::Vec2::new(0.2, 0.6)),
            torus.eval(plumb_math::Vec2::new(2.0, 0.6)),
            tol,
        );
        assert_eq!(latitude.len(), 1);
        assert!((latitude[0].radius - (10.0 + 3.0 * 0.6_f64.cos())).abs() < 1e-12);
    }

    #[test]
    fn a_circle_beside_the_seam_is_rejected() {
        // Two coaxial tori meet at rho = 7.75. A latitude of torus 1 slightly
        // beside the seam (rho = 7.7) is a circle that misses torus 2 by
        // ~0.05: it can pass near an edge's endpoints but is not the seam, so
        // the on-surface check must reject it while accepting the true seam.
        let tol = Tol::STANDARD;
        let first = Torus::new(Vec3::ZERO, Vec3::Z, 10.0, 3.0).expect("torus");
        let second = Torus::new(Vec3::ZERO, Vec3::Z, 8.0, 2.0).expect("torus");
        let surfaces = [SurfaceGeom::Torus(first), SurfaceGeom::Torus(second)];
        let seam = coaxial_torus_circles(first, second, tol)
            .into_iter()
            .next()
            .expect("seam circle");
        assert!(circle_on_surfaces(
            &seam,
            seam.eval(0.0),
            seam.eval(0.3),
            &surfaces,
            tol
        ));
        let beside = Circle {
            center: Vec3::Z * (9.0_f64 - (7.7 - 10.0_f64).powi(2)).sqrt(),
            u_axis: Vec3::X,
            v_axis: Vec3::Y,
            radius: 7.7,
        };
        let start = beside.eval(0.0);
        let end = beside.eval(0.3);
        assert!(first.closest_point(start).1 <= tol.len);
        assert!(second.closest_point(start).1 > 1e-2);
        assert!(!circle_on_surfaces(&beside, start, end, &surfaces, tol));
    }

    #[test]
    fn a_corner_snaps_onto_both_intersecting_circles() {
        // Meridian and latitude of a torus cross at one point; a vertex a few
        // marching steps away is projected onto their exact intersection.
        let tol = Tol::STANDARD;
        let torus = Torus::new(Vec3::ZERO, Vec3::Z, 10.0, 3.0).expect("torus");
        let uv = plumb_math::Vec2::new(0.4, 0.7);
        let exact = torus.eval(uv);
        let circles = torus_curves(
            torus,
            torus.eval(plumb_math::Vec2::new(uv.x, 0.1)),
            torus.eval(plumb_math::Vec2::new(uv.x, 1.4)),
            tol,
        );
        let latitude = torus_curves(
            torus,
            torus.eval(plumb_math::Vec2::new(0.1, uv.y)),
            torus.eval(plumb_math::Vec2::new(1.4, uv.y)),
            tol,
        );
        let mut both = circles;
        both.extend(latitude);
        assert_eq!(both.len(), 2);
        let nudged = exact + Vec3::new(1e-4, -2e-4, 3e-4);
        let snapped = project_onto_all(&both, &[0, 1], nudged, tol).expect("corner converges");
        assert!(
            snapped.distance(exact) < 1e-9,
            "{}",
            snapped.distance(exact)
        );
        // A point far off both circles is rejected rather than dragged.
        assert!(project_onto_all(&both, &[0, 1], Vec3::new(5.0, 5.0, 5.0), tol).is_none());
    }
}
