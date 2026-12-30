//! Arrangement-based booleans for solids with curved faces.
//!
//! The BSP engine is exact for planar faces, but it can only represent a
//! curved face as one flat polygon, which is wrong for a cylinder or a sphere.
//! For curved faces the boolean is instead a surface arrangement (ADR-0021):
//!
//! 1. intersect each face surface pair with the marching intersector,
//! 2. trim the intersection curves to both faces and split them at every
//!    crossing, so both sides of a seam use exactly the same points,
//! 3. split each face's parameter region along the trimmed curves,
//! 4. classify every piece against the other solid with
//!    [`locate_point`](plumb_topo::classify::locate_point),
//! 5. keep the pieces the operation asks for and stitch them into a B-rep.
//!
//! The stitched edges along an intersection are chords of the exact curve;
//! the faces keep their exact surfaces. The chord error is controlled by the
//! marching step.

use plumb_geom::{
    CurveSamples, MarchSettings, Surface, intersect_surfaces, split_polygon, wrap_delta,
};
use plumb_math::{Sign, Tol, Vec2, Vec3, orient2d};
use plumb_topo::{Brep, PointLocation, SurfaceGeom, SurfaceId, locate_point};

use crate::boolean::BooleanError;
use crate::bsp::{BooleanOp, Polygon};

/// Marching step as a fraction of the parameter diagonal. Smaller than the
/// intersector's default so the chord error of a seam is well below the
/// volume tolerance.
const MARCH_STEP: f64 = 0.0002;

/// Round-off scale in parameter space when matching a recomputed point.
const UV_ROUNDOFF: f64 = 1e-9; // numeric-const: parameter-space round-off, not a model tolerance

/// uv snap band at marching scale for `Region::resolve` candidate gathering.
const RESOLVE_SNAP: f64 = 1e-2; // numeric-const: uv snap band at marching scale

/// A face prepared for the arrangement: its surface, its loop in parameter
/// space (seam-unwrapped) and the matching 3D loop.
struct FaceData {
    solid: usize,
    index: usize,
    surface_id: SurfaceId,
    surface: SurfaceGeom,
    same_sense: bool,
    loop_uv: Vec<Vec2>,
    loop_xyz: Vec<Vec3>,
    range: (Vec2, Vec2),
    min: Vec3,
    max: Vec3,
}

impl FaceData {
    fn overlaps(&self, other: &Self, tol: f64) -> bool {
        self.min.x <= other.max.x + tol
            && other.min.x <= self.max.x + tol
            && self.min.y <= other.max.y + tol
            && other.min.y <= self.max.y + tol
            && self.min.z <= other.max.z + tol
            && other.min.z <= self.max.z + tol
    }
}

/// One elementary piece of an intersection curve, shared by the two faces it
/// separates. `uv_a`/`uv_b` are the same points in each face's parameter space.
struct Seam {
    /// Indices of the face of the first and second solid it separates.
    a: usize,
    b: usize,
    xyz: Vec<Vec3>,
    uv_a: Vec<Vec2>,
    uv_b: Vec<Vec2>,
}

fn vec2_min(a: Vec2, b: Vec2) -> Vec2 {
    Vec2::new(a.x.min(b.x), a.y.min(b.y))
}

fn vec2_max(a: Vec2, b: Vec2) -> Vec2 {
    Vec2::new(a.x.max(b.x), a.y.max(b.y))
}

fn face_loop(
    brep: &Brep,
    face: &plumb_topo::Face,
    surface: &SurfaceGeom,
    tol: Tol,
) -> Result<(Vec<Vec3>, Vec<Vec2>), BooleanError> {
    let loop_ = brep
        .loop_(*face.loops.first().ok_or(BooleanError::OpenLoop)?)
        .ok_or(BooleanError::DanglingReference)?;
    let mut points: Vec<Vec3> = Vec::new();
    let mut uv: Vec<Vec2> = Vec::new();
    let mut previous_raw: Option<Vec2> = None;
    let periods = surface.periods();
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
            max_chord_error: tol.len,
        }
        .polyline();
        if !coedge.sense {
            samples.reverse();
        }
        if !points.is_empty() {
            samples.remove(0);
        }
        for point in samples {
            points.push(point);
            let raw = surface
                .invert(point)
                .unwrap_or_else(|| surface.closest_point(point).0);
            // At a parameter singularity (a sphere pole, where the
            // azimuth of the returned parameters is atan2 of two
            // round-off-sized components -- effectively arbitrary after
            // a transform) the azimuth carries no information. Keeping
            // it corrupts the unwrapping: the pole sample lands at a
            // spurious azimuth, the loop's parameter range balloons
            // (a sphere octant spanning up to a full period), and the
            // marching domain plus inside tests for that face then
            // cover neighbouring faces, producing duplicate seams.
            // Keep the previous sample's azimuth for a singular sample
            // and do not let it become the unwrapping reference, so
            // the next regular sample unwraps from the last reliable
            // azimuth (the incoming meridian).
            let singular = surface.param_metric(raw) <= tol.len;
            let sample = if singular {
                match uv.last() {
                    Some(&previous) => Vec2::new(previous.x, raw.y),
                    None => raw,
                }
            } else {
                match (previous_raw, uv.last()) {
                    (Some(raw_previous), Some(&uv_previous)) => {
                        uv_previous + wrap_delta(raw - raw_previous, periods)
                    }
                    _ => raw,
                }
            };
            if !singular {
                previous_raw = Some(raw);
            } else if let Some(raw_previous) = previous_raw {
                // Synthetic reference for the next sample: the singular
                // sample's reliable coordinates (its latitude) paired
                // with the last reliable azimuth. Using the pre-pole
                // raw wholesale would offset every later sample's
                // latitude by the pre-pole step; using the singular
                // raw wholesale would offset its azimuth by the
                // arbitrary pole azimuth.
                previous_raw = Some(Vec2::new(raw_previous.x, raw.y));
            }
            uv.push(sample);
        }
        coedge_id = coedge.next;
    }
    if points.len() > 1 && points[0].distance(points[points.len() - 1]) <= tol.len {
        points.pop();
        uv.pop();
    }
    Ok((points, uv))
}

fn prepare(brep: &Brep, solid: usize, tol: Tol) -> Result<Vec<FaceData>, BooleanError> {
    let mut faces = Vec::with_capacity(brep.faces.len());
    for face in &brep.faces {
        let surface = *brep
            .surface(face.surface)
            .ok_or(BooleanError::DanglingReference)?;
        let (loop_xyz, loop_uv) = face_loop(brep, face, &surface, tol)?;
        if loop_uv.len() < 3 {
            return Err(BooleanError::OpenLoop);
        }
        let mut range = (loop_uv[0], loop_uv[0]);
        for &point in &loop_uv {
            range.0 = vec2_min(range.0, point);
            range.1 = vec2_max(range.1, point);
        }
        let mut min = loop_xyz[0];
        let mut max = loop_xyz[0];
        for &point in &loop_xyz {
            min = min.min(point);
            max = max.max(point);
        }
        // A periodic face's loop need not cover the surface's extent (the
        // torus primitive's slit cycle is the parameter rectangle, i.e. two
        // circles), so the overlap prefilter must also use the surface's own
        // conservative bounds, or genuinely intersecting faces are rejected
        // as disjoint (C1/001270: two tori whose loop z-spans missed by
        // 1.4 mm while the surfaces cross).
        if let Some(bounds) = surface.bounds() {
            min = min.min(bounds.min);
            max = max.max(bounds.max);
        }
        faces.push(FaceData {
            solid,
            index: faces.len(),
            surface_id: face.surface,
            surface,
            same_sense: face.same_sense,
            loop_uv,
            loop_xyz,
            range,
            min,
            max,
        });
    }
    Ok(faces)
}

/// Unwrap a parameter-space polyline across a periodic direction.
fn unwrap(points: &[Vec2], periods: (Option<f64>, Option<f64>)) -> Vec<Vec2> {
    let mut out = Vec::with_capacity(points.len());
    let mut previous: Option<Vec2> = None;
    for &point in points {
        let next = match (previous, out.last()) {
            (Some(raw), Some(&unwrapped)) => unwrapped + wrap_delta(point - raw, periods),
            _ => point,
        };
        previous = Some(point);
        out.push(next);
    }
    out
}

/// Shift an unwrapped polyline by whole periods so it sits next to the loop.
fn align(points: Vec<Vec2>, loop_uv: &[Vec2], periods: (Option<f64>, Option<f64>)) -> Vec<Vec2> {
    if points.is_empty() {
        return points;
    }
    let centroid =
        loop_uv.iter().fold(Vec2::ZERO, |sum, &point| sum + point) / loop_uv.len() as f64;
    let chain_centroid = points[0];
    let shift_component = |value: f64, reference: f64, period: Option<f64>| match period {
        Some(period) => ((reference - value) / period).round() * period,
        None => 0.0,
    };
    let shift = Vec2::new(
        shift_component(chain_centroid.x, centroid.x, periods.0),
        shift_component(chain_centroid.y, centroid.y, periods.1),
    );
    points.into_iter().map(|point| point + shift).collect()
}

/// Segment–segment intersection: parameters along each and the point.
fn segment_intersection(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> Option<(f64, f64, Vec2)> {
    let o1 = orient2d(a, b, c);
    let o2 = orient2d(a, b, d);
    let o3 = orient2d(c, d, a);
    let o4 = orient2d(c, d, b);
    let crosses = |p: Sign, q: Sign| {
        (p == Sign::Positive && q == Sign::Negative) || (p == Sign::Negative && q == Sign::Positive)
    };
    if !crosses(o1, o2) || !crosses(o3, o4) {
        return None;
    }
    let r = b - a;
    let s = d - c;
    let denominator = r.cross(s);
    if denominator == 0.0 {
        return None;
    }
    let t = (c - a).cross(s) / denominator;
    let u = (c - a).cross(r) / denominator;
    Some((t, u, a + r * t))
}

/// Closest point on a closed polyline and its distance.
fn closest_on_loop(point: Vec2, polygon: &[Vec2]) -> (f64, Vec2) {
    let mut best = (f64::INFINITY, point);
    for index in 0..polygon.len() {
        let a = polygon[index];
        let b = polygon[(index + 1) % polygon.len()];
        let ab = b - a;
        let length_squared = ab.dot(ab);
        let t = if length_squared == 0.0 {
            0.0
        } else {
            ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0)
        };
        let candidate = a + ab * t;
        let distance = point.distance(candidate);
        if distance < best.0 {
            best = (distance, candidate);
        }
    }
    best
}

/// `inside()` over all period copies of `point`: inside if any copy is,
/// boundary if none is inside but one is on the boundary, else outside.
fn inside_shifted(
    point: Vec2,
    polygon: &[Vec2],
    periods: (Option<f64>, Option<f64>),
) -> Option<bool> {
    let xs: Vec<f64> = match periods.0 {
        Some(period) => vec![0.0, period, -period],
        None => vec![0.0],
    };
    let ys: Vec<f64> = match periods.1 {
        Some(period) => vec![0.0, period, -period],
        None => vec![0.0],
    };
    let mut boundary = false;
    for &dx in &xs {
        for &dy in &ys {
            match inside(point + Vec2::new(dx, dy), polygon) {
                Some(true) => return Some(true),
                None => boundary = true,
                Some(false) => {}
            }
        }
    }
    if boundary { None } else { Some(false) }
}

/// Distance from `point` to a closed polyline, modulo the surface periods:
/// the point is shifted by whole periods to the copy nearest each segment.
fn distance_to_loop_periodic(
    point: Vec2,
    polygon: &[Vec2],
    periods: (Option<f64>, Option<f64>),
) -> f64 {
    let mut best = f64::INFINITY;
    for index in 0..polygon.len() {
        let a = polygon[index];
        let b = polygon[(index + 1) % polygon.len()];
        let shifted = a + plumb_geom::wrap_delta(point - a, periods);
        let ab = b - a;
        let length_squared = ab.dot(ab);
        let t = if length_squared == 0.0 {
            0.0
        } else {
            ((shifted - a).dot(ab) / length_squared).clamp(0.0, 1.0)
        };
        best = best.min(shifted.distance(a + ab * t));
    }
    best
}

/// Strictly inside a simple polygon by crossing parity (`None` on the boundary).
fn inside(point: Vec2, polygon: &[Vec2]) -> Option<bool> {
    let mut result = false;
    let n = polygon.len();
    for index in 0..n {
        let a = polygon[index];
        let b = polygon[(index + 1) % n];
        let side = orient2d(a, b, point);
        let crosses = (a.y > point.y) != (b.y > point.y);
        if crosses {
            match side {
                Sign::Zero => return None,
                Sign::Positive if b.y > a.y => result = !result,
                Sign::Negative if b.y < a.y => result = !result,
                _ => {}
            }
        } else if side == Sign::Zero {
            let ab = b - a;
            let length_squared = ab.dot(ab);
            let t = if length_squared == 0.0 {
                0.0
            } else {
                ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0)
            };
            if point.distance(a + ab * t) <= UV_ROUNDOFF {
                return None;
            }
        }
    }
    Some(result)
}

/// Polish a point onto both surfaces by alternating closest-point
/// projections until it stops moving (bounded iterations). Three fixed
/// iterations are not enough where the surfaces meet at a shallow angle:
/// convergence per iteration is proportional to cos^2 of the dihedral
/// angle, so a fixed small count can leave residuals of order 1e-4 mm --
/// enough to shift a seam boundary within its faces and move the boolean
/// volume by ~1e-4 relative.
fn polish_to_both(p: Vec3, a: &SurfaceGeom, b: &SurfaceGeom, tol: Tol) -> Vec3 {
    let mut p = p;
    for _ in 0..16 {
        let (uv_a, _) = a.closest_point(p);
        let on_a = a.eval(uv_a);
        let (uv_b, _) = b.closest_point(on_a);
        let on_b = b.eval(uv_b);
        let movement = on_b.distance(p);
        p = on_b;
        if movement <= tol.len * 0.001 {
            break;
        }
    }
    p
}

/// Intersect every overlapping face pair and return the trimmed, shared seam
/// pieces together with which face of each solid they belong to.
fn seams(faces_a: &[FaceData], faces_b: &[FaceData], tol: Tol) -> Result<Vec<Seam>, BooleanError> {
    let settings = MarchSettings {
        step: MARCH_STEP,
        ..MarchSettings::default()
    };
    let mut result = Vec::new();
    for a in faces_a {
        for b in faces_b {
            if !a.overlaps(b, tol.len) {
                continue;
            }
            // Coincident surfaces have no intersection curve: the signed
            // distance field is identically zero and marching degenerates.
            // Classification against the other solid decides such faces.
            if a.surface == b.surface {
                continue;
            }
            let periods_a = a.surface.periods();
            let periods_b = b.surface.periods();
            // The intersector tests second-surface parameters in the surface's
            // own (wrapped) range, while our ranges are seam-unwrapped copies:
            // widen by one period so wrapped parameters (e.g. azimuth in
            // [-π, π] against a [0, 2π] loop range) are not rejected at the
            // seam, which would truncate closed branches to arcs.
            let widen = |range: (Vec2, Vec2), periods: (Option<f64>, Option<f64>)| {
                let expand = |lo: f64, period: Option<f64>| match period {
                    Some(period) => lo - period,
                    None => lo,
                };
                let expand_hi = |hi: f64, period: Option<f64>| match period {
                    Some(period) => hi + period,
                    None => hi,
                };
                (
                    Vec2::new(expand(range.0.x, periods.0), expand(range.0.y, periods.1)),
                    Vec2::new(
                        expand_hi(range.1.x, periods.0),
                        expand_hi(range.1.y, periods.1),
                    ),
                )
            };
            let intersection = intersect_surfaces(
                &a.surface,
                a.range,
                &b.surface,
                widen(b.range, periods_b),
                &settings,
                tol,
            );
            for branch in &intersection.branches {
                if branch.points.len() < 2 {
                    continue;
                }
                let uv_a = align(unwrap(&branch.uv, periods_a), &a.loop_uv, periods_a);
                let uv_b = align(unwrap(&branch.st, periods_b), &b.loop_uv, periods_b);
                let n = branch.points.len();
                let mut cuts: Vec<f64> = vec![0.0, (n - 1) as f64];
                // Bbox-prefiltered crossing search: most segment pairs are
                // disjoint and never reach the exact predicate.
                //
                // The search is period-aware, like `inside_shifted` below:
                // a traced chain may sit a full period away from this
                // face's loop copy (its `align` anchors on its first point,
                // but a long chain spans several faces of the other solid),
                // so a crossing with a loop edge that is a period away in
                // raw parameter coordinates is still a physical crossing
                // and must cut the chain. Without the shifted copies such
                // a crossing is missed, the uncut segment's midpoint then
                // (correctly) tests outside this face, and the whole
                // segment -- including the part inside this face -- is
                // discarded, leaving a dangling seam endpoint.
                let crossings = |uv: &[Vec2],
                                 loop_uv: &[Vec2],
                                 periods: (Option<f64>, Option<f64>),
                                 cuts: &mut Vec<f64>| {
                    let mut edge_min: Vec<Vec2> = Vec::with_capacity(loop_uv.len());
                    let mut edge_max: Vec<Vec2> = Vec::with_capacity(loop_uv.len());
                    for edge in 0..loop_uv.len() {
                        let c = loop_uv[edge];
                        let d = loop_uv[(edge + 1) % loop_uv.len()];
                        edge_min.push(c.min(d));
                        edge_max.push(c.max(d));
                    }
                    let xs: Vec<f64> = match periods.0 {
                        Some(period) => vec![0.0, period, -period],
                        None => vec![0.0],
                    };
                    let ys: Vec<f64> = match periods.1 {
                        Some(period) => vec![0.0, period, -period],
                        None => vec![0.0],
                    };
                    for k in 0..uv.len().saturating_sub(1) {
                        let (p, q) = (uv[k], uv[k + 1]);
                        for &dx in &xs {
                            for &dy in &ys {
                                let shift = Vec2::new(dx, dy);
                                let (ps, qs) = (p + shift, q + shift);
                                let (lo, hi) = (ps.min(qs), ps.max(qs));
                                for edge in 0..loop_uv.len() {
                                    if edge_max[edge].x < lo.x
                                        || edge_min[edge].x > hi.x
                                        || edge_max[edge].y < lo.y
                                        || edge_min[edge].y > hi.y
                                    {
                                        continue;
                                    }
                                    let c = loop_uv[edge];
                                    let d = loop_uv[(edge + 1) % loop_uv.len()];
                                    if let Some((t, _, _)) = segment_intersection(ps, qs, c, d)
                                        && t > 0.0
                                        && t < 1.0
                                    {
                                        cuts.push(k as f64 + t);
                                    }
                                }
                            }
                        }
                    }
                };
                crossings(&uv_a, &a.loop_uv, periods_a, &mut cuts);
                crossings(&uv_b, &b.loop_uv, periods_b, &mut cuts);
                cuts.sort_by(f64::total_cmp);
                cuts.dedup_by(|x, y| (*x - *y).abs() < tol.len);

                for pair in cuts.windows(2) {
                    let (p, q) = (pair[0], pair[1]);
                    if q - p <= 0.0 {
                        continue;
                    }
                    let mid = (p + q) * 0.5;
                    let k = (mid.floor() as usize).min(n - 2);
                    let fraction = mid - k as f64;
                    let a_mid = uv_a[k].lerp(uv_a[k + 1], fraction);
                    let b_mid = uv_b[k].lerp(uv_b[k + 1], fraction);
                    // Boundary counts as inside: a seam may run along a loop
                    // edge (e.g. a cylinder rim), where the midpoint lies
                    // exactly on the boundary. The chain's unwrapped copy may
                    // sit a full period away from the loop's copy, so the test
                    // is shift-aware.
                    if inside_shifted(a_mid, &a.loop_uv, periods_a) == Some(false)
                        || inside_shifted(b_mid, &b.loop_uv, periods_b) == Some(false)
                    {
                        continue;
                    }
                    let mut xyz = Vec::new();
                    let mut ua = Vec::new();
                    let mut ub = Vec::new();
                    let start_k = (p.floor() as usize).min(n - 2);
                    let start_fraction = p - start_k as f64;
                    xyz.push(
                        branch.points[start_k].lerp(branch.points[start_k + 1], start_fraction),
                    );
                    ua.push(uv_a[start_k].lerp(uv_a[start_k + 1], start_fraction));
                    ub.push(uv_b[start_k].lerp(uv_b[start_k + 1], start_fraction));
                    for index in (start_k + 1)..=(n - 1) {
                        let index_f = index as f64;
                        if index_f <= p || index_f >= q {
                            continue;
                        }
                        xyz.push(branch.points[index]);
                        ua.push(uv_a[index]);
                        ub.push(uv_b[index]);
                    }
                    let end_k = ((q.floor() as usize).min(n - 2)).max(start_k);
                    let end_fraction = q - end_k as f64;
                    xyz.push(branch.points[end_k].lerp(branch.points[end_k + 1], end_fraction));
                    ua.push(uv_a[end_k].lerp(uv_a[end_k + 1], end_fraction));
                    ub.push(uv_b[end_k].lerp(uv_b[end_k + 1], end_fraction));
                    if xyz.len() < 2 {
                        continue;
                    }
                    // Polish interior points onto both surfaces by alternating
                    // projections: marching points carry ~1e-3 mm radial
                    // error, which the chord polygon turns into volume error
                    // above the 1e-6 gate tolerance on thin results (e.g.
                    // coaxial slices). Endpoints are handled by the loop
                    // snap below; uv copies are re-anchored to the nearest
                    // period copy of their previous values.
                    for i in 1..xyz.len().saturating_sub(1) {
                        let p = polish_to_both(xyz[i], &a.surface, &b.surface, tol);
                        xyz[i] = p;
                        let (new_a, _) = a.surface.closest_point(p);
                        ua[i] = ua[i] + wrap_delta(new_a - ua[i], periods_a);
                        let (new_b, _) = b.surface.closest_point(p);
                        ub[i] = ub[i] + wrap_delta(new_b - ub[i], periods_b);
                    }
                    // The trace stops one step short of the patch boundary.
                    // Snap an end that is that close onto the boundary so the
                    // split sees an exact entry/exit, and make the two ends of
                    // a curve that closes on itself one 3D point, so both
                    // faces of the seam weld.
                    let step_uv = |poly: &[Vec2]| {
                        poly.windows(2)
                            .map(|pair| pair[0].distance(pair[1]))
                            .fold(0.0, f64::max)
                    };
                    let step_xyz = xyz
                        .windows(2)
                        .map(|pair| pair[0].distance(pair[1]))
                        .fold(0.0, f64::max);
                    // Snap segment ends on a loop to the nearest loop sample
                    // VERTEX when it is very close (within a quarter of the
                    // marching step): the same crossing is cut independently
                    // in several face pairs, and a shared sample vertex
                    // welds across all of them. The tight guard keeps the
                    // snap shift far below volume-relevant scale on rim
                    // junctions (where snapping to a farther vertex shifted
                    // seam points axially enough to break 1e-6 volumes).
                    let mut xyz_snapped = [false; 2];
                    let mut uv_snapped = [false; 2];
                    for (uv, loop_uv, loop_xyz) in [
                        (&mut ua, &a.loop_uv, &a.loop_xyz),
                        (&mut ub, &b.loop_uv, &b.loop_xyz),
                    ] {
                        let threshold = step_uv(uv).max(tol.len);
                        let last_index = uv.len() - 1;
                        for (end_slot, index) in [0_usize, last_index].into_iter().enumerate() {
                            let (distance, projection) = closest_on_loop(uv[index], loop_uv);
                            if distance > threshold {
                                continue;
                            }
                            let mut best_vertex = 0_usize;
                            let mut best_distance = f64::INFINITY;
                            for (vi, &vertex) in loop_uv.iter().enumerate() {
                                let d = projection.distance(vertex);
                                if d < best_distance {
                                    best_distance = d;
                                    best_vertex = vi;
                                }
                            }
                            if best_distance <= threshold * 0.25 {
                                uv[index] = loop_uv[best_vertex];
                                uv_snapped[end_slot] = true;
                                if !xyz_snapped[end_slot] {
                                    xyz[index] = loop_xyz[best_vertex];
                                    xyz_snapped[end_slot] = true;
                                }
                            } else {
                                uv[index] = projection;
                                uv_snapped[end_slot] = true;
                            }
                        }
                    }
                    // A uv-snap moved the endpoint in parameter space but not
                    // in 3D: the shared xyz still sits at the pre-snap lerp
                    // point, inset from the loop edge within its face and off
                    // one surface. Re-derive it from the snapped uv (on the
                    // loop edge in a's frame), polished onto both surfaces so
                    // the neighbouring face keeps the identical point. (For
                    // endpoints that later cluster at a junction, the
                    // unification below replaces this point anyway; this
                    // covers singleton endpoints no cluster reaches.)
                    for (end_slot, index) in [0_usize, xyz.len() - 1].into_iter().enumerate() {
                        if uv_snapped[end_slot] && !xyz_snapped[end_slot] {
                            let p = polish_to_both(
                                a.surface.eval(ua[index]),
                                &a.surface,
                                &b.surface,
                                tol,
                            );
                            xyz[index] = p;
                            let (new_a, _) = a.surface.closest_point(p);
                            ua[index] = ua[index] + wrap_delta(new_a - ua[index], periods_a);
                            let (new_b, _) = b.surface.closest_point(p);
                            ub[index] = ub[index] + wrap_delta(new_b - ub[index], periods_b);
                        }
                    }
                    if xyz.len() > 2
                        && xyz[0].distance(*xyz.last().expect("non-empty")) <= step_xyz * 2.0
                    {
                        let first = xyz[0];
                        *xyz.last_mut().expect("non-empty") = first;
                        // Keep the closing segment consistent in both uv
                        // frames: the last point is now a copy of the first,
                        // so its uv copies must be too (shifted by whole
                        // periods to the copy nearest the trace's last uv,
                        // preserving the unwrapped frame). Leaving the
                        // trace's overshoot uv makes the closing segment's
                        // xyz chord (prev -> seed) disagree with its uv
                        // chord (prev -> overshoot), and loop points absorbed
                        // into that segment then get a uv in the other face
                        // that does not correspond to their xyz — a
                        // duplicated/backtracked vertex in that face's ring
                        // at stitch (edge used three times by the cap hole).
                        let closing_copy = |first_uv: Vec2,
                                            last_uv: Vec2,
                                            periods: (Option<f64>, Option<f64>)|
                         -> Vec2 {
                            let shift = |first_c: f64, last_c: f64, period: Option<f64>| -> f64 {
                                match period {
                                    Some(p) if p > 0.0 => {
                                        first_c + ((last_c - first_c) / p).round() * p
                                    }
                                    _ => first_c,
                                }
                            };
                            Vec2::new(
                                shift(first_uv.x, last_uv.x, periods.0),
                                shift(first_uv.y, last_uv.y, periods.1),
                            )
                        };
                        let first_a = ua[0];
                        let last_a_idx = ua.len() - 1;
                        let last_a = ua[last_a_idx];
                        ua[last_a_idx] = closing_copy(first_a, last_a, periods_a);
                        let first_b = ub[0];
                        let last_b_idx = ub.len() - 1;
                        let last_b = ub[last_b_idx];
                        ub[last_b_idx] = closing_copy(first_b, last_b, periods_b);
                    }
                    let (mut xyz, mut ua, mut ub) = (xyz, ua, ub);
                    absorb_loop_points(&mut xyz, &mut ua, &mut ub, a, true, tol, periods_b);
                    absorb_loop_points(&mut xyz, &mut ua, &mut ub, b, false, tol, periods_a);
                    // Densify: insert the exact-surface midpoint of every
                    // segment (one level halves the chord angle, quartering
                    // the polygon area deficit) without re-tracing. Deeper
                    // adaptive subdivision was tried for volume accuracy but
                    // created sub-tolerance segments near poles/junctions
                    // that overuse at stitch, with no measurable volume gain.
                    {
                        let mut nxyz = Vec::with_capacity(xyz.len() * 2);
                        let mut nua = Vec::with_capacity(ua.len() * 2);
                        let mut nub = Vec::with_capacity(ub.len() * 2);
                        for i in 0..xyz.len() {
                            nxyz.push(xyz[i]);
                            nua.push(ua[i]);
                            nub.push(ub[i]);
                            if i + 1 >= xyz.len() {
                                break;
                            }
                            // Period-wrapped midpoint: a segment that jumps a
                            // whole period in uv (same surface points, adjacent
                            // copies) must densify at the wrapped midpoint, not
                            // halfway across the parameter rectangle (which
                            // evaluates on the opposite side of the surface and
                            // polishes to a far-away seam point).
                            let mid_a =
                                ua[i] + plumb_geom::wrap_delta(ua[i + 1] - ua[i], periods_a) * 0.5;
                            let start = a.surface.eval(mid_a);
                            let mid = polish_to_both(start, &a.surface, &b.surface, tol);
                            let (ca, _) = a.surface.closest_point(mid);
                            let (cb, _) = b.surface.closest_point(mid);
                            nxyz.push(mid);
                            nua.push(ua[i] + wrap_delta(ca - ua[i], periods_a));
                            nub.push(ub[i] + wrap_delta(cb - ub[i], periods_b));
                        }
                        xyz = nxyz;
                        ua = nua;
                        ub = nub;
                    }
                    result.push(Seam {
                        a: a.index,
                        b: b.index,
                        xyz,
                        uv_a: ua,
                        uv_b: ub,
                    });
                }
            }
        }
    }
    // Drop duplicate seam pieces: the intersector can return the same curve
    // arc twice as two branches (same face pair, same endpoints, midpoints
    // coincident to within marching error). Kept twice, the duplicate arc
    // forms a zero-width lens with itself: chains join the two copies into a
    // closed sliver loop, the wrong region is kept on both neighbouring
    // faces, and every segment of the arc is overused at stitch. A genuine
    // pair of arcs between the same junctions (a lens) has midpoints separated
    // by the lens width, far above the deduplication threshold.
    {
        let mut kept: Vec<Seam> = Vec::with_capacity(result.len());
        for seam in result {
            let mid = seam.xyz[seam.xyz.len() / 2];
            let first = seam.xyz[0];
            let last = *seam.xyz.last().expect("non-empty");
            let duplicate = kept.iter().any(|other: &Seam| {
                if other.a != seam.a || other.b != seam.b {
                    return false;
                }
                let other_first = other.xyz[0];
                let other_last = *other.xyz.last().expect("non-empty");
                let ends_match = (other_first.distance(first) <= 0.05
                    && other_last.distance(last) <= 0.05)
                    || (other_first.distance(last) <= 0.05 && other_last.distance(first) <= 0.05);
                let other_mid = other.xyz[other.xyz.len() / 2];
                ends_match && other_mid.distance(mid) <= tol.len * 10_000.0
            });
            if !duplicate {
                kept.push(seam);
            }
        }
        result = kept;
    }
    // Unify seam endpoints that meet at a point on a face loop but were
    // computed by independent traces (or snapped inconsistently): the
    // per-segment snap above can send two sides of the same junction to
    // adjacent loop sample vertices when their loop projections straddle
    // the midpoint between samples, leaving the loop segment between
    // those vertices in no retained piece (and the connecting jump edge
    // in exactly one), which the stitch reports as unpaired edges.
    // Cluster endpoints within the usual boundary band and replace each
    // cluster by the loop sample nearest its centroid (falling back to
    // the centroid off-loop), so every face meeting at the junction
    // shares one identical point.
    // Fixed junction band: independent traces meeting at a junction (e.g.
    // where a seam crosses a box edge on a curved face) can disagree by
    // ~0.01 mm along the edge, above the old 0.01 band; 0.012 mm covers
    // those while staying below the separation of distinct junctions that
    // converge near a pole (~0.017 mm in corpus cases).
    let band = tol.len * 12_000.0;
    // Robust end step of a seam piece: the largest of the first/last few
    // segment lengths at that end. The single adjacent segment is unreliable
    // (a cut landing near a trace point, or densification, leaves a short
    // final segment), which underestimates the marching step several-fold.
    let robust_end_step = |xyz: &[Vec3], at_start: bool| -> f64 {
        if xyz.len() < 2 {
            return 0.0;
        }
        let mut best = 0.0_f64;
        if at_start {
            for pair in xyz.iter().take(4).zip(xyz.iter().skip(1).take(3)) {
                best = best.max(pair.0.distance(*pair.1));
            }
        } else {
            let start = xyz.len().saturating_sub(4);
            for pair in xyz[start..].windows(2) {
                best = best.max(pair[0].distance(pair[1]));
            }
        }
        best
    };
    let mut endpoints: Vec<(usize, usize, Vec3, f64)> = Vec::new();
    for (seam_index, seam) in result.iter().enumerate() {
        endpoints.push((seam_index, 0, seam.xyz[0], robust_end_step(&seam.xyz, true)));
        let last = seam.xyz.len() - 1;
        endpoints.push((
            seam_index,
            last,
            seam.xyz[last],
            robust_end_step(&seam.xyz, false),
        ));
    }
    // Cluster endpoints that are the same junction computed by independent
    // traces. The gap between two sides can reach ~2 marching steps (each
    // trace stops a step short, e.g. where the intersector's branch breaks
    // at a parameter seam and the next branch resumes a step later), far
    // above the fixed boundary band, so the threshold scales with the
    // robust end steps of the two pieces: 2*(step_i + step_j) covers a
    // two-step gap when both steps are densified (half-step) samples.
    let mut parent: Vec<usize> = (0..endpoints.len()).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            let next = parent[x];
            parent[x] = parent[next];
            x = next;
        }
        x
    }
    // Whether two endpoints lie near the same segment of a shared face's
    // loop (within a few loop samples). Genuine junction endpoints (branch
    // breaks at a parameter seam, independent traces meeting at a rim/edge
    // crossing) sit on the same loop segment; distinct junctions that merely
    // lie near each other in space (e.g. several crossings converging at a
    // sphere pole, on different loop edges) sit on different segments.
    let same_loop_segment_nearby = |i: usize, j: usize| -> bool {
        let seam_i = &result[endpoints[i].0];
        let seam_j = &result[endpoints[j].0];
        let faces_i = [(0usize, seam_i.a), (1usize, seam_i.b)];
        let faces_j = [(0usize, seam_j.a), (1usize, seam_j.b)];
        for (solid, face_idx) in faces_i {
            if !faces_j.contains(&(solid, face_idx)) {
                continue;
            }
            let loop_xyz: &[Vec3] = if solid == 0 {
                &faces_a[face_idx].loop_xyz
            } else {
                &faces_b[face_idx].loop_xyz
            };
            if loop_xyz.len() < 2 {
                continue;
            }
            // Segment identity key: unordered quantized endpoints. The two
            // traversals of a periodic seam edge (loop segments at opposite
            // ends of the loop) share this key although their indices are a
            // half-loop apart; a branch break on the seam line puts its two
            // endpoints on those two copies.
            let seg_key = |seg: usize| {
                let quantize = |p: Vec3| {
                    (
                        (p.x * 1e6).round() as i64,
                        (p.y * 1e6).round() as i64,
                        (p.z * 1e6).round() as i64,
                    )
                };
                let a = quantize(loop_xyz[seg]);
                let b = quantize(loop_xyz[(seg + 1) % loop_xyz.len()]);
                if a <= b { (a, b) } else { (b, a) }
            };
            let closest_segment = |point: Vec3| -> (usize, f64) {
                let mut best = (0usize, f64::INFINITY);
                for seg in 0..loop_xyz.len() {
                    let a = loop_xyz[seg];
                    let b = loop_xyz[(seg + 1) % loop_xyz.len()];
                    let ab = b - a;
                    let len2 = ab.dot(ab);
                    let t = if len2 == 0.0 {
                        0.0
                    } else {
                        ((point - a).dot(ab) / len2).clamp(0.0, 1.0)
                    };
                    let d = point.distance(a + ab * t);
                    if d < best.1 {
                        best = (seg, d);
                    }
                }
                best
            };
            let (seg_i, dist_i) = closest_segment(endpoints[i].2);
            let (seg_j, dist_j) = closest_segment(endpoints[j].2);
            if dist_i > 0.04 || dist_j > 0.04 {
                continue;
            }
            if seg_key(seg_i) == seg_key(seg_j) {
                return true;
            }
            let nseg = loop_xyz.len();
            let apart = seg_i.abs_diff(seg_j);
            if apart.min(nseg - apart) <= 8 {
                return true;
            }
        }
        false
    };
    for i in 0..endpoints.len() {
        for j in (i + 1)..endpoints.len() {
            // The step-scaled allowance is capped: distinct junctions can lie
            // close together near a shared vertex (e.g. several seams
            // converging at a sphere pole, or crossing the same loop edge
            // twice in quick succession), and merging those collapses the
            // seam/loop segment between them. Genuine branch-break gaps are
            // a couple of marching steps (~0.03 mm at corpus scale), well
            // under the cap; uncapped step scaling merged pole junctions.
            // Above the fixed band, merging additionally requires both
            // endpoints to lie near the same segment of a shared face loop
            // AND to be continuations of one seam curve (endpoint tangents
            // anti-aligned: arriving direction of one is the departing
            // direction of the other). Distinct junctions near a pole sit on
            // the same loop segment neighbourhood but belong to crossing
            // curves whose tangents are not continuations of each other.
            let distance = endpoints[i].2.distance(endpoints[j].2);
            let threshold = band.max((2.0 * (endpoints[i].3 + endpoints[j].3)).min(0.04));
            let continuation = |x: usize, y: usize| -> bool {
                let seam_x = &result[endpoints[x].0];
                let seam_y = &result[endpoints[y].0];
                let outward = |seam: &Seam, point_idx: usize| -> Option<Vec3> {
                    if seam.xyz.len() < 2 {
                        return None;
                    }
                    let endpoint = seam.xyz[point_idx];
                    let neighbour = if point_idx == 0 {
                        seam.xyz[1]
                    } else {
                        seam.xyz[seam.xyz.len() - 2]
                    };
                    (endpoint - neighbour).normalized()
                };
                match (
                    outward(seam_x, endpoints[x].1),
                    outward(seam_y, endpoints[y].1),
                ) {
                    (Some(a), Some(b)) => -a.dot(b) >= 0.7,
                    _ => false,
                }
            };
            if distance <= band
                || (distance <= threshold && same_loop_segment_nearby(i, j) && continuation(i, j))
            {
                let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                if ri != rj {
                    parent[ri] = rj;
                }
            }
        }
    }
    let mut cluster_map: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for i in 0..endpoints.len() {
        let root = find(&mut parent, i);
        cluster_map.entry(root).or_default().push(i);
    }
    let clusters: Vec<Vec<usize>> = cluster_map.into_values().collect();
    let reanchor = |old_uv: Vec2,
                    face: &FaceData,
                    canonical: Vec3,
                    periods: (Option<f64>, Option<f64>)|
     -> Vec2 {
        // Prefer the loop's own uv copy when the canonical point is a
        // loop sample of this face (exact copy, pole-safe); otherwise
        // invert the canonical point and re-anchor by whole periods.
        let mut best: Option<(f64, Vec2)> = None;
        for (&loop_point, &loop_uv) in face.loop_xyz.iter().zip(&face.loop_uv) {
            let distance = loop_point.distance(canonical);
            if best.is_none_or(|(current, _)| distance < current) {
                best = Some((distance, loop_uv));
            }
        }
        if let Some((distance, loop_uv)) = best
            && distance <= tol.len * 10.0
        {
            return loop_uv;
        }
        let (raw, _) = face.surface.closest_point(canonical);
        old_uv + wrap_delta(raw - old_uv, periods)
    };
    for cluster in &clusters {
        if cluster.len() < 2 {
            continue;
        }
        let centroid = cluster
            .iter()
            .fold(Vec3::ZERO, |sum, &index| sum + endpoints[index].2)
            / cluster.len() as f64;
        if cluster
            .iter()
            .all(|&index| endpoints[index].2.distance(centroid) <= tol.len)
        {
            continue; // already one welded point
        }
        // Canonical point: loop sample nearest the centroid among the
        // loops of the faces involved in this cluster, if one is
        // within the band; otherwise the centroid itself.
        let mut canonical = (f64::INFINITY, centroid);
        for &index in cluster {
            let seam = &result[endpoints[index].0];
            for face in [&faces_a[seam.a], &faces_b[seam.b]] {
                for &loop_point in &face.loop_xyz {
                    let distance = loop_point.distance(centroid);
                    if distance < canonical.0 {
                        canonical = (distance, loop_point);
                    }
                }
            }
        }
        let loop_sample_canonical = canonical.0 <= band;
        let canonical = if loop_sample_canonical {
            canonical.1
        } else {
            centroid
        };
        // The centroid (or nearest loop sample) sits off every incident
        // surface by up to half the endpoints' disagreement, which insets
        // each incident face's ring vertex from the true junction and
        // cuts a triangular sliver from every face at the junction. The
        // true junction lies on all incident surfaces, so polish the
        // canonical point onto them by alternating projections. Keep the
        // unpolished point unless the polish converges nearby *and*
        // stays within the cluster's own span of the centroid: a polish
        // that leaves the span has converged to a different junction
        // (clusters near a pole can contain several), and adopting it
        // would collapse the segment between the junctions.
        let canonical = {
            let mut surfaces: Vec<SurfaceGeom> = Vec::new();
            for &index in cluster {
                let seam = &result[endpoints[index].0];
                for surface in [faces_a[seam.a].surface, faces_b[seam.b].surface] {
                    if !surfaces.contains(&surface) {
                        surfaces.push(surface);
                    }
                }
            }
            let mut p = canonical;
            for _ in 0..256 {
                let mut movement = 0.0f64;
                for surface in &surfaces {
                    let q = surface.eval(surface.closest_point(p).0);
                    movement = movement.max(q.distance(p));
                    p = q;
                }
                if movement <= tol.len * 0.001 {
                    break;
                }
            }
            let converged = surfaces
                .iter()
                .all(|surface| surface.closest_point(p).1 <= tol.len * 0.1);
            let cluster_radius = cluster
                .iter()
                .map(|&index| endpoints[index].2.distance(centroid))
                .fold(0.0f64, f64::max);
            // The polished point must stay within the cluster's own
            // disagreement scale of the centroid: a polish that travels
            // much farther than the endpoints disagree has converged to
            // a different junction, and adopting it breaks the stitch.
            // A loop-sample canonical is additionally an exact vertex of
            // the incident loop samplings, so it is trusted only when it
            // already lies within the cluster span of the centroid (the
            // endpoints' own estimates bracket the junction there);
            // a loop sample farther out is a neighbouring loop vertex,
            // not this junction, and moving the junction onto it (or
            // off it along the seam curve) breaks the stitch.
            let accept = converged
                && p.distance(canonical) <= band
                && p.distance(centroid) <= cluster_radius + tol.len * 1_000.0
                && (!loop_sample_canonical
                    || canonical.distance(centroid) <= cluster_radius + tol.len * 100.0)
                // A loop-sample canonical is an exact shared vertex of the
                // incident loop samplings: polishing it by more than a
                // hair breaks welding against neighbouring loop walks
                // (which keep the sample point verbatim).
                && (!loop_sample_canonical || p.distance(canonical) <= tol.len * 10.0);
            if accept { p } else { canonical }
        };
        for &index in cluster {
            let (seam_index, point_index, _, _) = endpoints[index];
            let seam = &mut result[seam_index];
            let (face_a_index, face_b_index) = (seam.a, seam.b);
            seam.xyz[point_index] = canonical;
            let face_a = &faces_a[face_a_index];
            let face_b = &faces_b[face_b_index];
            let old_a = seam.uv_a[point_index];
            let old_b = seam.uv_b[point_index];
            seam.uv_a[point_index] = reanchor(old_a, face_a, canonical, face_a.surface.periods());
            seam.uv_b[point_index] = reanchor(old_b, face_b, canonical, face_b.surface.periods());
        }
    }
    Ok(result)
}

/// Insert `face`'s loop sample points that lie on a seam piece into the piece.
///
/// Where a seam runs along a loop edge (for example a cylinder rim circle),
/// both sides must share identical points: the neighbouring face's ring is
/// sampled from its loop, so the seam has to carry those exact samples or the
/// stitch cannot pair the two samplings of the same curve at model tolerance.
fn absorb_loop_points(
    xyz: &mut Vec<Vec3>,
    uv_a: &mut Vec<Vec2>,
    uv_b: &mut Vec<Vec2>,
    face: &FaceData,
    is_a: bool,
    tol: Tol,
    other_periods: (Option<f64>, Option<f64>),
) {
    if xyz.len() < 2 {
        return;
    }
    let mut lo = xyz[0];
    let mut hi = xyz[0];
    for &point in xyz.iter() {
        lo = lo.min(point);
        hi = hi.max(point);
    }
    // Precomputed segment bounds for the rejection prefilter.
    let segment_bounds: Vec<(Vec3, f64)> = (0..xyz.len() - 1)
        .map(|k| {
            (
                (xyz[k] + xyz[k + 1]) * 0.5,
                xyz[k].distance(xyz[k + 1]) * 0.5,
            )
        })
        .collect();
    // (segment index, parameter along it, 3D point, exact uv in `face`)
    let mut insertions: Vec<(usize, f64, Vec3, Vec2)> = Vec::new();
    for (&point, &luv) in face.loop_xyz.iter().zip(&face.loop_uv) {
        if point.x < lo.x - tol.len
            || point.x > hi.x + tol.len
            || point.y < lo.y - tol.len
            || point.y > hi.y + tol.len
            || point.z < lo.z - tol.len
            || point.z > hi.z + tol.len
        {
            continue;
        }
        let chain_uv: &[Vec2] = if is_a { uv_a } else { uv_b };
        let mut best: Option<(f64, usize, f64)> = None;
        let mut best_uv: Option<(f64, usize, f64)> = None;
        for k in 0..xyz.len() - 1 {
            let (p0, p1) = (xyz[k], xyz[k + 1]);
            let (midpoint, half) = segment_bounds[k];
            let reach = half + tol.len;
            if point.distance_squared(midpoint) > reach * reach {
                continue;
            }
            let segment = p1 - p0;
            let length2 = segment.length_squared();
            let t = if length2 == 0.0 {
                0.0
            } else {
                ((point - p0).dot(segment) / length2).clamp(0.0, 1.0)
            };
            let distance2 = point.distance_squared(p0 + segment * t);
            if best.is_none_or(|(current, _, _)| distance2 < current) {
                best = Some((distance2, k, t));
            }
            // Same test in this face's parameter space: a loop point on the
            // seam's own curve lies on the chain there even when the 3D chord
            // sagitta exceeds model tolerance. Wrap-aware: the chain's
            // unwrapped copy may sit a full period away from the loop's copy.
            let (q0, q1) = (chain_uv[k], chain_uv[k + 1]);
            let qsegment = q1 - q0;
            let qlength2 = qsegment.length_squared();
            let delta = plumb_geom::wrap_delta(luv - q0, face.surface.periods());
            let qt = if qlength2 == 0.0 {
                0.0
            } else {
                (delta.dot(qsegment) / qlength2).clamp(0.0, 1.0)
            };
            let qdistance2 = (delta - qsegment * qt).length_squared();
            if best_uv.is_none_or(|(current, _, _)| qdistance2 < current) {
                best_uv = Some((qdistance2, k, qt));
            }
        }
        let uv_tol = UV_ROUNDOFF * 100.0;
        // Re-anchor the loop point's uv to the period copy nearest the seam
        // segment it lands on. Absorbing the loop frame's own copy (which may
        // sit a whole period away from the seam's copy) manufactures a uv
        // jump segment in the seam piece; downstream midpoint densification
        // across that jump then evaluates at the wrong surface location.
        if let Some((distance2, k, t)) = best_uv
            && distance2 <= uv_tol * uv_tol
        {
            let anchored =
                chain_uv[k] + plumb_geom::wrap_delta(luv - chain_uv[k], face.surface.periods());
            insertions.push((k, t, point, anchored));
        } else if let Some((distance2, k, t)) = best
            && distance2 <= tol.len * tol.len
        {
            let anchored =
                chain_uv[k] + plumb_geom::wrap_delta(luv - chain_uv[k], face.surface.periods());
            insertions.push((k, t, point, anchored));
        }
    }
    if insertions.is_empty() {
        return;
    }
    insertions.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)));
    // Snap insertions that land on an existing chain point onto it. The
    // snap band is a quarter of the segment length, not just model
    // tolerance: at a seam crossing the other face's loop sample of the
    // same crossing sits a sample-spacing (a quarter marching step)
    // from the chain endpoint along this face's loop, and inserting it
    // as a new point creates a micro-segment between the two faces'
    // samples of one crossing — used three-plus times at stitch.
    // Snapping keeps the chain's existing (shared) xyz and only adopts
    // the loop uv for this face; the xyz itself moves only within model
    // tolerance.
    let mut pure: Vec<(usize, f64, Vec3, Vec2)> = Vec::new();
    for (k, t, point, luv) in insertions {
        let seg_len = xyz[k].distance(xyz[k + 1]);
        let snap_band = seg_len * 0.25;
        if t < 0.5 && point.distance(xyz[k]) <= snap_band.max(tol.len) {
            if point.distance(xyz[k]) <= tol.len {
                xyz[k] = point;
            }
            if is_a {
                uv_a[k] = luv;
            } else {
                uv_b[k] = luv;
            }
        } else if t >= 0.5 && point.distance(xyz[k + 1]) <= snap_band.max(tol.len) {
            if point.distance(xyz[k + 1]) <= tol.len {
                xyz[k + 1] = point;
            }
            if is_a {
                uv_a[k + 1] = luv;
            } else {
                uv_b[k + 1] = luv;
            }
        } else {
            pure.push((k, t, point, luv));
        }
    }
    if pure.is_empty() {
        return;
    }
    let mut new_xyz = Vec::with_capacity(xyz.len() + pure.len());
    let mut new_a = Vec::with_capacity(uv_a.len() + pure.len());
    let mut new_b = Vec::with_capacity(uv_b.len() + pure.len());
    let mut pure_iter = pure.into_iter().peekable();
    for k in 0..xyz.len() {
        new_xyz.push(xyz[k]);
        new_a.push(uv_a[k]);
        new_b.push(uv_b[k]);
        if k + 1 >= xyz.len() {
            break;
        }
        while let Some(&(seg, t, point, luv)) = pure_iter.peek() {
            if seg != k {
                break;
            }
            pure_iter.next();
            new_xyz.push(point);
            if is_a {
                new_a.push(luv);
                // Wrap-aware: the other face's copies can sit a period apart.
                new_b.push(
                    uv_b[k] + plumb_geom::wrap_delta(uv_b[k + 1] - uv_b[k], other_periods) * t,
                );
            } else {
                new_b.push(luv);
                new_a.push(
                    uv_a[k] + plumb_geom::wrap_delta(uv_a[k + 1] - uv_a[k], other_periods) * t,
                );
            }
        }
    }
    *xyz = new_xyz;
    *uv_a = new_a;
    *uv_b = new_b;
}

/// A chain of seam pieces in one face's parameter space, with the 3D point of
/// every parameter-space vertex.
struct Chain {
    uv: Vec<Vec2>,
    xyz: Vec<Vec3>,
    closed: bool,
}

/// Best whole-period shift bringing `[lo, hi]` closest to
/// `[frame_min, frame_max]`: returns `(shift, excursion)`.
fn best_frame_shift(lo: f64, hi: f64, frame_min: f64, frame_max: f64, period: f64) -> (f64, f64) {
    let centre = (lo + hi) * 0.5;
    let base_k = ((frame_min + frame_max) * 0.5 - centre) / period;
    let mut best: Option<(f64, f64)> = None; // (excursion, shift)
    for dk in -1..=1 {
        let shift = (base_k.round() + dk as f64) * period;
        let exc = (frame_min - (lo + shift))
            .max((hi + shift) - frame_max)
            .max(0.0);
        if best.is_none_or(|(b, _)| exc < b) {
            best = Some((exc, shift));
        }
    }
    let (exc, shift) = best.expect("three candidates");
    (shift, exc)
}

fn uv_get(p: Vec2, dim: usize) -> f64 {
    if dim == 0 { p.x } else { p.y }
}

fn uv_set(p: &mut Vec2, dim: usize, value: f64) {
    if dim == 0 {
        p.x = value;
    } else {
        p.y = value;
    }
}

fn chains_for_face(face: &FaceData, seams: &[Seam], tol: Tol) -> Vec<Chain> {
    // Seam polylines of this face.
    let mut segments: Vec<(Vec<Vec2>, Vec<Vec3>)> = Vec::new();
    for seam in seams {
        // A seam belongs to exactly the two faces it was traced between.
        let belongs = if face.solid == 0 {
            seam.a == face.index
        } else {
            seam.b == face.index
        };
        if !belongs {
            continue;
        }
        let uv = if face.solid == 0 {
            &seam.uv_a
        } else {
            &seam.uv_b
        };
        if uv.len() >= 2 {
            segments.push((uv.clone(), seam.xyz.clone()));
        }
    }
    // Joining threshold: the marching trace stops before returning to its
    // seed, so two segments of one curve can end ~1.5 marching steps apart —
    // far above model tolerance in uv. Join at step scale (raw uv distance
    // or xyz distance within twice the larger local step), choosing the
    // nearest candidate rather than the first within threshold.
    // Robust end step: max of the first/last up-to-3 segment lengths. The
    // single adjacent segment can be a short remainder (a cut landing near
    // a trace point), underestimating the marching step several-fold and
    // rejecting genuine joins across a two-step gap.
    let local_step_uv = |uv: &[Vec2], at_start: bool| -> f64 {
        if uv.len() < 2 {
            return 0.0;
        }
        // Period-aware: consecutive copies can sit a whole period apart in
        // raw uv (a seam-copy junction between joined pieces, or an endpoint
        // snapped to the loop frame's copy). The raw distance of such a
        // segment is ~one period, which would inflate the join threshold in
        // `join_score` by orders of magnitude and glue unrelated seam pieces
        // whose endpoints merely lie within a period in uv.
        let periods = face.surface.periods();
        let step = |a: Vec2, b: Vec2| plumb_geom::wrap_delta(b - a, periods).length();
        let mut best = 0.0_f64;
        if at_start {
            for pair in uv.iter().take(4).zip(uv.iter().skip(1).take(3)) {
                best = best.max(step(*pair.0, *pair.1));
            }
        } else {
            let start = uv.len().saturating_sub(4);
            for pair in uv[start..].windows(2) {
                best = best.max(step(pair[0], pair[1]));
            }
        }
        best
    };
    let local_step_xyz = |xyz: &[Vec3], at_start: bool| -> f64 {
        if xyz.len() < 2 {
            return 0.0;
        }
        let mut best = 0.0_f64;
        if at_start {
            for pair in xyz.iter().take(4).zip(xyz.iter().skip(1).take(3)) {
                best = best.max(pair.0.distance(*pair.1));
            }
        } else {
            let start = xyz.len().saturating_sub(4);
            for pair in xyz[start..].windows(2) {
                best = best.max(pair[0].distance(pair[1]));
            }
        }
        best
    };
    let join_score = |a_uv: Vec2,
                      a_xyz: Vec3,
                      a_step_uv: f64,
                      a_step_xyz: f64,
                      b_uv: Vec2,
                      b_xyz: Vec3,
                      b_step_uv: f64,
                      b_step_xyz: f64|
     -> Option<f64> {
        // Period-aware: seam pieces are aligned to the loop frame
        // independently, so copies meeting at a join can differ by a whole
        // period in uv while being the same surface point.
        let duv = plumb_geom::wrap_delta(a_uv - b_uv, face.surface.periods()).length();
        let dxyz = a_xyz.distance(b_xyz);
        // Steps are measured on densified seams (half the trace step), so
        // the join allowance is 4x here to keep the trace-step allowance.
        let uv_ok = duv <= 4.0 * a_step_uv.max(b_step_uv).max(tol.len);
        let xyz_ok = dxyz <= 4.0 * a_step_xyz.max(b_step_xyz).max(tol.len);
        if uv_ok || xyz_ok {
            Some(duv + dxyz)
        } else {
            None
        }
    };
    let mut used = vec![false; segments.len()];
    let mut chains = Vec::new();
    for start in 0..segments.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let (mut uv, mut xyz) = segments[start].clone();
        // Extend forward. A candidate endpoint that matches the chain
        // head with a strictly better score than it matches the tail
        // is deferred to the backward extension below: when a short
        // segment's far endpoint lies within joining threshold of the
        // next segment's junction (a two-step fragment between two
        // loop crossings), greedy forward extension would otherwise
        // consume that segment at the wrong end and leave this chain
        // with a doubled-back spur ending at the fragment's near
        // endpoint.
        loop {
            let tail = *uv.last().expect("non-empty");
            let tail_xyz = *xyz.last().expect("non-empty");
            let tail_step_uv = local_step_uv(&uv, false);
            let tail_step_xyz = local_step_xyz(&xyz, false);
            let head = uv[0];
            let head_xyz = xyz[0];
            // A chain whose ends already meet in xyz is a closed loop; joining
            // another closed loop to it at a junction that does not actually
            // meet (gap > tol) merges two distinct seam curves whose seed
            // endpoints merely lie within joining threshold (e.g. coaxial
            // circles 0.17 mm apart at the same angle), folding both into one
            // chain and leaving the strip between them in the wrong region.
            let chain_closed_xyz = head_xyz.distance(tail_xyz) <= tol.len;
            let chain_head_step_uv = local_step_uv(&uv, true);
            let chain_head_step_xyz = local_step_xyz(&xyz, true);
            let mut cands: Vec<(f64, usize, bool, f64)> = Vec::new();
            let dir_in_fwd = if xyz.len() >= 2 {
                (xyz[xyz.len() - 1] - xyz[xyz.len() - 2])
                    .normalized()
                    .unwrap_or(Vec3::ZERO)
            } else {
                Vec3::ZERO
            };
            for (index, (candidate, candidate_xyz)) in segments.iter().enumerate() {
                if used[index] {
                    continue;
                }
                let head_step_uv = local_step_uv(candidate, true);
                let head_step_xyz = local_step_xyz(candidate_xyz, true);
                let tail_step_uv_c = local_step_uv(candidate, false);
                let tail_step_xyz_c = local_step_xyz(candidate_xyz, false);
                let candidate_closed_xyz =
                    candidate_xyz[0].distance(*candidate_xyz.last().expect("non-empty")) <= tol.len;
                if !(chain_closed_xyz
                    && candidate_closed_xyz
                    && tail_xyz.distance(candidate_xyz[0]) > tol.len)
                    && let Some(score) = join_score(
                        tail,
                        tail_xyz,
                        tail_step_uv,
                        tail_step_xyz,
                        candidate[0],
                        candidate_xyz[0],
                        head_step_uv,
                        head_step_xyz,
                    )
                {
                    // Same candidate endpoint against the chain head:
                    // a strictly better score there means this segment
                    // belongs at the head, not the tail.
                    let opposite = join_score(
                        head,
                        head_xyz,
                        chain_head_step_uv,
                        chain_head_step_xyz,
                        candidate[0],
                        candidate_xyz[0],
                        head_step_uv,
                        head_step_xyz,
                    );
                    if opposite.is_none_or(|opposite_score| opposite_score >= score) {
                        let dir_out = if candidate_xyz.len() >= 2 {
                            (candidate_xyz[1] - candidate_xyz[0])
                                .normalized()
                                .unwrap_or(Vec3::ZERO)
                        } else {
                            Vec3::ZERO
                        };
                        cands.push((score, index, false, dir_in_fwd.dot(dir_out)));
                    }
                }
                let candidate_closed_xyz =
                    candidate_xyz[0].distance(*candidate_xyz.last().expect("non-empty")) <= tol.len;
                if !(chain_closed_xyz
                    && candidate_closed_xyz
                    && tail_xyz.distance(*candidate_xyz.last().expect("non-empty")) > tol.len)
                    && let Some(score) = join_score(
                        tail,
                        tail_xyz,
                        tail_step_uv,
                        tail_step_xyz,
                        *candidate.last().expect("non-empty"),
                        *candidate_xyz.last().expect("non-empty"),
                        tail_step_uv_c,
                        tail_step_xyz_c,
                    )
                {
                    let opposite = join_score(
                        head,
                        head_xyz,
                        chain_head_step_uv,
                        chain_head_step_xyz,
                        *candidate.last().expect("non-empty"),
                        *candidate_xyz.last().expect("non-empty"),
                        tail_step_uv_c,
                        tail_step_xyz_c,
                    );
                    if opposite.is_none_or(|opposite_score| opposite_score >= score) {
                        let dir_out = if candidate_xyz.len() >= 2 {
                            (candidate_xyz[candidate_xyz.len() - 2]
                                - candidate_xyz[candidate_xyz.len() - 1])
                                .normalized()
                                .unwrap_or(Vec3::ZERO)
                        } else {
                            Vec3::ZERO
                        };
                        cands.push((score, index, true, dir_in_fwd.dot(dir_out)));
                    }
                }
            }
            // Choose among near-best candidates by direction continuity: at a
            // junction where several segment endpoints coincide (score ~0 for
            // all of them after endpoint unification), distance alone cannot
            // tell which segment continues this chain -- the straight-through
            // segment (dot ~ +1) must win over a segment that doubles back
            // along a lens arc to the same junction (dot ~ -1), which would
            // leave the chain ending at an interior junction point.
            let chosen = if cands.is_empty() {
                None
            } else {
                let min_score = cands.iter().map(|c| c.0).fold(f64::INFINITY, f64::min);
                let threshold = min_score + 1e-9; // numeric-const: exact ties only (coincident junction endpoints)
                cands
                    .iter()
                    .filter(|c| c.0 <= threshold)
                    .max_by(|a, b| {
                        a.3.total_cmp(&b.3)
                            .then(b.0.total_cmp(&a.0))
                            .then(b.1.cmp(&a.1))
                    })
                    .map(|&(_, i, r, _)| (i, r))
            };
            let Some((index, reversed)) = chosen else {
                break;
            };
            let (candidate, candidate_xyz) = &segments[index];
            // Skip the junction point only when it coincides with the
            // current tail within model tolerance. At a seed-gap join the
            // candidate's first point is a genuine trace point a marching
            // step away; dropping it would lose that vertex on this face
            // while the neighbouring face keeps it.
            let junction_xyz = if reversed {
                *candidate_xyz.last().expect("non-empty")
            } else {
                candidate_xyz[0]
            };
            let skip_junction = tail_xyz.distance(junction_xyz) <= tol.len;
            if reversed {
                uv.extend(
                    candidate
                        .iter()
                        .rev()
                        .skip(if skip_junction { 1 } else { 0 }),
                );
                xyz.extend(
                    candidate_xyz
                        .iter()
                        .rev()
                        .skip(if skip_junction { 1 } else { 0 }),
                );
            } else {
                uv.extend(candidate.iter().skip(if skip_junction { 1 } else { 0 }));
                xyz.extend(candidate_xyz.iter().skip(if skip_junction { 1 } else { 0 }));
            }
            used[index] = true;
        }
        // Extend backward.
        loop {
            let head = uv[0];
            let head_xyz = xyz[0];
            let chain_closed_xyz = head_xyz.distance(*xyz.last().expect("non-empty")) <= tol.len;
            let head_step_uv = local_step_uv(&uv, true);
            let head_step_xyz = local_step_xyz(&xyz, true);
            let mut cands: Vec<(f64, usize, bool, f64)> = Vec::new();
            let dir_head = if xyz.len() >= 2 {
                (xyz[1] - xyz[0]).normalized().unwrap_or(Vec3::ZERO)
            } else {
                Vec3::ZERO
            };
            for (index, (candidate, candidate_xyz)) in segments.iter().enumerate() {
                if used[index] {
                    continue;
                }
                let tail_step_uv_c = local_step_uv(candidate, false);
                let tail_step_xyz_c = local_step_xyz(candidate_xyz, false);
                let candidate_closed_xyz =
                    candidate_xyz[0].distance(*candidate_xyz.last().expect("non-empty")) <= tol.len;
                if !(chain_closed_xyz
                    && candidate_closed_xyz
                    && head_xyz.distance(*candidate_xyz.last().expect("non-empty")) > tol.len)
                    && let Some(score) = join_score(
                        head,
                        head_xyz,
                        head_step_uv,
                        head_step_xyz,
                        *candidate.last().expect("non-empty"),
                        *candidate_xyz.last().expect("non-empty"),
                        tail_step_uv_c,
                        tail_step_xyz_c,
                    )
                {
                    let dir_out = if candidate_xyz.len() >= 2 {
                        (candidate_xyz[candidate_xyz.len() - 1]
                            - candidate_xyz[candidate_xyz.len() - 2])
                            .normalized()
                            .unwrap_or(Vec3::ZERO)
                    } else {
                        Vec3::ZERO
                    };
                    cands.push((score, index, true, dir_out.dot(dir_head)));
                }
                let head_step_uv_c = local_step_uv(candidate, true);
                let head_step_xyz_c = local_step_xyz(candidate_xyz, true);
                let candidate_closed_xyz =
                    candidate_xyz[0].distance(*candidate_xyz.last().expect("non-empty")) <= tol.len;
                if !(chain_closed_xyz
                    && candidate_closed_xyz
                    && head_xyz.distance(candidate_xyz[0]) > tol.len)
                    && let Some(score) = join_score(
                        head,
                        head_xyz,
                        head_step_uv,
                        head_step_xyz,
                        candidate[0],
                        candidate_xyz[0],
                        head_step_uv_c,
                        head_step_xyz_c,
                    )
                {
                    let dir_out = if candidate_xyz.len() >= 2 {
                        (candidate_xyz[0] - candidate_xyz[1])
                            .normalized()
                            .unwrap_or(Vec3::ZERO)
                    } else {
                        Vec3::ZERO
                    };
                    cands.push((score, index, false, dir_out.dot(dir_head)));
                }
            }
            let chosen = if cands.is_empty() {
                None
            } else {
                let min_score = cands.iter().map(|c| c.0).fold(f64::INFINITY, f64::min);
                let threshold = min_score + 1e-9; // numeric-const: exact ties only (coincident junction endpoints)
                cands
                    .iter()
                    .filter(|c| c.0 <= threshold)
                    .max_by(|a, b| {
                        a.3.total_cmp(&b.3)
                            .then(b.0.total_cmp(&a.0))
                            .then(b.1.cmp(&a.1))
                    })
                    .map(|&(_, i, r, _)| (i, r))
            };
            let Some((index, reversed)) = chosen else {
                break;
            };
            let (candidate, candidate_xyz) = &segments[index];
            // `reversed` marks a tail match: the candidate's tail sits at the
            // current head, so it prepends as-is (its tail joins the head).
            // A head match prepends reversed (its head joins the head). (The
            // pre-rewrite code had these two swapped, corrupting the chain
            // order whenever backward extension joined via a tail match.)
            let (mut new_uv, mut new_xyz) = if reversed {
                (candidate.clone(), candidate_xyz.clone())
            } else {
                (
                    candidate.iter().rev().copied().collect::<Vec<_>>(),
                    candidate_xyz.iter().rev().copied().collect::<Vec<_>>(),
                )
            };
            // As forward: keep the current head point unless it coincides
            // with the junction point within model tolerance.
            let junction_xyz = if reversed {
                *candidate_xyz.last().expect("non-empty")
            } else {
                candidate_xyz[0]
            };
            let skip_junction = head_xyz.distance(junction_xyz) <= tol.len;
            new_uv.extend(uv.iter().skip(if skip_junction { 1 } else { 0 }));
            new_xyz.extend(xyz.iter().skip(if skip_junction { 1 } else { 0 }));
            uv = new_uv;
            xyz = new_xyz;
            used[index] = true;
        }
        // Make the joined chain continuous in uv: each seam piece was
        // aligned to the loop frame independently, so at a join (or at an
        // absorbed loop point) consecutive copies can differ by a whole
        // period. Left as is, that manufactures a spurious segment across
        // the uv rectangle (from u=0 to u=2pi at constant v), which the
        // split below treats as a real chord and produces pinched,
        // duplicated pieces. Shift whole periods only, so (uv, xyz)
        // pairing is preserved.
        let periods = face.surface.periods();
        for index in 1..uv.len() {
            uv[index] = uv[index - 1] + plumb_geom::wrap_delta(uv[index] - uv[index - 1], periods);
        }
        // A chain whose ends lie on the face boundary is a chord, even when the
        // two ends are the same 3D point (the two sides of a periodic seam).
        // Otherwise it closes on itself when its ends meet within a marching
        // step.
        let band = tol.len * 10_000.0;
        let first_boundary = distance_to_loop_periodic(uv[0], &face.loop_uv, periods) <= band;
        let last_boundary =
            distance_to_loop_periodic(*uv.last().expect("non-empty"), &face.loop_uv, periods)
                <= band;
        // Closure is tested like-with-like in both metrics against the
        // LOCAL steps at the chain ends: the trace stops up to ~1.5 marching
        // steps short of its seed, uv steps are not millimetres (comparing
        // an xyz gap to a uv step misjudges closure on large-radius
        // surfaces), and a max-step over the whole chain would let one
        // frame-jump segment mask a genuine gap.
        let step_uv = local_step_uv(&uv, true).max(local_step_uv(&uv, false));
        let step_xyz = if xyz.len() >= 2 {
            xyz[0]
                .distance(xyz[1])
                .max(xyz[xyz.len() - 1].distance(xyz[xyz.len() - 2]))
        } else {
            0.0
        };
        let gap_uv = uv[0].distance(*uv.last().expect("non-empty"));
        let gap_xyz = xyz[0].distance(*xyz.last().expect("non-empty"));
        // A chain spanning a full period in a periodic direction is a chord
        // in the loop frame (it wraps the seam), not a closed interior loop,
        // even though its ends meet in 3D.
        let wraps_period = |dim: u8, period: Option<f64>| -> bool {
            let Some(period) = period else {
                return false;
            };
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for point in &uv {
                let value = if dim == 0 { point.x } else { point.y };
                lo = lo.min(value);
                hi = hi.max(value);
            }
            hi - lo >= period * 0.999
        };
        // Ends that coincide in the continuous uv frame and in xyz close
        // on themselves even when the meeting point lies on the seam line
        // (which `distance_to_loop_periodic` reports as boundary, since the
        // loop rectangle's seam edges are part of the loop): a small loop
        // straddling the seam is a closed loop, not a chord. A genuine
        // chord has distinct endpoints (gap_xyz large), and a seam circle
        // has gap_uv of a full period, so both stay chords.
        let ends_coincide =
            gap_uv <= step_uv.max(tol.len) * 2.0 && gap_xyz <= step_xyz.max(tol.len) * 2.0;
        let mut closed = uv.len() > 2
            && (!(first_boundary && last_boundary) || ends_coincide)
            && !wraps_period(0, periods.0)
            && !wraps_period(1, periods.1)
            && (gap_uv <= step_uv.max(tol.len) * 4.0 || gap_xyz <= step_xyz.max(tol.len) * 4.0);
        // A closed loop is only usable as an interior hole when, after the
        // best whole-period shift per periodic dimension, it lies inside
        // the loop frame. A loop straddling a seam (a torus has both
        // periodic dimensions, and a rotated seam loop commonly crosses
        // both) is torn in the frame: its points sit in two period copies
        // and the hole/centroid tests run on a self-crossing polygon.
        // Demote such loops to open chains; the open branch cuts them
        // into in-frame sub-chains at the frame edges. Kept loops are
        // shifted into the frame copy that contains them.
        if closed {
            let mut shifts = [0.0_f64; 2];
            let mut demote = false;
            for (dim, period_opt) in [(0_usize, periods.0), (1_usize, periods.1)] {
                let period = match period_opt {
                    Some(period) => period,
                    None => continue,
                };
                let frame_min = face
                    .loop_uv
                    .iter()
                    .map(|p| uv_get(*p, dim))
                    .fold(f64::INFINITY, f64::min);
                let frame_max = face
                    .loop_uv
                    .iter()
                    .map(|p| uv_get(*p, dim))
                    .fold(f64::NEG_INFINITY, f64::max);
                if frame_max - frame_min < period * 0.5 {
                    continue;
                }
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                for point in &uv {
                    lo = lo.min(uv_get(*point, dim));
                    hi = hi.max(uv_get(*point, dim));
                }
                let (shift, exc) = best_frame_shift(lo, hi, frame_min, frame_max, period);
                if exc > 0.05 {
                    demote = true;
                } else {
                    shifts[dim] = shift;
                }
            }
            if demote {
                closed = false;
            } else {
                for point in &mut uv {
                    point.x += shifts[0];
                    point.y += shifts[1];
                }
            }
        }
        chains.push(Chain { uv, xyz, closed });
    }
    chains
}

/// Spatial hash over `Region.known` for candidate gathering in
/// `resolve`: cell size is the snap band, buckets keyed by raw
/// (unwrapped) cell coordinates; queries also probe period-shifted
/// copies so wrapped candidates within the band are never missed.
/// Candidates are re-sorted by known index and fed through the
/// original scan verbatim, so results are bit-identical.
struct ResolveGrid {
    origin: Vec2,
    cell: f64,
    map: std::collections::HashMap<(i64, i64), Vec<u32>>,
}

/// A region of a face after splitting, in parameter space.
struct Region {
    solid: usize,
    surface: SurfaceGeom,
    surface_id: SurfaceId,
    same_sense: bool,
    uv: Vec<Vec2>,
    /// Range of `uv` per component, for side-aware snapping in `resolve`.
    uv_range: (Vec2, Vec2),
    /// Hole loops in parameter space, wound opposite to `uv`.
    holes_uv: Vec<Vec<Vec2>>,
    /// Every uv vertex with its 3D point, used to resolve the final polygon.
    known: Vec<(Vec2, Vec3)>,
    /// Lazily built candidate grid over `known` (rebuilt when the
    /// known count changes); `None` inside = linear-scan fallback.
    resolve_grid: std::cell::RefCell<Option<(usize, Option<ResolveGrid>)>>,
}

impl Region {
    /// Candidate known indices for `resolve`: a superset of the points
    /// within `RESOLVE_SNAP` (period-wrapped), sorted by index, or all
    /// indices when the grid fallback applies. The original scan runs
    /// over these in index order, so results are unchanged.
    fn resolve_candidates(&self, point: Vec2, periods: (Option<f64>, Option<f64>)) -> Vec<u32> {
        let all: Vec<u32> = (0..self.known.len() as u32).collect();
        if self.known.len() < 64 || !point.x.is_finite() || !point.y.is_finite() {
            return all;
        }
        let mut slot = self.resolve_grid.borrow_mut();
        let stale = match &*slot {
            Some((built_len, _)) => *built_len != self.known.len(),
            None => true,
        };
        if stale {
            *slot = Some((self.known.len(), self.build_resolve_grid()));
        }
        let Some((_, Some(grid))) = &*slot else {
            return all;
        };
        let cell = grid.cell;
        let shifts_u: [f64; 3] = match periods.0 {
            Some(period) => [-period, 0.0, period],
            None => [0.0, 0.0, 0.0],
        };
        let shifts_v: [f64; 3] = match periods.1 {
            Some(period) => [-period, 0.0, period],
            None => [0.0, 0.0, 0.0],
        };
        let mut found: Vec<u32> = Vec::new();
        for &su in &shifts_u {
            for &sv in &shifts_v {
                let cx = ((point.x + su - grid.origin.x) / cell).floor() as i64;
                let cy = ((point.y + sv - grid.origin.y) / cell).floor() as i64;
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        if let Some(bucket) = grid.map.get(&(cx + dx, cy + dy)) {
                            found.extend(bucket.iter().copied());
                        }
                    }
                }
            }
        }
        found.sort_unstable();
        found.dedup();
        found
    }

    fn build_resolve_grid(&self) -> Option<ResolveGrid> {
        let cell = RESOLVE_SNAP;
        let mut origin = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut max = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &(uv, _) in &self.known {
            if !uv.x.is_finite() || !uv.y.is_finite() {
                return None;
            }
            origin = origin.min(uv);
            max = max.max(uv);
        }
        if !origin.x.is_finite() || !origin.y.is_finite() {
            return None;
        }
        let span = max - origin;
        if !span.x.is_finite() || !span.y.is_finite() || span.x < 0.0 || span.y < 0.0 {
            return None;
        }
        let mut map: std::collections::HashMap<(i64, i64), Vec<u32>> =
            std::collections::HashMap::new();
        for (index, &(uv, _)) in self.known.iter().enumerate() {
            let key = (
                ((uv.x - origin.x) / cell).floor() as i64,
                ((uv.y - origin.y) / cell).floor() as i64,
            );
            map.entry(key).or_default().push(index as u32);
        }
        Some(ResolveGrid { origin, cell, map })
    }

    fn resolve(&self, point: Vec2) -> Vec3 {
        // Tolerance-based, not float equality: at a seam crossing the arc
        // endpoint uv and this face's loop-sample uv for the same crossing
        // can differ by ~round-off (independent unwrapping paths), and
        // exact matching then resolves one seam copy to the shared seam
        // point and the other to this face's loop sample — different xyz
        // for the same uv, breaking edge pairing. Known points are seeded
        // seam-first where it matters, so the first within round-off
        // (modulo whole periods) wins consistently for every copy.
        let periods_early = self.surface.periods();
        let candidates = self.resolve_candidates(point, periods_early);
        for &idx in &candidates {
            let (uv, xyz) = self.known[idx as usize];
            if plumb_geom::wrap_delta(point - uv, periods_early).length() <= UV_ROUNDOFF {
                return xyz;
            }
        }
        // Crossing points are recomputed by the split with the same formula but
        // can differ in the last bits: snap to a known point when very close.
        // The distance is period-wrapped: a split entry point in the loop's
        // frame may be a full period away from its known copy in the chain's
        // unwrapped frame, yet be the same surface point.
        let periods = self.surface.periods();
        // Side-aware snapping at the loop seam: an entry point at the loop
        // minimum must snap to the first known point above it, an exit at the
        // maximum to the last known point below it, so the two faces sharing
        // the seam traverse identical point sequences in opposite directions.
        // Two tiers: prefer a correct-side candidate within the band, but
        // fall back to the nearest candidate within the band. The side test
        // uses the sign of a wrapped delta that is ~1e-13 at a seam crossing
        // (the crossing point is recomputed, not copied), so a strict
        // penalty can reject every candidate and leave a fresh eval point
        // that the neighbouring face does not have — an unpaired triangle.
        // Snapping to either straddling trace point welds correctly: the
        // entry and exit copies both land on the shared circle sequence.
        let mut best_side: Option<(f64, Vec3)> = None;
        let mut best_any: Option<(f64, Vec3)> = None;
        for &idx in &candidates {
            let (uv, xyz) = &self.known[idx as usize];
            let (uv, xyz) = (*uv, *xyz);
            let delta = plumb_geom::wrap_delta(point - uv, periods);
            let distance = delta.length();
            if distance > RESOLVE_SNAP {
                continue;
            }
            let mut wrong_side = false;
            for dim in 0..2 {
                let (value, lo, hi, periodic) = match dim {
                    0 => (point.x, self.uv_range.0.x, self.uv_range.1.x, periods.0),
                    _ => (point.y, self.uv_range.0.y, self.uv_range.1.y, periods.1),
                };
                if periodic.is_none() {
                    continue;
                }
                let d = if dim == 0 { delta.x } else { delta.y };
                // Deadband at round-off scale: a coincident candidate's
                // delta is ~1e-16 with an arbitrary sign (the recut shifted
                // it by whole periods), and must not lose to a neighbour a
                // marching step away on the preferred side.
                wrong_side |= (value - lo <= RESOLVE_SNAP && d > UV_ROUNDOFF)
                    || (hi - value <= RESOLVE_SNAP && d < -UV_ROUNDOFF);
            }
            if best_any.is_none_or(|(current, _)| distance < current) {
                best_any = Some((distance, xyz));
            }
            if !wrong_side && best_side.is_none_or(|(current, _)| distance < current) {
                best_side = Some((distance, xyz));
            }
        }
        // The side preference only breaks near-ties: a clearly nearer
        // candidate (the point's own trace copy) always wins. Preferring a
        // farther correct-side candidate over an exact copy remaps a vertex
        // onto its neighbour, duplicating that neighbour in the ring
        // (A-B-A pattern) and leaving the edge overused at stitch.
        match (best_side, best_any) {
            (Some((side_dist, side_xyz)), Some((any_dist, any_xyz))) => {
                if side_dist <= any_dist * 4.0 + UV_ROUNDOFF {
                    side_xyz
                } else {
                    any_xyz
                }
            }
            (_, Some((_, any_xyz))) => any_xyz,
            (Some((_, side_xyz)), None) => side_xyz,
            (None, None) => self.surface.eval(point),
        }
    }

    fn contains(&self, point: Vec2) -> bool {
        inside(point, &self.uv) == Some(true)
            && self
                .holes_uv
                .iter()
                .all(|hole| inside(point, hole) != Some(true))
    }

    fn interior_point(&self) -> Option<Vec2> {
        // Collect candidate interior points and return the one deepest inside
        // the region (max distance to any boundary loop). A shallow sample
        // near the boundary can sit on the *other* solid's surface when the
        // boundary point is a junction with it, and the OnBoundary probe then
        // classifies the whole region by the wrong side -- e.g. a disc piece
        // whose first containing triangle centre is at the rim junction with
        // a box face. The 3D vertex average projected back to uv is preferred
        // as a candidate (the plain uv average can land outside the region on
        // the surface when the loop winds around a parameter pole), but it no
        // longer wins outright over deeper candidates.
        let mut candidates: Vec<Vec2> = Vec::new();
        let mean_xyz = self
            .uv
            .iter()
            .fold(Vec3::ZERO, |sum, &p| sum + self.surface.eval(p))
            / self.uv.len() as f64;
        if let Some(projected) = self
            .surface
            .invert(mean_xyz)
            .or_else(|| Some(self.surface.closest_point(mean_xyz).0))
        {
            candidates.push(projected);
        }
        let centroid = self.uv.iter().fold(Vec2::ZERO, |sum, &p| sum + p) / self.uv.len() as f64;
        candidates.push(centroid);
        let n = self.uv.len();
        // Strided triangle centres and midpoint insets bound the candidate
        // count on densely sampled loops; a full scan remains as fallback for
        // thin regions the stride could miss entirely.
        let stride = (n / 64).max(1);
        let mut index = 0;
        while index < n {
            let a = self.uv[(index + n - 1) % n];
            let b = self.uv[index];
            let c = self.uv[(index + 1) % n];
            candidates.push((a + b + c) / 3.0);
            index += stride;
        }
        let mut index = 0;
        while index < n {
            let midpoint = (self.uv[index] + self.uv[(index + 1) % n]) * 0.5;
            for t in [0.25, 0.5, 0.75] {
                candidates.push(midpoint.lerp(centroid, t));
            }
            index += stride;
        }
        let boundary_distance = |point: Vec2| -> f64 {
            let mut best = closest_on_loop(point, &self.uv).0;
            for hole in &self.holes_uv {
                best = best.min(closest_on_loop(point, hole).0);
            }
            best
        };
        let mut best: Option<(f64, Vec2)> = None;
        for candidate in candidates {
            if self.contains(candidate) {
                let distance = boundary_distance(candidate);
                if best.is_none_or(|(current, _)| distance > current) {
                    best = Some((distance, candidate));
                }
            }
        }
        if best.is_some() {
            return best.map(|(_, point)| point);
        }
        // Fallback: full scan for a first containing triangle centre / inset
        // point (thin regions the stride missed).
        for index in 0..n {
            let a = self.uv[(index + n - 1) % n];
            let b = self.uv[index];
            let c = self.uv[(index + 1) % n];
            let center = (a + b + c) / 3.0;
            if self.contains(center) {
                return Some(center);
            }
        }
        for index in 0..n {
            let midpoint = (self.uv[index] + self.uv[(index + 1) % n]) * 0.5;
            for t in [0.25, 0.5, 0.75] {
                let candidate = midpoint.lerp(centroid, t);
                if self.contains(candidate) {
                    return Some(candidate);
                }
            }
        }
        None
    }
}

/// Keep decision for a piece: `None` to drop, `Some(flip)` to keep (flipped
/// when the piece becomes a cavity wall).
fn keep(op: BooleanOp, from_first: bool, location: PointLocation) -> Option<bool> {
    match op {
        BooleanOp::Intersection => match location {
            PointLocation::Inside | PointLocation::OnBoundary => Some(false),
            PointLocation::Outside => None,
        },
        BooleanOp::Union => match location {
            PointLocation::Outside => Some(false),
            PointLocation::Inside => None,
            // Coincident faces: keep one copy only.
            PointLocation::OnBoundary => {
                if from_first {
                    None
                } else {
                    Some(false)
                }
            }
        },
        BooleanOp::Difference => match (from_first, location) {
            (true, PointLocation::Outside) => Some(false),
            // The shared wall stays once, from the first solid.
            (true, PointLocation::OnBoundary) => Some(false),
            (false, PointLocation::Inside) => Some(true),
            _ => None,
        },
    }
}

/// Split a continuous-uv chain into sub-chains inside the loop frame along
/// one periodic dimension: wherever the chain crosses the frame edge, cut
/// it there and continue in the neighbouring period copy, so every
/// sub-chain lies in the loop rectangle in that dimension. Splitting the
/// rectangle by a chain that exits through one seam edge and re-enters
/// through the opposite edge mixes the patches on either side of the seam
/// into single fragments; splitting by the in-frame sub-chains instead
/// yields those patches as separate fragments, paired across the seam at
/// stitch. Crossing points are exact lerps of the chain's own points.
fn subchains_in_dim(
    uv: &[Vec2],
    xyz: &[Vec3],
    frame_min: f64,
    frame_max: f64,
    period: f64,
    dim: usize,
) -> Vec<(Vec<Vec2>, Vec<Vec3>)> {
    if uv.len() < 2 || xyz.len() != uv.len() {
        return vec![(uv.to_vec(), xyz.to_vec())];
    }
    let shifted = |point: Vec2, shift: f64| {
        let mut out = point;
        uv_set(&mut out, dim, uv_get(point, dim) + shift);
        out
    };
    // Chains that only excursion a trace-wiggle outside the frame (points
    // hugging the seam edge) must stay whole: cutting at every wiggle
    // creates sliver fragments along the seam whose edges deviate from
    // the seam chord by more than the junction tolerance. Only
    // significant excursions (the chain genuinely wraps to the other side
    // of the seam) are cut. Best constant period shift first. This
    // alignment must run before the narrow-frame return below: a chain
    // copy can sit a whole period outside a narrow frame (sphere
    // octants, width period/4), and returning it unshifted leaves the
    // arc disjoint from the loop so it never splits the face.
    {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in uv {
            lo = lo.min(uv_get(*p, dim));
            hi = hi.max(uv_get(*p, dim));
        }
        let (shift, exc) = best_frame_shift(lo, hi, frame_min, frame_max, period);
        if exc < 0.05 {
            return vec![(
                uv.iter().map(|&p| shifted(p, shift)).collect(),
                xyz.to_vec(),
            )];
        }
    }
    // Narrow frames are not sub-chained at their frame edges.
    if frame_max - frame_min < period * 0.5 {
        return vec![(uv.to_vec(), xyz.to_vec())];
    }
    let mut shift = 0.0_f64;
    while uv_get(uv[0], dim) + shift < frame_min {
        shift += period;
    }
    while uv_get(uv[0], dim) + shift > frame_max {
        shift -= period;
    }
    let mut subs: Vec<(Vec<Vec2>, Vec<Vec3>)> = Vec::new();
    let mut cur_uv: Vec<Vec2> = vec![shifted(uv[0], shift)];
    let mut cur_xyz: Vec<Vec3> = vec![xyz[0]];
    for i in 1..uv.len() {
        let q = uv_get(uv[i], dim) + shift;
        let inside = q >= frame_min && q <= frame_max;
        if inside {
            cur_uv.push(shifted(uv[i], shift));
            cur_xyz.push(xyz[i]);
            continue;
        }
        // Segment from the last in-frame point crosses a frame edge.
        let prev = *cur_uv.last().expect("non-empty");
        let prev_xyz = *cur_xyz.last().expect("non-empty");
        let boundary = if q > frame_max { frame_max } else { frame_min };
        let dx = q - uv_get(prev, dim);
        if dx == 0.0
            || (uv_get(prev, dim) < frame_min && q < frame_min)
            || (uv_get(prev, dim) > frame_max && q > frame_max)
        {
            // Already outside on the same side (should not happen for
            // marching-step segments): keep the point as-is.
            cur_uv.push(shifted(uv[i], shift));
            cur_xyz.push(xyz[i]);
            continue;
        }
        let t = ((boundary - uv_get(prev, dim)) / dx).clamp(0.0, 1.0);
        // Lerp the segment end (current shift applied only in this
        // dimension) so the other coordinate interpolates between the
        // chain's own consecutive points.
        let end_uv = shifted(uv[i], shift);
        let mut cross_uv = prev + (end_uv - prev) * t;
        uv_set(&mut cross_uv, dim, boundary);
        let cross_xyz = prev_xyz.lerp(xyz[i], t);
        cur_uv.push(cross_uv);
        cur_xyz.push(cross_xyz);
        subs.push((std::mem::take(&mut cur_uv), std::mem::take(&mut cur_xyz)));
        shift += if q > frame_max { -period } else { period };
        let mut opposite_uv = cross_uv;
        uv_set(
            &mut opposite_uv,
            dim,
            uv_get(cross_uv, dim) + if q > frame_max { -period } else { period },
        );
        cur_uv.push(opposite_uv);
        cur_xyz.push(cross_xyz);
        cur_uv.push(shifted(uv[i], shift));
        cur_xyz.push(xyz[i]);
    }
    if cur_uv.len() >= 2 {
        subs.push((cur_uv, cur_xyz));
    }
    if subs.is_empty() {
        vec![(uv.to_vec(), xyz.to_vec())]
    } else {
        subs
    }
}

/// Split a continuous-uv chain into sub-chains inside the loop frame in
/// every periodic dimension (a torus has both), applying cuts per
/// dimension in turn. If the chain closes on itself modulo the periods
/// (its ends meet in xyz and in uv modulo whole periods) but the meeting
/// point lies in the interior of the frame, the first and last sub-chains
/// meet at that interior point: neither alone reaches the boundary at
/// both ends, so join them (last, then first) into one seam-to-seam arc.
/// When the meeting point lies on the frame edge the sub-chains already
/// end on the boundary and are kept separate.
fn frame_subchains(
    uv: &[Vec2],
    xyz: &[Vec3],
    loop_uv: &[Vec2],
    periods: (Option<f64>, Option<f64>),
) -> Vec<(Vec<Vec2>, Vec<Vec3>)> {
    if uv.len() < 2 || xyz.len() != uv.len() {
        return vec![(uv.to_vec(), xyz.to_vec())];
    }
    let mut subs = vec![(uv.to_vec(), xyz.to_vec())];
    for dim in 0..2 {
        let period = match if dim == 0 { periods.0 } else { periods.1 } {
            Some(period) => period,
            None => continue,
        };
        let frame_min = loop_uv
            .iter()
            .map(|p| uv_get(*p, dim))
            .fold(f64::INFINITY, f64::min);
        let frame_max = loop_uv
            .iter()
            .map(|p| uv_get(*p, dim))
            .fold(f64::NEG_INFINITY, f64::max);
        let mut next = Vec::new();
        for (sub_uv, sub_xyz) in &subs {
            next.extend(subchains_in_dim(
                sub_uv, sub_xyz, frame_min, frame_max, period, dim,
            ));
        }
        subs = next;
    }
    // Join first/last sub-chains meeting at an interior point.
    if subs.len() > 1 {
        let closes = {
            let gap_xyz = xyz[0].distance(*xyz.last().expect("non-empty"));
            let gap_uv =
                plumb_geom::wrap_delta(uv[0] - *uv.last().expect("non-empty"), periods).length();
            let step_xyz = xyz[0]
                .distance(xyz[1])
                .max(xyz[xyz.len() - 1].distance(xyz[xyz.len() - 2]));
            let step_uv = uv[0]
                .distance(uv[1])
                .max(uv[uv.len() - 1].distance(uv[uv.len() - 2]));
            gap_xyz <= step_xyz.max(UV_ROUNDOFF) * 4.0 && gap_uv <= step_uv.max(UV_ROUNDOFF) * 4.0
        };
        if closes {
            let first_start = subs[0].0[0];
            let last_end = *subs.last().expect("non-empty").0.last().expect("non-empty");
            if first_start.distance(last_end) <= 0.05 {
                // Meeting point on the frame boundary? Then the sub-chains
                // already end on the boundary; do not join (a joined arc
                // would touch the boundary in its middle).
                let on_boundary = [0_usize, 1].iter().any(|&dim| {
                    let period = if dim == 0 { periods.0 } else { periods.1 };
                    if period.is_none() {
                        return false;
                    }
                    let frame_min = loop_uv
                        .iter()
                        .map(|p| uv_get(*p, dim))
                        .fold(f64::INFINITY, f64::min);
                    let frame_max = loop_uv
                        .iter()
                        .map(|p| uv_get(*p, dim))
                        .fold(f64::NEG_INFINITY, f64::max);
                    (uv_get(first_start, dim) - frame_min).abs() <= UV_ROUNDOFF
                        || (uv_get(first_start, dim) - frame_max).abs() <= UV_ROUNDOFF
                });
                if !on_boundary {
                    let first = subs.remove(0);
                    let last = subs.pop().expect("two subs");
                    let mut merged_uv = last.0.clone();
                    let mut merged_xyz = last.1.clone();
                    // Skip the duplicate meeting point at the joint.
                    merged_uv.extend(first.0.into_iter().skip(1));
                    merged_xyz.extend(first.1.into_iter().skip(1));
                    subs.push((merged_uv, merged_xyz));
                }
            }
        }
    }
    subs
}

fn subchains_in_frame(
    uv: &[Vec2],
    xyz: &[Vec3],
    loop_uv: &[Vec2],
    periods: (Option<f64>, Option<f64>),
) -> Vec<(Vec<Vec2>, Vec<Vec3>)> {
    frame_subchains(uv, xyz, loop_uv, periods)
}

/// Run the boolean through the face arrangement.
pub(crate) fn boolean_arrangement(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    tol: Tol,
    weld_radius: f64,
) -> Result<Brep, BooleanError> {
    // Identical inputs are their own arrangement: coincident faces have no
    // seam to march and would be kept twice by classification.
    if a == b {
        plumb_topo::validate(a).map_err(BooleanError::InvalidResult)?;
        return match op {
            BooleanOp::Union | BooleanOp::Intersection => Ok(a.clone()),
            BooleanOp::Difference => Err(BooleanError::Empty),
        };
    }
    let faces_a = prepare(a, 0, tol)?;
    let faces_b = prepare(b, 1, tol)?;
    let seams = seams(&faces_a, &faces_b, tol)?;
    let mut classifiers = Classifiers::new();

    let mut pieces: Vec<Polygon> = Vec::new();
    for face in faces_a.iter().chain(faces_b.iter()) {
        let mut regions: Vec<Region> = Vec::new();
        let mut chains = chains_for_face(face, &seams, tol);
        let has_closed = chains.iter().any(|chain| chain.closed);
        if has_closed {
            // Exactly one closed loop is handled here. Additional open chains
            // are tolerated only when they are inert slits: neither endpoint
            // on the outer boundary or the closed loop, and no crossing of
            // the closed loop. Such a chain does not partition either region
            // (a typical cause is a two-point fragment between adjacent seam
            // cuts), so ignoring it cannot change any classification. A
            // genuine chord interacting with the loop needs a fuller
            // arrangement than this branch provides.
            let closed_count = chains.iter().filter(|chain| chain.closed).count();
            let closed_index = chains.iter().position(|chain| chain.closed);
            let inert_open = closed_count == 1 && {
                let closed_index = closed_index.expect("counted one");
                let periods = face.surface.periods();
                let band = tol.len * 10_000.0;
                let closed_uv = &chains[closed_index].uv;
                chains.iter().enumerate().all(|(index, chain)| {
                    if index == closed_index {
                        return true;
                    }
                    // A degenerate fragment (total length within the
                    // marching band) partitions nothing: it is the sliver
                    // between two adjacent seam cuts.
                    let total_length: f64 = chain
                        .xyz
                        .windows(2)
                        .map(|pair| pair[0].distance(pair[1]))
                        .sum();
                    if total_length <= tol.len * 10_000.0 {
                        return true;
                    }
                    // A chain lying along the closed loop (a fragment of the
                    // same seam curve that failed to join the loop's chain)
                    // duplicates part of the loop and partitions nothing new.
                    if chain
                        .uv
                        .iter()
                        .all(|&point| closest_on_loop(point, closed_uv).0 <= band)
                    {
                        return true;
                    }
                    // A chain whose ends meet (in xyz, and in uv modulo
                    // whole periods) is a closed loop in disguise — e.g. a
                    // seam loop demoted by `chains_for_face` because it
                    // straddles the frame seam. It partitions the face
                    // just like the closed loop does, so it is never an
                    // inert slit, even though its (coincident) endpoints
                    // lie in the interior and it crosses nothing.
                    if chain.uv.len() >= 2 && chain.xyz.len() == chain.uv.len() {
                        let n = chain.uv.len();
                        let gap_xyz = chain.xyz[0].distance(*chain.xyz.last().expect("non-empty"));
                        let gap_uv =
                            plumb_geom::wrap_delta(chain.uv[0] - chain.uv[n - 1], periods).length();
                        let step_xyz = chain.xyz[0]
                            .distance(chain.xyz[1])
                            .max(chain.xyz[n - 1].distance(chain.xyz[n - 2]));
                        let step_uv = plumb_geom::wrap_delta(chain.uv[1] - chain.uv[0], periods)
                            .length()
                            .max(
                                plumb_geom::wrap_delta(chain.uv[n - 1] - chain.uv[n - 2], periods)
                                    .length(),
                            );
                        if gap_xyz <= step_xyz.max(tol.len) * 4.0
                            && gap_uv <= step_uv.max(tol.len) * 4.0
                        {
                            return false;
                        }
                    }
                    let ends = [chain.uv[0], *chain.uv.last().expect("non-empty")];
                    if ends.iter().any(|&point| {
                        distance_to_loop_periodic(point, &face.loop_uv, periods) <= band
                            || closest_on_loop(point, closed_uv).0 <= band
                    }) {
                        return false;
                    }
                    // Proper crossings with the closed loop.
                    !chain.uv.windows(2).any(|pair| {
                        (0..closed_uv.len()).any(|index| {
                            segment_intersection(
                                pair[0],
                                pair[1],
                                closed_uv[index],
                                closed_uv[(index + 1) % closed_uv.len()],
                            )
                            .is_some()
                        })
                    })
                })
            };
            if closed_count != 1 || !inert_open {
                // Fuller sequential arrangement: closed loops plus chords
                // that cross them. Falls back to UnsupportedArrangement for
                // configurations it cannot represent.
                regions = regions_from_loops_and_chords(face, std::mem::take(&mut chains), tol)?;
            } else {
                let mut chain = chains.remove(closed_index.expect("checked one closed chain"));
                // Snap the traced ends together only when the trace actually
                // returned to its seed (a duplicate point a period apart in uv).
                // A trace that stops one marching step short ends at a genuine
                // last point: overwriting and popping it would delete that point
                // from this face's loop while the neighbouring face keeps it,
                // leaving an unpaired triangle at the seam.
                let first = chain.xyz[0];
                let mut interior_uv = chain.uv.clone();
                if chain
                    .xyz
                    .last()
                    .is_some_and(|last| last.distance(first) <= tol.len)
                {
                    if let Some(last) = chain.xyz.last_mut() {
                        *last = first;
                    }
                    interior_uv.pop();
                }
                // The trace direction is arbitrary: orient the disk like every
                // other face, counter-clockwise as seen from outside.
                let area: f64 = (0..interior_uv.len())
                    .map(|i| interior_uv[i].cross(interior_uv[(i + 1) % interior_uv.len()]))
                    .sum();
                let desired = if face.same_sense { 1.0 } else { -1.0 };
                if area * desired < 0.0 {
                    interior_uv.reverse();
                }
                // The loop is a closed curve entirely inside the face: the two
                // regions are its interior and the face with a hole.
                let mut interior = base_region(face, interior_uv.clone());
                for (uv, xyz) in chain.uv.iter().zip(&chain.xyz) {
                    interior.known.push((*uv, *xyz));
                }
                regions.push(interior);
                // The complement is a face with a hole: the original loop with the
                // closed curve as its hole, wound opposite to the face's desired
                // orientation. Deriving this from the outer loop's own signed
                // area is wrong when the stored loop winds against the
                // same-sense convention (the torus primitive's loop is CW in uv
                // although the face is same-sense): the hole then winds with the
                // interior instead of against it and every hole edge clashes
                // with its neighbour at stitch.
                let mut hole_uv = interior_uv.clone();
                let hole_area: f64 = (0..hole_uv.len())
                    .map(|i| hole_uv[i].cross(hole_uv[(i + 1) % hole_uv.len()]))
                    .sum();
                if hole_area * desired > 0.0 {
                    hole_uv.reverse();
                }
                let mut complement = base_region(face, face.loop_uv.clone());
                complement.holes_uv.push(hole_uv);
                complement.known.extend(
                    face.loop_uv
                        .iter()
                        .copied()
                        .zip(face.loop_xyz.iter().copied()),
                );
                for (uv, xyz) in chain.uv.iter().zip(&chain.xyz) {
                    complement.known.push((*uv, *xyz));
                }
                regions.push(complement);
            }
        } else {
            // Split by in-frame sub-chains (see frame_subchains): a
            // continuous chain crossing a seam line would otherwise mix
            // the patches on either side of the seam into one fragment.
            // This also covers full-period chains: cutting at the frame
            // edges (and joining the sub-chains that meet at an interior
            // chain endpoint) yields seam-to-seam chords, where the old
            // per-dimension recut rotation tore chains spanning a period
            // in the other dimension as well.
            let periods = face.surface.periods();
            let band = tol.len * 10_000.0;
            let mut arcs: Vec<Vec<Vec2>> = Vec::new();
            let mut known_arcs: Vec<(Vec<Vec2>, Vec<Vec3>)> = Vec::new();
            for chain in &chains {
                if chain.uv.len() < 2 {
                    continue;
                }
                let subs = subchains_in_frame(&chain.uv, &chain.xyz, &face.loop_uv, periods);
                for sub in &subs {
                    known_arcs.push(sub.clone());
                }
                for (sub_uv, _) in subs {
                    arcs.push(sub_uv);
                }
            }
            let mut pieces_uv = vec![face.loop_uv.clone()];
            for arc_uv in &arcs {
                if arc_uv.len() < 2 {
                    continue;
                }
                if arc_uv[0].distance(*arc_uv.last().expect("non-empty")) <= tol.len {
                    continue;
                }
                // An arc running along the face boundary does not partition
                // the interior; splitting by it only creates sliver pieces.
                // The band is at marching-step scale: a seam that coincides
                // with a rim deviates from it by the trace step, not by model
                // tolerance, and its parameter copy may sit a full period away
                // from the loop's copy.
                if arc_uv
                    .iter()
                    .all(|&p| distance_to_loop_periodic(p, &face.loop_uv, periods) <= band)
                {
                    continue;
                }
                let extended = extend_to_outside(arc_uv, &face.loop_uv, tol, periods);
                let mut next = Vec::new();
                for piece in pieces_uv {
                    // Skip pieces the arc only touches at its endpoints: when
                    // both endpoints lie on this piece's boundary (e.g. on a
                    // previously inserted arc) but the arc itself runs through
                    // the neighbouring piece, split_polygon's endpoint-touch
                    // hits would still "split" this piece along an arc that
                    // lies outside it, producing an overlapping bogus piece
                    // whose seam edges are then overused at stitch.
                    let ends_on_piece = closest_on_loop(arc_uv[0], &piece).0 <= band
                        && closest_on_loop(*arc_uv.last().expect("non-empty"), &piece).0 <= band;
                    if ends_on_piece {
                        // Sample near both ends as well as evenly: an arc that
                        // only clips a corner of this piece near one endpoint
                        // must still split it, while the bogus-split case has
                        // every interior point outside the piece.
                        let n_arc = arc_uv.len();
                        let mut sample_idx: Vec<usize> =
                            (1..16).map(|k| (n_arc * k / 16).min(n_arc - 1)).collect();
                        sample_idx.extend([1, 2, 3, 4].into_iter().filter(|&i| i < n_arc));
                        sample_idx.extend(
                            [1, 2, 3, 4]
                                .into_iter()
                                .filter_map(|i| n_arc.checked_sub(1 + i)),
                        );
                        let any_inside = sample_idx
                            .iter()
                            .any(|&idx| inside(arc_uv[idx], &piece) == Some(true));
                        if !any_inside {
                            next.push(piece);
                            continue;
                        }
                    }
                    match split_polygon(&piece, &extended) {
                        Some((first, second)) => {
                            next.push(first);
                            next.push(second);
                        }
                        None => next.push(piece),
                    }
                }
                pieces_uv = next;
            }
            // Normalize piece orientation to the face's desired (same-sense)
            // winding. split_polygon preserves the input loop's winding,
            // which for the torus primitive is CW in uv although the face is
            // same-sense CCW: pieces cut from it then wind CW-from-outside
            // and every edge they share with a neighbour (itself wound by the
            // desired convention) clashes at stitch. For faces whose stored
            // loop already winds by the desired convention this is a no-op.
            let desired_sign = if face.same_sense { 1.0 } else { -1.0 };
            for piece in &mut pieces_uv {
                if loop_area2(piece) * desired_sign < 0.0 {
                    piece.reverse();
                }
            }
            for uv in pieces_uv {
                let mut region = base_region(face, uv);
                // Seed seam (arc) points first, then the face loop's own
                // points: at a seam crossing the arc endpoint's uv
                // coincides (within round-off) with a loop sample of this
                // face, but the two samples (one per face) are different
                // points along their respective curves. The shared seam
                // endpoint xyz must win the first-match in `resolve`, or
                // the neighbouring faces resolve the same crossing to
                // different vertices a sample-spacing apart and the arc
                // edges never pair. Loop points are still seeded: piece
                // boundaries walk along loop samples, and without their
                // exact (uv, xyz) pairs `resolve` snaps them to nearby
                // chain endpoints within its snap band, duplicating
                // vertices in the ring.
                for (arc_uv, arc_xyz) in &known_arcs {
                    for (uv, xyz) in arc_uv.iter().zip(arc_xyz.iter()) {
                        region.known.push((*uv, *xyz));
                    }
                }
                region.known.extend(
                    face.loop_uv
                        .iter()
                        .copied()
                        .zip(face.loop_xyz.iter().copied()),
                );
                regions.push(region);
            }
        }

        for region in regions {
            let Some(sample_uv) = region.interior_point() else {
                return Err(BooleanError::UnsupportedArrangement);
            };
            let sample = region.surface.eval(sample_uv);
            let mut location = locate_against(region.solid, sample, a, b, tol, &mut classifiers)?;
            let mut normal = region.surface.normal(sample_uv).unwrap_or(Vec3::Z);
            if !region.same_sense {
                normal = -normal;
            }
            // A sample exactly on the other solid's boundary does not say
            // which side the material is on. Reclassify a point offset to the
            // side the operation cares about: into the source solid for
            // intersection and for the first solid's difference wall, out of
            // it for union contact and for the second solid's cavity wall.
            if location == PointLocation::OnBoundary {
                let from_first = region.solid == 0;
                let outward = match op {
                    BooleanOp::Intersection => false,
                    BooleanOp::Union => from_first,
                    BooleanOp::Difference => !from_first,
                };
                let offset = tol.len * 10.0;
                let probe = if outward {
                    sample + normal * offset
                } else {
                    sample - normal * offset
                };
                location = locate_against(region.solid, probe, a, b, tol, &mut classifiers)?;
            }
            let keep_decision = keep(op, region.solid == 0, location);
            let Some(flip) = keep_decision else {
                continue;
            };
            let mut vertices: Vec<Vec3> = region.uv.iter().map(|&p| region.resolve(p)).collect();
            if flip {
                vertices.reverse();
            }
            if flip {
                normal = -normal;
            }
            if let Some(mut polygon) = Polygon::new(vertices, normal) {
                polygon.surface = Some((region.solid, region.surface_id));
                polygon.same_sense = Some(region.same_sense != flip);
                for hole_uv in &region.holes_uv {
                    let mut hole: Vec<Vec3> = hole_uv.iter().map(|&p| region.resolve(p)).collect();
                    if flip {
                        hole.reverse();
                    }
                    polygon.holes.push(hole);
                }
                pieces.push(polygon);
            }
        }
    }

    if pieces.is_empty() {
        return Err(BooleanError::Empty);
    }
    crate::bsp::stitch_with_weld_radius(pieces, tol, &[a, b], weld_radius)
}

fn base_region(face: &FaceData, uv: Vec<Vec2>) -> Region {
    let mut range = (Vec2::splat(f64::INFINITY), Vec2::splat(f64::NEG_INFINITY));
    for &point in &uv {
        range.0 = range.0.min(point);
        range.1 = range.1.max(point);
    }
    Region {
        solid: face.solid,
        surface: face.surface,
        surface_id: face.surface_id,
        same_sense: face.same_sense,
        uv,
        uv_range: range,
        holes_uv: Vec::new(),
        known: Vec::new(),
        resolve_grid: std::cell::RefCell::new(None),
    }
}

/// Signed doubled area of a uv loop (sign only is used for orientation).
fn loop_area2(uv: &[Vec2]) -> f64 {
    (0..uv.len())
        .map(|i| uv[i].cross(uv[(i + 1) % uv.len()]))
        .sum()
}

/// Closest point on a closed polyline, period-aware: returns
/// `(distance, segment, t, projected_point, shifted_point)` where
/// `shifted_point` is the copy of `point` nearest the segment (whole-period
/// shifts applied) and `projected_point` lies on the segment in loop frame.
fn closest_on_loop_periodic(
    point: Vec2,
    polygon: &[Vec2],
    periods: (Option<f64>, Option<f64>),
) -> (f64, usize, f64, Vec2, Vec2) {
    let mut best = (f64::INFINITY, 0_usize, 0.0_f64, point, point);
    for index in 0..polygon.len() {
        let a = polygon[index];
        let b = polygon[(index + 1) % polygon.len()];
        let shifted = a + plumb_geom::wrap_delta(point - a, periods);
        let ab = b - a;
        let length_squared = ab.dot(ab);
        let t = if length_squared == 0.0 {
            0.0
        } else {
            ((shifted - a).dot(ab) / length_squared).clamp(0.0, 1.0)
        };
        let proj = a + ab * t;
        let distance = shifted.distance(proj);
        if distance < best.0 {
            best = (distance, index, t, proj, shifted);
        }
    }
    best
}

/// Insert projection points into a loop. `inserts` are `(segment, t, point)`
/// against the original loop; returns the new loop and, per insert (in input
/// order), the vertex index of its point (an existing vertex when the
/// projection falls within round-off of it).
fn insert_points_into_loop(
    loop_uv: &[Vec2],
    inserts: &[(usize, f64, Vec2)],
) -> (Vec<Vec2>, Vec<usize>) {
    let mut sorted: Vec<(usize, f64, Vec2, usize)> = inserts
        .iter()
        .enumerate()
        .map(|(order, &(seg, t, point))| (seg, t, point, order))
        .collect();
    sorted.sort_by(|x, y| x.0.cmp(&y.0).then_with(|| x.1.total_cmp(&y.1)));
    let mut out: Vec<Vec2> = Vec::with_capacity(loop_uv.len() + inserts.len());
    let mut indices = vec![0_usize; inserts.len()];
    let mut cursor = 0_usize;
    for (seg, _t, point, order) in &sorted {
        while cursor <= *seg && cursor < loop_uv.len() {
            out.push(loop_uv[cursor]);
            cursor += 1;
        }
        // Snap to a neighbouring existing vertex within round-off.
        let prev_vertex = loop_uv[*seg];
        let next_vertex = loop_uv[(seg + 1) % loop_uv.len()];
        if point.distance(prev_vertex) <= UV_ROUNDOFF * 1000.0 {
            indices[*order] = if cursor > 0 && out[cursor - 1] == prev_vertex {
                cursor - 1
            } else {
                *seg
            };
            continue;
        }
        if point.distance(next_vertex) <= UV_ROUNDOFF * 1000.0 {
            indices[*order] = usize::MAX; // resolved after build below
            continue;
        }
        indices[*order] = out.len();
        out.push(*point);
    }
    while cursor < loop_uv.len() {
        out.push(loop_uv[cursor]);
        cursor += 1;
    }
    // Resolve snap-to-next-vertex indices.
    for (seg, _t, point, order) in &sorted {
        if indices[*order] == usize::MAX {
            let next_vertex = loop_uv[(seg + 1) % loop_uv.len()];
            indices[*order] = out
                .iter()
                .position(|&candidate| candidate == next_vertex)
                .unwrap_or(0);
            let _ = point;
        }
    }
    (out, indices)
}

/// Rotate a loop so it starts at `index` (point sequence preserved cyclically).
fn rotate_loop_to(loop_uv: &[Vec2], index: usize) -> Vec<Vec2> {
    (0..loop_uv.len())
        .map(|k| loop_uv[(index + k) % loop_uv.len()])
        .collect()
}

/// One proper crossing between two uv polylines.
struct Crossing {
    seg_a: usize,
    t_a: f64,
    seg_b: usize,
    t_b: f64,
    uv: Vec2,
}

/// Bbox-prefiltered proper crossings between two polylines (the second is
/// treated as a closed loop when `b_closed`).
fn polyline_crossings(a: &[Vec2], b: &[Vec2], b_closed: bool) -> Vec<Crossing> {
    let mut out = Vec::new();
    let b_segments: Vec<(Vec2, Vec2)> = if b_closed {
        (0..b.len()).map(|i| (b[i], b[(i + 1) % b.len()])).collect()
    } else {
        b.windows(2).map(|pair| (pair[0], pair[1])).collect()
    };
    if b_segments.is_empty() || a.len() < 2 {
        return out;
    }
    let mut b_min = Vec2::splat(f64::INFINITY);
    let mut b_max = Vec2::splat(f64::NEG_INFINITY);
    for &(p, q) in &b_segments {
        b_min = b_min.min(p.min(q));
        b_max = b_max.max(p.max(q));
    }
    for (seg_a, pair) in a.windows(2).enumerate() {
        let (p, q) = (pair[0], pair[1]);
        let (lo, hi) = (p.min(q), p.max(q));
        if hi.x < b_min.x || lo.x > b_max.x || hi.y < b_min.y || lo.y > b_max.y {
            continue;
        }
        for (seg_b, &(c, d)) in b_segments.iter().enumerate() {
            let (blo, bhi) = (c.min(d), c.max(d));
            if hi.x < blo.x || lo.x > bhi.x || hi.y < blo.y || lo.y > bhi.y {
                continue;
            }
            if let Some((t_a, t_b, uv)) = segment_intersection(p, q, c, d) {
                out.push(Crossing {
                    seg_a,
                    t_a,
                    seg_b,
                    t_b,
                    uv,
                });
            }
        }
    }
    out
}

/// Split a (uv, xyz) chain at crossings sorted along it. Each crossing is
/// `(segment, t, uv, xyz)`; crossing points become vertices of the sub-arcs.
fn split_chain_at(
    pairs: &[(Vec2, Vec3)],
    crossings: &[(usize, f64, Vec2, Vec3)],
) -> Vec<Vec<(Vec2, Vec3)>> {
    let mut cuts: Vec<(usize, f64, Vec2, Vec3)> = crossings.to_vec();
    cuts.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)));
    cuts.dedup_by(|next, current| next.0 == current.0 && (next.1 - current.1).abs() <= UV_ROUNDOFF);
    let mut arcs: Vec<Vec<(Vec2, Vec3)>> = Vec::new();
    let mut current: Vec<(Vec2, Vec3)> = Vec::new();
    let mut cut_iter = cuts.iter().peekable();
    for (index, pair) in pairs.iter().enumerate() {
        current.push(*pair);
        while let Some((seg, _t, uv, xyz)) = cut_iter.peek().copied().copied() {
            if seg != index {
                break;
            }
            // The segment starting here was crossed: the crossing point
            // belongs after the current point (it is interior unless the
            // crossing is exactly at this vertex, handled by dedup).
            if uv.distance(pair.0) > UV_ROUNDOFF {
                current.push((uv, xyz));
            }
            arcs.push(std::mem::take(&mut current));
            // Next arc starts at the crossing point.
            current.push((uv, xyz));
            cut_iter.next();
        }
    }
    arcs.push(current);
    arcs.into_iter().filter(|arc| arc.len() >= 2).collect()
}

fn refresh_range(region: &mut Region) {
    let mut range = (Vec2::splat(f64::INFINITY), Vec2::splat(f64::NEG_INFINITY));
    for &point in region.uv.iter().chain(region.holes_uv.iter().flatten()) {
        range.0 = range.0.min(point);
        range.1 = range.1.max(point);
    }
    region.uv_range = range;
}

/// Regions of one face cut by several closed loops and open chords that may
/// cross the loops. Sequential insertion: closed loops first (interior disk +
/// complement with hole), then chord sub-arcs (split at loop crossings) one
/// at a time, each splitting the region containing its midpoint. Returns
/// `UnsupportedArrangement` for configurations this cannot represent
/// (loop-loop crossings, endpoint-on-bridge-segment, sliver sub-arcs).
fn regions_from_loops_and_chords(
    face: &FaceData,
    chains: Vec<Chain>,
    tol: Tol,
) -> Result<Vec<Region>, BooleanError> {
    let unsupported = || BooleanError::UnsupportedArrangement;
    let periods = face.surface.periods();
    let band = tol.len * 10_000.0;

    // Prepare closed loops: drop a duplicate closing point, orient like the
    // face (area * desired > 0).
    struct PrepLoop {
        uv: Vec<Vec2>,
        known: Vec<(Vec2, Vec3)>,
    }
    let desired = if face.same_sense { 1.0 } else { -1.0 };
    let mut loops: Vec<PrepLoop> = Vec::new();
    for chain in chains.iter().filter(|chain| chain.closed) {
        let mut pairs: Vec<(Vec2, Vec3)> = chain
            .uv
            .iter()
            .copied()
            .zip(chain.xyz.iter().copied())
            .collect();
        if pairs.len() > 2
            && pairs
                .last()
                .is_some_and(|&(_, last)| last.distance(pairs[0].1) <= tol.len)
        {
            pairs.pop();
        }
        if loop_area2(&pairs.iter().map(|p| p.0).collect::<Vec<_>>()) * desired < 0.0 {
            pairs.reverse();
        }
        loops.push(PrepLoop {
            uv: pairs.iter().map(|p| p.0).collect(),
            known: pairs,
        });
    }
    loops.sort_by(|x, y| loop_area2(&y.uv).abs().total_cmp(&loop_area2(&x.uv).abs()));

    // Closed loops must not cross each other or leave the face.
    for (i, loop_i) in loops.iter().enumerate() {
        for vertex in &loop_i.uv {
            if inside_shifted(*vertex, &face.loop_uv, periods) == Some(false) {
                return Err(unsupported());
            }
        }
        for loop_j in loops.iter().skip(i + 1) {
            if !polyline_crossings(&loop_i.uv, &loop_j.uv, true).is_empty() {
                return Err(unsupported());
            }
        }
    }

    // Split open chains at crossings with the loops (and mutually), and
    // insert the crossings into the loops.
    let mut crossing_known: Vec<(Vec2, Vec3)> = Vec::new();
    let mut sub_arcs: Vec<Vec<(Vec2, Vec3)>> = Vec::new();
    let open_chains: Vec<&Chain> = chains.iter().filter(|chain| !chain.closed).collect();
    // Cut every open chain into in-frame sub-chains (both periodic
    // dimensions; seam-crossing demoted loops arrive here as open chains).
    // The per-dimension recut rotation tore chains spanning a period in
    // more than one dimension.
    let open_subs: Vec<Vec<Vec<(Vec2, Vec3)>>> = open_chains
        .iter()
        .map(|chain| {
            frame_subchains(&chain.uv, &chain.xyz, &face.loop_uv, periods)
                .into_iter()
                .map(|(u, x)| u.into_iter().zip(x).collect())
                .collect()
        })
        .collect();
    for (chain_index, subs) in open_subs.iter().enumerate() {
        for pairs in subs {
            let uv_only: Vec<Vec2> = pairs.iter().map(|p| p.0).collect();
            // Crossings with loops.
            let mut my_crossings: Vec<(usize, f64, Vec2, Vec3)> = Vec::new();
            for (loop_index, prep) in loops.iter().enumerate() {
                let crossings = polyline_crossings(&uv_only, &prep.uv, true);
                for crossing in &crossings {
                    let seg = crossing.seg_a;
                    let lerp_xyz = pairs[seg].1.lerp(pairs[seg + 1].1, crossing.t_a);
                    let eval_xyz = face.surface.eval(crossing.uv);
                    if lerp_xyz.distance(eval_xyz) > tol.len * 10_000.0 {
                        return Err(unsupported());
                    }
                    my_crossings.push((seg, crossing.t_a, crossing.uv, eval_xyz));
                    crossing_known.push((crossing.uv, eval_xyz));
                    let _ = loop_index;
                    let _ = crossing;
                }
            }
            // Crossings with other open chains (split both at the crossing when
            // the other chain is processed: record here only for this chain; the
            // counterpart insertion happens when its turn comes, and endpoint
            // insertion into the resulting boundary handles the T-junction).
            for (other_index, other_subs) in open_subs.iter().enumerate() {
                if other_index <= chain_index {
                    continue;
                }
                for other_pairs in other_subs {
                    let other_uv: Vec<Vec2> = other_pairs.iter().map(|p| p.0).collect();
                    for crossing in polyline_crossings(&uv_only, &other_uv, false) {
                        let seg = crossing.seg_a;
                        let eval_xyz = face.surface.eval(crossing.uv);
                        my_crossings.push((seg, crossing.t_a, crossing.uv, eval_xyz));
                        crossing_known.push((crossing.uv, eval_xyz));
                    }
                }
            }
            // Separation: consecutive crossings (and endpoints) closer than
            // tol.len along the chain would create sliver sub-arcs.
            let mut sorted = my_crossings.clone();
            sorted.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)));
            let mut last_pos: Option<Vec2> = None;
            for &(_seg, _t, uv, _) in &sorted {
                if last_pos.is_some_and(|prev| prev.distance(uv) < tol.len) {
                    return Err(unsupported());
                }
                last_pos = Some(uv);
            }
            sub_arcs.extend(split_chain_at(pairs, &my_crossings));
        }
    }
    // Insert crossings into the closed loops (batch per loop).
    for prep in &mut loops {
        let mut inserts: Vec<(usize, f64, Vec2)> = Vec::new();
        for subs in open_subs.iter() {
            for pairs in subs {
                let uv_only: Vec<Vec2> = pairs.iter().map(|p| p.0).collect();
                for crossing in polyline_crossings(&uv_only, &prep.uv, true) {
                    inserts.push((crossing.seg_b, crossing.t_b, crossing.uv));
                }
            }
        }
        if !inserts.is_empty() {
            let (new_uv, _indices) = insert_points_into_loop(&prep.uv, &inserts);
            prep.uv = new_uv;
            prep.known = prep
                .uv
                .iter()
                .map(|&uv| {
                    prep.known
                        .iter()
                        .find(|&&(known_uv, _)| known_uv == uv)
                        .copied()
                        .unwrap_or((uv, face.surface.eval(uv)))
                })
                .collect();
        }
    }

    // Seed regions and insert closed loops.
    let mut seed = base_region(face, face.loop_uv.clone());
    seed.known = face
        .loop_uv
        .iter()
        .copied()
        .zip(face.loop_xyz.iter().copied())
        .collect();
    seed.known.extend(crossing_known.iter().copied());
    let mut regions: Vec<Region> = vec![seed];
    for prep in loops {
        let sample = prep.uv.iter().fold(Vec2::ZERO, |sum, &p| sum + p) / prep.uv.len() as f64;
        if let Some(pos) = regions.iter().position(|region| region.contains(sample)) {
            let mut parent = regions.remove(pos);
            let mut inner_holes: Vec<Vec<Vec2>> = Vec::new();
            let mut outer_holes: Vec<Vec<Vec2>> = Vec::new();
            for hole in parent.holes_uv.drain(..) {
                match inside(hole[0], &prep.uv) {
                    Some(true) => inner_holes.push(hole),
                    Some(false) => outer_holes.push(hole),
                    None => return Err(unsupported()),
                }
            }
            let mut hole_uv = prep.uv.clone();
            // Hole winds opposite to the face's desired orientation (see the
            // simple closed-loop branch); the parent region's own winding may
            // disagree with that convention (torus), so do not derive the
            // reversal from the parent's signed area.
            if loop_area2(&hole_uv) * desired > 0.0 {
                hole_uv.reverse();
            }
            outer_holes.push(hole_uv);
            let mut known = std::mem::take(&mut parent.known);
            known.extend(prep.known.iter().copied());
            let mut inner = Region {
                solid: face.solid,
                surface: face.surface,
                surface_id: face.surface_id,
                same_sense: face.same_sense,
                uv: prep.uv.clone(),
                uv_range: (loop_min(&prep.uv), loop_max(&prep.uv)),
                holes_uv: inner_holes,
                known: known.clone(),
                resolve_grid: std::cell::RefCell::new(None),
            };
            parent.holes_uv = outer_holes;
            parent.known = known;
            refresh_range(&mut inner);
            refresh_range(&mut parent);
            regions.push(inner);
            regions.push(parent);
        } else if regions.iter().any(|region| {
            region
                .holes_uv
                .iter()
                .any(|hole| inside(sample, hole) == Some(true))
        }) {
            let pos = regions
                .iter()
                .position(|region| {
                    region.contains(sample) || {
                        region
                            .holes_uv
                            .iter()
                            .any(|hole| inside(sample, hole) == Some(true))
                    }
                })
                .expect("checked");
            let mut inner = base_region(face, prep.uv.clone());
            inner.known = regions[pos].known.clone();
            inner.known.extend(prep.known.iter().copied());
            refresh_range(&mut inner);
            regions.push(inner);
        } else {
            return Err(unsupported());
        }
    }

    // Insert chord sub-arcs one at a time.
    for arc in sub_arcs {
        if arc.len() < 2 {
            continue;
        }
        let mid = arc[arc.len() / 2].0;
        let containing: Vec<usize> = regions
            .iter()
            .enumerate()
            .filter(|(_, region)| region.contains(mid))
            .map(|(index, _)| index)
            .collect();
        if containing.is_empty() {
            continue; // inert: lies in a hole void or outside this face
        }
        if containing.len() > 1 {
            return Err(unsupported());
        }
        let region = &mut regions[containing[0]];
        let mut arc_uv: Vec<Vec2> = arc.iter().map(|p| p.0).collect();
        let mut arc_known: Vec<(Vec2, Vec3)> = arc.clone();
        // Locate endpoints on region boundaries (outer = loop -1, holes 0..).
        let ends: [Vec2; 2] = [arc_uv[0], *arc_uv.last().expect("non-empty")];
        let mut located: Vec<(i32, usize, f64, Vec2)> = Vec::new(); // (loop id, segment, t, proj)
        for &point in &ends {
            let mut best: Option<(f64, i32, usize, f64, Vec2, Vec2)> = None;
            let consider =
                |loop_id: i32,
                 poly: &[Vec2],
                 best: &mut Option<(f64, i32, usize, f64, Vec2, Vec2)>| {
                    let (dist, seg, t, proj, shifted) =
                        closest_on_loop_periodic(point, poly, periods);
                    if best.is_none_or(|(current, ..)| dist < current) {
                        *best = Some((dist, loop_id, seg, t, proj, shifted));
                    }
                };
            consider(-1, &region.uv.clone(), &mut best);
            for (hole_index, hole) in region.holes_uv.iter().enumerate() {
                consider(hole_index as i32, hole, &mut best);
            }
            let (dist, loop_id, seg, t, proj, shifted) = best.expect("loops exist");
            if dist > band {
                return Err(unsupported());
            }
            located.push((loop_id, seg, t, proj));
            let _ = shifted;
        }
        // Insert endpoints into their loops (batch per loop, descending
        // segment order is handled inside insert_points_into_loop).
        let outer_inserts: Vec<(usize, f64, Vec2)> = located
            .iter()
            .filter(|entry| entry.0 == -1)
            .map(|entry| (entry.1, entry.2, entry.3))
            .collect();
        let mut outer_idx: Vec<usize> = Vec::new();
        if !outer_inserts.is_empty() {
            let (new_outer, indices) = insert_points_into_loop(&region.uv, &outer_inserts);
            region.uv = new_outer;
            for (order, _) in located.iter().filter(|entry| entry.0 == -1).enumerate() {
                outer_idx.push(indices[order]);
            }
        }
        // Hole endpoint insertions, batched per hole so segment indices
        // stay valid when both endpoints share a hole.
        let mut hole_vertex: Vec<Option<usize>> = vec![None, None];
        for hole_id in 0..region.holes_uv.len() {
            let inserts: Vec<(usize, f64, Vec2)> = located
                .iter()
                .enumerate()
                .filter(|(_, entry)| entry.0 == hole_id as i32)
                .map(|(_, entry)| (entry.1, entry.2, entry.3))
                .collect();
            if inserts.is_empty() {
                continue;
            }
            let hole = &mut region.holes_uv[hole_id];
            let (new_hole, indices) = insert_points_into_loop(hole, &inserts);
            *hole = new_hole;
            let mut order = 0_usize;
            for (end_pos, entry) in located.iter().enumerate() {
                if entry.0 == hole_id as i32 {
                    hole_vertex[end_pos] = Some(indices[order]);
                    order += 1;
                }
            }
        }
        // Replace arc endpoints with projections (in arc frame: choose the
        // period copy nearest the original endpoint).
        for (end_pos, &point) in ends.iter().enumerate() {
            let proj = located[end_pos].3;
            let periods_ref = periods;
            let mut adjusted = point;
            let _ = periods_ref;
            if proj.x != point.x {
                // whole-period copy nearest proj, non-periodic dims take proj
                adjusted.x = match periods.0 {
                    Some(period) => point.x + ((proj.x - point.x) / period).round() * period,
                    None => proj.x,
                };
            }
            if proj.y != point.y {
                adjusted.y = match periods.1 {
                    Some(period) => point.y + ((proj.y - point.y) / period).round() * period,
                    None => proj.y,
                };
            }
            if end_pos == 0 {
                arc_uv[0] = adjusted;
            } else {
                let last = arc_uv.len() - 1;
                arc_uv[last] = adjusted;
            }
            arc_known.push((adjusted, face.surface.eval(adjusted)));
        }
        region.known.extend(arc_known.iter().copied());
        region.known.extend(crossing_known.iter().copied());

        let (id_a, id_b) = (located[0].0, located[1].0);
        let desired_sign = if face.same_sense { 1.0 } else { -1.0 };
        if id_a == -1 && id_b == -1 {
            // outer -> outer: split the (possibly bridged) outer loop.
            let outer_index_a = if outer_idx.len() == 2 {
                outer_idx[0]
            } else {
                0
            };
            let _ = outer_index_a;
            let (first, second) = split_polygon(&region.uv, &arc_uv).ok_or_else(unsupported)?;
            let mut holes_first: Vec<Vec<Vec2>> = Vec::new();
            let mut holes_second: Vec<Vec<Vec2>> = Vec::new();
            for hole in region.holes_uv.drain(..) {
                match (inside(hole[0], &first), inside(hole[0], &second)) {
                    (Some(true), Some(false)) => holes_first.push(hole),
                    (Some(false), Some(true)) => holes_second.push(hole),
                    _ => return Err(unsupported()),
                }
            }
            let known = std::mem::take(&mut region.known);
            let mut region_first = Region {
                solid: face.solid,
                surface: face.surface,
                surface_id: face.surface_id,
                same_sense: face.same_sense,
                uv: first,
                uv_range: (Vec2::ZERO, Vec2::ZERO),
                holes_uv: holes_first,
                known: known.clone(),
                resolve_grid: std::cell::RefCell::new(None),
            };
            let mut region_second = Region {
                solid: face.solid,
                surface: face.surface,
                surface_id: face.surface_id,
                same_sense: face.same_sense,
                uv: second,
                uv_range: (Vec2::ZERO, Vec2::ZERO),
                holes_uv: holes_second,
                known,
                resolve_grid: std::cell::RefCell::new(None),
            };
            refresh_range(&mut region_first);
            refresh_range(&mut region_second);
            regions[containing[0]] = region_first;
            regions.push(region_second);
        } else if (id_a == -1 && id_b >= 0) || (id_b == -1 && id_a >= 0) {
            // outer -> hole: merge the hole into a bridged outer loop.
            let (outer_end, hole_end, hole_id) = if id_a == -1 {
                (0_usize, 1_usize, id_b as usize)
            } else {
                (1_usize, 0_usize, id_a as usize)
            };
            let outer_vertex = if outer_idx.len() == 1 {
                outer_idx[0]
            } else {
                // Endpoint snapped to an existing outer vertex: find it.
                region
                    .uv
                    .iter()
                    .position(|&p| p == arc_uv[if outer_end == 0 { 0 } else { arc_uv.len() - 1 }])
                    .ok_or_else(unsupported)?
            };
            let hole_vertex_index = hole_vertex[hole_end].ok_or_else(unsupported)?;
            let outer_rot = rotate_loop_to(&region.uv, outer_vertex);
            let hole = region.holes_uv.remove(hole_id);
            let hole_rot = rotate_loop_to(&hole, hole_vertex_index);
            let arc_forward: Vec<Vec2> = if outer_end == 0 {
                arc_uv.clone()
            } else {
                arc_uv.iter().rev().copied().collect()
            };
            let mut bridged: Vec<Vec2> = Vec::new();
            bridged.extend(outer_rot.iter().copied());
            // Return to the bridge point P before traversing the arc: the
            // outer walk ends at the vertex before P, and jumping straight
            // to the arc's second point would invent a spurious edge.
            bridged.push(outer_rot[0]);
            bridged.extend(arc_forward.iter().skip(1).copied());
            bridged.extend(hole_rot.iter().skip(1).copied());
            bridged.extend(
                arc_forward
                    .iter()
                    .rev()
                    .skip(1)
                    .take(arc_forward.len().saturating_sub(1))
                    .copied(),
            );
            if bridged.len() > 1
                && bridged[0].distance(*bridged.last().expect("non-empty")) <= UV_ROUNDOFF
            {
                bridged.pop();
            }
            region.uv = bridged;
            if loop_area2(&region.uv) * desired_sign < 0.0 {
                region.uv.reverse();
                for hole in &mut region.holes_uv {
                    hole.reverse();
                }
            }
            refresh_range(region);
        } else if id_a >= 0 && id_b == id_a {
            // hole(k) -> hole(k): the arc plus one side of the hole detaches
            // a piece; the rest stays as the region with a smaller hole.
            let hole_id = id_a as usize;
            let i_vertex = hole_vertex[0].ok_or_else(unsupported)?;
            let j_vertex = hole_vertex[1].ok_or_else(unsupported)?;
            let hole = region.holes_uv[hole_id].clone();
            let walk = |from: usize, to: usize, loop_uv: &[Vec2]| -> Vec<Vec2> {
                let mut out: Vec<Vec2> = Vec::new();
                let mut index = from;
                loop {
                    out.push(loop_uv[index]);
                    if index == to {
                        break;
                    }
                    index = (index + 1) % loop_uv.len();
                }
                out
            };
            let h1 = walk(i_vertex, j_vertex, &hole);
            let h2 = walk(j_vertex, i_vertex, &hole);
            let cand1: Vec<Vec2> = h1
                .iter()
                .copied()
                .chain(
                    arc_uv
                        .iter()
                        .rev()
                        .skip(1)
                        .take(arc_uv.len().saturating_sub(1))
                        .copied(),
                )
                .collect();
            let cand2: Vec<Vec2> = h2
                .iter()
                .copied()
                .chain(arc_uv.iter().skip(1).copied())
                .collect();
            let mid1 = {
                let p = cand1[cand1.len() / 2];
                let a = arc_uv[arc_uv.len() / 2];
                (p + a) * 0.5
            };
            let mid2 = {
                let p = cand2[cand2.len() / 2];
                let a = arc_uv[arc_uv.len() / 2];
                (p + a) * 0.5
            };
            let in_hole1 = inside(mid1, &hole) == Some(true);
            let in_hole2 = inside(mid2, &hole) == Some(true);
            if in_hole1 == in_hole2 {
                return Err(unsupported());
            }
            let (piece_outer_raw, remainder_hole_raw) = if in_hole1 {
                (cand2.clone(), cand1.clone())
            } else {
                (cand1.clone(), cand2.clone())
            };
            let mut piece_outer = piece_outer_raw;
            if loop_area2(&piece_outer) * desired_sign < 0.0 {
                piece_outer.reverse();
            }
            let mut remainder_hole = remainder_hole_raw;
            if loop_area2(&remainder_hole) * desired_sign > 0.0 {
                remainder_hole.reverse();
            }
            // Other holes go to whichever side contains them.
            let mut piece_holes: Vec<Vec<Vec2>> = Vec::new();
            let mut rest_holes: Vec<Vec<Vec2>> = Vec::new();
            for (index, hole) in region.holes_uv.iter().enumerate() {
                if index == hole_id {
                    continue;
                }
                match inside(hole[0], &piece_outer) {
                    Some(true) => piece_holes.push(hole.clone()),
                    Some(false) => rest_holes.push(hole.clone()),
                    None => return Err(unsupported()),
                }
            }
            let known = region.known.clone();
            let mut piece = Region {
                solid: face.solid,
                surface: face.surface,
                surface_id: face.surface_id,
                same_sense: face.same_sense,
                uv: piece_outer,
                uv_range: (Vec2::ZERO, Vec2::ZERO),
                holes_uv: piece_holes,
                known: known.clone(),
                resolve_grid: std::cell::RefCell::new(None),
            };
            refresh_range(&mut piece);
            region.holes_uv = rest_holes;
            region.holes_uv.push(remainder_hole);
            refresh_range(region);
            regions.push(piece);
        } else if id_a >= 0 && id_b >= 0 {
            // hole(i) -> hole(j): merge the two holes through the arc.
            let (i_id, j_id) = if id_a < id_b {
                (id_a as usize, id_b as usize)
            } else {
                (id_b as usize, id_a as usize)
            };
            let (i_vertex, j_vertex) = if id_a < id_b {
                (
                    hole_vertex[0].ok_or_else(unsupported)?,
                    hole_vertex[1].ok_or_else(unsupported)?,
                )
            } else {
                (
                    hole_vertex[1].ok_or_else(unsupported)?,
                    hole_vertex[0].ok_or_else(unsupported)?,
                )
            };
            let hole_i = region.holes_uv[i_id].clone();
            let hole_j = region.holes_uv[j_id].clone();
            let arc_p_to_q: Vec<Vec2> = if id_a < id_b {
                arc_uv.clone()
            } else {
                arc_uv.iter().rev().copied().collect()
            };
            let rot_i = rotate_loop_to(&hole_i, i_vertex);
            let rot_j = rotate_loop_to(&hole_j, j_vertex);
            let mut merged: Vec<Vec2> = Vec::new();
            merged.extend(rot_i.iter().copied());
            // Return to the bridge point before traversing the arc (see the
            // outer->hole merge above).
            merged.push(rot_i[0]);
            merged.extend(arc_p_to_q.iter().skip(1).copied());
            merged.extend(rot_j.iter().skip(1).copied());
            merged.extend(
                arc_p_to_q
                    .iter()
                    .rev()
                    .skip(1)
                    .take(arc_p_to_q.len().saturating_sub(1))
                    .copied(),
            );
            if merged.len() > 1
                && merged[0].distance(*merged.last().expect("non-empty")) <= UV_ROUNDOFF
            {
                merged.pop();
            }
            if loop_area2(&merged) * desired_sign > 0.0 {
                merged.reverse();
            }
            let old_holes = std::mem::take(&mut region.holes_uv);
            region.holes_uv = old_holes
                .into_iter()
                .enumerate()
                .filter(|(index, _)| *index != i_id && *index != j_id)
                .map(|(_, hole)| hole)
                .collect();
            region.holes_uv.push(merged);
            refresh_range(region);
        }
    }
    Ok(regions)
}

fn loop_min(uv: &[Vec2]) -> Vec2 {
    uv.iter()
        .fold(Vec2::splat(f64::INFINITY), |acc, &p| acc.min(p))
}

fn loop_max(uv: &[Vec2]) -> Vec2 {
    uv.iter()
        .fold(Vec2::splat(f64::NEG_INFINITY), |acc, &p| acc.max(p))
}

/// Per-boolean classification cache: a curved solid's tessellation is built
/// once and reused for every region tested against it.
struct Classifiers {
    prepared: [Option<plumb_topo::PreparedSolid>; 2],
}

impl Classifiers {
    fn new() -> Self {
        Self {
            prepared: [None, None],
        }
    }

    fn locate(
        &mut self,
        solid: usize,
        point: Vec3,
        solids: [&Brep; 2],
        tol: Tol,
    ) -> Result<PointLocation, BooleanError> {
        let other_index = 1 - solid;
        let other = solids[other_index];
        let planar = other.faces.iter().all(|face| {
            other
                .surface(face.surface)
                .is_some_and(|surface| surface.as_plane().is_some())
        });
        if planar {
            return locate_point(other, point, tol).map_err(BooleanError::Classify);
        }
        let prepared = match &mut self.prepared[other_index] {
            Some(prepared) => prepared,
            slot @ None => {
                let built =
                    plumb_topo::PreparedSolid::new(other, tol).map_err(BooleanError::Classify)?;
                *slot = Some(built);
                slot.as_mut().expect("just built")
            }
        };
        prepared.locate(point).map_err(BooleanError::Classify)
    }
}

fn locate_against(
    solid: usize,
    point: Vec3,
    a: &Brep,
    b: &Brep,
    tol: Tol,
    classifiers: &mut Classifiers,
) -> Result<PointLocation, BooleanError> {
    classifiers.locate(solid, point, [a, b], tol)
}

/// Replace a chain end that sits on the boundary by a point just outside, so
/// the split's strict crossing test sees the entry and exit.
fn extend_to_outside(
    chain: &[Vec2],
    loop_uv: &[Vec2],
    tol: Tol,
    periods: (Option<f64>, Option<f64>),
) -> Vec<Vec2> {
    let mut out = chain.to_vec();
    let n = out.len();
    if n < 2 {
        return out;
    }
    // Push an endpoint that sits within the marching band of the boundary
    // across it, by its actual distance plus a margin, so the split sees a
    // clean entry/exit even when the endpoint stops a trace step short.
    let band = tol.len * 10_000.0;
    // Insert a new point beyond the boundary; the original endpoint must
    // stay, or the split loses it (it becomes the exit/entry interior point).
    let extend_end = |out: &mut Vec<Vec2>, last: bool| {
        let index = if last { out.len() - 1 } else { 0 };
        let neighbor = if last { out[index - 1] } else { out[index + 1] };
        let segment = (out[index] - neighbor).length();
        if segment == 0.0 {
            return;
        }
        let distance = distance_to_loop_periodic(out[index], loop_uv, periods);
        // A recut full-period chain can end a marching step or two short of
        // the seam (the rotation puts the first interior point at the end),
        // which is a few segment lengths from the boundary rather than within
        // the fixed band. Extend from either, along the end direction: the
        // split still requires a genuine crossing with the boundary.
        if distance > band.max(segment * 4.0) {
            return;
        }
        // Push along the boundary's outward normal at the closest loop
        // segment, not along the arc tangent: when the arc meets the boundary
        // nearly tangentially (tangent almost parallel to the edge), tangent
        // extension slides along the edge and never crosses it, so the split
        // sees only one hit and drops the arc. The outward normal crosses the
        // nearest edge segment by construction. This applies only when the
        // endpoint's own copy is the frame copy (plain distance equals the
        // periodic distance); for a copy shifted by whole periods the plain
        // nearest segment may be a different edge whose normal pushes back
        // inside, so fall back to the tangent extension there.
        let endpoint = out[index];
        let mut closest: Option<(f64, Vec2, Vec2)> = None; // (distance, seg a, seg b)
        for edge in 0..loop_uv.len() {
            let a = loop_uv[edge];
            let b = loop_uv[(edge + 1) % loop_uv.len()];
            // Plain (non-periodic) closest segment in the arc's own frame:
            // arcs reaching here are already in the loop frame (sub-chains /
            // recut), and a period-shifted copy of the seam edge would report
            // the opposite outward normal, pushing the endpoint back inside.
            let shifted = endpoint;
            let ab = b - a;
            let len2 = ab.dot(ab);
            let t = if len2 == 0.0 {
                0.0
            } else {
                ((shifted - a).dot(ab) / len2).clamp(0.0, 1.0)
            };
            let d = shifted.distance(a + ab * t);
            if closest.is_none_or(|(current, _, _)| d < current) {
                closest = Some((d, a, b));
            }
        }
        let plain_distance = closest.map_or(distance, |(d, _, _)| d);
        let in_frame_copy = plain_distance <= distance + 1e-9; // numeric-const: period-copy equivalence tolerance
        // Tangent extension first (the historical behaviour): it crosses the
        // boundary cleanly whenever the arc meets it transversally. Only when
        // the tangent extension fails to cross any loop segment (arc meeting
        // the boundary near-tangentially, sliding along the edge) fall back
        // to the outward normal at the closest segment (in-frame copies only,
        // where that normal is well defined in the arc's own frame).
        let tangent_dir = (out[index] - neighbor) / segment;
        let tangent_extended = out[index] + tangent_dir * (distance + segment * 0.1 + tol.len);
        let tangent_crosses = (0..loop_uv.len()).any(|edge| {
            let a = loop_uv[edge];
            let b = loop_uv[(edge + 1) % loop_uv.len()];
            let lo = endpoint.min(tangent_extended);
            let hi = endpoint.max(tangent_extended);
            if a.x.max(b.x) < lo.x
                || a.x.min(b.x) > hi.x
                || a.y.max(b.y) < lo.y
                || a.y.min(b.y) > hi.y
            {
                return false;
            }
            // Also test the period-shifted copy of the extension segment:
            // the endpoint copy may sit a whole period away from the loop
            // frame copy that the split will see after sub-chain shifting.
            segment_intersection(endpoint, tangent_extended, a, b).is_some()
                || segment_intersection(
                    endpoint,
                    tangent_extended,
                    a + Vec2::new(periods.0.unwrap_or(0.0), periods.1.unwrap_or(0.0)),
                    b + Vec2::new(periods.0.unwrap_or(0.0), periods.1.unwrap_or(0.0)),
                )
                .is_some()
                || segment_intersection(
                    endpoint,
                    tangent_extended,
                    a - Vec2::new(periods.0.unwrap_or(0.0), periods.1.unwrap_or(0.0)),
                    b - Vec2::new(periods.0.unwrap_or(0.0), periods.1.unwrap_or(0.0)),
                )
                .is_some()
        });
        let extended = if tangent_crosses || !in_frame_copy {
            tangent_extended
        } else {
            match closest {
                Some((_, a, b)) => {
                    let edge_dir = b - a;
                    let normal = if loop_area2(loop_uv) >= 0.0 {
                        Vec2::new(edge_dir.y, -edge_dir.x)
                    } else {
                        Vec2::new(-edge_dir.y, edge_dir.x)
                    };
                    match normal.normalized() {
                        Some(n) => out[index] + n * (plain_distance + segment * 0.1 + tol.len),
                        None => tangent_extended,
                    }
                }
                None => tangent_extended,
            }
        };
        if last {
            out.push(extended);
        } else {
            out.insert(0, extended);
        }
    };
    extend_end(&mut out, false);
    extend_end(&mut out, true);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_topo::{box_brep, cylinder_brep, mass_properties, torus_brep};
    use std::f64::consts::PI;

    #[test]
    fn cylinder_box_intersection_is_the_truncated_cylinder() {
        let cylinder = cylinder_brep(1.0, 2.0).expect("cylinder");
        // z in [-1.5, 1.5]: the intersection is the cylinder from 0 to 1.5.
        let block = box_brep(Vec3::new(10.0, 10.0, 3.0)).expect("box");
        let result =
            crate::bsp::boolean_solids(&cylinder, &block, BooleanOp::Intersection, Tol::STANDARD)
                .unwrap_or_else(|error| panic!("{error}"));
        assert!(
            result
                .surfaces
                .iter()
                .any(|surface| matches!(surface, SurfaceGeom::Cylinder(_))),
            "the lateral surface must stay a cylinder"
        );
        let mass = mass_properties(&result).expect("mass");
        let expected = PI * 1.5;
        assert!(
            (mass.volume - expected).abs() / expected < 1e-6,
            "{} vs {expected}",
            mass.volume
        );
    }

    #[test]
    fn cylinder_through_box_union_leaves_holed_faces() {
        let cylinder = cylinder_brep(1.0, 4.0).expect("cylinder").transformed(
            plumb_math::Transform::from_parts(
                plumb_math::Quat::IDENTITY,
                Vec3::new(0.0, 0.0, -2.0),
                1.0,
            ),
        );
        let block = box_brep(Vec3::new(4.0, 4.0, 2.0)).expect("box");
        let result = crate::bsp::boolean_solids(&cylinder, &block, BooleanOp::Union, Tol::STANDARD)
            .unwrap_or_else(|error| panic!("{error}"));
        // Box faces really are holed in the result.
        assert!(
            result.faces.iter().any(|face| face.loops.len() > 1),
            "expected a face with a hole"
        );
        let mass = mass_properties(&result).expect("mass");
        let expected = 32.0 + 2.0 * PI;
        assert!(
            (mass.volume - expected).abs() / expected < 1e-6,
            "{} vs {expected}",
            mass.volume
        );
        let tol = Tol::new(1e-3, plumb_math::TOL_ANG); // numeric-const: coarse tolerance keeps the test fast
        let mesh = plumb_topo::tessellate(&result, tol).expect("tessellate");
        assert!(
            mesh.is_watertight(),
            "union tessellation must be watertight"
        );
    }

    #[test]
    fn rotated_tori_intersect_despite_disjoint_loop_bounds() {
        // C1/001270: two equal tori, rotated relative to each other. A
        // periodic face's boundary loop is the parameter-rectangle cross
        // (two circles), so its bounding box misses most of the surface and
        // the two loops' z spans are disjoint by ~1.4 mm, while the tori do
        // intersect. The overlap prefilter must use the surface's own
        // conservative bounds, or the pair is skipped and the difference
        // returns the uncut torus.
        use plumb_math::{Quat, Transform};
        let torus = || torus_brep(29.257929, 7.939362).expect("torus");
        let a = torus().transformed(Transform::from_parts(
            Quat::from_axis_angle(
                Vec3::new(-0.979017647109, 0.165473689707, 0.118923944871),
                2.793947301831,
            ),
            Vec3::new(-4.484971, -12.379288, 25.481257),
            1.0,
        ));
        let b = torus().transformed(Transform::from_parts(
            Quat::from_axis_angle(
                Vec3::new(0.023688000583, 0.112235992473, -0.993399194998),
                -0.211839164641,
            ),
            Vec3::new(0.157689, -2.748014, 0.086695),
            1.0,
        ));
        let result = crate::bsp::boolean_solids(&a, &b, BooleanOp::Difference, Tol::STANDARD)
            .unwrap_or_else(|error| panic!("{error}"));
        let mass = mass_properties(&result).expect("mass");
        // Ground truth from the independent boundary-integral oracle
        // (eval/ground_truth.py): 36222.2. The uncut torus is 36408.1.
        let expected = 36_222.2;
        assert!(
            (mass.volume - expected).abs() / expected < 1e-4,
            "{} vs {expected}",
            mass.volume
        );
    }

    #[test]
    fn coaxial_torus_lens_uses_exact_seams() {
        // C1/000686: the intersection of two coaxial tori is a thin lens whose
        // boundary is latitude circles on both tori plus meridian cuts. Chords
        // put the volume 2e-5 off the analytic value; exact circular seams
        // (and the meridian cuts rebuilt from the snapped corners) put it
        // within ~1e-8.
        let a = torus_brep(17.597116, 5.899191).expect("torus a");
        let b = torus_brep(8.798558, 2.949596).expect("torus b");
        let result = crate::bsp::boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD)
            .unwrap_or_else(|error| panic!("{error}"));
        let mass = mass_properties(&result).expect("mass");
        let expected = 2.189_389_142_753_599;
        assert!(
            (mass.volume - expected).abs() / expected < 1e-6,
            "{} vs {expected}",
            mass.volume
        );
    }

    #[test]
    fn cylinder_minus_box_is_the_cap_above_it() {
        let cylinder = cylinder_brep(1.0, 2.0).expect("cylinder");
        let block = box_brep(Vec3::new(10.0, 10.0, 3.0)).expect("box");
        let result =
            crate::bsp::boolean_solids(&cylinder, &block, BooleanOp::Difference, Tol::STANDARD)
                .unwrap_or_else(|error| panic!("{error}"));
        let mass = mass_properties(&result).expect("mass");
        let expected = PI * 0.5;
        assert!(
            (mass.volume - expected).abs() / expected < 1e-6,
            "{} vs {expected}",
            mass.volume
        );
    }
}
