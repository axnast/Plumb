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
use crate::bsp::{BooleanOp, Polygon, stitch};

/// Marching step as a fraction of the parameter diagonal. Smaller than the
/// intersector's default so the chord error of a seam is well below the
/// volume tolerance.
const MARCH_STEP: f64 = 0.0002;

/// Round-off scale in parameter space when matching a recomputed point.
const UV_ROUNDOFF: f64 = 1e-9; // numeric-const: parameter-space round-off, not a model tolerance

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
            let sample = match (previous_raw, uv.last()) {
                (Some(raw_previous), Some(&uv_previous)) => {
                    uv_previous + wrap_delta(raw - raw_previous, periods)
                }
                _ => raw,
            };
            previous_raw = Some(raw);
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

/// Re-cut an unwrapped chain polyline into the loop's period frame.
///
/// A chain that spans a full period (a closed seam circle) may be unwrapped
/// from any starting angle; rotating the sequence so it starts at the loop's
/// minimum in each periodic dimension (and shifting by whole periods) puts a
/// copy in the loop frame for splitting, without disturbing point pairing in
/// the stored chain (callers use the returned copy only).
fn recut_to_loop(uv: &[Vec2], loop_uv: &[Vec2], periods: (Option<f64>, Option<f64>)) -> Vec<Vec2> {
    let mut out: Vec<Vec2> = uv.to_vec();
    for dim in 0..2 {
        let period = match if dim == 0 { periods.0 } else { periods.1 } {
            Some(period) => period,
            None => continue,
        };
        let get = |p: &Vec2| if dim == 0 { p.x } else { p.y };
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for point in &out {
            lo = lo.min(get(point));
            hi = hi.max(get(point));
        }
        if hi - lo < period * 0.999 {
            continue;
        }
        // The loop's own cut: its first sample's value in this dimension (the
        // unwrapped loop starts there and spans one full period).
        let loop_lo = get(&loop_uv[0]);
        // Rotate at the seam crossing: just above the loop minimum for an
        // increasing sequence, just below the loop maximum for a decreasing
        // one. The tail shifts by one period in the direction of travel so
        // the rotated sequence stays continuous.
        let decreasing = get(&out[out.len() - 1]) < get(&out[0]);
        let start = if decreasing {
            // First point at or below the loop minimum, going down.
            (0..out.len())
                .find(|&i| get(&out[i]) < loop_lo)
                .unwrap_or(0)
        } else {
            (0..out.len())
                .min_by(|&a, &b| {
                    (get(&out[a]) - loop_lo)
                        .rem_euclid(period)
                        .total_cmp(&(get(&out[b]) - loop_lo).rem_euclid(period))
                })
                .expect("non-empty chain")
        };
        let tail_shift = if decreasing { -period } else { period };
        let mut rotated: Vec<Vec2> = Vec::with_capacity(out.len());
        for k in 0..out.len() {
            let index = (start + k) % out.len();
            let mut point = out[index];
            if k + start >= out.len() {
                if dim == 0 {
                    point.x += tail_shift;
                } else {
                    point.y += tail_shift;
                }
            }
            rotated.push(point);
        }
        // Shift by whole periods so the start lands in [loop_lo, loop_lo+period).
        let first = get(&rotated[0]);
        let shift = loop_lo + (first - loop_lo).rem_euclid(period) - first;
        for point in &mut rotated {
            if dim == 0 {
                point.x += shift;
            } else {
                point.y += shift;
            }
        }
        out = rotated;
    }
    // Rotation can duplicate the seam point (the chain's two ends are the
    // same physical point a period apart): drop consecutive duplicates.
    let mut deduped: Vec<Vec2> = Vec::with_capacity(out.len());
    for point in out {
        if deduped
            .last()
            .is_none_or(|&prev: &Vec2| prev.distance(point) > UV_ROUNDOFF)
        {
            deduped.push(point);
        }
    }
    deduped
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
                let crossings = |uv: &[Vec2], loop_uv: &[Vec2], cuts: &mut Vec<f64>| {
                    let mut edge_min: Vec<Vec2> = Vec::with_capacity(loop_uv.len());
                    let mut edge_max: Vec<Vec2> = Vec::with_capacity(loop_uv.len());
                    for edge in 0..loop_uv.len() {
                        let c = loop_uv[edge];
                        let d = loop_uv[(edge + 1) % loop_uv.len()];
                        edge_min.push(c.min(d));
                        edge_max.push(c.max(d));
                    }
                    for k in 0..uv.len().saturating_sub(1) {
                        let (p, q) = (uv[k], uv[k + 1]);
                        let (lo, hi) = (p.min(q), p.max(q));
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
                            if let Some((t, _, _)) = segment_intersection(p, q, c, d)
                                && t > 0.0
                                && t < 1.0
                            {
                                cuts.push(k as f64 + t);
                            }
                        }
                    }
                };
                crossings(&uv_a, &a.loop_uv, &mut cuts);
                crossings(&uv_b, &b.loop_uv, &mut cuts);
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
                    for (uv, loop_uv) in [(&mut ua, &a.loop_uv), (&mut ub, &b.loop_uv)] {
                        let threshold = step_uv(uv).max(tol.len);
                        let last_index = uv.len() - 1;
                        for index in [0, last_index] {
                            let (distance, projection) = closest_on_loop(uv[index], loop_uv);
                            if distance <= threshold {
                                uv[index] = projection;
                            }
                        }
                    }
                    if xyz.len() > 2
                        && xyz[0].distance(*xyz.last().expect("non-empty")) <= step_xyz * 2.0
                    {
                        let first = xyz[0];
                        *xyz.last_mut().expect("non-empty") = first;
                    }
                    let (mut xyz, mut ua, mut ub) = (xyz, ua, ub);
                    absorb_loop_points(&mut xyz, &mut ua, &mut ub, a, true, tol);
                    absorb_loop_points(&mut xyz, &mut ua, &mut ub, b, false, tol);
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
        if let Some((distance2, k, t)) = best_uv
            && distance2 <= uv_tol * uv_tol
        {
            insertions.push((k, t, point, luv));
        } else if let Some((distance2, k, t)) = best
            && distance2 <= tol.len * tol.len
        {
            insertions.push((k, t, point, luv));
        }
    }
    if insertions.is_empty() {
        return;
    }
    insertions.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)));
    // Snap insertions that land on an existing chain point onto it.
    let mut pure: Vec<(usize, f64, Vec3, Vec2)> = Vec::new();
    for (k, t, point, luv) in insertions {
        if t < 0.5 && point.distance(xyz[k]) <= tol.len {
            xyz[k] = point;
            if is_a {
                uv_a[k] = luv;
            } else {
                uv_b[k] = luv;
            }
        } else if t >= 0.5 && point.distance(xyz[k + 1]) <= tol.len {
            xyz[k + 1] = point;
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
                new_b.push(uv_b[k].lerp(uv_b[k + 1], t));
            } else {
                new_b.push(luv);
                new_a.push(uv_a[k].lerp(uv_a[k + 1], t));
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
    let mut used = vec![false; segments.len()];
    let mut chains = Vec::new();
    for start in 0..segments.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let (mut uv, mut xyz) = segments[start].clone();
        // Extend forward.
        loop {
            let tail = *uv.last().expect("non-empty");
            let mut extended = false;
            for (index, (candidate, candidate_xyz)) in segments.iter().enumerate() {
                if used[index] {
                    continue;
                }
                let head = candidate[0];
                let tail_of_candidate = *candidate.last().expect("non-empty");
                if head.distance(tail) <= tol.len {
                    uv.extend(candidate.iter().skip(1));
                    xyz.extend(candidate_xyz.iter().skip(1));
                    used[index] = true;
                    extended = true;
                    break;
                }
                if tail_of_candidate.distance(tail) <= tol.len {
                    uv.extend(candidate.iter().rev().skip(1));
                    xyz.extend(candidate_xyz.iter().rev().skip(1));
                    used[index] = true;
                    extended = true;
                    break;
                }
            }
            if !extended {
                break;
            }
        }
        // Extend backward.
        loop {
            let head = uv[0];
            let mut extended = false;
            for (index, (candidate, candidate_xyz)) in segments.iter().enumerate() {
                if used[index] {
                    continue;
                }
                let tail_of_candidate = *candidate.last().expect("non-empty");
                if tail_of_candidate.distance(head) <= tol.len {
                    let mut new_uv: Vec<Vec2> = candidate.iter().rev().copied().collect();
                    let mut new_xyz: Vec<Vec3> = candidate_xyz.iter().rev().copied().collect();
                    new_uv.extend(uv.iter().skip(1));
                    new_xyz.extend(xyz.iter().skip(1));
                    uv = new_uv;
                    xyz = new_xyz;
                    used[index] = true;
                    extended = true;
                    break;
                }
                if candidate[0].distance(head) <= tol.len {
                    let mut new_uv: Vec<Vec2> = candidate.clone();
                    let mut new_xyz: Vec<Vec3> = candidate_xyz.clone();
                    new_uv.extend(uv.iter().skip(1));
                    new_xyz.extend(xyz.iter().skip(1));
                    uv = new_uv;
                    xyz = new_xyz;
                    used[index] = true;
                    extended = true;
                    break;
                }
            }
            if !extended {
                break;
            }
        }
        // A chain whose ends lie on the face boundary is a chord, even when the
        // two ends are the same 3D point (the two sides of a periodic seam).
        // Otherwise it closes on itself when its ends meet within a marching
        // step.
        let band = tol.len * 10_000.0;
        let periods = face.surface.periods();
        let first_boundary = distance_to_loop_periodic(uv[0], &face.loop_uv, periods) <= band;
        let last_boundary =
            distance_to_loop_periodic(*uv.last().expect("non-empty"), &face.loop_uv, periods)
                <= band;
        let step = uv
            .windows(2)
            .map(|pair| pair[0].distance(pair[1]))
            .fold(0.0, f64::max);
        let gap = xyz[0].distance(*xyz.last().expect("non-empty"));
        let closed =
            uv.len() > 2 && !(first_boundary && last_boundary) && gap <= step.max(tol.len) * 2.0;
        chains.push(Chain { uv, xyz, closed });
    }
    chains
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
}

impl Region {
    fn resolve(&self, point: Vec2) -> Vec3 {
        for &(uv, xyz) in &self.known {
            if uv == point {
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
        const RESOLVE_SNAP: f64 = 1e-2; // numeric-const: uv snap band at marching scale
        let mut best: Option<(f64, Vec3)> = None;
        for &(uv, xyz) in &self.known {
            let delta = plumb_geom::wrap_delta(point - uv, periods);
            let mut distance = delta.length();
            for dim in 0..2 {
                let (value, lo, hi, periodic) = match dim {
                    0 => (point.x, self.uv_range.0.x, self.uv_range.1.x, periods.0),
                    _ => (point.y, self.uv_range.0.y, self.uv_range.1.y, periods.1),
                };
                if periodic.is_none() {
                    continue;
                }
                let d = if dim == 0 { delta.x } else { delta.y };
                if value - lo <= RESOLVE_SNAP && d > 0.0 {
                    distance += 1e6;
                } else if hi - value <= RESOLVE_SNAP && d < 0.0 {
                    distance += 1e6;
                }
            }
            if best.is_none_or(|(current, _)| distance < current) {
                best = Some((distance, xyz));
            }
        }
        if let Some((distance, xyz)) = best
            && distance <= RESOLVE_SNAP
        {
            return xyz;
        }
        self.surface.eval(point)
    }

    fn contains(&self, point: Vec2) -> bool {
        inside(point, &self.uv) == Some(true)
            && self
                .holes_uv
                .iter()
                .all(|hole| inside(point, hole) != Some(true))
    }

    fn interior_point(&self) -> Option<Vec2> {
        let centroid = self.uv.iter().fold(Vec2::ZERO, |sum, &p| sum + p) / self.uv.len() as f64;
        if self.contains(centroid) {
            return Some(centroid);
        }
        let n = self.uv.len();
        for index in 0..n {
            let a = self.uv[(index + n - 1) % n];
            let b = self.uv[index];
            let c = self.uv[(index + 1) % n];
            let center = (a + b + c) / 3.0;
            if self.contains(center) {
                return Some(center);
            }
        }
        // Fall back to points inset from edge midpoints toward the centroid,
        // for regions whose centroid and vertex triangles land in a hole.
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

/// Run the boolean through the face arrangement.
pub(crate) fn boolean_arrangement(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    tol: Tol,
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
            if chains.len() != 1 {
                return Err(BooleanError::UnsupportedArrangement);
            }
            let mut chain = chains.pop().expect("checked");
            // Snap the traced ends together: the two ends of a closed curve are
            // one point, and the stitch welds by coordinates.
            let first = chain.xyz[0];
            if let Some(last) = chain.xyz.last_mut() {
                *last = first;
            }
            let mut interior_uv = chain.uv.clone();
            interior_uv.pop();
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
            // closed curve as its hole, wound opposite to the outer loop.
            let outer_area: f64 = (0..face.loop_uv.len())
                .map(|i| face.loop_uv[i].cross(face.loop_uv[(i + 1) % face.loop_uv.len()]))
                .sum();
            let mut hole_uv = interior_uv.clone();
            let hole_area: f64 = (0..hole_uv.len())
                .map(|i| hole_uv[i].cross(hole_uv[(i + 1) % hole_uv.len()]))
                .sum();
            if hole_area * outer_area > 0.0 {
                hole_uv.reverse();
            }
            let mut complement = base_region(face, face.loop_uv.clone());
            complement.holes_uv.push(hole_uv);
            for (uv, xyz) in chain.uv.iter().zip(&chain.xyz) {
                complement.known.push((*uv, *xyz));
            }
            regions.push(complement);
        } else {
            let mut pieces_uv = vec![face.loop_uv.clone()];
            for chain in &chains {
                if chain.uv.len() < 2 {
                    continue;
                }
                if chain.uv[0].distance(*chain.uv.last().expect("non-empty")) <= tol.len {
                    continue;
                }
                // A chain running along the face boundary does not partition
                // the interior; splitting by it only creates sliver pieces.
                // The band is at marching-step scale: a seam that coincides
                // with a rim deviates from it by the trace step, not by model
                // tolerance, and its parameter copy may sit a full period away
                // from the loop's copy.
                let band = tol.len * 10_000.0;
                let periods = face.surface.periods();
                if chain
                    .uv
                    .iter()
                    .all(|&p| distance_to_loop_periodic(p, &face.loop_uv, periods) <= band)
                {
                    continue;
                }
                let chain_in_loop = recut_to_loop(&chain.uv, &face.loop_uv, face.surface.periods());
                let extended = extend_to_outside(&chain_in_loop, &face.loop_uv, tol, periods);
                let mut next = Vec::new();
                for piece in pieces_uv {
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
            for uv in pieces_uv {
                let mut region = base_region(face, uv);
                for chain in &chains {
                    for (uv, xyz) in chain.uv.iter().zip(&chain.xyz) {
                        region.known.push((*uv, *xyz));
                    }
                }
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
            let Some(flip) = keep(op, region.solid == 0, location) else {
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
    stitch(pieces, tol, &[a, b])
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
    }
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
        let distance = distance_to_loop_periodic(out[index], loop_uv, periods);
        if distance > band {
            return;
        }
        let segment = (out[index] - neighbor).length();
        if segment == 0.0 {
            return;
        }
        let direction = (out[index] - neighbor) / segment;
        let extended = out[index] + direction * (distance + segment * 0.1 + tol.len);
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
    use plumb_topo::{box_brep, cylinder_brep, mass_properties};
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
