//! Trim-aware tessellation.
//!
//! Edge samples are computed once per edge and shared by both adjacent faces,
//! so the output mesh is watertight by construction. Face interiors are
//! triangulated in parameter space by ear clipping; holes are bridged into
//! the outer polygon first. Curved faces are refined within the sagitta bound
//! with boundary segments held fixed.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use plumb_geom::{CurveSamples, Mesh, Surface};
use plumb_math::{Tol, Vec2, Vec3};

use crate::brep::{Brep, EdgeId, FaceId, LoopId};
use crate::geom::SurfaceGeom;

/// Why tessellation could not finish.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TessError {
    DanglingReference,
    UnsupportedSurface { face: FaceId },
    MultipleLoopsUnsupported { face: FaceId },
    DegenerateLoop { face: FaceId },
    OpenLoop { loop_: LoopId },
    Untriangulable { face: FaceId },
    Empty,
}

impl fmt::Display for TessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingReference => write!(f, "dangling B-rep reference"),
            Self::UnsupportedSurface { face } => {
                write!(
                    f,
                    "face {} has a surface that is not tessellated yet",
                    face.0
                )
            }
            Self::MultipleLoopsUnsupported { face } => {
                write!(f, "face {} has holes, not tessellated yet", face.0)
            }
            Self::DegenerateLoop { face } => write!(f, "face {} has a degenerate loop", face.0),
            Self::OpenLoop { loop_ } => write!(f, "loop {} is not closed", loop_.0),
            Self::Untriangulable { face } => write!(f, "face {} cannot be triangulated", face.0),
            Self::Empty => write!(f, "the B-rep has no tessellated faces"),
        }
    }
}

impl std::error::Error for TessError {}

/// Tessellate every face of a B-rep into one triangle mesh.
///
/// # Errors
///
/// Returns [`TessError`] for dangling references, curved surfaces (not yet),
/// faces with holes, degenerate loops or untriangulable polygons.
pub fn tessellate(brep: &Brep, tol: Tol) -> Result<Mesh, TessError> {
    let mut positions: Vec<Vec3> = Vec::new();
    let mut normals: Vec<Vec3> = Vec::new();
    let mut indices: Vec<[u32; 3]> = Vec::new();
    let mut cache: BTreeMap<EdgeId, Vec<Vec3>> = BTreeMap::new();

    for (index, face) in brep.faces.iter().enumerate() {
        let face_id = FaceId(index as u32);
        let surface = brep
            .surface(face.surface)
            .ok_or(TessError::DanglingReference)?;
        if face.loops.is_empty() {
            return Err(TessError::DegenerateLoop { face: face_id });
        }
        let (points, uv) = loop_samples(brep, face.loops[0], surface, tol, &mut cache)?;
        if points.len() < 3 {
            return Err(TessError::DegenerateLoop { face: face_id });
        }
        // Orient the loop counter-clockwise as seen from outside.
        let centroid = uv.iter().fold(Vec2::ZERO, |acc, &p| acc + p) / uv.len() as f64;
        let reference = surface.normal(centroid).unwrap_or(Vec3::Z);
        let outward = if face.same_sense {
            reference
        } else {
            -reference
        };
        let area: f64 = (0..uv.len())
            .map(|i| uv[i].cross(uv[(i + 1) % uv.len()]))
            .sum();
        let desired = if face.same_sense { 1.0 } else { -1.0 };
        let mut order: Vec<u32> = (0..uv.len() as u32).collect();
        if area * desired < 0.0 {
            order.reverse();
        }
        let polygon: Vec<Vec2> = order.iter().map(|&i| uv[i as usize]).collect();
        let ordered_points: Vec<Vec3> = order.iter().map(|&i| points[i as usize]).collect();
        // Holes: bridge each hole loop into the outer polygon so the existing
        // single-polygon triangulation paths apply unchanged.
        let (polygon, ordered_points) = if face.loops.len() > 1 {
            let mut holes = Vec::with_capacity(face.loops.len() - 1);
            for &hole_loop in &face.loops[1..] {
                let (hole_points, hole_uv) =
                    loop_samples(brep, hole_loop, surface, tol, &mut cache)?;
                if hole_points.len() < 3 {
                    return Err(TessError::DegenerateLoop { face: face_id });
                }
                holes.push((hole_uv, hole_points));
            }
            bridge_holes(polygon, ordered_points, holes)
                .ok_or(TessError::Untriangulable { face: face_id })?
        } else {
            (polygon, ordered_points)
        };
        let triangles = triangulate(&polygon).ok_or(TessError::Untriangulable { face: face_id })?;

        if surface.as_plane().is_some() {
            let base = positions.len() as u32;
            normals.extend(std::iter::repeat_n(outward, ordered_points.len()));
            for triangle in triangles {
                let p = triangle.map(|i| ordered_points[i as usize]);
                if p[0].distance(p[1]) == 0.0
                    || p[1].distance(p[2]) == 0.0
                    || p[2].distance(p[0]) == 0.0
                {
                    continue;
                }
                indices.push(triangle.map(|i| base + i));
            }
            positions.extend(ordered_points);
        } else if face.loops.len() == 1
            && let Some((grid_points, grid_uv, grid_triangles)) =
                structured_grid(surface, &polygon, &ordered_points, tol.len)
                    .or_else(|| sphere_pole_grid(surface, &polygon, &ordered_points, tol.len))
        {
            // Structured-grid path for full-period parameter rectangles
            // (torus faces, cylinder/cone laterals) and for sphere octants
            // (a partial-period rectangle with one collapsed pole edge).
            // See `structured_grid` and `sphere_pole_grid`.
            let base = positions.len() as u32;
            for triangle in grid_triangles {
                let p = triangle.map(|i| grid_points[i as usize]);
                if p[0].distance(p[1]) == 0.0
                    || p[1].distance(p[2]) == 0.0
                    || p[2].distance(p[0]) == 0.0
                {
                    continue;
                }
                indices.push(triangle.map(|i| base + i));
            }
            normals.extend(grid_uv.iter().map(|&uv| {
                surface
                    .normal(uv)
                    .map(|normal| if face.same_sense { normal } else { -normal })
                    .unwrap_or(outward)
            }));
            positions.extend(grid_points);
        } else {
            let zip =
                zip_triangulation(&polygon).ok_or(TessError::Untriangulable { face: face_id })?;
            // The two copies of a periodic seam are the same point evaluated
            // through different curves, so their last bits can differ. Snap
            // coincident points to identical coordinates: seam-spanning
            // triangles then collapse exactly and drop out, and their
            // neighbours share the identified edge.
            let mut ordered_points = ordered_points;
            snap_coincident(&mut ordered_points);
            let mut refiner = Refiner::new(surface, &polygon, &ordered_points, tol.len / 4.0);
            let refined = refiner.refine(zip);
            let refined = make_conforming(&refined, &refiner.midpoints);
            let base = positions.len() as u32;
            for triangle in refined {
                if refiner.is_degenerate(triangle) {
                    continue;
                }
                indices.push(triangle.map(|i| base + i));
            }
            // One normal per position, so normals stay aligned with positions.
            normals.extend(refiner.uv.iter().map(|&uv| {
                surface
                    .normal(uv)
                    .map(|normal| if face.same_sense { normal } else { -normal })
                    .unwrap_or(outward)
            }));
            positions.extend(refiner.points.iter().copied());
        }
    }

    if indices.is_empty() {
        return Err(TessError::Empty);
    }
    // Weld coincident positions across faces: the same point reached through
    // different parameter values (a pole, a seam) can differ in its last bits.
    snap_coincident(&mut positions);
    Ok(Mesh::with_normals(positions, normals, indices))
}

/// Whether `point` is strictly inside `polygon` (exact `orient2d` parity).
fn point_in_polygon(point: Vec2, polygon: &[Vec2]) -> bool {
    use plumb_math::Sign;
    let mut inside = false;
    let n = polygon.len();
    for index in 0..n {
        let a = polygon[index];
        let b = polygon[(index + 1) % n];
        let side = plumb_math::orient2d(a, b, point);
        let crosses = (a.y > point.y) != (b.y > point.y);
        if crosses {
            match side {
                Sign::Positive if b.y > a.y => inside = !inside,
                Sign::Negative if b.y < a.y => inside = !inside,
                _ => {}
            }
        }
    }
    inside
}

/// Whether segments `ab` and `cd` properly cross (exact `orient2d` test).
fn segments_cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> bool {
    use plumb_math::Sign;
    let opposite = |p: Sign, q: Sign| {
        (p == Sign::Positive && q == Sign::Negative) || (p == Sign::Negative && q == Sign::Positive)
    };
    opposite(plumb_math::orient2d(a, b, c), plumb_math::orient2d(a, b, d))
        && opposite(plumb_math::orient2d(c, d, a), plumb_math::orient2d(c, d, b))
}

/// Bridge every hole into the outer polygon, returning one weakly simple
/// polygon (bridge vertices duplicated) and its matching 3D points.
///
/// Holes must be wound opposite to the outer polygon. Each hole is connected
/// from its rightmost point to the nearest visible vertex of the growing
/// polygon; visibility is decided with exact `orient2d` tests.
fn bridge_holes(
    outer_uv: Vec<Vec2>,
    outer_points: Vec<Vec3>,
    mut holes: Vec<(Vec<Vec2>, Vec<Vec3>)>,
) -> Option<(Vec<Vec2>, Vec<Vec3>)> {
    let signed_area = |polygon: &[Vec2]| -> f64 {
        (0..polygon.len())
            .map(|i| polygon[i].cross(polygon[(i + 1) % polygon.len()]))
            .sum()
    };
    let outer_sign = signed_area(&outer_uv).signum();
    for (hole_uv, hole_points) in &mut holes {
        if signed_area(hole_uv).signum() == outer_sign {
            hole_uv.reverse();
            hole_points.reverse();
        }
    }
    holes.sort_by(|a, b| {
        let rightmost = |hole: &(Vec<Vec2>, Vec<Vec3>)| {
            hole.0.iter().map(|p| p.x).fold(f64::NEG_INFINITY, f64::max)
        };
        rightmost(b).total_cmp(&rightmost(a))
    });

    let mut merged_uv = outer_uv;
    let mut merged_points = outer_points;
    for (hole_uv, hole_points) in holes {
        let hole_start = (0..hole_uv.len())
            .max_by(|&a, &b| {
                hole_uv[a]
                    .x
                    .total_cmp(&hole_uv[b].x)
                    .then(hole_uv[a].y.total_cmp(&hole_uv[b].y))
            })
            .expect("non-empty hole");
        let anchor = hole_uv[hole_start];
        let mut candidates: Vec<usize> = (0..merged_uv.len()).collect();
        candidates.sort_by(|&a, &b| {
            merged_uv[a]
                .distance(anchor)
                .total_cmp(&merged_uv[b].distance(anchor))
        });
        let mut bridge_at: Option<usize> = None;
        'candidates: for candidate in candidates {
            let target = merged_uv[candidate];
            let midpoint = (anchor + target) * 0.5;
            if !point_in_polygon(midpoint, &merged_uv) || point_in_polygon(midpoint, &hole_uv) {
                continue;
            }
            let n = merged_uv.len();
            for index in 0..n {
                if index == candidate || (index + 1) % n == candidate {
                    continue;
                }
                if segments_cross(anchor, target, merged_uv[index], merged_uv[(index + 1) % n]) {
                    continue 'candidates;
                }
            }
            let hn = hole_uv.len();
            for index in 0..hn {
                if index == hole_start || (index + 1) % hn == hole_start {
                    continue;
                }
                if segments_cross(anchor, target, hole_uv[index], hole_uv[(index + 1) % hn]) {
                    continue 'candidates;
                }
            }
            bridge_at = Some(candidate);
            break;
        }
        let candidate = bridge_at?;
        // Splice: [0..=candidate] + hole rotated from `hole_start` + back
        // through the bridge + (candidate+1..).
        let rotated_uv: Vec<Vec2> = (0..hole_uv.len())
            .map(|k| hole_uv[(hole_start + k) % hole_uv.len()])
            .collect();
        let rotated_points: Vec<Vec3> = (0..hole_points.len())
            .map(|k| hole_points[(hole_start + k) % hole_points.len()])
            .collect();
        let mut new_uv: Vec<Vec2> = merged_uv[..=candidate].to_vec();
        let mut new_points: Vec<Vec3> = merged_points[..=candidate].to_vec();
        new_uv.extend(rotated_uv.iter().copied());
        new_points.extend(rotated_points.iter().copied());
        new_uv.push(hole_uv[hole_start]);
        new_points.push(hole_points[hole_start]);
        new_uv.push(merged_uv[candidate]);
        new_points.push(merged_points[candidate]);
        new_uv.extend(merged_uv[candidate + 1..].iter().copied());
        new_points.extend(merged_points[candidate + 1..].iter().copied());
        merged_uv = new_uv;
        merged_points = new_points;
    }
    Some((merged_uv, merged_points))
}

pub(crate) fn loop_samples(
    brep: &Brep,
    loop_id: LoopId,
    surface: &SurfaceGeom,
    tol: Tol,
    cache: &mut BTreeMap<EdgeId, Vec<Vec3>>,
) -> Result<(Vec<Vec3>, Vec<Vec2>), TessError> {
    let loop_ = brep.loop_(loop_id).ok_or(TessError::DanglingReference)?;
    let mut points: Vec<Vec3> = Vec::new();
    let mut raws: Vec<Vec2> = Vec::new();
    let mut coedge_id = *loop_
        .coedges
        .first()
        .ok_or(TessError::OpenLoop { loop_: loop_id })?;
    for _ in 0..loop_.coedges.len() {
        let coedge = brep.coedge(coedge_id).ok_or(TessError::DanglingReference)?;
        let mut samples = edge_samples(brep, coedge.edge, tol, cache)?;
        if !coedge.sense {
            samples.reverse();
        }
        if !points.is_empty() {
            samples.remove(0);
        }
        for point in samples {
            points.push(point);
            raws.push(
                surface
                    .invert(point)
                    .unwrap_or_else(|| surface.closest_point(point).0),
            );
        }
        coedge_id = coedge.next;
    }
    // Unwrap across periodic seams. At a degenerate parameter point (a sphere
    // pole, where the azimuth is undefined) the incoming azimuth is kept for
    // that sample and unwrapping restarts afterwards, so the pole appears as
    // two parameter points joined by a top edge instead of a spike.
    let periods = surface.periods();
    let max_metric = raws
        .iter()
        .map(|&raw| surface.param_metric(raw))
        .fold(0.0_f64, f64::max);
    // Relative degeneracy threshold, not a model tolerance: a parameter point
    // whose metric is this far below the loop maximum is a pole-like point.
    const DEGENERATE_METRIC: f64 = 1e-9; // numeric-const: relative degeneracy threshold
    let degenerate =
        |raw: Vec2| max_metric > 0.0 && surface.param_metric(raw) <= max_metric * DEGENERATE_METRIC;
    let mut uv: Vec<Vec2> = Vec::with_capacity(raws.len());
    let mut sampled_points: Vec<Vec3> = Vec::with_capacity(points.len());
    let mut previous_raw: Option<Vec2> = None;
    for index in 0..raws.len() {
        let raw = raws[index];
        if degenerate(raw) {
            match uv.last() {
                Some(&previous) => {
                    // Duplicate the degenerate point: one copy with the
                    // incoming azimuth, one with the outgoing azimuth. The
                    // segment between them is the identified top edge, like a
                    // cylinder seam, instead of a spike.
                    uv.push(Vec2::new(previous.x, raw.y));
                    sampled_points.push(points[index]);
                    if index + 1 < raws.len() {
                        let next = raws[index + 1];
                        let anchored = match periods.0 {
                            Some(period) => {
                                next.x + ((previous.x - next.x) / period).round() * period
                            }
                            None => next.x,
                        };
                        uv.push(Vec2::new(anchored, raw.y));
                        sampled_points.push(points[index]);
                    }
                }
                None => {
                    uv.push(raw);
                    sampled_points.push(points[index]);
                }
            }
            previous_raw = None;
            continue;
        }
        let sample = match (previous_raw, uv.last()) {
            (Some(raw_previous), Some(&uv_previous)) => {
                uv_previous + plumb_geom::wrap_delta(raw - raw_previous, periods)
            }
            // Restarting after a degenerate sample: anchor this segment at the
            // period copy nearest the previous point, so the polygon stays
            // contiguous across seams.
            (_, Some(&uv_previous)) => {
                let shift = |value: f64, reference: f64, period: Option<f64>| match period {
                    Some(period) => ((reference - value) / period).round() * period,
                    None => 0.0,
                };
                raw + Vec2::new(
                    shift(raw.x, uv_previous.x, periods.0),
                    shift(raw.y, uv_previous.y, periods.1),
                )
            }
            _ => raw,
        };
        previous_raw = Some(raw);
        uv.push(sample);
        sampled_points.push(points[index]);
    }
    if coedge_id != loop_.coedges[0] {
        return Err(TessError::OpenLoop { loop_: loop_id });
    }
    if sampled_points.len() > 1
        && sampled_points[0].distance(sampled_points[sampled_points.len() - 1]) <= tol.len
    {
        sampled_points.pop();
        uv.pop();
    }
    Ok((sampled_points, uv))
}

fn edge_samples(
    brep: &Brep,
    edge_id: EdgeId,
    tol: Tol,
    cache: &mut BTreeMap<EdgeId, Vec<Vec3>>,
) -> Result<Vec<Vec3>, TessError> {
    if let Some(samples) = cache.get(&edge_id) {
        return Ok(samples.clone());
    }
    let edge = brep.edge(edge_id).ok_or(TessError::DanglingReference)?;
    let curve = brep.curve(edge.curve).ok_or(TessError::DanglingReference)?;
    let mut samples = CurveSamples {
        curve,
        t_range: (edge.t0, edge.t1),
        max_chord_error: tol.len / 4.0,
    }
    .polyline();
    // A closed edge ends where it starts, but the two evaluations can differ in
    // the last bits. Force them identical so every face that uses the edge sees
    // exactly the same points and the seam closes.
    if edge.v0 == edge.v1 && samples.len() > 1 {
        let first = samples[0];
        if let Some(last) = samples.last_mut() {
            *last = first;
        }
    }
    cache.insert(edge_id, samples.clone());
    Ok(samples)
}

/// Whether `polygon` is counter-clockwise and convex (collinear vertices are
/// allowed).
fn is_ccw_convex(polygon: &[Vec2]) -> bool {
    let n = polygon.len();
    if n < 3 {
        return false;
    }
    let area: f64 = (0..n).map(|i| polygon[i].cross(polygon[(i + 1) % n])).sum();
    area > 0.0
        && (0..n).all(|i| {
            plumb_math::orient2d(polygon[(i + n - 1) % n], polygon[i], polygon[(i + 1) % n])
                != plumb_math::Sign::Negative
        })
}

/// Triangulate a simple polygon. Counter-clockwise convex polygons use a
/// linear fan, which is exactly edge-balanced; everything else goes through
/// ear clipping.
fn triangulate(polygon: &[Vec2]) -> Option<Vec<[u32; 3]>> {
    let n = polygon.len();
    if n < 3 {
        return None;
    }
    if is_ccw_convex(polygon) {
        let triangles = (1..n - 1).map(|i| [0, i as u32, (i + 1) as u32]).collect();
        return Some(triangles);
    }
    ear_clip(polygon)
}

/// Triangulate a curved face's boundary polygon. Convex polygons are zipped
/// between opposite boundary chains, which keeps triangles local instead of
/// fanning long chords across the region.
fn zip_triangulation(polygon: &[Vec2]) -> Option<Vec<[u32; 3]>> {
    let n = polygon.len();
    if n < 3 {
        return None;
    }
    if is_ccw_convex(polygon) {
        // Convex: zip the two boundary chains between a vertex and the vertex
        // farthest from it, which keeps every triangle local.
        let far = (1..n)
            .max_by(|&a, &b| {
                polygon[a]
                    .distance(polygon[0])
                    .total_cmp(&polygon[b].distance(polygon[0]))
            })
            .unwrap_or(n - 1);
        let chain_a: Vec<u32> = (0..=far as u32).collect();
        let mut chain_b: Vec<u32> = vec![0];
        chain_b.extend((far as u32..n as u32).rev());
        let mut triangles = Vec::with_capacity(n - 2);
        let mut ia = 1_usize;
        let mut ib = 1_usize;
        triangles.push([chain_a[0], chain_a[1], chain_b[1]]);
        while ia + 1 < chain_a.len() || ib + 1 < chain_b.len() {
            let advance_a = ib + 1 == chain_b.len()
                || (ia + 1 < chain_a.len()
                    && polygon[chain_a[ia + 1] as usize].distance(polygon[chain_b[ib] as usize])
                        < polygon[chain_b[ib + 1] as usize]
                            .distance(polygon[chain_a[ia] as usize]));
            if advance_a {
                triangles.push([chain_a[ia], chain_a[ia + 1], chain_b[ib]]);
                ia += 1;
            } else {
                triangles.push([chain_a[ia], chain_b[ib + 1], chain_b[ib]]);
                ib += 1;
            }
        }
        triangles.retain(|t| t[0] != t[1] && t[1] != t[2] && t[2] != t[0]);
        return Some(triangles);
    }
    ear_clip(polygon)
}

/// Ear clipping of a simple polygon in 2D. Preserves the input orientation.
fn ear_clip(polygon: &[Vec2]) -> Option<Vec<[u32; 3]>> {
    let n = polygon.len();
    if n < 3 {
        return None;
    }
    let mut indices: Vec<u32> = (0..n as u32).collect();
    // Work counter-clockwise, then undo the reversal on output.
    let area: f64 = (0..n).map(|i| polygon[i].cross(polygon[(i + 1) % n])).sum();
    let reversed = area < 0.0;
    if reversed {
        indices.reverse();
    }
    let mut triangles = Vec::with_capacity(n - 2);
    let mut guard = 0;
    while indices.len() > 3 {
        let m = indices.len();
        let mut clipped = false;
        for k in 0..m {
            let prev = indices[(k + m - 1) % m];
            let cur = indices[k];
            let next = indices[(k + 1) % m];
            let (a, b, c) = (
                polygon[prev as usize],
                polygon[cur as usize],
                polygon[next as usize],
            );
            if !is_convex(a, b, c) {
                continue;
            }
            // Bridge vertices duplicated by hole bridging coincide with a
            // triangle vertex; they must not block ears.
            if indices.iter().any(|&other| {
                let point = polygon[other as usize];
                other != prev
                    && other != cur
                    && other != next
                    && point != a
                    && point != b
                    && point != c
                    && in_triangle(point, a, b, c)
            }) {
                continue;
            }
            triangles.push(reorder([prev, cur, next], reversed));
            indices.remove(k);
            clipped = true;
            break;
        }
        guard += 1;
        if !clipped || guard > n {
            return None;
        }
    }
    triangles.push(reorder([indices[0], indices[1], indices[2]], reversed));
    Some(triangles)
}

fn reorder(triangle: [u32; 3], reversed: bool) -> [u32; 3] {
    if reversed {
        [triangle[0], triangle[2], triangle[1]]
    } else {
        triangle
    }
}

fn is_convex(a: Vec2, b: Vec2, c: Vec2) -> bool {
    plumb_math::orient2d(a, b, c).as_i8() > 0
}

fn in_triangle(p: Vec2, a: Vec2, b: Vec2, c: Vec2) -> bool {
    use plumb_math::Sign;
    // `a, b, c` is counter-clockwise; boundary counts as inside.
    let o1 = plumb_math::orient2d(a, b, p);
    let o2 = plumb_math::orient2d(b, c, p);
    let o3 = plumb_math::orient2d(c, a, p);
    o1 != Sign::Negative && o2 != Sign::Negative && o3 != Sign::Negative
}

/// Replace every point by the first point within round-off distance of it.
///
/// The cell size is a round-off scale, not a model tolerance: it only ever
/// merges points that are the same point reached through different curves.
fn snap_coincident(points: &mut [Vec3]) {
    const CELL: f64 = 1e-9; // numeric-const: round-off weld scale for coincident points
    let cell = |p: Vec3| {
        (
            (p.x / CELL).floor() as i64,
            (p.y / CELL).floor() as i64,
            (p.z / CELL).floor() as i64,
        )
    };
    let mut grid: BTreeMap<(i64, i64, i64), Vec<usize>> = BTreeMap::new();
    let original = points.to_vec();
    for index in 0..original.len() {
        let point = original[index];
        let (cx, cy, cz) = cell(point);
        let mut representative = None;
        'search: for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(list) = grid.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &candidate in list {
                            if original[candidate].distance(point) <= CELL {
                                representative = Some(candidate);
                                break 'search;
                            }
                        }
                    }
                }
            }
        }
        match representative {
            Some(candidate) => points[index] = original[candidate],
            None => grid.entry((cx, cy, cz)).or_default().push(index),
        }
    }
}

/// Remove T-junctions left by longest-edge refinement.
///
/// Refinement splits an edge only in the triangles still pending, so a
/// neighbour that was accepted earlier keeps the whole edge. Every split is
/// recorded in `midpoints`; expanding each triangle edge by the points
/// recorded on it (recursively) and fanning the result restores conformity.
fn make_conforming(triangles: &[[u32; 3]], midpoints: &BTreeMap<(u32, u32), u32>) -> Vec<[u32; 3]> {
    fn expand(from: u32, to: u32, midpoints: &BTreeMap<(u32, u32), u32>, out: &mut Vec<u32>) {
        let key = (from.min(to), from.max(to));
        if let Some(&midpoint) = midpoints.get(&key) {
            expand(from, midpoint, midpoints, out);
            expand(midpoint, to, midpoints, out);
        } else {
            out.push(to);
        }
    }

    let mut result = Vec::with_capacity(triangles.len());
    for &triangle in triangles {
        let mut polygon = vec![triangle[0]];
        for edge in 0..3 {
            expand(
                triangle[edge],
                triangle[(edge + 1) % 3],
                midpoints,
                &mut polygon,
            );
        }
        polygon.pop();
        if polygon.len() < 3 {
            continue;
        }
        for index in 1..polygon.len() - 1 {
            result.push([polygon[0], polygon[index], polygon[index + 1]]);
        }
    }
    result
}

fn uv_key(uv: Vec2) -> (u64, u64) {
    let bits = |value: f64| {
        if value == 0.0 {
            0.0_f64.to_bits()
        } else {
            value.to_bits()
        }
    };
    (bits(uv.x), bits(uv.y))
}

/// Triangulation triangle in CCW uv order, flipped for clockwise faces.
fn oriented_tri(a: u32, b: u32, c: u32, ccw: bool) -> [u32; 3] {
    if ccw { [a, b, c] } else { [a, c, b] }
}

/// Sorted `lines` with values within `eps` of an already kept value removed.
fn dedupe_sorted(mut values: Vec<f64>, eps: f64) -> Vec<f64> {
    values.sort_by(|a, b| a.total_cmp(b));
    let mut out: Vec<f64> = Vec::with_capacity(values.len());
    for value in values {
        if out.last().is_none_or(|&last| (value - last).abs() > eps) {
            out.push(value);
        }
    }
    out
}

/// Index of the line nearest `x`, when it lies within `eps` of `x`.
fn nearest_line_index(lines: &[f64], x: f64, eps: f64) -> Option<usize> {
    let at = lines.partition_point(|&value| value < x);
    let mut best: Option<usize> = None;
    for candidate in [at.wrapping_sub(1), at] {
        if candidate < lines.len()
            && best.is_none_or(|current| (lines[candidate] - x).abs() < (lines[current] - x).abs())
        {
            best = Some(candidate);
        }
    }
    best.filter(|&index| (lines[index] - x).abs() <= eps)
}

/// Largest midpoint deviation of `surface` from chords of `n` segments along
/// one parameter direction, sampled on nine lines across the other direction
/// (the rectangle ends included).
fn max_edge_deviation(
    surface: &SurfaceGeom,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    along_u: bool,
    n: usize,
) -> f64 {
    // numeric-const: nine probe lines across the rectangle, ends included
    const PROBES: usize = 9;
    let (a0, a1, b0, b1) = if along_u {
        (umin, umax, vmin, vmax)
    } else {
        (vmin, vmax, umin, umax)
    };
    let point = |a: f64, b: f64| {
        if along_u {
            surface.eval(Vec2::new(a, b))
        } else {
            surface.eval(Vec2::new(b, a))
        }
    };
    let mut worst = 0.0_f64;
    for probe in 0..PROBES {
        let other = b0 + (b1 - b0) * probe as f64 / (PROBES - 1) as f64;
        for index in 0..n {
            let a_start = a0 + (a1 - a0) * index as f64 / n as f64;
            let a_end = a0 + (a1 - a0) * (index + 1) as f64 / n as f64;
            let p0 = point(a_start, other);
            let p1 = point(a_end, other);
            let pm = point((a_start + a_end) * 0.5, other);
            worst = worst.max(pm.distance(p0.lerp(p1, 0.5)));
        }
    }
    worst
}

/// Smallest segment count (by doubling then bisection on the sampled
/// deviation) whose edge sagitta is at most `target`.
fn needed_segments(
    surface: &SurfaceGeom,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    along_u: bool,
    target: f64,
) -> Option<usize> {
    // numeric-const: cap on grid lines per direction before falling back
    const MAX_SEGMENTS: usize = 16384;
    let deviation = |n: usize| max_edge_deviation(surface, umin, umax, vmin, vmax, along_u, n);
    let mut hi = 1_usize;
    while deviation(hi) > target {
        if hi >= MAX_SEGMENTS {
            return None;
        }
        hi = (hi * 2).min(MAX_SEGMENTS);
    }
    if hi == 1 {
        return Some(1);
    }
    // The previous doubling step failed; bisect for the smallest passing count.
    let mut lo = hi / 2;
    while lo + 1 < hi {
        let mid = (lo + hi) / 2;
        if deviation(mid) <= target {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi)
}

/// Grid lines over `[a, b]` with spacing at most about `h`.
///
/// With `must_include_all` every boundary sample becomes a line and only
/// gaps wider than `h` are subdivided, so a boundary shared with a
/// neighbouring face keeps its exact segments. Otherwise (the side is a
/// periodic seam of this same face) uniform lines are snapped to the nearest
/// boundary sample when one lies within a quarter spacing, which keeps the
/// spacing near-uniform without importing the boundary sampling density
/// (edge sampling at `tol / 4` would needlessly multiply the grid).
fn grid_lines(a: f64, b: f64, boundary: &[f64], h: f64, must_include_all: bool) -> Vec<f64> {
    let span = b - a;
    let eps = 1e-10 * span.max(1.0); // numeric-const: weld scale for near-identical sample parameters
    let mut samples: Vec<f64> = boundary.to_vec();
    samples.push(a);
    samples.push(b);
    let mut samples = dedupe_sorted(samples, eps);
    if let Some(first) = samples.first_mut() {
        *first = a;
    }
    if let Some(last) = samples.last_mut() {
        *last = b;
    }
    if !h.is_finite() || h <= 0.0 {
        return samples;
    }
    if must_include_all {
        let mut lines = Vec::new();
        for window in samples.windows(2) {
            lines.push(window[0]);
            let gap = window[1] - window[0];
            if gap > h {
                let parts = (gap / h).ceil() as usize;
                for i in 1..parts {
                    lines.push(window[0] + gap * i as f64 / parts as f64);
                }
            }
        }
        lines.push(b);
        lines
    } else {
        let count = ((span / h).ceil() as usize).max(1);
        let mut lines: Vec<f64> = Vec::with_capacity(count + 1);
        for i in 0..=count {
            if i == 0 {
                lines.push(a);
                continue;
            }
            if i == count {
                lines.push(b);
                continue;
            }
            let target = a + span * i as f64 / count as f64;
            let snapped = nearest_line_index(&samples, target, h * 0.25);
            lines.push(snapped.map_or(target, |index| samples[index]));
        }
        // Snapping intervals are disjoint, so this only drops exact repeats.
        let mut out: Vec<f64> = Vec::with_capacity(lines.len());
        for line in lines {
            if out.last().is_none_or(|&last| line > last) {
                out.push(line);
            }
        }
        if out.first() != Some(&a) {
            out.insert(0, a);
        }
        if out.last() != Some(&b) {
            out.push(b);
        }
        out
    }
}

/// Column indices of one external side's samples within `lines`.
fn side_columns(lines: &[f64], samples: &[f64], eps: f64) -> Option<Vec<usize>> {
    let mut distinct: Vec<f64> = samples.to_vec();
    distinct.sort_by(|a, b| a.total_cmp(b));
    let mut columns = Vec::with_capacity(distinct.len());
    for sample in distinct {
        let index = nearest_line_index(lines, sample, eps)?;
        if columns.last() != Some(&index) {
            columns.push(index);
        }
    }
    if columns.len() < 2 {
        return None;
    }
    Some(columns)
}

/// Points, parameter values and triangles of a structured-grid face.
type StructuredGrid = (Vec<Vec3>, Vec<Vec2>, Vec<[u32; 3]>);

/// Structured-grid tessellation for faces whose loop is a full-period
/// parameter rectangle: a torus face (both parameters periodic), a
/// torus patch (rim fillet), or a cylinder/cone lateral (`u` a full
/// period, `v` between two constants).
///
/// Detection is purely from the unwrapped loop: the span covers a full
/// period in the periodic dimension(s) and every loop point lies on the
/// rectangle perimeter. Returns `None` for every other face, which keeps
/// the zip + refiner path (`sphere_pole_grid` handles sphere octants).
///
/// Boundary segments shared with neighbouring faces are preserved exactly:
/// grid lines include all sample parameters of external (non-seam) sides,
/// with fan/zip transition strips where the two external sides sample
/// their shared edges differently. Periodic seam sides (the two copies of
/// one edge within this face, like a torus's sides or a cylinder's seam)
/// use near-uniform lines snapped to nearby boundary samples; the seam
/// copies coincide after evaluation and the caller's `snap_coincident`.
fn structured_grid(
    surface: &SurfaceGeom,
    polygon: &[Vec2],
    points: &[Vec3],
    tol_len: f64,
) -> Option<StructuredGrid> {
    if polygon.len() < 4 || polygon.len() != points.len() || !(tol_len > 0.0 && tol_len.is_finite())
    {
        return None;
    }
    let umin = polygon.iter().map(|p| p.x).fold(f64::INFINITY, f64::min);
    let umax = polygon
        .iter()
        .map(|p| p.x)
        .fold(f64::NEG_INFINITY, f64::max);
    let vmin = polygon.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
    let vmax = polygon
        .iter()
        .map(|p| p.y)
        .fold(f64::NEG_INFINITY, f64::max);
    let (span_u, span_v) = (umax - umin, vmax - vmin);
    if !(span_u > 0.0 && span_v > 0.0) {
        return None;
    }
    let (period_u, period_v) = surface.periods();
    // numeric-const: a span within this fraction of the period counts as full
    let full = |span: f64, period: Option<f64>| {
        period.is_some_and(|p| span >= 0.999 * p && span <= 1.001 * p)
    };
    let (u_full, v_full) = (full(span_u, period_u), full(span_v, period_v));
    match (period_u.is_some(), period_v.is_some()) {
        // Full period in u, bounded or full in v: a cylinder/cone
        // lateral, a full torus face, or a torus patch (for example a
        // rim fillet's quarter torus). All are parameter rectangles
        // with the u sides identified at the seam; the v sides are
        // external unless v is also a full period.
        (true, _) if u_full => {}
        _ => return None,
    }
    let (eps_u, eps_v) = (1e-6 * span_u.max(1.0), 1e-6 * span_v.max(1.0)); // numeric-const: perimeter tolerance in parameter units, scaled to the span
    let (mut bottom_u, mut top_u, mut left_v, mut right_v) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut corners = [false; 4];
    for p in polygon {
        let on_left = (p.x - umin).abs() <= eps_u;
        let on_right = (p.x - umax).abs() <= eps_u;
        let on_bottom = (p.y - vmin).abs() <= eps_v;
        let on_top = (p.y - vmax).abs() <= eps_v;
        if !(on_left || on_right || on_bottom || on_top) {
            return None;
        }
        if on_bottom {
            bottom_u.push(p.x);
        }
        if on_top {
            top_u.push(p.x);
        }
        if on_left {
            left_v.push(p.y);
        }
        if on_right {
            right_v.push(p.y);
        }
        corners[0] |= on_left && on_bottom;
        corners[1] |= on_right && on_bottom;
        corners[2] |= on_right && on_top;
        corners[3] |= on_left && on_top;
    }
    if bottom_u.len() < 2
        || top_u.len() < 2
        || left_v.len() < 2
        || right_v.len() < 2
        || !corners.iter().all(|&present| present)
    {
        return None;
    }
    // A pole/apex on the loop (vanishing parameter metric) is not a grid:
    // its duplicated copies would collapse grid rows. Threshold mirrors
    // `loop_samples`.
    const DEGENERATE_METRIC: f64 = 1e-9; // numeric-const: relative degeneracy threshold for the parameter metric
    let max_metric = polygon
        .iter()
        .map(|&p| surface.param_metric(p))
        .fold(0.0_f64, f64::max);
    if max_metric <= 0.0
        || polygon
            .iter()
            .any(|&p| surface.param_metric(p) <= max_metric * DEGENERATE_METRIC)
    {
        return None;
    }
    let area2: f64 = (0..polygon.len())
        .map(|i| polygon[i].cross(polygon[(i + 1) % polygon.len()]))
        .sum();
    if area2 == 0.0 {
        return None;
    }
    let ccw = area2 > 0.0;

    // Spacing from the sagitta actually sampled along grid lines. The
    // target is the full tolerance: boundary edge sampling already holds
    // external sides to `tol / 4`, and a `tol` sagitta keeps the inscribed
    // volume deficit far below 1% for these surfaces.
    let target = tol_len;
    let n_u = needed_segments(surface, umin, umax, vmin, vmax, true, target)?;
    let n_v = needed_segments(surface, umin, umax, vmin, vmax, false, target)?;
    let h_u = span_u / n_u as f64;
    let h_v = span_v / n_v as f64;

    let mut u_boundary = bottom_u.clone();
    u_boundary.extend(top_u.iter().copied());
    let mut v_boundary = left_v.clone();
    v_boundary.extend(right_v.iter().copied());
    // A dimension's lines must reproduce its boundary samples exactly when
    // the sides it is measured on are external boundaries (the opposite
    // parameter is not a full-period seam of this same face).
    let u_lines = grid_lines(umin, umax, &u_boundary, h_u, !v_full);
    let v_lines = grid_lines(vmin, vmax, &v_boundary, h_v, !u_full);
    let (cols, rows) = (u_lines.len() - 1, v_lines.len() - 1);
    if cols == 0 || rows == 0 {
        return None;
    }
    // numeric-const: refuse absurd grids rather than exhaust memory
    const MAX_GRID_POINTS: usize = 4_000_000;
    if (cols + 1).checked_mul(rows + 1)? > MAX_GRID_POINTS {
        return None;
    }
    let mut grid_uv: Vec<Vec2> = Vec::with_capacity((cols + 1) * (rows + 1));
    let mut grid_points: Vec<Vec3> = Vec::with_capacity((cols + 1) * (rows + 1));
    for &v in &v_lines {
        for &u in &u_lines {
            grid_uv.push(Vec2::new(u, v));
            grid_points.push(surface.eval(Vec2::new(u, v)));
        }
    }
    let index = |row: usize, col: usize| (row * (cols + 1) + col) as u32;
    // Boundary sample points replace the evaluated ones at their grid
    // vertices, so shared edges carry the neighbours' exact coordinates.
    for (p, point) in polygon.iter().zip(points) {
        if (p.x - umin).abs() <= eps_u
            && let Some(row) = nearest_line_index(&v_lines, p.y, eps_v)
        {
            grid_points[index(row, 0) as usize] = *point;
        }
        if (p.x - umax).abs() <= eps_u
            && let Some(row) = nearest_line_index(&v_lines, p.y, eps_v)
        {
            grid_points[index(row, cols) as usize] = *point;
        }
        if (p.y - vmin).abs() <= eps_v
            && let Some(col) = nearest_line_index(&u_lines, p.x, eps_u)
        {
            grid_points[index(0, col) as usize] = *point;
        }
        if (p.y - vmax).abs() <= eps_v
            && let Some(col) = nearest_line_index(&u_lines, p.x, eps_u)
        {
            grid_points[index(rows, col) as usize] = *point;
        }
    }

    // External sides keep their own (possibly different) sample columns;
    // transition strips fan/zip between a sparse external side and the
    // dense interior lines. Seam sides need no strip: both copies use the
    // same lines and weld to each other.
    let bottom_cols = if v_full {
        None
    } else {
        Some(side_columns(&u_lines, &bottom_u, eps_u)?)
    };
    let top_cols = if v_full {
        None
    } else {
        Some(side_columns(&u_lines, &top_u, eps_u)?)
    };

    let mut triangles: Vec<[u32; 3]> = Vec::with_capacity(cols * rows * 2);
    let quad = |triangles: &mut Vec<[u32; 3]>, row: usize, col: usize| {
        let (a, b, c, d) = (
            index(row, col),
            index(row, col + 1),
            index(row + 1, col + 1),
            index(row + 1, col),
        );
        triangles.push(oriented_tri(a, b, c, ccw));
        triangles.push(oriented_tri(a, c, d, ccw));
    };
    match (&bottom_cols, &top_cols) {
        (Some(bottom), Some(top)) if rows == 1 => {
            // One row of quads between two differently sampled sides: zip
            // the two chains by their merged column order.
            let (mut ib, mut it) = (0_usize, 0_usize);
            while ib + 1 < bottom.len() || it + 1 < top.len() {
                let next_bottom = bottom.get(ib + 1).copied().unwrap_or(usize::MAX);
                let next_top = top.get(it + 1).copied().unwrap_or(usize::MAX);
                let (b_cur, t_cur) = (index(0, bottom[ib]), index(1, top[it]));
                if next_bottom < next_top {
                    triangles.push(oriented_tri(b_cur, index(0, next_bottom), t_cur, ccw));
                    ib += 1;
                } else if next_top < next_bottom {
                    triangles.push(oriented_tri(b_cur, index(1, next_top), t_cur, ccw));
                    it += 1;
                } else {
                    let (b_next, t_next) = (index(0, next_bottom), index(1, next_top));
                    triangles.push(oriented_tri(b_cur, b_next, t_next, ccw));
                    triangles.push(oriented_tri(b_cur, t_next, t_cur, ccw));
                    ib += 1;
                    it += 1;
                }
            }
        }
        (Some(bottom), Some(top)) => {
            // Bottom strip: fan each sparse bottom segment to the dense
            // first interior row.
            for window in bottom.windows(2) {
                let (jk, jk1) = (window[0], window[1]);
                let bk = index(0, jk);
                triangles.push(oriented_tri(bk, index(0, jk1), index(1, jk1), ccw));
                for col in (jk + 1..=jk1).rev() {
                    triangles.push(oriented_tri(bk, index(1, col), index(1, col - 1), ccw));
                }
            }
            for row in 1..rows - 1 {
                for col in 0..cols {
                    quad(&mut triangles, row, col);
                }
            }
            // Top strip: fan each sparse top segment from the last
            // interior row.
            for window in top.windows(2) {
                let (jk, jk1) = (window[0], window[1]);
                let tk = index(rows, jk);
                for col in jk + 1..=jk1 {
                    triangles.push(oriented_tri(
                        tk,
                        index(rows - 1, col - 1),
                        index(rows - 1, col),
                        ccw,
                    ));
                }
                triangles.push(oriented_tri(
                    tk,
                    index(rows - 1, jk1),
                    index(rows, jk1),
                    ccw,
                ));
            }
        }
        _ => {
            for row in 0..rows {
                for col in 0..cols {
                    quad(&mut triangles, row, col);
                }
            }
        }
    }
    if triangles.is_empty()
        || triangles
            .iter()
            .any(|t| t[0] == t[1] || t[1] == t[2] || t[2] == t[0])
    {
        return None;
    }
    Some((grid_points, grid_uv, triangles))
}

/// Structured-grid tessellation for a sphere face whose loop is a
/// partial-period parameter rectangle with one collapsed pole edge: a
/// sphere octant in azimuth/latitude `(u, v)`.
///
/// `loop_uv` spans `u` over less than a full period (π/2 for an octant),
/// `v` runs from the equator (`v ≈ 0`) to a pole (`|v| ≈ π/2`), and every
/// sample on the pole side is the same 3D point. That collapsed parameter
/// singularity is what the zip + refiner path mishandles (it duplicates the
/// pole and produces degenerate triangles there), so this path builds a
/// regular `(nu × nv)` grid over `[u0, u1] × [v0, v_pole]` in place of the
/// collapsed row: rows up to the last latitude line, then a fan from a
/// single shared pole vertex (the loop's pole point).
///
/// Boundary fidelity: the three external sides (equator and the two
/// meridians) are B-rep edges shared with neighbouring octants, so their
/// exact sample parameters and 3D sample points are preserved. The
/// interior grid is the sparse `(nu × nv)` grid the sagitta bound needs;
/// a frame strip zips the dense outer boundary loop (every boundary
/// sample, as in `structured_grid`'s external sides) onto the perimeter
/// of an inset sparse-interior rectangle. A dense × dense product grid
/// would instead need every boundary sample in both directions at once
/// (~1M triangles for an r=2 sphere at tol 1e-4); the frame keeps the
/// boundary segments identical to the neighbours' while the interior
/// stays sparse. When the sparse grid is too small to inset (very coarse
/// tolerances), the dense product grid is used directly instead. Any
/// other sphere face (full period, no pole side, non-rectangle loop)
/// returns `None` and keeps the existing path.
fn sphere_pole_grid(
    surface: &SurfaceGeom,
    polygon: &[Vec2],
    points: &[Vec3],
    tol_len: f64,
) -> Option<StructuredGrid> {
    if !matches!(surface, SurfaceGeom::Sphere(_))
        || polygon.len() < 4
        || polygon.len() != points.len()
        || !(tol_len > 0.0 && tol_len.is_finite())
    {
        return None;
    }
    let umin = polygon.iter().map(|p| p.x).fold(f64::INFINITY, f64::min);
    let umax = polygon
        .iter()
        .map(|p| p.x)
        .fold(f64::NEG_INFINITY, f64::max);
    let vmin = polygon.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
    let vmax = polygon
        .iter()
        .map(|p| p.y)
        .fold(f64::NEG_INFINITY, f64::max);
    let (span_u, span_v) = (umax - umin, vmax - vmin);
    if !(span_u > 0.0 && span_v > 0.0) {
        return None;
    }
    // Less than a full period in u (a full-period face is `structured_grid`'s).
    if let Some(period_u) = surface.periods().0
        && span_u >= 0.999 * period_u
    {
        // numeric-const: a span within this fraction of the period counts as full
        return None;
    }
    let half_pi = std::f64::consts::FRAC_PI_2;
    let (eps_u, eps_v) = (1e-6 * span_u.max(1.0), 1e-6 * span_v.max(1.0)); // numeric-const: perimeter tolerance in parameter units, scaled to the span
    let pole_top = (vmax - half_pi).abs() <= eps_v;
    let pole_bottom = (vmin + half_pi).abs() <= eps_v;
    if pole_top == pole_bottom {
        return None;
    }
    let (v_eq, v_pole) = if pole_top { (vmin, vmax) } else { (vmax, vmin) };
    if v_eq.abs() > eps_v {
        return None;
    }
    // Work in t ∈ [0, span_v], measured from the equator toward the pole,
    // so the pole is always the top edge whatever the hemisphere.
    let t_of_v = |v: f64| if pole_top { v - vmin } else { vmax - v };
    let v_of_t = |t: f64| if pole_top { vmin + t } else { vmax - t };

    let (mut equator_u, mut meridian_t, mut pole_points) = (Vec::new(), Vec::new(), Vec::new());
    let mut corners = [false; 4]; // equator-left, equator-right, pole-right, pole-left
    for (p, point) in polygon.iter().zip(points) {
        let on_left = (p.x - umin).abs() <= eps_u;
        let on_right = (p.x - umax).abs() <= eps_u;
        let on_eq = (p.y - v_eq).abs() <= eps_v;
        let on_pole = (p.y - v_pole).abs() <= eps_v;
        if !(on_left || on_right || on_eq || on_pole) {
            return None;
        }
        if on_eq {
            equator_u.push(p.x);
        }
        if on_pole {
            pole_points.push(*point);
        }
        if on_left || on_right {
            meridian_t.push(t_of_v(p.y));
        }
        corners[0] |= on_left && on_eq;
        corners[1] |= on_right && on_eq;
        corners[2] |= on_right && on_pole;
        corners[3] |= on_left && on_pole;
    }
    if equator_u.len() < 2
        || meridian_t.len() < 4
        || pole_points.len() < 2
        || !corners.iter().all(|&present| present)
    {
        return None;
    }
    // The whole pole side must collapse to one 3D point (within tol).
    if pole_points
        .iter()
        .any(|p| p.distance(pole_points[0]) > tol_len)
    {
        return None;
    }
    // Non-pole loop points must be regular parameters; only the pole side
    // may be degenerate (unlike `structured_grid`, which rejects any pole).
    const DEGENERATE_METRIC: f64 = 1e-9; // numeric-const: relative degeneracy threshold for the parameter metric
    let max_metric = polygon
        .iter()
        .map(|&p| surface.param_metric(p))
        .fold(0.0_f64, f64::max);
    if max_metric <= 0.0
        || polygon
            .iter()
            .filter(|p| (p.y - v_pole).abs() > eps_v)
            .any(|&p| surface.param_metric(p) <= max_metric * DEGENERATE_METRIC)
    {
        return None;
    }
    let area2: f64 = (0..polygon.len())
        .map(|i| polygon[i].cross(polygon[(i + 1) % polygon.len()]))
        .sum();
    if area2 == 0.0 {
        return None;
    }
    // Triangles are built counter-clockwise in (u, t); for a south-pole
    // face t runs opposite to v, which flips the parameter orientation.
    let ccw_ut = if pole_top { area2 > 0.0 } else { area2 < 0.0 };

    // Sparse interior spacing from the sagitta sampled along grid lines.
    // The target is a little over half the tolerance: the frame and
    // pole-fan triangles span a full sparse cell diagonally, so their
    // inscribed-volume deficit runs ahead of the edge sagitta alone.
    let target = tol_len * 0.52; // numeric-const: sagitta target for the sphere grid, tightened so the volume deficit stays under 0.1%
    let n_u = needed_segments(surface, umin, umax, vmin, vmax, true, target)?;
    let n_v = needed_segments(surface, umin, umax, vmin, vmax, false, target)?;
    let h_u = span_u / n_u as f64;
    let h_v = span_v / n_v as f64;

    let u_sparse = grid_lines(umin, umax, &equator_u, h_u, false);
    let t_sparse = grid_lines(0.0, span_v, &meridian_t, h_v, false);

    // Boundary sample parameters, deduplicated as `grid_lines` welds them.
    let weld_u = 1e-10 * span_u.max(1.0); // numeric-const: weld scale for near-identical sample parameters
    let weld_t = 1e-10 * span_v.max(1.0); // numeric-const: weld scale for near-identical sample parameters
    let mut u_boundary = dedupe_sorted(equator_u.clone(), weld_u);
    if !u_boundary.is_empty() {
        let last = u_boundary.len() - 1;
        u_boundary[0] = umin;
        u_boundary[last] = umax;
    }
    let mut t_boundary = dedupe_sorted(meridian_t.clone(), weld_t);
    if !t_boundary.is_empty() {
        let last = t_boundary.len() - 1;
        t_boundary[0] = 0.0;
        t_boundary[last] = span_v;
    }

    // numeric-const: refuse absurd grids rather than exhaust memory
    const MAX_GRID_POINTS: usize = 4_000_000;

    // Dense product grid, used when the sparse grid has no interior to
    // inset (coarse tolerances): grid lines include every boundary sample
    // in both directions, the pole row collapses to the pole vertex.
    let use_frame = u_sparse.len() >= 4
        && t_sparse.len() >= 4
        && u_boundary.len() >= 3
        && t_boundary.len() >= 3;
    if !use_frame {
        // Boundary samples only, with no subdivision inserted between
        // them: at coarse tolerances the sample spacing is comparable to
        // the sparse spacing, and an inserted boundary midpoint would
        // not be inserted by a neighbouring face whose spacing differs
        // in the last bit, breaking the shared boundary segments.
        let u_lines = grid_lines(umin, umax, &equator_u, f64::INFINITY, true);
        let t_lines = grid_lines(0.0, span_v, &meridian_t, f64::INFINITY, true);
        let (cols, rows) = (u_lines.len() - 1, t_lines.len() - 1);
        if cols == 0 || rows == 0 {
            return None;
        }
        // `rows` counts the collapsed pole row; real rows are 0..rows.
        if (cols + 1).checked_mul(rows)? > MAX_GRID_POINTS {
            return None;
        }
        let mut grid_uv: Vec<Vec2> = Vec::with_capacity((cols + 1) * rows + 1);
        let mut grid_points: Vec<Vec3> = Vec::with_capacity((cols + 1) * rows + 1);
        for &t in &t_lines[..rows] {
            for &u in &u_lines {
                let uv = Vec2::new(u, v_of_t(t));
                grid_uv.push(uv);
                grid_points.push(surface.eval(uv));
            }
        }
        let pole_uv = Vec2::new((umin + umax) * 0.5, v_pole);
        let pole_index = grid_points.len() as u32;
        grid_uv.push(pole_uv);
        grid_points.push(pole_points[0]);
        let index = |row: usize, col: usize| (row * (cols + 1) + col) as u32;
        for (p, point) in polygon.iter().zip(points) {
            if (p.y - v_eq).abs() <= eps_v
                && let Some(col) = nearest_line_index(&u_lines, p.x, eps_u)
            {
                grid_points[index(0, col) as usize] = *point;
            }
            if (p.y - v_pole).abs() <= eps_v {
                grid_points[pole_index as usize] = *point;
                continue;
            }
            if let Some(row) = nearest_line_index(&t_lines, t_of_v(p.y), eps_v) {
                if (p.x - umin).abs() <= eps_u && row < rows {
                    grid_points[index(row, 0) as usize] = *point;
                }
                if (p.x - umax).abs() <= eps_u && row < rows {
                    grid_points[index(row, cols) as usize] = *point;
                }
            }
        }
        let mut triangles: Vec<[u32; 3]> = Vec::new();
        for row in 0..rows - 1 {
            for col in 0..cols {
                let (a, b, c, d) = (
                    index(row, col),
                    index(row, col + 1),
                    index(row + 1, col + 1),
                    index(row + 1, col),
                );
                triangles.push(oriented_tri(a, b, c, ccw_ut));
                triangles.push(oriented_tri(a, c, d, ccw_ut));
            }
        }
        for col in 0..cols {
            triangles.push(oriented_tri(
                index(rows - 1, col),
                index(rows - 1, col + 1),
                pole_index,
                ccw_ut,
            ));
        }
        if triangles.is_empty()
            || triangles
                .iter()
                .any(|t| t[0] == t[1] || t[1] == t[2] || t[2] == t[0])
        {
            return None;
        }
        return Some((grid_points, grid_uv, triangles));
    }

    // ---- Frame path: dense outer boundary loop + sparse interior grid.
    let inner_u = &u_sparse[1..u_sparse.len() - 1];
    let inner_t = &t_sparse[1..t_sparse.len() - 1];
    let (inner_cols, inner_rows) = (inner_u.len(), inner_t.len());
    if (inner_cols + 1).checked_mul(inner_rows + 1)? > MAX_GRID_POINTS {
        return None;
    }
    let mut grid_points: Vec<Vec3> = Vec::new();
    let mut grid_uv: Vec<Vec2> = Vec::new();

    // Equator (dense) vertices.
    let mut equator_idx: Vec<u32> = Vec::with_capacity(u_boundary.len());
    for &u in &u_boundary {
        let uv = Vec2::new(u, v_eq);
        let index = grid_points.len() as u32;
        grid_uv.push(uv);
        grid_points.push(surface.eval(uv));
        equator_idx.push(index);
    }
    // The single shared pole vertex, at the loop's pole point.
    let pole_uv = Vec2::new((umin + umax) * 0.5, v_pole);
    let pole_index = grid_points.len() as u32;
    grid_uv.push(pole_uv);
    grid_points.push(pole_points[0]);
    // Meridian (dense) vertices per side; corners reuse equator/pole.
    let mut right_idx: Vec<u32> = Vec::with_capacity(t_boundary.len());
    let mut left_idx: Vec<u32> = Vec::with_capacity(t_boundary.len());
    for (k, &t) in t_boundary.iter().enumerate() {
        if k == 0 {
            right_idx.push(*equator_idx.last().expect("non-empty equator"));
            left_idx.push(equator_idx[0]);
        } else if k + 1 == t_boundary.len() {
            right_idx.push(pole_index);
            left_idx.push(pole_index);
        } else {
            let uv_right = Vec2::new(umax, v_of_t(t));
            let index = grid_points.len() as u32;
            grid_uv.push(uv_right);
            grid_points.push(surface.eval(uv_right));
            right_idx.push(index);
            let uv_left = Vec2::new(umin, v_of_t(t));
            let index = grid_points.len() as u32;
            grid_uv.push(uv_left);
            grid_points.push(surface.eval(uv_left));
            left_idx.push(index);
        }
    }
    // Boundary vertices carry the neighbours' exact sample points.
    for (p, point) in polygon.iter().zip(points) {
        if (p.y - v_pole).abs() <= eps_v {
            grid_points[pole_index as usize] = *point;
            continue;
        }
        if (p.y - v_eq).abs() <= eps_v
            && let Some(col) = nearest_line_index(&u_boundary, p.x, eps_u)
        {
            grid_points[equator_idx[col] as usize] = *point;
        }
        if let Some(row) = nearest_line_index(&t_boundary, t_of_v(p.y), eps_v) {
            if (p.x - umin).abs() <= eps_u {
                grid_points[left_idx[row] as usize] = *point;
            }
            if (p.x - umax).abs() <= eps_u {
                grid_points[right_idx[row] as usize] = *point;
            }
        }
    }

    // Sparse interior grid on the inset rectangle.
    let mut inner_grid: Vec<Vec<u32>> = Vec::with_capacity(inner_rows);
    for &t in inner_t {
        let mut row: Vec<u32> = Vec::with_capacity(inner_cols);
        for &u in inner_u {
            let uv = Vec2::new(u, v_of_t(t));
            let index = grid_points.len() as u32;
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
            row.push(index);
        }
        inner_grid.push(row);
    }

    // Loops for the frame strip, counter-clockwise in (u, t) starting at
    // their bottom-left corners, each tagged with a corner-normalised
    // perimeter parameter s ∈ [0, 1): each side owns a quarter, so points
    // on corresponding sides are interleaved by the zip below regardless
    // of the loops' different sizes. The pole, representing the whole
    // top side of the outer loop, sits at the top side's midpoint.
    let (mut outer_loop, mut outer_s) = (Vec::new(), Vec::new());
    for (k, &u) in u_boundary.iter().enumerate() {
        outer_loop.push(equator_idx[k]);
        outer_s.push(0.25 * (u - umin) / span_u);
    }
    for k in 1..t_boundary.len() - 1 {
        outer_loop.push(right_idx[k]);
        outer_s.push(0.25 + 0.25 * t_boundary[k] / span_v);
    }
    outer_loop.push(pole_index);
    outer_s.push(0.625); // numeric-const: midpoint of the top side's quarter of the perimeter parameter
    for k in (1..t_boundary.len() - 1).rev() {
        outer_loop.push(left_idx[k]);
        outer_s.push(0.75 + 0.25 * (span_v - t_boundary[k]) / span_v);
    }

    let (inner_u0, inner_u1) = (inner_u[0], inner_u[inner_cols - 1]);
    let (inner_t0, inner_t1) = (inner_t[0], inner_t[inner_rows - 1]);
    let (mut inner_loop, mut inner_s) = (Vec::new(), Vec::new());
    for c in 0..inner_cols {
        inner_loop.push(inner_grid[0][c]);
        inner_s.push(0.25 * (inner_u[c] - inner_u0) / (inner_u1 - inner_u0));
    }
    for r in 1..inner_rows {
        inner_loop.push(inner_grid[r][inner_cols - 1]);
        inner_s.push(0.25 + 0.25 * (inner_t[r] - inner_t0) / (inner_t1 - inner_t0));
    }
    for c in (0..inner_cols - 1).rev() {
        inner_loop.push(inner_grid[inner_rows - 1][c]);
        inner_s.push(0.5 + 0.25 * (inner_u1 - inner_u[c]) / (inner_u1 - inner_u0));
    }
    for r in (1..inner_rows - 1).rev() {
        inner_loop.push(inner_grid[r][0]);
        inner_s.push(0.75 + 0.25 * (inner_t1 - inner_t[r]) / (inner_t1 - inner_t0));
    }

    let mut triangles: Vec<[u32; 3]> = Vec::new();
    // Interior sparse grid quads.
    for r in 0..inner_rows - 1 {
        for c in 0..inner_cols - 1 {
            let (a, b, cc, d) = (
                inner_grid[r][c],
                inner_grid[r][c + 1],
                inner_grid[r + 1][c + 1],
                inner_grid[r + 1][c],
            );
            triangles.push(oriented_tri(a, b, cc, ccw_ut));
            triangles.push(oriented_tri(a, cc, d, ccw_ut));
        }
    }
    // Frame strip: zip the two loops by advancing whichever loop's next
    // point has the smaller perimeter parameter.
    let (outer_n, inner_n) = (outer_loop.len(), inner_loop.len());
    let (mut oi, mut ii) = (0_usize, 0_usize);
    let (mut o_base, mut i_base) = (0.0_f64, 0.0_f64);
    let (mut o_adv, mut i_adv) = (0_usize, 0_usize);
    while o_adv < outer_n || i_adv < inner_n {
        let o_next_s = if o_adv >= outer_n {
            f64::INFINITY
        } else if oi + 1 < outer_n {
            o_base + outer_s[oi + 1]
        } else {
            o_base + 1.0
        };
        let i_next_s = if i_adv >= inner_n {
            f64::INFINITY
        } else if ii + 1 < inner_n {
            i_base + inner_s[ii + 1]
        } else {
            i_base + 1.0
        };
        let (o_cur, i_cur) = (outer_loop[oi], inner_loop[ii]);
        if o_next_s < i_next_s {
            let o_next = outer_loop[(oi + 1) % outer_n];
            triangles.push(oriented_tri(o_cur, o_next, i_cur, ccw_ut));
            oi = (oi + 1) % outer_n;
            if oi == 0 {
                o_base += 1.0;
            }
            o_adv += 1;
        } else if i_next_s < o_next_s {
            let i_next = inner_loop[(ii + 1) % inner_n];
            triangles.push(oriented_tri(o_cur, i_next, i_cur, ccw_ut));
            ii = (ii + 1) % inner_n;
            if ii == 0 {
                i_base += 1.0;
            }
            i_adv += 1;
        } else {
            let o_next = outer_loop[(oi + 1) % outer_n];
            let i_next = inner_loop[(ii + 1) % inner_n];
            triangles.push(oriented_tri(o_cur, o_next, i_next, ccw_ut));
            triangles.push(oriented_tri(o_cur, i_next, i_cur, ccw_ut));
            oi = (oi + 1) % outer_n;
            if oi == 0 {
                o_base += 1.0;
            }
            o_adv += 1;
            ii = (ii + 1) % inner_n;
            if ii == 0 {
                i_base += 1.0;
            }
            i_adv += 1;
        }
    }
    if triangles.is_empty()
        || triangles
            .iter()
            .any(|t| t[0] == t[1] || t[1] == t[2] || t[2] == t[0])
    {
        return None;
    }
    Some((grid_points, grid_uv, triangles))
}

/// Refines an initial uv triangulation of a curved face until every triangle
/// is within the sagitta bound.
///
/// Boundary segments are never split: they are the shared edge samples that
/// keep the mesh watertight. Interior edges are split at their midpoint, which
/// is shared between the two triangles that use it.
struct Refiner<'a> {
    surface: &'a SurfaceGeom,
    uv: Vec<Vec2>,
    points: Vec<Vec3>,
    boundary: BTreeSet<(u32, u32)>,
    midpoints: BTreeMap<(u32, u32), u32>,
    /// Original boundary vertices by exact uv, so a midpoint that lands on a
    /// boundary sample reuses it instead of duplicating the point.
    by_uv: BTreeMap<(u64, u64), u32>,
    max_error: f64,
}

impl<'a> Refiner<'a> {
    fn new(surface: &'a SurfaceGeom, polygon: &[Vec2], points: &[Vec3], max_error: f64) -> Self {
        let boundary = (0..polygon.len())
            .map(|index| {
                let a = index as u32;
                let b = ((index + 1) % polygon.len()) as u32;
                (a.min(b), a.max(b))
            })
            .collect();
        let mut by_uv: BTreeMap<(u64, u64), u32> = BTreeMap::new();
        for (index, uv) in polygon.iter().enumerate() {
            by_uv.entry(uv_key(*uv)).or_insert(index as u32);
        }
        Self {
            surface,
            uv: polygon.to_vec(),
            points: points.to_vec(),
            boundary,
            midpoints: BTreeMap::new(),
            by_uv,
            max_error,
        }
    }

    fn is_degenerate(&self, triangle: [u32; 3]) -> bool {
        let p = triangle.map(|i| self.points[i as usize]);
        p[0].distance(p[1]) == 0.0 || p[1].distance(p[2]) == 0.0 || p[2].distance(p[0]) == 0.0
    }

    /// Largest deviation of the surface from the flat triangle, sampled at the
    /// interior edge midpoints. Boundary edges are excluded: their segments
    /// are sampled to the same bound by construction and are never split, so
    /// including them would chase a fixed sagitta forever.
    fn error(&self, triangle: [u32; 3]) -> f64 {
        let edges = [
            (triangle[0], triangle[1]),
            (triangle[1], triangle[2]),
            (triangle[2], triangle[0]),
        ];
        edges
            .iter()
            .filter(|&&(a, b)| !self.boundary.contains(&(a.min(b), a.max(b))))
            .map(|&(a, b)| self.edge_error(a, b))
            .fold(0.0, f64::max)
    }

    /// Deviation of the surface from the chord at this edge's uv midpoint.
    fn edge_error(&self, a: u32, b: u32) -> f64 {
        let uv = (self.uv[a as usize] + self.uv[b as usize]) * 0.5;
        let chord = self.points[a as usize].lerp(self.points[b as usize], 0.5);
        self.surface.eval(uv).distance(chord)
    }

    /// The midpoint vertex of an interior edge, created once and shared.
    ///
    /// Boundary samples lie on straight uv chains, so an edge spanning two
    /// segments has its midpoint exactly on the sample in between; reuse that
    /// vertex rather than duplicating the point.
    fn midpoint(&mut self, a: u32, b: u32) -> Option<u32> {
        let key = (a.min(b), a.max(b));
        if self.boundary.contains(&key) {
            return None;
        }
        if let Some(&midpoint) = self.midpoints.get(&key) {
            return Some(midpoint);
        }
        let uv = (self.uv[a as usize] + self.uv[b as usize]) * 0.5;
        if let Some(&existing) = self.by_uv.get(&uv_key(uv)) {
            self.midpoints.insert(key, existing);
            return Some(existing);
        }
        let id = self.uv.len() as u32;
        self.uv.push(uv);
        self.points.push(self.surface.eval(uv));
        // Created midpoints are deliberately not registered in `by_uv`: reusing
        // one as another edge's midpoint can regenerate the same triangle
        // forever near a pole. Only original boundary vertices are reused.
        self.midpoints.insert(key, id);
        Some(id)
    }

    fn refine(&mut self, base: Vec<[u32; 3]>) -> Vec<[u32; 3]> {
        let mut pending = base;
        let mut done = Vec::new();
        let mut guard = 0_usize;
        while let Some(triangle) = pending.pop() {
            guard += 1;
            // A triangle with a zero-length 3D edge (the two sides of a seam) is
            // not part of the surface; it is dropped when the mesh is emitted.
            if self.is_degenerate(triangle) {
                continue;
            }
            if guard > 2_000_000 || self.error(triangle) <= self.max_error {
                done.push(triangle);
                continue;
            }
            // Split the edge whose midpoint deviates most, not the longest:
            // on high-aspect triangles (a tall cylinder face) the long straight
            // edge has zero sagitta, and splitting it never reduces the error
            // of the diagonal edges that carry it.
            let candidates = [
                (triangle[0], triangle[1]),
                (triangle[1], triangle[2]),
                (triangle[2], triangle[0]),
            ];
            let mut worst: Option<(u32, u32, f64)> = None;
            for (a, b) in candidates {
                if self.boundary.contains(&(a.min(b), a.max(b))) {
                    continue;
                }
                let deviation = self.edge_error(a, b);
                if worst.is_none_or(|(_, _, best)| deviation > best) {
                    worst = Some((a, b, deviation));
                }
            }
            if let Some((a, b, _)) = worst
                && let Some(midpoint) = self.midpoint(a, b)
            {
                let c = triangle
                    .into_iter()
                    .find(|&vertex| vertex != a && vertex != b)
                    .expect("triangle has a third vertex");
                pending.push([a, midpoint, c]);
                pending.push([midpoint, b, c]);
                continue;
            }
            // Every edge is a shared boundary segment: its sampling bounds the
            // face error, so accept the triangle.
            done.push(triangle);
        }
        done
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_geom::Cylinder;
    use std::f64::consts::TAU;

    #[test]
    fn refinement_respects_the_sagitta_bound_on_a_cylinder() {
        let cylinder = Cylinder::new(Vec3::ZERO, Vec3::Z, 1.0).unwrap();
        let surface = SurfaceGeom::Cylinder(cylinder);
        // A closed rectangle in uv with a densely sampled boundary, as the
        // B-rep path produces.
        const SAMPLES: usize = 256;
        let mut polygon = Vec::new();
        for index in 0..=SAMPLES {
            polygon.push(Vec2::new(TAU * index as f64 / SAMPLES as f64, 0.0));
        }
        for index in (0..=SAMPLES).rev() {
            polygon.push(Vec2::new(TAU * index as f64 / SAMPLES as f64, 2.0));
        }
        let points: Vec<Vec3> = polygon.iter().map(|&uv| surface.eval(uv)).collect();
        let boundary_points = points.clone();
        let triangles = ear_clip(&polygon).unwrap();
        let mut refiner = Refiner::new(&surface, &polygon, &points, 1e-3);
        let refined = refiner.refine(triangles);

        assert!(refined.len() > 128, "{}", refined.len());
        for triangle in &refined {
            assert!(refiner.error(*triangle) <= 1.01e-3);
        }
        // Boundary vertices are untouched.
        assert_eq!(
            &refiner.points[..boundary_points.len()],
            &boundary_points[..]
        );
    }
}
