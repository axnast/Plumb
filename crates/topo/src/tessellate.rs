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
                // Zero-length edges and collinear triples (a vertex on a
                // straight boundary edge, split at a neighbouring vertex)
                // are degenerate: they cover no area and invalidate the
                // mesh they ride in.
                if p[0].distance(p[1]) == 0.0
                    || p[1].distance(p[2]) == 0.0
                    || p[2].distance(p[0]) == 0.0
                    || (p[1] - p[0]).cross(p[2] - p[0]).length_squared() == 0.0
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
            // (torus faces, cylinder/cone laterals), partial-period
            // parameter rectangles (torus patches, trimmed
            // cylinder/cone/sphere panels), and for sphere octants
            // (a partial-period rectangle with one collapsed pole edge).
            // See `structured_grid`, `partial_rectangle_grid` and
            // `sphere_pole_grid`.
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
    conform_singleton_edges(&mut positions, &mut normals, &mut indices, tol.len);
    Ok(Mesh::with_normals(positions, normals, indices))
}

/// Weld coincident vertices and split triangles at interior mesh
/// vertices lying on their edges.
///
/// Neighbouring faces can disagree on boundary segmentation along a
/// shared edge (one face's triangulation keeps assembly chain points
/// on a straight edge, another's drops them; a structured-grid patch
/// side carries samples the adjacent zip face lacks). The result is
/// T-junctions: edges used once. Splitting every triangle that uses a
/// singleton edge at the mesh vertices lying on it (in segment order)
/// makes segment sets agree without moving any vertex. Runs to a
/// fixpoint (bounded); normally exits after the first count pass when
/// the mesh is already conforming.
fn conform_singleton_edges(
    positions: &mut Vec<Vec3>,
    normals: &mut Vec<Vec3>,
    indices: &mut Vec<[u32; 3]>,
    tol_len: f64,
) {
    use std::collections::HashMap;
    // Weld by exact position (snap_coincident already canonicalised).
    let mut welded: Vec<Vec3> = Vec::with_capacity(positions.len());
    let mut welded_normals: Vec<Vec3> = Vec::with_capacity(normals.len());
    let mut remap: Vec<u32> = Vec::with_capacity(positions.len());
    let mut by_position: HashMap<(u64, u64, u64), u32> = HashMap::new();
    for (i, p) in positions.iter().enumerate() {
        let key = (p.x.to_bits(), p.y.to_bits(), p.z.to_bits());
        let id = *by_position.entry(key).or_insert_with(|| {
            welded.push(*p);
            welded_normals.push(if normals.is_empty() {
                Vec3::ZERO
            } else {
                normals[i]
            });
            (welded.len() - 1) as u32
        });
        remap.push(id);
    }
    let mut tris: Vec<[u32; 3]> = indices
        .iter()
        .map(|t| t.map(|i| remap[i as usize]))
        .filter(|t| t[0] != t[1] && t[1] != t[2] && t[2] != t[0])
        .collect();
    let pts = &welded;
    let margin = tol_len * 0.25; // numeric-const: endpoint exclusion margin for interior vertices
    let dist_tol = tol_len * 0.5; // numeric-const: on-segment distance tolerance
    for _ in 0..4 {
        // Edge use counts on welded ids.
        let mut counts: HashMap<(u32, u32), u32> = HashMap::new();
        for t in &tris {
            for w in 0..3 {
                let (a, b) = (t[w], t[(w + 1) % 3]);
                let e = if a <= b { (a, b) } else { (b, a) };
                *counts.entry(e).or_default() += 1;
            }
        }
        let singletons: Vec<(u32, u32)> = counts
            .iter()
            .filter(|&(_, &c)| c == 1)
            .map(|(&e, _)| e)
            .collect();
        if singletons.is_empty() {
            break;
        }
        // For each singleton edge, interior mesh vertices on the segment.
        let mut splits: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
        for &(a, b) in &singletons {
            let (pa, pb) = (pts[a as usize], pts[b as usize]);
            let axis = pb - pa;
            let len2 = axis.length_squared();
            if len2 == 0.0 {
                continue;
            }
            let len = len2.sqrt();
            let mut interior: Vec<(f64, u32)> = Vec::new();
            for (v, pv) in pts.iter().enumerate() {
                let v = v as u32;
                if v == a || v == b {
                    continue;
                }
                let rel = *pv - pa;
                let t = rel.dot(axis) / len2;
                if t <= 0.0 || t >= 1.0 {
                    continue;
                }
                let dist_along = t * len;
                if dist_along <= margin || len - dist_along <= margin {
                    continue;
                }
                let perp = rel - axis * t;
                if perp.length() <= dist_tol {
                    interior.push((t, v));
                }
            }
            if !interior.is_empty() {
                interior.sort_by(|x, y| x.0.total_cmp(&y.0));
                splits.insert((a, b), interior.into_iter().map(|(_, v)| v).collect());
            }
        }
        if splits.is_empty() {
            break;
        }
        let mut out: Vec<[u32; 3]> = Vec::with_capacity(tris.len());
        for t in tris.drain(..) {
            let mut done = false;
            for w in 0..3 {
                let (x, y) = (t[w], t[(w + 1) % 3]);
                let e = if x <= y { (x, y) } else { (y, x) };
                if let Some(chain) = splits.get(&e) {
                    let c = t[(w + 2) % 3];
                    // Chain is sorted along the undirected (a, b) order;
                    // walk it in this triangle's stored direction.
                    let mut prev = x;
                    if x == e.0 {
                        for &v in chain {
                            out.push([prev, v, c]);
                            prev = v;
                        }
                    } else {
                        for &v in chain.iter().rev() {
                            out.push([prev, v, c]);
                            prev = v;
                        }
                    }
                    out.push([prev, y, c]);
                    done = true;
                    break;
                }
            }
            if !done {
                out.push(t);
            }
        }
        // Drop sub-triangles degenerated by collinear splits (fan pieces
        // of a boundary strip whose apex lies on the edge line).
        tris = out
            .into_iter()
            .filter(|t| {
                let (pa, pb, pc) = (pts[t[0] as usize], pts[t[1] as usize], pts[t[2] as usize]);
                (pb - pa).cross(pc - pa).length_squared() > 0.0
            })
            .collect();
    }
    *positions = welded;
    *normals = welded_normals;
    *indices = tris;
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
/// rectangle perimeter. Partial-period rectangles (no full-period span)
/// are delegated to `partial_rectangle_grid`. Returns `None` for every
/// other face, which keeps the zip + refiner path (`sphere_pole_grid`
/// handles sphere octants).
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
    // numeric-const: a span beyond this fraction of the period is over-wrapped, not a single patch
    if period_u.is_some_and(|p| span_u > 1.001 * p) || period_v.is_some_and(|p| span_v > 1.001 * p)
    {
        return None;
    }
    if !u_full {
        // Partial-period parameter rectangle (see
        // `partial_rectangle_grid`): ordinarily no side is a seam of
        // this face, so every side is external. A v-full-only rectangle
        // (seam in v rather than u, e.g. a torus tube-angle wedge) is
        // delegated there too: its two v-end sides are the two copies
        // of one seam edge and coincide after evaluation. A sphere
        // rectangle whose v span runs pole to pole is likewise
        // delegated there, where both collapsed pole sides become
        // single vertices.
        return partial_rectangle_grid(surface, polygon, points, tol_len);
    }
    // Full period in u, bounded or full in v: a cylinder/cone
    // lateral, a full torus face, or a torus patch (for example a
    // rim fillet's quarter torus). All are parameter rectangles
    // with the u sides identified at the seam; the v sides are
    // external unless v is also a full period.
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

/// Structured-grid tessellation for a partial-period parameter
/// rectangle: a single-loop face whose unwrapped loop samples lie on a
/// uv-rectangle perimeter, the `u` span not covering a full period.
/// Ordinarily no side is a seam of this same face and all four sides
/// are external. Two cases have identified `v` sides instead:
///
/// - a v-full-only rectangle (`span_v` a full period, `span_u`
///   partial), e.g. a torus patch whose tube angle wraps the whole
///   way round a partial-azimuth wedge: the two `v`-end sides are the
///   two copies of one seam edge, carried as dense outer chains on a
///   harmonised (union) sample set and coinciding after evaluation;
/// - a sphere rectangle running pole to pole in `v` (`v` reaching
///   both `+-pi/2`) with partial `u`: both `v` ends collapse to single
///   pole vertices, as in `sphere_pole_grid`'s fan.
///
/// This covers torus patches (for example a quarter-azimuth wedge
/// patch, including one straddling the `v` wrap at `pi`, whose samples
/// `loop_samples` has already unwrapped into a contiguous rectangle)
/// and, generally, trimmed cylinder/cone/sphere panel faces. Sphere
/// faces reaching exactly one pole are rejected here (vanishing
/// parameter metric) and keep `sphere_pole_grid`.
///
/// Boundary fidelity follows `sphere_pole_grid`'s frame approach: the
/// dense outer boundary loop carries every side's exact sample
/// parameters and the neighbours' exact 3D sample points, an inset
/// sparse interior rectangle carries the `(nu x nv)` grid the sagitta
/// bound needs (`needed_segments` per direction), and a frame strip
/// zips the two loops by a corner-normalised perimeter parameter (each
/// side owns a quarter of `[0, 1)`). A dense x dense product grid would
/// instead mix the opposite sides' sample parameters into each side's
/// boundary segments and break shared edges.
fn partial_rectangle_grid(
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
    // numeric-const: a span within this fraction of the period counts as full, beyond it is over-wrapped
    let full = |span: f64, period: Option<f64>| {
        period.is_some_and(|p| span >= 0.999 * p && span <= 1.001 * p)
    };
    // A full `u` period belongs to `structured_grid`'s product grid.
    // A full `v` period with partial `u` is handled here (the `v`-end
    // sides are seam copies of one another); an over-wrapped span in
    // either direction is not a single patch.
    let v_full = full(span_v, period_v);
    if full(span_u, period_u)
        || period_u.is_some_and(|p| span_u > 1.001 * p)
        || period_v.is_some_and(|p| span_v > 1.001 * p)
    {
        return None;
    }
    let (eps_u, eps_v) = (1e-6 * span_u.max(1.0), 1e-6 * span_v.max(1.0)); // numeric-const: perimeter tolerance in parameter units, scaled to the span
    // A sphere rectangle running pole to pole in `v` (see the
    // degenerate-metric check below). Detected here because its
    // collapsed pole sides need not carry both corner copies: a
    // lune loop starting at a pole yields only one copy of the
    // closing corner, the other being the popped loop duplicate.
    let half_pi = std::f64::consts::FRAC_PI_2;
    let both_poles = matches!(surface, SurfaceGeom::Sphere(_))
        && (vmin + half_pi).abs() <= eps_v
        && (vmax - half_pi).abs() <= eps_v;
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
    // For a both-poles rectangle the pole sides need only be present
    // (one closing corner copy may be the popped loop duplicate, see
    // above) and the corner test relaxes to the meridian sides plus
    // one corner on each pole side.
    let sides_ok = if both_poles {
        !bottom_u.is_empty()
            && !top_u.is_empty()
            && left_v.len() >= 2
            && right_v.len() >= 2
            && corners[1]
            && corners[2]
            && corners[3]
    } else {
        bottom_u.len() >= 2
            && top_u.len() >= 2
            && left_v.len() >= 2
            && right_v.len() >= 2
            && corners.iter().all(|&present| present)
    };
    if !sides_ok {
        return None;
    }
    // A sphere rectangle running pole to pole in `v` has both `v`
    // ends collapsed to single 3D points; those two rows become
    // single pole vertices below (the `sphere_pole_grid` fan, at both
    // ends). Any other pole/apex on the loop is not a regular grid
    // (`sphere_pole_grid` owns one-pole sphere faces); threshold
    // mirrors `loop_samples`.
    if both_poles {
        // Each pole side must collapse to one 3D point (within tol),
        // as in `sphere_pole_grid`.
        let (mut pole_bottom, mut pole_top) = (None, None);
        for (p, point) in polygon.iter().zip(points) {
            if (p.y - vmin).abs() <= eps_v {
                match pole_bottom {
                    None => pole_bottom = Some(*point),
                    Some(first) if point.distance(first) > tol_len => return None,
                    Some(_) => {}
                }
            }
            if (p.y - vmax).abs() <= eps_v {
                match pole_top {
                    None => pole_top = Some(*point),
                    Some(first) if point.distance(first) > tol_len => return None,
                    Some(_) => {}
                }
            }
        }
        if pole_bottom.is_none() || pole_top.is_none() {
            return None;
        }
    }
    const DEGENERATE_METRIC: f64 = 1e-9; // numeric-const: relative degeneracy threshold for the parameter metric
    let max_metric = polygon
        .iter()
        .map(|&p| surface.param_metric(p))
        .fold(0.0_f64, f64::max);
    if max_metric <= 0.0
        || polygon.iter().any(|&p| {
            // Both pole rows of a pole-to-pole sphere rectangle are
            // degenerate by construction and collapse to vertices.
            !(both_poles && ((p.y - vmin).abs() <= eps_v || (p.y - vmax).abs() <= eps_v))
                && surface.param_metric(p) <= max_metric * DEGENERATE_METRIC
        })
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

    // Side boundary samples, deduplicated as `grid_lines` welds them.
    let weld_u = 1e-10 * span_u.max(1.0); // numeric-const: weld scale for near-identical sample parameters
    let weld_v = 1e-10 * span_v.max(1.0); // numeric-const: weld scale for near-identical sample parameters
    let mut bottom_boundary = dedupe_sorted(bottom_u.clone(), weld_u);
    let mut top_boundary = dedupe_sorted(top_u.clone(), weld_u);
    let mut left_boundary = dedupe_sorted(left_v.clone(), weld_v);
    let mut right_boundary = dedupe_sorted(right_v.clone(), weld_v);
    // Pole rows of a both-poles rectangle carry only their two corner
    // copies, and become single vertices below, so their boundary
    // chains need no length; the meridian sides still do.
    if (!both_poles && (bottom_boundary.len() < 2 || top_boundary.len() < 2))
        || left_boundary.len() < 2
        || right_boundary.len() < 2
        || (both_poles && (left_boundary.len() < 3 || right_boundary.len() < 3))
    {
        return None;
    }
    if !both_poles {
        if v_full {
            // The `v`-end sides are two copies of one seam edge:
            // harmonise them onto the union of both sample sets, so
            // their segments coincide pairwise even if the copies
            // were sampled independently. (For the usual single
            // seam edge used twice the sets are already equal.)
            let mut seam_u = bottom_u.clone();
            seam_u.extend(top_u.iter().copied());
            let seam_u = dedupe_sorted(seam_u, weld_u);
            bottom_boundary = seam_u.clone();
            top_boundary = seam_u;
        }
        bottom_boundary[0] = umin;
        *bottom_boundary.last_mut()? = umax;
        top_boundary[0] = umin;
        *top_boundary.last_mut()? = umax;
        left_boundary[0] = vmin;
        *left_boundary.last_mut()? = vmax;
        right_boundary[0] = vmin;
        *right_boundary.last_mut()? = vmax;
    } else {
        // A meridian side may lack its closing pole corner (the
        // popped loop duplicate): insert the pole end instead of
        // overwriting the first/last real sample, whose segment a
        // neighbouring face still carries.
        for side in [&mut left_boundary, &mut right_boundary] {
            if side.first().is_none_or(|&v| (v - vmin).abs() > weld_v) {
                side.insert(0, vmin);
            }
            if side.last().is_none_or(|&v| (vmax - v).abs() > weld_v) {
                side.push(vmax);
            }
            side[0] = vmin;
            let last = side.len() - 1;
            side[last] = vmax;
        }
    }

    // numeric-const: refuse absurd grids rather than exhaust memory
    const MAX_GRID_POINTS: usize = 4_000_000;
    let outer_estimate =
        bottom_boundary.len() + top_boundary.len() + left_boundary.len() + right_boundary.len();
    if outer_estimate > MAX_GRID_POINTS {
        return None;
    }

    // Sparse interior spacing from the sagitta sampled along grid lines,
    // halved: the frame triangles span a full sparse cell diagonally, as
    // in `sphere_pole_grid`.
    let target = tol_len * 0.5; // numeric-const: sagitta target for the rectangle grid, tightened so frame diagonals stay within tolerance
    let n_u = needed_segments(surface, umin, umax, vmin, vmax, true, target)?;
    let n_v = needed_segments(surface, umin, umax, vmin, vmax, false, target)?;
    let h_u = span_u / n_u as f64;
    let h_v = span_v / n_v as f64;

    let mut u_boundary_all = bottom_u.clone();
    u_boundary_all.extend(top_u.iter().copied());
    let mut v_boundary_all = left_v.clone();
    v_boundary_all.extend(right_v.iter().copied());
    let mut u_sparse = grid_lines(umin, umax, &u_boundary_all, h_u, false);
    if u_sparse.len() < 4 {
        // numeric-const: at least three sparse segments, so the inset frame has interior lines
        u_sparse = grid_lines(umin, umax, &u_boundary_all, span_u / 3.0, false);
    }
    let mut v_sparse = grid_lines(vmin, vmax, &v_boundary_all, h_v, false);
    if v_sparse.len() < 4 {
        // numeric-const: at least three sparse segments, so the inset frame has interior lines
        v_sparse = grid_lines(vmin, vmax, &v_boundary_all, span_v / 3.0, false);
    }
    if u_sparse.len() < 4 || v_sparse.len() < 4 {
        return None;
    }
    let (inner_u, inner_v) = (
        &u_sparse[1..u_sparse.len() - 1],
        &v_sparse[1..v_sparse.len() - 1],
    );
    let (inner_cols, inner_rows) = (inner_u.len(), inner_v.len());
    if inner_cols
        .checked_mul(inner_rows)
        .and_then(|count| count.checked_add(outer_estimate))
        .is_none_or(|total| total > MAX_GRID_POINTS)
    {
        return None;
    }

    // Dense outer boundary vertices, corners shared between their sides.
    // A both-poles sphere rectangle instead has one vertex per pole
    // (each meridian side's first/last entries), and no bottom/top
    // chains: those rows are the collapsed pole points.
    let mut grid_points: Vec<Vec3> = Vec::new();
    let mut grid_uv: Vec<Vec2> = Vec::new();
    let mut bottom_idx: Vec<u32> = Vec::new();
    let mut top_idx: Vec<u32> = Vec::new();
    let mut left_idx: Vec<u32> = Vec::with_capacity(left_boundary.len());
    let mut right_idx: Vec<u32> = Vec::with_capacity(right_boundary.len());
    let (mut south_idx, mut north_idx) = (0_u32, 0_u32);
    if both_poles {
        let south_uv = Vec2::new((umin + umax) * 0.5, vmin);
        south_idx = grid_points.len() as u32;
        grid_uv.push(south_uv);
        grid_points.push(surface.eval(south_uv));
        let north_uv = Vec2::new((umin + umax) * 0.5, vmax);
        north_idx = grid_points.len() as u32;
        grid_uv.push(north_uv);
        grid_points.push(surface.eval(north_uv));
        left_idx.push(south_idx);
        for &v in &left_boundary[1..left_boundary.len() - 1] {
            let uv = Vec2::new(umin, v);
            left_idx.push(grid_points.len() as u32);
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
        }
        left_idx.push(north_idx);
        right_idx.push(south_idx);
        for &v in &right_boundary[1..right_boundary.len() - 1] {
            let uv = Vec2::new(umax, v);
            right_idx.push(grid_points.len() as u32);
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
        }
        right_idx.push(north_idx);
    } else {
        bottom_idx.reserve(bottom_boundary.len());
        for &u in &bottom_boundary {
            let uv = Vec2::new(u, vmin);
            bottom_idx.push(grid_points.len() as u32);
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
        }
        top_idx.reserve(top_boundary.len());
        for &u in &top_boundary {
            let uv = Vec2::new(u, vmax);
            top_idx.push(grid_points.len() as u32);
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
        }
        left_idx.push(bottom_idx[0]);
        for &v in &left_boundary[1..left_boundary.len() - 1] {
            let uv = Vec2::new(umin, v);
            left_idx.push(grid_points.len() as u32);
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
        }
        left_idx.push(top_idx[0]);
        right_idx.push(*bottom_idx.last().expect("non-empty bottom"));
        for &v in &right_boundary[1..right_boundary.len() - 1] {
            let uv = Vec2::new(umax, v);
            right_idx.push(grid_points.len() as u32);
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
        }
        right_idx.push(*top_idx.last().expect("non-empty top"));
    }

    // Boundary vertices carry the neighbours' exact sample points.
    // (For a both-poles rectangle the pole points reach their single
    // vertices through the meridian sides below, whose first/last
    // entries are the poles.)
    for (p, point) in polygon.iter().zip(points) {
        if !both_poles
            && (p.y - vmin).abs() <= eps_v
            && let Some(col) = nearest_line_index(&bottom_boundary, p.x, eps_u)
        {
            grid_points[bottom_idx[col] as usize] = *point;
        }
        if !both_poles
            && (p.y - vmax).abs() <= eps_v
            && let Some(col) = nearest_line_index(&top_boundary, p.x, eps_u)
        {
            grid_points[top_idx[col] as usize] = *point;
        }
        if (p.x - umin).abs() <= eps_u
            && let Some(row) = nearest_line_index(&left_boundary, p.y, eps_v)
        {
            grid_points[left_idx[row] as usize] = *point;
        }
        if (p.x - umax).abs() <= eps_u
            && let Some(row) = nearest_line_index(&right_boundary, p.y, eps_v)
        {
            grid_points[right_idx[row] as usize] = *point;
        }
    }

    // Sparse interior grid on the inset rectangle.
    let mut inner_grid: Vec<Vec<u32>> = Vec::with_capacity(inner_rows);
    for &v in inner_v {
        let mut row: Vec<u32> = Vec::with_capacity(inner_cols);
        for &u in inner_u {
            let uv = Vec2::new(u, v);
            let index = grid_points.len() as u32;
            grid_uv.push(uv);
            grid_points.push(surface.eval(uv));
            row.push(index);
        }
        inner_grid.push(row);
    }

    // Loops for the frame strip, counter-clockwise in (u, v) starting at
    // their bottom-left corners, tagged with a corner-normalised
    // perimeter parameter s in [0, 1): each side owns a quarter.
    let (mut outer_loop, mut outer_s) = (Vec::new(), Vec::new());
    if both_poles {
        // The south pole stands for the whole bottom side (its
        // quarter of `s` starts at the loop origin, matching the
        // interior loop's bottom-left corner); the north pole sits
        // at the top side's midpoint, as in `sphere_pole_grid`.
        outer_loop.push(south_idx);
        outer_s.push(0.0_f64);
        for k in 1..right_boundary.len() - 1 {
            outer_loop.push(right_idx[k]);
            outer_s.push(0.25 + 0.25 * (right_boundary[k] - vmin) / span_v);
        }
        outer_loop.push(north_idx);
        outer_s.push(0.625); // numeric-const: midpoint of the top side's quarter of the perimeter parameter
        for k in (1..left_boundary.len() - 1).rev() {
            outer_loop.push(left_idx[k]);
            outer_s.push(0.75 + 0.25 * (vmax - left_boundary[k]) / span_v);
        }
    } else {
        for (k, &u) in bottom_boundary.iter().enumerate() {
            outer_loop.push(bottom_idx[k]);
            outer_s.push(0.25 * (u - umin) / span_u);
        }
        for k in 1..right_boundary.len() {
            outer_loop.push(right_idx[k]);
            outer_s.push(0.25 + 0.25 * (right_boundary[k] - vmin) / span_v);
        }
        for k in (0..top_boundary.len() - 1).rev() {
            outer_loop.push(top_idx[k]);
            outer_s.push(0.5 + 0.25 * (umax - top_boundary[k]) / span_u);
        }
        for k in (1..left_boundary.len() - 1).rev() {
            outer_loop.push(left_idx[k]);
            outer_s.push(0.75 + 0.25 * (vmax - left_boundary[k]) / span_v);
        }
    }

    let (inner_u0, inner_u1) = (inner_u[0], inner_u[inner_cols - 1]);
    let (inner_v0, inner_v1) = (inner_v[0], inner_v[inner_rows - 1]);
    let (mut inner_loop, mut inner_s) = (Vec::new(), Vec::new());
    for c in 0..inner_cols {
        inner_loop.push(inner_grid[0][c]);
        inner_s.push(0.25 * (inner_u[c] - inner_u0) / (inner_u1 - inner_u0));
    }
    for r in 1..inner_rows {
        inner_loop.push(inner_grid[r][inner_cols - 1]);
        inner_s.push(0.25 + 0.25 * (inner_v[r] - inner_v0) / (inner_v1 - inner_v0));
    }
    for c in (0..inner_cols - 1).rev() {
        inner_loop.push(inner_grid[inner_rows - 1][c]);
        inner_s.push(0.5 + 0.25 * (inner_u1 - inner_u[c]) / (inner_u1 - inner_u0));
    }
    for r in (1..inner_rows - 1).rev() {
        inner_loop.push(inner_grid[r][0]);
        inner_s.push(0.75 + 0.25 * (inner_v1 - inner_v[r]) / (inner_v1 - inner_v0));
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
            triangles.push(oriented_tri(a, b, cc, ccw));
            triangles.push(oriented_tri(a, cc, d, ccw));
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
            triangles.push(oriented_tri(o_cur, o_next, i_cur, ccw));
            oi = (oi + 1) % outer_n;
            if oi == 0 {
                o_base += 1.0;
            }
            o_adv += 1;
        } else if i_next_s < o_next_s {
            let i_next = inner_loop[(ii + 1) % inner_n];
            triangles.push(oriented_tri(o_cur, i_next, i_cur, ccw));
            ii = (ii + 1) % inner_n;
            if ii == 0 {
                i_base += 1.0;
            }
            i_adv += 1;
        } else {
            let o_next = outer_loop[(oi + 1) % outer_n];
            let i_next = inner_loop[(ii + 1) % inner_n];
            triangles.push(oriented_tri(o_cur, o_next, i_next, ccw));
            triangles.push(oriented_tri(o_cur, i_next, i_cur, ccw));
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

/// Hand-built arrangement-shaped solids (boolean-result shapes built with
/// the topo builder only, since topo cannot depend on ops): a trimmed
/// sphere octant, a torus patch closed by planes, a hollow tube, and
/// the v-full wedges (a pole-to-pole sphere lune and a torus
/// tube-angle wedge). Each is validated (exact mass vs analytic) and
/// tessellated at both audit tolerances, asserting watertightness,
/// mesh validity and signed volume within 1% of the analytic volume.
/// Case B's partial-period torus patches go through the structured
/// frame grid (see that test); cases D and E are its v-full analogues.
#[cfg(test)]
mod arrangement_shape_tests {
    use super::*;
    use crate::brep::{BrepBuilder, VertexId};
    use crate::geom::CurveGeom;
    use plumb_geom::{Circle, Cylinder, Line, Plane, Sphere, Torus};
    use plumb_math::{TOL_ANG, TOL_LEN};
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

    fn vtx(b: &mut BrepBuilder, p: Vec3) -> VertexId {
        b.add_vertex(p, TOL_LEN)
    }

    fn line_edge(b: &mut BrepBuilder, p0: Vec3, va: VertexId, vb: VertexId) -> EdgeId {
        let line = Line::new(p0, b.brep().vertices[vb.index()].point - p0).unwrap();
        let curve = b.add_curve(CurveGeom::Line(line));
        let len = p0.distance(b.brep().vertices[vb.index()].point);
        b.add_edge(curve, va, vb, 0.0, len, TOL_LEN)
    }

    #[allow(clippy::too_many_arguments)] // test helper: flat parameter list reads better at call sites
    fn circle_edge(
        b: &mut BrepBuilder,
        center: Vec3,
        u: Vec3,
        v: Vec3,
        radius: f64,
        va: VertexId,
        vb: VertexId,
        t0: f64,
        t1: f64,
    ) -> EdgeId {
        let curve = b.add_curve(CurveGeom::Circle(Circle {
            center,
            u_axis: u,
            v_axis: v,
            radius,
        }));
        b.add_edge(curve, va, vb, t0, t1, TOL_LEN)
    }

    fn plane_surface(b: &mut BrepBuilder, origin: Vec3, normal: Vec3) -> crate::SurfaceId {
        b.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(origin, normal).unwrap(),
        ))
    }

    fn validate_case(name: &str, brep: &Brep, analytic_volume: f64, genus: i64) -> f64 {
        let validation =
            crate::validate::validate(brep).unwrap_or_else(|e| panic!("{name} validate: {e:?}"));
        assert_eq!(validation.shells.len(), 1, "{name}");
        assert_eq!(validation.shells[0].genus, genus, "{name}");
        let mass_re = (validation.mass.volume - analytic_volume).abs() / analytic_volume;
        assert!(
            mass_re < 1e-6, // numeric-const: exact-mass gate for hand-built solids
            "{name}: mass volume {} vs analytic {analytic_volume} rel err {mass_re:e}",
            validation.mass.volume
        );
        validation.mass.volume
    }

    fn tessellate_case(name: &str, brep: &Brep, analytic_volume: f64) {
        for len in [1e-3_f64, 1e-4] {
            // numeric-const: audit tolerances 1e-3 and 1e-4 mm
            let tol = Tol::new(len, TOL_ANG);
            let mesh = tessellate(brep, tol).unwrap_or_else(|e| panic!("{name} tol={len:e}: {e}"));
            let rel = (mesh.signed_volume() - analytic_volume).abs() / analytic_volume;
            assert!(
                mesh.is_watertight(),
                "{name} tol={len:e}: not watertight ({} tris, signed vol {}, analytic {analytic_volume})",
                mesh.triangle_count(),
                mesh.signed_volume()
            );
            assert!(
                mesh.validate().is_ok(),
                "{name} tol={len:e}: mesh invalid: {:?}",
                mesh.validate()
            );
            assert!(
                rel < 1e-2, // numeric-const: 1% signed-volume gate
                "{name} tol={len:e}: signed volume {} vs analytic {analytic_volume} rel err {rel:e}",
                mesh.signed_volume()
            );
        }
    }

    fn check_case(name: &str, brep: &Brep, analytic_volume: f64, genus: i64) {
        validate_case(name, brep, analytic_volume, genus);
        tessellate_case(name, brep, analytic_volume);
    }

    /// Case A: ball octant {x,y,z >= 0} cap radius R: one sphere octant
    /// face (equator + two meridians meeting at the pole) closed by three
    /// quarter-disk plane faces through the origin.
    fn sphere_octant_solid(radius: f64) -> Brep {
        let r = radius;
        let origin = Vec3::ZERO;
        let a_pt = Vec3::new(r, 0.0, 0.0);
        let b_pt = Vec3::new(0.0, r, 0.0);
        let n_pt = Vec3::new(0.0, 0.0, r);
        let mut b = BrepBuilder::new();
        let o = vtx(&mut b, origin);
        let va = vtx(&mut b, a_pt);
        let vb = vtx(&mut b, b_pt);
        let vn = vtx(&mut b, n_pt);
        let eq = circle_edge(&mut b, origin, Vec3::X, Vec3::Y, r, va, vb, 0.0, FRAC_PI_2);
        let ma = circle_edge(&mut b, origin, Vec3::X, Vec3::Z, r, va, vn, 0.0, FRAC_PI_2);
        let mb = circle_edge(&mut b, origin, Vec3::Y, Vec3::Z, r, vb, vn, 0.0, FRAC_PI_2);
        let loa = line_edge(&mut b, origin, o, va);
        let lob = line_edge(&mut b, origin, o, vb);
        let lon = line_edge(&mut b, origin, o, vn);

        let sphere_surface = b.add_surface(SurfaceGeom::Sphere(Sphere::new(origin, r).unwrap()));
        let sphere_loop = b.add_loop(&[(eq, true), (mb, true), (ma, false)]);
        let sphere_face = b.add_face(sphere_surface, true, &[sphere_loop], TOL_LEN);

        // z=0 quarter disk, outward -Z: A -> O -> B -> arc -> A.
        let bot_surf = plane_surface(&mut b, origin, -Vec3::Z);
        let bot_loop = b.add_loop(&[(loa, false), (lob, true), (eq, false)]);
        let bot_face = b.add_face(bot_surf, true, &[bot_loop], TOL_LEN);
        // y=0 quarter disk, outward -Y: O -> A -> N -> O.
        let y_surf = plane_surface(&mut b, origin, -Vec3::Y);
        let y_loop = b.add_loop(&[(loa, true), (ma, true), (lon, false)]);
        let y_face = b.add_face(y_surf, true, &[y_loop], TOL_LEN);
        // x=0 quarter disk, outward -X: O -> N -> B -> O.
        let x_surf = plane_surface(&mut b, origin, -Vec3::X);
        let x_loop = b.add_loop(&[(lon, true), (mb, false), (lob, false)]);
        let x_face = b.add_face(x_surf, true, &[x_loop], TOL_LEN);

        b.add_shell(&[sphere_face, bot_face, y_face, x_face], true);
        b.finish().unwrap()
    }

    #[test]
    fn case_a_sphere_octant_patch() {
        let r = 2.0_f64; // numeric-const: octant radius
        let brep = sphere_octant_solid(r);
        assert_eq!(brep.faces.len(), 4);
        let analytic = PI * r * r * r / 6.0;
        check_case("A-sphere-octant", &brep, analytic, 0);
    }

    /// Case C: hollow tube (annular cylinder) from two lateral cylinder
    /// faces and two plane annulus caps (outer loop + hole loop each).
    fn tube_solid(r_out: f64, r_in: f64, height: f64) -> Brep {
        let h = height;
        let mut b = BrepBuilder::new();
        let ob_pt = Vec3::new(r_out, 0.0, 0.0);
        let ot_pt = Vec3::new(r_out, 0.0, h);
        let ib_pt = Vec3::new(r_in, 0.0, 0.0);
        let it_pt = Vec3::new(r_in, 0.0, h);
        let vob = vtx(&mut b, ob_pt);
        let vot = vtx(&mut b, ot_pt);
        let vib = vtx(&mut b, ib_pt);
        let vit = vtx(&mut b, it_pt);
        let eob = circle_edge(
            &mut b,
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            r_out,
            vob,
            vob,
            0.0,
            TAU,
        );
        let eot = circle_edge(
            &mut b,
            Vec3::new(0.0, 0.0, h),
            Vec3::X,
            Vec3::Y,
            r_out,
            vot,
            vot,
            0.0,
            TAU,
        );
        let eib = circle_edge(
            &mut b,
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            r_in,
            vib,
            vib,
            0.0,
            TAU,
        );
        let eit = circle_edge(
            &mut b,
            Vec3::new(0.0, 0.0, h),
            Vec3::X,
            Vec3::Y,
            r_in,
            vit,
            vit,
            0.0,
            TAU,
        );
        let so = line_edge(&mut b, ob_pt, vob, vot);
        let si = line_edge(&mut b, ib_pt, vib, vit);

        let outer_surf = b.add_surface(SurfaceGeom::Cylinder(Cylinder {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            radius: r_out,
            e1: Vec3::X,
            e2: Vec3::Y,
        }));
        let outer_loop = b.add_loop(&[(eob, true), (so, true), (eot, false), (so, false)]);
        let outer_face = b.add_face(outer_surf, true, &[outer_loop], TOL_LEN);

        // Inner lateral: solid outward is -radial, so same_sense=false and
        // the (u, v) loop runs clockwise.
        let inner_surf = b.add_surface(SurfaceGeom::Cylinder(Cylinder {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            radius: r_in,
            e1: Vec3::X,
            e2: Vec3::Y,
        }));
        let inner_loop = b.add_loop(&[(si, true), (eit, true), (si, false), (eib, false)]);
        let inner_face = b.add_face(inner_surf, false, &[inner_loop], TOL_LEN);

        // Top annulus cap, outward +Z: outer CCW, hole CW.
        let top_surf = plane_surface(&mut b, Vec3::new(0.0, 0.0, h), Vec3::Z);
        let top_outer = b.add_loop(&[(eot, true)]);
        let top_hole = b.add_loop(&[(eit, false)]);
        let top_face = b.add_face(top_surf, true, &[top_outer, top_hole], TOL_LEN);
        // Bottom annulus cap, outward -Z: outer CW from above, hole CCW.
        let bot_surf = plane_surface(&mut b, Vec3::ZERO, -Vec3::Z);
        let bot_outer = b.add_loop(&[(eob, false)]);
        let bot_hole = b.add_loop(&[(eib, true)]);
        let bot_face = b.add_face(bot_surf, true, &[bot_outer, bot_hole], TOL_LEN);

        b.add_shell(&[outer_face, inner_face, top_face, bot_face], true);
        b.finish().unwrap()
    }

    #[test]
    fn case_c_hollow_tube() {
        let (r_out, r_in, h) = (2.5_f64, 1.0_f64, 4.0_f64); // numeric-const: tube radii/height
        let brep = tube_solid(r_out, r_in, h);
        assert_eq!(brep.faces.len(), 4);
        let analytic = PI * (r_out * r_out - r_in * r_in) * h;
        check_case("C-hollow-tube", &brep, analytic, 1);
    }

    /// Case B: torus solid cut by the slab |z| <= r sin(a) and the
    /// azimuthal wedge 0 <= u <= pi/2. Boundary: outer torus patch
    /// (v in [-a, a]), inner torus patch (v in [pi-a, pi+a]), top and
    /// bottom annular-sector planes, and the two wedge planes. This is
    /// the arrangement shape ops would produce for a torus clipped by
    /// three planes, rebuilt by hand.
    fn torus_wedge_solid(major: f64, minor: f64) -> Brep {
        let (maj, min) = (major, minor);
        let a = FRAC_PI_4;
        let (sin_a, cos_a) = a.sin_cos();
        let rho_o = maj + min * cos_a;
        let rho_i = maj - min * cos_a;
        let zt = min * sin_a;
        // Vertex order: 0 u0/top/outer, 1 u0/top/inner, 2 u0/bot/outer,
        // 3 u0/bot/inner, 4 u90/top/outer, 5 u90/top/inner,
        // 6 u90/bot/outer, 7 u90/bot/inner.
        let pts = [
            Vec3::new(rho_o, 0.0, zt),
            Vec3::new(rho_i, 0.0, zt),
            Vec3::new(rho_o, 0.0, -zt),
            Vec3::new(rho_i, 0.0, -zt),
            Vec3::new(0.0, rho_o, zt),
            Vec3::new(0.0, rho_i, zt),
            Vec3::new(0.0, rho_o, -zt),
            Vec3::new(0.0, rho_i, -zt),
        ];
        let mut b = BrepBuilder::new();
        let vs: Vec<VertexId> = pts.iter().map(|&p| vtx(&mut b, p)).collect();
        let top_c = Vec3::new(0.0, 0.0, zt);
        let bot_c = Vec3::new(0.0, 0.0, -zt);
        // Torus patch boundary arcs (circles in the top/bottom planes).
        let eot = circle_edge(
            &mut b,
            top_c,
            Vec3::X,
            Vec3::Y,
            rho_o,
            vs[0],
            vs[4],
            0.0,
            FRAC_PI_2,
        );
        let eob = circle_edge(
            &mut b,
            bot_c,
            Vec3::X,
            Vec3::Y,
            rho_o,
            vs[2],
            vs[6],
            0.0,
            FRAC_PI_2,
        );
        let eit = circle_edge(
            &mut b,
            top_c,
            Vec3::X,
            Vec3::Y,
            rho_i,
            vs[1],
            vs[5],
            0.0,
            FRAC_PI_2,
        );
        let eib = circle_edge(
            &mut b,
            bot_c,
            Vec3::X,
            Vec3::Y,
            rho_i,
            vs[3],
            vs[7],
            0.0,
            FRAC_PI_2,
        );
        // Meridian arcs in the wedge planes: tube circles at u=0 and u=pi/2.
        let eo0 = circle_edge(
            &mut b,
            Vec3::new(maj, 0.0, 0.0),
            Vec3::X,
            Vec3::Z,
            min,
            vs[2],
            vs[0],
            -a,
            a,
        );
        let eo90 = circle_edge(
            &mut b,
            Vec3::new(0.0, maj, 0.0),
            Vec3::Y,
            Vec3::Z,
            min,
            vs[6],
            vs[4],
            -a,
            a,
        );
        let ei0 = circle_edge(
            &mut b,
            Vec3::new(maj, 0.0, 0.0),
            Vec3::X,
            Vec3::Z,
            min,
            vs[1],
            vs[3],
            PI - a,
            PI + a,
        );
        let ei90 = circle_edge(
            &mut b,
            Vec3::new(0.0, maj, 0.0),
            Vec3::Y,
            Vec3::Z,
            min,
            vs[5],
            vs[7],
            PI - a,
            PI + a,
        );
        // Radial plane edges at the four slab corners.
        let rt0 = line_edge(&mut b, pts[1], vs[1], vs[0]);
        let rt90 = line_edge(&mut b, pts[5], vs[5], vs[4]);
        let rb0 = line_edge(&mut b, pts[3], vs[3], vs[2]);
        let rb90 = line_edge(&mut b, pts[7], vs[7], vs[6]);

        let torus_surf = b.add_surface(SurfaceGeom::Torus(Torus {
            center: Vec3::ZERO,
            axis: Vec3::Z,
            major: maj,
            minor: min,
            e1: Vec3::X,
            e2: Vec3::Y,
        }));
        // Outer patch, CCW in (u, v): bottom arc, up the pi/2 meridian,
        // top arc reversed, u=0 meridian reversed.
        let outer_loop = b.add_loop(&[(eob, true), (eo90, true), (eot, false), (eo0, false)]);
        let outer_face = b.add_face(torus_surf, true, &[outer_loop], TOL_LEN);
        // Inner patch, CCW in (u, v) over v in [pi-a, pi+a].
        let inner_loop = b.add_loop(&[(eit, true), (ei90, true), (eib, false), (ei0, false)]);
        let inner_face = b.add_face(torus_surf, true, &[inner_loop], TOL_LEN);
        // Top sector plane, outward +Z.
        let top_surf = plane_surface(&mut b, top_c, Vec3::Z);
        let top_loop = b.add_loop(&[(eot, true), (rt90, false), (eit, false), (rt0, true)]);
        let top_face = b.add_face(top_surf, true, &[top_loop], TOL_LEN);
        // Bottom sector plane, outward -Z.
        let bot_surf = plane_surface(&mut b, bot_c, -Vec3::Z);
        let bot_loop = b.add_loop(&[(eob, false), (rb0, false), (eib, true), (rb90, true)]);
        let bot_face = b.add_face(bot_surf, true, &[bot_loop], TOL_LEN);
        // Wedge plane u=0 (y=0), outward -Y.
        let w0_surf = plane_surface(&mut b, Vec3::new(maj, 0.0, 0.0), -Vec3::Y);
        let w0_loop = b.add_loop(&[(eo0, true), (rt0, false), (ei0, true), (rb0, true)]);
        let w0_face = b.add_face(w0_surf, true, &[w0_loop], TOL_LEN);
        // Wedge plane u=pi/2 (x=0), outward -X.
        let w90_surf = plane_surface(&mut b, Vec3::new(0.0, maj, 0.0), -Vec3::X);
        let w90_loop = b.add_loop(&[(rb90, false), (ei90, false), (rt90, true), (eo90, false)]);
        let w90_face = b.add_face(w90_surf, true, &[w90_loop], TOL_LEN);

        b.add_shell(
            &[
                outer_face, inner_face, top_face, bot_face, w0_face, w90_face,
            ],
            true,
        );
        b.finish().unwrap()
    }

    fn case_b_torus_wedge() -> (Brep, f64) {
        let (major, minor) = (3.0_f64, 1.0_f64); // numeric-const: torus radii
        let brep = torus_wedge_solid(major, minor);
        assert_eq!(brep.faces.len(), 6);
        // Quarter-azimuth torus slab |z| <= r sin(pi/4):
        // V = pi * R * r^2 * (a + sin a cos a), a = pi/4.
        let a = FRAC_PI_4;
        let analytic = PI * major * minor * minor * (a + a.sin() * a.cos());
        (brep, analytic)
    }

    #[test]
    fn case_b_torus_patch_wedge_validates() {
        // The hand-built arrangement shape itself is sound: it validates
        // and its exact mass matches the analytic slab volume.
        let (brep, analytic) = case_b_torus_wedge();
        validate_case("B-torus-wedge", &brep, analytic, 0);
    }

    /// Sphere pole-to-pole wedge: `u` in `[0, pi/2]`, `v` in
    /// `[-pi/2, pi/2]` (both poles), closed by two half-disk planes.
    fn sphere_vfull_wedge_solid(radius: f64) -> Brep {
        let r = radius;
        let origin = Vec3::ZERO;
        let s_pt = Vec3::new(0.0, 0.0, -r);
        let n_pt = Vec3::new(0.0, 0.0, r);
        let mut b = BrepBuilder::new();
        let vs = vtx(&mut b, s_pt);
        let vn = vtx(&mut b, n_pt);
        let m0 = circle_edge(
            &mut b,
            origin,
            Vec3::X,
            Vec3::Z,
            r,
            vs,
            vn,
            -FRAC_PI_2,
            FRAC_PI_2,
        );
        let m1 = circle_edge(
            &mut b,
            origin,
            Vec3::Y,
            Vec3::Z,
            r,
            vs,
            vn,
            -FRAC_PI_2,
            FRAC_PI_2,
        );
        // The two wedge planes meet along the single diameter edge.
        let diam = line_edge(&mut b, s_pt, vs, vn);
        let sphere_surface = b.add_surface(SurfaceGeom::Sphere(Sphere::new(origin, r).unwrap()));
        let sphere_loop = b.add_loop(&[(m1, true), (m0, false)]);
        let sphere_face = b.add_face(sphere_surface, true, &[sphere_loop], TOL_LEN);
        let y_surf = plane_surface(&mut b, origin, -Vec3::Y);
        let y_loop = b.add_loop(&[(m0, true), (diam, false)]);
        let y_face = b.add_face(y_surf, true, &[y_loop], TOL_LEN);
        let x_surf = plane_surface(&mut b, origin, -Vec3::X);
        let x_loop = b.add_loop(&[(m1, false), (diam, true)]);
        let x_face = b.add_face(x_surf, true, &[x_loop], TOL_LEN);
        b.add_shell(&[sphere_face, y_face, x_face], true);
        b.finish().unwrap()
    }

    /// Torus v-full wedge: `v` (tube angle) spans a full period,
    /// `u` (azimuth) in `[0, pi/2]`, closed by two tube-disk planes.
    fn torus_vfull_wedge_solid(major: f64, minor: f64) -> Brep {
        let (maj, min) = (major, minor);
        let rho = maj + min;
        let mut b = BrepBuilder::new();
        let v0 = vtx(&mut b, Vec3::new(rho, 0.0, 0.0));
        let v90 = vtx(&mut b, Vec3::new(0.0, rho, 0.0));
        let outer_arc = circle_edge(
            &mut b,
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            rho,
            v0,
            v90,
            0.0,
            FRAC_PI_2,
        );
        let tube0 = circle_edge(
            &mut b,
            Vec3::new(maj, 0.0, 0.0),
            Vec3::X,
            Vec3::Z,
            min,
            v0,
            v0,
            0.0,
            TAU,
        );
        let tube90 = circle_edge(
            &mut b,
            Vec3::new(0.0, maj, 0.0),
            Vec3::Y,
            Vec3::Z,
            min,
            v90,
            v90,
            0.0,
            TAU,
        );
        let torus_surf = b.add_surface(SurfaceGeom::Torus(Torus {
            center: Vec3::ZERO,
            axis: Vec3::Z,
            major: maj,
            minor: min,
            e1: Vec3::X,
            e2: Vec3::Y,
        }));
        let torus_loop = b.add_loop(&[
            (outer_arc, true),
            (tube90, true),
            (outer_arc, false),
            (tube0, false),
        ]);
        let torus_face = b.add_face(torus_surf, true, &[torus_loop], TOL_LEN);
        let w0_surf = plane_surface(&mut b, Vec3::new(maj, 0.0, 0.0), -Vec3::Y);
        let w0_loop = b.add_loop(&[(tube0, true)]);
        let w0_face = b.add_face(w0_surf, true, &[w0_loop], TOL_LEN);
        let w90_surf = plane_surface(&mut b, Vec3::new(0.0, maj, 0.0), -Vec3::X);
        let w90_loop = b.add_loop(&[(tube90, false)]);
        let w90_face = b.add_face(w90_surf, true, &[w90_loop], TOL_LEN);
        b.add_shell(&[torus_face, w0_face, w90_face], true);
        b.finish().unwrap()
    }

    /// Case D: sphere pole-to-pole wedge (case A grown to a full
    /// latitude span): the sphere face is a `u`-partial, pole-to-pole
    /// rectangle whose two pole sides collapse to single vertices in
    /// `partial_rectangle_grid`, closed by two half-disk planes.
    #[test]
    fn case_d_sphere_vfull_wedge() {
        let r = 2.0_f64; // numeric-const: wedge radius
        let brep = sphere_vfull_wedge_solid(r);
        assert_eq!(brep.faces.len(), 3);
        let analytic = PI * r * r * r / 3.0;
        validate_case("D-sphere-vfull", &brep, analytic, 0);
        let coarse = Tol::new(1e-3, TOL_ANG); // numeric-const: audit tolerance 1e-3 mm
        let mesh = tessellate(&brep, coarse).expect("case D coarse tessellation");
        assert!(
            mesh.triangle_count() < 200_000, // numeric-const: triangle-count tripwire at 1e-3 for this wedge
            "D-sphere-vfull tol=1e-3: {} triangles exceeds tripwire",
            mesh.triangle_count()
        );
        tessellate_case("D-sphere-vfull", &brep, analytic);
    }

    /// Case E: torus tube-angle wedge: the torus face spans a full
    /// period in `v` with partial `u`, closed by two tube-disk planes.
    /// Its `v`-end sides are seam copies in `partial_rectangle_grid`.
    #[test]
    fn case_e_torus_vfull_wedge() {
        let (major, minor) = (3.0_f64, 1.0_f64); // numeric-const: torus radii
        let brep = torus_vfull_wedge_solid(major, minor);
        assert_eq!(brep.faces.len(), 3);
        // Quarter of the full torus volume 2*pi*pi*R*r^2.
        let analytic = PI * PI * major * minor * minor / 2.0;
        validate_case("E-torus-vfull", &brep, analytic, 0);
        let coarse = Tol::new(1e-3, TOL_ANG); // numeric-const: audit tolerance 1e-3 mm
        let mesh = tessellate(&brep, coarse).expect("case E coarse tessellation");
        assert!(
            mesh.triangle_count() < 200_000, // numeric-const: triangle-count tripwire at 1e-3 for this wedge
            "E-torus-vfull tol=1e-3: {} triangles exceeds tripwire",
            mesh.triangle_count()
        );
        tessellate_case("E-torus-vfull", &brep, analytic);
    }

    #[test]
    fn case_b_torus_patch_wedge_tessellates() {
        // Partial-period torus rectangles go through the structured
        // frame grid (`partial_rectangle_grid`, via `structured_grid`):
        // watertight, valid, signed volume within 1% at both audit
        // tolerances, with a sane triangle count at the coarse tolerance
        // (the previous zip+refiner path emitted ~363k triangles there).
        let (brep, analytic) = case_b_torus_wedge();
        let coarse = Tol::new(1e-3, TOL_ANG); // numeric-const: audit tolerance 1e-3 mm
        let mesh = tessellate(&brep, coarse).expect("case B coarse tessellation");
        assert!(
            mesh.triangle_count() < 200_000, // numeric-const: triangle-count tripwire at 1e-3 for this wedge
            "B-torus-wedge tol=1e-3: {} triangles exceeds tripwire",
            mesh.triangle_count()
        );
        tessellate_case("B-torus-wedge", &brep, analytic);
    }
}
