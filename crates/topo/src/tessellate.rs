//! Trim-aware tessellation.
//!
//! Edge samples are computed once per edge and shared by both adjacent faces,
//! so the output mesh is watertight by construction. Face interiors are
//! triangulated in parameter space by ear clipping. Planar faces are supported
//! today; curved-face refinement is the next increment.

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
        if face.loops.len() != 1 {
            return Err(TessError::MultipleLoopsUnsupported { face: face_id });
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
        } else {
            let zip =
                zip_triangulation(&polygon).ok_or(TessError::Untriangulable { face: face_id })?;
            let mut refiner = Refiner::new(surface, &polygon, &ordered_points, tol.len / 4.0);
            if std::env::var_os("PLUMB_DEBUG").is_some() {
                let worst = triangles
                    .iter()
                    .map(|&triangle| refiner.error(triangle))
                    .fold(0.0, f64::max);
                eprintln!(
                    "face {index}: boundary={} base={} worst_error={worst}",
                    polygon.len(),
                    triangles.len()
                );
            }
            let refined = refiner.refine(zip);
            let base = positions.len() as u32;
            for triangle in refined {
                if refiner.is_degenerate(triangle) {
                    continue;
                }
                let [a, b, c] = triangle.map(|i| refiner.points[i as usize]);
                let normal = (b - a).cross(c - a).normalized().unwrap_or(outward);
                normals.extend_from_slice(&[normal; 3]);
                indices.push(triangle.map(|i| base + i));
            }
            positions.extend(refiner.points.iter().copied());
        }
    }

    if indices.is_empty() {
        return Err(TessError::Empty);
    }
    Ok(Mesh::with_normals(positions, normals, indices))
}

fn loop_samples(
    brep: &Brep,
    loop_id: LoopId,
    surface: &SurfaceGeom,
    tol: Tol,
    cache: &mut BTreeMap<EdgeId, Vec<Vec3>>,
) -> Result<(Vec<Vec3>, Vec<Vec2>), TessError> {
    let loop_ = brep.loop_(loop_id).ok_or(TessError::DanglingReference)?;
    let mut points: Vec<Vec3> = Vec::new();
    let mut uv: Vec<Vec2> = Vec::new();
    let mut previous_raw: Option<Vec2> = None;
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
        let periods = surface.periods();
        for point in samples {
            points.push(point);
            let raw = surface
                .invert(point)
                .unwrap_or_else(|| surface.closest_point(point).0);
            let sample = match (previous_raw, uv.last()) {
                (Some(raw_previous), Some(&uv_previous)) => {
                    uv_previous + plumb_geom::wrap_delta(raw - raw_previous, periods)
                }
                _ => raw,
            };
            previous_raw = Some(raw);
            uv.push(sample);
        }
        coedge_id = coedge.next;
    }
    if coedge_id != loop_.coedges[0] {
        return Err(TessError::OpenLoop { loop_: loop_id });
    }
    if points.len() > 1 && points[0].distance(points[points.len() - 1]) <= tol.len {
        points.pop();
        uv.pop();
    }
    Ok((points, uv))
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
            if indices.iter().any(|&other| {
                other != prev
                    && other != cur
                    && other != next
                    && in_triangle(polygon[other as usize], a, b, c)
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
        Self {
            surface,
            uv: polygon.to_vec(),
            points: points.to_vec(),
            boundary,
            midpoints: BTreeMap::new(),
            max_error,
        }
    }

    fn length(&self, a: u32, b: u32) -> f64 {
        self.uv[a as usize].distance(self.uv[b as usize])
    }

    fn is_degenerate(&self, triangle: [u32; 3]) -> bool {
        let p = triangle.map(|i| self.points[i as usize]);
        p[0].distance(p[1]) == 0.0 || p[1].distance(p[2]) == 0.0 || p[2].distance(p[0]) == 0.0
    }

    /// Largest deviation of the surface from the flat triangle, sampled at the
    /// three edge midpoints.
    fn error(&self, triangle: [u32; 3]) -> f64 {
        let edges = [
            (triangle[0], triangle[1]),
            (triangle[1], triangle[2]),
            (triangle[2], triangle[0]),
        ];
        edges
            .iter()
            .map(|&(a, b)| {
                let uv = (self.uv[a as usize] + self.uv[b as usize]) * 0.5;
                let chord = self.points[a as usize].lerp(self.points[b as usize], 0.5);
                self.surface.eval(uv).distance(chord)
            })
            .fold(0.0, f64::max)
    }

    /// The midpoint vertex of an interior edge, created once and shared.
    fn midpoint(&mut self, a: u32, b: u32) -> Option<u32> {
        let key = (a.min(b), a.max(b));
        if self.boundary.contains(&key) {
            return None;
        }
        if let Some(&midpoint) = self.midpoints.get(&key) {
            return Some(midpoint);
        }
        let uv = (self.uv[a as usize] + self.uv[b as usize]) * 0.5;
        let id = self.uv.len() as u32;
        self.uv.push(uv);
        self.points.push(self.surface.eval(uv));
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
            let candidates = [
                (triangle[0], triangle[1], triangle[2]),
                (triangle[1], triangle[2], triangle[0]),
                (triangle[2], triangle[0], triangle[1]),
            ];
            let mut longest: Option<(u32, u32, f64)> = None;
            for (a, b, _) in candidates {
                if self.boundary.contains(&(a.min(b), a.max(b))) {
                    continue;
                }
                let length = self.length(a, b);
                if longest.is_none_or(|(_, _, best)| length > best) {
                    longest = Some((a, b, length));
                }
            }
            if let Some((a, b, _)) = longest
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
