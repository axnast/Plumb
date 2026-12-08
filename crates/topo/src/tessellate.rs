//! Trim-aware tessellation.
//!
//! Edge samples are computed once per edge and shared by both adjacent faces,
//! so the output mesh is watertight by construction. Face interiors are
//! triangulated in parameter space by ear clipping. Planar faces are supported
//! today; curved-face refinement is the next increment.

use std::collections::BTreeMap;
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
        let Some(plane) = surface.as_plane() else {
            return Err(TessError::UnsupportedSurface { face: face_id });
        };
        if face.loops.len() != 1 {
            return Err(TessError::MultipleLoopsUnsupported { face: face_id });
        }
        let (points, uv) = loop_samples(brep, face.loops[0], surface, tol, &mut cache)?;
        if points.len() < 3 {
            return Err(TessError::DegenerateLoop { face: face_id });
        }
        let outward = if face.same_sense {
            plane.normal()
        } else {
            -plane.normal()
        };
        // Orient the loop counter-clockwise as seen from outside.
        let area: f64 = (0..uv.len())
            .map(|i| uv[i].cross(uv[(i + 1) % uv.len()]))
            .sum();
        let desired = if face.same_sense { 1.0 } else { -1.0 };
        let mut order: Vec<u32> = (0..uv.len() as u32).collect();
        if area * desired < 0.0 {
            order.reverse();
        }
        let polygon: Vec<Vec2> = order.iter().map(|&i| uv[i as usize]).collect();
        let triangles = ear_clip(&polygon).ok_or(TessError::Untriangulable { face: face_id })?;

        let base = positions.len() as u32;
        positions.extend(order.iter().map(|&i| points[i as usize]));
        normals.extend(std::iter::repeat_n(outward, order.len()));
        for triangle in triangles {
            indices.push(triangle.map(|i| base + order[i as usize]));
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
            let sample = surface
                .invert(point)
                .unwrap_or_else(|| surface.closest_point(point).0);
            let sample = match uv.last() {
                Some(&last) => plumb_geom::unwrap_uv(sample, last, periods),
                None => sample,
            };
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
    let samples = CurveSamples {
        curve,
        t_range: (edge.t0, edge.t1),
        max_chord_error: tol.len / 4.0,
    }
    .polyline();
    cache.insert(edge_id, samples.clone());
    Ok(samples)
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
