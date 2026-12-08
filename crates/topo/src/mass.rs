//! Mass properties by quadrature over each face's parameter region.
//!
//! The divergence theorem turns volume, area and the first moment of a solid
//! into boundary integrals over its faces:
//!
//! ```text
//! V = (1/3) ∮ p · n dA
//! A = ∮ dA
//! ∫ p dV = (1/2) ∮ p (p · n) dA
//! ```
//!
//! Each face's trimmed region is approximated in parameter space by the
//! polygon through its loop (sampled from the edge curves), triangulated by ear
//! clipping, and integrated with a tensor-product Gauss rule. For planar faces
//! the integrands are polynomial and the rule is exact to rounding; for curved
//! faces it converges rapidly with the rule order. This is the analytic path
//! ADR-0010 requires, not a mesh approximation.

use std::fmt;

use plumb_geom::{Curve, Surface};
use plumb_math::{Tol, Vec2, Vec3};

use crate::brep::{Brep, FaceId, LoopId};

/// Volume, surface area and centroid of a solid.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MassProperties {
    pub volume: f64,
    pub area: f64,
    pub centroid: Vec3,
}

/// Why mass properties could not be computed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MassError {
    /// A face, loop, coedge, edge, curve or surface index is out of range.
    DanglingReference,
    /// A loop has fewer than three sampled boundary points.
    DegenerateLoop { face: FaceId },
    /// The boundary polygon could not be triangulated.
    Untriangulable { face: FaceId },
    /// A face has more than one loop; holes are not integrated yet.
    MultipleLoopsUnsupported { face: FaceId },
    /// The loop boundary is not a closed cycle.
    OpenLoop { loop_: LoopId },
}

impl fmt::Display for MassError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingReference => write!(f, "dangling B-rep reference"),
            Self::DegenerateLoop { face } => write!(f, "face {} has a degenerate loop", face.0),
            Self::Untriangulable { face } => write!(f, "face {} cannot be triangulated", face.0),
            Self::MultipleLoopsUnsupported { face } => {
                write!(f, "face {} has holes, not integrated yet", face.0)
            }
            Self::OpenLoop { loop_ } => write!(f, "loop {} is not closed", loop_.0),
        }
    }
}

impl std::error::Error for MassError {}

// 8-point Gauss-Legendre nodes and weights on [0, 1]. The decimal literals are
// the conventional published values; the extra digits are harmless.
#[allow(clippy::excessive_precision)]
const GAUSS: [(f64, f64); 8] = [
    (0.019_855_071_751_231_9, 0.050_614_268_145_188_1),
    (0.101_666_761_293_186_6, 0.111_190_517_226_687_2),
    (0.237_233_795_041_835_5, 0.156_853_322_938_943_6),
    (0.408_282_678_752_175_1, 0.181_341_891_689_180_9),
    (0.591_717_321_247_824_9, 0.181_341_891_689_180_9),
    (0.762_766_204_958_164_5, 0.156_853_322_938_943_6),
    (0.898_333_238_706_813_4, 0.111_190_517_226_687_2),
    (0.980_144_928_248_768_1, 0.050_614_268_145_188_1),
];

/// Mass properties of a closed, outward-oriented solid.
///
/// # Errors
///
/// Returns [`MassError`] for dangling references, untriangulable loops or
/// faces with holes.
pub fn mass_properties(brep: &Brep) -> Result<MassProperties, MassError> {
    let mut volume = 0.0;
    let mut area = 0.0;
    let mut moment = Vec3::ZERO;

    for (face_index, face) in brep.faces.iter().enumerate() {
        if face.loops.len() > 1 {
            return Err(MassError::MultipleLoopsUnsupported {
                face: FaceId(face_index as u32),
            });
        }
        let Some(loop_id) = face.loops.first().copied() else {
            return Err(MassError::DegenerateLoop {
                face: FaceId(face_index as u32),
            });
        };
        let surface = brep
            .surface(face.surface)
            .ok_or(MassError::DanglingReference)?;
        let polygon = loop_polygon(brep, loop_id, surface, Tol::STANDARD)?;
        if polygon.len() < 3 {
            return Err(MassError::DegenerateLoop {
                face: FaceId(face_index as u32),
            });
        }
        let triangles = ear_clip(&polygon).ok_or(MassError::Untriangulable {
            face: FaceId(face_index as u32),
        })?;
        let sign = if face.same_sense { 1.0 } else { -1.0 };

        for triangle in triangles {
            let [a, b, c] = triangle.map(|index| polygon[index as usize]);
            // Jacobian of the affine map from the unit square to the triangle.
            let jacobian = (b - a).cross(c - a).abs();
            for &(xi, wi) in &GAUSS {
                for &(eta, wj) in &GAUSS {
                    // Duffy map from the unit square to the triangle:
                    // `a + s (b - a) + t (c - a)` with `s = ξ`, `t = η (1 - ξ)`.
                    let uv = a + (b - a) * xi + (c - a) * (eta * (1.0 - xi));
                    let weight = wi * wj * (1.0 - xi) * jacobian;
                    let p = surface.eval(uv);
                    let (du, dv) = surface.d1(uv);
                    let cross = du.cross(dv);
                    let triple = p.dot(cross) * sign;
                    volume += triple * weight / 3.0;
                    area += cross.length() * weight;
                    moment += p * (triple * weight * 0.5);
                }
            }
        }
    }

    let centroid = if volume != 0.0 {
        moment / volume
    } else {
        Vec3::ZERO
    };
    Ok(MassProperties {
        volume,
        area,
        centroid,
    })
}

/// The outer loop as a 2D polygon in the surface's parameter space.
fn loop_polygon<S: Surface + ?Sized>(
    brep: &Brep,
    loop_id: LoopId,
    surface: &S,
    tol: Tol,
) -> Result<Vec<Vec2>, MassError> {
    let loop_ = brep.loop_(loop_id).ok_or(MassError::DanglingReference)?;
    let mut polygon: Vec<Vec2> = Vec::new();
    let mut coedge_id = *loop_
        .coedges
        .first()
        .ok_or(MassError::OpenLoop { loop_: loop_id })?;
    for _ in 0..loop_.coedges.len() {
        let coedge = brep.coedge(coedge_id).ok_or(MassError::DanglingReference)?;
        let edge = brep.edge(coedge.edge).ok_or(MassError::DanglingReference)?;
        let curve = brep.curve(edge.curve).ok_or(MassError::DanglingReference)?;
        let (t0, t1) = if coedge.sense {
            (edge.t0, edge.t1)
        } else {
            (edge.t1, edge.t0)
        };
        let samples = sample_curve(curve, t0, t1, surface, tol);
        let periods = surface.periods();
        for sample in samples.into_iter().skip(usize::from(!polygon.is_empty())) {
            let sample = match polygon.last() {
                Some(&last) => plumb_geom::unwrap_uv(sample, last, periods),
                None => sample,
            };
            polygon.push(sample);
        }
        coedge_id = coedge.next;
    }
    if coedge_id != loop_.coedges[0] {
        return Err(MassError::OpenLoop { loop_: loop_id });
    }
    // Drop a repeated closing point.
    if polygon.len() > 1 && polygon[0].distance(polygon[polygon.len() - 1]) <= tol.len {
        polygon.pop();
    }
    Ok(polygon)
}

/// Adaptive samples of `curve` on `[t0, t1]`, mapped into the surface's
/// parameter space.
fn sample_curve<C: Curve + ?Sized, S: Surface + ?Sized>(
    curve: &C,
    t0: f64,
    t1: f64,
    surface: &S,
    tol: Tol,
) -> Vec<Vec2> {
    let to_uv = |t: f64| {
        surface
            .invert(curve.eval(t))
            .unwrap_or_else(|| surface.closest_point(curve.eval(t)).0)
    };
    let mut sampler = BoundarySampler {
        to_uv: &to_uv,
        max_error: tol.len * 0.1,
        out: vec![to_uv(t0)],
    };
    sampler.subdivide(t0, sampler.out[0], t1, to_uv(t1), 0);
    sampler.out
}

struct BoundarySampler<'a> {
    to_uv: &'a dyn Fn(f64) -> Vec2,
    max_error: f64,
    out: Vec<Vec2>,
}

impl BoundarySampler<'_> {
    fn subdivide(&mut self, t0: f64, uv0: Vec2, t1: f64, uv1: Vec2, depth: u32) {
        let tm = 0.5 * (t0 + t1);
        let uvm = (self.to_uv)(tm);
        if !uvm.is_finite() {
            return;
        }
        let chord = uv0.lerp(uv1, 0.5);
        if depth >= 24 || chord.distance(uvm) <= self.max_error {
            self.out.push(uv1);
            return;
        }
        self.subdivide(t0, uv0, tm, uvm, depth + 1);
        self.subdivide(tm, uvm, t1, uv1, depth + 1);
    }
}

/// Ear clipping of a simple polygon in 2D. Preserves the input orientation.
pub(crate) fn ear_clip(polygon: &[Vec2]) -> Option<Vec<[u32; 3]>> {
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
